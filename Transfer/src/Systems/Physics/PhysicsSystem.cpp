// File: Transfer/src/Systems/Physics/PhysicsSystem.cpp

#include "PhysicsSystem.hpp"

#include "Constants/Core/ProfilerConstants.hpp"
#include "Constants/Physics/CollisionConstants.hpp"
#include "Constants/Physics/FragmentConstants.hpp"
#include "Constants/Physics/GlobalForceConstants.hpp"
#include "Constants/Physics/GravBodyLimitConstants.hpp"
#include "Constants/Physics/HeatConstants.hpp"
#include "Constants/Physics/PhysicsTimingConstants.hpp"
#include "DynamoEngine/Constants/GlobalConstants.hpp"
#include "DynamoEngine/Math/DeterministicMath.hpp"
#include "DynamoEngine/Math/DeterministicRandom.hpp"
#include "Systems/Physics/FragmentLayout.hpp"
#include "Systems/Physics/Thermodynamics.hpp"
#include "Utilities/CustomMathUtilities.hpp"

// What each random number is for, so two decisions about the same body never get the same number (see
// DynamoEngine/Math/DeterministicRandom.hpp). Changing these changes how every shatter plays out.
constexpr uint64_t RANDOM_PURPOSE_FRAGMENT_SPEED = 1;
constexpr uint64_t RANDOM_PURPOSE_FRAGMENT_SIZE = 2;

// The key all of one body's random choices this tick are hashed from: the universe's seed, the tick, and the body
// (its spawn ID and exact position, so two bodies breaking on the same tick never share their random numbers).
static uint64_t bodyRandomKey(const UniverseState& universe_state, const GravitationalBody& body)
{
    uint64_t key = DynamoEngine::combineHash(universe_state.random_seed, universe_state.tick_count);
    key = DynamoEngine::combineHash(key, static_cast<uint64_t>(static_cast<int64_t>(body.macro_identifier)));
    key = DynamoEngine::combineHash(key, DynamoEngine::doubleBits(body.position.x_val));
    key = DynamoEngine::combineHash(key, DynamoEngine::doubleBits(body.position.y_val));
    return key;
}

PhysicsSystem::PhysicsSystem() : m_profiler(PROFILER_AVERAGING_WINDOW_FRAMES), m_worker_pool(PHYSICS_HELPER_THREADS)
{
    // The F5 overlay's rows, in this order
    m_profile.planet_collisions = m_profiler.addSection("Coll: planets");
    m_profile.planet_debris_collisions = m_profiler.addSection("Coll: planet-debris");
    m_profile.debris_sort = m_profiler.addSection("Sort debris by cell");
    // (Rows whose code doesn't run are left out of the overlay: "Grav: debris-debris" only shows while that gravity is
    // switched on.)
    m_profile.debris_grid = m_profiler.addSection("Coll: debris grid");
    m_profile.debris_pairs = m_profiler.addSection("Coll: debris pairs");
    m_profile.ship_collisions = m_profiler.addSection("Coll: ship");
    m_profile.verlet = m_profiler.addSection("Verlet (2 halves)");
    m_profile.planet_gravity = m_profiler.addSection("Grav: planets");
    m_profile.debris_planet_gravity = m_profiler.addSection("Grav: planet-debris");
    m_profile.debris_debris_gravity = m_profiler.addSection("Grav: debris-debris");
    m_profile.ship_gravity = m_profiler.addSection("Grav: ship");
    m_profile.walls_and_box = m_profiler.addSection("Walls & box");
    m_profile.heat_cooling = m_profiler.addSection("Heat: cooling"); // conduction and impact heat are in the Coll rows
    m_profile.cleanup = m_profiler.addSection("Cleanup");
    m_profile.whole_tick = m_profiler.addSection("Whole tick");
}

PhysicsSystem::~PhysicsSystem() {}

void PhysicsSystem::advanceUniverseState(UniverseState& universe_state, const ShipControls& ship_controls)
{
    // Only the real tick feeds the F5 profile: the trajectory predictions run the same functions on copies
    m_profiling_real_tick = true;
    {
        DynamoEngine::ProfileScope tick_timer(m_profiler, m_profile.whole_tick);
        // Debris sort, collisions, the ship's controls, then motion (Verlet + forces + walls), then cleanup.
        universe_state.tick_count += 1; // part of every random number hashed this tick (bodyRandomKey)

        // Neighbors next to each other in memory, so the debris pair pass reads nearby memory. FIRST, before anything
        // keeps particle indices for later in the tick (rememberCollisionBoxSides does). Every
        // PARTICLE_SORT_INTERVAL_TICKS ticks: the order stays nearly right in between.
        m_ticks_since_debris_sort += 1;
        if (m_ticks_since_debris_sort >= PARTICLE_SORT_INTERVAL_TICKS)
        {
            DynamoEngine::ProfileScope sort_timer(m_profiler, m_profile.debris_sort);
            m_particle_grid.sortByCell(universe_state.particles);
            m_ticks_since_debris_sort = 0;
        }

        // Collisions push overlapping bodies apart and could shove one across the collision box's edge, so remember
        // which side everything was on before them, and put anything shoved across back on its side right after
        rememberCollisionBoxSides(universe_state);
        handleCollisionEvents(universe_state);
        bounceOffCollisionBox(universe_state, BoxSides::BeforeCollisions, BodyGroup::All);

        applyShipInputPhysics(universe_state, ship_controls);

        integrateUniversePhysics(universe_state, DebrisContacts::Resolve);

        coolBodies(universe_state);

        cleanupGravBodies(universe_state);
    } // the whole tick is recorded here, before profiling is switched off again
    m_profiling_real_tick = false;
    // One profiler "frame" per tick: the F5 numbers are per tick, however many ticks a frame runs to catch up
    m_profiler.endFrame();
}

void PhysicsSystem::integrateUniversePhysics(UniverseState& universe_state, DebrisContacts debris_contacts)
{
    integrateStep(universe_state, BodyGroup::PlanetsAndShip, PHYSICS_TIME_STEP, debris_contacts);

    // The debris: PARTICLE_SUBSTEPS shorter steps of the same algorithm. Drawing interpolates over the whole tick, so
    // previous_position goes back to where each particle started before any of the integration takes place.
    std::vector<GravitationalBody>& particles = universe_state.particles;
    m_debris_tick_start_positions.resize(particles.size());
    for (size_t i = 0; i < particles.size(); ++i)
    {
        m_debris_tick_start_positions[i] = particles[i].position;
    }
    for (int substep = 0; substep < PARTICLE_SUBSTEPS; ++substep)
    {
        integrateStep(universe_state, BodyGroup::Debris, PHYSICS_TIME_STEP / PARTICLE_SUBSTEPS, debris_contacts);
    }
    for (size_t i = 0; i < particles.size(); ++i)
    {
        particles[i].previous_position = m_debris_tick_start_positions[i];
    }
}

void PhysicsSystem::integrateStep(UniverseState& universe_state, BodyGroup group, double time_step,
                                  DebrisContacts debris_contacts)
{
    {
        DynamoEngine::ProfileScope timer(m_profiler, m_profile.verlet, m_profiling_real_tick);
        integrateVelocityVerletFirstHalfKick(universe_state, group, time_step, m_worker_pool);
    }
    // Between the kick and the move: contacts then cancel the speed gravity just added, instead of letting the move
    // push resting debris into each other
    if (includesDebris(group) && debris_contacts == DebrisContacts::Resolve)
    {
        handleParticleParticleCollisions(universe_state, time_step);
        bounceOffCollisionBox(universe_state, BoxSides::BeforeCollisions, group);
    }
    {
        DynamoEngine::ProfileScope timer(m_profiler, m_profile.verlet, m_profiling_real_tick);
        integrateVelocityVerletDrift(universe_state, group, time_step, m_worker_pool);
    }
    recomputeForces(universe_state, group);
    {
        DynamoEngine::ProfileScope timer(m_profiler, m_profile.verlet, m_profiling_real_tick); // adds to the same row
        integrateVelocityVerletSecondHalfStep(universe_state, group, time_step, m_worker_pool);
    }
    bounceOffWorldWalls(universe_state, group); // walls are part of motion, so the trajectory predictions bounce too
    bounceOffCollisionBox(universe_state, BoxSides::StartOfStep, group);
}

// One axis of a wall bounce: keeps the body's edge inside [min_edge, max_edge] and turns it back if it was heading out
static void bounceInsideWalls(double& position, double& velocity, double radius, double min_edge, double max_edge)
{
    if (max_edge - min_edge <= 2.0 * radius)
    {
        position = (min_edge + max_edge) / 2.0; // wider than the world: park it in the middle
        velocity = 0.0;
        return;
    }
    if (position - radius < min_edge)
    {
        position = min_edge + radius;
        if (velocity < 0.0)
        {
            velocity = -velocity * WALL_RESTITUTION;
        }
    }
    else if (position + radius > max_edge)
    {
        position = max_edge - radius;
        if (velocity > 0.0)
        {
            velocity = -velocity * WALL_RESTITUTION;
        }
    }
}

static void bounceListInsideWalls(std::vector<GravitationalBody>& bodies, const DynamoEngine::Vector2D& low,
                                  const DynamoEngine::Vector2D& high, DynamoEngine::WorkerPool& workers)
{
    // Each body only changes itself, so the bodies can be split between threads in any way
    auto bounce_bodies = [&](size_t begin, size_t end)
    {
        for (size_t i = begin; i < end; ++i)
        {
            GravitationalBody& body = bodies[i];
            bounceInsideWalls(body.position.x_val, body.velocity.x_val, body.radius, low.x_val, high.x_val);
            bounceInsideWalls(body.position.y_val, body.velocity.y_val, body.radius, low.y_val, high.y_val);
        }
    };
    workers.runInChunks(bodies.size(), bounce_bodies);
}

void PhysicsSystem::bounceOffWorldWalls(UniverseState& universe_state, BodyGroup group)
{
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.walls_and_box, m_profiling_real_tick);
    if (!universe_state.reflective_walls)
    {
        return;
    }
    const DynamoEngine::Vector2D& low = universe_state.world_min_corner;
    const DynamoEngine::Vector2D& high = universe_state.world_max_corner;
    if (includesPlanetsAndShip(group))
    {
        bounceListInsideWalls(universe_state.macro_bodies, low, high, m_worker_pool);
        if (universe_state.has_ship)
        {
            universe_state.ship.bounceInsideWalls(low, high, WALL_RESTITUTION);
        }
    }
    if (includesDebris(group))
    {
        bounceListInsideWalls(universe_state.particles, low, high, m_worker_pool);
    }
}

// A body against the collision box's edges, from whichever side it was on at the start of the tick (`previous`)
static void bounceOffBox(DynamoEngine::Vector2D& position, DynamoEngine::Vector2D& velocity,
                         const DynamoEngine::Vector2D& previous, double radius, const DynamoEngine::Vector2D& box_min,
                         const DynamoEngine::Vector2D& box_max)
{
    const bool was_inside = previous.x_val >= box_min.x_val && previous.x_val <= box_max.x_val &&
                            previous.y_val >= box_min.y_val && previous.y_val <= box_max.y_val;
    if (was_inside)
    {
        bounceInsideWalls(position.x_val, velocity.x_val, radius, box_min.x_val, box_max.x_val);
        bounceInsideWalls(position.y_val, velocity.y_val, radius, box_min.y_val, box_max.y_val);
        return;
    }

    // From outside: if it now overlaps the box, push it back out through the side it came from
    const bool overlaps = position.x_val + radius > box_min.x_val && position.x_val - radius < box_max.x_val &&
                          position.y_val + radius > box_min.y_val && position.y_val - radius < box_max.y_val;
    if (!overlaps)
    {
        return;
    }
    if (previous.x_val < box_min.x_val)
    {
        position.x_val = box_min.x_val - radius;
        if (velocity.x_val > 0.0)
            velocity.x_val = -velocity.x_val * WALL_RESTITUTION;
    }
    else if (previous.x_val > box_max.x_val)
    {
        position.x_val = box_max.x_val + radius;
        if (velocity.x_val < 0.0)
            velocity.x_val = -velocity.x_val * WALL_RESTITUTION;
    }
    else if (previous.y_val < box_min.y_val)
    {
        position.y_val = box_min.y_val - radius;
        if (velocity.y_val > 0.0)
            velocity.y_val = -velocity.y_val * WALL_RESTITUTION;
    }
    else
    {
        position.y_val = box_max.y_val + radius;
        if (velocity.y_val < 0.0)
            velocity.y_val = -velocity.y_val * WALL_RESTITUTION;
    }
}

void PhysicsSystem::rememberCollisionBoxSides(const UniverseState& universe_state)
{
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.walls_and_box, m_profiling_real_tick);
    m_box_sides_macro_bodies.clear();
    m_box_sides_particles.clear();
    if (!universe_state.has_collision_box)
    {
        return;
    }
    for (const GravitationalBody& body : universe_state.macro_bodies)
    {
        m_box_sides_macro_bodies.push_back(body.position);
    }
    const std::vector<GravitationalBody>& particles = universe_state.particles;
    m_box_sides_particles.resize(particles.size());
    auto remember_particle_sides = [&](size_t begin, size_t end)
    {
        for (size_t i = begin; i < end; ++i)
        {
            m_box_sides_particles[i] = particles[i].position;
        }
    };
    m_worker_pool.runInChunks(particles.size(), remember_particle_sides);
}

// Each body against the box, judged from `remembered` (BeforeCollisions) or from its previous_position (StartOfStep).
// Bodies added since the sides were remembered (new debris) are judged from where they are.
static void bounceListOffBox(std::vector<GravitationalBody>& bodies,
                             const std::vector<DynamoEngine::Vector2D>& remembered, bool use_remembered,
                             const DynamoEngine::Vector2D& box_min, const DynamoEngine::Vector2D& box_max,
                             DynamoEngine::WorkerPool& workers)
{
    // Each body only changes itself, so the bodies can be split between threads in any way
    auto bounce_bodies = [&](size_t begin, size_t end)
    {
        for (size_t i = begin; i < end; ++i)
        {
            GravitationalBody& body = bodies[i];
            DynamoEngine::Vector2D side_reference = body.previous_position;
            if (use_remembered)
            {
                side_reference = (i < remembered.size()) ? remembered[i] : body.position;
            }
            bounceOffBox(body.position, body.velocity, side_reference, body.radius, box_min, box_max);
        }
    };
    workers.runInChunks(bodies.size(), bounce_bodies);
}

void PhysicsSystem::bounceOffCollisionBox(UniverseState& universe_state, BoxSides sides, BodyGroup group)
{
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.walls_and_box, m_profiling_real_tick);
    if (!universe_state.has_collision_box)
    {
        return;
    }
    const DynamoEngine::Vector2D& box_min = universe_state.collision_box_min_corner;
    const DynamoEngine::Vector2D& box_max = universe_state.collision_box_max_corner;
    const bool use_remembered = (sides == BoxSides::BeforeCollisions);
    if (includesPlanetsAndShip(group))
    {
        bounceListOffBox(universe_state.macro_bodies, m_box_sides_macro_bodies, use_remembered, box_min, box_max,
                         m_worker_pool);
        if (universe_state.has_ship)
        {
            universe_state.ship.bounceOffBox(box_min, box_max, WALL_RESTITUTION);
        }
    }
    if (includesDebris(group))
    {
        bounceListOffBox(universe_state.particles, m_box_sides_particles, use_remembered, box_min, box_max,
                         m_worker_pool);
    }
}

void PhysicsSystem::cleanUp()
{
    // Any necessary cleanup code for the physics system
}

void PhysicsSystem::updateGravBodyInstantiations(UniverseState& universe_state, const PlayerInput& player_input,
                                                 const SpawnSettings& spawn_settings)
{
    const PlayerCommands& commands = player_input.commands;
    if (commands.spawn)
    {
        if (commands.spawn_aim.is_cluster)
        {
            createParticleCluster(universe_state, commands.spawn_aim, spawn_settings);
        }
        else
        {
            createMacroBody(universe_state, commands.spawn_aim, spawn_settings);
        }
    }
    // Undo the newest spawn (plain Delete)
    if (commands.undo_newest_spawn)
    {
        removeNewestSpawn(universe_state);
    }
    // Wipe every body (Shift + Delete)
    if (commands.clear_all_bodies)
    {
        universe_state.macro_bodies.clear();
        universe_state.particles.clear();
    }
}
void PhysicsSystem::removeNewestSpawn(UniverseState& universe_state)
{
    std::vector<GravitationalBody>& macro_bodies = universe_state.macro_bodies;
    std::vector<GravitationalBody>& particles = universe_state.particles;

    // Every spawn gets the next ID and its debris inherits it, so the newest spawn still in the scene is simply the
    // highest ID any body still carries. (A spawn that merged into another body no longer exists, so it's skipped.)
    int newest_id = -1;
    for (const GravitationalBody& body : macro_bodies)
    {
        newest_id = std::max(newest_id, body.macro_identifier);
    }
    for (const GravitationalBody& particle : particles)
    {
        newest_id = std::max(newest_id, particle.macro_identifier);
    }
    if (newest_id < 0)
    {
        return; // nothing the player spawned is left
    }

    // Remove every body carrying that ID: the planet or cluster itself, and any debris it broke into.
    // Erased right away (not just marked), because this also has to work while time is stopped.
    std::erase_if(macro_bodies,
                  [newest_id](const GravitationalBody& body) { return body.macro_identifier == newest_id; });
    std::erase_if(particles, [newest_id](const GravitationalBody& body) { return body.macro_identifier == newest_id; });
}

// --------- COLLISION HANDLING --------- //

static inline CollisionInfo getCollisionInfo(const GravitationalBody& a, const GravitationalBody& b)
{
    DynamoEngine::Vector2D r_vector = b.position - a.position;

    // Quick rejection first, without the square root and division below: most pairs the grid hands out don't touch.
    // Compares squared distances, with a margin of a billionth so that pairs right at the edge still go to the exact
    // test below: the answer is always the same as the exact test's.
    double reach = a.radius + b.radius;
    if (r_vector.squareMagnitude() > reach * reach * (1.0 + 1e-9))
    {
        CollisionInfo no_contact = {};
        no_contact.should_collide = false;
        return no_contact;
    }

    double distance = r_vector.magnitude();
    DynamoEngine::Vector2D unit_normal_vector =
        (distance > 1e-8) ? (r_vector / distance) : DynamoEngine::Vector2D(1.0, 0.0);

    DynamoEngine::Vector2D relative_velocity_vector = b.velocity - a.velocity;
    double normal_speed = relative_velocity_vector.dot(unit_normal_vector);
    double abs_normal_speed = std::abs(normal_speed);
    bool should_collide = (distance < b.radius + a.radius);
    double approaching_speed = -normal_speed; // positive if bodies are moving towards each other
    bool should_blow_up = (approaching_speed >= MIN_SHATTER_SPEED);
    return {distance,         unit_normal_vector, relative_velocity_vector, normal_speed,
            abs_normal_speed, should_collide,     should_blow_up,           &a};
}

static inline GravitationalBodyPair pickMassPair(GravitationalBody& a, GravitationalBody& b)
{
    if (abs(a.mass) == abs(b.mass))
        return {&a, &b, 1.0, true};
    if (abs(a.mass) > abs(b.mass))
        return {&a, &b, abs(a.mass / b.mass), false};
    return {&b, &a, abs(b.mass / a.mass), false};
}

void PhysicsSystem::handleCollisionEvents(UniverseState& universe_state)
{
    // Shatters during these passes put their fragments in m_pending_fragments, not in particles
    handleMacroMacroCollisions(universe_state);
    handleMacroParticleCollisions(universe_state);
    handleShipCollisions(universe_state);
    // (Debris-debris contacts come later in the tick: integrateUniversePhysics)

    // All loops over particles are finished: now it's safe to grow the vector
    std::vector<GravitationalBody>& particles = universe_state.particles;
    particles.insert(particles.end(), m_pending_fragments.begin(), m_pending_fragments.end());
    m_pending_fragments.clear(); // clear() keeps the memory, so next tick's shatters don't allocate again
}

size_t PhysicsSystem::liveParticleCount(const UniverseState& universe_state) const
{
    return universe_state.particles.size() + m_pending_fragments.size();
}

void PhysicsSystem::handleMacroMacroCollisions(UniverseState& universe_state)
{
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.planet_collisions, m_profiling_real_tick);
    std::vector<GravitationalBody>& macro_body_list = universe_state.macro_bodies;
    size_t num_macro_bodies = macro_body_list.size();

    for (size_t i = 0; i < num_macro_bodies; ++i)
    {
        GravitationalBody& first_body = macro_body_list[i];
        if (!first_body.is_collidable || first_body.is_macro_ghost || first_body.is_marked_for_deletion)
        {
            continue;
        }

        // j = i + 1: each unordered pair is visited exactly once (previously visited twice)
        for (size_t j = i + 1; j < num_macro_bodies; ++j)
        {
            GravitationalBody& second_body = macro_body_list[j];
            if (!second_body.is_collidable || second_body.is_macro_ghost || second_body.is_marked_for_deletion)
            {
                continue;
            }

            CollisionInfo collision_info = getCollisionInfo(first_body, second_body);
            if (!collision_info.should_collide)
            {
                continue;
            }

            GravitationalBodyPair grav_body_pair = pickMassPair(first_body, second_body);
            handleDynamicCollision(grav_body_pair, collision_info, universe_state);
            conductHeat(first_body, second_body, PHYSICS_TIME_STEP);
            // first_body may have just shattered or been absorbed: it's gone, so it can't hit anything else this tick
            if (first_body.is_marked_for_deletion)
            {
                break;
            }
        }
    }
}

void PhysicsSystem::handleMacroParticleCollisions(UniverseState& universe_state)
{
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.planet_debris_collisions, m_profiling_real_tick);
    std::vector<GravitationalBody>& particles = universe_state.particles;
    std::vector<GravitationalBody>& macro_bodies = universe_state.macro_bodies;

    for (auto& particle : particles)
    {
        // A macro ghost ignores planets and the ship but still hits debris. So a macro-ghost PARTICLE skips this whole
        // pass (it's all planets), while a macro-ghost PLANET still takes part (debris is what it collides with)
        if (!particle.is_collidable || particle.is_macro_ghost || particle.is_marked_for_deletion)
        {
            continue;
        }

        for (auto& macro_body : macro_bodies)
        {
            if (!macro_body.is_collidable || macro_body.is_marked_for_deletion)
            {
                continue;
            }
            CollisionInfo collision_info = getCollisionInfo(particle, macro_body);
            if (!collision_info.should_collide)
            {
                continue;
            }

            GravitationalBodyPair grav_body_pair = pickMassPair(particle, macro_body);
            handleDynamicCollision(grav_body_pair, collision_info, universe_state);
            conductHeat(particle, macro_body, PHYSICS_TIME_STEP);
            // The particle may have just been absorbed: it's gone, so it can't hit anything else this tick
            if (particle.is_marked_for_deletion)
            {
                break;
            }
        }
    }
}

void PhysicsSystem::handleParticleParticleCollisions(UniverseState& universe_state, double time_step)
{
    std::vector<GravitationalBody>& particles = universe_state.particles;

    {
        DynamoEngine::ProfileScope timer(m_profiler, m_profile.debris_grid, m_profiling_real_tick);
        m_particle_grid.build(particles);
    }
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.debris_pairs, m_profiling_real_tick); // the rest

    // Alternate the sweep direction every tick. The pairs are resolved one after another and each push changes what
    // the next pair sees, so a sweep that always runs the same way (left to right: the debris is sorted by position)
    // pushes everything a little in that direction every tick. Piles pack tighter, and a cloud can slowly pick up a
    // spin. Sweeping back the other way every other tick cancels that bias out.
    m_sweep_debris_backward = !m_sweep_debris_backward;

    std::vector<size_t> candidates;
    const size_t num_particles = particles.size();
    for (size_t step = 0; step < num_particles; ++step)
    {
        size_t i = m_sweep_debris_backward ? (num_particles - 1 - step) : step;
        resolveContactsOfParticle(i, m_sweep_debris_backward, universe_state, candidates, time_step);
    }
}

void PhysicsSystem::resolveContactsOfParticle(size_t i, bool backward, UniverseState& universe_state,
                                              std::vector<size_t>& candidates, double time_step)
{
    std::vector<GravitationalBody>& particles = universe_state.particles;
    if (!particles[i].is_collidable || particles[i].is_marked_for_deletion)
    {
        return;
    }

    m_particle_grid.queryCandidates(i, candidates);
    const size_t candidate_count = candidates.size();
    for (size_t step = 0; step < candidate_count; ++step)
    {
        // Backward sweeps take the candidates in reverse too, so the whole order of pairs is reversed
        size_t j = backward ? candidates[candidate_count - 1 - step] : candidates[step];
        if (!particles[j].is_collidable || particles[j].is_marked_for_deletion)
        {
            continue;
        }

        CollisionInfo collision_info = getCollisionInfo(particles[i], particles[j]);
        if (!collision_info.should_collide)
        {
            continue;
        }

        GravitationalBodyPair grav_body_pair = pickMassPair(particles[i], particles[j]);
        handleDynamicCollision(grav_body_pair, collision_info, universe_state);
        conductHeat(particles[i], particles[j], time_step);
        // particles[i] may have just been absorbed: it's gone, so it can't hit anything else this tick
        if (particles[i].is_marked_for_deletion)
        {
            return;
        }
    }
}

void PhysicsSystem::handleShipCollisions(UniverseState& universe_state)
{
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.ship_collisions, m_profiling_real_tick);
    if (!universe_state.has_ship)
    {
        return;
    }
    Starship& ship = universe_state.ship;
    double impact_energy_this_tick = 0.0;

    // Planets
    for (GravitationalBody& body : universe_state.macro_bodies)
    {
        if (!body.is_collidable || body.is_macro_ghost || body.is_marked_for_deletion)
        {
            continue;
        }
        DynamoEngine::CircleContact contact =
            DynamoEngine::circleVsConvexPolygon(body.position, body.radius, ship.collisionPolygon());
        if (contact.touching)
        {
            impact_energy_this_tick += resolveShipContact(ship, body, contact);
        }
    }

    // Debris: a cheap distance check against the ship's bounding radius first, so only the few particles near the
    // ship get the full polygon test
    double ship_reach = ship.boundingRadius();
    for (GravitationalBody& particle : universe_state.particles)
    {
        // The ship counts as a big body, like a planet: macro ghosts pass through it (as macro-ghost planets do above)
        if (!particle.is_collidable || particle.is_macro_ghost || particle.is_marked_for_deletion)
        {
            continue;
        }
        double reach = ship_reach + particle.radius;
        if ((particle.position - ship.center()).squareMagnitude() > reach * reach)
        {
            continue;
        }
        DynamoEngine::CircleContact contact =
            DynamoEngine::circleVsConvexPolygon(particle.position, particle.radius, ship.collisionPolygon());
        if (contact.touching)
        {
            impact_energy_this_tick += resolveShipContact(ship, particle, contact);
        }
    }

    ship.setLastImpactEnergy(impact_energy_this_tick);
}

double PhysicsSystem::resolveShipContact(Starship& ship, GravitationalBody& body,
                                         const DynamoEngine::CircleContact& contact)
{
    // Inverse masses say how easily each side is moved. A force-static body counts as infinitely heavy (0).
    double ship_inverse_mass = 1.0 / ship.mass();
    double body_inverse_mass = body.is_force_static ? 0.0 : body.inv_mass;
    double total_inverse_mass = ship_inverse_mass + body_inverse_mass;
    if (total_inverse_mass <= 0.0)
    {
        return 0.0; // only possible with negative masses (see REWORK); nothing sensible to do
    }

    // 1. Push them apart so they just touch, each moving in proportion to how light it is.
    //    contact.normal points from the ship toward the body, so the ship moves against it and the body along it.
    ship.moveBy(contact.normal * (-contact.depth * ship_inverse_mass / total_inverse_mass));
    body.position += contact.normal * (contact.depth * body_inverse_mass / total_inverse_mass);

    // 2. Bounce, but only if they're still moving toward each other along the normal (same rule as the bodies')
    double normal_speed = (body.velocity - ship.velocity()).dot(contact.normal); // < 0: closing
    if (normal_speed >= 0.0)
    {
        return 0.0;
    }

    // The impulse that turns the closing speed around and keeps SHIP_RESTITUTION of it, equal and opposite on both
    // sides, so momentum is conserved
    double impulse_size = -(1.0 + SHIP_RESTITUTION) * normal_speed / total_inverse_mass;
    DynamoEngine::Vector2D impulse = contact.normal * impulse_size;
    body.velocity += impulse * body_inverse_mass;
    ship.applyImpulse(impulse * -1.0);

    // The kinetic energy the bounce absorbed: 1/2 * reduced mass * closing speed^2 * (1 - e^2).
    // The reduced mass 1 / (1/m_ship + 1/m_body) is about the ship's own mass against a planet, less against debris.
    double reduced_mass = 1.0 / total_inverse_mass;
    return 0.5 * reduced_mass * normal_speed * normal_speed * (1.0 - SHIP_RESTITUTION * SHIP_RESTITUTION);
}
void PhysicsSystem::handleDynamicCollision(GravitationalBodyPair& grav_body_pair, const CollisionInfo& collision_info,
                                           UniverseState& universe_state)
{
    GravitationalBody& heavier = *grav_body_pair.heavier_body;
    GravitationalBody& lighter = *grav_body_pair.lighter_body;

    if (heavier.is_bounce || lighter.is_bounce)
    {
        bounceUsingCollisionInfo(lighter, heavier, collision_info);
        return;
    }

    // Each body decides for itself whether a hit this hard breaks it: the lighter one if it's shatterable, the heavier
    // one only if it's shatterable AND the masses are comparable (a much heavier body shrugs the hit off).
    // Deciding per body means it can't matter which one is called "lighter" (for equal masses: whichever came first).
    bool lighter_shatters = lighter.is_shatterable;
    bool heavier_shatters = heavier.is_shatterable && grav_body_pair.ratio <= MUTUAL_SHATTER_MASS_RATIO_THRESHOLD;
    if (collision_info.should_blow_up && (lighter_shatters || heavier_shatters))
    {
        DynamoEngine::Vector2D toward_lighter = (lighter.position - heavier.position).normalize();
        DynamoEngine::Vector2D impact_point = heavier.position + toward_lighter * heavier.radius;

        // SHATTER_HEAT_SHARE of the impact energy becomes heat, half for each body (thermodynamics only)
        double m_l = std::abs(lighter.mass);
        double m_h = std::abs(heavier.mass);
        double impact_energy =
            0.5 * (m_l * m_h / (m_l + m_h)) * collision_info.abs_normal_speed * collision_info.abs_normal_speed;
        double heat_per_body = 0.5 * SHATTER_HEAT_SHARE * impact_energy;

        if (heavier_shatters)
        {
            substituteWithParticlesFromImpact(heavier, m_pending_fragments, DEFAULT_FRAGMENT_COUNT, impact_point,
                                              bodyRandomKey(universe_state, heavier), heat_per_body);
        }
        else
        {
            addHeat(heavier, heat_per_body);
        }
        if (lighter_shatters)
        {
            substituteWithParticlesFromImpact(lighter, m_pending_fragments, DEFAULT_FRAGMENT_COUNT, impact_point,
                                              bodyRandomKey(universe_state, lighter), heat_per_body);
        }
        else
        {
            addHeat(lighter, heat_per_body);
        }
        return;
    }

    if (collision_info.abs_normal_speed >= MAX_ACCRETION_COLLISION_SPEED)
    {
        // Too fast to cleanly merge, not fast enough to shatter: always bounce.
        bounceUsingCollisionInfo(lighter, heavier, collision_info);
        return;
    }

    // Gentle contact: merge if there's enough size disparity to look right, else bounce.
    double accretion_ratio_threshold;
    if (heavier.is_macro && lighter.is_macro)
    {
        accretion_ratio_threshold = MIN_BODY_BODY_ACCRETION_THRESHOLD_RATIO;
    }
    else if (heavier.is_macro || lighter.is_macro)
    {
        accretion_ratio_threshold = MIN_BODY_PARTICLE_ACCRETION_THRESHOLD_RATIO;
    }
    else
    {
        accretion_ratio_threshold = MIN_PARTICLE_PARTICLE_ACCRETION_THRESHOLD_RATIO;
    }

    // The ratio compares the SIZES of the masses (pickMassPair uses abs), so opposite signs follow the same rule: small
    // negative debris eats a planet down (handleAccretion subtracts) until the planet is under 10x its size, then
    // bounces off it like any gentle contact.
    if (lighter.is_accretable && grav_body_pair.ratio >= accretion_ratio_threshold)
    {
        // Macro bodies crumble into fragments that then accrete individually; particles merge directly.
        // This is a very gentle collision compared to our normal explosion collision and requires that major mass
        // disparity so we decrease fragment density
        bool can_crumble = lighter.is_macro && lighter.is_shatterable;
        if (can_crumble)
        {
            DynamoEngine::Vector2D toward_lighter = (lighter.position - heavier.position).normalize();
            DynamoEngine::Vector2D contact_point = heavier.position + toward_lighter * heavier.radius;
            substituteWithParticlesFromImpact(lighter, m_pending_fragments, DEFAULT_FRAGMENT_COUNT / 3, contact_point,
                                              bodyRandomKey(universe_state, lighter), 0.0);
        }
        else if (heavier.is_particle)
        {
            // Particles can't accrete, so we just handle an elastic collision.
            bounceUsingCollisionInfo(lighter, heavier, collision_info);
        }
        else
        {
            handleAccretion(grav_body_pair, collision_info.abs_normal_speed);
        }
    }
    else
    {
        bounceUsingCollisionInfo(lighter, heavier, collision_info);
    }
}
// The unit vector pointing from `from` to `to`. Two bodies exactly on top of each other have no such direction, so a
// "random" one is used instead: any direction pushes them apart, and a different one per pair keeps a stack of
// exactly-overlapping pairs (e.g. two identical clusters spawned on the same spot) from all sliding the same way.
// Hashed from the two positions' exact bits, so the same pair always gets the same direction.
static DynamoEngine::Vector2D directionFromTo(const DynamoEngine::Vector2D& from, const DynamoEngine::Vector2D& to)
{
    DynamoEngine::Vector2D offset = to - from;
    double distance = offset.magnitude();
    if (firstWithinEpsilonOfSecond(distance, 0.0))
    {
        uint64_t hash =
            DynamoEngine::combineHash(DynamoEngine::doubleBits(from.x_val), DynamoEngine::doubleBits(from.y_val));
        hash = DynamoEngine::combineHash(hash, DynamoEngine::doubleBits(to.x_val));
        hash = DynamoEngine::combineHash(hash, DynamoEngine::doubleBits(to.y_val));
        double angle = DynamoEngine::hashToRange(hash, 0.0, DynamoEngine::TWO_PI);
        return {DynamoEngine::deterministicCos(angle), DynamoEngine::deterministicSin(angle)};
    }
    return offset / distance;
}

// The speed gravity adds to a body in one tick. A body resting on another still runs into it at about this speed every
// tick (the bounce cancels it), and that isn't an impact.
static double restingSpeed(const GravitationalBody& body)
{
    return (body.net_force * std::abs(body.inv_mass)).magnitude() * PHYSICS_TIME_STEP;
}

void PhysicsSystem::bounceUsingCollisionInfo(GravitationalBody& lighter, GravitationalBody& heavier,
                                             const CollisionInfo& collision_info)
{
    DynamoEngine::Vector2D lighter_to_heavier;
    if (firstWithinEpsilonOfSecond(collision_info.distance, 0.0))
    {
        // Exactly on top of each other: there is no direction to reuse, so directionFromTo picks a random one
        lighter_to_heavier = directionFromTo(lighter.position, heavier.position);
    }
    else if (collision_info.body_a == &lighter)
    {
        lighter_to_heavier = collision_info.unit_normal_vector; // it points from body A (the lighter) to the heavier
    }
    else
    {
        lighter_to_heavier = collision_info.unit_normal_vector * -1.0; // body A is the heavier one: turn it around
    }
    handleElasticCollisions(lighter, heavier, collision_info.distance, lighter_to_heavier);

    // A bounce turns some of the energy it lost into heat, half for each body (thermodynamics only). The energy of the
    // resting speed (RESTING_GRAVITY_TICKS ticks of gravity) comes off first, so piles don't cook themselves. Then a
    // tiny share heats when gentle, a much bigger one from HARD_BOUNCE_MIN_SPEED up.
    double approaching_speed = -collision_info.normal_speed; // before the bounce
    if (approaching_speed > 0.0 && (lighter.has_thermodynamics || heavier.has_thermodynamics))
    {
        double resting_speed = RESTING_GRAVITY_TICKS * std::max(restingSpeed(lighter), restingSpeed(heavier));
        double impact_speed_squared =
            std::max(0.0, approaching_speed * approaching_speed - resting_speed * resting_speed);
        double heat_share = (impact_speed_squared >= HARD_BOUNCE_MIN_SPEED * HARD_BOUNCE_MIN_SPEED)
                                ? HARD_BOUNCE_HEAT_SHARE
                                : GENTLE_BOUNCE_HEAT_SHARE;
        double m_l = std::abs(lighter.mass);
        double m_h = std::abs(heavier.mass);
        double restitution = contactRestitution(lighter, heavier);
        double lost_energy = 0.5 * (m_l * m_h / (m_l + m_h)) * impact_speed_squared * (1.0 - restitution * restitution);
        double heat_per_body = 0.5 * heat_share * lost_energy;
        addHeat(lighter, heat_per_body);
        addHeat(heavier, heat_per_body);
    }
}

void PhysicsSystem::handleElasticCollisions(GravitationalBody& smaller_body, GravitationalBody& larger_body,
                                            double distance, const DynamoEngine::Vector2D& smaller_to_larger)
{
    if (smaller_body.is_force_static && larger_body.is_force_static)
    {
        const DynamoEngine::Vector2D& n = smaller_to_larger;

        double closing_speed = (smaller_body.velocity - larger_body.velocity).dot(n); // > 0: the gap is shrinking
        if (closing_speed > 0.0)
        {
            // Equal masses: the closing speed is turned around (times the loss factor), half the change on each
            double restitution = contactRestitution(smaller_body, larger_body);
            DynamoEngine::Vector2D velocity_change = n * ((1.0 + restitution) * closing_speed / 2.0);
            smaller_body.velocity -= velocity_change;
            larger_body.velocity += velocity_change;
        }

        double penetration = (smaller_body.radius + larger_body.radius) - distance;
        if (penetration > 0.0)
        {
            smaller_body.position -= n * (penetration / 2.0);
            larger_body.position += n * (penetration / 2.0);
        }
        return;
    }
    if (smaller_body.is_force_static != larger_body.is_force_static)
    {
        // One static body: an immovable wall (infinite mass), so only the other body (dyn) changes
        GravitationalBody& dyn = smaller_body.is_force_static ? larger_body : smaller_body;
        GravitationalBody& stat = smaller_body.is_force_static ? smaller_body : larger_body;

        // From the static body to the other one
        DynamoEngine::Vector2D n = smaller_body.is_force_static ? smaller_to_larger : smaller_to_larger * -1.0;

        // The closing speed RELATIVE to the static body: a static body can be drifting, so the other body's own
        // velocity isn't enough (a resting body hit by a drifting static one would otherwise feel nothing and get
        // passed through)
        double v_n = (dyn.velocity - stat.velocity).dot(n);
        if (v_n < 0.0)
        {
            dyn.velocity -= n * (1.0 + contactRestitution(dyn, stat)) * v_n;
        }

        // Push the other body all the way out: the static one can't move, and a drifting static body would otherwise
        // keep sliding deeper into it every tick
        double penetration = (dyn.radius + stat.radius) - distance;
        if (penetration > 0.0)
        {
            dyn.position += n * penetration;
        }
        return;
    }

    if (firstWithinEpsilonOfSecond(smaller_body.mass, 0.0) || firstWithinEpsilonOfSecond(larger_body.mass, 0.0))
    {
        return;
    }

    const DynamoEngine::Vector2D& normal_vector = smaller_to_larger;
    double v_smaller_n = smaller_body.velocity.dot(normal_vector);
    double v_larger_n = larger_body.velocity.dot(normal_vector);
    // A bounce uses the SIZE of each mass (std::abs), so a negative-mass body bounces like a normal one of the same
    // size (its gravity still has the negative sign). With the signed masses this formula divides by
    // m_smaller + m_larger, which is 0 for -m hitting +m, and for unequal opposite-sign masses it multiplies the
    // speed on every contact (-2m hitting +m: about 3x per bounce), so a pile reached infinite speed within a second.
    double m_smaller = std::abs(smaller_body.mass);
    double m_larger = std::abs(larger_body.mass);

    // Only bounce bodies that are moving TOWARD each other. Overlapping bodies that are already separating (e.g.
    // fragments born overlapping) must keep separating -- bouncing them would flip them back together every tick, so
    // they'd stick.
    double closing_speed = v_smaller_n - v_larger_n; // > 0: the gap along the normal is shrinking
    if (closing_speed > 0.0)
    {
        double v_smaller_n_new =
            (v_smaller_n * (m_smaller - m_larger) + 2 * m_larger * v_larger_n) / (m_smaller + m_larger);
        double v_larger_n_new =
            (v_larger_n * (m_larger - m_smaller) + 2 * m_smaller * v_smaller_n) / (m_smaller + m_larger);

        double restitution = contactRestitution(smaller_body, larger_body);
        smaller_body.velocity += normal_vector * (v_smaller_n_new - v_smaller_n) * restitution;
        larger_body.velocity += normal_vector * (v_larger_n_new - v_larger_n) * restitution;
    }

    double penetration = (smaller_body.radius + larger_body.radius) - distance;
    if (penetration > 0.0)
    {
        constexpr double PERCENT = 0.8;
        constexpr double SLOP = 0.01;
        double correction_magnitude = std::max(penetration - SLOP, 0.0) * PERCENT;
        DynamoEngine::Vector2D correction = normal_vector * correction_magnitude;

        if (smaller_body.is_force_static && !larger_body.is_force_static)
        {
            larger_body.position += correction;
            larger_body.previous_position = larger_body.position;
        }
        else if (!smaller_body.is_force_static && larger_body.is_force_static)
        {
            smaller_body.position -= correction;
            smaller_body.previous_position = smaller_body.position;
        }
        else
        {
            // Share the push by inverse mass (the lighter body moves more): ratios, so they work at any scale.
            // That only makes sense when both masses have the same sign; with one negative mass (see REWORK) the
            // shares can blow up, so split the push evenly instead.
            double smaller_share = 0.5;
            double larger_share = 0.5;
            if (smaller_body.inv_mass * larger_body.inv_mass > 0.0) // same sign
            {
                double total_inv_mass = smaller_body.inv_mass + larger_body.inv_mass;
                smaller_share = smaller_body.inv_mass / total_inv_mass;
                larger_share = larger_body.inv_mass / total_inv_mass;
            }
            smaller_body.position -= correction * smaller_share;
            larger_body.position += correction * larger_share;
            larger_body.previous_position = larger_body.position;
            smaller_body.previous_position = smaller_body.position;
        }
    }
}

void PhysicsSystem::handleAccretion(GravitationalBodyPair& grav_body_pair, double normal_speed)
{
    GravitationalBody& heavier = *grav_body_pair.heavier_body;
    GravitationalBody& lighter = *grav_body_pair.lighter_body;

    if (heavier.is_particle)
    {
        return;
    }

    // The two temperatures average by mass, then the head-on impact adds a little heat (MERGE_HEAT_SHARE of the energy
    // it loses). Sideways speed would become spin, not heat, so only the normal speed counts.
    if (heavier.has_thermodynamics)
    {
        double m_h = std::abs(heavier.mass);
        double m_l = std::abs(lighter.mass);
        double mixed_temperature = (m_h * heavier.temperature + m_l * lighter.temperature) / (m_h + m_l);
        double impact_energy = 0.5 * (m_h * m_l / (m_h + m_l)) * normal_speed * normal_speed;
        heavier.temperature = mixed_temperature + MERGE_HEAT_SHARE * impact_energy / ((m_h + m_l) * SPECIFIC_HEAT);
    }

    // Opposite signs subtract. The merge rule needs a 10x size ratio, so at least 90% of the heavier mass is always
    // left: new_mass never gets near 0 (dividing the momentum by it below stays safe) and never flips sign.
    double new_mass = heavier.mass + lighter.mass;
    // Force-static bodies count as infinitely heavy wherever momentum is exchanged (GravitationalBody::is_force_static)
    if (heavier.is_force_static)
    {
        // The absorber is "infinitely heavy": its velocity can't change, the absorbed momentum vanishes into it
    }
    else if (lighter.is_force_static)
    {
        // The absorber now contains an "infinite" mass: it takes the static body's velocity and becomes static itself
        heavier.velocity = lighter.velocity;
        heavier.is_force_static = true;
    }
    else
    {
        heavier.velocity = (heavier.velocity * heavier.mass + lighter.velocity * lighter.mass) / new_mass;
    }
    heavier.radius *= DynamoEngine::deterministicCbrt(new_mass / heavier.mass); // radius grows as the cube root of mass
    heavier.mass = new_mass;
    heavier.inv_mass = 1.0 / heavier.mass;

    // Disabled because disabling promotion //TODO: Review?
    // if (!heavier.is_macro && heavier.radius >= PARTICLE_PROMOTION_RADIUS_THRESHOLD)
    // {
    //     heavier.is_marked_for_promotion = true;
    // }

    lighter.is_marked_for_deletion = true;
}

// TODO: Prune? currently uncalled, see commented invocation in updateSystemFrame
void PhysicsSystem::promoteOversizedParticles(UniverseState& universe_state)
{
    auto& particles = universe_state.particles;
    auto& macro_bodies = universe_state.macro_bodies;

    for (auto& particle : particles)
    {
        if (!particle.is_marked_for_promotion)
        {
            continue;
        }

        universe_state.newest_spawn_id++;

        GravitationalBody promoted;
        promoted.position = particle.position;
        promoted.previous_position = particle.previous_position;
        promoted.velocity = particle.velocity;
        promoted.net_force = particle.net_force;
        promoted.prev_force = particle.prev_force;
        promoted.mass = particle.mass;
        promoted.inv_mass = particle.inv_mass;
        promoted.radius = particle.radius;
        promoted.macro_identifier = universe_state.newest_spawn_id;

        promoted.is_macro = true;
        promoted.is_accretable = true;
        promoted.is_collidable = true;
        promoted.is_shatterable = true;
        promoted.is_planet = true;

        macro_bodies.push_back(promoted);

        // Defer actual removal to the existing end-of-tick particle cleanup rather than
        // erasing here, mid-iteration over the same particles vector.
        particle.is_marked_for_deletion = true;
    }
}

void PhysicsSystem::substituteWithParticles(GravitationalBody& original_body,
                                            std::vector<GravitationalBody>& fragments_out,
                                            uint32_t target_fragment_count, uint64_t random_key)
{
    size_t first_new_fragment = fragments_out.size();
    layOutAndPopulateFragments(original_body, target_fragment_count, fragments_out);

    // Each fragment keeps roughly the original's velocity, randomly scaled so the pieces spread out. "Random" means
    // hashed from the body's key and the fragment's number: the same every run.
    uint64_t speed_key = DynamoEngine::combineHash(random_key, RANDOM_PURPOSE_FRAGMENT_SPEED);
    for (size_t i = first_new_fragment; i < fragments_out.size(); ++i)
    {
        uint64_t fragment_number = i - first_new_fragment;
        double speed_scale = DynamoEngine::hashToRange(DynamoEngine::combineHash(speed_key, fragment_number), 0.8, 1.1);
        fragments_out[i].velocity = original_body.velocity * speed_scale;
    }

    original_body.is_marked_for_deletion = true;
}

void PhysicsSystem::substituteWithParticlesFromImpact(GravitationalBody& original_body,
                                                      std::vector<GravitationalBody>& fragments_out,
                                                      uint32_t target_fragment_count,
                                                      const DynamoEngine::Vector2D& impact_point, uint64_t random_key,
                                                      double heat_energy)
{
    const double body_radius = original_body.radius;
    const double original_mass = original_body.mass;

    size_t start_index = fragments_out.size(); // this body's fragments are the ones added after this point

    substituteWithParticles(original_body, fragments_out, target_fragment_count, random_key);

    // Grow radius with distance from the impact point: near-impact fragments stay small and
    // pulverized, far-side fragments stay large and coherent -- keyed off the actual contact
    // point (not the body's own center), so a graze reads differently from a direct hit.
    double total_weighted_volume = 0.0;
    uint64_t size_key = DynamoEngine::combineHash(random_key, RANDOM_PURPOSE_FRAGMENT_SIZE);
    for (size_t i = start_index; i < fragments_out.size(); ++i)
    {
        GravitationalBody& p = fragments_out[i];
        double distance = (p.position - impact_point).magnitude();
        double t = std::clamp(distance / (2.0 * body_radius), 0.0, 1.0);
        uint64_t fragment_number = i - start_index;
        double random_growth =
            DynamoEngine::hashToRange(DynamoEngine::combineHash(size_key, fragment_number), 0.5, 0.9);
        double size_multiplier = 1.0 + t * (IMPACT_SKEW_GROWTH_FACTOR - 1.0) * random_growth;
        p.radius *= size_multiplier;
        total_weighted_volume += p.radius * p.radius * p.radius;
    }

    // Re-normalize mass so the biased fragments still sum to originalMass, weighted by volume
    // (radius^3) to stay consistent with handleAccretion's mass<->radius law.
    for (size_t i = start_index; i < fragments_out.size(); ++i)
    {
        GravitationalBody& p = fragments_out[i];
        p.mass = original_mass * (p.radius * p.radius * p.radius) / total_weighted_volume;
        p.inv_mass = 1.0 / p.mass;
    }

    // The impact's heat: the most per kg at the impact point, SHATTER_FAR_SIDE_HEAT_RATIO of that on the far side
    if (original_body.has_thermodynamics && heat_energy > 0.0)
    {
        auto heat_weight = [&](const GravitationalBody& p)
        {
            double t = std::clamp((p.position - impact_point).magnitude() / (2.0 * body_radius), 0.0, 1.0);
            return 1.0 - (1.0 - SHATTER_FAR_SIDE_HEAT_RATIO) * t;
        };
        double total_weighted_mass = 0.0;
        for (size_t i = start_index; i < fragments_out.size(); ++i)
        {
            total_weighted_mass += std::abs(fragments_out[i].mass) * heat_weight(fragments_out[i]);
        }
        for (size_t i = start_index; i < fragments_out.size(); ++i)
        {
            fragments_out[i].temperature +=
                heat_energy * heat_weight(fragments_out[i]) / (total_weighted_mass * SPECIFIC_HEAT);
        }
    }
}

// --------- GRAVITY --------- //

void PhysicsSystem::prepareLoadedUniverse(UniverseState& universe_state)
{
    m_ticks_since_debris_sort = 0;
    m_sweep_debris_backward = false;

    // The forces the next tick's first half kick expects. recomputeForces ADDS to net_force, so start from zero.
    for (GravitationalBody& body : universe_state.macro_bodies)
    {
        body.net_force = {0.0, 0.0};
    }
    for (GravitationalBody& particle : universe_state.particles)
    {
        particle.net_force = {0.0, 0.0};
    }
    recomputeForces(universe_state, BodyGroup::All); // the ship's gravity too
}

void PhysicsSystem::recomputeForces(UniverseState& universe_state, BodyGroup group)
{
    if (includesPlanetsAndShip(group))
    {
        addGravityOnPlanets(universe_state);
        addGravityBetweenShipAndBodies(universe_state);
    }
    if (includesDebris(group))
    {
        addGravityOnDebris(universe_state);
    }
}

// The gravity force on `body` from `other`, softened so it stays finite up close (`other` feels the opposite)
static DynamoEngine::Vector2D gravityForce(const GravitationalBody& body, const GravitationalBody& other)
{
    if (firstWithinEpsilonOfSecond(body.mass, 0.0) || firstWithinEpsilonOfSecond(other.mass, 0.0))
    {
        return {0.0, 0.0};
    }
    double softening = (body.radius + other.radius) / 2.0;
    DynamoEngine::Vector2D direction = other.position - body.position;
    double distance = sqrt(direction.squareMagnitude() + softening * softening);
    double distance_cubed = distance * distance * distance;
    // direction isn't normalized: its length r is folded into r^3
    return direction * ((GRAVITATIONAL_CONSTANT * body.mass * other.mass) / distance_cubed);
}

void PhysicsSystem::addGravityOnPlanets(UniverseState& universe_state)
{
    std::vector<GravitationalBody>& macro_bodies = universe_state.macro_bodies;
    {
        DynamoEngine::ProfileScope timer(m_profiler, m_profile.planet_gravity, m_profiling_real_tick);
        for (size_t i = 0; i < macro_bodies.size(); i++)
        {
            for (size_t j = i + 1; j < macro_bodies.size(); ++j)
            {
                addGravityBetweenGravBodyPair(macro_bodies[i], macro_bodies[j]);
            }
        }
    }
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.debris_planet_gravity, m_profiling_real_tick);
    for (const GravitationalBody& particle : universe_state.particles)
    {
        for (GravitationalBody& planet : macro_bodies)
        {
            if (!planet.is_force_static)
            {
                planet.net_force -= gravityForce(particle, planet);
            }
        }
    }
}

void PhysicsSystem::addGravityOnDebris(UniverseState& universe_state)
{
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.debris_planet_gravity, m_profiling_real_tick);
    std::vector<GravitationalBody>& particles = universe_state.particles;
    const std::vector<GravitationalBody>& planets = universe_state.macro_bodies;
    // Each particle only changes its own net_force, so the particles can be split between threads in any way
    auto add_planet_gravity_to_particles = [&](size_t begin, size_t end)
    {
        for (size_t i = begin; i < end; ++i)
        {
            GravitationalBody& particle = particles[i];
            if (particle.is_force_static)
            {
                continue;
            }
            for (const GravitationalBody& planet : planets)
            {
                particle.net_force += gravityForce(particle, planet);
            }
        }
    };
    m_worker_pool.runInChunks(particles.size(), add_planet_gravity_to_particles);
    // Debris-debris gravity stays off: every pair is O(n^2) (a grid method is planned instead)
}

void PhysicsSystem::addGravityBetweenShipAndBodies(UniverseState& universe_state)
{
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.ship_gravity, m_profiling_real_tick);
    // Two-way gravity between the ship and every planet (Newton's third law): the same pull acts on both, in
    // opposite directions. The ship is so much lighter than any planet that planets barely notice it.
    if (!universe_state.has_ship)
    {
        return;
    }
    Starship& ship = universe_state.ship;
    DynamoEngine::Vector2D ship_center = ship.center();
    DynamoEngine::Vector2D total_force_on_ship = {0.0, 0.0};

    for (GravitationalBody& body : universe_state.macro_bodies)
    {
        if (firstWithinEpsilonOfSecond(body.mass, 0.0))
        {
            continue;
        }

        // Same softening rule as addGravityBetweenGravBodyPair (half the two sizes), so the pull stays finite up close
        double softening = (ship.halfSize() + body.radius) / 2.0;
        DynamoEngine::Vector2D direction = body.position - ship_center;
        double softened_distance = std::sqrt(direction.squareMagnitude() + softening * softening);
        double softened_distance_cubed = softened_distance * softened_distance * softened_distance;

        // The pull on the ship, toward the planet (direction isn't normalized: its length r is folded into r^3)
        DynamoEngine::Vector2D force =
            direction * (GRAVITATIONAL_CONSTANT * ship.mass() * body.mass / softened_distance_cubed);
        total_force_on_ship += force;
        if (!body.is_force_static)
        {
            body.net_force -= force; // the equal and opposite pull on the planet
        }
    }

    ship.setGravityForce(total_force_on_ship);
}

void PhysicsSystem::addGravityBetweenGravBodyPair(GravitationalBody& first_body, GravitationalBody& second_body)
{
    DynamoEngine::Vector2D force = gravityForce(first_body, second_body);
    if (!first_body.is_force_static)
    {
        first_body.net_force += force;
    }
    if (!second_body.is_force_static)
    {
        second_body.net_force -= force;
    }
}

// --------- GRAVITATIONAL BODY CREATION --------- //

// Fills in a new planet (or a cluster's template body) from where it was aimed and the spawn panel's settings
static inline void populateSpawnedBodyProperties(GravitationalBody& grav_body, const SpawnProperties& spawn_aim,
                                                 const SpawnSettings& spawn_settings)
{
    grav_body.mass = spawn_settings.mass;
    grav_body.inv_mass = 1 / grav_body.mass;
    grav_body.radius = spawn_settings.radius;
    grav_body.position = spawn_aim.world_position;
    grav_body.previous_position = grav_body.position;
    grav_body.velocity = spawn_aim.world_velocity; // 0 unless it was aimed with Shift

    // Type flag
    grav_body.is_macro = true;

    // Property Flags
    grav_body.is_accretable = spawn_settings.is_accretable;
    grav_body.is_bounce = spawn_settings.is_bounce;
    grav_body.is_collidable = !spawn_settings.is_ghost;
    grav_body.is_force_static = spawn_settings.is_force_static;
    grav_body.is_fragment = false;    // not a child of a collision
    grav_body.is_macro_ghost = false; // no spawn setting for it (physics still honors the flag)
    grav_body.is_preview = false;
    grav_body.is_shatterable = spawn_settings.is_shatterable;
    grav_body.is_transient = false;
    grav_body.temperature = spawn_settings.temperature;
    grav_body.has_thermodynamics = spawn_settings.has_thermodynamics;

    // Visual Identifier Flags
    grav_body.is_dust = false;
    grav_body.is_gas = false;
    grav_body.is_grav_star = false;
    grav_body.is_moon = false;
    grav_body.is_planet = true; // Default for now until I implement procedural texture generation.
}

bool PhysicsSystem::makeSpawnPreviewBody(const SpawnProperties& spawn_aim, const SpawnSettings& spawn_settings,
                                         GravitationalBody& body_out) const
{
    // Same refusals as createMacroBody (the particle budget and the planet cap aside: a refused spawn simply won't
    // happen)
    if (spawn_settings.radius <= 1.0 || firstWithinEpsilonOfSecond(spawn_settings.mass, 0.0))
    {
        return false;
    }
    body_out = GravitationalBody();
    populateSpawnedBodyProperties(body_out, spawn_aim, spawn_settings);
    return true;
}

void PhysicsSystem::createMacroBody(UniverseState& universe_state, const SpawnProperties& spawn_aim,
                                    const SpawnSettings& spawn_settings)
{
    std::vector<GravitationalBody>& macro_bodies = universe_state.macro_bodies;
    if (spawn_settings.radius <= 1.0)
    {
        return;
    }
    if (firstWithinEpsilonOfSecond(spawn_settings.mass, 0.0))
    {
        return;
    }
    // The planet cap (planets stay few; their traced lines are sized for at most this many)
    if (macro_bodies.size() >= MACRO_BODY_COUNT_CAP)
    {
        return;
    }
    // Budget: a new macro body might shatter later, so it needs room for all of its fragments up front
    if (!hasRoomForParticles(universe_state, DEFAULT_FRAGMENT_COUNT))
    {
        return;
    }
    universe_state.newest_spawn_id++;
    int new_macro_body_id = universe_state.newest_spawn_id;

    GravitationalBody macro_body;
    macro_body.macro_identifier = new_macro_body_id;

    populateSpawnedBodyProperties(macro_body, spawn_aim, spawn_settings);

    // Now with populated flags, nudge particles out?
    macro_bodies.push_back(macro_body);
}

void PhysicsSystem::createParticleCluster(UniverseState& universe_state, const SpawnProperties& spawn_aim,
                                          const SpawnSettings& spawn_settings)
{
    std::vector<GravitationalBody>& particles = universe_state.particles;
    if (spawn_settings.radius <= 1.0)
    {
        return;
    }
    if (firstWithinEpsilonOfSecond(spawn_settings.mass, 0.0))
    {
        return;
    }

    GravitationalBody macro_body;

    populateSpawnedBodyProperties(macro_body, spawn_aim, spawn_settings);

    // Load limit: refuse the whole cluster rather than add part of it (needs the radius, so it comes after populate)
    if (!hasRoomForParticles(universe_state, survivableFragmentCount(macro_body, DEFAULT_FRAGMENT_COUNT)))
    {
        return;
    }
    // A spawn ID like a planet's: its particles inherit it, so Delete can undo the whole cluster at once
    // (and each cluster gets its own shader seed)
    universe_state.newest_spawn_id++;
    macro_body.macro_identifier = universe_state.newest_spawn_id;
    size_t first_new_particle = particles.size();
    // No loop is running: add them directly
    substituteWithParticles(macro_body, particles, DEFAULT_FRAGMENT_COUNT, bodyRandomKey(universe_state, macro_body));
    for (size_t i = first_new_particle; i < particles.size(); ++i)
    {
        particles[i].is_accretable = spawn_settings.is_accretable;
        particles[i].is_bounce = spawn_settings.is_bounce;
        particles[i].is_collidable = !spawn_settings.is_ghost;
    }
}
// --------- HEAT --------- //

void PhysicsSystem::coolBodies(UniverseState& universe_state)
{
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.heat_cooling, m_profiling_real_tick);
    for (GravitationalBody& body : universe_state.macro_bodies)
    {
        coolTowardSpace(body);
    }
    // Each particle only changes itself, so any split between threads gives the same result
    std::vector<GravitationalBody>& particles = universe_state.particles;
    m_worker_pool.runInChunks(particles.size(),
                              [&particles](size_t begin, size_t end)
                              {
                                  for (size_t i = begin; i < end; ++i)
                                  {
                                      coolTowardSpace(particles[i]);
                                  }
                              });
}

// --------- CLEANUP --------- //

void PhysicsSystem::cleanupParticles(UniverseState& universe_state)
{
    auto& particles = universe_state.particles;

    // 1. Use std::remove_if to move all elements marked for deletion
    //    to the end of the vector. It returns an iterator to the new
    //    end.
    auto new_end = std::remove_if(particles.begin(), particles.end(),
                                  [](const GravitationalBody& p)
                                  {
                                      return p.is_marked_for_deletion || firstWithinEpsilonOfSecond(p.mass, 0.0) ||
                                             p.radius < SURVIVING_PARTICLE_RADIUS_FLOOR;
                                  });

    // 2. Use vector::erase to destroy the elements in the range
    // [new_end, particles.end())
    //    This efficiently shrinks the vector to the correct size.
    particles.erase(new_end, particles.end());
}

void PhysicsSystem::cleanupMacroBodies(UniverseState& universe_state)
{
    auto& particles = universe_state.macro_bodies;

    // 1. Use std::remove_if to move all elements marked for deletion
    //    to the end of the vector. It returns an iterator to the new
    //    end.
    auto new_end = std::remove_if(particles.begin(), particles.end(), [](const GravitationalBody& b)
                                  { return b.is_marked_for_deletion || firstWithinEpsilonOfSecond(b.mass, 0.0); });

    // 2. Use vector::erase to destroy the elements in the range
    // [new_end, particles.end())
    //    This efficiently shrinks the vector to the correct size.
    particles.erase(new_end, particles.end());
}

void PhysicsSystem::adjustShipWhilePlanning(UniverseState& universe_state, const ShipControls& ship_controls,
                                            float frame_seconds)
{
    if (universe_state.has_ship)
    {
        // Turn first: adjustThrottle then points the thrust along the new nose (as applyRotation, applyThrust do)
        universe_state.ship.turn(ship_controls.rotation, frame_seconds);
        universe_state.ship.adjustThrottle(ship_controls.thrust, frame_seconds);
    }
}

void PhysicsSystem::applyShipInputPhysics(UniverseState& universe_state, const ShipControls& ship_controls)
{
    if (!universe_state.has_ship)
    {
        return;
    }
    universe_state.ship.applyRotation(ship_controls);
    universe_state.ship.applyThrust(ship_controls);
}

bool PhysicsSystem::hasRoomForParticles(const UniverseState& universe_state, size_t new_particle_count) const
{
    size_t potential_particles = potentialParticleCount(universe_state);
    return (potential_particles + new_particle_count) <= PARTICLE_COUNT_CAP;
}

size_t PhysicsSystem::potentialParticleCount(const UniverseState& universe_state) const
{
    // A flat DEFAULT_FRAGMENT_COUNT per macro, not survivableFragmentCount: a macro that grows by accretion would
    // raise its exact count after it was budgeted, but it can never raise the flat one
    return liveParticleCount(universe_state) + universe_state.macro_bodies.size() * DEFAULT_FRAGMENT_COUNT;
}

// True if the body's position and velocity are real numbers (not infinity, not NaN = "not a number")
static bool hasFiniteMotion(const GravitationalBody& body)
{
    return std::isfinite(body.position.x_val) && std::isfinite(body.position.y_val) &&
           std::isfinite(body.velocity.x_val) && std::isfinite(body.velocity.y_val);
}

// Safety net: marks every body whose motion has stopped being a real number for deletion, and returns how many.
// Such a body is a bug somewhere upstream (a division by ~0), and it spreads: anything that touches or pulls on it
// turns NaN too. It also wrecks the frame rate: the grid files every NaN position under one cell, and NaN fails the
// "too far apart to touch" test (any comparison with NaN is false), so every NaN pair counts as a contact.
// Deleting them costs a few bodies instead.
static size_t markNonFiniteBodiesForDeletion(std::vector<GravitationalBody>& bodies)
{
    size_t marked = 0;
    for (GravitationalBody& body : bodies)
    {
        if (!body.is_marked_for_deletion && !hasFiniteMotion(body))
        {
            body.is_marked_for_deletion = true;
            marked += 1;
        }
    }
    return marked;
}

void PhysicsSystem::cleanupGravBodies(UniverseState& universe_state)
{
    DynamoEngine::ProfileScope timer(m_profiler, m_profile.cleanup, m_profiling_real_tick);
    size_t non_finite_count = markNonFiniteBodiesForDeletion(universe_state.macro_bodies) +
                              markNonFiniteBodiesForDeletion(universe_state.particles);
    // Said out loud so the bug behind it gets found (real ticks only: predictions run on copies of the same bodies)
    if (non_finite_count > 0 && m_profiling_real_tick)
    {
        std::cerr << "PhysicsSystem: deleted " << non_finite_count
                  << " bodies whose position or velocity was infinite or NaN (a physics bug upstream)\n";
    }
    cleanupMacroBodies(universe_state);
    cleanupParticles(universe_state);
}