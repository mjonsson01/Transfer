// File: Transfer/src/Systems/Physics/MaterialPhysics.cpp
#include "Systems/Physics/MaterialPhysics.hpp"

// Custom Imports
#include "Systems/Physics/PhysicsConstants.hpp"
#include "Systems/Physics/PhysicsSystem.hpp"
#include "Utilities/CustomMathUtilities.hpp"

// Standard Library Imports
#include <algorithm>
#include <cmath>

namespace
{
double temperatureOf(const GravitationalBody& body) { return temperatureFromHeat(body.material, body.heat); }

// Share of relative velocity removed per tick. A freezing liquid thickens to SLUSH_VISCOSITY before it turns solid.
double viscosityOf(const GravitationalBody& body)
{
    if (body.phase == Phase::Gas)
    {
        return GAS_VISCOSITY;
    }
    if (body.isFused)
    {
        return SLUSH_VISCOSITY;
    }
    double liquid_viscosity = materialProperties(body.material).liquid_viscosity;
    return SLUSH_VISCOSITY + (liquid_viscosity - SLUSH_VISCOSITY) * meltedShare(body.material, body.heat);
}

// Newton cooling toward SPACE_TEMPERATURE (slower for bigger bodies), then the phase follows the heat. A particle that
// freezes from a liquid becomes fused.
void coolAndUpdatePhase(GravitationalBody& body)
{
    if (!body.hasThermodynamics)
    {
        return;
    }
    double temperature = temperatureOf(body);
    if (temperature > SPACE_TEMPERATURE && body.radius > 0.0)
    {
        double share = std::min(1.0, PHYSICS_TIME_STEP / (COOLING_SECONDS_PER_RADIUS * body.radius));
        body.heat -= materialProperties(body.material).specific_heat * (temperature - SPACE_TEMPERATURE) * share;
    }

    Phase new_phase = phaseAfterHeatChange(body.material, body.phase, body.heat);
    if (body.isParticle && body.phase == Phase::Liquid && new_phase == Phase::Solid)
    {
        body.isFused = true;
    }
    if (new_phase != Phase::Solid)
    {
        body.isFused = false;
    }
    body.phase = new_phase;
}

// Union-find: the root of i's group
uint32_t findRoot(std::vector<uint32_t>& parent, uint32_t i)
{
    while (parent[i] != i)
    {
        parent[i] = parent[parent[i]]; // halves the path for next time
        i = parent[i];
    }
    return i;
}

// The smaller root wins, so a group's root is always its lowest index, whatever order the joins come in
void joinGroups(std::vector<uint32_t>& parent, uint32_t i, uint32_t j)
{
    uint32_t root_i = findRoot(parent, i);
    uint32_t root_j = findRoot(parent, j);
    parent[std::max(root_i, root_j)] = std::min(root_i, root_j);
}

bool canPromote(const GravitationalBody& particle) { return particle.isFused && !particle.isMarkedForDeletion; }

// Within fluid reach, one material, masses of one sign
bool fuseTogether(const GravitationalBody& a, const GravitationalBody& b)
{
    double reach = FLUID_REACH * (a.radius + b.radius);
    return canPromote(a) && canPromote(b) && a.material == b.material && (a.mass > 0.0) == (b.mass > 0.0) &&
           (b.position - a.position).squareMagnitude() < reach * reach;
}

// A solid body standing in for a fused group: the group's root particle gives its material, flags and spawn ID
GravitationalBody startPromotedBody(const GravitationalBody& root)
{
    GravitationalBody body;
    body.material = root.material;
    body.phase = Phase::Solid;
    body.hasThermodynamics = true;
    body.isAccretable = root.isAccretable;
    body.isBounce = root.isBounce;
    body.isCollidable = root.isCollidable;
    body.isMacro = true;
    body.isShatterable = true; // an ice shard can break again
    body.isPlanet = true;
    body.macroIdentifier = root.macroIdentifier; // Delete removes it with the cluster it came from
    return body;
}
} // namespace

void addHeat(GravitationalBody& body, double energy)
{
    if (!body.hasThermodynamics || firstWithinEpsilonOfSecond(body.mass, 0.0))
    {
        return;
    }
    body.heat += energy / std::abs(body.mass);
}

bool isFluidContact(const GravitationalBody& a, const GravitationalBody& b)
{
    return a.phase != Phase::Solid || b.phase != Phase::Solid;
}

double fluidRestitution(const GravitationalBody& a, const GravitationalBody& b)
{
    if (a.phase == Phase::Gas || b.phase == Phase::Gas)
    {
        return GAS_RESTITUTION;
    }
    return LIQUID_RESTITUTION;
}

bool feelFluidForces(const GravitationalBody& a, const GravitationalBody& b)
{
    if (a.phase == Phase::Liquid && b.phase == Phase::Liquid)
    {
        return true;
    }
    if (a.phase == Phase::Gas && b.phase == Phase::Gas)
    {
        return true;
    }
    return a.isFused && b.isFused && a.material == b.material;
}

void applyFluidForces(GravitationalBody& a, GravitationalBody& b, double time_step)
{
    double touching = a.radius + b.radius;
    double reach = FLUID_REACH * touching;
    DynamoEngine::Vector2D offset = b.position - a.position;
    if (offset.squareMagnitude() >= reach * reach)
    {
        return;
    }
    double m_a = std::abs(a.mass);
    double m_b = std::abs(b.mass);
    if (firstWithinEpsilonOfSecond(m_a, 0.0) || firstWithinEpsilonOfSecond(m_b, 0.0))
    {
        return;
    }
    double reduced_mass = m_a * m_b / (m_a + m_b);
    double distance = offset.magnitude();
    double strength = std::clamp((reach - distance) / (reach - touching), 0.0, 1.0);
    double tick_share = time_step * INV_PHYSICS_TIME_STEP; // 1 with one debris step per tick

    // The momentum that moves from b to a
    double viscosity = 0.5 * (viscosityOf(a) + viscosityOf(b)) * tick_share;
    DynamoEngine::Vector2D impulse = (b.velocity - a.velocity) * (reduced_mass * viscosity * strength);

    if (distance > 1e-8)
    {
        DynamoEngine::Vector2D a_to_b = offset / distance;
        if (a.phase == Phase::Gas)
        {
            // Pressure: pushes apart, harder the hotter and the closer they are
            double temperature = 0.5 * (temperatureOf(a) + temperatureOf(b));
            double push_speed = GAS_PRESSURE_PER_KELVIN * temperature * (1.0 - distance / reach) * time_step;
            impulse -= a_to_b * (reduced_mass * push_speed);
        }
        else if (distance > touching)
        {
            // Cohesion: pulls separated neighbors back together (droplets, not spray)
            double cohesion =
                0.5 * (materialProperties(a.material).liquid_cohesion + materialProperties(b.material).liquid_cohesion);
            impulse += a_to_b * (reduced_mass * cohesion * strength * time_step);
        }
    }
    a.velocity += impulse / m_a;
    b.velocity -= impulse / m_b;
}

void conductHeat(GravitationalBody& a, GravitationalBody& b, double time_step)
{
    double m_a = std::abs(a.mass);
    double m_b = std::abs(b.mass);
    double capacity_a = m_a * materialProperties(a.material).specific_heat;
    double capacity_b = m_b * materialProperties(b.material).specific_heat;
    double share = CONDUCTION_SHARE_PER_TICK * time_step * INV_PHYSICS_TIME_STEP;
    double energy = share * (temperatureOf(a) - temperatureOf(b)) * capacity_a * capacity_b / (capacity_a + capacity_b);
    a.heat -= energy / m_a;
    b.heat += energy / m_b;
}

void PhysicsSystem::updateHeatAndPhases(UniverseState& universe_state)
{
    for (GravitationalBody& body : universe_state.macro_bodies)
    {
        coolAndUpdatePhase(body);
    }
    // Each particle only changes itself, so any split between threads gives the same result
    std::vector<GravitationalBody>& particles = universe_state.particles;
    m_worker_pool.runInChunks(particles.size(),
                              [&particles](size_t begin, size_t end)
                              {
                                  for (size_t i = begin; i < end; ++i)
                                  {
                                      coolAndUpdatePhase(particles[i]);
                                  }
                              });
}

void PhysicsSystem::promoteFusedSolids(UniverseState& universe_state)
{
    std::vector<GravitationalBody>& particles = universe_state.particles;
    if (universe_state.tick_count % PROMOTION_INTERVAL_TICKS != 0 ||
        static_cast<size_t>(std::count_if(particles.begin(), particles.end(), canPromote)) < PROMOTION_MIN_PARTICLES)
    {
        return;
    }
    const uint32_t particle_count = static_cast<uint32_t>(particles.size());

    // 1. Group the fused particles that touch (the grid finds the pairs; the next pair pass rebuilds it anyway)
    particleGrid.build(particles);
    m_group_parent.resize(particle_count);
    for (uint32_t i = 0; i < particle_count; ++i)
    {
        m_group_parent[i] = i;
    }
    std::vector<size_t> candidates;
    for (uint32_t i = 0; i < particle_count; ++i)
    {
        if (!canPromote(particles[i]))
        {
            continue;
        }
        particleGrid.queryCandidates(i, candidates);
        for (size_t j : candidates)
        {
            if (fuseTogether(particles[i], particles[j]))
            {
                joinGroups(m_group_parent, i, static_cast<uint32_t>(j));
            }
        }
    }

    // 2. Each group's size, kept at its root
    m_group_size.assign(particle_count, 0);
    for (uint32_t i = 0; i < particle_count; ++i)
    {
        if (canPromote(particles[i]))
        {
            m_group_size[findRoot(m_group_parent, i)] += 1;
        }
    }

    // 3. Big enough groups become bodies, in root order, while the planet cap and the particle budget allow. Budget:
    //    the new body may shatter into DEFAULT_FRAGMENT_COUNT later, and its group's particles leave (marked
    //    particles still count as live until cleanup, hence `freed`).
    std::vector<GravitationalBody>& macro_bodies = universe_state.macro_bodies;
    const size_t first_new_body = macro_bodies.size();
    m_group_body.assign(particle_count, -1);
    size_t freed = 0;
    for (uint32_t root = 0; root < particle_count; ++root)
    {
        uint32_t group_size = m_group_size[root];
        bool has_room =
            macro_bodies.size() < MAX_MACRO_BODIES &&
            potentialParticleCount(universe_state) + DEFAULT_FRAGMENT_COUNT <= MAX_LIVE_PARTICLES + group_size + freed;
        if (group_size < PROMOTION_MIN_PARTICLES || !has_room)
        {
            continue;
        }
        m_group_body[root] = static_cast<int>(macro_bodies.size());
        macro_bodies.push_back(startPromotedBody(particles[root]));
        freed += group_size;
    }
    if (macro_bodies.size() == first_new_body)
    {
        return;
    }

    // 4. Sum each group into its body: mass, momentum and heat are kept, and the disc covers the same area
    for (uint32_t i = 0; i < particle_count; ++i)
    {
        int body_index = canPromote(particles[i]) ? m_group_body[findRoot(m_group_parent, i)] : -1;
        if (body_index < 0)
        {
            continue;
        }
        GravitationalBody& particle = particles[i];
        GravitationalBody& body = macro_bodies[body_index];
        body.mass += particle.mass;
        body.position += particle.position * particle.mass; // divided by the total mass below
        body.previousPosition += particle.previousPosition * particle.mass;
        body.velocity += particle.velocity * particle.mass;
        body.netForce += particle.netForce;
        body.prevForce += particle.prevForce;
        body.radius += particle.radius * particle.radius; // square-rooted below
        body.heat += particle.heat * std::abs(particle.mass);
        particle.isMarkedForDeletion = true;
    }
    for (size_t b = first_new_body; b < macro_bodies.size(); ++b)
    {
        GravitationalBody& body = macro_bodies[b];
        body.position = body.position / body.mass;
        body.previousPosition = body.previousPosition / body.mass;
        body.velocity = body.velocity / body.mass;
        body.radius = std::sqrt(body.radius);
        body.heat = body.heat / std::abs(body.mass);
        body.invMass = 1.0 / body.mass;
    }
}
