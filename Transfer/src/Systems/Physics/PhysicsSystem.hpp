// File: Transfer/src/Systems/Physics/PhysicsSystem.hpp

#pragma once

// Custom Imports
#include "Core/UIState.hpp"
#include "DynamoEngine/Debug/FrameProfiler.hpp"
#include "DynamoEngine/Math/Vector2.hpp"
#include "DynamoEngine/Physics/Collision2D.hpp"
#include "DynamoEngine/Threading/WorkerPool.hpp"
#include "Systems/Input/PlayerInput.hpp"
#include "Systems/Physics/GravitationalBody.hpp"
#include "Systems/Physics/GravitationalBodyPair.hpp"
#include "Systems/Physics/SpawnSettings.hpp"
#include "Systems/Physics/Trajectories.hpp"
#include "Systems/Physics/UniformParticleGrid.hpp"
#include "Systems/Physics/UniverseState.hpp"
#include "Systems/Physics/VelocityVerletIntegration.hpp"

// Standard Library Imports
#include <algorithm>
struct CollisionInfo
{
    double distance;
    DynamoEngine::Vector2D unit_normal_vector;       // unit normal (from body_a to bodyB)
    DynamoEngine::Vector2D relative_velocity_vector; // vB - vA
    double normal_speed;                             // signed speed along normal vector
    double abs_normal_speed;                         // abs value of signed speed along normal vector
    bool should_collide;
    bool should_blow_up;
    // The body the normal points away from (getCollisionInfo's first argument), so the bounce can reuse the normal
    // instead of working it out again
    const GravitationalBody* body_a = nullptr;
};

class PhysicsSystem
{
  public:
    // Constructor and Destructor
    PhysicsSystem();
    ~PhysicsSystem();

    // Method to update Physics System. Handles all physics interactions and
    // body instantiations for one physics frame
    void advanceUniverseState(UniverseState& universe_state, const ShipControls& ship_controls);
    // Helper method called in the destructor to clear up physics-related
    // contents
    void cleanUp();
    // F5: how long each part of ONE physics tick takes. advanceUniverseState closes a profiler window entry after
    // every tick, so the numbers don't depend on how many ticks a frame runs; after each window of
    // PROFILER_AVERAGING_WINDOW_FRAMES ticks, profiler().takeNewReport() is true and report() has the rows. (The
    // trajectory prediction runs once per frame, not per tick: the F4 overlay's Trajectories row times it.)
    DynamoEngine::FrameProfiler& profiler() { return m_profiler; }
    // This frame's spawn, undo and clear requests (PlayerInput::commands), with the spawn panel's settings
    void updateGravBodyInstantiations(UniverseState& universe_state, const PlayerInput& player_input,
                                      const SpawnSettings& spawn_settings);
    // Planning mode stops time, but W/S and A/D still set up the burn: turns the ship and moves its throttle in REAL
    // time (frame_seconds)
    void adjustShipWhilePlanning(UniverseState& universe_state, const ShipControls& ship_controls, float frame_seconds);
    // For a just-loaded level: computes its forces and restarts the debris sort / sweep rhythm, so a level plays out
    // the same every time it's loaded, however long the game ran before
    void prepareLoadedUniverse(UniverseState& universe_state);
    // Once per FRAME (not per tick). Planning mode: handles the I request, wipes the lines when the universe was
    // edited, and grows them. Outside planning mode: clears them. Defined in Systems/Physics/TrajectoryPrediction.cpp
    // `player_input` gives the I request and the spawn being aimed (for the placement preview)
    void updateTrajectories(float frame_seconds, const UniverseState& universe_state, const PlayerInput& player_input,
                            Trajectories& trajectories, const UIState& ui_state);

  private:
    // Debris contacts are part of the real tick's motion, but not of the trajectory predictions
    enum class DebrisContacts
    {
        Skip,
        Resolve,
    };
    // One tick of motion: the planets and the ship in one step, then the debris in PARTICLE_SUBSTEPS shorter steps
    void integrateUniversePhysics(UniverseState& universe_state, DebrisContacts debris_contacts);
    // One step of `time_step` for the bodies in `group`: half kick, (debris contacts), move, forces, half kick, walls
    void integrateStep(UniverseState& universe_state, BodyGroup group, double time_step,
                       DebrisContacts debris_contacts);
    // With reflective walls: keeps every body (and the ship) inside the world's edges, bouncing them back
    void bounceOffWorldWalls(UniverseState& universe_state, BodyGroup group);
    // How the collision box tells which side of it a body is on: where the body started this physics step
    // (previous_position, set by the Verlet first half: right inside the integrator), or where it was before this
    // tick's collision pass (rememberCollisionBoxSides: the collision push-apart resets previous_position)
    enum class BoxSides
    {
        StartOfStep,
        BeforeCollisions,
    };
    // With a collision box: its edges are walls, from inside and from outside
    void bounceOffCollisionBox(UniverseState& universe_state, BoxSides sides, BodyGroup group);
    // Before the collision pass: where every body is (= which side of the box it ended the last tick on)
    void rememberCollisionBoxSides(const UniverseState& universe_state);
    // Removes the most recently spawned planet or cluster that still exists, with all of its debris (plain Delete)
    void removeNewestSpawn(UniverseState& universe_state);

    // --- Collision Handling ---
    // Top-level collision handler. Makes decisions about the kinds of
    // collisions encountered and dispatches to the subhandlers
    void handleCollisionEvents(UniverseState& universe_state);
    void handleMacroMacroCollisions(UniverseState& universe_state);
    void handleMacroParticleCollisions(UniverseState& universe_state);
    // Debris-debris contacts: builds the grid, then resolves the pairs it finds one after another (each pair sees
    // the pushes of the pairs before it), alternating the sweep direction every tick
    void handleParticleParticleCollisions(UniverseState& universe_state, double time_step);
    // Particle i against the candidates the grid finds for it (in reverse order when `backward`); `candidates` is
    // reused work space
    void resolveContactsOfParticle(size_t i, bool backward, UniverseState& universe_state,
                                   std::vector<size_t>& candidates, double time_step);
    // The player's ship against planets and debris: never overlapping, bouncing with SHIP_RESTITUTION
    void handleShipCollisions(UniverseState& universe_state);
    // Pushes the ship and one body apart along the contact normal, then bounces them if they're still closing.
    // Returns the kinetic energy the bounce absorbed (0 if they weren't closing).
    double resolveShipContact(Starship& ship, GravitationalBody& body, const DynamoEngine::CircleContact& contact);

    void handleDynamicCollision(GravitationalBodyPair& grav_body_pair, const CollisionInfo& collision_info,
                                UniverseState& universe_state);
    // Handles a 'bouncy' (elastic) collision between two touching bodies, given their distance and the unit
    // direction from smaller_body to larger_body (worked out once, by getCollisionInfo)
    void handleElasticCollisions(GravitationalBody& smaller_body, GravitationalBody& larger_body, double distance,
                                 const DynamoEngine::Vector2D& smaller_to_larger);
    // handleDynamicCollision's bounce: hands handleElasticCollisions the distance and direction getCollisionInfo
    // already found (turned around if needed), so they aren't computed again
    void bounceUsingCollisionInfo(GravitationalBody& lighter, GravitationalBody& heavier,
                                  const CollisionInfo& collision_info);
    // `normal_speed`: how fast the two were closing along the line between their centers
    void handleAccretion(GravitationalBodyPair& grav_body_pair, double normal_speed);
    // TODO: Prune? currently uncalled, see updateSystemFrame
    void promoteOversizedParticles(UniverseState& universe_state);
    // Both append the new fragments to `fragments_out`. During collisions that is m_pending_fragments, never the
    // particles vector itself: the collision loops are still walking over (and holding references into) particles.
    // `random_key`: what the fragments' random speeds and sizes are hashed from (bodyRandomKey in PhysicsSystem.cpp),
    // so the same body breaking on the same tick always breaks the same way. `heat_energy`: joules spread over the
    // fragments, most near the impact point (thermodynamics only).
    void substituteWithParticles(GravitationalBody& original_body, std::vector<GravitationalBody>& fragments_out,
                                 uint32_t target_fragment_count, uint64_t random_key);
    void substituteWithParticlesFromImpact(GravitationalBody& original_body,
                                           std::vector<GravitationalBody>& fragments_out,
                                           uint32_t target_fragment_count, const DynamoEngine::Vector2D& impact_point,
                                           uint64_t random_key, double heat_energy);
    // Particles alive now plus fragments waiting to join them (what PARTICLE_COUNT_CAP limits)
    size_t liveParticleCount(const UniverseState& universe_state) const;
    // Live particles plus the worst case still to come: every macro body shattering into DEFAULT_FRAGMENT_COUNT
    size_t potentialParticleCount(const UniverseState& universe_state) const;
    // Checks if there is room for a given number of new particles within the PARTICLE_COUNT_CAP limit
    bool hasRoomForParticles(const UniverseState& universe_state, size_t new_particle_count) const;

    // --- Gravity ---
    // The forces on the bodies in `group`, at their current positions
    void recomputeForces(UniverseState& universe_state, BodyGroup group);
    // Planet-planet gravity, and the debris's pull on the planets
    void addGravityOnPlanets(UniverseState& universe_state);
    // The planets' pull on the debris
    void addGravityOnDebris(UniverseState& universe_state);
    void addGravityBetweenGravBodyPair(GravitationalBody& first_body,
                                       GravitationalBody& second_body); // Calculate and apply gravity between two
                                                                        // gravitational bodies
    // Gravity between the player's ship and every planet, both ways (the ship pulls the gravitational bodies too)
    void addGravityBetweenShipAndBodies(UniverseState& universe_state);

    // --- Gravitational Body Creation Mechanisms ---
    void createMacroBody(UniverseState& universe_state, const SpawnProperties& spawn_aim,
                         const SpawnSettings& spawn_settings); // Creates a Macro Gravitational Body
                                                               // with the user-defined attributes
    void createParticleCluster(UniverseState& universe_state, const SpawnProperties& spawn_aim,
                               const SpawnSettings& spawn_settings);

    // --- Player Physics ---
    void applyShipInputPhysics(UniverseState& universe_state, const ShipControls& ship_controls);
    // --- Heat ---
    // Every body with thermodynamics cools toward space by one tick
    void coolBodies(UniverseState& universe_state);
    // --- Cleanup ---
    void cleanupGravBodies(UniverseState& universe_state);  // calls the subcleaners in succession
    void cleanupParticles(UniverseState& universe_state);   // Clears any Particles from the screen flagged
                                                            // as marked for deletion
    void cleanupMacroBodies(UniverseState& universe_state); // Clears any Macro Bodies from the screen
                                                            // flagged as marked for deletion
    // --- Trajectory prediction (planning mode), defined in Systems/Physics/TrajectoryPrediction.cpp ---
    // Copies the universe into the prediction and starts the paths (one per macro body, plus the ship)
    void startTrajectories(const UniverseState& universe_state, Trajectories& trajectories);
    // Drops the paths and the prediction: back to Idle
    void clearTrajectories(Trajectories& trajectories);
    // True when the real universe no longer matches the one the trace started from (a spawn, a delete, ...)
    bool universeChangedSinceTraceStart(const UniverseState& universe_state) const;
    // The integrator only (no collisions): steps the prediction for this frame's share of ticks, recording points
    void advanceIntegratedTrajectories(float frame_seconds, Trajectories& trajectories);
    // Appends the prediction's current positions to every path
    void recordTrajectoryPoints(Trajectories& trajectories);
    // While a planet is being placed (left button held on the world): predicts where it would go. Restarts whenever
    // the planet changes (the mouse moved), then grows as fast as MAX_PREVIEW_MILLISECONDS_PER_FRAME allows.
    // The preview universe has NO debris (it would make every restart slow): it ignores particle clouds, the traced
    // lines don't.
    void updateSpawnPreviewTrajectory(const UniverseState& universe_state, const PlayerInput& player_input,
                                      const SpawnSettings& spawn_settings, Trajectories& trajectories);
    void clearSpawnPreviewTrajectory(Trajectories& trajectories);
    // Planning mode, while there are no traced lines: predicts where the ship goes (planets + ship, no debris, like
    // the placement preview). Restarts whenever the ship or a planet changes, e.g. the ship is turned or throttled.
    // While a planet is being placed, the placement preview steps the ship too and draws its line instead, so the
    // ship line already bends around the planet; on release, handOverSpawnPreviewToShipPreview carries it on.
    void updateShipPreviewTrajectory(const UniverseState& universe_state, float frame_seconds,
                                     Trajectories& trajectories);
    bool showsShipPreview(const UniverseState& universe_state, const Trajectories& trajectories) const;
    void handOverSpawnPreviewToShipPreview();
    void clearShipPreviewTrajectory(Trajectories& trajectories);
    // The planet a left-button release would spawn right now (defined in PhysicsSystem.cpp next to createMacroBody,
    // built by the same function, so the preview can never disagree with the real spawn). False if none would spawn.
    bool makeSpawnPreviewBody(const SpawnProperties& spawn_aim, const SpawnSettings& spawn_settings,
                              GravitationalBody& body_out) const;

    // --- Data Members ---
    UniformParticleGrid m_particle_grid;

    // Fragments created during this tick's collision passes. Appended to the particles vector only after all three
    // passes are done, so nothing is ever added to particles while a loop is iterating over it.
    std::vector<GravitationalBody> m_pending_fragments;

    // F5 profile: one section per timed part (numbers from m_profiler.addSection, in the constructor)
    DynamoEngine::FrameProfiler m_profiler;
    struct ProfilerSections
    {
        int planet_collisions = 0;
        int planet_debris_collisions = 0;
        int debris_sort = 0;  // reordering the particles by grid cell (once per tick, at its start)
        int debris_grid = 0;  // building the particle grid (once per tick)
        int debris_pairs = 0; // checking and resolving the particle pairs it finds (once per tick)
        int ship_collisions = 0;
        int verlet = 0; // both halves of the Velocity Verlet step (they run on either side of the gravity)
        int planet_gravity = 0;
        int debris_planet_gravity = 0;
        int debris_debris_gravity = 0;
        int ship_gravity = 0;
        int walls_and_box = 0;
        int heat_cooling = 0; // every body with thermodynamics cooling toward space (once per tick)
        int cleanup = 0;
        int whole_tick = 0;
    };
    ProfilerSections m_profile;
    // True only during advanceUniverseState: the predictions run the same functions on copies, and must not be counted
    bool m_profiling_real_tick = false;
    // Real ticks since the debris was last sorted by grid cell (see PARTICLE_SORT_INTERVAL_TICKS)
    int m_ticks_since_debris_sort = 0;
    // Flips every tick: the debris pair pass sweeps the list forward, then backward (handleParticleParticleCollisions)
    bool m_sweep_debris_backward = false;

    // Splits the loops where each body only changes itself between the physics thread and PHYSICS_HELPER_THREADS
    // helpers (Verlet, gravity on debris, walls and box)
    DynamoEngine::WorkerPool m_worker_pool;

    // Where each particle started this tick: its steps leave previous_position where the LAST step started, but drawing
    // interpolates over the whole tick (integrateUniversePhysics puts it back)
    std::vector<DynamoEngine::Vector2D> m_debris_tick_start_positions;

    // rememberCollisionBoxSides: every body's position before this tick's collision pass (empty without a box)
    std::vector<DynamoEngine::Vector2D> m_box_sides_macro_bodies;
    std::vector<DynamoEngine::Vector2D> m_box_sides_particles;

    // Trajectory prediction
    UniverseState m_prediction_universe_state;  // the copy being stepped forward
    UniverseState m_trace_start_universe_state; // the real universe when the trace started, to notice edits
    float m_trace_time_accumulator = 0.0f;      // game seconds the prediction still owes (same idea as Game::run's)
    int m_trace_ticks_done = 0;                 // tracing stops at the horizon

    // Placement preview (its own little prediction, restarted whenever the planet being placed changes)
    UniverseState m_preview_universe_state; // the planets + ship + the planet being placed (always the last body)
    GravitationalBody m_preview_spawn_body; // the planet the preview was started for, to notice when it changes
    UniverseState m_preview_start;          // the preview universe before its first step (for the ship handover)
    int m_preview_ticks_done = 0;
    bool m_has_spawn_preview = false;

    // Ship preview (the same kind of little prediction, for the ship)
    UniverseState m_ship_preview_universe_state; // the planets + ship, being stepped forward
    UniverseState m_ship_preview_start;          // the planets + ship it started from, to notice when they change
    int m_ship_preview_ticks_done = 0;
    bool m_has_ship_preview = false;
    float m_ship_preview_handover_seconds = 0.0f; // > 0: just placed a planet, waiting for it (SPAWN_HANDOVER_SECONDS)
};