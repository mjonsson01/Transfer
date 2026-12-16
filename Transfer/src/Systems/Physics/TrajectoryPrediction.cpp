// File: Transfer/src/Systems/Physics/TrajectoryPrediction.cpp

// PhysicsSystem's trajectory prediction (planning mode). These are PhysicsSystem member functions, declared in
// PhysicsSystem.hpp; they live in their own file to keep PhysicsSystem.cpp readable.
//
// The prediction is a COPY of the universe, stepped with integrateUniversePhysics: exactly the forces and motion of
// the real tick, without collisions. So a line is exactly what the game will do, as long as nothing collides.

#include "Systems/Physics/PhysicsSystem.hpp"

// Custom Imports
#include "Constants/Core/FeatureToggleConstants.hpp"
#include "Constants/Physics/PhysicsTimingConstants.hpp"
#include "Constants/Physics/TrajectoryConstants.hpp"

// Standard Library Imports
#include <chrono>
#include <cmath>

// How many prediction ticks reach the horizon (21600 at 180 s and 120 ticks per second). Rounded, not truncated:
// in float, seconds / (1 / 120) can land just under the whole number (60 s gave 7199.9994), and a cast cuts it down
static const int TRAJECTORY_HORIZON_TICKS =
    static_cast<int>(std::lround(TRAJECTORY_HORIZON_SECONDS * INV_PHYSICS_TIME_STEP));
// The same for the placement preview's shorter horizon (3600 at 30 s)
static const int TRAJECTORY_PREVIEW_HORIZON_TICKS =
    static_cast<int>(std::lround(TRAJECTORY_PREVIEW_HORIZON_SECONDS * INV_PHYSICS_TIME_STEP));

// After a planet is placed (released) in planning mode, the ship preview keeps the placement preview's line for up to
// this long while the real planet arrives from the physics thread, instead of snapping back to the line without it
static const float SPAWN_HANDOVER_SECONDS = 0.5f;

// Exact comparison on purpose: while the game is paused for planning, nothing changes these numbers except an edit
static bool sameVector(const DynamoEngine::Vector2D& a, const DynamoEngine::Vector2D& b)
{
    return a.x_val == b.x_val && a.y_val == b.y_val;
}

// Whether two universes have the same planets and the same ship, as far as a prediction cares. The ship's throttle
// and rotation count too: both can be changed while planning (W/S, A/D), and a prediction holds them.
static bool samePlanetsAndShip(const UniverseState& a, const UniverseState& b)
{
    if (a.macro_bodies.size() != b.macro_bodies.size())
    {
        return false;
    }
    for (size_t i = 0; i < a.macro_bodies.size(); ++i)
    {
        const GravitationalBody& body_a = a.macro_bodies[i];
        const GravitationalBody& body_b = b.macro_bodies[i];
        if (!sameVector(body_a.position, body_b.position) || !sameVector(body_a.velocity, body_b.velocity) ||
            body_a.mass != body_b.mass || body_a.radius != body_b.radius ||
            body_a.is_force_static != body_b.is_force_static)
        {
            return false;
        }
    }
    return a.has_ship == b.has_ship && sameVector(a.ship.center(), b.ship.center()) &&
           sameVector(a.ship.velocity(), b.ship.velocity()) && a.ship.throttle() == b.ship.throttle() &&
           a.ship.rotation() == b.ship.rotation();
}

// The cheap copy both previews step forward: the planets and the ship, and the walls. NO debris, on purpose: a preview
// restarts often (the mouse moves, the ship turns), and debris would make every restart slow (thousands of particles
// to copy and pull). So previews ignore particle clouds; the traced lines (I) include them.
static void copyPlanetsAndShip(const UniverseState& from, UniverseState& to)
{
    to.macro_bodies = from.macro_bodies;
    to.particles.clear();
    to.ship = from.ship;
    to.has_ship = from.has_ship;
    to.world_min_corner = from.world_min_corner; // so the preview bounces too
    to.world_max_corner = from.world_max_corner;
    to.reflective_walls = from.reflective_walls;
    to.has_collision_box = from.has_collision_box;
    to.collision_box_min_corner = from.collision_box_min_corner;
    to.collision_box_max_corner = from.collision_box_max_corner;
}

void PhysicsSystem::updateTrajectories(float frame_seconds, const UniverseState& universe_state,
                                       const PlayerInput& player_input, Trajectories& trajectories,
                                       const UIState& ui_state)
{
    // Leaving planning mode makes the lines vanish: once time runs, they no longer describe the future
    if (!ui_state.getIsPlanning())
    {
        if (trajectories.status != TraceStatus::Idle)
        {
            clearTrajectories(trajectories);
        }
        clearSpawnPreviewTrajectory(trajectories);
        clearShipPreviewTrajectory(trajectories);
        return;
    }

    // The placement preview runs on its own, with or without the traced lines
    if (PREVIEW_INTEGRATED_PATH_GRAV_BODY)
    {
        updateSpawnPreviewTrajectory(universe_state, player_input, ui_state.spawnSettings(), trajectories);
    }

    // I: start a trace from the universe as it is now, or clear the lines that are there
    if (player_input.commands.toggle_trajectories)
    {
        if (trajectories.status == TraceStatus::Idle)
        {
            startTrajectories(universe_state, trajectories);
        }
        else
        {
            clearTrajectories(trajectories);
        }
    }

    // Any edit (a spawn, a delete, turning the ship...) makes the lines wrong: wipe them and wait for I again
    if (trajectories.status != TraceStatus::Idle && universeChangedSinceTraceStart(universe_state))
    {
        clearTrajectories(trajectories);
    }

    // No traced lines: the ship's own preview shows where the burn goes. With them, the traced ship line already does.
    if (trajectories.status == TraceStatus::Idle)
    {
        if (PREVIEW_INTEGRATED_PATH_SHIP)
        {
            updateShipPreviewTrajectory(universe_state, frame_seconds, trajectories);
        }
        return; // no lines: waiting for I
    }
    clearShipPreviewTrajectory(trajectories);

    trajectories.clock += frame_seconds; // keeps running after Finished, so the newest points still fade in
    advanceIntegratedTrajectories(frame_seconds, trajectories);
}

void PhysicsSystem::startTrajectories(const UniverseState& universe_state, Trajectories& trajectories)
{
    // The ship keeps its current throttle: the line shows where it goes if you hold this burn
    m_prediction_universe_state = universe_state;
    m_trace_start_universe_state = universe_state;
    m_trace_time_accumulator = 0.0f;
    m_trace_ticks_done = 0;

    trajectories.status = TraceStatus::Tracing;
    trajectories.clock = 0.0f;
    trajectories.predicted_seconds = 0.0f;
    trajectories.trace_id += 1;
    trajectories.macro_body_paths.assign(universe_state.macro_bodies.size(), TracedPath());
    trajectories.ship_path.clear();
    recordTrajectoryPoints(trajectories); // every line starts where its body is now
}

void PhysicsSystem::clearTrajectories(Trajectories& trajectories)
{
    trajectories.status = TraceStatus::Idle;
    trajectories.clock = 0.0f;
    trajectories.predicted_seconds = 0.0f;
    trajectories.macro_body_paths.clear();
    trajectories.ship_path.clear();

    // Hand back the copies' memory (up to ~3 MB each with a full particle budget)
    m_prediction_universe_state = UniverseState();
    m_trace_start_universe_state = UniverseState();
}

bool PhysicsSystem::universeChangedSinceTraceStart(const UniverseState& universe_state) const
{
    const UniverseState& start = m_trace_start_universe_state;

    if (universe_state.particles.size() != start.particles.size())
    {
        return true;
    }
    return !samePlanetsAndShip(universe_state, start);
}

void PhysicsSystem::advanceIntegratedTrajectories(float frame_seconds, Trajectories& trajectories)
{
    if (trajectories.status != TraceStatus::Tracing)
    {
        return;
    }

    // Same accumulator idea as Game::run, at TRAJECTORY_TRACE_SPEED, capped so one slow frame can't snowball
    m_trace_time_accumulator += frame_seconds * TRAJECTORY_TRACE_SPEED;
    const float max_backlog = MAX_TRACE_TICKS_PER_FRAME * PHYSICS_TIME_STEP;
    if (m_trace_time_accumulator > max_backlog)
    {
        m_trace_time_accumulator = max_backlog;
    }

    // The time budget keeps the frame rate smooth in heavy scenes (thousands of debris particles make every tick
    // expensive): when this frame's share is used up, the rest waits for the next frame and the lines grow slower
    const std::chrono::steady_clock::time_point started = std::chrono::steady_clock::now();
    while (m_trace_time_accumulator >= PHYSICS_TIME_STEP && m_trace_ticks_done < TRAJECTORY_HORIZON_TICKS)
    {
        integrateUniversePhysics(m_prediction_universe_state, DebrisContacts::Skip); // no collisions, no controls
        m_trace_time_accumulator -= PHYSICS_TIME_STEP;
        m_trace_ticks_done += 1;
        if (m_trace_ticks_done % TRAJECTORY_TICKS_PER_POINT == 0)
        {
            recordTrajectoryPoints(trajectories);
        }

        std::chrono::duration<double, std::milli> spent = std::chrono::steady_clock::now() - started;
        if (spent.count() >= MAX_TRACE_MILLISECONDS_PER_FRAME)
        {
            break;
        }
    }

    trajectories.predicted_seconds = m_trace_ticks_done * PHYSICS_TIME_STEP;
    if (m_trace_ticks_done >= TRAJECTORY_HORIZON_TICKS)
    {
        trajectories.status = TraceStatus::Finished;
    }
}

void PhysicsSystem::recordTrajectoryPoints(Trajectories& trajectories)
{
    // Path i belongs to macro body i: the prediction never collides or cleans up, so no body moves in the list
    const std::vector<GravitationalBody>& macro_bodies = m_prediction_universe_state.macro_bodies;
    for (size_t i = 0; i < macro_bodies.size(); ++i)
    {
        trajectories.macro_body_paths[i].push_back({macro_bodies[i].position, trajectories.clock});
    }
    if (m_prediction_universe_state.has_ship) // no ship, no ship line
    {
        trajectories.ship_path.push_back({m_prediction_universe_state.ship.center(), trajectories.clock});
    }
}

void PhysicsSystem::updateSpawnPreviewTrajectory(const UniverseState& universe_state, const PlayerInput& player_input,
                                                 const SpawnSettings& spawn_settings, Trajectories& trajectories)
{
    GravitationalBody body;
    const bool is_aiming_planet = player_input.is_aiming_spawn && !player_input.spawn_aim.is_cluster;
    if (!is_aiming_planet || !makeSpawnPreviewBody(player_input.spawn_aim, spawn_settings, body))
    {
        // Just released: the planet spawns. The ship preview carries on from where this one got, with the planet in.
        if (player_input.commands.spawn && m_has_spawn_preview &&
            showsShipPreview(m_preview_universe_state, trajectories))
        {
            handOverSpawnPreviewToShipPreview();
        }
        clearSpawnPreviewTrajectory(trajectories); // not placing a planet (or none would spawn)
        return;
    }

    // A different planet than last frame (moved, new velocity, other size or mass...): start again from the beginning
    const GravitationalBody& last = m_preview_spawn_body;
    // (or the ship was throttled or turned while planning: the preview's ship keeps the burn it started with)
    bool changed = !m_has_spawn_preview || !sameVector(body.position, last.position) ||
                   !sameVector(body.velocity, last.velocity) || body.mass != last.mass || body.radius != last.radius ||
                   body.is_force_static != last.is_force_static ||
                   universe_state.ship.throttle() != m_preview_universe_state.ship.throttle() ||
                   universe_state.ship.rotation() != m_preview_universe_state.ship.rotation();
    if (changed)
    {
        // The planets and the ship, plus the planet being placed (no debris: see copyPlanetsAndShip)
        copyPlanetsAndShip(universe_state, m_preview_universe_state);
        m_preview_universe_state.macro_bodies.push_back(body);
        m_preview_start = m_preview_universe_state; // before any step: what the real universe will be once it spawns
        m_preview_spawn_body = body;
        m_preview_ticks_done = 0;
        m_has_spawn_preview = true;
        trajectories.spawn_preview_path.clear();
        trajectories.spawn_preview_path.push_back({body.position, 0.0f});

        // The ship line comes from this prediction while placing (the ship feels the new planet): the ship preview's
        // own prediction stops (see updateShipPreviewTrajectory)
        trajectories.ship_preview_path.clear();
        m_ship_preview_universe_state = UniverseState();
        m_ship_preview_start = UniverseState();
        m_has_ship_preview = false;
        if (showsShipPreview(universe_state, trajectories))
        {
            trajectories.ship_preview_path.push_back({universe_state.ship.center(), 0.0f});
        }
    }
    const bool records_ship = showsShipPreview(universe_state, trajectories);

    // No speed limit, only the time budget: the line appears as fast as the frame allows
    const std::chrono::steady_clock::time_point started = std::chrono::steady_clock::now();
    while (m_preview_ticks_done < TRAJECTORY_PREVIEW_HORIZON_TICKS)
    {
        integrateUniversePhysics(m_preview_universe_state, DebrisContacts::Skip);
        m_preview_ticks_done += 1;
        if (m_preview_ticks_done % TRAJECTORY_TICKS_PER_POINT == 0)
        {
            trajectories.spawn_preview_path.push_back({m_preview_universe_state.macro_bodies.back().position, 0.0f});
            if (records_ship)
            {
                trajectories.ship_preview_path.push_back({m_preview_universe_state.ship.center(), 0.0f});
            }
        }

        std::chrono::duration<double, std::milli> spent = std::chrono::steady_clock::now() - started;
        if (spent.count() >= MAX_PREVIEW_MILLISECONDS_PER_FRAME)
        {
            break;
        }
    }
    trajectories.preview_predicted_seconds = m_preview_ticks_done * PHYSICS_TIME_STEP;
}

void PhysicsSystem::clearSpawnPreviewTrajectory(Trajectories& trajectories)
{
    if (!m_has_spawn_preview)
    {
        return;
    }
    trajectories.spawn_preview_path.clear();
    trajectories.preview_predicted_seconds = 0.0f;
    m_preview_universe_state = UniverseState();
    m_preview_start = UniverseState();
    m_has_spawn_preview = false;
}

bool PhysicsSystem::showsShipPreview(const UniverseState& universe_state, const Trajectories& trajectories) const
{
    return PREVIEW_INTEGRATED_PATH_SHIP && universe_state.has_ship && trajectories.status == TraceStatus::Idle;
}

void PhysicsSystem::handOverSpawnPreviewToShipPreview()
{
    // Where the placement preview started: the planets and the ship, plus the new planet (last, like a real spawn).
    // Its own copy, not the real universe: the real planet may already be in it this frame, or not yet.
    m_ship_preview_start = m_preview_start;
    // ...and how far it got: the ship preview's line (already drawn from it) just keeps growing
    m_ship_preview_universe_state = m_preview_universe_state;
    m_ship_preview_ticks_done = m_preview_ticks_done;
    m_has_ship_preview = true;
    m_ship_preview_handover_seconds = SPAWN_HANDOVER_SECONDS;
}

void PhysicsSystem::updateShipPreviewTrajectory(const UniverseState& universe_state, float frame_seconds,
                                                Trajectories& trajectories)
{
    if (!universe_state.has_ship)
    {
        clearShipPreviewTrajectory(trajectories);
        return;
    }
    if (m_has_spawn_preview)
    {
        return; // placing a planet: the placement preview draws the ship line (updateSpawnPreviewTrajectory)
    }

    // Just handed over from a placement: keep the line while the real planet is on its way. Once it is in (the
    // universe matches the start), or the wait is over (e.g. the spawn was refused), the usual check below takes over.
    if (m_ship_preview_handover_seconds > 0.0f)
    {
        m_ship_preview_handover_seconds -= frame_seconds;
        if (samePlanetsAndShip(universe_state, m_ship_preview_start))
        {
            m_ship_preview_handover_seconds = 0.0f;
        }
    }

    // The ship was turned or throttled (or a planet changed): start again from the beginning
    const bool waiting_for_planet = m_ship_preview_handover_seconds > 0.0f;
    if (!m_has_ship_preview || (!waiting_for_planet && !samePlanetsAndShip(universe_state, m_ship_preview_start)))
    {
        copyPlanetsAndShip(universe_state, m_ship_preview_universe_state);
        copyPlanetsAndShip(universe_state, m_ship_preview_start);
        m_ship_preview_ticks_done = 0;
        m_has_ship_preview = true;
        trajectories.ship_preview_path.clear();
        trajectories.ship_preview_path.push_back({universe_state.ship.center(), 0.0f});
    }

    // Like the placement preview: no speed limit, only its own time budget
    const std::chrono::steady_clock::time_point started = std::chrono::steady_clock::now();
    while (m_ship_preview_ticks_done < TRAJECTORY_PREVIEW_HORIZON_TICKS)
    {
        integrateUniversePhysics(m_ship_preview_universe_state, DebrisContacts::Skip);
        m_ship_preview_ticks_done += 1;
        if (m_ship_preview_ticks_done % TRAJECTORY_TICKS_PER_POINT == 0)
        {
            trajectories.ship_preview_path.push_back({m_ship_preview_universe_state.ship.center(), 0.0f});
        }

        std::chrono::duration<double, std::milli> spent = std::chrono::steady_clock::now() - started;
        if (spent.count() >= MAX_PREVIEW_MILLISECONDS_PER_FRAME)
        {
            break;
        }
    }
}

void PhysicsSystem::clearShipPreviewTrajectory(Trajectories& trajectories)
{
    trajectories.ship_preview_path.clear(); // always: while placing a planet, the placement preview fills it
    if (!m_has_ship_preview)
    {
        return;
    }
    m_ship_preview_universe_state = UniverseState();
    m_ship_preview_start = UniverseState();
    m_has_ship_preview = false;
    m_ship_preview_handover_seconds = 0.0f;
}
