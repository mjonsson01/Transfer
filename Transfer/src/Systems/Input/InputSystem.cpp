// File: Transfer/src/Systems/Input/InputSystem.cpp

// Custom Includes
#include "Systems/Input/InputSystem.hpp"

#include "Camera/CameraLimits.hpp"
#include "Camera/CameraTransform.hpp"
#include "Camera/ShipCamera.hpp"
#include "Constants/Camera/CameraConstants.hpp"
#include "Constants/Scenes/UserGravBodySpawnPresetConstants.hpp"
#include "Scenes/TransferScenes.hpp"
#include "Utilities/CustomMathUtilities.hpp"

// SDL Includes
#include <SDL3/SDL_init.h>
#include <SDL3/SDL_scancode.h>

// Standard Library Includes
#include <algorithm>
#include <cmath>

// Blank namespace helper functions
namespace
{
// The top-row number keys, one per spawn preset
constexpr SDL_Scancode SPAWN_PRESET_KEYS[SPAWN_PRESET_COUNT] = {SDL_SCANCODE_1, SDL_SCANCODE_2, SDL_SCANCODE_3,
                                                                SDL_SCANCODE_4};

void requestShutdown(GameState& game_state)
{
    game_state.setPlaying(false);
    game_state.setIsShuttingDownAudioSystem(true);
}
// Scrolling moves the target; the zoom itself eases toward it every frame, so a mouse wheel's whole notches don't
// jump the view. The easing is done on log(zoom), so zooming in and out feel the same at every scale, and depends
// on time rather than frames, so it settles equally fast at any frame rate.
void zoomAroundCursor(CameraState& camera_state, float scroll, DynamoEngine::Vector2D mouse_position,
                      float frame_seconds)
{
    if (!firstWithinEpsilonOfSecond(scroll, 0.0))
    {
        camera_state.target_zoom = std::clamp(camera_state.target_zoom * std::pow(1.1, scroll), MIN_ZOOM, MAX_ZOOM);
    }
    if (camera_state.zoom == camera_state.target_zoom)
    {
        return;
    }

    DynamoEngine::Vector2D world_under_cursor = screenToWorldCoordinates(mouse_position, camera_state);

    const double ease = 1.0 - std::exp(-frame_seconds / CAMERA_ZOOM_SMOOTHING_SECONDS);
    const double log_zoom = std::lerp(std::log(camera_state.zoom), std::log(camera_state.target_zoom), ease);
    camera_state.zoom = std::exp(log_zoom);
    // Close enough to see no difference: land on the target instead of creeping toward it forever
    if (std::abs(log_zoom - std::log(camera_state.target_zoom)) < 1e-4)
    {
        camera_state.zoom = camera_state.target_zoom;
    }

    camera_state.offset = mouse_position / camera_state.zoom - world_under_cursor;
}
void panCamera(CameraState& camera_state, DynamoEngine::Vector2D screen_delta)
{
    camera_state.offset += screen_delta / camera_state.zoom;
}

// Where the ship is drawn this frame: between its last two physics positions, like the renderer draws it (Starship
// vertex shader), so a view that follows it doesn't jitter
DynamoEngine::Vector2D shipDrawnCenter(const Starship& ship, double render_alpha)
{
    return ship.center() - ship.movementThisTick() * (1.0 - render_alpha);
}

// C: follow the ship, or let the camera go and leave it where it is. Following needs a ship inside the world.
void toggleShipCamera(CameraState& camera_state, UIState& ui_state, const UniverseState& universe_state,
                      DynamoEngine::Vector2D ship_center)
{
    if (camera_state.follow_ship)
    {
        camera_state.follow_ship = false;
        ui_state.showCameraMessage("Camera: Free");
        return;
    }
    if (!universe_state.has_ship)
    {
        ui_state.showCameraMessage("Camera: no starship");
        return;
    }
    // TODO (Marco to decide): what to do when the ship is outside the world. For now the camera stays free.
    if (!isInsideWorld(ship_center, universe_state.world_min_corner, universe_state.world_max_corner))
    {
        ui_state.showCameraMessage("Camera: Starship out of bounds");
        return;
    }
    camera_state.follow_ship = true;
    camera_state.ship_follow_gap = viewCenter(camera_state) - ship_center; // closed over the next frames: a glide
    camera_state.ship_lead_points = {0.0, 0.0};                            // grows in as the look-ahead eases
    ui_state.showCameraMessage("Camera: Starship");
}

// Panning by hand lets go of the ship
void letGoOfShip(CameraState& camera_state, UIState& ui_state)
{
    if (camera_state.follow_ship)
    {
        camera_state.follow_ship = false;
        ui_state.showCameraMessage("Camera: Free");
    }
}

} // namespace

InputSystem::InputSystem()
{
    // Initialize input system variables if needed
    SDL_InitSubSystem(SDL_INIT_EVENTS);
}

InputSystem::~InputSystem() {}

// --- SYSTEM-LEVEL METHOD --- //
void InputSystem::processSystemInputFrame(GameState& game_state, UIState& ui_state, DynamoEngine::SceneManager& scenes,
                                          PlayerInput& player_input, float frame_seconds)
{
    m_input.beginInputFrame();
    m_frame_events.clear(); // Clear the last frame's events
    m_intake.pollEvents(m_frame_events);

    for (const DynamoEngine::InputEvent& event : m_frame_events)
    {
        trackDragAnchor(event);
        m_input.applyInputEvent(event);

        if (event.type == DynamoEngine::InputEventType::WindowResize)
        {
            CameraState& camera_state = game_state.getCameraStateMutable();
            camera_state.window_width = static_cast<float>(event.window_width);
            camera_state.window_height = static_cast<float>(event.window_height);
        }
    }
    if (m_input.quitRequested() || ui_state.getQuitRequested()) // the window closed, or Quit Transfer was clicked
    {
        requestShutdown(game_state);
        return;
    }
    // The current scene's UI gets the mouse first; the game only acts on what the UI didn't take
    DynamoEngine::Scene& scene = scenes.currentScene();
    const DynamoEngine::UIInputResult ui_result = updateSceneUI(scene.ui(), game_state.getCameraState(), frame_seconds);

    // One-frame requests last exactly one frame: start every frame with none
    player_input.commands = PlayerCommands();

    const bool runs_simulation = scene.settings().runs_simulation;
    if (runs_simulation)
    {
        updateCamera(game_state, ui_state, frame_seconds);
        updateSpawnPresets(ui_state, frame_seconds);
        translateGameInputs(game_state, ui_state, scenes, player_input, ui_result.pointer_captured);
    }
    else
    {
        cancelSpawnPresetHold(ui_state);
        translateMenuInputs(ui_state, scenes);
    }

    // A see-through preview follows the cursor while a spawn button is held down on the world (not on the UI):
    // left = the planet, right = the cluster's particles. If both are held, left wins (one preview at a time).
    const bool on_world = runs_simulation && !ui_result.pointer_captured;
    const bool aiming_planet = on_world && m_input.isMouseButtonDown(DynamoEngine::MouseButton::Left);
    const bool aiming_cluster =
        on_world && m_input.isMouseButtonDown(DynamoEngine::MouseButton::Right) && !aiming_planet;
    player_input.is_aiming_spawn = aiming_planet || aiming_cluster;
    if (player_input.is_aiming_spawn)
    {
        player_input.spawn_aim = aimSpawn(aiming_cluster, m_input.isShiftDown(), game_state.getCameraState());
    }
}

SpawnProperties InputSystem::aimSpawn(bool is_cluster, bool with_velocity, const CameraState& camera_state) const
{
    // Screen positions as doubles first: the world math is done in doubles
    const DynamoEngine::Vector2D cursor = m_input.mousePosition();
    const DynamoEngine::Vector2D drag_start = m_mouse_drag_anchor;

    SpawnProperties aim;
    aim.is_cluster = is_cluster;
    aim.with_velocity = with_velocity;
    if (with_velocity)
    {
        aim.world_position = screenToWorldCoordinates(drag_start, camera_state);
        aim.world_velocity = (cursor - drag_start) / camera_state.zoom; // the drag, in world units per second
    }
    else
    {
        aim.world_position = screenToWorldCoordinates(cursor, camera_state);
    }
    return aim;
}

DynamoEngine::UIInputResult InputSystem::updateSceneUI(DynamoEngine::UIRoot& ui, const CameraState& camera_state,
                                                       float frame_seconds)
{
    ui.setWindowSize({camera_state.window_width, camera_state.window_height});
    ui.updateElements(frame_seconds); // lays everything out for this window size, then e.g. refreshes the FPS text
    return ui.processInput(m_input);
}

void InputSystem::trackDragAnchor(const DynamoEngine::InputEvent& event)
{
    using DynamoEngine::InputEventType;
    using DynamoEngine::MouseButton;
    bool is_first_button_of_drag = event.type == InputEventType::MouseButtonDown && !m_input.isAnyMouseButtonDown();
    bool is_shift_press = event.type == InputEventType::KeyDown && !event.is_repeat &&
                          (event.key == SDL_SCANCODE_LSHIFT || event.key == SDL_SCANCODE_RSHIFT);
    bool is_creation_drag_active =
        m_input.isMouseButtonDown(MouseButton::Left) || m_input.isMouseButtonDown(MouseButton::Right);

    if (is_first_button_of_drag)
    {
        m_mouse_drag_anchor = event.mouse_position;
    }
    else if (is_shift_press && is_creation_drag_active)
    {
        m_mouse_drag_anchor = m_input.mousePosition(); // pressing shift mid-drag re-anchors the velocity arrow
    }
}
// --- CAMERA UPDATE --- //
void InputSystem::updateCamera(GameState& game_state, UIState& ui_state, float frame_seconds)
{
    using DynamoEngine::MouseButton;
    CameraState& camera_state = game_state.getCameraStateMutable();
    const UniverseState& universe_state = game_state.getUniverseState();
    const DynamoEngine::Vector2D mouse_position = m_input.mousePosition(); // Camera math uses doubles
    float scroll = m_input.mouseScrollDeltaThisFrame();
    ui_state.tickCameraMessage(frame_seconds);

    // Where the ship is on screen right now: the universe and alpha are still last frame's, the ones it was drawn with
    DynamoEngine::Vector2D ship_center = {0.0, 0.0};
    if (universe_state.has_ship)
    {
        ship_center = shipDrawnCenter(universe_state.ship, game_state.getAlpha());
    }
    if (m_input.wasKeyPressed(SDL_SCANCODE_C))
    {
        toggleShipCamera(camera_state, ui_state, universe_state, ship_center);
    }

    // Following: zoom around the ship, so it stays put on screen
    DynamoEngine::Vector2D zoom_anchor = mouse_position;
    if (camera_state.follow_ship)
    {
        zoom_anchor = worldToScreenCoordinates(ship_center, camera_state);
    }
    const double zoom_before = camera_state.zoom;
    zoomAroundCursor(camera_state, scroll, zoom_anchor, frame_seconds);
    if (camera_state.follow_ship && camera_state.zoom != zoom_before)
    {
        // The gap is in world units: re-measure it at the new zoom (the lead is in screen points, so it stays)
        const DynamoEngine::Vector2D lead_world = camera_state.ship_lead_points / camera_state.zoom;
        camera_state.ship_follow_gap = viewCenter(camera_state) - ship_center - lead_world;
    }

    // Middle-mouse pan: the engine already sums this frame's motion, so no "previous position" bookkeeping
    if (m_input.isMouseButtonDown(MouseButton::Middle))
    {
        const DynamoEngine::Vector2D mouse_move = m_input.mousePositionDeltaThisFrame();
        if (mouse_move.x_val != 0.0 || mouse_move.y_val != 0.0)
        {
            letGoOfShip(camera_state, ui_state);
        }
        panCamera(camera_state, mouse_move);
    }

    // Arrow keys pan too (trackpads have no middle button). A drag moves the world WITH the mouse, so looking right
    // means moving the world left: the screen delta is the opposite of the arrow's direction.
    DynamoEngine::Vector2D arrow_direction = {0.0, 0.0};
    if (m_input.isKeyDown(SDL_SCANCODE_RIGHT))
        arrow_direction.x_val += 1.0;
    if (m_input.isKeyDown(SDL_SCANCODE_LEFT))
        arrow_direction.x_val -= 1.0;
    if (m_input.isKeyDown(SDL_SCANCODE_DOWN))
        arrow_direction.y_val += 1.0;
    if (m_input.isKeyDown(SDL_SCANCODE_UP))
        arrow_direction.y_val -= 1.0;
    if (arrow_direction.x_val != 0.0 || arrow_direction.y_val != 0.0)
    {
        // The speed is in UI points per second: it grows with the window like the UI does, so panning across the
        // screen takes the same time on a small window and a big one
        const double window_scale =
            DynamoEngine::UIRoot::fitScale({camera_state.window_width, camera_state.window_height});
        const double pan_speed = CAMERA_KEY_PAN_SPEED * window_scale;
        letGoOfShip(camera_state, ui_state);
        panCamera(camera_state, arrow_direction * (-pan_speed * frame_seconds));
    }

    // (While following, followShip moves the camera later this frame, with this frame's universe)

    camera_state.debug_view_push_back =
        keepViewInsideWorld(camera_state, universe_state.world_min_corner, universe_state.world_max_corner);
}

void InputSystem::followShip(GameState& game_state, UIState& ui_state, float frame_seconds)
{
    CameraState& camera_state = game_state.getCameraStateMutable();
    if (!camera_state.follow_ship)
    {
        return;
    }
    const UniverseState& universe_state = game_state.getUniverseState();
    // The ship flew out of the world (or is gone): let go of it. TODO (Marco to decide): out-of-bounds behavior.
    if (!universe_state.has_ship)
    {
        letGoOfShip(camera_state, ui_state);
        return;
    }
    const DynamoEngine::Vector2D ship_center = shipDrawnCenter(universe_state.ship, game_state.getAlpha());
    if (!isInsideWorld(ship_center, universe_state.world_min_corner, universe_state.world_max_corner))
    {
        camera_state.follow_ship = false;
        ui_state.showCameraMessage("Camera: Starship out of bounds");
        return;
    }

    // The look-ahead follows how fast the ship moves ON SCREEN: its velocity, times the simulation speed (stopped
    // while planning), times the zoom
    double simulation_speed = ui_state.getEffectiveSimulationSpeed();
    if (ui_state.getIsPlanning())
    {
        simulation_speed = 0.0;
    }
    const DynamoEngine::Vector2D screen_velocity =
        universe_state.ship.velocity() * (simulation_speed * camera_state.zoom);
    const double max_lead_points =
        CAMERA_MAX_LEAD_SHARE * std::min(camera_state.window_width, camera_state.window_height) / 2.0;
    const DynamoEngine::Vector2D target_lead = targetLead(screen_velocity, CAMERA_LOOK_AHEAD_SECONDS, max_lead_points);
    // Ease the lead toward its target: the same shrinking as the gap, applied to how far the lead is from the target
    camera_state.ship_lead_points = target_lead + closeFollowGap(camera_state.ship_lead_points - target_lead,
                                                                 frame_seconds, CAMERA_LEAD_SMOOTHING_SECONDS);

    camera_state.ship_follow_gap =
        closeFollowGap(camera_state.ship_follow_gap, frame_seconds, CAMERA_FOLLOW_SMOOTHING_SECONDS);
    centerViewOn(camera_state,
                 ship_center + camera_state.ship_follow_gap + camera_state.ship_lead_points / camera_state.zoom);
    camera_state.debug_view_push_back =
        keepViewInsideWorld(camera_state, universe_state.world_min_corner, universe_state.world_max_corner);
}

void InputSystem::translateMenuInputs(const UIState& ui_state, DynamoEngine::SceneManager& scenes)
{
    if (m_input.wasKeyPressed(SDL_SCANCODE_ESCAPE))
    {
        // From the pause menu: back to the scene that was paused. From the start menu: into the game.
        bool is_paused = scenes.currentSceneId() == TransferScene::Pause;
        scenes.requestSwitch(is_paused ? ui_state.getResumeScene() : TransferScene::Game);
    }
}

void InputSystem::translateGameInputs(GameState& game_state, UIState& ui_state, DynamoEngine::SceneManager& scenes,
                                      PlayerInput& player_input, bool pointer_captured)
{
    using DynamoEngine::MouseButton;

    PlayerCommands& commands = player_input.commands;

    // Delete / Backspace: undo the newest spawn; with Shift: clear everything. Once per tap.
    if (m_input.wasKeyPressed(SDL_SCANCODE_BACKSPACE) || m_input.wasKeyPressed(SDL_SCANCODE_DELETE))
    {
        if (m_input.isShiftDown())
        {
            commands.clear_all_bodies = true;
        }
        else
        {
            commands.undo_newest_spawn = true;
        }
        return;
    }
    if (m_input.wasKeyPressed(SDL_SCANCODE_ESCAPE))
    {
        ui_state.setResumeScene(scenes.currentSceneId()); // the pause menu returns here
        scenes.requestSwitch(TransferScene::Pause);
        return;
    }

    // Starship controls: each pair counts only when exactly one of its two keys is held
    bool w_down = m_input.isKeyDown(SDL_SCANCODE_W);
    bool s_down = m_input.isKeyDown(SDL_SCANCODE_S);
    bool a_down = m_input.isKeyDown(SDL_SCANCODE_A);
    bool d_down = m_input.isKeyDown(SDL_SCANCODE_D);
    player_input.ship.thrust = (w_down != s_down) ? (w_down ? 1 : -1) : 0;
    player_input.ship.rotation = (a_down != d_down) ? (a_down ? 1 : -1) : 0;

    // Spawning happens on release, on the world (not on the UI): left = planet, right = particle cluster (left wins
    // if both). Shift gives it an initial velocity.
    bool left_released = m_input.wasMouseButtonReleased(MouseButton::Left);
    bool right_released = m_input.wasMouseButtonReleased(MouseButton::Right);
    if (!pointer_captured && (left_released || right_released))
    {
        commands.spawn = true;
        commands.spawn_aim = aimSpawn(!left_released, m_input.isShiftDown(), game_state.getCameraState());
    }

    // F3: show or hide the debug overlay (hitboxes)
    if (m_input.wasKeyPressed(SDL_SCANCODE_F3))
    {
        ui_state.setRenderDebug(!ui_state.getRenderDebug());
    }
    // F4: the frame profiler (each system); F5: the physics profiler (each part of the tick). The other key switches
    // over, the same key again hides it.
    if (m_input.wasKeyPressed(SDL_SCANCODE_F4))
    {
        bool showing = ui_state.getProfilerOverlay() == ProfilerOverlay::Frame;
        ui_state.setProfilerOverlay(showing ? ProfilerOverlay::Off : ProfilerOverlay::Frame);
    }
    if (m_input.wasKeyPressed(SDL_SCANCODE_F5))
    {
        bool showing = ui_state.getProfilerOverlay() == ProfilerOverlay::Physics;
        ui_state.setProfilerOverlay(showing ? ProfilerOverlay::Off : ProfilerOverlay::Physics);
    }
    // P: planning mode on/off (time stops; leaving it resumes at the speed slider's value)
    if (m_input.wasKeyPressed(SDL_SCANCODE_P))
    {
        ui_state.setIsPlanning(!ui_state.getIsPlanning());
    }
    // I, only while planning: trace the predicted trajectories, or clear them (PhysicsSystem::updateTrajectories)
    if (ui_state.getIsPlanning() && m_input.wasKeyPressed(SDL_SCANCODE_I))
    {
        commands.toggle_trajectories = true;
    }
    // Update the visor if necessary
    updateVisor(game_state.getCameraStateMutable(), ui_state);
}

void InputSystem::updateVisor(CameraState& camera_state, UIState& ui_state)
{
    if (m_input.wasKeyPressed(SDL_SCANCODE_TAB))
    {
        camera_state.visor_view = nextVisorView(camera_state.visor_view);
        ui_state.queueSoundEffect("VisorSwitch");
    }
}

void InputSystem::updateSpawnPresets(UIState& ui_state, float frame_seconds)
{
    // A new press starts a hold. One preset at a time: pressing another number key switches the hold to it.
    for (int index = 0; index < SPAWN_PRESET_COUNT; ++index)
    {
        if (m_input.wasKeyPressed(SPAWN_PRESET_KEYS[index]))
        {
            m_held_preset = index;
            m_preset_hold_seconds = 0.0f;
            m_preset_hold_saved = false;
        }
    }
    if (m_held_preset < 0)
    {
        return;
    }

    if (m_input.isKeyDown(SPAWN_PRESET_KEYS[m_held_preset]))
    {
        // Still held: save once it has been held long enough (holding on afterwards does nothing more)
        m_preset_hold_seconds += frame_seconds;
        if (!m_preset_hold_saved && m_preset_hold_seconds >= SPAWN_PRESET_HOLD_TO_SAVE_SECONDS)
        {
            ui_state.saveSpawnPreset(m_held_preset);
            ui_state.queueSoundEffect("ButtonClickMenu");
            m_preset_hold_saved = true;
        }
        float progress = std::min(m_preset_hold_seconds / SPAWN_PRESET_HOLD_TO_SAVE_SECONDS, 1.0f);
        ui_state.setSpawnPresetHold(m_held_preset, progress);
    }
    else
    {
        // Released before it saved: a tap, which loads the preset (an empty one does nothing)
        if (!m_preset_hold_saved && ui_state.loadSpawnPreset(m_held_preset))
        {
            ui_state.queueSoundEffect("ButtonClickStandard");
        }
        cancelSpawnPresetHold(ui_state);
    }
}

void InputSystem::cancelSpawnPresetHold(UIState& ui_state)
{
    m_held_preset = -1;
    m_preset_hold_seconds = 0.0f;
    m_preset_hold_saved = false;
    ui_state.setSpawnPresetHold(-1, 0.0f);
}
// --------- CLEANUP HELPER METHOD --------- //

void InputSystem::cleanUp()
{
    // Any necessary cleanup code for the input system
}

// --------- ADDITIONAL METHODS --------- //
