// File: Transfer/src/Core/UIState.h

#pragma once

// SDL3 Imports

// Custom Imports
#include "Constants/Camera/CameraConstants.hpp"
#include "Constants/Core/FeatureToggleConstants.hpp"
#include "Constants/Core/RenderTimingConstants.hpp"
#include "Constants/Scenes/UserGravBodySpawnPresetConstants.hpp"
#include "DynamoEngine/Scenes/Scene.hpp"
#include "Systems/Audio/MusicModeEnum.hpp"
#include "Systems/Physics/SpawnSettings.hpp"

// Standard Library Imports
#include <array>
#include <queue>
#include <string>
#include <vector>

// Which profiler the overlay shows (only one at a time: both together wouldn't fit on screen)
enum class ProfilerOverlay
{
    Off,
    Frame,   // F4
    Physics, // F5
};

class UIState
{
  public:
    UIState();
    ~UIState();
    float getFPS() { return m_frames_per_second; }
    void setFPS(float fps) { m_frames_per_second = fps; }
    bool getRenderDebug() { return m_render_debug; }
    void setRenderDebug(bool rd) { m_render_debug = rd; }
    // The simulation speed slider (1 = normal speed). Planning mode stops time without changing it.
    float getTimeScaleFactor() const { return static_cast<float>(m_simulation_speed); }
    void setSimulationSpeed(double speed) { m_simulation_speed = speed; }
    // How fast the simulation really runs (game seconds per real second, from the physics thread). Lower than the
    // slider only while the machine can't keep up (see MAX_PHYSICS_BACKLOG_TICKS); otherwise equal to it.
    double getEffectiveSimulationSpeed() const { return m_effective_simulation_speed; }
    void setEffectiveSimulationSpeed(double speed) { m_effective_simulation_speed = speed; }
    // What the next spawned planet or cluster will be like (edited by the spawn panel's checkboxes)
    SpawnSettings& spawnSettings() { return m_spawn_settings; }
    const SpawnSettings& spawnSettings() const { return m_spawn_settings; }

    // --- Spawn presets (number keys: tap loads, hold saves). index: 0 to SPAWN_PRESET_COUNT - 1 ---
    // Copies the current spawn settings into preset `index` and selects it
    void saveSpawnPreset(int index);
    // Copies preset `index` into the spawn settings and selects it. False (nothing changes) if it was never saved
    bool loadSpawnPreset(int index);
    bool isSpawnPresetSaved(int index) const { return m_spawn_preset_saved[index]; }
    int getSelectedSpawnPreset() const { return m_selected_spawn_preset; } // -1 = none
    // The number key being held right now: which preset (-1 = none) and how far to saving it (0 to 1)
    int getHeldSpawnPreset() const { return m_held_spawn_preset; }
    float getSpawnPresetHoldProgress() const { return m_spawn_preset_hold_progress; }
    void setSpawnPresetHold(int index, float progress)
    {
        m_held_spawn_preset = index;
        m_spawn_preset_hold_progress = progress;
    }

    void queueSoundEffect(const std::string& sound_name) { m_pending_sound_effects.push(sound_name); };
    bool hasPendingSoundEffects() const { return !m_pending_sound_effects.empty(); };

    std::string popNextSoundEffect()
    {
        if (m_pending_sound_effects.empty())
            return "";

        std::string sound = m_pending_sound_effects.front();
        m_pending_sound_effects.pop();

        return sound;
    }
    MusicMode getRequestedMusicMode() const { return m_requested_music_mode; }
    void setRequestedMusicMode(MusicMode music_mode) { m_requested_music_mode = music_mode; }
    bool getPlayMusic() const { return m_play_music; }
    void setPlayMusic(bool spm) { m_play_music = spm; }
    bool getPlaySoundEffects() const { return m_play_sound_effects; }
    void setPlaySoundEffects(bool pse) { m_play_sound_effects = pse; }

    // Time marks on the trajectory lines (every TRAJECTORY_TIME_MARK_SECONDS); will become a setting
    bool getShowTrajectoryTimeMarks() const { return m_show_trajectory_time_marks; }
    void setShowTrajectoryTimeMarks(bool show) { m_show_trajectory_time_marks = show; }
    // The profiler overlay: off, F4 (the whole frame, system by system) or F5 (the physics tick, function by
    // function). Game writes each one's lines after every profiler window.
    ProfilerOverlay getProfilerOverlay() const { return m_profiler_overlay; }
    void setProfilerOverlay(ProfilerOverlay overlay) { m_profiler_overlay = overlay; }
    const std::vector<std::string>& frameProfilerLines() const { return m_frame_profiler_lines; }
    void setFrameProfilerLines(const std::vector<std::string>& lines) { m_frame_profiler_lines = lines; }
    const std::vector<std::string>& physicsProfilerLines() const { return m_physics_profiler_lines; }
    void setPhysicsProfilerLines(const std::vector<std::string>& lines) { m_physics_profiler_lines = lines; }
    // The scene Esc paused (Resume and Esc in the pause menu go back to it)
    DynamoEngine::SceneId getResumeScene() const { return m_resume_scene; }
    void setResumeScene(DynamoEngine::SceneId scene) { m_resume_scene = scene; }
    bool getIsPlanning() const { return m_is_planning; }
    void setIsPlanning(bool is_planning) { m_is_planning = is_planning; }
    // The pause menu's Quit button asks; InputSystem shuts the game down next frame
    void requestQuit() { m_quit_requested = true; }
    bool getQuitRequested() const { return m_quit_requested; }
    // The pause menu's Export Level / Import Level buttons ask; Game::handleLevelFiles takes the request next frame
    void requestLevelExport() { m_level_export_requested = true; }
    void requestLevelImport() { m_level_import_requested = true; }
    bool takeLevelExportRequest();
    bool takeLevelImportRequest();
    // The files in Transfer Levels/Imports/ (Game lists them when the pause menu opens). < and > step through them,
    // wrapping around; getSelectedImportFile is "" when there are none.
    void setImportFileNames(const std::vector<std::string>& names);
    void stepImportFile(int step);
    std::string getSelectedImportFile() const;
    // One line under those buttons: how the last export or import went
    const std::string& getLevelFileStatus() const { return m_level_file_status; }
    void setLevelFileStatus(const std::string& status) { m_level_file_status = status; }
    // A short top-left line after C ("Camera: Starship" / "Camera: Free"), shown for CAMERA_MESSAGE_SECONDS
    void showCameraMessage(const std::string& message)
    {
        m_camera_message = message;
        m_camera_message_seconds_left = CAMERA_MESSAGE_SECONDS;
    }
    void tickCameraMessage(float frame_seconds) { m_camera_message_seconds_left -= frame_seconds; }
    std::string getCameraMessage() const { return m_camera_message_seconds_left > 0.0f ? m_camera_message : ""; }

  private:
    double m_simulation_speed = 1.0;
    double m_effective_simulation_speed = 1.0;
    SpawnSettings m_spawn_settings;
    std::array<SpawnSettings, SPAWN_PRESET_COUNT> m_spawn_presets;
    std::array<bool, SPAWN_PRESET_COUNT> m_spawn_preset_saved = {}; // all false: nothing saved yet
    int m_selected_spawn_preset = -1;
    int m_held_spawn_preset = -1;
    float m_spawn_preset_hold_progress = 0.0f;
    float m_frames_per_second = TARGET_FPS;

    bool m_render_debug = VIEW_DEBUG; // Toggles rendering of debug elements like
    // collision boxes, spawn areas, etc.

    // SOUND STUFF
    bool m_play_music = false;
    bool m_play_sound_effects = false;
    MusicMode m_requested_music_mode = MusicMode::NONE;
    std::queue<std::string> m_pending_sound_effects;

    bool m_quit_requested = false;
    bool m_level_export_requested = false;
    bool m_level_import_requested = false;
    std::vector<std::string> m_import_file_names;
    int m_selected_import_file = 0;
    std::string m_level_file_status;
    std::string m_camera_message;
    float m_camera_message_seconds_left = 0.0f;
    bool m_show_trajectory_time_marks = true;
    ProfilerOverlay m_profiler_overlay = ProfilerOverlay::Off;
    std::vector<std::string> m_frame_profiler_lines;
    std::vector<std::string> m_physics_profiler_lines;
    DynamoEngine::SceneId m_resume_scene = 0; // set every time a simulation scene is paused
    bool m_is_planning = false;               // P: time stops, and I can trace trajectories
};
