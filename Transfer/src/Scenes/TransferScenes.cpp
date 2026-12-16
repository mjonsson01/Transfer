// File: Transfer/src/Scenes/TransferScenes.cpp

#include "Scenes/TransferScenes.hpp"

// Custom Imports
#include "Constants/Core/FeatureToggleConstants.hpp"
#include "Constants/Core/ProfilerConstants.hpp"
#include "Constants/Core/SimulationSpeedConstants.hpp"
#include "Constants/Physics/CollidableObjectConstants.hpp"
#include "Constants/Physics/GravBodyLimitConstants.hpp"
#include "Constants/Physics/TrajectoryConstants.hpp"
#include "Constants/Scenes/SpawnPresetBarConstants.hpp"
#include "Constants/Scenes/VisorKeyConstants.hpp"
#include "DynamoEngine/Constants/GlobalConstants.hpp"
#include "DynamoEngine/UI/Widgets/UIButton.hpp"
#include "DynamoEngine/UI/Widgets/UICheckbox.hpp"
#include "DynamoEngine/UI/Widgets/UIDropdown.hpp"
#include "DynamoEngine/UI/Widgets/UILabel.hpp"
#include "DynamoEngine/UI/Widgets/UIRow.hpp"
#include "DynamoEngine/UI/Widgets/UISlider.hpp"
#include "Scenes/SpawnPresetBar.hpp"
#include "Scenes/VisorKey.hpp"

// Standard Library Imports
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace
{
using DynamoEngine::Scene;
using DynamoEngine::SceneManager;
using DynamoEngine::SceneSettings;
using DynamoEngine::SliderMapping;
using DynamoEngine::UIAlign;
using DynamoEngine::UIButton;
using DynamoEngine::UICheckbox;
using DynamoEngine::UIColumn;
using DynamoEngine::UIDropdown;
using DynamoEngine::UIElement;
using DynamoEngine::UILabel;
using DynamoEngine::UIRow;
using DynamoEngine::UISlider;
using DynamoEngine::UISound;
using DynamoEngine::Vector2D;
using DynamoEngine::Vector2F;

// The sandbox UI is drawn at 80% size: the UI space is then at least 1600 x 900 (UIRoot::fitScale only ever adds
// space), which every layout check below uses.
constexpr float SANDBOX_UI_SCALE = 0.8f;
constexpr float MIN_UI_SPACE_WIDTH = DynamoEngine::UI_REFERENCE_WIDTH / SANDBOX_UI_SCALE;
constexpr float MIN_UI_SPACE_HEIGHT = DynamoEngine::UI_REFERENCE_HEIGHT / SANDBOX_UI_SCALE;

// The bottom of the screen, from the bottom edge up: the spawn panel, then the slider row above it.
// The spawn panel is titled sections side by side: each one a title line over a row of checkboxes.
constexpr Vector2F CHECKBOX_SIZE = {200.0f, 36.0f}; // as tall as the visor dropdown; its label gets 164 of the 200
constexpr float CHECKBOX_SPACING = 12.0f;           // between neighboring checkboxes in a section
constexpr float SECTION_TITLE_HEIGHT = 27.0f;       // one line of the 18 pt UI font
constexpr float READOUT_LINE_HEIGHT = 27.0f;        // the top-left text lines (FPS, planning), same font
constexpr float SECTION_TITLE_GAP = 4.0f;           // between a section's title and its checkboxes
constexpr float SPAWN_SECTION_SPACING = 40.0f;      // between neighboring sections
constexpr float CHECKBOX_ROW_SPACING = 8.0f;        // between the rows of a section with more than one row
constexpr int SPAWN_PANEL_CHECKBOX_ROWS = 1;        // the tallest section's rows
constexpr float SPAWN_PANEL_HEIGHT = SECTION_TITLE_HEIGHT + SECTION_TITLE_GAP +
                                     SPAWN_PANEL_CHECKBOX_ROWS * CHECKBOX_SIZE.y_val +
                                     (SPAWN_PANEL_CHECKBOX_ROWS - 1) * CHECKBOX_ROW_SPACING;
constexpr float SPAWN_PANEL_WIDTH = 6.0f * CHECKBOX_SIZE.x_val + 4.0f * CHECKBOX_SPACING + SPAWN_SECTION_SPACING;
static_assert(SPAWN_PANEL_WIDTH <= MIN_UI_SPACE_WIDTH, "The spawn panel (4 + 2 checkboxes) is wider than the screen");
constexpr float SPAWN_PANEL_BOTTOM_MARGIN = 20.0f;
constexpr float SLIDERS_TO_SPAWN_PANEL_GAP = 30.0f; // empty space between the sliders' text and the section titles

constexpr Vector2F SLIDER_SIZE = {300.0f, 60.0f}; // knob (30) + the "Label: value" text underneath
constexpr float SLIDER_SPACING = 80.0f;
constexpr int SLIDER_COUNT = 4; // speed, radius, mass, temperature
static_assert(SLIDER_COUNT * SLIDER_SIZE.x_val + (SLIDER_COUNT - 1) * SLIDER_SPACING <= MIN_UI_SPACE_WIDTH,
              "The slider row is wider than the screen");
// The spawn preset boxes (keys 1-4) in the bottom-left corner, level with the spawn panel's checkboxes
constexpr float SPAWN_PRESET_BAR_MARGIN = SPAWN_PANEL_BOTTOM_MARGIN; // from the left and bottom edges
constexpr float SPAWN_PRESET_BAR_MIN_GAP = 8.0f;                     // at least this much space before the spawn panel
static_assert(SPAWN_PRESET_BAR_MARGIN + SPAWN_PRESET_BAR_SIZE.x_val + SPAWN_PRESET_BAR_MIN_GAP <=
                  (MIN_UI_SPACE_WIDTH - SPAWN_PANEL_WIDTH) / 2.0f,
              "The spawn preset boxes would run into the spawn panel");
// Derived from the spawn panel, so the sliders always sit above it and the two can never overlap
constexpr float SLIDER_ROW_BOTTOM_MARGIN = SPAWN_PANEL_BOTTOM_MARGIN + SPAWN_PANEL_HEIGHT + SLIDERS_TO_SPAWN_PANEL_GAP;

// The top corners: the readouts (top-left), the visor dropdown with its color key under it and the profiler overlay
// beside them (top-right). Beside, not under, so the profiler's lines never run into the color key.
constexpr float TOP_CORNER_MARGIN = 10.0f; // from the window's edges
constexpr Vector2F VISOR_DROPDOWN_SIZE = {260.0f, 36.0f};
constexpr float PROFILER_GAP_BESIDE_VISOR = 8.0f;
// The profiler's longest line is 46 characters ("%-19s %8.3f %8.3f %8.3f" in Game::profilerReportLines). The UI font,
// Space Mono, is monospaced: every character is 0.612 em wide, 11 points at 18 pt, so 46 of them take ~507 points.
constexpr float PROFILER_TEXT_WIDTH = 520.0f;
// The profiler column must end above the slider row. Checked at the smallest UI space, so it holds in every window.
constexpr float PROFILER_COLUMN_BOTTOM =
    TOP_CORNER_MARGIN + static_cast<float>(PROFILER_OVERLAY_MAX_LINES) * READOUT_LINE_HEIGHT;
constexpr float SLIDER_ROW_TOP = MIN_UI_SPACE_HEIGHT - SLIDER_ROW_BOTTOM_MARGIN - SLIDER_SIZE.y_val;
static_assert(
    PROFILER_COLUMN_BOTTOM < SLIDER_ROW_TOP,
    "The profiler overlay would overlap the sliders: lower PROFILER_OVERLAY_MAX_LINES or move the sliders down");
// The test scene's box sliders: a second, shorter row of sliders above the first
constexpr float SLIDER_ROW_GAP = 20.0f;
constexpr float BOX_SLIDER_ROW_BOTTOM_MARGIN = SLIDER_ROW_BOTTOM_MARGIN + SLIDER_SIZE.y_val + SLIDER_ROW_GAP;
static_assert(PROFILER_COLUMN_BOTTOM < MIN_UI_SPACE_HEIGHT - BOX_SLIDER_ROW_BOTTOM_MARGIN - SLIDER_SIZE.y_val,
              "The profiler overlay would overlap the test scene's box sliders");

// --- Shared pieces --- //

// Transfer's sound effect for each UI sound. (The AudioSystem already skips them when sound effects are off.)
void queueUISound(UIState& ui_state, UISound sound)
{
    switch (sound)
    {
    case UISound::SpecialClick:
        ui_state.queueSoundEffect("ButtonClickMenu");
        break;
    case UISound::Tick:
        ui_state.queueSoundEffect("SliderTick");
        break;
    case UISound::StandardClick:
        ui_state.queueSoundEffect("ButtonClickStandard");
        break;
    }
}

// A new scene whose UI sounds go to Transfer's sound effects
std::unique_ptr<Scene> makeScene(SceneSettings settings, UIState& ui_state)
{
    std::unique_ptr<Scene> scene = std::make_unique<Scene>(settings);
    scene->ui().setSoundHandler([&ui_state](UISound sound) { queueUISound(ui_state, sound); });
    return scene;
}

// The mass slider is centered on zero: left of center is negative mass, right of center is positive.
// Moving away from the center, the mass grows exponentially (10^...), so small masses get as much of the track
// as huge ones. Both directions of the curve live here, so they can never disagree.
SliderMapping massMapping()
{
    const double max_mass = GRAV_BODY_SPAWN_MASS_CAP;
    const double exponent = std::log10(max_mass); // at either end of the track: 10^exponent = max_mass

    SliderMapping mapping;
    mapping.to_value = [exponent](double position)
    {
        const double centered = (position * 2.0) - 1.0; // -1 (far left) .. 0 (center) .. 1 (far right)
        if (std::abs(centered) < 0.01)
        {
            return 0.0; // snap to zero around the center
        }
        const double sign = (centered < 0.0) ? -1.0 : 1.0;
        return sign * std::pow(10.0, std::abs(centered) * exponent);
    };
    mapping.to_position = [exponent](double value)
    {
        if (value == 0.0)
        {
            return 0.5; // zero sits in the center
        }
        const double sign = (value < 0.0) ? -1.0 : 1.0;
        const double centered = sign * std::log10(std::abs(value)) / exponent;
        return (centered + 1.0) / 2.0;
    };
    return mapping;
}

// The temperature slider: 0 K to MAX_SPAWN_TEMPERATURE, squared so the low end gets more of the track
// (300 K sits at 17%, 1000 K at 32%, 3000 K at 55%)
constexpr double MAX_SPAWN_TEMPERATURE = 10000.0;
SliderMapping temperatureMapping()
{
    SliderMapping mapping;
    mapping.to_value = [](double position) { return position * position * MAX_SPAWN_TEMPERATURE; };
    mapping.to_position = [](double value) { return std::sqrt(std::max(value, 0.0) / MAX_SPAWN_TEMPERATURE); };
    return mapping;
}

// One spawn-panel checkbox bound to one SpawnSettings flag: it shows the flag every frame and sets it when clicked.
// `settings` is ui_state's SpawnSettings, which outlives every scene, so the lambdas can keep a reference to it.
void addSpawnCheckbox(UIRow& checkbox_row, const std::string& label, SpawnSettings& settings, SpawnFlag flag)
{
    std::unique_ptr<UICheckbox> checkbox = std::make_unique<UICheckbox>(label, settings.flag(flag));
    checkbox->setPlacement({.size = CHECKBOX_SIZE});
    checkbox->setCheckedSource([&settings, flag]() { return settings.flag(flag); });
    // Through setFlag, so checking one box unchecks the boxes it makes meaningless (they show it next frame)
    checkbox->setOnToggled([&settings, flag](bool is_checked) { settings.setFlag(flag, is_checked); });
    checkbox_row.addChild(std::move(checkbox));
}

// One titled section of the spawn panel: the title on one line, its checkboxes underneath (one row, or a column of
// rows). The title must fit within the checkboxes' width (two checkboxes = 412): it's drawn from its top-left corner.
// A section with fewer rows than SPAWN_PANEL_CHECKBOX_ROWS leaves space underneath (sections line up at the top).
std::unique_ptr<UIColumn> makeSpawnSection(const std::string& title, std::unique_ptr<UIElement> checkboxes)
{
    std::unique_ptr<UILabel> title_label = std::make_unique<UILabel>(title);
    title_label->setPlacement({.size = {0.0f, SECTION_TITLE_HEIGHT}}); // 0 wide: the checkboxes set the width

    std::unique_ptr<UIColumn> section = std::make_unique<UIColumn>(SECTION_TITLE_GAP);
    section->addChild(std::move(title_label));
    section->addChild(std::move(checkboxes));
    return section;
}

// The planning mode line under the FPS counter (empty outside planning mode), with how far the trace has got
std::string planningReadout(const UIState& ui_state, const GameState& game_state)
{
    if (!ui_state.getIsPlanning())
    {
        return "";
    }
    const Trajectories& trajectories = game_state.getTrajectories();
    char text[96];
    switch (trajectories.status)
    {
    case TraceStatus::Idle:
        return "PLANNING: press I to integrate";
    case TraceStatus::Tracing:
        std::snprintf(text, sizeof(text), "PLANNING: Integrating... %.1f / %.0f s", trajectories.predicted_seconds,
                      TRAJECTORY_HORIZON_SECONDS);
        return text;
    case TraceStatus::Finished:
        std::snprintf(text, sizeof(text), "PLANNING: %.0f s predicted", trajectories.predicted_seconds);
        return text;
    }
    return "PLANNING";
}

// The line under that while a planet is being placed: how far its preview reaches (empty otherwise)
std::string previewReadout(const GameState& game_state)
{
    const Trajectories& trajectories = game_state.getTrajectories();
    if (trajectories.spawn_preview_path.empty())
    {
        return "";
    }
    char text[96];
    std::snprintf(text, sizeof(text), "PREVIEW: %.1f / %.0f s", trajectories.preview_predicted_seconds,
                  TRAJECTORY_PREVIEW_HORIZON_SECONDS);
    return text;
}

// --- The scenes --- //

std::unique_ptr<Scene> buildStartMenuScene(SceneManager& scenes, UIState& ui_state)
{
    std::unique_ptr<Scene> scene = makeScene(SceneSettings::menu(), ui_state);

    std::unique_ptr<UIButton> play_button = std::make_unique<UIButton>("Play Game");
    play_button->setPlacement({.size = {300.0f, 200.0f}});
    play_button->setOnClick([&scenes]() { scenes.requestSwitch(TransferScene::Game); });

    // The testing sandbox (collision box, optional small reflective world)
    std::unique_ptr<UIButton> test_button = std::make_unique<UIButton>("Collision Box");
    test_button->setPlacement({.size = {300.0f, 60.0f}});
    test_button->setOnClick([&scenes]() { scenes.requestSwitch(TransferScene::TestVisual); });

    std::unique_ptr<UIColumn> buttons = std::make_unique<UIColumn>(20.0f);
    buttons->setPlacement({.align = UIAlign::Center});
    buttons->addChild(std::move(play_button));
    buttons->addChild(std::move(test_button));
    scene->ui().addChild(std::move(buttons));

    return scene;
}

// The sandbox's UI, shared by the game scene and the test scene: readouts (top-left), visor and profiler overlay
// (top-right), the sliders and the spawn panel (bottom). `scene_title` ("" for none) is the readouts' first line.
void addSandboxUI(DynamoEngine::UIRoot& ui, UIState& ui_state, GameState& game_state, const std::string& scene_title)
{
    // Top-left, one line each: the FPS counter, the throttle, then the planning mode readouts
    // The FPS counter, and next to it how fast the simulation is really running: the speed slider's value when the
    // machine keeps up, less when it can't (the physics thread drops owed game time, see MAX_PHYSICS_BACKLOG_TICKS)
    std::unique_ptr<UILabel> fps_label = std::make_unique<UILabel>("FPS: ");
    fps_label->setPlacement({.size = {0.0f, READOUT_LINE_HEIGHT}});
    fps_label->setTextSource(
        [&ui_state]()
        {
            char text[96];
            if (ui_state.getIsPlanning())
            {
                std::snprintf(text, sizeof(text), "FPS: %d    Current Sim Speed: stopped (planning)",
                              static_cast<int>(ui_state.getFPS()));
            }
            else
            {
                std::snprintf(text, sizeof(text), "FPS: %d    Current Sim Speed: %.1fx",
                              static_cast<int>(ui_state.getFPS()), ui_state.getEffectiveSimulationSpeed());
            }
            return std::string(text);
        });

    // The ship's throttle: it holds when W/S are released, so it needs to be visible
    std::unique_ptr<UILabel> throttle_label = std::make_unique<UILabel>("");
    throttle_label->setPlacement({.size = {0.0f, READOUT_LINE_HEIGHT}});
    throttle_label->setTextSource(
        [&game_state]()
        {
            const UniverseState& universe_state = game_state.getUniverseState();
            if (!universe_state.has_ship)
            {
                return std::string(); // no ship, no throttle
            }
            int percent = static_cast<int>(std::lround(universe_state.ship.throttle() * 100.0));
            return "THROTTLE: " + std::to_string(percent) + "%";
        });

    std::unique_ptr<UILabel> planning_label = std::make_unique<UILabel>("");
    planning_label->setPlacement({.size = {0.0f, READOUT_LINE_HEIGHT}});
    planning_label->setTextSource([&ui_state, &game_state]() { return planningReadout(ui_state, game_state); });

    std::unique_ptr<UILabel> preview_label = std::make_unique<UILabel>("");
    preview_label->setPlacement({.size = {0.0f, READOUT_LINE_HEIGHT}});
    preview_label->setTextSource([&game_state]() { return previewReadout(game_state); });

    // For a moment after C: which camera is on ("Camera: Starship" / "Camera: Free"), or why it couldn't switch
    std::unique_ptr<UILabel> camera_mode_label = std::make_unique<UILabel>("");
    camera_mode_label->setPlacement({.size = {0.0f, READOUT_LINE_HEIGHT}});
    camera_mode_label->setTextSource([&ui_state]() { return ui_state.getCameraMessage(); });

    std::unique_ptr<UIColumn> readouts = std::make_unique<UIColumn>(0.0f);
    readouts->setPlacement({.align = UIAlign::TopLeft, .margin = TOP_CORNER_MARGIN});
    // In the readouts column rather than top-center, where the profiler overlay and the F3 lines would run into it
    if (!scene_title.empty())
    {
        std::unique_ptr<UILabel> title_label = std::make_unique<UILabel>(scene_title);
        title_label->setPlacement({.size = {0.0f, READOUT_LINE_HEIGHT}});
        readouts->addChild(std::move(title_label));
    }
    readouts->addChild(std::move(fps_label));
    readouts->addChild(std::move(throttle_label));
    readouts->addChild(std::move(planning_label));
    readouts->addChild(std::move(preview_label));
    readouts->addChild(std::move(camera_mode_label));

    // TEMPORARY (camera limit check, 2026-11-25), shown with F3: where the camera is, the world's edges, and how far
    // keepViewInsideWorld pushed the camera back this frame. Remove (with CameraState::debug_view_push_back) when done.
    std::unique_ptr<UILabel> camera_label = std::make_unique<UILabel>("");
    camera_label->setPlacement({.size = {0.0f, READOUT_LINE_HEIGHT}});
    camera_label->setTextSource(
        [&ui_state, &game_state]()
        {
            if (!ui_state.getRenderDebug())
            {
                return std::string();
            }
            const CameraState& camera = game_state.getCameraState();
            double view_width = camera.window_width / camera.zoom;
            double view_height = camera.window_height / camera.zoom;
            char text[160];
            std::snprintf(text, sizeof(text), "CAMERA: center (%.0f, %.0f)  zoom %.3f  view %.0f x %.0f",
                          view_width / 2.0 - camera.offset.x_val, view_height / 2.0 - camera.offset.y_val, camera.zoom,
                          view_width, view_height);
            return std::string(text);
        });
    readouts->addChild(std::move(camera_label));

    std::unique_ptr<UILabel> world_label = std::make_unique<UILabel>("");
    world_label->setPlacement({.size = {0.0f, READOUT_LINE_HEIGHT}});
    world_label->setTextSource(
        [&ui_state, &game_state]()
        {
            if (!ui_state.getRenderDebug())
            {
                return std::string();
            }
            const UniverseState& universe = game_state.getUniverseState();
            const Vector2D& moved = game_state.getCameraState().debug_view_push_back;
            char text[160];
            std::snprintf(text, sizeof(text), "WORLD: x [%.0f, %.0f] y [%.0f, %.0f]  pushed back by (%.1f, %.1f)",
                          universe.world_min_corner.x_val, universe.world_max_corner.x_val,
                          universe.world_min_corner.y_val, universe.world_max_corner.y_val, moved.x_val, moved.y_val);
            return std::string(text);
        });
    readouts->addChild(std::move(world_label));

    ui.addChild(std::move(readouts));

    // Visor Dropdown, shows what bodies are colored by
    // camera_state.visor_view is the source of truth, the dropdown reads it every frame
    // and makes requests to change it
    CameraState& camera_state = game_state.getCameraStateMutable();
    std::unique_ptr<UIDropdown> visor_dropdown = std::make_unique<UIDropdown>(
        "Visor", std::vector<std::string>{"Realistic", "Mass", "Charge", "Temperature"}); // Same order as VisorView
    visor_dropdown->setPlacement({.align = UIAlign::TopRight, .size = VISOR_DROPDOWN_SIZE});
    // Only called for a different view; the dropdown plays its normal click for anything else
    visor_dropdown->setOnOptionChosen(
        [&camera_state, &ui_state](int option_index)
        {
            camera_state.visor_view = static_cast<VisorView>(option_index);
            ui_state.queueSoundEffect("VisorSwitch");
        });
    visor_dropdown->setSelectionSource([&camera_state]() { return static_cast<int>(camera_state.visor_view); });

    // The dropdown with the current view's color key under it (the dropdown's open list is drawn over the key)
    std::unique_ptr<UIColumn> visor_column = std::make_unique<UIColumn>(VISOR_KEY_GAP);
    visor_column->setPlacement({.align = UIAlign::TopRight});
    visor_column->addChild(std::move(visor_dropdown));
    std::unique_ptr<VisorKey> visor_key = std::make_unique<VisorKey>(camera_state);
    visor_key->setPlacement({.size = VISOR_KEY_SIZE});
    visor_column->addChild(std::move(visor_key));

    // Top-right: the profiler overlay (F4 frame / F5 physics) with the visor column to its right, both clear of the
    // sliders (see the static_assert at the top)
    std::unique_ptr<UIColumn> profiler_column = std::make_unique<UIColumn>(0.0f);
    // One label per line of the latest report. Wide enough for the longest line, so the column is that wide and the
    // text (drawn from each label's left edge) stays on screen.
    for (size_t line_index = 0; line_index < PROFILER_OVERLAY_MAX_LINES; ++line_index)
    {
        std::unique_ptr<UILabel> profiler_label = std::make_unique<UILabel>("");
        profiler_label->setPlacement({.size = {PROFILER_TEXT_WIDTH, READOUT_LINE_HEIGHT}});
        profiler_label->setTextSource(
            [&ui_state, line_index]()
            {
                ProfilerOverlay overlay = ui_state.getProfilerOverlay();
                if (overlay == ProfilerOverlay::Off)
                {
                    return std::string();
                }
                const std::vector<std::string>& lines = (overlay == ProfilerOverlay::Frame)
                                                            ? ui_state.frameProfilerLines()
                                                            : ui_state.physicsProfilerLines();
                if (line_index >= lines.size())
                {
                    return std::string();
                }
                return lines[line_index];
            });
        profiler_column->addChild(std::move(profiler_label));
    }
    std::unique_ptr<UIRow> top_right = std::make_unique<UIRow>(PROFILER_GAP_BESIDE_VISOR);
    top_right->setPlacement({.align = UIAlign::TopRight, .margin = TOP_CORNER_MARGIN});
    top_right->addChild(std::move(profiler_column));
    top_right->addChild(std::move(visor_column));
    ui.addChild(std::move(top_right));

    ui.setPlayerScale(SANDBOX_UI_SCALE);

    // The sliders, left to right: simulation speed, radius, mass, temperature
    std::unique_ptr<UISlider> speed_slider = std::make_unique<UISlider>(
        "Requested Sim Speed", SliderMapping::linear(MIN_TIME_SCALE_FACTOR, MAX_TIME_SCALE_FACTOR),
        REGULAR_TIME_SCALE_FACTOR);
    speed_slider->setPlacement({.size = SLIDER_SIZE});
    speed_slider->setStep(0.1, 1); // 0.1x, 0.2x, ... 3.0x
    speed_slider->setOnValueChanged([&ui_state](double value) { ui_state.setSimulationSpeed(value); });

    std::unique_ptr<UISlider> radius_slider =
        std::make_unique<UISlider>("Radius", SliderMapping::linear(0.0, GRAV_BODY_SPAWN_RADIUS_CAP), 0.0);
    radius_slider->setPlacement({.size = SLIDER_SIZE});
    radius_slider->setOnValueChanged([&ui_state](double value) { ui_state.spawnSettings().radius = value; });
    radius_slider->setValueSource([&ui_state]() { return ui_state.spawnSettings().radius; }); // follows presets

    std::unique_ptr<UISlider> mass_slider = std::make_unique<UISlider>("Mass", massMapping(), 0.0);
    mass_slider->setPlacement({.size = SLIDER_SIZE});
    mass_slider->setOnValueChanged([&ui_state](double value) { ui_state.spawnSettings().mass = value; });
    mass_slider->setValueSource([&ui_state]() { return ui_state.spawnSettings().mass; });

    std::unique_ptr<UISlider> temperature_slider =
        std::make_unique<UISlider>("Temperature (K)", temperatureMapping(), ui_state.spawnSettings().temperature);
    temperature_slider->setPlacement({.size = SLIDER_SIZE});
    temperature_slider->setStep(10.0, 0); // 0, 10, 20, ... 10,000 K
    temperature_slider->setOnValueChanged([&ui_state](double value) { ui_state.spawnSettings().temperature = value; });
    temperature_slider->setValueSource([&ui_state]() { return ui_state.spawnSettings().temperature; });

    // Spawn panel, under the sliders: settings for the NEXT planet or cluster.
    // ui_state's SpawnSettings is the source of truth: each checkbox reads it every frame and writes it when clicked.
    SpawnSettings& spawn_settings = ui_state.spawnSettings();
    // Global: settings for planets AND clusters
    std::unique_ptr<UIRow> global_checkboxes = std::make_unique<UIRow>(CHECKBOX_SPACING);
    addSpawnCheckbox(*global_checkboxes, "Accretable", spawn_settings, SpawnFlag::Accretable);
    addSpawnCheckbox(*global_checkboxes, "Bounce", spawn_settings, SpawnFlag::Bounce);
    addSpawnCheckbox(*global_checkboxes, "Ghost", spawn_settings, SpawnFlag::Ghost);
    addSpawnCheckbox(*global_checkboxes, "Thermodynamics", spawn_settings, SpawnFlag::Thermodynamics);

    // Macro body: settings only planets have
    std::unique_ptr<UIRow> macro_checkboxes = std::make_unique<UIRow>(CHECKBOX_SPACING);
    addSpawnCheckbox(*macro_checkboxes, "Static", spawn_settings, SpawnFlag::Static);
    addSpawnCheckbox(*macro_checkboxes, "Shatterable", spawn_settings, SpawnFlag::Shatterable);

    std::unique_ptr<UIRow> spawn_panel = std::make_unique<UIRow>(SPAWN_SECTION_SPACING);
    spawn_panel->setPlacement({.align = UIAlign::BottomCenter, .margin = SPAWN_PANEL_BOTTOM_MARGIN});
    spawn_panel->addChild(makeSpawnSection("Global Instantiation Properties", std::move(global_checkboxes)));
    spawn_panel->addChild(makeSpawnSection("Macro Body Instantiation Properties", std::move(macro_checkboxes)));

    ui.addChild(std::move(spawn_panel));

    // Bottom-left, beside the spawn panel: the spawn presets on the number keys
    std::unique_ptr<SpawnPresetBar> preset_bar = std::make_unique<SpawnPresetBar>(ui_state);
    preset_bar->setPlacement(
        {.align = UIAlign::BottomLeft, .size = SPAWN_PRESET_BAR_SIZE, .margin = SPAWN_PRESET_BAR_MARGIN});
    ui.addChild(std::move(preset_bar));

    std::unique_ptr<UIRow> slider_row = std::make_unique<UIRow>(SLIDER_SPACING);
    slider_row->setPlacement({.align = UIAlign::BottomCenter, .margin = SLIDER_ROW_BOTTOM_MARGIN});
    slider_row->addChild(std::move(speed_slider));
    slider_row->addChild(std::move(radius_slider));
    slider_row->addChild(std::move(mass_slider));
    slider_row->addChild(std::move(temperature_slider));
    ui.addChild(std::move(slider_row));
}

std::unique_ptr<Scene> buildGameScene(UIState& ui_state, GameState& game_state)
{
    std::unique_ptr<Scene> scene = makeScene(SceneSettings::simulation(), ui_state);
    addSandboxUI(scene->ui(), ui_state, game_state, "");
    return scene;
}

std::unique_ptr<Scene> buildPauseScene(SceneManager& scenes, UIState& ui_state)
{
    std::unique_ptr<Scene> scene = makeScene(SceneSettings::menu(), ui_state);
    const Vector2F button_size = {200.0f, 60.0f};
    // Every item is TopCenter: the column is as wide as the import chooser, and narrower items center in it

    std::unique_ptr<UIButton> resume_button = std::make_unique<UIButton>("Resume");
    resume_button->setPlacement({.align = UIAlign::TopCenter, .size = {button_size.x_val, 100.0f}});
    // Back to the scene that was paused (the game or the test scene)
    resume_button->setOnClick([&scenes, &ui_state]() { scenes.requestSwitch(ui_state.getResumeScene()); });

    // Level files (here for now; Game::handleLevelFiles does the work)
    std::unique_ptr<UIButton> export_button = std::make_unique<UIButton>("Export Level");
    export_button->setPlacement({.align = UIAlign::TopCenter, .size = button_size});
    export_button->setOnClick([&ui_state]() { ui_state.requestLevelExport(); });

    // The import chooser: < file name >
    const Vector2F step_button_size = {60.0f, 60.0f};
    std::unique_ptr<UIButton> previous_file_button = std::make_unique<UIButton>("<");
    previous_file_button->setPlacement({.size = step_button_size});
    previous_file_button->setOnClick([&ui_state]() { ui_state.stepImportFile(-1); });

    std::unique_ptr<UILabel> import_file_label = std::make_unique<UILabel>("");
    import_file_label->setPlacement({.size = {360.0f, step_button_size.y_val}});
    import_file_label->setCentered(true);
    import_file_label->setTextSource(
        [&ui_state]()
        {
            std::string file_name = ui_state.getSelectedImportFile();
            if (file_name.empty())
            {
                return std::string("(Imports folder is empty)");
            }
            return file_name;
        });

    std::unique_ptr<UIButton> next_file_button = std::make_unique<UIButton>(">");
    next_file_button->setPlacement({.size = step_button_size});
    next_file_button->setOnClick([&ui_state]() { ui_state.stepImportFile(1); });

    std::unique_ptr<UIRow> import_chooser = std::make_unique<UIRow>(10.0f);
    import_chooser->setPlacement({.align = UIAlign::TopCenter});
    import_chooser->addChild(std::move(previous_file_button));
    import_chooser->addChild(std::move(import_file_label));
    import_chooser->addChild(std::move(next_file_button));

    std::unique_ptr<UIButton> import_button = std::make_unique<UIButton>("Import Level");
    import_button->setPlacement({.align = UIAlign::TopCenter, .size = button_size});
    import_button->setOnClick([&ui_state]() { ui_state.requestLevelImport(); });

    // How the last export / import went (empty until there was one)
    std::unique_ptr<UILabel> level_file_status = std::make_unique<UILabel>("");
    level_file_status->setPlacement({.align = UIAlign::TopCenter, .size = {button_size.x_val, READOUT_LINE_HEIGHT}});
    level_file_status->setCentered(true); // a long line spills out evenly on both sides
    level_file_status->setTextSource([&ui_state]() { return ui_state.getLevelFileStatus(); });

    std::unique_ptr<UIButton> quit_button = std::make_unique<UIButton>("Quit Transfer");
    quit_button->setPlacement({.align = UIAlign::TopCenter, .size = button_size});
    quit_button->setOnClick([&ui_state]() { ui_state.requestQuit(); });

    std::unique_ptr<UIColumn> buttons = std::make_unique<UIColumn>(20.0f);
    buttons->setPlacement({.align = UIAlign::Center});
    buttons->addChild(std::move(resume_button));
    buttons->addChild(std::move(export_button));
    buttons->addChild(std::move(import_chooser));
    buttons->addChild(std::move(import_button));
    buttons->addChild(std::move(level_file_status));
    buttons->addChild(std::move(quit_button));
    scene->ui().addChild(std::move(buttons));

    return scene;
}

// One coordinate of a body moved inside [low, high], its radius clear of both walls (centered if it can't fit)
double clampInsideWalls(double value, double radius, double low, double high)
{
    if (high - low < 2.0 * radius)
    {
        return (low + high) / 2.0;
    }
    return std::clamp(value, low + radius, high - radius);
}

// Every body whose center was inside the old box is moved inside the new one, so a shrinking box squeezes its
// contents (the physics would otherwise judge them by the new walls and push the ones they crossed out)
void squeezeIntoBox(std::vector<GravitationalBody>& bodies, const Vector2D& old_min, const Vector2D& old_max,
                    const Vector2D& new_min, const Vector2D& new_max)
{
    for (GravitationalBody& body : bodies)
    {
        const Vector2D& center = body.position;
        const bool was_inside = center.x_val >= old_min.x_val && center.x_val <= old_max.x_val &&
                                center.y_val >= old_min.y_val && center.y_val <= old_max.y_val;
        if (!was_inside)
        {
            continue;
        }
        // previous_position too: the box bounce judges the side a body is on from it
        body.position.x_val = clampInsideWalls(body.position.x_val, body.radius, new_min.x_val, new_max.x_val);
        body.position.y_val = clampInsideWalls(body.position.y_val, body.radius, new_min.y_val, new_max.y_val);
        body.previous_position.x_val =
            clampInsideWalls(body.previous_position.x_val, body.radius, new_min.x_val, new_max.x_val);
        body.previous_position.y_val =
            clampInsideWalls(body.previous_position.y_val, body.radius, new_min.y_val, new_max.y_val);
    }
}

// The test scene: the game's sandbox plus testing tools. Entering it puts a collision box around the view (and turns on
// REFLECTIVE_WORLD_WALLS if set); leaving it takes them away again, so the game scene never has them. The box is placed
// on the first entry only: coming back from the pause menu puts it back where it was, wherever the camera went. The box
// sliders resize it around its center.
class TestVisualScene : public Scene
{
  public:
    TestVisualScene(UIState& ui_state, GameState& game_state)
        : Scene(SceneSettings::simulation()), m_game_state(game_state)
    {
        ui().setSoundHandler([&ui_state](UISound sound) { queueUISound(ui_state, sound); });
    }

    void onEnter() override
    {
        if (!m_has_placed_box)
        {
            const CameraState& camera_state = m_game_state.getCameraState();
            // The middle of what's on screen right now, in world coordinates
            m_box_center = {camera_state.window_width / 2.0 / camera_state.zoom - camera_state.offset.x_val,
                            camera_state.window_height / 2.0 / camera_state.zoom - camera_state.offset.y_val};
            m_has_placed_box = true;
        }
        queueBoxCorners();

        // Remember whether the world's edges were walls, to put it back on exit
        m_saved_reflective_walls = m_game_state.getUniverseState().reflective_walls;
        m_game_state.editUniverse([](UniverseState& universe_state)
                                  { universe_state.reflective_walls = REFLECTIVE_WORLD_WALLS; });
    }

    // The box sliders: resize the box around its center
    void setBoxWidth(double width)
    {
        m_box_size.x_val = width;
        if (m_has_placed_box)
        {
            queueBoxCorners();
        }
    }
    void setBoxHeight(double height)
    {
        m_box_size.y_val = height;
        if (m_has_placed_box)
        {
            queueBoxCorners();
        }
    }

    void onExit() override
    {
        const bool saved_reflective_walls = m_saved_reflective_walls;
        m_game_state.editUniverse(
            [saved_reflective_walls](UniverseState& universe_state)
            {
                universe_state.has_collision_box = false;
                universe_state.reflective_walls = saved_reflective_walls;
            });
    }

  private:
    // The simulation runs on its own thread: queue the box ([box_min, box_max] copies the corners into the change).
    // A box that's already there squeezes what's inside it along when it shrinks.
    void queueBoxCorners()
    {
        const Vector2D box_min = m_box_center - m_box_size / 2.0;
        const Vector2D box_max = m_box_center + m_box_size / 2.0;
        m_game_state.editUniverse(
            [box_min, box_max](UniverseState& universe_state)
            {
                if (universe_state.has_collision_box)
                {
                    const Vector2D old_min = universe_state.collision_box_min_corner;
                    const Vector2D old_max = universe_state.collision_box_max_corner;
                    squeezeIntoBox(universe_state.macro_bodies, old_min, old_max, box_min, box_max);
                    squeezeIntoBox(universe_state.particles, old_min, old_max, box_min, box_max);
                }
                universe_state.has_collision_box = true;
                universe_state.collision_box_min_corner = box_min;
                universe_state.collision_box_max_corner = box_max;
            });
    }

    GameState& m_game_state;
    bool m_saved_reflective_walls = false;
    // Where the box is, in world coordinates (its center is placed on the first entry)
    bool m_has_placed_box = false;
    Vector2D m_box_center;
    Vector2D m_box_size = {COLLISION_BOX_INITIAL_WIDTH, COLLISION_BOX_INITIAL_HEIGHT};
};

std::unique_ptr<Scene> buildTestVisualScene(UIState& ui_state, GameState& game_state)
{
    std::unique_ptr<TestVisualScene> scene = std::make_unique<TestVisualScene>(ui_state, game_state);
    addSandboxUI(scene->ui(), ui_state, game_state, "TEST SCENE: collision box");

    // The box sliders, above the sandbox's sliders. The scene owns its UI, so the sliders can't outlive `test_scene`.
    TestVisualScene* test_scene = scene.get();
    const SliderMapping box_size_mapping = SliderMapping::linear(COLLISION_BOX_MIN_SIZE, COLLISION_BOX_MAX_SIZE);
    std::unique_ptr<UISlider> box_width_slider =
        std::make_unique<UISlider>("Box Width", box_size_mapping, COLLISION_BOX_INITIAL_WIDTH);
    box_width_slider->setPlacement({.size = SLIDER_SIZE});
    box_width_slider->setStep(10.0, 0); // small steps: each one squeezes the contents a little
    box_width_slider->setOnValueChanged([test_scene](double value) { test_scene->setBoxWidth(value); });

    std::unique_ptr<UISlider> box_height_slider =
        std::make_unique<UISlider>("Box Height", box_size_mapping, COLLISION_BOX_INITIAL_HEIGHT);
    box_height_slider->setPlacement({.size = SLIDER_SIZE});
    box_height_slider->setStep(10.0, 0);
    box_height_slider->setOnValueChanged([test_scene](double value) { test_scene->setBoxHeight(value); });

    std::unique_ptr<UIRow> box_slider_row = std::make_unique<UIRow>(SLIDER_SPACING);
    box_slider_row->setPlacement({.align = UIAlign::BottomCenter, .margin = BOX_SLIDER_ROW_BOTTOM_MARGIN});
    box_slider_row->addChild(std::move(box_width_slider));
    box_slider_row->addChild(std::move(box_height_slider));
    scene->ui().addChild(std::move(box_slider_row));

    return scene;
}
} // namespace

void addTransferScenes(SceneManager& scenes, UIState& ui_state, GameState& game_state)
{
    scenes.addScene(TransferScene::StartMenu, buildStartMenuScene(scenes, ui_state));
    scenes.addScene(TransferScene::Game, buildGameScene(ui_state, game_state));
    scenes.addScene(TransferScene::Pause, buildPauseScene(scenes, ui_state));
    scenes.addScene(TransferScene::TestVisual, buildTestVisualScene(ui_state, game_state));
}
