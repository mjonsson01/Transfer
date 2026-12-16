// File: Transfer/src/Constants/GameSystemConstants.hpp

#pragma once

// Standard Library Imports
#include <cstddef>

// Custom Imports
#include "Constants/EngineConstants.hpp"
// #ifndef GAME_SYSTEM_CONSTANTS_H
// #define GAME_SYSTEM_CONSTANTS_H

// FPS target for system
// constexpr int TARGET_FPS = 165;
// constexpr int TARGET_FPS = 60;
constexpr int TARGET_FPS = 120;

// Target frame delay in ms
const double FRAME_DELAY_MS = 1000.0 / TARGET_FPS;

// Delay to update the text of the rolling average frame counter UI Element
constexpr int FPS_UPDATE_DELTA_MS = 250;

// Time scaling factors to control rendering speed without changing the Physics
// System behaviors
const double MIN_TIME_SCALE_FACTOR = 0.1;     // negative is allowed and runs only due to alpha interpolation. Prevent 0
                                              // speed on slider since we now have Planning mode
const double REGULAR_TIME_SCALE_FACTOR = 1.0; // 1x speed
const double MAX_TIME_SCALE_FACTOR = 3.0;     // 3x speed
// The effective simulation speed (what the machine actually delivers, shown as "Current Sim Speed" next to the FPS;
// see Core/PhysicsThread.hpp) is measured over this much real time
constexpr double EFFECTIVE_SPEED_WINDOW_SECONDS = 0.5;

// Vertical and horizontal resolutions (starting resolution)

// can scale up as needed

// constexpr int SCREEN_HEIGHT = 1080;
// constexpr int SCREEN_WIDTH = 1920;
constexpr int SCREEN_HEIGHT = 720;
constexpr int SCREEN_WIDTH = 1280;

constexpr bool VIEW_DEBUG = false;
// Whether the player's ship is in the universe when the game starts (off for now, while other systems are ironed out)
constexpr bool RUN_GAME_WITH_PLAYER_SHIP = true;
// Demo: start with a sun, a moon and a small planet at the moon's L4 point, in planning mode (Scenes/LagrangeDemo)
constexpr bool START_WITH_LAGRANGE_DEMO = false;
// Planning mode's live 30 s prediction lines, each on its own: where a planet being placed goes (white), and where the
// ship goes if the burn is held (magenta; it bends around a planet being placed). The traced lines (I) are separate.
constexpr bool SHOW_PLANET_PREVIEW_TRAJECTORY = true;
constexpr bool SHOW_SHIP_PREVIEW_TRAJECTORY = true;

// Spawn presets on the number keys 1 to SPAWN_PRESET_COUNT: tap to load one, hold this long to save over it
constexpr int SPAWN_PRESET_COUNT = 4;
constexpr float SPAWN_PRESET_HOLD_SECONDS = 2.0f;

// --- Test scene tools (TestVisual scene only: entering it applies these, leaving it removes them) ---
// A collision box around the view when the test scene starts: bodies inside stay inside, bodies outside bounce off it
constexpr double TEST_COLLISION_BOX_WIDTH = 2000.0; // world pixels, what the box starts at
constexpr double TEST_COLLISION_BOX_HEIGHT = 2000.0;
constexpr double TEST_COLLISION_BOX_MIN_SIZE = 100.0; // the box sliders' range, for width and height
constexpr double TEST_COLLISION_BOX_MAX_SIZE = 8000.0;
// Planets, debris and the ship bounce off the WORLD's edges (the star field's extent, red outline) instead of leaving
// the world (WALL_RESTITUTION)
constexpr bool REFLECTIVE_WORLD_WALLS = false;

// The F4 profiler reports averages and 1% lows over this many frames, and refreshes after each window (1 s at 60
// FPS). Under 100 frames, the "1% low" is simply the slowest frame of the window.
constexpr size_t PROFILER_WINDOW_FRAMES = 60;
// Most lines the profiler overlay shows: the body counts, the ticks/frame line, a header, then one line per section
// that ran during the window. F5 registers 15 sections, so 18 lines at most (17 while debris-debris gravity is off).
// 18 also fits above the sliders in the smallest window (see the static_assert in TransferScenes.cpp). A
// report with more lines than this shows "(+N rows: see console)" on its last line (Game.cpp, fitToOverlay).
constexpr size_t MAX_PROFILER_LINES = 18;

const double MIN_ZOOM = 0.01;

const double MAX_ZOOM = 10.0;

const double STARTUP_ZOOM_VALUE = 0.35;
// How quickly the zoom eases toward where the scroll wheel sent it: the time for it to cover ~63% of the remaining
// way. Spreads a mouse wheel's whole-notch jumps over a few frames so they look as smooth as a trackpad.
const double CAMERA_ZOOM_SMOOTHING_SECONDS = 0.08;

// How fast the arrow keys pan the camera, in UI points per second (screen points at 1280 x 720; it grows with the
// window like the UI), so it feels the same at any zoom and any window size
const double CAMERA_KEY_PAN_SPEED = 900.0;

// The starship camera (C): how quickly the view glides over to the ship when switched on (the time to cover ~63% of
// the way), and how long the top-left "Camera: ..." line stays up afterwards
const double CAMERA_FOLLOW_SMOOTHING_SECONDS = 0.25;
const float CAMERA_MESSAGE_SECONDS = 2.0f;
// Its look-ahead: the view leads the ship by where it will be on screen this many seconds from now, at most
// CAMERA_MAX_LEAD_SHARE of the way from the window's center to its nearest edge. The lead itself eases (time to
// cover ~63% of a change), so steering swings the view around gently instead of snapping it.
const double CAMERA_LOOK_AHEAD_SECONDS = 0.5;
const double CAMERA_MAX_LEAD_SHARE = 0.35;
const double CAMERA_LEAD_SMOOTHING_SECONDS = 0.6;

// Velocity arrows: one per macro body while planning, plus the spawn aim's
constexpr int VERTICES_PER_VELOCITY_VECTOR = 9; // shaft quad (6) + arrowhead (3)
constexpr int MAX_VELOCITY_VECTOR_VERTICES = VERTICES_PER_VELOCITY_VECTOR * (MAX_MACRO_BODIES + 1);
