// File: Transfer/src/Constants/Physics/TrajectoryConstants.hpp

#pragma once

// Standard Library Imports
#include <cstdint>

// Custom Imports
#include "Constants/Physics/GravBodyLimitConstants.hpp"
#include "Constants/Physics/PhysicsTimingConstants.hpp"
#include "Constants/Rendering/GPUBufferSizeConstants.hpp"

// --- Trajectory prediction (planning mode) ---
constexpr float TRAJECTORY_TRACE_SPEED = 15.0f;          // game seconds predicted per real second: how fast lines grow
constexpr int MAX_TRACE_TICKS_PER_FRAME = 64;            // never more prediction ticks than this in one frame
constexpr double MAX_TRACE_MILLISECONDS_PER_FRAME = 4.0; // ...nor more time: heavy scenes trace slower, not choppier
constexpr double MAX_PREVIEW_MILLISECONDS_PER_FRAME = 4.0;  // each preview's own share (they have no speed limit)
constexpr int TRAJECTORY_TICKS_PER_POINT = 4;               // record a point every 4 ticks (30 points per game second)
constexpr float TRAJECTORY_HORIZON_SECONDS = 180.0f;        // how far ahead the lines reach
constexpr float TRAJECTORY_PREVIEW_HORIZON_SECONDS = 30.0f; // how far ahead the previews reach
constexpr float TRAJECTORY_TIME_MARK_SECONDS = 5.0f;        // a time mark on every line every 5 game seconds

// The trajectory line buffers must hold the worst case (2 vertices per segment or mark). Traced lines: every planet
// allowed (MACRO_BODY_COUNT_CAP), plus the ship, each to the full horizon. The per-frame buffer: the two previews
// (ship and grav body, each to the preview horizon, with marks), the traced lines' time marks, and the bright tips
// (allowing up to 8 segments each).
// Raising the horizon or the point rate without raising the limits in GPUBufferSizeConstants.hpp stops the build here.
constexpr uint32_t MAX_TRACED_TRAJECTORY_PATHS = MACRO_BODY_COUNT_CAP + 1; // + 1: the ship
constexpr uint32_t TRAJECTORY_SEGMENTS_PER_PATH =
    static_cast<uint32_t>(TRAJECTORY_HORIZON_SECONDS * INV_PHYSICS_TIME_STEP) / TRAJECTORY_TICKS_PER_POINT;
constexpr uint32_t TRAJECTORY_MARKS_PER_PATH =
    static_cast<uint32_t>(TRAJECTORY_HORIZON_SECONDS / TRAJECTORY_TIME_MARK_SECONDS) + 1;
static_assert(
    MAX_TRACED_TRAJECTORY_PATHS * 2 * TRAJECTORY_SEGMENTS_PER_PATH <= MAX_TRAJECTORY_LINE_VERTICES,
    "traced trajectory lines wouldn't fit MAX_TRAJECTORY_LINE_VERTICES: raise it (GPUBufferSizeConstants.hpp)");
constexpr uint32_t TRAJECTORY_PREVIEW_SEGMENTS =
    static_cast<uint32_t>(TRAJECTORY_PREVIEW_HORIZON_SECONDS * INV_PHYSICS_TIME_STEP) / TRAJECTORY_TICKS_PER_POINT + 1;
constexpr uint32_t TRAJECTORY_PREVIEW_MARKS =
    static_cast<uint32_t>(TRAJECTORY_PREVIEW_HORIZON_SECONDS / TRAJECTORY_TIME_MARK_SECONDS) + 1;
static_assert(
    2 * 2 * (TRAJECTORY_PREVIEW_SEGMENTS + TRAJECTORY_PREVIEW_MARKS) +
            MAX_TRACED_TRAJECTORY_PATHS * 2 * TRAJECTORY_MARKS_PER_PATH + (MAX_TRACED_TRAJECTORY_PATHS + 1) * 2 * 8 <=
        MAX_TRAJECTORY_FRAME_VERTICES,
    "previews + time marks + tips wouldn't fit MAX_TRAJECTORY_FRAME_VERTICES: raise it (GPUBufferSizeConstants.hpp)");
