// File: Transfer/src/Constants/Rendering/GPUBufferSizeConstants.hpp

#pragma once

// Standard Library Imports
#include <cstdint>

// Custom Imports
#include "Constants/Physics/GravBodyLimitConstants.hpp"

// Size of the body renderer's GPU buffers. Each macro body costs DEFAULT_FRAGMENT_COUNT of the particle budget but is
// only one body, so the budget also caps ALL bodies at PARTICLE_COUNT_CAP; on top of that, room for the spawn preview.
// If that's ever exceeded anyway, RenderSystem::uploadUnifiedBodies grows the buffers and logs a warning.
constexpr uint32_t INITIAL_BODY_GPU_BUFFER_CAPACITY = PARTICLE_COUNT_CAP + PREVIEW_BODY_COUNT_CAP;

// Arbitrary limit to number of UI vertices
constexpr uint32_t MAX_UI_VERTICES = 65536;

constexpr uint32_t MAX_STARSHIP_VERTICES = 32; // Unknown if needed
// Debug overlay (F3): 2 vertices per line. Each planet outline is 32 lines (at most MACRO_BODY_COUNT_CAP = 25
// planets), the ship's hitbox 6 lines, so this leaves plenty of room for future debug drawings
constexpr uint32_t MAX_DEBUG_LINE_VERTICES = 8192;

// Planning mode's trajectory lines, 2 vertices per segment. TrajectoryConstants.hpp checks the worst cases fit, so
// tuning the horizon can't silently cut lines off.
// Traced lines: written once, only new segments uploaded each frame (26 lines x 180 s x 30 points/s = ~281k, 11 MB)
constexpr uint32_t MAX_TRAJECTORY_LINE_VERTICES = 294912;
// Rebuilt every frame: the two previews (one line each), the time marks (sized on screen, so they follow the zoom)
// and the bright tips
constexpr uint32_t MAX_TRAJECTORY_FRAME_VERTICES = 16384;

// Velocity arrows: one per macro body while planning, plus the spawn aim's
constexpr int VERTICES_PER_VELOCITY_VECTOR = 9; // shaft quad (6) + arrowhead (3)
constexpr int MAX_VELOCITY_VECTOR_VERTICES = VERTICES_PER_VELOCITY_VECTOR * (MACRO_BODY_COUNT_CAP + 1);
