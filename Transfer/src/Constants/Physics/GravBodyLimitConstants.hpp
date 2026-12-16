// File: Transfer/src/Constants/Physics/GravBodyLimitConstants.hpp

#pragma once

// Standard Library Imports
#include <cstdint>

// Particle budget. Spawns are budgeted for the worst case (every macro body shattering into DEFAULT_FRAGMENT_COUNT
// particles), so physics can run in full and still never have more than this many particles.
// See PhysicsSystem::potentialParticleCount. 48k = the sandbox maximum of the v0 parameters
// (Notes/PHYSICS_REQUIREMENTS.md; was 20k until 2026-11-27). Past what the machine can tick in time, the simulation
// runs slower than requested (physics thread) while the frame rate holds.
constexpr uint32_t PARTICLE_COUNT_CAP = 48000;

// The most planets (macro bodies) at once. Planets drive the gameplay and stay few, particles are what scales (Marco,
// 2026-11-27: cap the planets, not the particles). Until the particle budget went to 100k, the budget itself limited
// planets to 25 (each reserves DEFAULT_FRAGMENT_COUNT for its fragments); this keeps that number on its own. It sizes
// the trajectory line buffers (TrajectoryConstants.hpp checks they fit) and the debug overlay.
constexpr uint32_t MACRO_BODY_COUNT_CAP = 25;

// The most see-through preview bodies drawn at once: a previewed cluster shows all of its particles, at most
// DEFAULT_FRAGMENT_COUNT (FragmentConstants.hpp checks that it fits); a previewed planet is just 1.
constexpr uint32_t PREVIEW_BODY_COUNT_CAP = 800;

// The largest mass and radius the spawn panel's sliders can give a new body (merges can grow bodies past them)
constexpr double GRAV_BODY_SPAWN_MASS_CAP = 1e10;
constexpr double GRAV_BODY_SPAWN_RADIUS_CAP = 600.0;

// No particle smaller than this survives: shattering only makes fragments at least this big, and cleanup removes
// particles that are smaller
constexpr double SURVIVING_PARTICLE_RADIUS_FLOOR = 1.0;
