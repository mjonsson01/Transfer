// File: Transfer/src/Constants/Physics/PhysicsTimingConstants.hpp

#pragma once

// Global Physics DT
constexpr float PHYSICS_TIME_STEP = 1.0f / 120.0f; // 120Hz physics update rate
constexpr float INV_PHYSICS_TIME_STEP = 120.0f;
// The most game time the physics thread may owe, in ticks (PhysicsThread). When ticks take longer than the game time
// they cover, the owed time grows; beyond this it is DROPPED instead of piling up: the simulation runs slower than
// the speed slider asks ("Current Sim Speed" next to the FPS), while the main thread keeps rendering at full frame
// rate. The ticks themselves never change, so results don't either.
constexpr int MAX_PHYSICS_BACKLOG_TICKS = 8;
// How often the particles are re-sorted by grid cell (UniformParticleGrid::sortByCell). Particles move less than a
// cell per tick, so the order stays nearly right in between; 1 = every tick (what a GPU version would do: sorting is
// cheap there)
constexpr int PARTICLE_SORT_INTERVAL_TICKS = 8;
// The particles move in this many shorter steps per tick (planets and the ship: one step per tick). Shorter steps,
// steadier piles; each step runs the particle collisions again, so the particle cost grows with it.
constexpr int PARTICLE_SUBSTEPS = 1;
// Helper threads for the loops where each body only changes itself (Verlet, gravity on particles, walls and box): the
// physics thread and PHYSICS_HELPER_THREADS helpers split those loops. Results are the same for any number.
constexpr int PHYSICS_HELPER_THREADS = 3;
