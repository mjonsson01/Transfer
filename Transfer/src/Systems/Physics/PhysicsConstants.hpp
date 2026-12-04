// File: Transfer/src/Systems/Physics/PhysicsConstants.hpp

#pragma once
#include "Constants/EngineConstants.hpp"

// Global Physics DT
constexpr float PHYSICS_TIME_STEP = 1.0f / 120.0f; // 120Hz physics update rate
constexpr float INV_PHYSICS_TIME_STEP = 120.0f;
// The most game time the physics thread may owe, in ticks (PhysicsThread). When ticks take longer than the game time
// they cover, the owed time grows; beyond this it is DROPPED instead of piling up: the simulation runs slower than
// the speed slider asks ("Current Sim Speed" next to the FPS), while the main thread keeps rendering at full frame
// rate. The ticks themselves never change, so results don't either.
constexpr int MAX_PHYSICS_BACKLOG_TICKS = 8;
// How often the debris is re-sorted by grid cell (UniformParticleGrid::sortByCell). Particles move less than a cell per
// tick, so the order stays nearly right in between; 1 = every tick (what a GPU version would do: sorting is cheap
// there)
constexpr int DEBRIS_SORT_INTERVAL_TICKS = 8;
// The debris moves in this many shorter steps per tick (planets and the ship: one step per tick). Shorter steps,
// steadier piles; each step runs the debris collisions again, so the debris cost grows with it.
constexpr int DEBRIS_SUBSTEPS = 1;
// Helper threads for the loops where each body only changes itself (Verlet, gravity on debris, walls and box): the
// physics thread and PHYSICS_HELPER_THREADS helpers split those loops. Results are the same for any number.
constexpr int PHYSICS_HELPER_THREADS = 3;

// --- Trajectory prediction (planning mode) ---
constexpr float TRAJECTORY_TRACE_SPEED = 15.0f;          // game seconds predicted per real second: how fast lines grow
constexpr int MAX_TRACE_TICKS_PER_FRAME = 64;            // never more prediction ticks than this in one frame
constexpr double MAX_TRACE_MILLISECONDS_PER_FRAME = 4.0; // ...nor more time: heavy scenes trace slower, not choppier
constexpr double MAX_PREVIEW_MILLISECONDS_PER_FRAME = 4.0; // the placement preview's own share (it has no speed limit)
constexpr int TRAJECTORY_TICKS_PER_POINT = 4;              // record a point every 4 ticks (30 points per game second)
constexpr float TRAJECTORY_HORIZON_SECONDS = 180.0f;       // how far ahead the lines reach
constexpr float TRAJECTORY_TIME_MARK_SECONDS = 5.0f;       // a time mark on every line every 5 game seconds

// Grav constant, default to 1, scale other values
constexpr double GRAVITATIONAL_CONSTANT = 1.0;

// Collision Behavior Management constants
constexpr double MIN_BODY_BODY_ACCRETION_THRESHOLD_RATIO = 10.0;     // 10x mass ratio allows for accretion
constexpr double MIN_BODY_PARTICLE_ACCRETION_THRESHOLD_RATIO = 10.0; // 10x mass ratio allows for accretion
constexpr double ELASTIC_RESTITUTION = 0.98; // one value for every bounce until materials have their own
constexpr double MUTUAL_SHATTER_MASS_RATIO_THRESHOLD = 10.0; // below this heavy/light ratio, both bodies shatter
constexpr double MAX_ACCRETION_COLLISION_SPEED = 160000.0;   // in px/s (in world space) need to rescale later to m/s
constexpr double MIN_SHATTER_SPEED = 400.0;                  // in px/s (in world space) need to rescale later to m/s
// How bouncy the player's ship is: the share of its closing speed it keeps after hitting something (0 = stops dead,
// 1 = no energy lost). 0.2 keeps a fifth of the speed, 4% of the impact energy: a dull thud. The rest is the
// impact energy that damage will be calculated from.
constexpr double SHIP_RESTITUTION = 0.2;
// The share of its speed a body keeps when it bounces off a wall: a reflective world edge or the test scene's
// collision box (1 = a perfect mirror)
constexpr double WALL_RESTITUTION = 1.0;

// --- Liquids and gases (Materials.hpp has each material's own viscosity and cohesion) ---
constexpr double FLUID_REACH = 1.25;             // fluid forces reach this many times the touching distance
constexpr double LIQUID_RESTITUTION = 0.1;       // true restitution of contacts with a liquid
constexpr double GAS_RESTITUTION = 0.0;          // true restitution of contacts with a gas
constexpr double SLUSH_VISCOSITY = 0.5;          // viscosity of a liquid about to freeze, and of fused particles
constexpr double GAS_VISCOSITY = 0.01;           // viscosity between gas particles
constexpr double GAS_PRESSURE_PER_KELVIN = 10.0; // px/s^2 of push per K between two gas particles on top of each other

// --- Heat and phases (thermodynamics on) ---
constexpr double SPACE_TEMPERATURE = 3.0;          // K that bodies cool toward
constexpr double COOLING_SECONDS_PER_RADIUS = 8.0; // cooling time (losing ~63% of the gap to space) per px of radius
constexpr double CONDUCTION_SHARE_PER_TICK = 0.02; // how far two touching bodies move toward one temperature per tick
constexpr double IMPACT_HEAT_SHARE = 0.5;          // share of a shattering impact's energy that becomes heat
constexpr double IMPACT_HEAT_FAR_SIDE_SHARE = 0.1; // heat per kg on a shattered body's far side, vs the impact point
constexpr uint32_t PROMOTION_MIN_PARTICLES = 50;   // smallest fused group that becomes a solid body
constexpr uint64_t PROMOTION_INTERVAL_TICKS = 60;  // how often promotion looks for fused groups

// Inactive for now, used if we reenable particle particle accretion and promotion
constexpr double MIN_PARTICLE_PARTICLE_ACCRETION_THRESHOLD_RATIO = 8.0;
constexpr double PARTICLE_PROMOTION_RADIUS_THRESHOLD =
    24.0; // Globe frame radius at which a particle promotes into a shatterable macro body

// Fragment generation constants (density-factor + sunflower-spiral substitution)
constexpr double GOLDEN_ANGLE = 2.399963229728653; // pi * (3 - sqrt(5)), the Vogel/sunflower spiral angle
constexpr double OVERLAP_MARGIN = 0.75;            // fragment radius vs. exact area-match
constexpr double IMPACT_SKEW_GROWTH_FACTOR = 3.0;  // max radius growth multiple far from impact point
constexpr uint32_t DEFAULT_FRAGMENT_COUNT = 800;   // fragments per shattered body, regardless of body size
// A cluster's spawn preview draws up to DEFAULT_FRAGMENT_COUNT particles, so the renderer reserves that much room
static_assert(DEFAULT_FRAGMENT_COUNT <= MAX_PREVIEW_BODIES, "the cluster preview wouldn't fit MAX_PREVIEW_BODIES");

// The trajectory line buffers must hold the worst case (2 vertices per segment or mark). Traced lines: every planet
// allowed (MAX_MACRO_BODIES), plus the ship, each to the full horizon. The per-frame buffer: the placement preview
// (one full line with its marks), the traced lines' time marks, and the bright tips (allowing up to 8 segments each).
// Raising the horizon or the point rate without raising the limits in EngineConstants.hpp stops the build here.
constexpr uint32_t MAX_TRACED_TRAJECTORY_PATHS = MAX_MACRO_BODIES + 1; // + 1: the ship
constexpr uint32_t TRAJECTORY_SEGMENTS_PER_PATH =
    static_cast<uint32_t>(TRAJECTORY_HORIZON_SECONDS * INV_PHYSICS_TIME_STEP) / TRAJECTORY_TICKS_PER_POINT;
constexpr uint32_t TRAJECTORY_MARKS_PER_PATH =
    static_cast<uint32_t>(TRAJECTORY_HORIZON_SECONDS / TRAJECTORY_TIME_MARK_SECONDS) + 1;
static_assert(MAX_TRACED_TRAJECTORY_PATHS * 2 * TRAJECTORY_SEGMENTS_PER_PATH <= MAX_TRAJECTORY_LINE_VERTICES,
              "traced trajectory lines wouldn't fit MAX_TRAJECTORY_LINE_VERTICES: raise it (EngineConstants.hpp)");
static_assert(2 * (TRAJECTORY_SEGMENTS_PER_PATH + TRAJECTORY_MARKS_PER_PATH) +
                      MAX_TRACED_TRAJECTORY_PATHS * 2 * TRAJECTORY_MARKS_PER_PATH +
                      (MAX_TRACED_TRAJECTORY_PATHS + 1) * 2 * 8 <=
                  MAX_TRAJECTORY_FRAME_VERTICES,
              "preview + time marks + tips wouldn't fit MAX_TRAJECTORY_FRAME_VERTICES: raise it (EngineConstants.hpp)");
