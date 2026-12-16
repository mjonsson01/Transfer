// File: Transfer/src/Constants/Physics/HeatConstants.hpp

#pragma once

// Only bodies with thermodynamics change temperature. Units: 1 px = 1 m and 1 mass unit = 1 kg, so 1/2 m v^2 is in
// joules, and joules / (kg * SPECIFIC_HEAT) is kelvin.

// --- The material (one, rock-like, for everything) ---
constexpr double SPAWN_TEMPERATURE = 300.0; // K, every body's default (the temperature slider starts here)
constexpr double SPACE_TEMPERATURE = 3.0;   // K, what every body cools toward
constexpr double SPECIFIC_HEAT = 3000.0;    // J to warm 1 kg by 1 K (3x real rock, so collisions heat a third as much)

// --- Losing and sharing heat ---
// Newton cooling: a body loses ~63% of its gap to SPACE_TEMPERATURE in this many seconds per px of radius
constexpr double COOLING_SECONDS_PER_RADIUS = 6.0;
// Two touching bodies close this share of their temperature gap every tick (the lighter one moves more)
constexpr double CONDUCTION_SHARE_PER_TICK = 0.0067;

// --- Collisions: the share of the kinetic energy a collision loses that becomes heat ---
constexpr double SHATTER_HEAT_SHARE = 0.35;
constexpr double SHATTER_FAR_SIDE_HEAT_RATIO = 0.1; // heat per kg on the far side of a shattered body, vs at impact
constexpr double MERGE_HEAT_SHARE = 0.2;            // small: a merge's temperature is mostly the mass-weighted mix
constexpr double HARD_BOUNCE_HEAT_SHARE = 0.5;      // bounces at HARD_BOUNCE_MIN_SPEED or faster
constexpr double GENTLE_BOUNCE_HEAT_SHARE = 0.02;   // slower bounces (tiny: resting piles jitter)
constexpr double HARD_BOUNCE_MIN_SPEED = 400.0;     // px/s
// A body resting on another still runs into it every tick, at about one tick of gravity's speed (more while it
// jitters). That isn't an impact: the energy of this many ticks of gravity comes off a bounce before it heats.
constexpr double RESTING_GRAVITY_TICKS = 2.0;

// --- Bounciness by temperature: solid, then molten (soft), then vapor (stiff again). Not for bounce bodies. ---
// Restitution falls from ELASTIC_RESTITUTION to MOLTEN_RESTITUTION between the melt temperatures, then climbs back to
// ELASTIC_RESTITUTION between the vapor temperatures (vapor pushes back with pressure)
constexpr double MELT_START_TEMPERATURE = 1000.0;   // K, rock starts to glow and soften
constexpr double MELT_END_TEMPERATURE = 3000.0;     // K, fully molten
constexpr double MOLTEN_RESTITUTION = 0.45;         // barely bounces
constexpr double VAPOR_START_TEMPERATURE = 10000.0; // K, white-hot: starts stiffening
constexpr double VAPOR_END_TEMPERATURE = 30000.0;   // K, blue-white: fully vapor
