// File: Transfer/src/Constants/Physics/CollisionConstants.hpp

#pragma once

// Collision Behavior Management constants
constexpr double MIN_BODY_BODY_ACCRETION_THRESHOLD_RATIO = 10.0;     // 10x mass ratio allows for accretion
constexpr double MIN_BODY_PARTICLE_ACCRETION_THRESHOLD_RATIO = 10.0; // 10x mass ratio allows for accretion
constexpr double ELASTIC_RESTITUTION = 0.96; // one value for every bounce until materials have their own
constexpr double MUTUAL_SHATTER_MASS_RATIO_THRESHOLD = 10.0; // below this heavy/light ratio, both bodies shatter
constexpr double MAX_ACCRETION_COLLISION_SPEED = 160000.0;   // in px/s (in world space) need to rescale later to m/s
constexpr double MIN_SHATTER_SPEED = 400.0;                  // in px/s (in world space) need to rescale later to m/s
// How bouncy the player's ship is: the share of its closing speed it keeps after hitting something (0 = stops dead,
// 1 = no energy lost). 0.2 keeps a fifth of the speed, 4% of the impact energy: a dull thud. The rest is the
// impact energy that damage will be calculated from.
constexpr double SHIP_RESTITUTION = 0.2;
// The share of its speed a body keeps when it bounces off a wall: a reflective world edge or the collision box
// (1 = a perfect mirror)
constexpr double WALL_RESTITUTION = 1.0;

// Inactive for now, used if we reenable particle particle accretion and promotion
constexpr double MIN_PARTICLE_PARTICLE_ACCRETION_THRESHOLD_RATIO = 8.0;
// Globe frame radius at which a particle promotes into a shatterable macro body
constexpr double PARTICLE_PROMOTION_RADIUS_THRESHOLD = 24.0;
