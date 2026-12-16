// File: Transfer/src/Constants/Player/StarshipConstants.hpp

#pragma once

// Custom Imports
#include "DynamoEngine/Math/Vector2.hpp"

// How far A/D turn the ship per physics tick (radians): 6 rad/s, about one full turn per second
constexpr double STARSHIP_TURN_PER_TICK = 0.05;

// The hitbox traced from FutureShip.png (its outline's convex hull simplified to 6 corners, covering 96.4% of it),
// in the image's pixels: (0, 0) = top-left of the 2048 x 2048 image, y down, clockwise on screen.
// Re-trace these if the sprite is redrawn.
constexpr double STARSHIP_HITBOX_IMAGE_SIZE_PX = 2048.0;
constexpr DynamoEngine::Vector2D STARSHIP_HITBOX_CORNERS_PX[6] = {
    {32.0, 1464.0},   // left wingtip
    {959.0, 366.0},   // nose, left side
    {1094.0, 366.0},  // nose, right side
    {2021.0, 1464.0}, // right wingtip
    {1242.0, 1744.0}, // tail fin, right corner
    {811.0, 1744.0},  // tail fin, left corner
};

// The ship's mass without fuel. Light next to planets (the mass slider goes up to 10^10), comparable to particles.
constexpr double STARSHIP_DRY_MASS = 1000.0;

// Speed gained per second of full thrust (px/s^2). 1200 indicates "+10 px/s every tick" at 120 ticks/s.
constexpr double STARSHIP_THRUST_ACCELERATION = 1200.0;
// How fast W/S move the throttle: 1 = from off to full in one second of game time
constexpr double STARSHIP_THROTTLE_CHANGE_PER_SECOND = 1.0;
