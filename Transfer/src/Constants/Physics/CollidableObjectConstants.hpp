// File: Transfer/src/Constants/Physics/CollidableObjectConstants.hpp

#pragma once

// The collision box (made by the test scene for now): bodies inside stay inside, bodies outside bounce off it
// (WALL_RESTITUTION, CollisionConstants.hpp)
constexpr double COLLISION_BOX_INITIAL_WIDTH = 2000.0; // world pixels
constexpr double COLLISION_BOX_INITIAL_HEIGHT = 2000.0;
constexpr double COLLISION_BOX_MIN_SIZE = 100.0; // the box sliders' range, for width and height
constexpr double COLLISION_BOX_MAX_SIZE = 8000.0;
