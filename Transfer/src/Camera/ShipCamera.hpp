// File: Transfer/src/Camera/ShipCamera.hpp

#pragma once

// Custom Imports
#include "Camera/CameraState.hpp"
#include "DynamoEngine/Math/Vector2.hpp"

// The starship camera (C key; InputSystem::updateCamera toggles it, InputSystem::followShip moves it). Switched on, it
// keeps the gap between the view's center and the ship (CameraState::ship_follow_gap) and shrinks it every frame: the
// view glides over to the ship, then stays on it exactly, however fast the ship flies. On top of that the view leads
// the ship (CameraState::ship_lead_points): it looks ahead along the ship's motion, so the ship sits off center,
// behind.

// The world point at the center of the window
DynamoEngine::Vector2D viewCenter(const CameraState& camera_state);

// Moves the camera so `world_point` is at the center of the window. The zoom stays.
void centerViewOn(CameraState& camera_state, DynamoEngine::Vector2D world_point);

// One frame of closing the gap: it shrinks to ~37% every `smoothing_seconds`, the same at any frame rate, and
// becomes exactly (0, 0) once too small to see
DynamoEngine::Vector2D closeFollowGap(DynamoEngine::Vector2D gap, double frame_seconds, double smoothing_seconds);

// How far ahead of the ship the view's center should be (screen points): where the ship will be on screen
// `look_ahead_seconds` from now at `screen_velocity` (points per second), but never more than `max_lead_points` away
DynamoEngine::Vector2D targetLead(DynamoEngine::Vector2D screen_velocity, double look_ahead_seconds,
                                  double max_lead_points);

// Whether a world point is inside the world's edges (on an edge counts as inside)
bool isInsideWorld(DynamoEngine::Vector2D point, DynamoEngine::Vector2D world_min_corner,
                   DynamoEngine::Vector2D world_max_corner);
