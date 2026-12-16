// File: Transfer/src/Constants/Camera/CameraConstants.hpp

#pragma once

// Zoom range and the zoom the game starts at (MIN_ZOOM = fully zoomed out)
constexpr double MIN_ZOOM = 0.01;
constexpr double MAX_ZOOM = 10.0;
constexpr double STARTUP_ZOOM_VALUE = 0.35;
// How quickly the zoom eases toward where the scroll wheel sent it: the time for it to cover ~63% of the remaining
// way. Spreads a mouse wheel's whole-notch jumps over a few frames so they look as smooth as a trackpad.
constexpr double CAMERA_ZOOM_SMOOTHING_SECONDS = 0.08;

// How fast the arrow keys pan the camera, in UI points per second (screen points at 1280 x 720; it grows with the
// window like the UI), so it feels the same at any zoom and any window size
constexpr double CAMERA_KEY_PAN_SPEED = 900.0;

// The starship camera (C): how quickly the view glides over to the ship when switched on (the time to cover ~63% of
// the way), and how long the top-left "Camera: ..." line stays up afterwards
constexpr double CAMERA_FOLLOW_SMOOTHING_SECONDS = 0.25;
constexpr float CAMERA_MESSAGE_SECONDS = 2.0f;
// Its look-ahead: the view leads the ship by where it will be on screen this many seconds from now, at most
// CAMERA_MAX_LEAD_SHARE of the way from the window's center to its nearest edge. The lead itself eases (time to
// cover ~63% of a change), so steering swings the view around gently instead of snapping it.
constexpr double CAMERA_LOOK_AHEAD_SECONDS = 0.5;
constexpr double CAMERA_MAX_LEAD_SHARE = 0.35;
constexpr double CAMERA_LEAD_SMOOTHING_SECONDS = 0.6;
