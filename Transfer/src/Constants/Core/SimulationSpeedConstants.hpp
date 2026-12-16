// File: Transfer/src/Constants/Core/SimulationSpeedConstants.hpp

#pragma once

// The speed slider's range: how much game time passes per real second (the physics ticks themselves never change)
constexpr double MIN_TIME_SCALE_FACTOR = 0.1;     // not 0: Planning mode is how time stops
constexpr double REGULAR_TIME_SCALE_FACTOR = 1.0; // 1x speed
constexpr double MAX_TIME_SCALE_FACTOR = 3.0;     // 3x speed

// The real simulation speed (what the machine actually delivers, shown as "Current Sim Speed" next to the FPS; see
// Core/PhysicsThread.hpp) is a moving average over this much real time
constexpr double REAL_SIM_SPEED_MOVING_AVG_WINDOW_SECONDS = 0.5;
