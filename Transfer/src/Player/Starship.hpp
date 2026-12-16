// File: Transfer/src/Player/Starship.hpp

#pragma once

// Standard includes
#include <algorithm>
#include <vector>

// Custom includes
#include "DynamoEngine/Math/Vector2.hpp"
#include "Systems/Input/PlayerInput.hpp"
#include "Systems/Rendering/GPUTypes.hpp"

class Starship
{
  public:
    Starship();
    ~Starship();

    // --- Physics: PhysicsSystem calls these every tick, in this order ---
    // A/D: turns the ship for this tick
    void applyRotation(const ShipControls& controls);
    // Turns the ship by `direction` (+1 = A, -1 = D, 0 = none) for `seconds` at TURN_PER_TICK per tick of time.
    // applyRotation uses it for one tick; planning mode (time stopped) uses it with real frame time, like the throttle.
    void turn(int direction, double seconds);
    // How far A/D turn the ship per physics tick (radians): 6 rad/s, about one full turn per second
    static constexpr double TURN_PER_TICK = 0.05;
    // W/S: moves the throttle up or down (it holds when neither is held), then sets this tick's thrust acceleration
    // along the nose = throttle x THRUST_ACCELERATION
    void applyThrust(const ShipControls& controls);
    // Moves the throttle by `direction` (+1 up, -1 down, 0 hold) for `seconds` at THROTTLE_CHANGE_PER_SECOND, then
    // sets the thrust acceleration to match. applyThrust uses it for one tick; planning mode (time stopped) uses it
    // with real frame time, so the burn can be set up before time runs.
    void adjustThrottle(int direction, double seconds);
    // 0 = engine off, 1 = full thrust
    double throttle() const { return m_throttle; }
    // Velocity Verlet, the same two halves the bodies use. Phase 1: half kick with last tick's acceleration, then drift
    void applyVelocityVerletFirstHalfStep();
    // Called between the two phases, once the planets' pull at the ship's NEW position is known
    void setGravityForce(const DynamoEngine::Vector2D& gravitational_force);
    // Phase 2: the other half kick, with the new acceleration (gravity + thrust)
    void applyVelocityVerletSecondHalfStep();

    // The ship's center: its center of mass, and the middle of its sprite and hitbox
    DynamoEngine::Vector2D center() const;
    // Half the side of the ship's square; gravity uses it as the ship's size when softening the pull up close
    double halfSize() const { return m_ship_size * 0.5; }
    double mass() const { return m_mass; }
    // --- Collisions: PhysicsSystem::handleShipCollisions uses these ---
    DynamoEngine::Vector2D velocity() const { return m_velocity; }
    // A sudden change in momentum: the velocity changes by impulse / mass (a heavier ship changes less)
    void applyImpulse(const DynamoEngine::Vector2D& impulse);
    // Moves the ship without touching its velocity (pushing it out of something it overlaps)
    void moveBy(const DynamoEngine::Vector2D& offset);
    // Keeps the ship (its bounding circle) inside the box, turning its velocity back off any edge it was crossing
    void bounceInsideWalls(const DynamoEngine::Vector2D& box_min, const DynamoEngine::Vector2D& box_max,
                           double restitution);
    // The collision box: if the ship was inside it at the start of the tick it stays inside (bounceInsideWalls);
    // if it was outside, it bounces off the outside instead of entering
    void bounceOffBox(const DynamoEngine::Vector2D& box_min, const DynamoEngine::Vector2D& box_max, double restitution);
    // Distance from the center to the hitbox's farthest corner: nothing farther than this (plus its own radius)
    // can be touching the ship
    double boundingRadius() const;
    // The kinetic energy the ship's collisions absorbed during the last tick (0 if it hit nothing). Damage will be
    // calculated from this.
    void setLastImpactEnergy(double energy) { m_last_impact_energy = energy; }
    double lastImpactEnergy() const { return m_last_impact_energy; }

    void buildGeometry(std::vector<StarshipVertex>& starship_vertex_buffer);
    DynamoEngine::Vector2D getPointingVector();
    // The hitbox: a convex polygon in world space at the ship's current position and rotation, corners in outline
    // order (what DynamoEngine::circleVsConvexPolygon expects)
    std::vector<DynamoEngine::Vector2D> collisionPolygon() const;
    // How far the ship moved during the last physics tick (position - previous position). Subtracting it from a
    // world point gives that point one tick ago, which the renderer needs to interpolate it smoothly.
    DynamoEngine::Vector2D movementThisTick() const { return m_position - m_prev_position; }

    // --- Level files (Levels/LevelFile) ---
    // The top-left corner of the ship's square (center() is this + halfSize() on both axes)
    DynamoEngine::Vector2D position() const { return m_position; }
    // Radians; 0 = nose pointing up
    double rotation() const { return m_rotation; }
    // Puts the ship somewhere at rest this tick (no impact, thrust matching the throttle). Gravity is left at zero:
    // PhysicsSystem::prepareLoadedUniverse sets it.
    void placeAt(const DynamoEngine::Vector2D& top_left_position, const DynamoEngine::Vector2D& velocity,
                 double rotation, double throttle);

  private:
    // Turns an offset from the ship's center by the ship's rotation. The sprite and the hitbox both use this,
    // so they can never disagree about which way the ship is facing.
    DynamoEngine::Vector2D rotatedOffset(DynamoEngine::Vector2D offset) const;

    // The hitbox traced from FutureShip.png (its outline's convex hull simplified to 6 corners, covering 96.4% of it),
    // in the image's pixels: (0, 0) = top-left of the 2048 x 2048 image, y down, clockwise on screen.
    // Re-trace these if the sprite is redrawn.
    static constexpr double HITBOX_IMAGE_SIZE_PX = 2048.0;
    static constexpr DynamoEngine::Vector2D HITBOX_CORNERS_PX[6] = {
        {32.0, 1464.0},   // left wingtip
        {959.0, 366.0},   // nose, left side
        {1094.0, 366.0},  // nose, right side
        {2021.0, 1464.0}, // right wingtip
        {1242.0, 1744.0}, // tail fin, right corner
        {811.0, 1744.0},  // tail fin, left corner
    };
    // The ship's mass without fuel. Light next to planets (the mass slider goes up to 10^10), comparable to debris.
    static constexpr double DRY_MASS = 1000.0;
    double m_mass = DRY_MASS; // just the dry mass for now; fuel will be added on top (rocket equation)
    double m_last_impact_energy = 0.0;

    // Speed gained per second of full thrust (px/s^2). 1200 indicates "+10 px/s every tick" at 120 ticks/s.
    static constexpr double THRUST_ACCELERATION = 1200.0;
    // How fast W/S move the throttle: 1 = from off to full in one second of game time
    static constexpr double THROTTLE_CHANGE_PER_SECOND = 1.0;
    double m_throttle = 0.0; // 0..1, the engine setting: stays put when no key is held
    DynamoEngine::Vector2D m_thrust_acceleration =
        {};                                     // throttle x THRUST_ACCELERATION along the nose, set by applyThrust
    DynamoEngine::Vector2D m_acceleration = {}; // gravity + thrust, as of the end of the last tick
    DynamoEngine::Vector2D m_velocity = {};
    DynamoEngine::Vector2D m_position = {};
    double m_rotation = {};
    DynamoEngine::Vector2D m_prev_position = {};
    float m_ship_size = {};
};