// File: Transfer/src/Scenes/LagrangeDemo.cpp
#include "Scenes/LagrangeDemo.hpp"

// Custom Imports
#include "Constants/Camera/CameraConstants.hpp"
#include "Constants/Core/WindowControlConstants.hpp"
#include "Constants/Physics/GlobalForceConstants.hpp"

// Standard Library Imports
#include <cmath>

// L4 sits 60 degrees ahead of the moon, at the corner of an equilateral triangle with the sun and the moon. Every body
// starts moving as if the whole system turned rigidly around the center of mass, which is what a circular orbit does.
// The sun must NOT be static: L4 only exists because the sun also circles the center of mass. (Checked with
// Notes/drafts/Harnesses/lagrange_l4_harness.cpp: this set-up stays within ~13 px of L4 for 20 orbits.)
void addLagrangeDemo(UniverseState& universe_state)
{
    constexpr double SUN_MASS = 1e8;
    constexpr double SUN_RADIUS = 80.0;
    constexpr double MOON_MASS = 1e6; // L4 is only stable when the sun is more than ~25x heavier than the moon
    constexpr double MOON_RADIUS = 20.0;
    constexpr double L4_MASS = 1.0; // tiny, so it doesn't disturb the other two
    constexpr double L4_RADIUS = 5.0;
    constexpr double SEPARATION = 900.0; // sun center to moon center

    // Centered where the camera looks at start-up
    const DynamoEngine::Vector2D center = {SCREEN_WIDTH / (2.0 * STARTUP_ZOOM_VALUE),
                                           SCREEN_HEIGHT / (2.0 * STARTUP_ZOOM_VALUE)};

    // The orbit's turning rate: the softened pull between sun and moon (softening = average radius, like
    // gravityForce in PhysicsSystem.cpp) bends both around the center of mass once per orbit
    const double softening = (SUN_RADIUS + MOON_RADIUS) / 2.0;
    const double softened_distance = std::sqrt(SEPARATION * SEPARATION + softening * softening);
    const double omega = std::sqrt(GRAVITATIONAL_CONSTANT * (SUN_MASS + MOON_MASS) /
                                   (softened_distance * softened_distance * softened_distance));

    // Positions relative to the center of mass: sun and moon on a horizontal line, L4 above it (60 degrees ahead)
    const double total_mass = SUN_MASS + MOON_MASS;
    const DynamoEngine::Vector2D sun_offset = {-SEPARATION * MOON_MASS / total_mass, 0.0};
    const DynamoEngine::Vector2D moon_offset = {SEPARATION * SUN_MASS / total_mass, 0.0};
    const DynamoEngine::Vector2D l4_offset = {sun_offset.x_val + SEPARATION * 0.5,
                                              -SEPARATION * std::sqrt(3.0) / 2.0}; // y grows downward on screen

    // Turning rigidly: velocity = omega x offset. With L4 above the line, the system turns counterclockwise on screen.
    auto make_body = [&](DynamoEngine::Vector2D offset, double mass, double radius)
    {
        GravitationalBody body;
        body.position = center + offset;
        body.previous_position = body.position;
        body.velocity = {omega * offset.y_val, -omega * offset.x_val};
        body.mass = mass;
        body.inv_mass = 1.0 / mass;
        body.radius = radius;
        body.is_macro = true;
        body.is_collidable = true;
        body.macro_identifier = 1; // one spawn ID for all three: Delete removes the whole demo
        return body;
    };

    universe_state.macro_bodies.push_back(make_body(sun_offset, SUN_MASS, SUN_RADIUS));
    universe_state.macro_bodies.push_back(make_body(moon_offset, MOON_MASS, MOON_RADIUS));
    universe_state.macro_bodies.push_back(make_body(l4_offset, L4_MASS, L4_RADIUS));
    universe_state.newest_spawn_id = 1;
}
