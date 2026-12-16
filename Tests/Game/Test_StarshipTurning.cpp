// File: Tests/Game/Test_StarshipTurning.cpp

// Test Framework Imports
#include <gtest/gtest.h>

// Custom Imports
#include "Constants/Player/StarshipConstants.hpp"
#include "DynamoEngine/Constants/GlobalConstants.hpp"
#include "Player/Starship.hpp"
#include "Systems/Input/PlayerInput.hpp"

// Standard Library Imports
#include <cmath>

// A ship at rest somewhere, nose at `rotation`
static Starship makeShip(double rotation)
{
    Starship ship;
    ship.placeAt({100.0, 200.0}, {0.0, 0.0}, rotation, 0.5);
    return ship;
}

// One tick of A turns by exactly TURN_PER_TICK (bit for bit, as before turn() existed: the game must stay repeatable)
TEST(StarshipTurning, OneTickTurnsByExactlyTurnPerTick)
{
    Starship ship = makeShip(0.3);
    ShipControls controls;
    controls.rotation = 1; // A
    ship.applyRotation(controls);
    EXPECT_EQ(ship.rotation(), std::remainder(0.3 - STARSHIP_TURN_PER_TICK, DynamoEngine::TWO_PI));

    controls.rotation = -1; // D turns back
    ship.applyRotation(controls);
    EXPECT_NEAR(ship.rotation(), 0.3, 1e-15);
}

// Planning mode turns in real time at the same rate: half a second turns as far as 60 ticks
TEST(StarshipTurning, RealTimeTurnMatchesTicks)
{
    Starship by_time = makeShip(0.0);
    by_time.turn(-1, 0.5);

    Starship by_ticks = makeShip(0.0);
    ShipControls controls;
    controls.rotation = -1;
    for (int tick = 0; tick < 60; tick++) // 0.5 s at 120 ticks per second
    {
        by_ticks.applyRotation(controls);
    }
    // Not exact: PHYSICS_TIME_STEP is a float (1/120 stored as 0.0083333337), so 0.5 s is 59.99999 ticks
    EXPECT_NEAR(by_time.rotation(), by_ticks.rotation(), 1e-6);
}

// No A or D: no turn, however long
TEST(StarshipTurning, NoTurnWithoutInput)
{
    Starship ship = makeShip(1.25);
    ship.turn(0, 0.5);
    EXPECT_EQ(ship.rotation(), 1.25);
}
