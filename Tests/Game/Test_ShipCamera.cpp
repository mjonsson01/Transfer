// File: Tests/Game/Test_ShipCamera.cpp

// Test Framework Imports
#include <gtest/gtest.h>

// Custom Imports
#include "Camera/CameraTransform.hpp"
#include "Camera/ShipCamera.hpp"
#include "Constants/Camera/CameraConstants.hpp"

// Standard Library Imports
#include <cmath>

// A camera at some zoom in a MacBook Air sized window
static CameraState makeCamera(double zoom)
{
    CameraState camera;
    camera.zoom = zoom;
    camera.target_zoom = zoom;
    camera.window_width = 1512.0f;
    camera.window_height = 982.0f;
    camera.offset = {123.0, -45.0};
    return camera;
}

TEST(ShipCamera, CenteringPutsThePointInTheMiddleOfTheWindow)
{
    const double zooms[] = {MIN_ZOOM, STARTUP_ZOOM_VALUE, MAX_ZOOM};
    for (double zoom : zooms)
    {
        CameraState camera = makeCamera(zoom);
        const DynamoEngine::Vector2D point = {5000.0, -2500.0};
        const double zoom_before = camera.zoom;
        centerViewOn(camera, point);

        EXPECT_NEAR(viewCenter(camera).x_val, point.x_val, 1e-6);
        EXPECT_NEAR(viewCenter(camera).y_val, point.y_val, 1e-6);
        const DynamoEngine::Vector2D on_screen = worldToScreenCoordinates(point, camera);
        EXPECT_NEAR(on_screen.x_val, camera.window_width / 2.0, 1e-6);
        EXPECT_NEAR(on_screen.y_val, camera.window_height / 2.0, 1e-6);
        EXPECT_EQ(camera.zoom, zoom_before); // centering never zooms
    }
}

TEST(ShipCamera, ScreenAndWorldCoordinatesAreOpposites)
{
    const CameraState camera = makeCamera(0.7);
    const DynamoEngine::Vector2D world_point = {-300.0, 812.5};
    const DynamoEngine::Vector2D back = screenToWorldCoordinates(worldToScreenCoordinates(world_point, camera), camera);
    EXPECT_NEAR(back.x_val, world_point.x_val, 1e-9);
    EXPECT_NEAR(back.y_val, world_point.y_val, 1e-9);
}

// After one smoothing time the gap is down to 1/e (~37%) of what it was
TEST(ShipCamera, GapShrinksToAboutAThirdEverySmoothingTime)
{
    const DynamoEngine::Vector2D gap = closeFollowGap({1000.0, -400.0}, 0.25, 0.25);
    EXPECT_NEAR(gap.x_val, 1000.0 / std::exp(1.0), 1e-9);
    EXPECT_NEAR(gap.y_val, -400.0 / std::exp(1.0), 1e-9);
}

// Two half-length frames close the gap as much as one full frame: the glide is the same at any frame rate
TEST(ShipCamera, GapClosesTheSameAtAnyFrameRate)
{
    const DynamoEngine::Vector2D start = {1000.0, -400.0};
    const DynamoEngine::Vector2D one_frame = closeFollowGap(start, 1.0 / 60.0, 0.25);
    const DynamoEngine::Vector2D two_frames =
        closeFollowGap(closeFollowGap(start, 1.0 / 120.0, 0.25), 1.0 / 120.0, 0.25);
    EXPECT_NEAR(one_frame.x_val, two_frames.x_val, 1e-9);
    EXPECT_NEAR(one_frame.y_val, two_frames.y_val, 1e-9);
}

// The glide ends: after a few seconds the gap is exactly zero, so the view sits on the ship, not near it
TEST(ShipCamera, GapEndsAtExactlyZero)
{
    DynamoEngine::Vector2D gap = {1.0e4, -1.0e4}; // over two screen widths at startup zoom
    for (int frame = 0; frame < 600; frame++)     // 5 s at 120 FPS
    {
        gap = closeFollowGap(gap, 1.0 / 120.0, 0.25);
    }
    EXPECT_EQ(gap.x_val, 0.0);
    EXPECT_EQ(gap.y_val, 0.0);
}

TEST(ShipCamera, InsideWorldCountsTheEdges)
{
    const DynamoEngine::Vector2D min_corner = {-100.0, -50.0};
    const DynamoEngine::Vector2D max_corner = {100.0, 50.0};
    EXPECT_TRUE(isInsideWorld({0.0, 0.0}, min_corner, max_corner));
    EXPECT_TRUE(isInsideWorld({100.0, -50.0}, min_corner, max_corner)); // on a corner
    EXPECT_FALSE(isInsideWorld({100.1, 0.0}, min_corner, max_corner));
    EXPECT_FALSE(isInsideWorld({0.0, -50.1}, min_corner, max_corner));
}

// Slow enough: the view leads the ship by exactly where it will be on screen after the look-ahead time
TEST(ShipCamera, LeadIsWhereTheShipWillBeWhenUnderTheLimit)
{
    const DynamoEngine::Vector2D lead = targetLead({200.0, -100.0}, 0.5, 300.0);
    EXPECT_NEAR(lead.x_val, 100.0, 1e-9);
    EXPECT_NEAR(lead.y_val, -50.0, 1e-9);
    const DynamoEngine::Vector2D at_rest = targetLead({0.0, 0.0}, 0.5, 300.0);
    EXPECT_EQ(at_rest.x_val, 0.0);
    EXPECT_EQ(at_rest.y_val, 0.0);
}

// Fast: the lead stops at the limit but keeps pointing the way the ship moves
TEST(ShipCamera, LeadStopsAtTheLimitInTheSameDirection)
{
    const DynamoEngine::Vector2D lead = targetLead({3000.0, 4000.0}, 0.5, 300.0); // would be (1500, 2000)
    EXPECT_NEAR(std::hypot(lead.x_val, lead.y_val), 300.0, 1e-9);
    EXPECT_NEAR(lead.x_val, 180.0, 1e-9); // 3 : 4, like the velocity
    EXPECT_NEAR(lead.y_val, 240.0, 1e-9);
}
