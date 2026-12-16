// File: Transfer/src/Camera/ShipCamera.cpp
#include "Camera/ShipCamera.hpp"

// Standard Library Imports
#include <cmath>

// A gap smaller than this (world units) is closed outright: far below a pixel at MAX_ZOOM
constexpr double SMALLEST_FOLLOW_GAP = 1.0e-3;

DynamoEngine::Vector2D viewCenter(const CameraState& camera_state)
{
    return {camera_state.window_width / (2.0 * camera_state.zoom) - camera_state.offset.x_val,
            camera_state.window_height / (2.0 * camera_state.zoom) - camera_state.offset.y_val};
}

void centerViewOn(CameraState& camera_state, DynamoEngine::Vector2D world_point)
{
    camera_state.offset.x_val = camera_state.window_width / (2.0 * camera_state.zoom) - world_point.x_val;
    camera_state.offset.y_val = camera_state.window_height / (2.0 * camera_state.zoom) - world_point.y_val;
}

DynamoEngine::Vector2D closeFollowGap(DynamoEngine::Vector2D gap, double frame_seconds, double smoothing_seconds)
{
    const DynamoEngine::Vector2D smaller_gap = gap * std::exp(-frame_seconds / smoothing_seconds);
    if (std::abs(smaller_gap.x_val) < SMALLEST_FOLLOW_GAP && std::abs(smaller_gap.y_val) < SMALLEST_FOLLOW_GAP)
    {
        return {0.0, 0.0};
    }
    return smaller_gap;
}

DynamoEngine::Vector2D targetLead(DynamoEngine::Vector2D screen_velocity, double look_ahead_seconds,
                                  double max_lead_points)
{
    const DynamoEngine::Vector2D lead = screen_velocity * look_ahead_seconds;
    const double lead_length = std::hypot(lead.x_val, lead.y_val);
    if (lead_length <= max_lead_points)
    {
        return lead;
    }
    return lead * (max_lead_points / lead_length); // same direction, shortened to the limit
}

bool isInsideWorld(DynamoEngine::Vector2D point, DynamoEngine::Vector2D world_min_corner,
                   DynamoEngine::Vector2D world_max_corner)
{
    return point.x_val >= world_min_corner.x_val && point.x_val <= world_max_corner.x_val &&
           point.y_val >= world_min_corner.y_val && point.y_val <= world_max_corner.y_val;
}
