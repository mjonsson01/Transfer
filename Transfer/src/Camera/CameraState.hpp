// File: Transfer/src/Camera/CameraState.hpp

#pragma once

// Custom Imports
#include "Constants/Camera/CameraConstants.hpp"
#include "Constants/Core/WindowControlConstants.hpp"
#include "DynamoEngine/Math/Vector2.hpp"

// Standard Library Imports
#include <cstdint>

enum class VisorView : uint32_t
{
    Realistic = 0,
    Mass = 1,
    Charge = 2,
    Temperature = 3
};

struct CameraState
{
    double zoom = STARTUP_ZOOM_VALUE;
    double target_zoom = STARTUP_ZOOM_VALUE; // where scrolling sent the zoom; zoom eases toward it every frame
    DynamoEngine::Vector2D offset = {0.0, 0.0}; // pan offset
    // The starship camera (C): while on, the view follows the ship at the current zoom (Camera/ShipCamera.hpp).
    // The view's center = the ship + ship_follow_gap (world units: shrinks to (0, 0) after switching on, the glide)
    // + ship_lead_points (screen points: the look-ahead along the ship's motion).
    bool follow_ship = false;
    DynamoEngine::Vector2D ship_follow_gap = {0.0, 0.0};
    DynamoEngine::Vector2D ship_lead_points = {0.0, 0.0};

    float window_width = static_cast<float>(SCREEN_WIDTH);
    float window_height = static_cast<float>(SCREEN_HEIGHT);

    float max_display_width = static_cast<float>(SCREEN_WIDTH);
    float max_display_height = static_cast<float>(SCREEN_HEIGHT);

    float render_alpha;
    // TEMPORARY (camera limit check, 2026-11-25): how far keepViewInsideWorld pushed the camera back this frame (world
    // units), shown by the F3 readout. Remove together with that readout.
    DynamoEngine::Vector2D debug_view_push_back = {0.0, 0.0};
    VisorView visor_view = VisorView::Realistic;
};

// The view Tab switches to: Realistic -> Mass -> Charge -> Temperature -> back to Realistic
inline VisorView nextVisorView(VisorView view)
{
    switch (view)
    {
    case VisorView::Realistic:
        return VisorView::Mass;
    case VisorView::Mass:
        return VisorView::Charge;
    case VisorView::Charge:
        return VisorView::Temperature;
    case VisorView::Temperature:
        return VisorView::Realistic;
    }
    return VisorView::Realistic; // unreachable: every view is handled above
}