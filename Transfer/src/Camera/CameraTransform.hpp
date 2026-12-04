// File: Transfer/src/Camera/CameraTransform.hpp

#pragma once

#include "Camera/CameraState.hpp"
#include "DynamoEngine/Math/Vector2.hpp"

inline DynamoEngine::Vector2D screenToWorldCoordinates(const DynamoEngine::Vector2D& screen_point,
                                                       const CameraState& camera_state)
{
    return (screen_point / camera_state.zoom) - camera_state.offset;
}