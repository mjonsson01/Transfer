// File: Transfer/src/Scenes/VisorKey.hpp

#pragma once

// Custom Imports
#include "Camera/CameraState.hpp"
#include "DynamoEngine/UI/UIElement.hpp"
#include "Scenes/ColorKey.hpp"

// The color scale of the current visor view (Mass and Temperature; the other views draw nothing)
class VisorKey : public DynamoEngine::UIElement
{
  public:
    explicit VisorKey(const CameraState& camera_state) : m_camera_state(camera_state) {}

    void draw(DynamoEngine::UIGeometryBuilder& builder) const override;

  private:
    // The color scale for `view`, or nullptr for views without one
    const ColorKey* visorColorKeyFor(VisorView view) const;

    const CameraState& m_camera_state; // visor_view says which scale to draw
};
