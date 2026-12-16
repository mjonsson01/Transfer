// File: Transfer/src/Scenes/SpawnPresetBar.hpp

#pragma once

// Custom Imports
#include "Core/UIState.hpp"
#include "DynamoEngine/UI/UIElement.hpp"

// The spawn presets on the number keys, as a "Spawn Presets" label over a row of numbered boxes: [1][2][3][4]
//   empty: outline only, saved: grey, selected: white. The key being held fills up until it saves.
class SpawnPresetBar : public DynamoEngine::UIElement
{
  public:
    explicit SpawnPresetBar(const UIState& ui_state) : m_ui_state(ui_state) {}

    void draw(DynamoEngine::UIGeometryBuilder& builder) const override;

  private:
    const UIState& m_ui_state; // the presets, the selected one and the held key
};
