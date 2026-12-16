// File: Transfer/src/Scenes/SpawnPresetBar.cpp
#include "Scenes/SpawnPresetBar.hpp"
#include "Constants/Scenes/SpawnPresetBarConstants.hpp"
#include "Constants/Scenes/UIColorConstants.hpp"
#include "Constants/Scenes/UserGravBodySpawnPresetConstants.hpp"

// Standard Library Imports
#include <string>

void SpawnPresetBar::draw(DynamoEngine::UIGeometryBuilder& builder) const
{
    builder.addText("Spawn Presets", {m_rect.x, m_rect.y}, UI_TEXT_COLOR, SPAWN_PRESET_BAR_TEXT_SIZE);

    const float boxes_top = m_rect.y + SPAWN_PRESET_BAR_LABEL_HEIGHT;
    for (int index = 0; index < SPAWN_PRESET_COUNT; ++index)
    {
        const SDL_FRect box = {m_rect.x + index * (SPAWN_PRESET_BAR_BOX_SIZE + SPAWN_PRESET_BAR_BOX_GAP), boxes_top,
                               SPAWN_PRESET_BAR_BOX_SIZE, SPAWN_PRESET_BAR_BOX_SIZE};
        const bool is_selected = (index == m_ui_state.getSelectedSpawnPreset());
        const bool is_saved = m_ui_state.isSpawnPresetSaved(index);

        if (is_selected)
        {
            builder.addRect(box, SPAWN_PRESET_BAR_SELECTED_FILL_COLOR);
        }
        else if (is_saved)
        {
            builder.addRect(box, SPAWN_PRESET_BAR_SAVED_FILL_COLOR);
        }

        // Holding this preset's key: a fill rising from the bottom, full when it saves
        if (index == m_ui_state.getHeldSpawnPreset())
        {
            const float fill_height = SPAWN_PRESET_BAR_BOX_SIZE * m_ui_state.getSpawnPresetHoldProgress();
            builder.addRect(
                {box.x, box.y + SPAWN_PRESET_BAR_BOX_SIZE - fill_height, SPAWN_PRESET_BAR_BOX_SIZE, fill_height},
                SPAWN_PRESET_BAR_HOLD_PROGRESS_COLOR);
        }

        builder.addRectOutline(box, SPAWN_PRESET_BAR_BOX_OUTLINE_COLOR, SPAWN_PRESET_BAR_OUTLINE_WIDTH);
        const SDL_Color text_color =
            is_selected ? SPAWN_PRESET_BAR_NUMBER_ON_LIGHT_COLOR : SPAWN_PRESET_BAR_NUMBER_ON_DARK_COLOR;
        builder.addTextCentered(std::to_string(index + 1), box, text_color, SPAWN_PRESET_BAR_TEXT_SIZE);
    }
}
