// File: Transfer/src/Scenes/SpawnPresetBar.cpp
#include "Scenes/SpawnPresetBar.hpp"

// Standard Library Imports
#include <string>

namespace
{
constexpr float OUTLINE_WIDTH = 1.5f;
constexpr DynamoEngine::TextSize TEXT_SIZE = DynamoEngine::TextSize::Small;

constexpr SDL_Color OUTLINE_COLOR = {255, 255, 255, 200};
constexpr SDL_Color SAVED_COLOR = {128, 128, 128, 220};     // grey: something is saved here
constexpr SDL_Color SELECTED_COLOR = {255, 255, 255, 255};  // white: the preset in use
constexpr SDL_Color HOLD_FILL_COLOR = {110, 185, 255, 255}; // light blue, rising while the key is held (shows on all)
constexpr SDL_Color LIGHT_TEXT_COLOR = {255, 255, 255, 255};
constexpr SDL_Color DARK_TEXT_COLOR = {0, 0, 0, 255}; // on the white box

// A rectangle's border, drawn as four thin rects
void addOutline(DynamoEngine::UIGeometryBuilder& builder, const SDL_FRect& box, SDL_Color color)
{
    builder.addRect({box.x, box.y, box.w, OUTLINE_WIDTH}, color);                         // top
    builder.addRect({box.x, box.y + box.h - OUTLINE_WIDTH, box.w, OUTLINE_WIDTH}, color); // bottom
    builder.addRect({box.x, box.y, OUTLINE_WIDTH, box.h}, color);                         // left
    builder.addRect({box.x + box.w - OUTLINE_WIDTH, box.y, OUTLINE_WIDTH, box.h}, color); // right
}
} // namespace

void SpawnPresetBar::draw(DynamoEngine::UIGeometryBuilder& builder) const
{
    builder.addText("Spawn Presets", {m_rect.x, m_rect.y}, LIGHT_TEXT_COLOR, TEXT_SIZE);

    const float boxes_top = m_rect.y + LABEL_HEIGHT;
    for (int index = 0; index < SPAWN_PRESET_COUNT; ++index)
    {
        const SDL_FRect box = {m_rect.x + index * (BOX_SIZE + BOX_GAP), boxes_top, BOX_SIZE, BOX_SIZE};
        const bool is_selected = (index == m_ui_state.getSelectedSpawnPreset());
        const bool is_saved = m_ui_state.isSpawnPresetSaved(index);

        if (is_selected)
        {
            builder.addRect(box, SELECTED_COLOR);
        }
        else if (is_saved)
        {
            builder.addRect(box, SAVED_COLOR);
        }

        // Holding this preset's key: a fill rising from the bottom, full when it saves
        if (index == m_ui_state.getHeldSpawnPreset())
        {
            const float fill_height = BOX_SIZE * m_ui_state.getSpawnPresetHoldProgress();
            builder.addRect({box.x, box.y + BOX_SIZE - fill_height, BOX_SIZE, fill_height}, HOLD_FILL_COLOR);
        }

        addOutline(builder, box, OUTLINE_COLOR);
        const SDL_Color text_color = is_selected ? DARK_TEXT_COLOR : LIGHT_TEXT_COLOR;
        builder.addTextCentered(std::to_string(index + 1), box, text_color, TEXT_SIZE);
    }
}
