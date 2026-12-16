// File: Transfer/src/Scenes/VisorKey.cpp
#include "Scenes/VisorKey.hpp"
#include "Constants/Scenes/UIColorConstants.hpp"
#include "Constants/Scenes/VisorKeyConstants.hpp"

const ColorKey* VisorKey::visorColorKeyFor(VisorView view) const
{
    switch (view)
    {
    case VisorView::Mass:
        return &VISOR_MASS_KEY;
    case VisorView::Temperature:
        return &VISOR_TEMPERATURE_KEY;
    case VisorView::Realistic: // no scale
    case VisorView::Charge:    // not simulated yet
        return nullptr;
    }
    return nullptr;
}

void VisorKey::draw(DynamoEngine::UIGeometryBuilder& builder) const
{
    const ColorKey* visor_color_key = visorColorKeyFor(m_camera_state.visor_view);
    if (visor_color_key == nullptr)
    {
        return;
    }
    const float line_height = builder.fontHeight(VISOR_KEY_TEXT_SIZE);
    builder.addRect(m_rect, UI_PANEL_BACKGROUND_COLOR);
    builder.addTextCentered(visor_color_key->title, {m_rect.x, m_rect.y + VISOR_KEY_PADDING, m_rect.w, line_height},
                            UI_TEXT_COLOR, VISOR_KEY_TEXT_SIZE);

    // The bar: one gradient between each pair of neighboring anchors
    const SDL_FRect bar = {m_rect.x + VISOR_KEY_BAR_INSET,
                           m_rect.y + VISOR_KEY_PADDING + line_height + VISOR_KEY_PADDING / 2.0f,
                           m_rect.w - 2.0f * VISOR_KEY_BAR_INSET, VISOR_KEY_BAR_HEIGHT};
    for (size_t i = 0; i + 1 < visor_color_key->anchor_colors.size(); ++i)
    {
        const float left = bar.x + visor_color_key->anchor_positions[i] * bar.w;
        const float right = bar.x + visor_color_key->anchor_positions[i + 1] * bar.w;
        builder.addHorizontalGradient({left, bar.y, right - left, bar.h}, visor_color_key->anchor_colors[i],
                                      visor_color_key->anchor_colors[i + 1]);
    }

    // A tick mark under the bar for each label, the label centered under it
    const float tick_top = bar.y + bar.h;
    const size_t tick_count = visor_color_key->tick_labels.size();
    for (size_t i = 0; i < tick_count; ++i)
    {
        const float x = bar.x + bar.w * static_cast<float>(i) / static_cast<float>(tick_count - 1);
        builder.addRect({x - VISOR_KEY_TICK_WIDTH / 2.0f, tick_top, VISOR_KEY_TICK_WIDTH, VISOR_KEY_TICK_HEIGHT},
                        UI_TEXT_COLOR);
        const float label_width = builder.measureTextWidth(visor_color_key->tick_labels[i], VISOR_KEY_TEXT_SIZE);
        builder.addText(visor_color_key->tick_labels[i], {x - label_width / 2.0f, tick_top + VISOR_KEY_TICK_HEIGHT},
                        UI_TEXT_COLOR, VISOR_KEY_TEXT_SIZE);
    }
}
