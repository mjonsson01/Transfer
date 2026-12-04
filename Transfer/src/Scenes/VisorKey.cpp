// File: Transfer/src/Scenes/VisorKey.cpp
#include "Scenes/VisorKey.hpp"

// Standard Library Imports
#include <string>
#include <vector>

namespace
{
// A color bar that blends between its anchors, with tick labels spread evenly underneath
struct ColorKey
{
    std::string title;
    std::vector<float> anchor_positions; // along the bar: 0 = left end, 1 = right end
    std::vector<SDL_Color> anchor_colors;
    std::vector<std::string> tick_labels;
};

// Must match temperatureColor in UnifiedGravBody.frag.hlsl: hand-placed stops from 3 K to 300,000 K, blended in
// log10(K), closer together from 300 K to 12,000 K. The ticks (10x apart) are evenly spaced on that log scale.
const ColorKey TEMPERATURE_KEY = {
    .title = "Temperature (K)",
    // log10(K / 3 K) / 5 for 3, 30, 150, 300, 1k, 2k, 3.5k, 6k, 12k, 40k, 300k K
    .anchor_positions = {0.0f, 0.2f, 0.33979f, 0.4f, 0.50458f, 0.56478f, 0.61339f, 0.66021f, 0.72041f, 0.82499f, 1.0f},
    .anchor_colors = {{60, 52, 84, 255},
                      {100, 31, 185, 255},
                      {170, 31, 170, 255},
                      {235, 31, 77, 255},
                      {255, 60, 0, 255},
                      {255, 130, 0, 255},
                      {255, 200, 40, 255},
                      {255, 240, 150, 255},
                      {255, 255, 255, 255},
                      {200, 220, 255, 255},
                      {140, 175, 255, 255}},
    .tick_labels = {"3", "30", "300", "3k", "30k", "300k"},
};

// Must match the mass view in UnifiedGravBody.frag.hlsl: red for negative mass, white near zero, blue for positive,
// full color at a size of 1e12, blended in log10(size)
const ColorKey MASS_KEY = {
    .title = "Mass",
    .anchor_positions = {0.0f, 0.5f, 1.0f},
    .anchor_colors = {{255, 0, 0, 255}, {255, 255, 255, 255}, {0, 0, 255, 255}},
    .tick_labels = {"-1e12", "-1e6", "0", "1e6", "1e12"},
};

constexpr DynamoEngine::TextSize TEXT_SIZE = DynamoEngine::TextSize::Small;
constexpr float PADDING = 6.0f;    // inside the background
constexpr float BAR_INSET = 24.0f; // from the sides, so the end labels fit when centered on their ticks
constexpr float BAR_HEIGHT = 12.0f;
constexpr float TICK_WIDTH = 2.0f;
constexpr float TICK_HEIGHT = 4.0f;
constexpr SDL_Color BACKGROUND_COLOR = {0, 0, 0, 160}; // translucent black: readable over bright bodies
constexpr SDL_Color TEXT_COLOR = {255, 255, 255, 255};

const ColorKey* keyFor(VisorView view)
{
    switch (view)
    {
    case VisorView::Mass:
        return &MASS_KEY;
    case VisorView::Temperature:
        return &TEMPERATURE_KEY;
    case VisorView::Realistic: // no scale
    case VisorView::Charge:    // not simulated yet
        return nullptr;
    }
    return nullptr;
}
} // namespace

void VisorKey::draw(DynamoEngine::UIGeometryBuilder& builder) const
{
    const ColorKey* key = keyFor(m_camera_state.visor_view);
    if (key == nullptr)
    {
        return;
    }
    const float line_height = builder.fontHeight(TEXT_SIZE);
    builder.addRect(m_rect, BACKGROUND_COLOR);
    builder.addTextCentered(key->title, {m_rect.x, m_rect.y + PADDING, m_rect.w, line_height}, TEXT_COLOR, TEXT_SIZE);

    // The bar: one gradient between each pair of neighboring anchors
    const SDL_FRect bar = {m_rect.x + BAR_INSET, m_rect.y + PADDING + line_height + PADDING / 2.0f,
                           m_rect.w - 2.0f * BAR_INSET, BAR_HEIGHT};
    for (size_t i = 0; i + 1 < key->anchor_colors.size(); ++i)
    {
        const float left = bar.x + key->anchor_positions[i] * bar.w;
        const float right = bar.x + key->anchor_positions[i + 1] * bar.w;
        builder.addHorizontalGradient({left, bar.y, right - left, bar.h}, key->anchor_colors[i],
                                      key->anchor_colors[i + 1]);
    }

    // A tick mark under the bar for each label, the label centered under it
    const float tick_top = bar.y + bar.h;
    const size_t tick_count = key->tick_labels.size();
    for (size_t i = 0; i < tick_count; ++i)
    {
        const float x = bar.x + bar.w * static_cast<float>(i) / static_cast<float>(tick_count - 1);
        builder.addRect({x - TICK_WIDTH / 2.0f, tick_top, TICK_WIDTH, TICK_HEIGHT}, TEXT_COLOR);
        const float label_width = builder.measureTextWidth(key->tick_labels[i], TEXT_SIZE);
        builder.addText(key->tick_labels[i], {x - label_width / 2.0f, tick_top + TICK_HEIGHT}, TEXT_COLOR, TEXT_SIZE);
    }
}
