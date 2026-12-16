// File: Transfer/src/Constants/Scenes/VisorKeyConstants.hpp

#pragma once

// Custom Imports
#include "DynamoEngine/Math/Vector2.hpp"
#include "DynamoEngine/Rendering/FontAtlas.hpp"
#include "Scenes/ColorKey.hpp"

// The visor key (Scenes/VisorKey): the current visor view's color scale, under the visor dropdown (top-right)
constexpr DynamoEngine::Vector2F VISOR_KEY_SIZE = {260.0f, 72.0f}; // title, bar and tick labels in small text
constexpr float VISOR_KEY_GAP = 8.0f;                              // between the dropdown and the key
constexpr DynamoEngine::TextSize VISOR_KEY_TEXT_SIZE = DynamoEngine::TextSize::Small;
constexpr float VISOR_KEY_PADDING = 6.0f;    // inside the background
constexpr float VISOR_KEY_BAR_INSET = 24.0f; // from the sides, so the end labels fit when centered on their ticks
constexpr float VISOR_KEY_BAR_HEIGHT = 12.0f;
constexpr float VISOR_KEY_TICK_WIDTH = 2.0f;
constexpr float VISOR_KEY_TICK_HEIGHT = 4.0f;

// The color scales. `inline`: one shared copy for the whole program, not one per file that includes this.

// Must match temperatureColor in VisorColors.hlsli: hand-placed stops from 3 K to 300,000 K, blended in
// log10(K), closer together from 300 K to 12,000 K. The ticks (10x apart) are evenly spaced on that log scale.
inline const ColorKey VISOR_TEMPERATURE_KEY = {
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
inline const ColorKey VISOR_MASS_KEY = {
    .title = "Mass",
    .anchor_positions = {0.0f, 0.5f, 1.0f},
    .anchor_colors = {{255, 0, 0, 255}, {255, 255, 255, 255}, {0, 0, 255, 255}},
    .tick_labels = {"-1e12", "-1e6", "0", "1e6", "1e12"},
};
