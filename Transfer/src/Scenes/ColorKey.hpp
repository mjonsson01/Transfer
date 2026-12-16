// File: Transfer/src/Scenes/ColorKey.hpp

#pragma once

// SDL Imports
#include <SDL3/SDL_pixels.h>

// Standard Library Imports
#include <string>
#include <vector>

// A color bar that blends between its anchors, with tick labels spread evenly underneath (drawn by VisorKey)
struct ColorKey
{
    std::string title;
    std::vector<float> anchor_positions; // along the bar: 0 = left end, 1 = right end
    std::vector<SDL_Color> anchor_colors;
    std::vector<std::string> tick_labels;
};
