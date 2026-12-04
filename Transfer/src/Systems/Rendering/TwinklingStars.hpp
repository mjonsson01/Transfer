// File: Transfer/src/Entities/VisualElements/TwinklingStars.h

#pragma once

// SDL3 Imports
#include <SDL3/SDL_rect.h>
#include <SDL3/SDL_render.h>

struct TwinklingStar
{
    SDL_Texture* texture; // pre-created texture
    SDL_FRect dst_rect;   // position and size
    float base_alpha;     // 0.0 - 1.0 handles opacity baseline
    float twinkle_speed;  // multiplier for sine oscillation
    float current_alpha;  // updated each frame
};