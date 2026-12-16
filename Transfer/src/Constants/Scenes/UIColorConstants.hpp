// File: Transfer/src/Constants/Scenes/UIColorConstants.hpp

#pragma once

// SDL Imports
#include <SDL3/SDL_pixels.h>

// The game UI's shared colors, named by what they're for. (The engine's widgets have their own colors.)
constexpr SDL_Color UI_TEXT_COLOR = {255, 255, 255, 255};       // white text and marks on the dark game
constexpr SDL_Color UI_TEXT_ON_LIGHT_COLOR = {0, 0, 0, 255};    // black text on a white box
constexpr SDL_Color UI_PANEL_BACKGROUND_COLOR = {0, 0, 0, 160}; // translucent black: readable over bright bodies
