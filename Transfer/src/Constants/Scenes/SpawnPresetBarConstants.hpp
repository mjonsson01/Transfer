// File: Transfer/src/Constants/Scenes/SpawnPresetBarConstants.hpp

#pragma once

// Custom Imports
#include "Constants/Scenes/UIColorConstants.hpp"
#include "Constants/Scenes/UserGravBodySpawnPresetConstants.hpp"
#include "DynamoEngine/Math/Vector2.hpp"
#include "DynamoEngine/Rendering/FontAtlas.hpp"

// SDL Imports
#include <SDL3/SDL_pixels.h>

// The spawn preset bar (Scenes/SpawnPresetBar): a "Spawn Presets" label over a row of numbered boxes
constexpr float SPAWN_PRESET_BAR_BOX_SIZE = 26.0f;
constexpr float SPAWN_PRESET_BAR_BOX_GAP = 6.0f;
constexpr float SPAWN_PRESET_BAR_LABEL_HEIGHT = 18.0f; // room for the small "Spawn Presets" text above the boxes
constexpr float SPAWN_PRESET_BAR_OUTLINE_WIDTH = 1.5f; // each box's border
constexpr DynamoEngine::TextSize SPAWN_PRESET_BAR_TEXT_SIZE = DynamoEngine::TextSize::Small; // label and numbers
// The size the label and row need (for its placement)
constexpr DynamoEngine::Vector2F SPAWN_PRESET_BAR_SIZE = {SPAWN_PRESET_COUNT * SPAWN_PRESET_BAR_BOX_SIZE +
                                                              (SPAWN_PRESET_COUNT - 1) * SPAWN_PRESET_BAR_BOX_GAP,
                                                          SPAWN_PRESET_BAR_LABEL_HEIGHT + SPAWN_PRESET_BAR_BOX_SIZE};

// Its colors: each box shows an outline, plus a fill when saved or selected, and a rising fill while its key is held
constexpr SDL_Color SPAWN_PRESET_BAR_BOX_OUTLINE_COLOR = {255, 255, 255, 200};
constexpr SDL_Color SPAWN_PRESET_BAR_SAVED_FILL_COLOR = {128, 128, 128, 220};        // grey: something is saved here
constexpr SDL_Color SPAWN_PRESET_BAR_SELECTED_FILL_COLOR = {255, 255, 255, 255};     // white: the preset in use
constexpr SDL_Color SPAWN_PRESET_BAR_HOLD_PROGRESS_COLOR = {110, 185, 255, 255};     // light blue (shows on every box)
constexpr SDL_Color SPAWN_PRESET_BAR_NUMBER_ON_DARK_COLOR = UI_TEXT_COLOR;           // the number on an unselected box
constexpr SDL_Color SPAWN_PRESET_BAR_NUMBER_ON_LIGHT_COLOR = UI_TEXT_ON_LIGHT_COLOR; // on the white selected box
