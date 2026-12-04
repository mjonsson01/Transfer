// File: Transfer/src/Core/UIState.cpp

#include "UIState.hpp"

UIState::UIState() : m_frames_per_second(TARGET_FPS) {}

UIState::~UIState() {}

void UIState::saveSpawnPreset(int index)
{
    m_spawn_presets[index] = m_spawn_settings;
    m_spawn_preset_saved[index] = true;
    m_selected_spawn_preset = index;
}

bool UIState::loadSpawnPreset(int index)
{
    if (!m_spawn_preset_saved[index])
    {
        return false;
    }
    m_spawn_settings = m_spawn_presets[index];
    m_selected_spawn_preset = index;
    return true;
}
