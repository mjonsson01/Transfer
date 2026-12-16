// File: Transfer/src/Core/UIState.cpp

#include "UIState.hpp"
#include "Constants/Core/RenderTimingConstants.hpp"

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

bool UIState::takeLevelExportRequest()
{
    bool requested = m_level_export_requested;
    m_level_export_requested = false;
    return requested;
}

bool UIState::takeLevelImportRequest()
{
    bool requested = m_level_import_requested;
    m_level_import_requested = false;
    return requested;
}

void UIState::setImportFileNames(const std::vector<std::string>& names)
{
    m_import_file_names = names;
    if (m_selected_import_file >= static_cast<int>(names.size()))
    {
        m_selected_import_file = 0;
    }
}

void UIState::stepImportFile(int step)
{
    const int count = static_cast<int>(m_import_file_names.size());
    if (count == 0)
    {
        return;
    }
    // + count first: stepping back from 0 must wrap to the last file (% of a negative number stays negative)
    m_selected_import_file = (m_selected_import_file + step + count) % count;
}

std::string UIState::getSelectedImportFile() const
{
    if (m_import_file_names.empty())
    {
        return "";
    }
    return m_import_file_names[m_selected_import_file];
}
