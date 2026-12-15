// File: Transfer/src/Levels/LevelFolders.cpp

#include "Levels/LevelFolders.hpp"

// SDL Imports
#include <SDL3/SDL_filesystem.h>
#include <SDL3/SDL_stdinc.h>
#include <SDL3/SDL_time.h>

// Standard Library Imports
#include <algorithm>
#include <cstdio>

// The folder plus '/', created if it's missing (SDL_CreateDirectory does nothing for a folder that's already there)
static std::string makeFolder(const std::string& folder)
{
    SDL_CreateDirectory(folder.c_str());
    return folder + "/";
}

std::string levelExportsFolder() { return makeFolder(std::string(TRANSFER_LEVELS_FOLDER) + "/Exports"); }

std::string levelImportsFolder() { return makeFolder(std::string(TRANSFER_LEVELS_FOLDER) + "/Imports"); }

std::vector<std::string> listLevelFiles(const std::string& folder)
{
    std::vector<std::string> names;
    int count = 0;
    // SDL_GlobDirectory: every entry of the folder matching the pattern, as one block of memory we free with SDL_free
    char** entries = SDL_GlobDirectory(folder.c_str(), "*.json", 0, &count);
    if (entries == nullptr)
    {
        return names;
    }
    for (int i = 0; i < count; ++i)
    {
        names.push_back(entries[i]);
    }
    SDL_free(entries);
    std::sort(names.begin(), names.end()); // SDL doesn't promise any order
    return names;
}

std::string newExportFileName()
{
    SDL_Time now = 0;
    SDL_DateTime local = {};
    if (!SDL_GetCurrentTime(&now) || !SDL_TimeToDateTime(now, &local, true))
    {
        return "level.json"; // no clock: still a usable name (an older export with it gets replaced)
    }
    char name[64];
    std::snprintf(name, sizeof(name), "level_%04d-%02d-%02d_%02d-%02d-%02d.json", local.year, local.month, local.day,
                  local.hour, local.minute, local.second);
    return name;
}
