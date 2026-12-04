// File: Transfer/src/Utilities/SystemPathUtility.hpp

#pragma once

#include <SDL3/SDL_filesystem.h>
#include <string>

namespace Utilities
{

inline std::string getBasePath()
{
    const char* base_path_c = SDL_GetBasePath();
    if (base_path_c)
    {
        return std::string(base_path_c); // SDL owns the memory
    }
    return "./"; // fallback
}

// Returns full path to a resource folder/file
inline std::string getResourcePath(const std::string& relative_path)
{
    std::string base = getBasePath();
#ifdef __APPLE__
    // If we're inside a .app bundle, base will end with Contents/Resources/
    if (base.find("Contents/Resources/") != std::string::npos)
    {
        // Release bundle: base already points to Resources
        return base + "Assets/" + relative_path;
    }
    else
    {
        // Debug build: executable outside bundle
        return base + "Resources/Assets/" + relative_path;
    }
#else
    // Windows/Linux: relative to exe folder
    return base + "Resources/" + relative_path;
#endif
}

}; // namespace Utilities