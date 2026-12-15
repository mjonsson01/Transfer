// File: Transfer/src/Levels/LevelFile.hpp

#pragma once

// Custom Imports
#include "Systems/Physics/UniverseState.hpp"

// Standard Library Imports
#include <string>

// Level files: a universe as JSON text. Only what can't be worked out again is saved; forces are not (see
// PhysicsSystem::prepareLoadedUniverse). The reading functions return false and fill error_message for a bad file,
// and leave `universe` untouched.

// Bump when older code couldn't read the new format (and keep reading the old versions)
constexpr int LEVEL_FILE_FORMAT_VERSION = 1;

// The universe as JSON text (what a level file holds)
std::string universeToJsonText(const UniverseState& universe);
// Reads JSON text written by universeToJsonText back into a universe
bool universeFromJsonText(const std::string& json_text, UniverseState& universe, std::string& error_message);

// The same, to and from a file (UTF-8 paths, on Windows too)
bool saveUniverseToFile(const UniverseState& universe, const std::string& file_path, std::string& error_message);
bool loadUniverseFromFile(const std::string& file_path, UniverseState& universe, std::string& error_message);
