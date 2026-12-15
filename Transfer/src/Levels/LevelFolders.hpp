// File: Transfer/src/Levels/LevelFolders.hpp

#pragma once

// Standard Library Imports
#include <string>
#include <vector>

// Where level files live FOR NOW: the "Transfer Levels" folder in the repo (CMake passes its path in as
// TRANSFER_LEVELS_FOLDER), so it only works on a machine with the repo. A shipped game will need a real place.
//   Transfer Levels/Exports/  every export lands here, named by the time it was made
//   Transfer Levels/Imports/  put a level file here to import it
// Both functions create the folder if it's missing, and return its path ending in '/'.
std::string levelExportsFolder();
std::string levelImportsFolder();

// The names (not paths) of the .json files in `folder`, sorted A to Z
std::vector<std::string> listLevelFiles(const std::string& folder);

// A new export's file name from the local time: "level_2026-12-14_17-45-03.json"
std::string newExportFileName();
