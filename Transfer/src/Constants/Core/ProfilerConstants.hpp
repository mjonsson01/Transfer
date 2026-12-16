// File: Transfer/src/Constants/Core/ProfilerConstants.hpp

#pragma once

// Standard Library Imports
#include <cstddef>

// The profilers (F4 frame, F5 physics) report averages and 1% lows over this many frames (or ticks), and refresh after
// each window (1 s at 60 FPS). Under 100 frames, the "1% low" is simply the slowest frame of the window.
constexpr size_t PROFILER_AVERAGING_WINDOW_FRAMES = 60;
// Most lines the profiler overlay shows: the body counts, the ticks/frame line, a header, then one line per section
// that ran during the window. F5 registers 15 sections, so 18 lines at most (17 while particle-particle gravity is
// off). 18 also fits above the sliders in the smallest window (see the static_assert in TransferScenes.cpp). A report
// with more lines than this shows "(+N rows: see console)" on its last line (Game.cpp, fitToOverlay).
constexpr size_t PROFILER_OVERLAY_MAX_LINES = 18;
