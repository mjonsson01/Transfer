// File: Transfer/src/Systems/Rendering/CameraData.hpp

#pragma once

#include <cstdint>

struct CameraConstants
{
    float screen_width;
    float screen_height;
    float zoom;
    float offset_x;
    float offset_y;
    uint32_t view_mode;    // Real View, Charge View, Mass View, Magnetism View, Temp View, etc.
    float rendering_alpha; // fills in last 8 bytes to make a 32 bit struct.
    float padding1;
};