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
// One star layer's camera, for TwinklingStar.vert: the layer's own zoom and view center (layer units)
struct StarLayerConstants
{
    float screen_width;
    float screen_height;
    float layer_zoom;
    float center_x;
    float center_y;
    float tile_width;
    float tile_height;
    float pixel_density; // pixels per window point (2 on a Retina Mac)
    float shown_share;     // the share of the layer's stars shown at this zoom (starLayerShownShare)
    float star_fade_range; // STAR_FADE_RANGE
    float padding1;        // padding: a whole number of 16 bytes
    float padding2;
};

// TwinklingStar.frag's constants, one set per star layer
struct StarFragmentConstants
{
    float elapsed_seconds; // drives the twinkle
    uint32_t view_mode;    // VisorView
    float padding1;        // padding: a whole 16 bytes
    float padding2;
};
