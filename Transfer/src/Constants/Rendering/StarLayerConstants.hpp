// File: Transfer/src/Constants/Rendering/StarLayerConstants.hpp

#pragma once

// The background stars sit at STAR_LAYER_COUNT depths, spread evenly from far to near. Neighboring depths move at
// almost the same speed, so the eye sees one deep sky rather than separate sheets.
constexpr int STAR_LAYER_COUNT = 24;

// A star fades in while the layer's shown share grows by this factor, from its appear_share (TwinklingStarVertex) to
// STAR_FADE_RANGE times that
constexpr double STAR_FADE_RANGE = 3.0;
