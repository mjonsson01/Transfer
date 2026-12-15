// File: Transfer/src/Systems/Rendering/StarLayers.hpp

#pragma once

// Custom Imports
#include "DynamoEngine/Math/Vector2.hpp"
#include "Systems/Rendering/GPUTypes.hpp"

// Standard Library Imports
#include <cstdint>
#include <vector>

// The background stars sit at STAR_LAYER_COUNT depths, spread evenly from far to near. Neighboring depths move at
// almost the same speed, so the eye sees one deep sky rather than separate sheets.
constexpr int STAR_LAYER_COUNT = 24;

// One depth of background stars. `depth` (0..1) is how strongly the layer follows the camera: on screen it pans
// `depth` times as far as the world, and its zoom changes by (world zoom change)^depth. Smaller = farther away.
// Each layer is one tile of stars repeated forever (the shader wraps it), so it has no edges to clamp against.
// Zoomed out, a layer packs more stars on screen, so it is thinned: only its brightest share is shown
// (starLayerShownShare). Zooming in, the fainter stars fade in one by one.
struct StarLayer
{
    double depth;
    double stars_on_screen;       // about how many show at startup zoom in a SCREEN_WIDTH x SCREEN_HEIGHT window
    float min_radius, max_radius; // on-screen radius in window points: stars don't grow with zoom
    float min_alpha, max_alpha;
};

// A star fades in while the layer's shown share grows by this factor, from its appear_share (TwinklingStarVertex) to
// STAR_FADE_RANGE times that
constexpr double STAR_FADE_RANGE = 3.0;

// The whole star field: every layer's stars one after another, farthest layer first (drawn back to front). Within a
// layer the brightest star comes first, so the stars shown at any zoom are the first few of the layer.
struct StarField
{
    std::vector<TwinklingStarVertex> stars;
    StarLayer layers[STAR_LAYER_COUNT] = {};
    DynamoEngine::Vector2D tiles[STAR_LAYER_COUNT];
    uint32_t first_star[STAR_LAYER_COUNT] = {}; // where each layer starts in `stars`
    uint32_t star_count[STAR_LAYER_COUNT] = {}; // how many stars it has
};

// Layer `index` (0 = farthest). Every setting follows from the layer's place between farthest and nearest.
StarLayer makeStarLayer(int index);

// The layer's zoom for a world zoom. Equal to it at STARTUP_ZOOM_VALUE.
double starLayerZoom(double world_zoom, double depth);

// The share of the layer's stars shown at a world zoom, brightest first: 1 at startup zoom and closer, less when
// zoomed out, so the layer doesn't crowd the screen. Nearer layers thin more, since they crowd more.
double starLayerShownShare(const StarLayer& layer, double world_zoom);

// How many of a layer's stars to draw for a shown share: every star that has started to fade in (the brightest first)
uint32_t starsToDraw(uint32_t star_count, double shown_share);

// One tile of the layer (layer units): the biggest view it can show (the whole display at MIN_ZOOM) plus a star's
// radius on each side, so a star jumping across the wrap is always off screen.
DynamoEngine::Vector2D starLayerTileSize(const StarLayer& layer, double display_width, double display_height);

// Moves a layer's view center along with the world camera, so that on screen it moves `depth` times as far.
// The result is wrapped into one tile (the shader wraps anyway), so it stays small however long the game runs.
DynamoEngine::Vector2D moveStarLayerCenter(DynamoEngine::Vector2D layer_center,
                                           DynamoEngine::Vector2D world_center_move, double world_zoom,
                                           const StarLayer& layer, DynamoEngine::Vector2D tile);

// Every layer, its tile and its stars: scattered stars, the galaxy band (in one far layer) and clusters (each in one
// layer, since a cluster is one place in space). Fixed seed: the same sky every run, on Mac and Windows alike.
StarField makeStarField(double display_width, double display_height);
