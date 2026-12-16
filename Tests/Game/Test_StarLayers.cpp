// File: Tests/Game/Test_StarLayers.cpp

// Test Framework Imports
#include <gtest/gtest.h>

// Custom Imports
#include "Constants/Camera/CameraConstants.hpp"
#include "Constants/Rendering/StarLayerConstants.hpp"
#include "Systems/Rendering/StarLayers.hpp"

// Standard Library Imports
#include <algorithm>
#include <cmath>

// A MacBook Air's display, in window points
static constexpr double DISPLAY_WIDTH = 1512.0;
static constexpr double DISPLAY_HEIGHT = 982.0;

TEST(StarLayers, LayersGoFromFarToNearWithoutGaps)
{
    double previous_depth = 0.0;
    for (int i = 0; i < STAR_LAYER_COUNT; i++)
    {
        const StarLayer layer = makeStarLayer(i);
        EXPECT_GT(layer.depth, previous_depth);
        EXPECT_LT(layer.depth, 1.0); // at 1 or more a layer would move with the world or faster: it would look in front
        EXPECT_LE(layer.min_radius, layer.max_radius);
        EXPECT_LE(layer.min_alpha, layer.max_alpha);
        previous_depth = layer.depth;
    }
}

TEST(StarLayers, EveryLayerMatchesTheWorldZoomAtStartup)
{
    for (int i = 0; i < STAR_LAYER_COUNT; i++)
    {
        EXPECT_DOUBLE_EQ(starLayerZoom(STARTUP_ZOOM_VALUE, makeStarLayer(i).depth), STARTUP_ZOOM_VALUE);
    }
}

// The layers must change less than the world when zooming, both ways
TEST(StarLayers, LayersZoomLessThanTheWorld)
{
    for (int i = 0; i < STAR_LAYER_COUNT; i++)
    {
        const double depth = makeStarLayer(i).depth;
        EXPECT_LT(starLayerZoom(MAX_ZOOM, depth), MAX_ZOOM);
        EXPECT_GT(starLayerZoom(MIN_ZOOM, depth), MIN_ZOOM);
    }
}

// A full-screen window at MIN_ZOOM must fit in one tile with a star's width to spare, or a star could show twice, or
// pop across the wrap while on screen
TEST(StarLayers, OneTileCoversTheWholeDisplayAtTheSmallestZoom)
{
    for (int i = 0; i < STAR_LAYER_COUNT; i++)
    {
        const StarLayer layer = makeStarLayer(i);
        const DynamoEngine::Vector2D tile = starLayerTileSize(layer, DISPLAY_WIDTH, DISPLAY_HEIGHT);
        const double smallest_layer_zoom = starLayerZoom(MIN_ZOOM, layer.depth);
        const double round_off = 1e-9; // the tile is sized to exactly this, so allow the last digit to differ
        EXPECT_GE(tile.x_val * smallest_layer_zoom, DISPLAY_WIDTH + 2.0 * layer.max_radius - round_off);
        EXPECT_GE(tile.y_val * smallest_layer_zoom, DISPLAY_HEIGHT + 2.0 * layer.max_radius - round_off);
    }
}

// Every star shows from startup zoom in. Zooming out, the shown share only ever shrinks.
TEST(StarLayers, ShownShareIsWholeFromStartupInAndShrinksWhenZoomingOut)
{
    for (int i = 0; i < STAR_LAYER_COUNT; i++)
    {
        const StarLayer layer = makeStarLayer(i);
        EXPECT_EQ(starLayerShownShare(layer, STARTUP_ZOOM_VALUE), 1.0);
        EXPECT_EQ(starLayerShownShare(layer, MAX_ZOOM), 1.0);
        double previous = 0.0;
        for (double zoom = MIN_ZOOM; zoom <= MAX_ZOOM; zoom *= 1.05)
        {
            const double share = starLayerShownShare(layer, zoom);
            EXPECT_GT(share, 0.0);
            EXPECT_GE(share, previous);
            EXPECT_LE(share, 1.0);
            previous = share;
        }
    }
}

// Nearer layers crowd the screen more when zoomed out, so they are thinned more
TEST(StarLayers, NearerLayersAreThinnedMoreWhenZoomedOut)
{
    for (int i = 1; i < STAR_LAYER_COUNT; i++)
    {
        EXPECT_LT(starLayerShownShare(makeStarLayer(i), MIN_ZOOM), starLayerShownShare(makeStarLayer(i - 1), MIN_ZOOM));
    }
}

// Within a layer the brightest star comes first and appears first, and at a shown share of 1 every star is fully in
TEST(StarLayers, BrightestStarsAppearFirst)
{
    const StarField field = makeStarField(DISPLAY_WIDTH, DISPLAY_HEIGHT);
    for (int layer_index = 0; layer_index < STAR_LAYER_COUNT; layer_index++)
    {
        const uint32_t first = field.first_star[layer_index];
        for (uint32_t i = first; i < first + field.star_count[layer_index]; i++)
        {
            const TwinklingStarVertex& star = field.stars[i];
            EXPECT_GT(star.appear_share, 0.0f);
            EXPECT_LE(star.appear_share * STAR_FADE_RANGE, 1.0 + 1e-6);
            if (i > first)
            {
                const TwinklingStarVertex& brighter = field.stars[i - 1];
                EXPECT_GT(star.appear_share, brighter.appear_share);
                EXPECT_LE(star.alpha * star.radius, brighter.alpha * brighter.radius);
            }
        }
    }
}

// Every star that has started to fade in is drawn, and at most one more (which shows nothing)
TEST(StarLayers, StarsToDrawCoversEveryStarStartingToShow)
{
    const StarField field = makeStarField(DISPLAY_WIDTH, DISPLAY_HEIGHT);
    const int layer_index = STAR_LAYER_COUNT - 1;
    const uint32_t first = field.first_star[layer_index];
    const uint32_t count = field.star_count[layer_index];
    const double shares[] = {0.001, 0.05, 0.3, 0.5, 0.9, 1.0};
    for (double share : shares)
    {
        uint32_t started = 0;
        for (uint32_t i = first; i < first + count; i++)
        {
            if (field.stars[i].appear_share < share)
            {
                started++;
            }
        }
        const uint32_t drawn = starsToDraw(count, share);
        EXPECT_GE(drawn, started);
        EXPECT_LE(drawn, started + 1);
        EXPECT_LE(drawn, count);
    }
    EXPECT_EQ(starsToDraw(count, 1.0), count);
}

// On screen, a layer moves `depth` times as far as the world, at any zoom
TEST(StarLayers, LayerMovesDepthTimesTheWorldOnScreen)
{
    const StarLayer layer = makeStarLayer(STAR_LAYER_COUNT / 2);
    const DynamoEngine::Vector2D tile = starLayerTileSize(layer, DISPLAY_WIDTH, DISPLAY_HEIGHT);
    const double zooms[] = {MIN_ZOOM, STARTUP_ZOOM_VALUE, MAX_ZOOM};
    for (double world_zoom : zooms)
    {
        const DynamoEngine::Vector2D world_move = {10.0 / world_zoom, -4.0 / world_zoom}; // (10, -4) points on screen
        const DynamoEngine::Vector2D layer_center =
            moveStarLayerCenter({0.0, 0.0}, world_move, world_zoom, layer, tile);
        const double layer_zoom = starLayerZoom(world_zoom, layer.depth);
        EXPECT_NEAR(layer_center.x_val * layer_zoom, 10.0 * layer.depth, 1e-9);
        EXPECT_NEAR(layer_center.y_val * layer_zoom, -4.0 * layer.depth, 1e-9);
    }
}

TEST(StarLayers, LayerCenterStaysWithinHalfATile)
{
    const StarLayer layer = makeStarLayer(0);
    const DynamoEngine::Vector2D tile = starLayerTileSize(layer, DISPLAY_WIDTH, DISPLAY_HEIGHT);
    const DynamoEngine::Vector2D huge_move = {1.0e7, -3.0e7};
    const DynamoEngine::Vector2D layer_center = moveStarLayerCenter({0.0, 0.0}, huge_move, MIN_ZOOM, layer, tile);
    EXPECT_LE(std::abs(layer_center.x_val), tile.x_val / 2.0);
    EXPECT_LE(std::abs(layer_center.y_val), tile.y_val / 2.0);
}

// Same seed, same sky. The layers sit one after another in the star list, and every star is inside its layer's tile.
TEST(StarLayers, StarFieldIsRepeatableAndEveryStarIsInItsTile)
{
    const StarField first = makeStarField(DISPLAY_WIDTH, DISPLAY_HEIGHT);
    const StarField second = makeStarField(DISPLAY_WIDTH, DISPLAY_HEIGHT);
    ASSERT_FALSE(first.stars.empty());
    ASSERT_EQ(first.stars.size(), second.stars.size());

    uint32_t next_star = 0;
    for (int layer_index = 0; layer_index < STAR_LAYER_COUNT; layer_index++)
    {
        EXPECT_EQ(first.first_star[layer_index], next_star);
        EXPECT_GT(first.star_count[layer_index], 0u);
        const StarLayer& layer = first.layers[layer_index];
        const DynamoEngine::Vector2D tile = first.tiles[layer_index];
        for (uint32_t i = next_star; i < next_star + first.star_count[layer_index]; i++)
        {
            const TwinklingStarVertex& star = first.stars[i];
            EXPECT_EQ(star.x, second.stars[i].x);
            EXPECT_EQ(star.y, second.stars[i].y);
            EXPECT_LE(std::abs(star.x), tile.x_val / 2.0);
            EXPECT_LE(std::abs(star.y), tile.y_val / 2.0);
            EXPECT_GE(star.radius, layer.min_radius);
            EXPECT_LE(star.radius, layer.max_radius);
            EXPECT_GE(star.temperature, 2900.0f);  // the coolest class (3,300 K) less 10%
            EXPECT_LE(star.temperature, 38500.0f); // the hottest (35,000 K) plus 10%
        }
        next_star += first.star_count[layer_index];
    }
    EXPECT_EQ(next_star, first.stars.size());
}
