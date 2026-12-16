// File: Transfer/src/Systems/Rendering/StarLayers.cpp
#include "Systems/Rendering/StarLayers.hpp"

// Custom Imports
#include "Constants/Camera/CameraConstants.hpp"
#include "Constants/Core/WindowControlConstants.hpp"
#include "Constants/Rendering/StarLayerConstants.hpp"

// Standard Library Imports
#include <algorithm>
#include <cmath>
#include <numbers>
#include <random>

namespace
{
// --- Layer settings: each goes smoothly from the farthest layer's value to the nearest layer's --- //
constexpr double FARTHEST_DEPTH = 0.05;
constexpr double NEAREST_DEPTH = 0.5;
// Farther layers have more stars, smaller and fainter
constexpr double FARTHEST_STARS_ON_SCREEN = 70.0;
constexpr double NEAREST_STARS_ON_SCREEN = 8.0;
constexpr float FARTHEST_MIN_RADIUS = 0.5f, FARTHEST_MAX_RADIUS = 0.8f; // window points
constexpr float NEAREST_MIN_RADIUS = 1.0f, NEAREST_MAX_RADIUS = 1.8f;
constexpr float FARTHEST_MIN_ALPHA = 0.2f, FARTHEST_MAX_ALPHA = 0.5f;
constexpr float NEAREST_MIN_ALPHA = 0.55f, NEAREST_MAX_ALPHA = 1.0f;

// Zoomed out from startup, a layer's stars on screen grow as (startup zoom / layer zoom)^2. Thinning takes away this
// much of that growth (as a power): 1 would keep each layer's count on screen fixed, 0 would not thin at all.
// 0.75 lets the sky get somewhat denser zoomed out (about 1,900 stars at MIN_ZOOM against 950 at startup).
constexpr double THINNING = 0.75;

// --- The galaxy band: in one far layer, so it moves as one piece --- //
constexpr int BAND_LAYER = 2;
constexpr double BAND_STARS_ON_SCREEN = 250.0;
// Its thickness (one bell-curve spread) and how far it wobbles, as shares of the tile's height
constexpr double BAND_THICKNESS = 0.07;
constexpr double BAND_WOBBLE = 0.12;

// --- Clusters: each in one layer --- //
constexpr int CLUSTER_COUNT = 50;
constexpr int SMALLEST_CLUSTER_STARS = 20;
constexpr int BIGGEST_CLUSTER_STARS = 45;
// One bell-curve spread, in window points at startup zoom
constexpr double SMALLEST_CLUSTER_SPREAD = 10.0;
constexpr double BIGGEST_CLUSTER_SPREAD = 60.0;

struct StarCluster
{
    int layer;
    DynamoEngine::Vector2D center; // layer units
    double spread;                 // layer units
    int star_count;
};

// One kind of star: its surface temperature (K) and its share of the stars
struct StarClass
{
    float temperature;
    float share;
};

// The stars of a real night sky, cool to hot: mostly orange and yellow, a few blue-white (hot stars are rare, but so
// bright that they are seen from far away). The shares add up to 1.
constexpr StarClass STAR_CLASSES[] = {
    {3300.0f, 0.22f},  // M: red
    {4500.0f, 0.30f},  // K: orange
    {5800.0f, 0.20f},  // G: yellow, like the Sun
    {6800.0f, 0.13f},  // F: yellow-white
    {9000.0f, 0.10f},  // A: white
    {18000.0f, 0.04f}, // B: blue-white
    {35000.0f, 0.01f}, // O: blue
};

// A float in [0, 1) from the generator's top 24 bits. Done by hand: std::uniform_real_distribution gives different
// numbers on Mac and Windows (each standard library has its own), mt19937 itself is the same everywhere.
float randomUnitFloat(std::mt19937& rng) { return static_cast<float>(rng() >> 8) * (1.0f / 16777216.0f); }

float randomBetween(std::mt19937& rng, float low, float high) { return low + (high - low) * randomUnitFloat(rng); }

// A number from a bell curve (average 0, spread 1), by the Box-Muller method. By hand for the same reason as above.
double randomBellCurve(std::mt19937& rng)
{
    const double above_zero = 1.0 - randomUnitFloat(rng); // (0, 1]: log(0) would be minus infinity
    const double angle = 2.0 * std::numbers::pi * randomUnitFloat(rng);
    return std::sqrt(-2.0 * std::log(above_zero)) * std::cos(angle);
}

// A point anywhere in a tile centered on (0, 0)
DynamoEngine::Vector2D randomTilePosition(std::mt19937& rng, DynamoEngine::Vector2D tile)
{
    return {(randomUnitFloat(rng) - 0.5) * tile.x_val, (randomUnitFloat(rng) - 0.5) * tile.y_val};
}

// Moves a coordinate by whole tiles until it is within half a tile of 0
double wrapIntoTile(double value, double tile) { return value - tile * std::round(value / tile); }

// A point in the galaxy band: a soft stripe across the tile that wobbles once per tile width, so it joins up across
// the wrap
DynamoEngine::Vector2D randomBandPosition(std::mt19937& rng, DynamoEngine::Vector2D tile)
{
    const double x = (randomUnitFloat(rng) - 0.5) * tile.x_val;
    const double wobble = BAND_WOBBLE * tile.y_val * std::sin(2.0 * std::numbers::pi * x / tile.x_val);
    return {x, wobble + randomBellCurve(rng) * BAND_THICKNESS * tile.y_val};
}

float randomStarTemperature(std::mt19937& rng)
{
    float pick = randomUnitFloat(rng);
    for (const StarClass& star_class : STAR_CLASSES)
    {
        if (pick < star_class.share)
        {
            return star_class.temperature * randomBetween(rng, 0.9f, 1.1f); // stars of one class differ a little
        }
        pick -= star_class.share;
    }
    return STAR_CLASSES[0].temperature; // only if rounding left `pick` just above the last share
}

// How many stars give `stars_on_screen` in the startup view (where every layer's zoom is STARTUP_ZOOM_VALUE)
int starsForTile(double stars_on_screen, DynamoEngine::Vector2D tile)
{
    const double startup_view_area = (SCREEN_WIDTH / STARTUP_ZOOM_VALUE) * (SCREEN_HEIGHT / STARTUP_ZOOM_VALUE);
    return static_cast<int>(stars_on_screen * (tile.x_val * tile.y_val) / startup_view_area);
}

void addStar(std::vector<TwinklingStarVertex>& stars, std::mt19937& rng, const StarLayer& layer,
             DynamoEngine::Vector2D position, DynamoEngine::Vector2D tile)
{
    TwinklingStarVertex star;
    star.x = static_cast<float>(wrapIntoTile(position.x_val, tile.x_val));
    star.y = static_cast<float>(wrapIntoTile(position.y_val, tile.y_val));
    star.radius = randomBetween(rng, layer.min_radius, layer.max_radius);
    star.alpha = randomBetween(rng, layer.min_alpha, layer.max_alpha);
    star.twinkle_speed = randomBetween(rng, 0.25f, 2.5f);
    star.temperature = randomStarTemperature(rng);
    star.seed = static_cast<uint32_t>(rng());
    star.appear_share = 0.0f; // set once the whole layer is in (setAppearShares)
    stars.push_back(star);
}

// How bright a star looks: its brightness times its size
float starBrightness(const TwinklingStarVertex& star) { return star.alpha * star.radius; }

// Sorts one layer's stars brightest first and spreads their appear shares evenly over (0, 1 / STAR_FADE_RANGE], so at a
// shown share of 1 every star has fully faded in
void setAppearShares(std::vector<TwinklingStarVertex>& stars, uint32_t first_star, uint32_t star_count)
{
    // stable_sort: stars equally bright keep their order, so the sky is the same on every machine
    std::stable_sort(stars.begin() + first_star, stars.begin() + first_star + star_count,
                     [](const TwinklingStarVertex& a, const TwinklingStarVertex& b)
                     { return starBrightness(a) > starBrightness(b); });
    for (uint32_t k = 0; k < star_count; k++)
    {
        const double share = (k + 0.5) / static_cast<double>(star_count);
        stars[first_star + k].appear_share = static_cast<float>(share / STAR_FADE_RANGE);
    }
}
} // namespace

StarLayer makeStarLayer(int index)
{
    const double share = static_cast<double>(index) / (STAR_LAYER_COUNT - 1); // 0 = farthest, 1 = nearest
    const float share_f = static_cast<float>(share);

    StarLayer layer;
    layer.depth = std::lerp(FARTHEST_DEPTH, NEAREST_DEPTH, share);
    layer.stars_on_screen = std::lerp(FARTHEST_STARS_ON_SCREEN, NEAREST_STARS_ON_SCREEN, share);
    layer.min_radius = std::lerp(FARTHEST_MIN_RADIUS, NEAREST_MIN_RADIUS, share_f);
    layer.max_radius = std::lerp(FARTHEST_MAX_RADIUS, NEAREST_MAX_RADIUS, share_f);
    layer.min_alpha = std::lerp(FARTHEST_MIN_ALPHA, NEAREST_MIN_ALPHA, share_f);
    layer.max_alpha = std::lerp(FARTHEST_MAX_ALPHA, NEAREST_MAX_ALPHA, share_f);
    return layer;
}

double starLayerZoom(double world_zoom, double depth)
{
    return STARTUP_ZOOM_VALUE * std::pow(world_zoom / STARTUP_ZOOM_VALUE, depth);
}

double starLayerShownShare(const StarLayer& layer, double world_zoom)
{
    const double layer_zoom_change = starLayerZoom(world_zoom, layer.depth) / STARTUP_ZOOM_VALUE; // < 1 zoomed out
    return std::min(1.0, std::pow(layer_zoom_change, 2.0 * THINNING));
}

uint32_t starsToDraw(uint32_t star_count, double shown_share)
{
    // Star k starts to fade in at a shown share of (k + 0.5) / star_count / STAR_FADE_RANGE (setAppearShares)
    const double started = shown_share * STAR_FADE_RANGE * star_count + 0.5;
    if (started >= star_count)
    {
        return star_count;
    }
    return static_cast<uint32_t>(started);
}

DynamoEngine::Vector2D starLayerTileSize(const StarLayer& layer, double display_width, double display_height)
{
    const double smallest_layer_zoom = starLayerZoom(MIN_ZOOM, layer.depth);
    const double margin = 2.0 * layer.max_radius; // window points
    return {(display_width + margin) / smallest_layer_zoom, (display_height + margin) / smallest_layer_zoom};
}

DynamoEngine::Vector2D moveStarLayerCenter(DynamoEngine::Vector2D layer_center,
                                           DynamoEngine::Vector2D world_center_move, double world_zoom,
                                           const StarLayer& layer, DynamoEngine::Vector2D tile)
{
    // The world move on screen is world_center_move * world_zoom; the layer's is `depth` times that, in layer units
    const double layer_units_per_world_unit = layer.depth * world_zoom / starLayerZoom(world_zoom, layer.depth);
    layer_center += world_center_move * layer_units_per_world_unit;
    return {wrapIntoTile(layer_center.x_val, tile.x_val), wrapIntoTile(layer_center.y_val, tile.y_val)};
}

StarField makeStarField(double display_width, double display_height)
{
    StarField field;
    std::mt19937 rng(12345);

    for (int i = 0; i < STAR_LAYER_COUNT; i++)
    {
        field.layers[i] = makeStarLayer(i);
        field.tiles[i] = starLayerTileSize(field.layers[i], display_width, display_height);
    }

    // The clusters first, so each layer can add its own below. More small ones than big ones (the share is squared).
    std::vector<StarCluster> clusters;
    for (int i = 0; i < CLUSTER_COUNT; i++)
    {
        StarCluster cluster;
        cluster.layer = static_cast<int>(rng() % STAR_LAYER_COUNT);
        cluster.center = randomTilePosition(rng, field.tiles[cluster.layer]);
        const double size_share = randomUnitFloat(rng) * randomUnitFloat(rng);
        const double spread_points = std::lerp(SMALLEST_CLUSTER_SPREAD, BIGGEST_CLUSTER_SPREAD, size_share);
        cluster.spread = spread_points / STARTUP_ZOOM_VALUE; // at startup zoom a layer unit is 1 / STARTUP_ZOOM points
        cluster.star_count = static_cast<int>(std::lerp(static_cast<double>(SMALLEST_CLUSTER_STARS),
                                                        static_cast<double>(BIGGEST_CLUSTER_STARS), size_share));
        clusters.push_back(cluster);
    }

    for (int i = 0; i < STAR_LAYER_COUNT; i++)
    {
        const StarLayer& layer = field.layers[i];
        const DynamoEngine::Vector2D tile = field.tiles[i];
        field.first_star[i] = static_cast<uint32_t>(field.stars.size());

        const int scattered_count = starsForTile(layer.stars_on_screen, tile);
        for (int s = 0; s < scattered_count; s++)
        {
            addStar(field.stars, rng, layer, randomTilePosition(rng, tile), tile);
        }

        if (i == BAND_LAYER)
        {
            const int band_count = starsForTile(BAND_STARS_ON_SCREEN, tile);
            for (int s = 0; s < band_count; s++)
            {
                addStar(field.stars, rng, layer, randomBandPosition(rng, tile), tile);
            }
        }

        for (const StarCluster& cluster : clusters)
        {
            if (cluster.layer != i)
            {
                continue;
            }
            for (int s = 0; s < cluster.star_count; s++)
            {
                const DynamoEngine::Vector2D position = {cluster.center.x_val + randomBellCurve(rng) * cluster.spread,
                                                         cluster.center.y_val + randomBellCurve(rng) * cluster.spread};
                addStar(field.stars, rng, layer, position, tile);
            }
        }

        field.star_count[i] = static_cast<uint32_t>(field.stars.size()) - field.first_star[i];
        setAppearShares(field.stars, field.first_star[i], field.star_count[i]);
    }
    return field;
}
