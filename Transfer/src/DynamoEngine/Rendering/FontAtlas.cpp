// File: Transfer/src/DynamoEngine/Rendering/FontAtlas.cpp

#include "DynamoEngine/Rendering/FontAtlas.hpp"

// SDL Imports
#include <SDL3/SDL_log.h>
#include <SDL3/SDL_pixels.h>
#include <SDL3/SDL_rect.h>
#include <SDL3/SDL_stdinc.h>

// Standard Library Imports
#include <algorithm>

namespace DynamoEngine
{
namespace
{
// The atlas texture's size: big enough for both text sizes up to ~100 pixels tall (e.g. 18-point text on a 4K Retina
// screen at full size)
constexpr int ATLAS_WIDTH = 1024;
constexpr int ATLAS_HEIGHT = 1024;
constexpr int PADDING = 2; // gap between glyphs so linear filtering doesn't bleed neighbors in
} // namespace

SDL_Surface* FontAtlas::buildAtlas(TTF_Font* font, float font_size, float small_font_size, float pixel_scale)
{
    if (font == nullptr || font_size <= 0.0f || small_font_size <= 0.0f || pixel_scale <= 0.0f)
    {
        return nullptr;
    }
    m_pixel_scale = pixel_scale;

    SDL_Surface* atlas = SDL_CreateSurface(ATLAS_WIDTH, ATLAS_HEIGHT, SDL_PIXELFORMAT_RGBA32);
    if (atlas == nullptr)
    {
        return nullptr;
    }
    SDL_FillSurfaceRect(atlas, nullptr, SDL_MapSurfaceRGBA(atlas, 255, 255, 255, 0));

    // The regular glyphs first, then the small ones in the space after them
    AtlasCursor cursor;
    if (!bakeGlyphSet(font, font_size, atlas, cursor, m_regular) ||
        !bakeGlyphSet(font, small_font_size, atlas, cursor, m_small))
    {
        SDL_DestroySurface(atlas);
        return nullptr;
    }
    return atlas;
}

bool FontAtlas::bakeGlyphSet(TTF_Font* font, float font_size, SDL_Surface* atlas, AtlasCursor& cursor, GlyphSet& set)
{
    // Render the glyphs at their real on-screen size in pixels
    if (!TTF_SetFontSize(font, font_size * m_pixel_scale))
    {
        return false;
    }

    // Everything is measured in pixels while baking, then divided by the pixel scale to store it in UI points
    set.font_height = static_cast<float>(TTF_GetFontHeight(font)) / m_pixel_scale;

    for (char character = FIRST_GLYPH; character <= LAST_GLYPH; ++character)
    {
        SDL_Surface* glyph_surface =
            TTF_RenderGlyph_Blended(font, static_cast<Uint32>(character), SDL_Color{255, 255, 255, 255});
        if (glyph_surface == nullptr)
        {
            continue;
        }

        // Wrap to the next row when this glyph wouldn't fit
        if (cursor.x + glyph_surface->w + PADDING > ATLAS_WIDTH)
        {
            cursor.x = 0;
            cursor.y += cursor.row_height + PADDING;
            cursor.row_height = 0;
        }
        if (cursor.y + glyph_surface->h > ATLAS_HEIGHT)
        {
            SDL_LogError(SDL_LOG_CATEGORY_APPLICATION,
                         "FontAtlas: text too large for the atlas, glyphs from '%c' missing", character);
            SDL_DestroySurface(glyph_surface);
            return true; // what fit is still usable
        }

        SDL_Rect destination = {cursor.x, cursor.y, glyph_surface->w, glyph_surface->h};
        SDL_BlitSurface(glyph_surface, nullptr, atlas, &destination);

        int advance = 0;
        TTF_GetGlyphMetrics(font, static_cast<Uint32>(character), nullptr, nullptr, nullptr, nullptr, &advance);

        GlyphMetrics& metrics = set.glyphs[static_cast<std::size_t>(character - FIRST_GLYPH)];
        metrics.u1 = static_cast<float>(cursor.x) / ATLAS_WIDTH;
        metrics.v1 = static_cast<float>(cursor.y) / ATLAS_HEIGHT;
        metrics.u2 = static_cast<float>(cursor.x + glyph_surface->w) / ATLAS_WIDTH;
        metrics.v2 = static_cast<float>(cursor.y + glyph_surface->h) / ATLAS_HEIGHT;
        metrics.width = static_cast<float>(glyph_surface->w) / m_pixel_scale;
        metrics.height = static_cast<float>(glyph_surface->h) / m_pixel_scale;
        metrics.advance_x = static_cast<float>(advance) / m_pixel_scale;

        cursor.x += glyph_surface->w + PADDING;
        cursor.row_height = std::max(cursor.row_height, glyph_surface->h);

        SDL_DestroySurface(glyph_surface);
    }
    return true;
}

GlyphMetrics FontAtlas::glyph(char character, TextSize size) const
{
    if (character < FIRST_GLYPH || character > LAST_GLYPH)
    {
        return GlyphMetrics{};
    }
    return glyphSet(size).glyphs[static_cast<std::size_t>(character - FIRST_GLYPH)];
}

float FontAtlas::measureTextWidth(std::string_view text, TextSize size) const
{
    float width = 0.0f;
    for (char character : text)
    {
        width += glyph(character, size).advance_x;
    }
    return width;
}
} // namespace DynamoEngine