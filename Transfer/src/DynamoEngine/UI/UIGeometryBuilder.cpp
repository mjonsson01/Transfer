// File: Transfer/src/DynamoEngine/UI/UIGeometryBuilder.cpp

#include "DynamoEngine/UI/UIGeometryBuilder.hpp"

// Standard Library Imports
#include <cmath>
#include <cstdint>

namespace DynamoEngine
{
UIGeometryBuilder::UIGeometryBuilder(std::vector<UIVertex>& output_vertices, const FontAtlas& font_atlas)
    : m_vertices(output_vertices), m_font_atlas(font_atlas)
{
}

void UIGeometryBuilder::addRect(const SDL_FRect& rect, SDL_Color color)
{
    addQuad(rect, SDL_FRect{0.0f, 0.0f, 0.0f, 0.0f}, color, color, UIVertexMode::Solid);
}

void UIGeometryBuilder::addRectOutline(const SDL_FRect& rect, SDL_Color color, float thickness)
{
    addRect({rect.x, rect.y, rect.w, thickness}, color);                      // top
    addRect({rect.x, rect.y + rect.h - thickness, rect.w, thickness}, color); // bottom
    addRect({rect.x, rect.y, thickness, rect.h}, color);                      // left
    addRect({rect.x + rect.w - thickness, rect.y, thickness, rect.h}, color); // right
}

void UIGeometryBuilder::addHorizontalGradient(const SDL_FRect& rect, SDL_Color left_color, SDL_Color right_color)
{
    addQuad(rect, SDL_FRect{0.0f, 0.0f, 0.0f, 0.0f}, left_color, right_color, UIVertexMode::Solid);
}

void UIGeometryBuilder::addText(std::string_view text, Vector2F top_left, SDL_Color color, TextSize size)
{
    // Start on a whole screen pixel. Glyph sizes and advances are whole pixels too, so every glyph stays on the
    // pixel grid and each atlas pixel covers exactly one screen pixel: crisp text at any UI scale.
    float cursor_x = snapToPixel(top_left.x_val);
    const float top = snapToPixel(top_left.y_val);
    for (char character : text)
    {
        GlyphMetrics metrics = m_font_atlas.glyph(character, size);

        SDL_FRect glyph_rect = {cursor_x + metrics.offset_x, top + metrics.offset_y, metrics.width, metrics.height};
        SDL_FRect uv_rect = {metrics.u1, metrics.v1, metrics.u2 - metrics.u1, metrics.v2 - metrics.v1};
        addQuad(glyph_rect, uv_rect, color, color, UIVertexMode::Textured);

        cursor_x += metrics.advance_x;
    }
}

void UIGeometryBuilder::addTextCentered(std::string_view text, const SDL_FRect& area, SDL_Color color, TextSize size)
{
    Vector2F top_left = {area.x + (area.w - measureTextWidth(text, size)) / 2.0f,
                         area.y + (area.h - fontHeight(size)) / 2.0f};
    addText(text, top_left, color, size);
}

float UIGeometryBuilder::snapToPixel(float ui_coordinate) const
{
    const float pixel_scale = m_font_atlas.pixelScale(); // screen pixels per UI point
    return std::round(ui_coordinate * pixel_scale) / pixel_scale;
}

void UIGeometryBuilder::addQuad(const SDL_FRect& rect, const SDL_FRect& uv_rect, SDL_Color left_color,
                                SDL_Color right_color, UIVertexMode mode)
{
    const float x1 = rect.x;
    const float y1 = rect.y;
    const float x2 = rect.x + rect.w;
    const float y2 = rect.y + rect.h;

    const float u1 = uv_rect.x;
    const float v1 = uv_rect.y;
    const float u2 = uv_rect.x + uv_rect.w;
    const float v2 = uv_rect.y + uv_rect.h;

    // Colors as 0 to 1, for the left and right edges
    const float left_r = left_color.r / 255.0f;
    const float left_g = left_color.g / 255.0f;
    const float left_b = left_color.b / 255.0f;
    const float left_a = left_color.a / 255.0f;
    const float right_r = right_color.r / 255.0f;
    const float right_g = right_color.g / 255.0f;
    const float right_b = right_color.b / 255.0f;
    const float right_a = right_color.a / 255.0f;
    const auto mode_value = static_cast<uint32_t>(mode);

    // Two triangles: (top-left, top-right, bottom-left) and (top-right, bottom-right, bottom-left)
    m_vertices.push_back({x1, y1, u1, v1, left_r, left_g, left_b, left_a, 0, mode_value});
    m_vertices.push_back({x2, y1, u2, v1, right_r, right_g, right_b, right_a, 0, mode_value});
    m_vertices.push_back({x1, y2, u1, v2, left_r, left_g, left_b, left_a, 0, mode_value});
    m_vertices.push_back({x2, y1, u2, v1, right_r, right_g, right_b, right_a, 0, mode_value});
    m_vertices.push_back({x2, y2, u2, v2, right_r, right_g, right_b, right_a, 0, mode_value});
    m_vertices.push_back({x1, y2, u1, v2, left_r, left_g, left_b, left_a, 0, mode_value});
}
} // namespace DynamoEngine