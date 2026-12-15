// One star layer's camera (StarLayerConstants in CameraData.hpp): the layer's own zoom and view center
cbuffer StarLayerConstants : register(b0, space1)
{
    float screenWidth;
    float screenHeight;
    float layerZoom;
    float centerX;
    float centerY;
    float tileWidth;
    float tileHeight;
    float pixelDensity; // pixels per window point
    float shownShare;    // the share of the layer's stars shown at this zoom, brightest first
    float starFadeRange; // a star fades in while shownShare grows from its appearShare to this times that
    float _padding1;
    float _padding2;
}

struct VertexOutput
{
    float4 clipPos : SV_POSITION;
    float2 localPos : TEXCOORD0;

    float alpha : TEXCOORD1;
    float twinkleSpeed : TEXCOORD2;
    uint seed : TEXCOORD3;
    float temperature : TEXCOORD4;
};

static float2 offsets[6] =
{
    float2(-1,-1),
    float2( 1,-1),
    float2(-1, 1),

    float2(-1, 1),
    float2( 1,-1),
    float2( 1, 1)
};

VertexOutput main(
    float2 pos          : POSITION0,
    float radius        : TEXCOORD0,
    float alpha         : TEXCOORD1,
    float twinkleSpeed  : TEXCOORD2,
    uint seed           : TEXCOORD3,
    float temperature   : TEXCOORD4,
    float appearShare   : TEXCOORD5,
    uint vertexId       : SV_VertexID)
{
    VertexOutput output;

    float2 local = offsets[vertexId % 6];

    // Where the star is from the view's center, wrapped into one tile: the layer repeats forever, and a tile is
    // bigger than the screen at every zoom, so no star shows twice
    float2 tile = float2(tileWidth, tileHeight);
    float2 fromCenter = pos - float2(centerX, centerY);
    fromCenter -= tile * round(fromCenter / tile);

    // How far this star has faded in: along log(share), like the zoom itself eases, then smoothstep (starts and ends
    // gently). Faint stars have bigger appear shares, so they are the ones that come and go with zoom.
    float fade = saturate(log(shownShare / appearShare) / log(starFadeRange));
    float reveal = fade * fade * (3.0 - 2.0 * fade);

    // The radius is in window points (stars don't grow with zoom). A fading star shrinks and dims, so it grows in
    // rather than switching on. Never drawn under MIN_RADIUS_PIXELS (a smaller star flickers in and out as the view
    // moves): a star made bigger is dimmed by as much.
    const float MIN_RADIUS_PIXELS = 1.0;
    float shownRadius = radius * reveal;
    float screenRadius = max(shownRadius, MIN_RADIUS_PIXELS / pixelDensity);
    float coverage = shownRadius / screenRadius;

    // The quad reaches one pixel past the star's edge, so the fragment shader has room to soften that edge
    float quadRadius = screenRadius + 1.0 / pixelDensity;
    float2 screenPos = float2(screenWidth, screenHeight) * 0.5 + fromCenter * layerZoom + local * quadRadius;

    float2 normalizedPos = (screenPos / float2(screenWidth, screenHeight)) * 2.0 - 1.0;
    normalizedPos.y *= -1.0;
    output.clipPos = float4(normalizedPos, 0.0, 1.0);

    output.localPos = local * (quadRadius / screenRadius); // 1 at the star's edge

    output.alpha = alpha * coverage * reveal; // coverage by the radius, not the area: the area dimmed too much
    output.twinkleSpeed = twinkleSpeed;
    output.seed = seed;
    output.temperature = temperature;

    return output;
}