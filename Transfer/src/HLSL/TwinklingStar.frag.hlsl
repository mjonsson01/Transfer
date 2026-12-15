#include "VisorColors.hlsli"

// StarFragmentConstants in CameraData.hpp, one set per star layer
cbuffer StarFragmentConstants : register(b0, space3)
{
    float elapsedTime;
    uint viewMode;
    float _padding1;
    float _padding2;
};

struct VertexOutput
{
    float4 clipPos : SV_POSITION;
    float2 localPos : TEXCOORD0;

    float alpha : TEXCOORD1;
    float twinkleSpeed : TEXCOORD2;
    uint seed : TEXCOORD3;
    float temperature : TEXCOORD4;
};

static const float SUN_TEMPERATURE = 5772.0; // K
static const float TWINKLE_DEPTH = 0.35;      // how far the twinkle swings, as a share of the old full swing

float4 main(VertexOutput input) : SV_Target
{
    // A soft edge about one pixel wide (fwidth: how much dist changes from one pixel to the next). A hard edge made a
    // moving star flicker as its edge crossed pixels.
    float dist = length(input.localPos);
    float edge = saturate((1.0 - dist) / fwidth(dist) + 0.5);
    if (edge <= 0.0)
    {
        discard;
    }

    float phase = frac(float(input.seed % 10000) * 0.61803398875) * 6.28318530718;
    // A gentle twinkle around the same average brightness as before. It used to dip all the way to dark, so stars
    // vanished and came back, which read as stars popping in.
    float twinkle = 0.5 + 0.5 * TWINKLE_DEPTH * sin(elapsedTime * input.twinkleSpeed + phase);

    // The stars are scenery, so in every visor view they stay dimmer than the bodies they sit behind
    float3 starColor;
    float brightness;
    if (viewMode == VIEW_TEMPERATURE)
    {
        starColor = temperatureColor(input.temperature);
        brightness = 0.8;
    }
    else if (viewMode == VIEW_MASS)
    {
        // A main-sequence star's mass from its temperature: roughly (T / T_sun)^2.1 solar masses. Shown white for the
        // lightest stars (0.08 solar masses) to blue for the heaviest (60), on a log scale.
        float solarMasses = pow(input.temperature / SUN_TEMPERATURE, 2.1);
        float massShare = saturate((log10(solarMasses) + 1.1) / 2.9);
        starColor = lerp(float3(1.0, 1.0, 1.0), float3(0.0, 0.0, 1.0), massShare);
        brightness = 0.6;
    }
    else if (viewMode == VIEW_CHARGE)
    {
        starColor = float3(0.6, 0.6, 0.6); // stars carry no charge here: just dim grey
        brightness = 0.35;
    }
    else
    {
        // Realistic: mostly white, with a hint of the star's own color
        starColor = lerp(float3(1.0, 1.0, 1.0), temperatureColor(input.temperature), 0.35);
        brightness = 1.0;
    }

    return float4(starColor, input.alpha * twinkle * brightness * edge);
}
