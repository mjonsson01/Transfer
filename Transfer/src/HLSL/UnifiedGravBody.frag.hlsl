struct VertexOutput
{
    float4 clipPos : SV_POSITION;
    float4 color   : COLOR0;
    float2 localPos : TEXCOORD0;

    float logMass   : TEXCOORD1;
    float temperature : TEXCOORD10;
    float charge : TEXCOORD11;

    uint flags : TEXCOORD12;
    uint seed : TEXCOORD13;

    uint viewMode : TEXCOORD14;
};

// Must match VisorView in the C++ code
static const uint VIEW_REALISTIC = 0;
static const uint VIEW_MASS = 1;
static const uint VIEW_CHARGE = 2;
static const uint VIEW_TEMPERATURE = 3;

// Temperature view: a thermal-camera scale with one color every half decade (x3.16) from 3 K to 300,000 K, blended
// in log10(K). Cold to hot: indigo, violet, purple, magenta, crimson, then the colors a glowing body goes through (red,
// yellow, white, fading to blue-white). Must match TEMPERATURE_KEY in VisorKey.cpp.
// Mass view: full color at a mass of +-1e12 (12 decades), past anything the spawn sliders make (~1e10).
// Must match MASS_KEY in VisorKey.cpp.
static const float MASS_DECADES_SHOWN = 12.0;

static const float COLDEST_K = 3.0;
static const float DECADES_SHOWN = 5.0; // 3 K to 300,000 K
static const uint TEMPERATURE_STOP_COUNT = 11;
static const float3 TEMPERATURE_STOP_COLORS[TEMPERATURE_STOP_COUNT] = {
    float3(46, 31, 140) / 255.0,   // 3 K: space
    float3(92, 31, 191) / 255.0,   // 9.5 K
    float3(148, 31, 191) / 255.0,  // 30 K
    float3(204, 31, 153) / 255.0,  // 95 K
    float3(235, 31, 77) / 255.0,   // 300 K: where bodies spawn
    float3(255, 51, 0) / 255.0,    // 950 K: glowing red
    float3(255, 217, 26) / 255.0,  // 3,000 K: yellow-hot
    float3(255, 255, 255) / 255.0, // 9,500 K: white-hot
    float3(221, 234, 255) / 255.0, // 30,000 K
    float3(187, 213, 255) / 255.0, // 95,000 K
    float3(153, 191, 255) / 255.0, // 300,000 K and hotter: blue-white, like the hottest stars
};

float3 temperatureColor(float kelvin)
{
    float position = saturate(log10(max(kelvin, COLDEST_K) / COLDEST_K) / DECADES_SHOWN); // 0 at 3 K, 1 at 300,000 K
    float scaled = position * (TEMPERATURE_STOP_COUNT - 1);
    uint low = min(uint(scaled), TEMPERATURE_STOP_COUNT - 2);
    return lerp(TEMPERATURE_STOP_COLORS[low], TEMPERATURE_STOP_COLORS[low + 1], scaled - float(low));
}

float4 main(VertexOutput input) : SV_Target
{
    float dist = length(input.localPos);

    if (dist > 1.0)
    {
        discard;
    }

    uint viewMode = input.viewMode;

    float4 color;

    if (viewMode == VIEW_REALISTIC)
    {
        // "Real" view
        color = float4(0, 1.0, 0.0, 1.0);
    }
    else if (viewMode == VIEW_MASS)
    {
        //--------------------------------
        // Mass View
        //--------------------------------

        float massMag = saturate(abs(input.logMass) / MASS_DECADES_SHOWN);
        // Scale brightness of a pure hue instead of blending toward white, so
        // color stays fully saturated across the whole mass range instead of
        // washing out near zero mass.
        float brightness = lerp(0.35, 1.0, massMag);
        float3 c;

        if (input.logMass < 0.0)
        {
            // Negative mass:
            // white -> red
            c = lerp(
                float3(1.0, 1.0, 1.0),
                float3(1.0, 0.0, 0.0),
                massMag);
        }
        else
        {
            // Positive mass:
            // white -> blue
            c = lerp(
                float3(1.0, 1.0, 1.0),
                float3(0.0, 0.0, 1.0),
                massMag);
        }

        color = float4(c, 1.0);
    }
    else if (viewMode == VIEW_CHARGE)
    {
        color = float4(1, 0, 0, 1);
    }
    else if (viewMode == VIEW_TEMPERATURE)
    {
        color = float4(temperatureColor(input.temperature), 1.0);
    }
    else
    {
        color = float4(1, 0, 1, 1); // debug magenta: an unknown view mode is a bug, so make it obvious
    }

    //------------------------------------
    // Opacity rules
    //------------------------------------

    bool isMacroGhost = (input.flags & (1u << 3)) != 0;
    bool isCollidable = (input.flags & (1u << 5)) != 0;
    bool isPreview = (input.flags & (1u<<15)) != 0;
    if (isMacroGhost || !isCollidable || isPreview)
    {
        color.a *= 0.7;
    }

    return color;
}