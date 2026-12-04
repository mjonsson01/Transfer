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

// Temperature view: a thermal-camera scale from 3 K to 300,000 K, blended in log10(K). Cold to hot: grey-violet, violet,
// magenta, crimson (300 K, spawn), then the colors a glowing body goes through: red-orange, orange, yellow, pale
// yellow, white (12,000 K), then pale blue to blue. The stops are placed by hand, closer together from 300 K to
// 12,000 K where bodies spend most of their time. Must match TEMPERATURE_KEY in VisorKey.cpp.
// Mass view: full color at a mass of +-1e12 (12 decades), past anything the spawn sliders make (~1e10).
// Must match MASS_KEY in VisorKey.cpp.
static const float MASS_DECADES_SHOWN = 12.0;

static const float COLDEST_K = 3.0;
static const float DECADES_SHOWN = 5.0; // 3 K to 300,000 K
static const uint TEMPERATURE_STOP_COUNT = 11;
// Where each stop sits along the scale: log10(K / 3 K) / 5, so 0 = 3 K and 1 = 300,000 K
static const float TEMPERATURE_STOP_POSITIONS[TEMPERATURE_STOP_COUNT] = {
    0.0,     // 3 K
    0.2,     // 30 K
    0.33979, // 150 K
    0.4,     // 300 K
    0.50458, // 1,000 K
    0.56478, // 2,000 K
    0.61339, // 3,500 K
    0.66021, // 6,000 K
    0.72041, // 12,000 K
    0.82499, // 40,000 K
    1.0,     // 300,000 K
};
static const float3 TEMPERATURE_STOP_COLORS[TEMPERATURE_STOP_COUNT] = {
    float3(60, 52, 84) / 255.0,    // 3 K: dark grey-violet (dark but not blue, still visible on black space)
    float3(100, 31, 185) / 255.0,  // 30 K: violet
    float3(170, 31, 170) / 255.0,  // 150 K: magenta
    float3(235, 31, 77) / 255.0,   // 300 K: crimson, where bodies spawn
    float3(255, 60, 0) / 255.0,    // 1,000 K: glowing red-orange
    float3(255, 130, 0) / 255.0,   // 2,000 K: orange
    float3(255, 200, 40) / 255.0,  // 3,500 K: yellow
    float3(255, 240, 150) / 255.0, // 6,000 K: pale yellow
    float3(255, 255, 255) / 255.0, // 12,000 K: white-hot
    float3(200, 220, 255) / 255.0, // 40,000 K: pale blue
    float3(140, 175, 255) / 255.0, // 300,000 K and hotter: blue, like the hottest stars
};

float3 temperatureColor(float kelvin)
{
    float position = saturate(log10(max(kelvin, COLDEST_K) / COLDEST_K) / DECADES_SHOWN); // 0 at 3 K, 1 at 300,000 K
    // Find the two stops around this position and blend between them
    for (uint i = 1; i < TEMPERATURE_STOP_COUNT; ++i)
    {
        if (position <= TEMPERATURE_STOP_POSITIONS[i])
        {
            float low = TEMPERATURE_STOP_POSITIONS[i - 1];
            float high = TEMPERATURE_STOP_POSITIONS[i];
            return lerp(TEMPERATURE_STOP_COLORS[i - 1], TEMPERATURE_STOP_COLORS[i], (position - low) / (high - low));
        }
    }
    return TEMPERATURE_STOP_COLORS[TEMPERATURE_STOP_COUNT - 1];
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