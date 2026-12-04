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

// Must match Materials.hpp and GPUTypes.hpp
static const uint VERTEX_MATTER_SHIFT = 16;
static const uint PHASE_SLOTS = 4;
static const uint PHASE_GAS = 2;

// Realistic colors: one row per material (Material order), one column per phase (solid, liquid, gas, plasma unused)
static const float3 MATTER_COLORS[16] =
{
    float3(0.45, 0.40, 0.35), float3(1.00, 0.45, 0.10), float3(0.70, 0.55, 0.45), float3(1.0, 1.0, 1.0), // Rock
    float3(0.70, 0.72, 0.75), float3(1.00, 0.80, 0.40), float3(0.80, 0.75, 0.65), float3(1.0, 1.0, 1.0), // Metal
    float3(0.85, 0.95, 1.00), float3(0.15, 0.40, 1.00), float3(0.90, 0.92, 0.95), float3(1.0, 1.0, 1.0), // Water
    float3(0.90, 0.92, 1.00), float3(0.70, 0.80, 1.00), float3(0.75, 0.80, 1.00), float3(1.0, 1.0, 1.0), // Hydrogen
};

// Temperature view: blue (cold) to white (about room temperature) to bright red (hot), blended in log10(K). Not
// physical colors: the point is reading temperatures at a glance.
static const float COLD_K = 3.0;      // space: full blue
static const float NEUTRAL_K = 300.0; // about room temperature: white
static const float HOT_K = 3000.0;    // rock and metal boil: full red, and anything hotter
static const float3 COLD_COLOR = float3(0.10, 0.25, 1.00);
static const float3 NEUTRAL_COLOR = float3(1.00, 1.00, 1.00);
static const float3 HOT_COLOR = float3(1.00, 0.05, 0.05);

float3 temperatureColor(float kelvin)
{
    float t = log10(clamp(kelvin, COLD_K, HOT_K));
    if (t <= log10(NEUTRAL_K))
    {
        return lerp(COLD_COLOR, NEUTRAL_COLOR, (t - log10(COLD_K)) / (log10(NEUTRAL_K) - log10(COLD_K)));
    }
    return lerp(NEUTRAL_COLOR, HOT_COLOR, (t - log10(NEUTRAL_K)) / (log10(HOT_K) - log10(NEUTRAL_K)));
}

float4 main(VertexOutput input) : SV_Target
{
    float dist = length(input.localPos);

    if (dist > 1.0)
    {
        discard;
    }

    uint viewMode = input.viewMode;
    uint matter = (input.flags >> VERTEX_MATTER_SHIFT) & 0xFF;
    uint phase = matter % PHASE_SLOTS;

    float4 color;

    if (viewMode == VIEW_REALISTIC)
    {
        color = float4(MATTER_COLORS[matter], 1.0);
    }
    else if (viewMode == VIEW_MASS)
    {
        //--------------------------------
        // Mass View
        //--------------------------------

        float massMag = saturate(abs(input.logMass) / 8.0);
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
    // Gases are see-through in the realistic view only: in the data views a faded color would read as another value
    if (phase == PHASE_GAS && viewMode == VIEW_REALISTIC)
    {
        color.a *= 0.4;
    }

    return color;
}