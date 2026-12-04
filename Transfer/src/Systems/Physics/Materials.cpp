// File: Transfer/src/Systems/Physics/Materials.cpp
#include "Systems/Physics/Materials.hpp"

// Standard Library Imports
#include <algorithm>

namespace
{
// In Material order. Game values (roughly basalt, iron, water, hydrogen): tune by eye.
const MaterialProperties MATERIAL_TABLE[MATERIAL_COUNT] = {
    // name, specific heat, melts, boils, melting heat, boiling heat, viscosity, cohesion, spawn: solid, liquid, gas
    {"Rock", 1000.0, 1400.0, 3000.0, 400000.0, 6000000.0, 0.10, 3000.0, 250.0, 1700.0, 3500.0},
    {"Metal", 450.0, 1811.0, 3134.0, 247000.0, 6090000.0, 0.02, 5000.0, 250.0, 2100.0, 3500.0},
    {"Water", 4186.0, 273.15, 373.15, 334000.0, 2260000.0, 0.01, 2000.0, 250.0, 293.0, 400.0},
    {"Hydrogen", 14300.0, 14.0, 20.0, 58000.0, 446000.0, 0.005, 500.0, 10.0, 17.0, 300.0},
};

// The heat at the edges of the melting and boiling plateaus
struct HeatBands
{
    double melt_start; // at the melting point
    double melt_end;   // fully melted
    double boil_start; // at the boiling point
    double boil_end;   // fully boiled
};

HeatBands heatBands(const MaterialProperties& properties)
{
    HeatBands bands;
    bands.melt_start = properties.specific_heat * properties.melting_point;
    bands.melt_end = bands.melt_start + properties.melting_heat;
    bands.boil_start =
        bands.melt_end + properties.specific_heat * (properties.boiling_point - properties.melting_point);
    bands.boil_end = bands.boil_start + properties.boiling_heat;
    return bands;
}
} // namespace

const MaterialProperties& materialProperties(Material material) { return MATERIAL_TABLE[static_cast<int>(material)]; }

const char* phaseName(Phase phase)
{
    switch (phase)
    {
    case Phase::Solid:
        return "Solid";
    case Phase::Liquid:
        return "Liquid";
    case Phase::Gas:
        return "Gas";
    }
    return "?";
}

double temperatureFromHeat(Material material, double heat)
{
    const MaterialProperties& properties = materialProperties(material);
    HeatBands bands = heatBands(properties);
    if (heat <= bands.melt_start)
    {
        return heat / properties.specific_heat;
    }
    if (heat < bands.melt_end)
    {
        return properties.melting_point;
    }
    if (heat <= bands.boil_start)
    {
        return properties.melting_point + (heat - bands.melt_end) / properties.specific_heat;
    }
    if (heat < bands.boil_end)
    {
        return properties.boiling_point;
    }
    return properties.boiling_point + (heat - bands.boil_end) / properties.specific_heat;
}

double heatAtTemperature(Material material, Phase phase, double temperature)
{
    const MaterialProperties& properties = materialProperties(material);
    HeatBands bands = heatBands(properties);
    switch (phase)
    {
    case Phase::Solid:
        return properties.specific_heat * temperature;
    case Phase::Liquid:
        return bands.melt_end + properties.specific_heat * (temperature - properties.melting_point);
    case Phase::Gas:
        return bands.boil_end + properties.specific_heat * (temperature - properties.boiling_point);
    }
    return 0.0;
}

double meltedShare(Material material, double heat)
{
    const MaterialProperties& properties = materialProperties(material);
    double share = (heat - heatBands(properties).melt_start) / properties.melting_heat;
    return std::clamp(share, 0.0, 1.0);
}

Phase phaseAfterHeatChange(Material material, Phase phase, double heat)
{
    HeatBands bands = heatBands(materialProperties(material));
    switch (phase)
    {
    case Phase::Solid:
        if (heat >= bands.boil_end)
        {
            return Phase::Gas; // a huge impact can skip the liquid
        }
        return (heat >= bands.melt_end) ? Phase::Liquid : Phase::Solid;
    case Phase::Liquid:
        if (heat >= bands.boil_end)
        {
            return Phase::Gas;
        }
        return (heat <= bands.melt_start) ? Phase::Solid : Phase::Liquid;
    case Phase::Gas:
        if (heat <= bands.melt_start)
        {
            return Phase::Solid;
        }
        return (heat <= bands.boil_start) ? Phase::Liquid : Phase::Gas;
    }
    return phase;
}

double spawnTemperature(Material material, Phase phase)
{
    const MaterialProperties& properties = materialProperties(material);
    switch (phase)
    {
    case Phase::Solid:
        return properties.solid_spawn_temperature;
    case Phase::Liquid:
        return properties.liquid_spawn_temperature;
    case Phase::Gas:
        return properties.gas_spawn_temperature;
    }
    return 0.0;
}
