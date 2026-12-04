// File: Transfer/src/Systems/Physics/Materials.hpp

#pragma once

// Standard Library Imports
#include <cstdint>

// What a body is made of. For heat, 1 px = 1 m and 1 mass unit = 1 kg, so the table holds real-world values.
// Adding a material: a value here, a row in MATERIAL_TABLE (Materials.cpp) and a row in MATTER_COLORS
// (UnifiedGravBody.frag.hlsl).
enum class Material : uint8_t
{
    Rock = 0,
    Metal = 1,
    Water = 2,
    Hydrogen = 3, // the generic gas
};
constexpr int MATERIAL_COUNT = 4;

// The state of matter: every material can be in every phase. The numbers must match the shader.
enum class Phase : uint8_t
{
    Solid = 0,
    Liquid = 1,
    Gas = 2, // Plasma = 3 later: PHASE_SLOTS already has room for it
};
constexpr int PHASE_COUNT = 3;
constexpr int PHASE_SLOTS = 4;

struct MaterialProperties
{
    const char* name;
    double specific_heat;            // J/(kg K), the same in every phase
    double melting_point;            // K
    double boiling_point;            // K
    double melting_heat;             // J/kg taken while melting, given back while freezing
    double boiling_heat;             // J/kg taken while boiling, given back while condensing
    double liquid_viscosity;         // share of two liquid neighbors' relative velocity removed per tick
    double liquid_cohesion;          // px/s^2 pulling two liquid neighbors together
    double solid_spawn_temperature;  // K
    double liquid_spawn_temperature; // K
    double gas_spawn_temperature;    // K
};

const MaterialProperties& materialProperties(Material material);
const char* phaseName(Phase phase);

// Temperature in K of `material` holding `heat` J/kg. It stays flat at the melting and boiling points while the
// latent heat is being paid.
double temperatureFromHeat(Material material, double heat);
// The heat that gives `temperature` in `phase`
double heatAtTemperature(Material material, Phase phase, double temperature);
// How much of the melting heat is paid: 0 = none (solid), 1 = all of it (fully melted)
double meltedShare(Material material, double heat);
// The phase after the heat changed. A change finishes only once its latent heat is fully paid, so a body sitting on
// a plateau never flickers between phases.
Phase phaseAfterHeatChange(Material material, Phase phase, double heat);
double spawnTemperature(Material material, Phase phase);

// Material and phase in one byte for the GPU (UnifiedBodyVertex::flags), also the index into the shader's color table
inline uint32_t packMatter(Material material, Phase phase)
{
    return static_cast<uint32_t>(material) * PHASE_SLOTS + static_cast<uint32_t>(phase);
}

// Liquids, gases and fused solids feel fluid forces (viscosity, cohesion, gas pressure)
inline bool feelsFluidForces(Phase phase, bool is_fused) { return phase != Phase::Solid || is_fused; }
