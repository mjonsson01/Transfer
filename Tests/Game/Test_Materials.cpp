// File: Tests/Game/Test_Materials.cpp

// Test Framework Imports
#include <gtest/gtest.h>

// Custom Imports
#include "Systems/Physics/Materials.hpp"

// Standard Library Imports
#include <set>

// --------- TEST HELPERS --------- //

namespace
{
Material materialAt(int index) { return static_cast<Material>(index); }

Phase phaseAt(int index) { return static_cast<Phase>(index); }

// The heat where melting starts (at the melting point, nothing melted yet)
double meltStartHeat(Material material)
{
    return heatAtTemperature(material, Phase::Solid, materialProperties(material).melting_point);
}

// The heat where melting ends (at the melting point, fully melted)
double meltEndHeat(Material material)
{
    return heatAtTemperature(material, Phase::Liquid, materialProperties(material).melting_point);
}

// The heat where boiling ends (at the boiling point, fully boiled)
double boilEndHeat(Material material)
{
    return heatAtTemperature(material, Phase::Gas, materialProperties(material).boiling_point);
}
} // namespace

// --------- TESTS --------- //

TEST(MaterialsTest, TemperatureRoundTripsThroughHeatInEveryPhase)
{
    for (int m = 0; m < MATERIAL_COUNT; ++m)
    {
        for (int p = 0; p < PHASE_COUNT; ++p)
        {
            double temperature = spawnTemperature(materialAt(m), phaseAt(p));
            double heat = heatAtTemperature(materialAt(m), phaseAt(p), temperature);
            EXPECT_NEAR(temperatureFromHeat(materialAt(m), heat), temperature, 1e-9)
                << "material " << m << " phase " << p;
        }
    }
}

TEST(MaterialsTest, PlateausStayAtTheMeltingAndBoilingPoints)
{
    for (int m = 0; m < MATERIAL_COUNT; ++m)
    {
        Material material = materialAt(m);
        const MaterialProperties& properties = materialProperties(material);
        double half_melted = 0.5 * (meltStartHeat(material) + meltEndHeat(material));
        double boil_start = heatAtTemperature(material, Phase::Liquid, properties.boiling_point);
        double half_boiled = 0.5 * (boil_start + boilEndHeat(material));
        EXPECT_DOUBLE_EQ(temperatureFromHeat(material, half_melted), properties.melting_point);
        EXPECT_DOUBLE_EQ(temperatureFromHeat(material, half_boiled), properties.boiling_point);
    }
}

TEST(MaterialsTest, MeltingFinishesOnlyWhenTheMeltingHeatIsFullyPaid)
{
    for (int m = 0; m < MATERIAL_COUNT; ++m)
    {
        Material material = materialAt(m);
        double half_melted = 0.5 * (meltStartHeat(material) + meltEndHeat(material));
        EXPECT_EQ(phaseAfterHeatChange(material, Phase::Solid, half_melted), Phase::Solid);
        EXPECT_EQ(phaseAfterHeatChange(material, Phase::Solid, meltEndHeat(material)), Phase::Liquid);
    }
}

TEST(MaterialsTest, FreezingFinishesOnlyWhenTheMeltingHeatIsFullyGivenBack)
{
    for (int m = 0; m < MATERIAL_COUNT; ++m)
    {
        Material material = materialAt(m);
        double half_melted = 0.5 * (meltStartHeat(material) + meltEndHeat(material));
        EXPECT_EQ(phaseAfterHeatChange(material, Phase::Liquid, half_melted), Phase::Liquid);
        EXPECT_EQ(phaseAfterHeatChange(material, Phase::Liquid, meltStartHeat(material)), Phase::Solid);
    }
}

TEST(MaterialsTest, BoilingAndCondensingFinishOnlyAtTheBandEdges)
{
    for (int m = 0; m < MATERIAL_COUNT; ++m)
    {
        Material material = materialAt(m);
        double boil_start = heatAtTemperature(material, Phase::Liquid, materialProperties(material).boiling_point);
        double half_boiled = 0.5 * (boil_start + boilEndHeat(material));
        EXPECT_EQ(phaseAfterHeatChange(material, Phase::Liquid, half_boiled), Phase::Liquid);
        EXPECT_EQ(phaseAfterHeatChange(material, Phase::Liquid, boilEndHeat(material)), Phase::Gas);
        EXPECT_EQ(phaseAfterHeatChange(material, Phase::Gas, half_boiled), Phase::Gas);
        EXPECT_EQ(phaseAfterHeatChange(material, Phase::Gas, boil_start), Phase::Liquid);
    }
}

TEST(MaterialsTest, MeltedShareGoesFromZeroToOneAcrossTheMeltingPlateau)
{
    for (int m = 0; m < MATERIAL_COUNT; ++m)
    {
        Material material = materialAt(m);
        EXPECT_DOUBLE_EQ(meltedShare(material, 0.0), 0.0);
        EXPECT_DOUBLE_EQ(meltedShare(material, meltStartHeat(material)), 0.0);
        EXPECT_DOUBLE_EQ(meltedShare(material, 0.5 * (meltStartHeat(material) + meltEndHeat(material))), 0.5);
        EXPECT_DOUBLE_EQ(meltedShare(material, meltEndHeat(material)), 1.0);
        EXPECT_DOUBLE_EQ(meltedShare(material, boilEndHeat(material)), 1.0);
    }
}

TEST(MaterialsTest, EverySpawnTemperatureKeepsItsPhase)
{
    for (int m = 0; m < MATERIAL_COUNT; ++m)
    {
        for (int p = 0; p < PHASE_COUNT; ++p)
        {
            double heat = heatAtTemperature(materialAt(m), phaseAt(p), spawnTemperature(materialAt(m), phaseAt(p)));
            EXPECT_EQ(phaseAfterHeatChange(materialAt(m), phaseAt(p), heat), phaseAt(p))
                << "material " << m << " phase " << p;
        }
    }
}

TEST(MaterialsTest, PackMatterGivesEachMaterialAndPhaseItsOwnByte)
{
    std::set<uint32_t> bytes;
    for (int m = 0; m < MATERIAL_COUNT; ++m)
    {
        for (int p = 0; p < PHASE_COUNT; ++p)
        {
            uint32_t matter = packMatter(materialAt(m), phaseAt(p));
            EXPECT_LT(matter, 256u);
            bytes.insert(matter);
        }
    }
    EXPECT_EQ(bytes.size(), static_cast<size_t>(MATERIAL_COUNT * PHASE_COUNT));
}
