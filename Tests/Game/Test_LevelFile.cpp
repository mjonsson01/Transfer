// File: Tests/Game/Test_LevelFile.cpp

// Test Framework Imports
#include <gtest/gtest.h>

// Custom Imports
#include "Constants/Levels/LevelFileConstants.hpp"
#include "Levels/LevelFile.hpp"

// Standard Library Imports
#include <filesystem>
#include <string>

// --------- TEST HELPERS --------- //

// A universe that uses every part of the format, with numbers that have no short decimal form (1/3, 0.1) or are huge
// or tiny, so a save that rounds anything shows up
static UniverseState makeTestUniverse()
{
    UniverseState universe;
    universe.random_seed = 0xFEDCBA9876543210ULL; // above 2^63: must not go through a signed or floating-point number
    universe.tick_count = 123457;
    universe.newest_spawn_id = 2;
    universe.world_min_corner = {-4000.25, -3000.0 / 7.0};
    universe.world_max_corner = {4000.5, 3000.0};
    universe.reflective_walls = true;
    universe.has_collision_box = true;
    universe.collision_box_min_corner = {-100.0, -0.1};
    universe.collision_box_max_corner = {100.0, 1.0e-300};
    universe.has_ship = true;
    universe.ship.placeAt({12.0 / 7.0, -0.3}, {0.1, 1.0 / 3.0}, 2.5, 0.75);

    GravitationalBody planet;
    planet.macro_identifier = 1;
    planet.position = {1.0 / 3.0, -2.5e17};
    planet.velocity = {0.1, -0.2};
    planet.mass = 1.0e8;
    planet.radius = 80.0;
    planet.temperature = 300.0 / 7.0;
    planet.is_macro = true;
    planet.is_collidable = true;
    planet.has_thermodynamics = true;
    planet.visible = true;
    universe.macro_bodies.push_back(planet);

    GravitationalBody ghost = planet;
    ghost.macro_identifier = 2;
    ghost.position = {5.0, 6.0};
    ghost.is_collidable = false;
    ghost.visible = false; // must come back false, though visible is true by default
    universe.macro_bodies.push_back(ghost);

    GravitationalBody particle;
    particle.macro_identifier = 1;
    particle.position = {7.0 / 3.0, 0.7};
    particle.velocity = {-1.0e-5, 33.3};
    particle.mass = 0.1 + 0.2; // 0.30000000000000004
    particle.radius = 0.75;
    particle.temperature = 9999.5;
    particle.is_particle = true;
    particle.is_collidable = true;
    particle.is_fragment = true;
    particle.has_thermodynamics = true; // the last flag: the highest bit
    universe.particles.push_back(particle);

    return universe;
}

// EXPECT_EQ on doubles: exactly equal, not "near". A level must load back bit for bit.
static void expectSameBody(const GravitationalBody& expected, const GravitationalBody& actual)
{
    EXPECT_EQ(expected.macro_identifier, actual.macro_identifier);
    EXPECT_EQ(expected.position.x_val, actual.position.x_val);
    EXPECT_EQ(expected.position.y_val, actual.position.y_val);
    EXPECT_EQ(expected.velocity.x_val, actual.velocity.x_val);
    EXPECT_EQ(expected.velocity.y_val, actual.velocity.y_val);
    EXPECT_EQ(expected.mass, actual.mass);
    EXPECT_EQ(expected.radius, actual.radius);
    EXPECT_EQ(expected.temperature, actual.temperature);
    EXPECT_EQ(expected.is_macro, actual.is_macro);
    EXPECT_EQ(expected.is_particle, actual.is_particle);
    EXPECT_EQ(expected.is_fragment, actual.is_fragment);
    EXPECT_EQ(expected.is_collidable, actual.is_collidable);
    EXPECT_EQ(expected.visible, actual.visible);
    EXPECT_EQ(expected.has_thermodynamics, actual.has_thermodynamics);
    // Worked out on load
    EXPECT_EQ(1.0 / expected.mass, actual.inv_mass);
    EXPECT_EQ(actual.position.x_val, actual.previous_position.x_val);
    EXPECT_EQ(actual.position.y_val, actual.previous_position.y_val);
}

// --------- ROUND TRIP --------- //

TEST(LevelFileTest, SaveThenLoadGivesBackExactlyTheSameUniverse)
{
    UniverseState original = makeTestUniverse();
    std::string text = universeToJsonText(original);

    UniverseState loaded;
    std::string error_message;
    ASSERT_TRUE(universeFromJsonText(text, loaded, error_message)) << error_message;

    EXPECT_EQ(original.random_seed, loaded.random_seed);
    EXPECT_EQ(original.tick_count, loaded.tick_count);
    EXPECT_EQ(original.newest_spawn_id, loaded.newest_spawn_id);
    EXPECT_EQ(original.world_min_corner.y_val, loaded.world_min_corner.y_val);
    EXPECT_EQ(original.reflective_walls, loaded.reflective_walls);
    EXPECT_EQ(original.has_collision_box, loaded.has_collision_box);
    EXPECT_EQ(original.collision_box_max_corner.y_val, loaded.collision_box_max_corner.y_val);

    EXPECT_EQ(original.has_ship, loaded.has_ship);
    EXPECT_EQ(original.ship.position().x_val, loaded.ship.position().x_val);
    EXPECT_EQ(original.ship.velocity().y_val, loaded.ship.velocity().y_val);
    EXPECT_EQ(original.ship.rotation(), loaded.ship.rotation());
    EXPECT_EQ(original.ship.throttle(), loaded.ship.throttle());

    ASSERT_EQ(original.macro_bodies.size(), loaded.macro_bodies.size());
    for (size_t i = 0; i < original.macro_bodies.size(); ++i)
    {
        expectSameBody(original.macro_bodies[i], loaded.macro_bodies[i]);
    }
    ASSERT_EQ(original.particles.size(), loaded.particles.size());
    for (size_t i = 0; i < original.particles.size(); ++i)
    {
        expectSameBody(original.particles[i], loaded.particles[i]);
    }

    // And the catch-all: saving the loaded universe writes the very same text, so nothing saved was lost on the way
    EXPECT_EQ(text, universeToJsonText(loaded));
}

TEST(LevelFileTest, SaveThenLoadThroughAFile)
{
    UniverseState original = makeTestUniverse();
    std::string path = (std::filesystem::temp_directory_path() / "transfer_level_file_test.json").string();
    std::string error_message;
    ASSERT_TRUE(saveUniverseToFile(original, path, error_message)) << error_message;

    UniverseState loaded;
    ASSERT_TRUE(loadUniverseFromFile(path, loaded, error_message)) << error_message;
    EXPECT_EQ(universeToJsonText(original), universeToJsonText(loaded));
    std::filesystem::remove(path);
}

// --------- BAD FILES --------- //

// A failed load must report why and leave the universe it was given untouched
static void expectLoadFails(const std::string& text)
{
    UniverseState universe;
    universe.newest_spawn_id = 77; // a marker: still 77 afterwards = untouched
    std::string error_message;
    EXPECT_FALSE(universeFromJsonText(text, universe, error_message));
    EXPECT_FALSE(error_message.empty());
    EXPECT_EQ(77, universe.newest_spawn_id);
}

TEST(LevelFileTest, BrokenJsonIsRejected) { expectLoadFails("{ \"format_version\": 1, "); }

TEST(LevelFileTest, NewerFormatVersionIsRejected)
{
    std::string text = universeToJsonText(makeTestUniverse());
    std::string current = "\"format_version\": " + std::to_string(LEVEL_FILE_FORMAT_VERSION);
    std::string newer = "\"format_version\": " + std::to_string(LEVEL_FILE_FORMAT_VERSION + 1);
    size_t at = text.find(current);
    ASSERT_NE(std::string::npos, at);
    text.replace(at, current.size(), newer);
    expectLoadFails(text);
}

TEST(LevelFileTest, UnknownFlagIsRejected)
{
    std::string text = universeToJsonText(makeTestUniverse());
    const std::string flag = "\"collidable\"";
    size_t at = text.find(flag);
    ASSERT_NE(std::string::npos, at);
    text.replace(at, flag.size(), "\"colidable\""); // a typo, as a hand-edited file might have
    expectLoadFails(text);
}

TEST(LevelFileTest, MissingFileIsRejected)
{
    UniverseState universe;
    std::string error_message;
    EXPECT_FALSE(loadUniverseFromFile("this/file/does/not/exist.json", universe, error_message));
    EXPECT_FALSE(error_message.empty());
}
