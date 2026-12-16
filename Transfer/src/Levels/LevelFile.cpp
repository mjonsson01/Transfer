// File: Transfer/src/Levels/LevelFile.cpp

#include "Levels/LevelFile.hpp"

// Custom Imports
#include "Constants/Levels/LevelFileConstants.hpp"
#include "Constants/Physics/GravBodyLimitConstants.hpp"

// Third-party Imports
#include <SDL3/SDL_iostream.h>
#include <SDL3/SDL_stdinc.h>
#include <nlohmann/json.hpp>

// Standard Library Imports
#include <cstdint>
#include <iterator>
#include <stdexcept>

// One JSON value (object, array, number, ...). "ordered": keys stay in the order written (plain json sorts them).
using Json = nlohmann::ordered_json;

// --------- BODY FLAGS --------- //

// Every saved flag of a body and its name in the file. Planets list the names of their true flags; particles pack them
// into one number, bit i = BODY_FLAGS[i]. So the ORDER is part of the format: only ever add flags at the end.
// Not saved: is_preview and the is_marked_for_... flags (they never outlive a tick).
struct BodyFlag
{
    const char* name;
    // A pointer to a member: names a field of GravitationalBody; body.*member is that field of one body
    bool GravitationalBody::* member;
};
static constexpr BodyFlag BODY_FLAGS[] = {
    {"macro", &GravitationalBody::is_macro},
    {"particle", &GravitationalBody::is_particle},
    {"planet", &GravitationalBody::is_planet},
    {"moon", &GravitationalBody::is_moon},
    {"grav_star", &GravitationalBody::is_grav_star},
    {"dust", &GravitationalBody::is_dust},
    {"fragment", &GravitationalBody::is_fragment},
    {"gas", &GravitationalBody::is_gas},
    {"bounce", &GravitationalBody::is_bounce},
    {"force_static", &GravitationalBody::is_force_static},
    {"shatterable", &GravitationalBody::is_shatterable},
    {"accretable", &GravitationalBody::is_accretable},
    {"collidable", &GravitationalBody::is_collidable},
    {"macro_ghost", &GravitationalBody::is_macro_ghost},
    {"visible", &GravitationalBody::visible},
    {"transient", &GravitationalBody::is_transient},
    {"thermodynamics", &GravitationalBody::has_thermodynamics},
};
static constexpr int BODY_FLAG_COUNT = static_cast<int>(std::size(BODY_FLAGS));
static_assert(BODY_FLAG_COUNT <= 32, "a particle's flags are packed into 32 bits");

// One particle row's columns, in order (also written into the file)
static const char* const PARTICLE_COLUMNS[] = {"x", "y", "velocity_x", "velocity_y", "mass", "radius", "temperature",
                                               "flags", "id"};
static constexpr int PARTICLE_COLUMN_COUNT = static_cast<int>(std::size(PARTICLE_COLUMNS));

// --------- WRITING --------- //

static Json vectorToJson(const DynamoEngine::Vector2D& vector)
{
    // [x, y]
    return Json::array({vector.x_val, vector.y_val});
}

static Json macroBodyToJson(const GravitationalBody& body)
{
    Json flag_names = Json::array();
    for (const BodyFlag& flag : BODY_FLAGS)
    {
        if (body.*flag.member)
        {
            flag_names.push_back(flag.name);
        }
    }

    Json body_json;
    body_json["id"] = body.macro_identifier;
    body_json["position"] = vectorToJson(body.position);
    body_json["velocity"] = vectorToJson(body.velocity);
    body_json["mass"] = body.mass;
    body_json["radius"] = body.radius;
    body_json["temperature"] = body.temperature;
    body_json["flags"] = flag_names;
    return body_json;
}

static Json particleToJsonRow(const GravitationalBody& particle)
{
    uint32_t flag_bits = 0;
    for (int i = 0; i < BODY_FLAG_COUNT; ++i)
    {
        if (particle.*BODY_FLAGS[i].member)
        {
            flag_bits |= (1u << i);
        }
    }

    // Same order as PARTICLE_COLUMNS
    return Json::array({particle.position.x_val, particle.position.y_val, particle.velocity.x_val,
                        particle.velocity.y_val, particle.mass, particle.radius, particle.temperature, flag_bits,
                        particle.macro_identifier});
}

static Json shipToJson(const UniverseState& universe)
{
    // Written even without a ship, so "present" can simply be switched on in the file
    Json ship_json;
    ship_json["present"] = universe.has_ship;
    ship_json["top_left_position"] = vectorToJson(universe.ship.position());
    ship_json["velocity"] = vectorToJson(universe.ship.velocity());
    ship_json["rotation"] = universe.ship.rotation();
    ship_json["throttle"] = universe.ship.throttle();
    return ship_json;
}

static Json worldToJson(const UniverseState& universe)
{
    Json world_json;
    world_json["min_corner"] = vectorToJson(universe.world_min_corner);
    world_json["max_corner"] = vectorToJson(universe.world_max_corner);
    world_json["reflective_walls"] = universe.reflective_walls;
    world_json["has_collision_box"] = universe.has_collision_box;
    world_json["collision_box_min_corner"] = vectorToJson(universe.collision_box_min_corner);
    world_json["collision_box_max_corner"] = vectorToJson(universe.collision_box_max_corner);
    return world_json;
}

std::string universeToJsonText(const UniverseState& universe)
{
    Json universe_json;
    universe_json["random_seed"] = universe.random_seed;
    universe_json["tick_count"] = universe.tick_count;
    universe_json["newest_spawn_id"] = universe.newest_spawn_id;
    universe_json["world"] = worldToJson(universe);
    universe_json["ship"] = shipToJson(universe);

    Json macro_bodies_json = Json::array();
    for (const GravitationalBody& body : universe.macro_bodies)
    {
        macro_bodies_json.push_back(macroBodyToJson(body));
    }
    universe_json["macro_bodies"] = macro_bodies_json;

    universe_json["particle_columns"] = PARTICLE_COLUMNS;
    Json particles_json = Json::array();
    for (const GravitationalBody& particle : universe.particles)
    {
        particles_json.push_back(particleToJsonRow(particle));
    }
    universe_json["particles"] = particles_json;

    Json file_json;
    file_json["format_version"] = LEVEL_FILE_FORMAT_VERSION;
    file_json["universe"] = universe_json;

    // Indented by 2. Doubles get just enough digits to read back bit for bit.
    return file_json.dump(2);
}

// --------- READING --------- //
// A bad file throws: nlohmann for broken JSON, a missing key (.at) or a wrong type (.get), these functions for values
// that make no sense. universeFromJsonText catches it all.

static DynamoEngine::Vector2D vectorFromJson(const Json& vector_json)
{
    if (vector_json.size() != 2)
    {
        throw std::runtime_error("a position or velocity must be [x, y]");
    }
    return {vector_json.at(0).get<double>(), vector_json.at(1).get<double>()};
}

// The fields worked out from the saved ones
static void finishLoadedBody(GravitationalBody& body)
{
    if (body.mass == 0.0)
    {
        throw std::runtime_error("a body has mass 0");
    }
    if (body.radius <= 0.0)
    {
        throw std::runtime_error("a body has a radius of 0 or less");
    }
    body.inv_mass = 1.0 / body.mass;
    body.previous_position = body.position; // not moving yet this tick
}

static GravitationalBody macroBodyFromJson(const Json& body_json)
{
    GravitationalBody body;
    body.macro_identifier = body_json.at("id").get<int>();
    body.position = vectorFromJson(body_json.at("position"));
    body.velocity = vectorFromJson(body_json.at("velocity"));
    body.mass = body_json.at("mass").get<double>();
    body.radius = body_json.at("radius").get<double>();
    body.temperature = body_json.at("temperature").get<double>();

    // Every flag is false unless the file lists it (visible is true by default, so it must be cleared too)
    for (const BodyFlag& flag : BODY_FLAGS)
    {
        body.*flag.member = false;
    }
    for (const Json& name_json : body_json.at("flags"))
    {
        std::string name = name_json.get<std::string>();
        bool found = false;
        for (const BodyFlag& flag : BODY_FLAGS)
        {
            if (name == flag.name)
            {
                body.*flag.member = true;
                found = true;
                break;
            }
        }
        if (!found)
        {
            throw std::runtime_error("unknown body flag \"" + name + "\"");
        }
    }

    finishLoadedBody(body);
    return body;
}

static GravitationalBody particleFromJsonRow(const Json& row)
{
    if (row.size() != PARTICLE_COLUMN_COUNT)
    {
        throw std::runtime_error("a particle row must have " + std::to_string(PARTICLE_COLUMN_COUNT) + " values");
    }

    // Same order as PARTICLE_COLUMNS
    GravitationalBody particle;
    particle.position = {row.at(0).get<double>(), row.at(1).get<double>()};
    particle.velocity = {row.at(2).get<double>(), row.at(3).get<double>()};
    particle.mass = row.at(4).get<double>();
    particle.radius = row.at(5).get<double>();
    particle.temperature = row.at(6).get<double>();
    uint32_t flag_bits = row.at(7).get<uint32_t>();
    particle.macro_identifier = row.at(8).get<int>();

    if ((flag_bits >> BODY_FLAG_COUNT) != 0)
    {
        throw std::runtime_error("a particle has a flag bit this version doesn't know");
    }
    for (int i = 0; i < BODY_FLAG_COUNT; ++i)
    {
        particle.*BODY_FLAGS[i].member = (flag_bits & (1u << i)) != 0;
    }

    finishLoadedBody(particle);
    return particle;
}

static void shipFromJson(const Json& ship_json, UniverseState& universe)
{
    universe.has_ship = ship_json.at("present").get<bool>();
    universe.ship.placeAt(vectorFromJson(ship_json.at("top_left_position")),
                          vectorFromJson(ship_json.at("velocity")), ship_json.at("rotation").get<double>(),
                          ship_json.at("throttle").get<double>());
}

static void worldFromJson(const Json& world_json, UniverseState& universe)
{
    universe.world_min_corner = vectorFromJson(world_json.at("min_corner"));
    universe.world_max_corner = vectorFromJson(world_json.at("max_corner"));
    universe.reflective_walls = world_json.at("reflective_walls").get<bool>();
    universe.has_collision_box = world_json.at("has_collision_box").get<bool>();
    universe.collision_box_min_corner = vectorFromJson(world_json.at("collision_box_min_corner"));
    universe.collision_box_max_corner = vectorFromJson(world_json.at("collision_box_max_corner"));
}

static UniverseState universeFromJson(const Json& file_json)
{
    int format_version = file_json.at("format_version").get<int>();
    if (format_version > LEVEL_FILE_FORMAT_VERSION)
    {
        throw std::runtime_error("the file is format version " + std::to_string(format_version) +
                                 ", made by a newer version of Transfer");
    }
    if (format_version < 1)
    {
        throw std::runtime_error("format version " + std::to_string(format_version) + " doesn't exist");
    }

    const Json& universe_json = file_json.at("universe");
    UniverseState universe;
    universe.random_seed = universe_json.at("random_seed").get<uint64_t>();
    universe.tick_count = universe_json.at("tick_count").get<uint64_t>();
    universe.newest_spawn_id = universe_json.at("newest_spawn_id").get<int>();
    worldFromJson(universe_json.at("world"), universe);
    shipFromJson(universe_json.at("ship"), universe);

    const Json& macro_bodies_json = universe_json.at("macro_bodies");
    if (macro_bodies_json.size() > MACRO_BODY_COUNT_CAP)
    {
        throw std::runtime_error("more than " + std::to_string(MACRO_BODY_COUNT_CAP) + " planets");
    }
    for (const Json& body_json : macro_bodies_json)
    {
        universe.macro_bodies.push_back(macroBodyFromJson(body_json));
    }

    const Json& particles_json = universe_json.at("particles");
    if (particles_json.size() > PARTICLE_COUNT_CAP)
    {
        throw std::runtime_error("more than " + std::to_string(PARTICLE_COUNT_CAP) + " particles");
    }
    universe.particles.reserve(particles_json.size());
    for (const Json& row : particles_json)
    {
        universe.particles.push_back(particleFromJsonRow(row));
    }

    return universe;
}

bool universeFromJsonText(const std::string& json_text, UniverseState& universe, std::string& error_message)
{
    // nlohmann's exceptions are std::exceptions too, so this one catch covers everything
    try
    {
        Json file_json = Json::parse(json_text);
        universe = universeFromJson(file_json);
        return true;
    }
    catch (const std::exception& error)
    {
        error_message = error.what();
        return false;
    }
}

// --------- FILES --------- //

bool saveUniverseToFile(const UniverseState& universe, const std::string& file_path, std::string& error_message)
{
    std::string text = universeToJsonText(universe);
    // SDL's file functions take UTF-8 paths on every platform (std::ofstream wouldn't on Windows)
    if (!SDL_SaveFile(file_path.c_str(), text.data(), text.size()))
    {
        error_message = "couldn't write " + file_path + ": " + SDL_GetError();
        return false;
    }
    return true;
}

bool loadUniverseFromFile(const std::string& file_path, UniverseState& universe, std::string& error_message)
{
    size_t byte_count = 0;
    void* file_data = SDL_LoadFile(file_path.c_str(), &byte_count);
    if (file_data == nullptr)
    {
        error_message = "couldn't read " + file_path + ": " + SDL_GetError();
        return false;
    }
    std::string text(static_cast<const char*>(file_data), byte_count);
    SDL_free(file_data); // SDL_LoadFile's memory must go back through SDL

    if (!universeFromJsonText(text, universe, error_message))
    {
        error_message = file_path + ": " + error_message;
        return false;
    }
    return true;
}
