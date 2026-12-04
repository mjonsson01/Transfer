// File: Transfer/src/Entities/Physics/GravitationalBody.h

#pragma once

// Custom Imports
#include "DynamoEngine/Math/Vector2.hpp"
#include "Systems/Physics/PhysicsConstants.hpp"
#include "Systems/Rendering/GPUTypes.hpp"

// Standard Library Imports
#include <SDL3/SDL_stdinc.h>
#include <iostream>

struct GravitationalBody
{
    // State data members
    DynamoEngine::Vector2D position = {0.0, 0.0};          // Current position vector (measured from upper left)
    DynamoEngine::Vector2D previous_position = {0.0, 0.0}; // Previous frame position vector (used
                                                           // for alpha frame interpolation)
    DynamoEngine::Vector2D velocity = {0.0, 0.0};          // Current frame net velocity vector
    DynamoEngine::Vector2D net_force = {0.0, 0.0};         // Current frame net force vector
    DynamoEngine::Vector2D prev_force = {0.0, 0.0};        // Net force vector from previous frame
    double mass = 0.0;                                     // Mass of Gravitational Body
    double inv_mass = 0.0;                                 // Inverse mass of grav body
    double radius = 0.0;                                   // Radius of Gravitational Body (units TBD)
    double temperature = SPAWN_TEMPERATURE;                // Kelvin (only changes with has_thermodynamics)

    // Top-level type flags
    bool is_macro = false;    // Is body with macro-particle and macro-macro gravitational
                              // forces and with macro-particle and macro-macro collisions.
    bool is_particle = false; // Is body with only particle-macro gravitational
                              // interactions and particle-macro collisions.

    // Subtype flags -- only one may be true
    // Need to be implemented and well-defined
    bool is_planet = false;    // unused
    bool is_moon = false;      // unused
    bool is_grav_star = false; // unused
    bool is_dust = false;      // unused
    bool is_fragment = false;  // unused
    bool is_gas = false;       // unused

    bool is_bounce = false; // Body only bounces, no accretion-type behavior. False makes it
                            // follow the standard thresholds. true makes it always bounce.
    // Attribute enablement flags
    bool is_force_static = false; // makes the particle not follow any forces, can only have a
                                  // fixed initial velocity. Basically as if it has infinite mass.
    bool is_shatterable = false;  // allows for shattering into particles
    bool is_accretable = false;   // allows body to be absorbed into another
    bool is_collidable = false;   // makes the body a ghost
    bool is_macro_ghost = false;  // a ghost to macro bodies and the ship, but still collides with
                                  // particles (debris). Physics honors it; nothing sets it right now.
    bool is_preview = false;
    bool visible = true; // particles and macros should be visible by default
                         // but if instantiated specifically for collision
                         // purposes, maybe toggle visibility off
    // Control flag to send to cleanup function
    bool is_transient = false;       // for bodies that are bounce artifacts of collisions
    bool has_thermodynamics = false; // impacts heat it, touching bodies share heat, it cools toward space
    Uint32 lifetime = 0;
    bool is_marked_for_deletion = false;
    bool is_marked_for_promotion = false; // particle has grown large enough via accretion to become a macro body

    int macro_identifier = -1; // Defaults to -1 until manually instantiated with helper call. Particles receive the
                               // macroID of their parent body
    UnifiedBodyVertex toUnifiedVertex() const;
};
static_assert(sizeof(GravitationalBody) == 144, "GravitationalBody grew: every byte slows the debris pair pass");

// --------- I/O OPERATOR OVERLOAD --------- //
// Print overloader operator to print full information of a given gravitational
// body.
inline std::ostream& operator<<(std::ostream& os, const GravitationalBody& b)
{
    os << "GravitationalBody{"
       << "\n --- State: ---"
       << "\nposition = " << b.position << "\nprevPosition = " << b.previous_position << "\nvelocity = " << b.velocity
       << "\nnetForce = " << b.net_force << "\nprevForce = " << b.prev_force << "\nmass = " << b.mass
       << "\nradius = " << b.radius << "\ntemperature = " << b.temperature << "\nhasThermodynamics = " << std::boolalpha
       << b.has_thermodynamics

       << "\n --- Type Classification: ---"
       << "\nisMacro = " << std::boolalpha << b.is_macro << "\nisParticle = " << std::boolalpha << b.is_particle

       << "\n --- Subtype Classification: ---"
       << "\nisPlanet = " << std::boolalpha << b.is_planet << "\nisMoon = " << std::boolalpha << b.is_moon
       << "\nisGravStar = " << std::boolalpha << b.is_grav_star << "\nisDust = " << std::boolalpha << b.is_dust
       << "\nisFragment = " << std::boolalpha << b.is_fragment << "\nisGas = " << std::boolalpha << b.is_gas

       << "\n --- Attributes: ---"
       << "\nisForceStatic = " << std::boolalpha << b.is_force_static << "\nisShatterable = " << std::boolalpha
       << b.is_shatterable << "\nisAccretable = " << std::boolalpha << b.is_accretable
       << "\nisCollidable = " << std::boolalpha << b.is_collidable << "\nisMacroGhost = " << std::boolalpha
       << b.is_macro_ghost << "\nisBounce = " << std::boolalpha << b.is_bounce

       << "\n --- Status: ---"
       << "\nisTransient = " << std::boolalpha << b.is_transient << "\nlifetime = " << b.lifetime
       << "\nisMarkedForDeletion = " << std::boolalpha << b.is_marked_for_deletion

       << "\n}";
    return os;
}
