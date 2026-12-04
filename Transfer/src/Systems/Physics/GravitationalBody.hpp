// File: Transfer/src/Entities/Physics/GravitationalBody.h

#pragma once

// Custom Imports
#include "DynamoEngine/Math/Vector2.hpp"
#include "Systems/Physics/Materials.hpp"
#include "Systems/Rendering/GPUTypes.hpp"

// Standard Library Imports
#include <SDL3/SDL_stdinc.h>
#include <cmath>
#include <iostream>
#include <vector>

struct GravitationalBody
{
    // State data members
    DynamoEngine::Vector2D position = {0.0, 0.0};         // Current position vector (measured from upper left)
    DynamoEngine::Vector2D previousPosition = {0.0, 0.0}; // Previous frame position vector (used
                                                          // for alpha frame interpolation)
    DynamoEngine::Vector2D velocity = {0.0, 0.0};         // Current frame net velocity vector
    DynamoEngine::Vector2D netForce = {0.0, 0.0};         // Current frame net force vector
    DynamoEngine::Vector2D prevForce = {0.0, 0.0};        // Net force vector from previous frame
    double mass = 0.0;                                    // Mass of Gravitational Body
    double invMass = 0.0;                                 // Inverse mass of grav body
    double radius = 0.0;                                  // Radius of Gravitational Body (units TBD)
    double heat = 0.0; // J/kg counted from 0 K: temperature and phase follow from it (Materials.hpp)

    // Top-level type flags
    bool isMacro = false;    // Is body with macro-particle and macro-macro gravitational
                             // forces and with macro-particle and macro-macro collisions.
    bool isParticle = false; // Is body with only particle-macro gravitational
                             // interactions and particle-macro collisions.

    // Subtype flags -- only one may be true
    // Need to be implemented and well-defined
    bool isPlanet = false;   // unused
    bool isMoon = false;     // unused
    bool isGravStar = false; // unused
    bool isDust = false;     // unused
    bool isFragment = false; // unused
    bool isGas = false;      // unused

    bool isBounce = false; // Body only bounces, no accretion-type behavior. False makes it
                           // follow the standard thresholds. true makes it always bounce.
    // Attribute enablement flags
    bool isForceStatic = false; // makes the particle not follow any forces, can only have a
                                // fixed initial velocity. Basically as if it has infinite mass.
    bool isShatterable = false; // allows for shattering into particles
    bool isAccretable = false;  // allows body to be absorbed into another
    bool isCollidable = false;  // makes the body a ghost
    bool isMacroGhost = false;  // a ghost to macro bodies and the ship, but still collides with
                                // particles (debris). Physics honors it; nothing sets it right now.
    bool isPreview = false;
    bool visible = true; // particles and macros should be visible by default
                         // but if instantiated specifically for collision
                         // purposes, maybe toggle visibility off
    // Control flag to send to cleanup function
    bool isTransient = false; // for bodies that are bounce artifacts of collisions
    // These three and isFused fill padding the struct already had (the static_assert below)
    Material material = Material::Rock;
    Phase phase = Phase::Solid;
    bool hasThermodynamics = false; // impacts heat it, touching bodies share heat, it cools to space
    Uint32 lifetime = 0;
    bool isMarkedForDeletion = false;
    bool isMarkedForPromotion = false; // particle has grown large enough via accretion to become a macro body
    bool isFused = false; // froze from a liquid: sticks to fused neighbors of its material, and can promote with them

    int macroIdentifier = -1; // Defaults to -1 until manually instantiated with helper call. Particles receive the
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
       << "\nposition = " << b.position << "\nprevPosition = " << b.previousPosition << "\nvelocity = " << b.velocity
       << "\nnetForce = " << b.netForce << "\nprevForce = " << b.prevForce << "\nmass = " << b.mass
       << "\nradius = " << b.radius << "\nheat = " << b.heat
       << "\ntemperature = " << temperatureFromHeat(b.material, b.heat)
       << "\nmaterial = " << materialProperties(b.material).name << "\nphase = " << phaseName(b.phase)
       << "\nhasThermodynamics = " << std::boolalpha << b.hasThermodynamics << "\nisFused = " << std::boolalpha
       << b.isFused

       << "\n --- Type Classification: ---"
       << "\nisMacro = " << std::boolalpha << b.isMacro << "\nisParticle = " << std::boolalpha << b.isParticle

       << "\n --- Subtype Classification: ---"
       << "\nisPlanet = " << std::boolalpha << b.isPlanet << "\nisMoon = " << std::boolalpha << b.isMoon
       << "\nisGravStar = " << std::boolalpha << b.isGravStar << "\nisDust = " << std::boolalpha << b.isDust
       << "\nisFragment = " << std::boolalpha << b.isFragment << "\nisGas = " << std::boolalpha << b.isGas

       << "\n --- Attributes: ---"
       << "\nisForceStatic = " << std::boolalpha << b.isForceStatic << "\nisShatterable = " << std::boolalpha
       << b.isShatterable << "\nisAccretable = " << std::boolalpha << b.isAccretable
       << "\nisCollidable = " << std::boolalpha << b.isCollidable << "\nisMacroGhost = " << std::boolalpha
       << b.isMacroGhost << "\nisBounce = " << std::boolalpha << b.isBounce

       << "\n --- Status: ---"
       << "\nisTransient = " << std::boolalpha << b.isTransient << "\nlifetime = " << b.lifetime
       << "\nisMarkedForDeletion = " << std::boolalpha << b.isMarkedForDeletion

       << "\n}";
    return os;
}
