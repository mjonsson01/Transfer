// File: Transfer/src/Systems/Physics/MaterialPhysics.hpp

#pragma once

// Custom Imports
#include "Systems/Physics/GravitationalBody.hpp"

// Heat, phases and fluid forces (the PhysicsSystem methods updateHeatAndPhases and promoteFusedSolids are defined in
// MaterialPhysics.cpp too)

// Adds `energy` joules to a body with thermodynamics
void addHeat(GravitationalBody& body, double energy);
// A contact with a liquid or gas in it (solid on solid keeps ELASTIC_RESTITUTION)
bool isFluidContact(const GravitationalBody& a, const GravitationalBody& b);
// The true restitution of a fluid contact (gas wins over liquid)
double fluidRestitution(const GravitationalBody& a, const GravitationalBody& b);
// Liquid with liquid, gas with gas, and fused with fused of one material
bool feelFluidForces(const GravitationalBody& a, const GravitationalBody& b);
// Viscosity, then cohesion (liquids, fused) or pressure (gases): full strength while touching, fading to nothing at
// FLUID_REACH times the touching distance
void applyFluidForces(GravitationalBody& a, GravitationalBody& b, double time_step);
// Two touching bodies with thermodynamics move toward one temperature (energy is moved, never made)
void conductHeat(GravitationalBody& a, GravitationalBody& b, double time_step);
