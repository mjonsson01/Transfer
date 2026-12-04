// File: Transfer/src/Systems/Physics/Thermodynamics.hpp

#pragma once

// Custom Imports
#include "Systems/Physics/GravitationalBody.hpp"

// Heat: every body is one generic rock-like material (SPECIFIC_HEAT). Only bodies with thermodynamics change
// temperature; every body except bounce bodies bounces softer when molten (and stiff again as vapor).

// Turns `energy` joules into temperature
void addHeat(GravitationalBody& body, double energy);
// The restitution of a contact: each body's own (lower when molten, unless it's a bounce body), averaged
double contactRestitution(const GravitationalBody& a, const GravitationalBody& b);
// Two touching bodies move toward one temperature. Only bodies with thermodynamics change (if both do, energy is
// moved, never made)
void conductHeat(GravitationalBody& a, GravitationalBody& b, double time_step);
// One tick of Newton cooling toward SPACE_TEMPERATURE (bigger bodies keep their heat longer)
void coolTowardSpace(GravitationalBody& body);
