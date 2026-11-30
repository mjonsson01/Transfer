// File: Transfer/src/Systems/Physics/VelocityVerletIntegration.hpp

#pragma once

// Custom Imports
#include "Systems/Physics/UniverseState.hpp"

// Velocity Verlet ("kick, drift, kick"). One physics tick is:
//   1. integrateVelocityVerletFirstHalfKick   half kick with last tick's forces
//   2. integrateVelocityVerletDrift           move every body (debris contacts are resolved between 1 and 2)
//   3. the forces are recomputed at the new positions (PhysicsSystem::recomputeAllForces)
//   4. integrateVelocityVerletSecondHalfStep  the other half kick with the new forces
// Step 2 zeroes every netForce, so step 3 must refill it before step 4 reads it.

// One body: half the velocity change from last tick's net force (saves it as prevForce). Massless and static bodies
// skip it.
void applyVelocityVerletFirstHalfKick(GravitationalBody& grav_body);
// One body: a full position step with its velocity. Saves previousPosition (render interpolation), zeroes netForce.
void applyVelocityVerletDrift(GravitationalBody& grav_body);
// One body, second half: the other half of the velocity change, from the net force at the new position.
// Massless and static bodies are left alone.
void applyVelocityVerletSecondHalfStep(GravitationalBody& grav_body);

// Every particle and macro body (the ship kicks and moves in integrateVelocityVerletDrift)
void integrateVelocityVerletFirstHalfKick(UniverseState& universe_state);
// Every particle, macro body and the ship
void integrateVelocityVerletDrift(UniverseState& universe_state);
// The second half step for every particle, macro body and the ship (after the forces were recomputed)
void integrateVelocityVerletSecondHalfStep(UniverseState& universe_state);
