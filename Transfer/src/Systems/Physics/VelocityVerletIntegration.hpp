// File: Transfer/src/Systems/Physics/VelocityVerletIntegration.hpp

#pragma once

// Custom Imports
#include "DynamoEngine/Threading/WorkerPool.hpp"
#include "Systems/Physics/UniverseState.hpp"

// Which bodies a step moves. The real tick moves the planets and the ship in one step, then the debris in
// PARTICLE_SUBSTEPS shorter steps (PhysicsSystem::integrateUniversePhysics).
enum class BodyGroup
{
    All,
    PlanetsAndShip,
    Debris,
};
inline bool includesPlanetsAndShip(BodyGroup group) { return group != BodyGroup::Debris; }
inline bool includesDebris(BodyGroup group) { return group != BodyGroup::PlanetsAndShip; }

// Velocity Verlet ("kick, drift, kick"), one step of `time_step` seconds:
//   1. integrateVelocityVerletFirstHalfKick   half kick with the current forces
//   2. integrateVelocityVerletDrift           move (debris contacts are resolved between 1 and 2)
//   3. the forces are recomputed at the new positions (PhysicsSystem::recomputeForces)
//   4. integrateVelocityVerletSecondHalfStep  the other half kick with the new forces
// Step 2 zeroes every net_force, so step 3 must refill it before step 4 reads it.
// The ship always steps a whole tick (its own functions use PHYSICS_TIME_STEP).

// One body: half the velocity change from its net force (saves it as prev_force). Massless and static bodies skip it.
void applyVelocityVerletFirstHalfKick(GravitationalBody& grav_body, double time_step);
// One body: a position step with its velocity. Saves previous_position (where the step started), zeroes net_force.
void applyVelocityVerletDrift(GravitationalBody& grav_body, double time_step);
// One body: the other half of the velocity change, from the net force at the new position. Massless and static bodies
// are left alone.
void applyVelocityVerletSecondHalfStep(GravitationalBody& grav_body, double time_step);

// The same three, for every body in `group`. `workers` splits the debris between threads.
void integrateVelocityVerletFirstHalfKick(UniverseState& universe_state, BodyGroup group, double time_step,
                                          DynamoEngine::WorkerPool& workers);
void integrateVelocityVerletDrift(UniverseState& universe_state, BodyGroup group, double time_step,
                                  DynamoEngine::WorkerPool& workers);
void integrateVelocityVerletSecondHalfStep(UniverseState& universe_state, BodyGroup group, double time_step,
                                           DynamoEngine::WorkerPool& workers);
