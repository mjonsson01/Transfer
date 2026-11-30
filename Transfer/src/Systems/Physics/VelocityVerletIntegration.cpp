// File: Transfer/src/Systems/Physics/VelocityVerletIntegration.cpp

#include "Systems/Physics/VelocityVerletIntegration.hpp"
#include "Utilities/CustomMathUtilities.hpp"

void integrateVelocityVerletFirstHalfKick(UniverseState& universe_state)
{
    for (GravitationalBody& particle : universe_state.particles)
    {
        applyVelocityVerletFirstHalfKick(particle);
    }
    for (GravitationalBody& macro_body : universe_state.macro_bodies)
    {
        applyVelocityVerletFirstHalfKick(macro_body);
    }
}

void integrateVelocityVerletDrift(UniverseState& universe_state)
{
    for (GravitationalBody& particle : universe_state.particles)
    {
        applyVelocityVerletDrift(particle);
    }
    for (GravitationalBody& macro_body : universe_state.macro_bodies)
    {
        applyVelocityVerletDrift(macro_body);
    }
    if (universe_state.has_ship)
    {
        universe_state.ship.applyVelocityVerletFirstHalfStep(); // the ship's kick and move together
    }
}

void applyVelocityVerletFirstHalfKick(GravitationalBody& grav_body)
{
    grav_body.prevForce = grav_body.netForce;
    bool has_mass = !(firstWithinEpsilonOfSecond(grav_body.mass, 0.0));
    if (has_mass && !grav_body.isForceStatic)
    {
        DynamoEngine::Vector2D acceleration = grav_body.netForce * grav_body.invMass;
        grav_body.velocity += acceleration * (PHYSICS_TIME_STEP / 2);
    }
}

void applyVelocityVerletDrift(GravitationalBody& grav_body)
{
    grav_body.previousPosition = grav_body.position;
    grav_body.position += grav_body.velocity * PHYSICS_TIME_STEP;
    grav_body.netForce = DynamoEngine::Vector2D(0.0, 0.0);
}

void applyVelocityVerletSecondHalfStep(GravitationalBody& grav_body)
{
    bool has_mass = !(firstWithinEpsilonOfSecond(grav_body.mass, 0.0));

    if (!has_mass || grav_body.isForceStatic)
    {
        return;
    }
    else
    {
        DynamoEngine::Vector2D acceleration = grav_body.netForce * grav_body.invMass;
        grav_body.velocity += acceleration * (PHYSICS_TIME_STEP / 2.0); // Other half of full integrated step
    }
}

void integrateVelocityVerletSecondHalfStep(UniverseState& universe_state)
{
    std::vector<GravitationalBody>& particles = universe_state.particles;
    std::vector<GravitationalBody>& macro_bodies = universe_state.macro_bodies;

    for (auto& particle : particles)
    {
        applyVelocityVerletSecondHalfStep(particle);
    }
    for (auto& macro_body : macro_bodies)
    {
        applyVelocityVerletSecondHalfStep(macro_body);
    }
    if (universe_state.has_ship)
    {
        universe_state.ship.applyVelocityVerletSecondHalfStep();
    }
}
