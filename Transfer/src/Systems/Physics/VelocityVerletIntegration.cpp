// File: Transfer/src/Systems/Physics/VelocityVerletIntegration.cpp

#include "Systems/Physics/VelocityVerletIntegration.hpp"
#include "Utilities/CustomMathUtilities.hpp"

void applyVelocityVerletFirstHalfKick(GravitationalBody& grav_body, double time_step)
{
    grav_body.prevForce = grav_body.netForce;
    bool has_mass = !(firstWithinEpsilonOfSecond(grav_body.mass, 0.0));
    if (has_mass && !grav_body.isForceStatic)
    {
        DynamoEngine::Vector2D acceleration = grav_body.netForce * grav_body.invMass;
        grav_body.velocity += acceleration * (time_step / 2.0);
    }
}

void applyVelocityVerletDrift(GravitationalBody& grav_body, double time_step)
{
    grav_body.previousPosition = grav_body.position;
    grav_body.position += grav_body.velocity * time_step;
    grav_body.netForce = DynamoEngine::Vector2D(0.0, 0.0);
}

void applyVelocityVerletSecondHalfStep(GravitationalBody& grav_body, double time_step)
{
    bool has_mass = !(firstWithinEpsilonOfSecond(grav_body.mass, 0.0));
    if (has_mass && !grav_body.isForceStatic)
    {
        DynamoEngine::Vector2D acceleration = grav_body.netForce * grav_body.invMass;
        grav_body.velocity += acceleration * (time_step / 2.0);
    }
}

void integrateVelocityVerletFirstHalfKick(UniverseState& universe_state, BodyGroup group, double time_step)
{
    if (includesDebris(group))
    {
        for (GravitationalBody& particle : universe_state.particles)
        {
            applyVelocityVerletFirstHalfKick(particle, time_step);
        }
    }
    if (includesPlanetsAndShip(group))
    {
        for (GravitationalBody& macro_body : universe_state.macro_bodies)
        {
            applyVelocityVerletFirstHalfKick(macro_body, time_step);
        }
    }
}

void integrateVelocityVerletDrift(UniverseState& universe_state, BodyGroup group, double time_step)
{
    if (includesDebris(group))
    {
        for (GravitationalBody& particle : universe_state.particles)
        {
            applyVelocityVerletDrift(particle, time_step);
        }
    }
    if (includesPlanetsAndShip(group))
    {
        for (GravitationalBody& macro_body : universe_state.macro_bodies)
        {
            applyVelocityVerletDrift(macro_body, time_step);
        }
        if (universe_state.has_ship)
        {
            universe_state.ship.applyVelocityVerletFirstHalfStep(); // the ship's kick and move together
        }
    }
}

void integrateVelocityVerletSecondHalfStep(UniverseState& universe_state, BodyGroup group, double time_step)
{
    if (includesDebris(group))
    {
        for (GravitationalBody& particle : universe_state.particles)
        {
            applyVelocityVerletSecondHalfStep(particle, time_step);
        }
    }
    if (includesPlanetsAndShip(group))
    {
        for (GravitationalBody& macro_body : universe_state.macro_bodies)
        {
            applyVelocityVerletSecondHalfStep(macro_body, time_step);
        }
        if (universe_state.has_ship)
        {
            universe_state.ship.applyVelocityVerletSecondHalfStep();
        }
    }
}
