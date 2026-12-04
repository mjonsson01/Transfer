// File: Transfer/src/Systems/Physics/VelocityVerletIntegration.cpp

#include "Systems/Physics/VelocityVerletIntegration.hpp"
#include "Utilities/CustomMathUtilities.hpp"

void applyVelocityVerletFirstHalfKick(GravitationalBody& grav_body, double time_step)
{
    grav_body.prev_force = grav_body.net_force;
    bool has_mass = !(firstWithinEpsilonOfSecond(grav_body.mass, 0.0));
    if (has_mass && !grav_body.is_force_static)
    {
        DynamoEngine::Vector2D acceleration = grav_body.net_force * grav_body.inv_mass;
        grav_body.velocity += acceleration * (time_step / 2.0);
    }
}

void applyVelocityVerletDrift(GravitationalBody& grav_body, double time_step)
{
    grav_body.previous_position = grav_body.position;
    grav_body.position += grav_body.velocity * time_step;
    grav_body.net_force = DynamoEngine::Vector2D(0.0, 0.0);
}

void applyVelocityVerletSecondHalfStep(GravitationalBody& grav_body, double time_step)
{
    bool has_mass = !(firstWithinEpsilonOfSecond(grav_body.mass, 0.0));
    if (has_mass && !grav_body.is_force_static)
    {
        DynamoEngine::Vector2D acceleration = grav_body.net_force * grav_body.inv_mass;
        grav_body.velocity += acceleration * (time_step / 2.0);
    }
}

void integrateVelocityVerletFirstHalfKick(UniverseState& universe_state, BodyGroup group, double time_step,
                                          DynamoEngine::WorkerPool& workers)
{
    if (includesDebris(group))
    {
        std::vector<GravitationalBody>& particles = universe_state.particles;
        // Each particle only changes itself, so the particles can be split between threads in any way
        auto kick_particles = [&](size_t begin, size_t end)
        {
            for (size_t i = begin; i < end; ++i)
            {
                applyVelocityVerletFirstHalfKick(particles[i], time_step);
            }
        };
        workers.runInChunks(particles.size(), kick_particles);
    }
    if (includesPlanetsAndShip(group))
    {
        for (GravitationalBody& macro_body : universe_state.macro_bodies)
        {
            applyVelocityVerletFirstHalfKick(macro_body, time_step);
        }
    }
}

void integrateVelocityVerletDrift(UniverseState& universe_state, BodyGroup group, double time_step,
                                  DynamoEngine::WorkerPool& workers)
{
    if (includesDebris(group))
    {
        std::vector<GravitationalBody>& particles = universe_state.particles;
        auto move_particles = [&](size_t begin, size_t end)
        {
            for (size_t i = begin; i < end; ++i)
            {
                applyVelocityVerletDrift(particles[i], time_step);
            }
        };
        workers.runInChunks(particles.size(), move_particles);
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

void integrateVelocityVerletSecondHalfStep(UniverseState& universe_state, BodyGroup group, double time_step,
                                           DynamoEngine::WorkerPool& workers)
{
    if (includesDebris(group))
    {
        std::vector<GravitationalBody>& particles = universe_state.particles;
        auto kick_particles = [&](size_t begin, size_t end)
        {
            for (size_t i = begin; i < end; ++i)
            {
                applyVelocityVerletSecondHalfStep(particles[i], time_step);
            }
        };
        workers.runInChunks(particles.size(), kick_particles);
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
