// File: Transfer/src/Systems/Physics/FragmentLayout.cpp

#include "Systems/Physics/FragmentLayout.hpp"

// Custom Imports
#include "Constants/Physics/FragmentConstants.hpp"
#include "Constants/Physics/GravBodyLimitConstants.hpp"
#include "DynamoEngine/Constants/GlobalConstants.hpp"
#include "DynamoEngine/Math/DeterministicMath.hpp"

// Standard Library Imports
#include <algorithm>
#include <cmath>

uint32_t survivableFragmentCount(const GravitationalBody& body, uint32_t max_count)
{
    double max_survivable = (OVERLAP_MARGIN * body.radius) / SURVIVING_PARTICLE_RADIUS_FLOOR;
    return std::clamp(static_cast<uint32_t>(max_survivable * max_survivable), 1u, max_count);
}

void layOutAndPopulateFragments(const GravitationalBody& body, uint32_t max_count,
                                std::vector<GravitationalBody>& fragments_out)
{
    uint32_t num_particles = survivableFragmentCount(body, max_count);

    const double body_radius = body.radius;
    const DynamoEngine::Vector2D center = body.position;

    double density_factor = (DynamoEngine::PI * body_radius * body_radius) / num_particles;
    const double fragment_radius = OVERLAP_MARGIN * sqrt(density_factor / DynamoEngine::PI);
    const double particle_mass = body.mass / num_particles;

    for (uint32_t k = 0; k < num_particles; ++k)
    {
        double r_k = body_radius * sqrt((k + 0.5) / num_particles);
        double theta_k = k * GOLDEN_ANGLE;
        DynamoEngine::Vector2D pos_k = center + DynamoEngine::Vector2D{r_k * DynamoEngine::deterministicCos(theta_k),
                                                                       r_k * DynamoEngine::deterministicSin(theta_k)};

        GravitationalBody p;
        p.mass = particle_mass;
        p.inv_mass = 1.0 / particle_mass;
        p.radius = fragment_radius;
        p.position = pos_k;
        p.previous_position = pos_k;
        p.is_fragment = true;
        p.is_accretable = body.is_accretable; // inherit body's accretable flags
        p.is_collidable = body.is_collidable; // inherit body's collision flags.
        // p.isForceState = body.isForceState; // gameplay decision, tbd.
        p.macro_identifier = body.macro_identifier;
        p.is_particle = true;
        p.temperature = body.temperature;
        p.has_thermodynamics = body.has_thermodynamics;

        fragments_out.push_back(p);
    }
}