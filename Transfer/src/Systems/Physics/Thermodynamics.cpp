// File: Transfer/src/Systems/Physics/Thermodynamics.cpp
#include "Systems/Physics/Thermodynamics.hpp"

// Custom Imports
#include "Constants/Physics/CollisionConstants.hpp"
#include "Constants/Physics/HeatConstants.hpp"
#include "Constants/Physics/PhysicsTimingConstants.hpp"
#include "Utilities/CustomMathUtilities.hpp"

// Standard Library Imports
#include <algorithm>
#include <cmath>

namespace
{
static_assert(VAPOR_START_TEMPERATURE >= MELT_END_TEMPERATURE, "a body must be fully molten before it vaporizes");

double restitutionOf(const GravitationalBody& body)
{
    if (body.is_bounce)
    {
        return ELASTIC_RESTITUTION; // bounce bodies never soften
    }
    // 0 below the start temperature, 1 from the end temperature
    double melted = std::clamp(
        (body.temperature - MELT_START_TEMPERATURE) / (MELT_END_TEMPERATURE - MELT_START_TEMPERATURE), 0.0, 1.0);
    double vaporized = std::clamp(
        (body.temperature - VAPOR_START_TEMPERATURE) / (VAPOR_END_TEMPERATURE - VAPOR_START_TEMPERATURE), 0.0, 1.0);
    double softness = melted - vaporized; // 0 = stiff (solid or vapor), 1 = fully molten
    return ELASTIC_RESTITUTION - softness * (ELASTIC_RESTITUTION - MOLTEN_RESTITUTION);
}
} // namespace

void addHeat(GravitationalBody& body, double energy)
{
    if (!body.has_thermodynamics || firstWithinEpsilonOfSecond(body.mass, 0.0))
    {
        return;
    }
    body.temperature += energy / (std::abs(body.mass) * SPECIFIC_HEAT);
}

double contactRestitution(const GravitationalBody& a, const GravitationalBody& b)
{
    return 0.5 * (restitutionOf(a) + restitutionOf(b));
}

void conductHeat(GravitationalBody& a, GravitationalBody& b, double time_step)
{
    if ((!a.has_thermodynamics && !b.has_thermodynamics) || a.is_marked_for_deletion || b.is_marked_for_deletion)
    {
        return;
    }
    double m_a = std::abs(a.mass);
    double m_b = std::abs(b.mass);
    if (firstWithinEpsilonOfSecond(m_a + m_b, 0.0))
    {
        return;
    }
    // The gap closes by `share`; the lighter body's temperature moves more, so the energy adds up.
    // A body without thermodynamics keeps its temperature: it heats or cools what touches it, like a stove.
    double share = CONDUCTION_SHARE_PER_TICK * time_step * INV_PHYSICS_TIME_STEP;
    double change = share * (b.temperature - a.temperature);
    if (a.has_thermodynamics)
    {
        a.temperature += change * m_b / (m_a + m_b);
    }
    if (b.has_thermodynamics)
    {
        b.temperature -= change * m_a / (m_a + m_b);
    }
}

void coolTowardSpace(GravitationalBody& body)
{
    if (!body.has_thermodynamics || body.radius <= 0.0)
    {
        return;
    }
    double share = std::min(1.0, PHYSICS_TIME_STEP / (COOLING_SECONDS_PER_RADIUS * body.radius));
    body.temperature += (SPACE_TEMPERATURE - body.temperature) * share;
}
