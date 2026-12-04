// File: Transfer/src/Systems/Physics/SpawnSettings.cpp
#include "Systems/Physics/SpawnSettings.hpp"

// Custom Imports
#include "Systems/Physics/GravitationalBody.hpp"

void SpawnSettings::setFlag(SpawnFlag flag, bool on)
{
    switch (flag)
    {
    case SpawnFlag::Static:
        is_force_static = on;
        break;
    case SpawnFlag::Shatterable:
        is_shatterable = on;
        break;
    case SpawnFlag::Accretable:
        is_accretable = on;
        break;
    case SpawnFlag::Bounce:
        is_bounce = on;
        break;
    case SpawnFlag::Ghost:
        is_ghost = on;
        break;
    case SpawnFlag::Thermodynamics:
        has_thermodynamics = on;
        break;
    }
    if (!on)
    {
        return; // switching off never switches anything else
    }

    // The settings this one makes meaningless (the rules are listed in SpawnSettings.hpp)
    switch (flag)
    {
    case SpawnFlag::Static:
    case SpawnFlag::Thermodynamics:
        break;
    case SpawnFlag::Ghost:
        is_bounce = false;
        is_accretable = false;
        is_shatterable = false;
        break;
    case SpawnFlag::Bounce:
        is_ghost = false;
        is_accretable = false;
        is_shatterable = false;
        break;
    case SpawnFlag::Accretable:
    case SpawnFlag::Shatterable:
        is_ghost = false;
        is_bounce = false;
        break;
    }
}

bool SpawnSettings::flag(SpawnFlag flag) const
{
    switch (flag)
    {
    case SpawnFlag::Static:
        return is_force_static;
    case SpawnFlag::Shatterable:
        return is_shatterable;
    case SpawnFlag::Accretable:
        return is_accretable;
    case SpawnFlag::Bounce:
        return is_bounce;
    case SpawnFlag::Ghost:
        return is_ghost;
    case SpawnFlag::Thermodynamics:
        return has_thermodynamics;
    }
    return false;
}

void applySpawnMaterial(const SpawnSettings& settings, GravitationalBody& body)
{
    body.material = settings.material;
    body.phase = settings.phase;
    body.heat =
        heatAtTemperature(settings.material, settings.phase, spawnTemperature(settings.material, settings.phase));
    body.hasThermodynamics = settings.has_thermodynamics;
}
