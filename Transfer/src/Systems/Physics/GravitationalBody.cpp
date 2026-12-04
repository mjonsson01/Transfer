#include "Systems/Physics/GravitationalBody.hpp"

UnifiedBodyVertex GravitationalBody::toUnifiedVertex() const
{
    UnifiedBodyVertex v;
    v.x = static_cast<float>(position.x_val);
    v.y = static_cast<float>(position.y_val);
    v.prev_x = static_cast<float>(previous_position.x_val);
    v.prev_y = static_cast<float>(previous_position.y_val);
    v.radius = static_cast<float>(radius);

    // Symmetric Log Mass logic
    float log_mag = static_cast<float>(std::log10(std::max(1.0, std::abs(mass))));
    v.log_mass = (mass < 0) ? -log_mag : log_mag;

    v.temperature = static_cast<float>(temperature);
    v.charge = 0.0f; // Placeholder

    // Pack flags
    uint32_t f = 0;
    if (visible)
        f |= (1 << 0);
    if (is_macro)
        f |= (1 << 1);
    if (is_particle)
        f |= (1 << 2);
    if (is_macro_ghost)
        f |= (1 << 3);
    if (is_accretable)
        f |= (1 << 4);
    if (is_collidable)
        f |= (1 << 5);
    if (is_shatterable)
        f |= (1 << 6);
    if (is_bounce)
        f |= (1 << 7);
    if (is_dust)
        f |= (1 << 8);
    if (is_force_static)
        f |= (1 << 9);
    if (is_gas)
        f |= (1 << 10);
    if (is_fragment)
        f |= (1 << 11);
    if (is_grav_star)
        f |= (1 << 12);
    if (is_planet)
        f |= (1 << 13);
    if (is_moon)
        f |= (1 << 14);
    if (is_preview)
        f |= (1 << 15);

    v.flags = f;

    v.seed = static_cast<uint32_t>(macro_identifier != -1 ? macro_identifier : 0);
    return v;
}