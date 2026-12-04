// File: Transfer/src/Enties/Physics/GravitationalBodyPair.hpp

#pragma once

#include "Systems/Physics/GravitationalBody.hpp"

struct GravitationalBodyPair
{
    GravitationalBody* heavier_body;
    GravitationalBody* lighter_body;
    double ratio; // heavy/light (>= 1)
    bool equal;
};