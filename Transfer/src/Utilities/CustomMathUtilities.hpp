// File: Transfer/src/Utilities/CustomMathUtilities.hpp

// Custom Imports
#include "DynamoEngine/Constants/GlobalConstants.hpp"

#pragma once

// (randomDouble lived here until 2026-11-27: a time-seeded generator made every shatter different on every run.
// Physics randomness is now hashed from the universe's seed: DynamoEngine/Math/DeterministicRandom.hpp.)

static bool firstWithinEpsilonOfSecond(double value_to_check, double value_to_compare_to)
{
    return ((value_to_check <= value_to_compare_to + DynamoEngine::EPSILON) &&
            (value_to_check >= value_to_compare_to - DynamoEngine::EPSILON));
}