// File: Transfer/src/Constants/Physics/FragmentConstants.hpp

#pragma once

// Standard Library Imports
#include <cstdint>

// Custom Imports
#include "Constants/Physics/GravBodyLimitConstants.hpp"

// Fragment generation constants (density-factor + sunflower-spiral substitution)
constexpr double GOLDEN_ANGLE = 2.399963229728653; // pi * (3 - sqrt(5)), the Vogel/sunflower spiral angle
constexpr double OVERLAP_MARGIN = 0.75;            // fragment radius vs. exact area-match
constexpr double IMPACT_SKEW_GROWTH_FACTOR = 3.0;  // max radius growth multiple far from impact point
constexpr uint32_t DEFAULT_FRAGMENT_COUNT = 800;   // fragments per shattered body, regardless of body size
// A cluster's spawn preview draws up to DEFAULT_FRAGMENT_COUNT particles, so the renderer reserves that much room
static_assert(DEFAULT_FRAGMENT_COUNT <= PREVIEW_BODY_COUNT_CAP,
              "the cluster preview wouldn't fit PREVIEW_BODY_COUNT_CAP");
