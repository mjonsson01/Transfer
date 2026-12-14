// File: Transfer/src/Scenes/LagrangeDemo.hpp

#pragma once

// Custom Imports
#include "Systems/Physics/UniverseState.hpp"

// Adds a sun, a moon and a small planet sitting at the moon's L4 Lagrange point, centered where the camera looks at
// start-up. Used when START_WITH_LAGRANGE_DEMO is on (GameSystemConstants.hpp).
void addLagrangeDemo(UniverseState& universe_state);
