// File: Transfer/src/Constants/Core/FeatureToggleConstants.hpp

#pragma once

// Switches for whole features, flipped at compile time

constexpr bool VIEW_DEBUG = false;
// Whether the player's ship is in the universe when the game starts
constexpr bool RUN_GAME_WITH_PLAYER_SHIP = true;
// Demo: start with a sun, a moon and a small planet at the moon's L4 point, in planning mode (Scenes/LagrangeDemo)
constexpr bool START_WITH_LAGRANGE_DEMO = false;
// Planning mode's live 30 s integrated paths, each on its own: where the ship goes if the burn is held (magenta; it
// bends around a planet being placed), and where a planet being placed goes (white). The traced lines (I) are separate.
constexpr bool PREVIEW_INTEGRATED_PATH_SHIP = true;
constexpr bool PREVIEW_INTEGRATED_PATH_GRAV_BODY = true;
// Planets, particles and the ship bounce off the WORLD's edges (the star field's extent, red outline) instead of
// leaving the world (WALL_RESTITUTION)
constexpr bool REFLECTIVE_WORLD_WALLS = false;
