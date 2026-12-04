// File: Transfer/src/Entities/Sound/SoundEffect.h

#pragma once

// SDL3 Imports
#include <SDL3/SDL_audio.h>
#include <SDL3/SDL_stdinc.h>

struct SoundEffect
{
    SDL_AudioSpec spec{};
    Uint8* buffer = nullptr;
    Uint32 length = 0;
};