// File: Transfer/src/Systems/Audio/AudioSystem.hpp

#pragma once

// SDL3 Imports

// Custom Imports
#include "Core/GameState.hpp"
#include "Core/UIState.hpp"
#include "Systems/Audio/MusicModeEnum.hpp"
#include "Systems/Audio/SoundEffect.hpp"

// Standard Library Imports
#include <random>
#include <string>
#include <unordered_map>
#include <vector>
class AudioSystem
{
  public:
    // Constructor and Destructor
    AudioSystem();
    ~AudioSystem();

  public:
    // Main method to process audio each frame
    void processSystemAudioFrame(GameState& game_state, UIState& ui_state);

    void loadAndPlayTrack(const std::string& path);
    void addAllSoundEffectsToLibrary(const std::string& folder_path);
    void loadMusicLibrary(const std::string& folder_path);
    void onTrackFinished();
    void playSoundEffect(const std::string& name);
    void transitionMusicMode(MusicMode new_mode);
    void stopCurrentMusic();
    void prepareShufflePlaylist();
    void playNextShuffleTrack();
    void cleanupFinishedSFX();

    // Clean up helper
    void cleanUp();

  private:
    std::mt19937 m_rng{std::random_device{}()};
    void processMusic();
    bool m_music_enabled = false;                     // Will get populated by var in game state
    bool m_sound_effects_enabled = false;             // Will get populated by var in game state
    MusicMode m_current_music_mode = MusicMode::NONE; // owned by audio system
    SDL_AudioSpec m_wav_spec = {};
    SDL_AudioSpec m_output_spec = {};
    Uint8* m_wav_buffer = nullptr;
    Uint32 m_wav_length = 0;
    SDL_AudioStream* m_music_stream = nullptr;
    SDL_AudioDeviceID m_device = 0;
    std::vector<std::string> m_shuffle_tracks;
    std::string m_title_track;
    float m_master_volume = 1.0f;
    float m_music_volume = 1.0f;
    float m_sound_effects_volume = 0.03125f;
    size_t m_current_shuffle_index = 0;
    std::vector<SDL_AudioStream*> m_active_sfx_streams;
    std::unordered_map<std::string, SoundEffect> m_sound_effects;
};