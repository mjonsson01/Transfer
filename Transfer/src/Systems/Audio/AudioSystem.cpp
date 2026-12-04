// File: Transfer/src/Systems/Audio/AudioSystem.cpp

#include "Systems/Audio/AudioSystem.hpp"

#include "Utilities/SystemPathUtility.hpp"

#include <filesystem>

namespace
{
// Each sound effect's own volume, on top of the sound effects volume, so they all sound about as loud as each other
// (the files differ by up to ~16 dB). Measured as the loudest 100 ms of each file, K-weighted (ITU-R BS.1770, how
// loud it sounds rather than how big the samples are), then matched to the average of the three clicks.
// A sound that isn't listed plays at 1.0. Re-measure when a file changes.
const std::unordered_map<std::string, float> SOUND_EFFECT_VOLUMES = {
    {"ButtonClickMenu", 0.71f},     // -10.0 LUFS: the loudest file
    {"ButtonClickStandard", 1.22f}, // -14.7 LUFS
    {"VisorSwitch", 1.15f},         // -14.2 LUFS
    {"SliderTick", 4.4f},           // -25.8 LUFS: very short, so it sounds quiet
};

float volumeOfSoundEffect(const std::string& name)
{
    auto it = SOUND_EFFECT_VOLUMES.find(name);
    if (it == SOUND_EFFECT_VOLUMES.end())
    {
        return 1.0f;
    }
    return it->second;
}
} // namespace

AudioSystem::AudioSystem()
{
    // Initialize audio system variables if needed
    SDL_InitSubSystem(SDL_INIT_AUDIO);

    m_device = SDL_OpenAudioDevice(SDL_AUDIO_DEVICE_DEFAULT_PLAYBACK, NULL);
    if (!m_device)
    {
        // SDL_Log("Failed to open audio device: %s", SDL_GetError());
    }
    else
    {
        // SDL_Log("Audio device opened successfully.");
    }
    SDL_GetAudioDeviceFormat(m_device, &m_output_spec, nullptr);
    // SDL_Log("Output Frequency: %d", m_output_spec.freq);
    // SDL_Log("Output Channels: %d", m_output_spec.channels);

    loadMusicLibrary(Utilities::getResourcePath("Music"));
    addAllSoundEffectsToLibrary(Utilities::getResourcePath("SoundEffects"));
}

AudioSystem::~AudioSystem() {}

void AudioSystem::cleanUp()
{
    // SDL_Log("Cleaning up Audio System...");
    if (m_device)
        SDL_PauseAudioDevice(m_device);
    if (m_music_stream)
    {
        SDL_DestroyAudioStream(m_music_stream);
    }
    SDL_Delay(10);
    if (m_device)
    {
        SDL_CloseAudioDevice(m_device);
    }

    if (m_wav_buffer)
    {
        SDL_free(m_wav_buffer);
    }
    m_music_stream = nullptr;
    m_device = 0;
    m_wav_buffer = nullptr;
    m_wav_length = 0;
    for (SDL_AudioStream* sfx_stream : m_active_sfx_streams)
    {
        SDL_DestroyAudioStream(sfx_stream);
    }

    m_active_sfx_streams.clear();

    for (auto& [name, sfx] : m_sound_effects)
    {
        if (sfx.buffer)
        {
            SDL_free(sfx.buffer);
            sfx.buffer = nullptr;
        }
    }
    SDL_QuitSubSystem(SDL_INIT_AUDIO);
}

void AudioSystem::processSystemAudioFrame(GameState& game_state, UIState& ui_state)
{
    m_music_enabled = ui_state.getPlayMusic();
    m_sound_effects_enabled = ui_state.getPlaySoundEffects();
    MusicMode requested_music_mode = ui_state.getRequestedMusicMode();
    if (requested_music_mode != m_current_music_mode && m_music_enabled)
    {
        transitionMusicMode(requested_music_mode);
    }

    if (game_state.getIsShuttingDownAudioSystem())
        return;

    if (!m_device)
        return;
    // syncSettings(game_state);
    cleanupFinishedSFX();

    processMusic();
    while (ui_state.hasPendingSoundEffects())
    {
        playSoundEffect(ui_state.popNextSoundEffect());
    }
}
void AudioSystem::cleanupFinishedSFX()
{
    for (auto it = m_active_sfx_streams.begin(); it != m_active_sfx_streams.end();)
    {
        SDL_AudioStream* stream = *it;

        if (SDL_GetAudioStreamAvailable(stream) == 0)
        {
            SDL_DestroyAudioStream(stream);
            it = m_active_sfx_streams.erase(it);
        }
        else
        {
            ++it;
        }
    }
}
void AudioSystem::transitionMusicMode(MusicMode new_mode)
{
    stopCurrentMusic();

    m_current_music_mode = new_mode;

    switch (new_mode)
    {
    case MusicMode::TitleTheme:
        loadAndPlayTrack(m_title_track);
        break;

    case MusicMode::MainShuffle:
        prepareShufflePlaylist();
        playNextShuffleTrack();
        break;

    default:
        break;
    }
}
void AudioSystem::prepareShufflePlaylist()
{
    std::shuffle(m_shuffle_tracks.begin(), m_shuffle_tracks.end(), m_rng);

    m_current_shuffle_index = 0;
}
void AudioSystem::playNextShuffleTrack()
{
    if (m_shuffle_tracks.empty())
        return;

    if (m_current_shuffle_index >= m_shuffle_tracks.size())
    {
        prepareShufflePlaylist();
    }

    loadAndPlayTrack(m_shuffle_tracks[m_current_shuffle_index]);

    m_current_shuffle_index++;
}
void AudioSystem::processMusic()
{

    if (!m_music_enabled)
        return;

    if (!m_music_stream)
        return;

    if (SDL_GetAudioStreamAvailable(m_music_stream) == 0)
    {
        onTrackFinished();
    }
}

void AudioSystem::onTrackFinished()
{
    switch (m_current_music_mode)
    {
    case MusicMode::MainShuffle:
        playNextShuffleTrack();
        break;

    case MusicMode::TitleTheme:
        loadAndPlayTrack(m_title_track);
        break;

    default:
        break;
    }
}
void AudioSystem::loadMusicLibrary(const std::string& folder_path)
{
    if (!std::filesystem::exists(folder_path))
        return;

    for (const auto& entry : std::filesystem::directory_iterator(folder_path))
    {
        if (!entry.is_regular_file())
            continue;

        if (entry.path().extension() != ".wav")
            continue;

        std::string path = entry.path().string();
        std::string stem = entry.path().stem().string();

        if (stem == "TitleTheme")
        {
            m_title_track = path;
        }
        else
        {
            m_shuffle_tracks.push_back(path);
        }
    }
}

void AudioSystem::stopCurrentMusic()
{
    if (m_music_stream)
    {
        SDL_DestroyAudioStream(m_music_stream);
        m_music_stream = nullptr;
    }

    if (m_wav_buffer)
    {
        SDL_free(m_wav_buffer);
        m_wav_buffer = nullptr;
    }

    m_wav_length = 0;
}
void AudioSystem::addAllSoundEffectsToLibrary(const std::string& folder_path)
{
    if (!std::filesystem::exists(folder_path) || !std::filesystem::is_directory(folder_path))
    {
        // SDL_Log("SoundEffects folder not found: %s", folder_path.c_str());
        return;
    }

    for (const auto& entry : std::filesystem::directory_iterator(folder_path))
    {
        if (entry.is_regular_file())
        {
            std::string path = entry.path().string();

            // Only accept .wav files
            if (entry.path().extension() == ".wav")
            {
                SoundEffect sfx;

                SDL_LoadWAV(path.c_str(), &sfx.spec, &sfx.buffer, &sfx.length);

                m_sound_effects[entry.path().stem().string()] = sfx;
                // SDL_Log("added to playlist: %s", path.c_str());
            }
        }
    }
}

void AudioSystem::loadAndPlayTrack(const std::string& path)
{
    stopCurrentMusic();

    if (!SDL_LoadWAV(path.c_str(), &m_wav_spec, &m_wav_buffer, &m_wav_length))
    {
        // SDL_Log("Failed to load music track: %s", path.c_str());
    }

    m_music_stream = SDL_CreateAudioStream(&m_wav_spec, &m_output_spec);

    if (!m_music_stream)
    {
        // SDL_Log("Failed to create music m_music_stream: %s", SDL_GetError());
    }

    if (!SDL_BindAudioStream(m_device, m_music_stream))
    {
        // SDL_Log("Failed to bind music m_music_stream: %s", SDL_GetError());

        SDL_DestroyAudioStream(m_music_stream);
        m_music_stream = nullptr;
    }
    SDL_SetAudioStreamGain(m_music_stream, m_master_volume * m_music_volume);

    if (!SDL_PutAudioStreamData(m_music_stream, m_wav_buffer, m_wav_length))
    {
        // SDL_Log("Failed to queue music data: %s", SDL_GetError());
    }

    SDL_FlushAudioStream(m_music_stream);
}

void AudioSystem::playSoundEffect(const std::string& name)
{
    if (!m_sound_effects_enabled)
        return;

    auto it = m_sound_effects.find(name);

    if (it == m_sound_effects.end())
    {
        // SDL_Log("Sound effect not found: %s", name.c_str());
        return;
    }

    SoundEffect& sfx = it->second;

    SDL_AudioStream* sfx_stream = SDL_CreateAudioStream(&sfx.spec, &m_output_spec);

    if (!sfx_stream)
    {
        // SDL_Log("Failed to create SFX m_music_stream: %s", SDL_GetError());
        return;
    }

    if (!SDL_BindAudioStream(m_device, sfx_stream))
    {
        // SDL_Log("Failed to bind SFX m_music_stream: %s", SDL_GetError());
        SDL_DestroyAudioStream(sfx_stream);
        return;
    }
    SDL_SetAudioStreamGain(sfx_stream, m_master_volume * m_sound_effects_volume * volumeOfSoundEffect(name));

    SDL_PutAudioStreamData(sfx_stream, sfx.buffer, sfx.length);
    SDL_FlushAudioStream(sfx_stream);

    m_active_sfx_streams.push_back(sfx_stream);
}