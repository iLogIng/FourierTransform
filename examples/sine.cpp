#include <filesystem>

#include "wav/audio/AudioData.hpp"
#include "wav/container/WavWriter.hpp"
#include "wav/io/FileStream.hpp"
#include "wav/audio/Tone.hpp"

namespace fs = std::filesystem;

int main()
{
    const fs::path filename = "test_sine.wav";
    wav::FileStream stream(filename, wav::OpenMode::Write);
    wav::WavWriter writer(stream);

    wav::signal::Tone tone = {
        .frequencyHz = 440.0,
        .amplitude = 0.8,
        .phaseRadians = 0.0
    };
    wav::AudioFormat aufmt;

    auto tone_seq = wav::signal::makeToneSequence(tone, aufmt, 7.0);

    writer.write(tone_seq);
    stream.flush();

    stream.close();
    return 0;
}
