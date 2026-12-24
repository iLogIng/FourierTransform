#include <filesystem>
#include "wav/audio/AudioData.hpp"
#include "wav/container/WavWriter.hpp"
#include "wav/io/FileStream.hpp"

namespace fs = std::filesystem;

int main()
{
    const fs::path filename = "test_sine.wav";
    wav::FileStream stream(filename, wav::OpenMode::Write);
    wav::WavWriter writer(stream);
    wav::AudioDataBuffer audata(wav::SampleType::S16, 1, 44'100);

    audata.push_byte(0xFF);


    return 0;
}
