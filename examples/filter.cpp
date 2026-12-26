#include "fourier.hpp"

#include "wav/audio/AudioData.hpp"
#include "wav/audio/SampleCodec.hpp"
#include "wav/container/WavParser.hpp"
#include "wav/container/WavWriter.hpp"
#include "wav/io/FileStream.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <vector>

namespace fs = std::filesystem;

namespace
{

constexpr double kDefaultCutoffHz = 1000.0;
constexpr double kFilterOrder = 4.0;

using ChannelBuffers = std::vector<fourier::RealVector>;

ChannelBuffers decode_channels(const wav::AudioDataBuffer& audio)
{
    const auto channels = static_cast<std::size_t>(audio.channels());
    ChannelBuffers result(
        channels, fourier::RealVector(audio.frames(), fourier::Real{0}));

    if (audio.frames() == 0 || channels == 0) {
        return result;
    }

    const std::size_t bytes_per_sample = audio.bytesPerSample();
    const auto* data = audio.data();

    for (std::size_t i = 0; i < audio.frames(); ++i) {
        const auto* frame = data + i * audio.frameSize();
        for (std::size_t ch = 0; ch < channels; ++ch) {
            result[ch][i] = static_cast<fourier::Real>(
                wav::sample_codec::decode(
                    audio.sampleType(),
                    frame + ch * bytes_per_sample));
        }
    }

    return result;
}

fourier::RealVector lowpass(const fourier::RealVector& input,
                            double sample_rate,
                            double cutoff_hz)
{
    if (input.empty()) {
        return {};
    }

    // 多留一倍零填充，减少频域滤波的循环卷积首尾混叠。
    const std::size_t fft_size =
        std::bit_ceil(input.size() * 2);

    fourier::RealVector padded(fft_size, fourier::Real{0});
    std::copy(input.begin(), input.end(), padded.begin());

    fourier::ComplexVector spectrum = fourier::RFFT(padded);

    for (std::size_t k = 0; k < spectrum.size(); ++k) {
        const double frequency =
            static_cast<double>(k) * sample_rate /
            static_cast<double>(fft_size);
        const double ratio = frequency / cutoff_hz;
        const double gain =
            1.0 / std::sqrt(
                1.0 + std::pow(ratio, 2.0 * kFilterOrder));

        spectrum[k] *= static_cast<fourier::Real>(gain);
    }

    fourier::RealVector filtered =
        fourier::IRFFT(spectrum, fft_size);
    filtered.resize(input.size());
    return filtered;
}

wav::AudioDataBuffer encode_channels(
    const wav::AudioFormat& format,
    const ChannelBuffers& channels,
    std::size_t frames)
{
    wav::AudioDataBuffer output(format);
    output.reserve(frames * output.frameSize());

    std::uint8_t encoded[8];
    for (std::size_t i = 0; i < frames; ++i) {
        for (std::size_t ch = 0; ch < channels.size(); ++ch) {
            wav::sample_codec::encode(
                format.sampleType, channels[ch][i], encoded);
            output.append(encoded, output.bytesPerSample());
        }
    }

    return output;
}

void usage(const char* program)
{
    std::cerr << "usage: " << program
              << " <input.wav> [output.wav] [cutoff_hz]\n";
}

} // namespace

int main(int argc, char* argv[])
{
    if (argc < 2 || argc > 4) {
        usage(argv[0]);
        return 1;
    }

    const fs::path input = argv[1];
    const fs::path output =
        (argc >= 3) ? fs::path(argv[2]) : fs::path("filtered.wav");

    try {
        const double cutoff_hz =
            (argc == 4) ? std::stod(argv[3]) : kDefaultCutoffHz;

        wav::FileStream wav_stream(input, wav::OpenMode::Read);
        wav::WavParser parser(wav_stream);
        parser.parse();

        const wav::AudioDataBuffer audio = parser.loadAudio();
        wav_stream.close();

        if (audio.frames() == 0 || audio.channels() == 0) {
            std::cerr << "input contains no audio\n";
            return 1;
        }

        const double nyquist =
            static_cast<double>(audio.sampleRate()) / 2.0;
        if (cutoff_hz <= 0.0 || cutoff_hz >= nyquist) {
            std::cerr << "cutoff must be in (0, " << nyquist
                      << ") Hz\n";
            return 1;
        }

        ChannelBuffers channels = decode_channels(audio);
        for (auto& channel : channels) {
            channel = lowpass(
                channel, audio.sampleRate(), cutoff_hz);
        }

        const wav::AudioDataBuffer filtered =
            encode_channels(audio.format(), channels, audio.frames());

        wav::FileStream output_stream(output, wav::OpenMode::Write);
        wav::WavWriter writer(output_stream);
        writer.write(filtered);
        output_stream.close();
    }
    catch (const std::exception& error) {
        std::cerr << "filter: " << error.what() << '\n';
        return 1;
    }

    return 0;
}
