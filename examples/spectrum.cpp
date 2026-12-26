#include "fourier.hpp"

#include "pnmstream/stream/OpenMode.hpp"
#include "pnmstream/stream/PNMStream.hpp"
#include "pnmstream/stream/PNMDrawer.hpp"

#include "wav/audio/AudioData.hpp"
#include "wav/audio/SampleCodec.hpp"
#include "wav/container/WavParser.hpp"
#include "wav/io/FileStream.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <numeric>

namespace fs = std::filesystem;

using PGMStream = pnmstream::PNMStream<pnmstream::PGMBuffer>;
using PGMDrawer = pnmstream::PNMDrawer<PGMStream::color_type>;

namespace
{

constexpr std::size_t kImageWidth = 1024;
constexpr std::size_t kImageHeight = 512;

constexpr std::size_t kWindowSize = 2048;
constexpr std::size_t kFftSize = 2048;
constexpr std::size_t kHopSize = 512;

constexpr double kMinDb = -90.0;

fourier::RealVector decode_mono(const wav::AudioDataBuffer& audio)
{
    if (audio.frames() == 0 || audio.channels() == 0) {
        return {};
    }

    const std::size_t channels = audio.channels();
    const std::size_t bytes_per_sample = audio.bytesPerSample();
    const auto* data = audio.data();

    fourier::RealVector samples(audio.frames(), 0.0);

    for (std::size_t i = 0; i < audio.frames(); ++i) {
        const auto* frame = data + i * audio.frameSize();
        double sum = 0.0;
        for (std::size_t ch = 0; ch < channels; ++ch) {
            sum += wav::sample_codec::decode(
                audio.sampleType(), frame + ch * bytes_per_sample);
        }
        samples[i] = static_cast<fourier::Real>(sum / channels);
    }

    return samples;
}

std::uint8_t to_gray(double amplitude,
                     double window_sum,
                     std::size_t bin,
                     std::size_t bin_count)
{
    if (window_sum <= 0.0) {
        return 0;
    }

    if (bin != 0 && bin + 1 != bin_count) {
        amplitude *= 2.0;
    }
    amplitude /= window_sum;

    const double db = 20.0 * std::log10(std::max(amplitude, 1e-12));
    const double intensity = std::clamp(
        (db - kMinDb) / (0.0 - kMinDb), 0.0, 1.0);

    return static_cast<std::uint8_t>(intensity * 255.0);
}

} // namespace

int main(int argc, char* argv[])
{
    fs::path input;
    fs::path output = "output.pgm";

    switch (argc) {
    case 2:
        input = argv[1];
        break;
    case 3:
        input = argv[1];
        output = argv[2];
        break;
    default:
        std::cerr << "usage: " << argv[0] << " <input.wav> [output.pgm]\n";
        return 1;
    }

    wav::FileStream wav_stream(input, wav::OpenMode::Read);
    wav::WavParser parser(wav_stream);
    parser.parse();

    const wav::AudioDataBuffer audio = parser.loadAudio();
    const fourier::RealVector samples = decode_mono(audio);

    if (samples.size() < kWindowSize) {
        std::cerr << "input is shorter than one STFT window\n";
        return 1;
    }

    const fourier::RealVector window = fourier::window::Hann(kWindowSize);
    const fourier::STFTSpectrum spectrum =
        fourier::STFT(samples, window, kHopSize, kFftSize);

    const double window_sum =
        std::accumulate(window.begin(), window.end(), 0.0);

    PGMStream pgm;
    pgm.open(output.string(),
             kImageWidth,
             kImageHeight,
             0xFF,
             PGMStream::color_type{},
             pnmstream::OpenMode::Write);
    PGMDrawer drawer(pgm.buffer());

    for (std::size_t y = 0; y < kImageHeight; ++y) {
        const std::size_t bin =
            (kImageHeight - 1 - y) *
            (spectrum.binCount() - 1) / (kImageHeight - 1);

        for (std::size_t x = 0; x < kImageWidth; ++x) {
            const std::size_t frame =
                x * (spectrum.frameCount() - 1) / (kImageWidth - 1);

            const double amplitude = std::abs(spectrum(frame, bin));
            const auto gray = to_gray(
                amplitude, window_sum, bin, spectrum.binCount());

            drawer.draw_point(
                {static_cast<int>(x), static_cast<int>(y)},
                PGMStream::color_type{gray});
        }
    }

    pgm.close();
    return 0;
}
