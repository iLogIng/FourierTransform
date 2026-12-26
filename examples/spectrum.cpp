#include "fourier.hpp"

#include "pnmstream/stream/OpenMode.hpp"
#include "pnmstream/stream/PNMStream.hpp"
#include "pnmstream/stream/PNMDrawer.hpp"

#include "wav/audio/AudioData.hpp"
#include "wav/container/WavParser.hpp"
#include "wav/audio/SampleCodec.hpp"
#include "wav/io/FileStream.hpp"

#include <iostream>
#include <filesystem>

namespace fs = std::filesystem;

using PPMStream = pnmstream::PNMStream<pnmstream::PPMBuffer>;
using PPMDrawer = pnmstream::PNMDrawer<PPMStream::color_type>;

using PGMStream = pnmstream::PNMStream<pnmstream::PGMBuffer>;
using PGMDrawer = pnmstream::PNMDrawer<PGMStream::color_type>;

// ppm
constexpr std::size_t kImageWidth = 1024;
constexpr std::size_t kImageHeight = 512;

constexpr std::size_t kAnalysisSize = 2048;
constexpr int kMarginLeft = 40;
constexpr int kMarginRight = 16;
constexpr int kMarginTop = 16;
constexpr int kMarginBottom = 32;
constexpr double kMinDb = -90.0;

// stft
constexpr std::size_t kWindowSize = 2048;
constexpr std::size_t kFftSize    = 2048;
constexpr std::size_t kHopSize    = 512;

int main(int argc, char *argv[])
{
    fs::path input;
    fs::path output = "output.ppm";

    switch(argc) {
    case 2:
        input = argv[1];
        break;
    case 3:
        input = argv[1];
        output = argv[2];
        break;
    default:
        std::cerr << "usage: " << argv[0] << " <input.wav> [output.ppm]\n";
        return -1;
    };

    PGMStream pnmstrm;
    pnmstrm.open(output.string(),kImageHeight, kImageWidth, 0xFF, PGMStream::color_type{}, pnmstream::OpenMode::Write);
    PGMDrawer drawer(pnmstrm.buffer());

    wav::FileStream wavstrm(input, wav::OpenMode::Read);
    wav::WavParser parser(wavstrm);
    parser.parse();

    wav::AudioDataBuffer aubuf = parser.loadAudio();



    return 0;
}
