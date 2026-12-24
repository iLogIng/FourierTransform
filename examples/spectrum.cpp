#include "pnmstream.hpp"

#include "fourier/fourier.hpp"

#include "wav/audio/AudioData.hpp"
#include "wav/container/WavParser.hpp"
#include "wav/io/FileStream.hpp"

#include <iostream>
#include <filesystem>

namespace fs = std::filesystem;

using PPMStream = pnmstream::PNMStream<pnmstream::PPMBuffer>;
using PPMDrawer = pnmstream::PNMDrawer<PPMStream::color_type>;

constexpr std::size_t kAnalysisSize = 2048;
constexpr std::size_t kImageWidth = 1024;
constexpr std::size_t kImageHeight = 512;
constexpr int kMarginLeft = 40;
constexpr int kMarginRight = 16;
constexpr int kMarginTop = 16;
constexpr int kMarginBottom = 32;
constexpr double kMinDb = -90.0;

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

    PPMStream pnmstrm;
    PPMDrawer drawer(pnmstrm.buffer());

    wav::FileStream wavstrm(input, wav::OpenMode::Read);
    wav::WavParser parser(wavstrm);
    parser.parse();

    wav::AudioDataBuffer aubuf = parser.loadAudio();



    return 0;
}
