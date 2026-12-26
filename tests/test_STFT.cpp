#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <stdexcept>

#include "fourier/constant.hpp"
#include "fourier/stft_spectrum.hpp"
#include "fourier/stft.hpp"
#include "utils.hpp"

using namespace fourier;

namespace
{

int g_failures = 0;

void check(bool condition, const char* message)
{
    if (!condition) {
        std::cerr << "FAIL: " << message << '\n';
        ++g_failures;
    }
}

template<typename Fn>
bool throws_invalid_argument(Fn&& fn)
{
    try {
        fn();
    } catch (const std::invalid_argument&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

RealVector make_hann(std::size_t size)
{
    RealVector window(size);
    for (std::size_t n = 0; n < size; ++n) {
        window[n] = Real{0.5} * (
            Real{1.0} -
            std::cos(TWO_PI * static_cast<Real>(n) /
                     static_cast<Real>(size)));
    }
    return window;
}

RealVector make_hamming(std::size_t size)
{
    RealVector window(size);
    for (std::size_t n = 0; n < size; ++n) {
        window[n] = Real{0.54} - Real{0.46} *
            std::cos(TWO_PI * static_cast<Real>(n) /
                     static_cast<Real>(size));
    }
    return window;
}

void check_metadata(const STFTSpectrum& spectrum,
                    std::size_t frame_size,
                    std::size_t fft_size,
                    std::size_t hop_size,
                    std::size_t frame_count)
{
    const std::size_t bin_count = fft_size / 2 + 1;

    check(spectrum.frameSize() == frame_size, "STFT frame size metadata");
    check(spectrum.fftSize() == fft_size, "STFT FFT size metadata");
    check(spectrum.hopSize() == hop_size, "STFT hop size metadata");
    check(spectrum.frameCount() == frame_count, "STFT frame count");
    check(spectrum.binCount() == bin_count, "STFT bin count");
    check(spectrum.spectrogram().size() == frame_count * bin_count,
          "STFT data size");
}

void check_frame_against_reference(const STFTSpectrum& spectrum,
                                   const RealVector& input,
                                   const RealVector& window,
                                   std::size_t frame_index,
                                   Real eps)
{
    const std::size_t fft_size = spectrum.fftSize();
    const std::size_t hop_size = spectrum.hopSize();
    const std::size_t start = frame_index * hop_size;

    ComplexVector full(fft_size);
    for (std::size_t n = 0; n < window.size(); ++n) {
        full[n] = Complex(input[start + n] * window[n], 0.0);
    }

    const ComplexVector reference = tests::reference_dft(full);
    const auto frame = spectrum.frame(frame_index);

    check(frame.size() == spectrum.binCount(), "STFT frame span size");
    for (std::size_t k = 0; k < frame.size(); ++k) {
        check(tests::approx_equal(frame[k], reference[k], eps),
              "STFT frame matches reference DFT");
        check(frame[k] == spectrum(frame_index, k),
              "STFT frame access");
    }
}

} // namespace

int main()
{
    constexpr Real reference_tolerance = static_cast<Real>(2e-4);
    constexpr Real roundtrip_tolerance = static_cast<Real>(1e-3);

    // 空输入和不足一帧的输入
    {
        const RealVector window = make_hann(8);

        const STFTSpectrum empty = STFT(RealVector{}, window, 4);
        check(empty.frameCount() == 0, "STFT empty input frame count");
        check(empty.size() == 0, "STFT empty input data");

        const RealVector short_input(7, Real{1.0});
        const STFTSpectrum short_spectrum = STFT(short_input, window, 4);
        check(short_spectrum.frameCount() == 0,
              "STFT short input frame count");
        check(short_spectrum.size() == 0, "STFT short input data");
    }

    // 逐帧与独立的双精度 DFT 对比，覆盖默认 fft_size 和零填充 FFT
    {
        struct Config
        {
            std::size_t frame_size;
            std::size_t fft_size;
            std::size_t hop_size;
            bool use_default_fft_size;
        };

        const Config configs[] = {
            {8, 8, 4, false},
            {8, 16, 4, false},
            {16, 32, 8, false},
            {64, 64, 16, false},
            {8, 8, 4, true}
        };

        for (const Config& config : configs) {
            const std::size_t frame_count = 6;
            const std::size_t input_size =
                config.frame_size + (frame_count - 1) * config.hop_size;

            const RealVector input = tests::make_random_real(
                input_size,
                static_cast<Real>(-1.0),
                static_cast<Real>(1.0),
                static_cast<std::uint32_t>(
                    config.frame_size * 100u + config.fft_size));
            const RealVector window = make_hann(config.frame_size);

            const STFTSpectrum spectrum =
                config.use_default_fft_size
                    ? STFT(input, window, config.hop_size)
                    : STFT(input, window, config.hop_size, config.fft_size);

            check_metadata(
                spectrum,
                config.frame_size,
                config.fft_size,
                config.hop_size,
                frame_count);

            for (std::size_t m = 0; m < frame_count; ++m) {
                check_frame_against_reference(
                    spectrum, input, window, m, reference_tolerance);
            }
        }
    }

    // 单频正弦信号的峰应落在对应频点，且 Hann 窗下的峰幅度为 N/4
    {
        constexpr std::size_t fft_size = 64;
        constexpr std::size_t frame_size = 64;
        constexpr std::size_t hop_size = 16;
        constexpr std::size_t target_bin = 5;
        constexpr std::size_t frame_count = 5;
        const std::size_t input_size =
            frame_size + (frame_count - 1) * hop_size;

        RealVector input(input_size);
        for (std::size_t n = 0; n < input_size; ++n) {
            input[n] = std::cos(
                TWO_PI * static_cast<Real>(target_bin) *
                static_cast<Real>(n) / static_cast<Real>(fft_size));
        }

        const RealVector window = make_hann(frame_size);
        const STFTSpectrum spectrum =
            STFT(input, window, hop_size, fft_size);

        check(spectrum.frameCount() == frame_count,
              "STFT sine frame count");

        for (std::size_t m = 0; m < spectrum.frameCount(); ++m) {
            std::size_t peak_bin = 0;
            Real peak_magnitude = std::abs(spectrum(m, 0));
            for (std::size_t k = 1; k < spectrum.binCount(); ++k) {
                const Real magnitude = std::abs(spectrum(m, k));
                if (magnitude > peak_magnitude) {
                    peak_magnitude = magnitude;
                    peak_bin = k;
                }
            }

            check(peak_bin == target_bin, "STFT sine peak bin");
            check(tests::approx_equal(
                      peak_magnitude,
                      static_cast<Real>(fft_size) / Real{4.0},
                      reference_tolerance),
                  "STFT sine peak magnitude");
        }
    }

    // 矩形窗、补零 FFT 的往返还原
    {
        constexpr std::size_t frame_size = 16;
        constexpr std::size_t fft_size = 32;
        constexpr std::size_t hop_size = 8;
        constexpr std::size_t frame_count = 5;
        const std::size_t input_size =
            frame_size + (frame_count - 1) * hop_size;

        const RealVector input = tests::make_random_real(
            input_size,
            static_cast<Real>(-1.0),
            static_cast<Real>(1.0),
            101);
        const RealVector window(frame_size, Real{1.0});
        const STFTSpectrum spectrum =
            STFT(input, window, hop_size, fft_size);

        const RealVector restored = ISTFT(spectrum, window, input_size);
        check(restored.size() == input_size, "ISTFT rectangular output size");
        for (std::size_t n = 0; n < input_size; ++n) {
            check(tests::approx_equal(restored[n], input[n],
                                      roundtrip_tolerance),
                  "ISTFT rectangular round-trip");
        }

        const RealVector full = ISTFT(spectrum, window);
        check(full.size() == input_size, "ISTFT default output size");

        const std::size_t trimmed_size = input_size - 4;
        const RealVector trimmed =
            ISTFT(spectrum, window, trimmed_size);
        check(trimmed.size() == trimmed_size, "ISTFT trimmed output size");
        for (std::size_t n = 0; n < trimmed_size; ++n) {
            check(tests::approx_equal(trimmed[n], input[n],
                                      roundtrip_tolerance),
                  "ISTFT trimmed samples");
        }
    }

    // Hamming 窗、重叠相加归一化的往返还原
    {
        constexpr std::size_t frame_size = 64;
        constexpr std::size_t fft_size = 128;
        constexpr std::size_t hop_size = 16;
        constexpr std::size_t frame_count = 5;
        const std::size_t input_size =
            frame_size + (frame_count - 1) * hop_size;

        const RealVector input = tests::make_random_real(
            input_size,
            static_cast<Real>(-1.0),
            static_cast<Real>(1.0),
            202);
        const RealVector window = make_hamming(frame_size);
        const STFTSpectrum spectrum =
            STFT(input, window, hop_size, fft_size);

        const RealVector restored = ISTFT(spectrum, window, input_size);
        check(restored.size() == input_size, "ISTFT Hamming output size");
        for (std::size_t n = 0; n < input_size; ++n) {
            check(tests::approx_equal(restored[n], input[n],
                                      roundtrip_tolerance),
                  "ISTFT Hamming round-trip");
        }
    }

    // 参数检查和空频谱
    {
        const RealVector input(32, Real{1.0});
        const RealVector window = make_hann(8);

        check(throws_invalid_argument([&] {
                  STFT(input, window, 0, 8);
              }),
              "STFT rejects zero hop size");

        check(throws_invalid_argument([&] {
                  STFT(input, window, 4, 12);
              }),
              "STFT rejects non-power-of-two FFT size");

        check(throws_invalid_argument([&] {
                  STFT(input, window, 4, 4);
              }),
              "STFT rejects FFT size smaller than window");

        const STFTSpectrum spectrum = STFT(input, window, 4, 8);
        check(throws_invalid_argument([&] {
                  ISTFT(spectrum, RealVector(7, Real{1.0}), 0);
              }),
              "ISTFT rejects window size mismatch");

        const STFTSpectrum empty;
        check(ISTFT(empty, window).empty(),
              "ISTFT empty spectrum returns empty");
    }

    if (g_failures == 0) {
        std::cout << "test_STFT: all passed\n";
    }
    return g_failures == 0 ? 0 : 1;
}
