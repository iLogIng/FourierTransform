#include <iostream>

#include "fourier/fourier.hpp"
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

} // namespace

int main()
{
    constexpr Real tolerance = static_cast<Real>(2e-4);

    // 空输入
    check(RFFT(RealVector{}).empty(), "RFFT empty input");
    check(IRFFT(ComplexVector{}, 0).empty(), "IRFFT empty input");

    // 单位冲激：N/2+1 个频点全为 1，逆变换回到冲激
    {
        constexpr std::size_t N = 16;
        RealVector impulse(N, 0.0);
        impulse[0] = 1.0;

        const ComplexVector spectrum = RFFT(impulse);
        check(spectrum.size() == N / 2 + 1, "RFFT impulse spectrum size");
        for (std::size_t k = 0; k < spectrum.size(); ++k) {
            check(tests::approx_equal(
                      spectrum[k], Complex(1.0, 0.0), tolerance),
                  "RFFT impulse spectrum");
        }

        const RealVector restored = IRFFT(spectrum, N);
        check(restored.size() == N, "IRFFT impulse output size");
        for (std::size_t n = 0; n < N; ++n) {
            const Real expected = (n == 0) ? Real{1.0} : Real{0.0};
            check(tests::approx_equal(restored[n], expected, tolerance),
                  "IRFFT impulse waveform");
        }
    }

    // 与独立双精度 DFT 对比，同时检查 DC 和 Nyquist 为实数
    {
        const std::initializer_list<std::size_t> sizes = {
            1, 2, 8, 16, 64, 256
        };

        for (std::size_t N : sizes) {
            const RealVector x = tests::make_random_real(
                N, static_cast<Real>(-1.0), static_cast<Real>(1.0),
                static_cast<std::uint32_t>(N));

            ComplexVector full(N);
            for (std::size_t i = 0; i < N; ++i) {
                full[i] = Complex(x[i], 0.0);
            }

            const ComplexVector reference = tests::reference_dft(full);
            const ComplexVector spectrum = RFFT(x);

            check(spectrum.size() == N / 2 + 1, "RFFT spectrum size");
            for (std::size_t k = 0; k < spectrum.size(); ++k) {
                check(tests::approx_equal(
                          spectrum[k], reference[k], tolerance),
                      "RFFT matches reference DFT");
            }

            check(std::abs(spectrum[0].imag()) <= tolerance,
                  "RFFT DC is real");
            if (N > 1) {
                check(std::abs(spectrum[N / 2].imag()) <= tolerance,
                      "RFFT Nyquist is real");
            }
        }
    }

    // IRFFT(RFFT(x)) 往返
    {
        const std::initializer_list<std::size_t> sizes = {
            1, 2, 8, 64, 256, 1024
        };

        for (std::size_t N : sizes) {
            const RealVector x = tests::make_random_real(
                N, static_cast<Real>(-1.0), static_cast<Real>(1.0),
                static_cast<std::uint32_t>(N));

            const RealVector restored = IRFFT(RFFT(x), N);
            check(restored.size() == N, "IRFFT round-trip size");
            for (std::size_t n = 0; n < N; ++n) {
                check(tests::approx_equal(
                          restored[n], x[n], tolerance),
                      "IRFFT round-trip sample");
            }
        }
    }

    // DC 和 Nyquist 的虚部在 IRFFT 中按实数处理
    {
        constexpr std::size_t N = 8;
        const RealVector x = tests::make_random_real(
            N, static_cast<Real>(-1.0), static_cast<Real>(1.0), 7);

        ComplexVector spectrum = RFFT(x);
        const RealVector expected = IRFFT(spectrum, N);

        spectrum[0].imag(100.0);
        spectrum[N / 2].imag(-50.0);
        const RealVector restored = IRFFT(spectrum, N);

        for (std::size_t n = 0; n < N; ++n) {
            check(tests::approx_equal(restored[n], expected[n], tolerance),
                  "IRFFT ignores DC/Nyquist imaginary parts");
        }
    }

    // 长度契约
    check(throws_invalid_argument([&] {
              RFFT(RealVector(3));
          }),
          "RFFT rejects non-power-of-two input");

    check(throws_invalid_argument([&] {
              IRFFT(ComplexVector(2), 4);
          }),
          "IRFFT rejects too few spectrum bins");

    check(throws_invalid_argument([&] {
              IRFFT(ComplexVector(4), 4);
          }),
          "IRFFT rejects too many spectrum bins");

    check(throws_invalid_argument([&] {
              IRFFT(ComplexVector(1), 3);
          }),
          "IRFFT rejects non-power-of-two output length");

    check(throws_invalid_argument([&] {
              IRFFT(ComplexVector(1), 0);
          }),
          "IRFFT rejects zero length for non-empty spectrum");

    if (g_failures == 0) {
        std::cout << "test_RFFT: all passed\n";
    }
    return g_failures == 0 ? 0 : 1;
}
