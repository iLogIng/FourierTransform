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

// 当前 Real 默认是 float，容差按 float 设定。
bool close(Complex a, Complex b, double rel = 1e-4, double abs_tol = 1e-4)
{
    const double diff = static_cast<double>(std::abs(a - b));
    const double scale = std::max(
        1.0,
        std::max(static_cast<double>(std::abs(a)),
                 static_cast<double>(std::abs(b))));
    return diff <= abs_tol + rel * scale;
}

void check_vectors(const ComplexVector& got,
                   const ComplexVector& expected,
                   const char* message)
{
    check(got.size() == expected.size(), message);
    if (got.size() != expected.size()) {
        return;
    }

    for (std::size_t i = 0; i < got.size(); ++i) {
        if (!close(got[i], expected[i])) {
            check(false, message);
            return;
        }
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
    // 空输入
    check(FFT(ComplexVector{}).empty(), "FFT empty input");
    check(IFFT(ComplexVector{}).empty(), "IFFT empty input");

    // N = 1
    {
        const ComplexVector x{Complex(1.5, -2.0)};
        const ComplexVector spectrum = FFT(x);
        check(spectrum.size() == 1 && close(spectrum[0], x[0]),
              "FFT N=1");

        const ComplexVector restored = IFFT(spectrum);
        check(restored.size() == 1 && close(restored[0], x[0]),
              "IFFT N=1");
    }

    // 单位冲激：频谱全为 1
    {
        constexpr std::size_t N = 16;
        ComplexVector impulse(N, Complex(0.0, 0.0));
        impulse[0] = Complex(1.0, 0.0);

        const ComplexVector spectrum = FFT(impulse);
        check(spectrum.size() == N, "FFT impulse size");
        for (std::size_t k = 0; k < N; ++k) {
            check(close(spectrum[k], Complex(1.0, 0.0)),
                  "FFT impulse spectrum");
        }
    }

    // 全 1 频谱的逆变换为冲激
    {
        constexpr std::size_t N = 16;
        const ComplexVector all_ones(N, Complex(1.0, 0.0));
        const ComplexVector restored = IFFT(all_ones);

        check(restored.size() == N, "IFFT impulse size");
        check(close(restored[0], Complex(1.0, 0.0)),
              "IFFT impulse sample 0");
        for (std::size_t n = 1; n < N; ++n) {
            check(close(restored[n], Complex(0.0, 0.0)),
                  "IFFT impulse zero tail");
        }
    }

    // 直流信号：只有 DC 频点非零
    {
        constexpr std::size_t N = 8;
        ComplexVector x(N, Complex(1.0, 0.0));
        const ComplexVector spectrum = FFT(x);

        check(close(spectrum[0], Complex(static_cast<Real>(N), 0.0)),
              "FFT DC bin");

        for (std::size_t k = 1; k < N; ++k) {
            check(close(spectrum[k], Complex(0.0, 0.0)),
                  "FFT non-DC bin");
        }
    }

    // 复指数频率方向
    {
        constexpr std::size_t N = 64;
        constexpr std::size_t k0 = 7;
        ComplexVector x(N);

        for (std::size_t n = 0; n < N; ++n) {
            const double angle =
                2.0 * std::numbers::pi_v<double>
                * static_cast<double>(k0)
                * static_cast<double>(n)
                / static_cast<double>(N);

            x[n] = Complex(static_cast<Real>(std::cos(angle)),
                           static_cast<Real>(std::sin(angle)));
        }

        const ComplexVector spectrum = FFT(x);
        check(close(spectrum[k0],
                    Complex(static_cast<Real>(N), 0.0)),
              "FFT complex exponential peak");
        check(close(spectrum[(N - k0) % N], Complex(0.0, 0.0)),
              "FFT conjugated bin is empty");
    }

    // 余弦信号：对称双峰
    {
        constexpr std::size_t N = 64;
        constexpr std::size_t k0 = 5;
        constexpr double amplitude = 2.0;
        ComplexVector x(N);

        for (std::size_t n = 0; n < N; ++n) {
            const double angle =
                2.0 * std::numbers::pi_v<double>
                * static_cast<double>(k0)
                * static_cast<double>(n)
                / static_cast<double>(N);

            x[n] = Complex(
                static_cast<Real>(amplitude * std::cos(angle)), 0.0);
        }

        const ComplexVector spectrum = FFT(x);
        const Real expected = static_cast<Real>(N * amplitude / 2.0);

        check(close(spectrum[k0], Complex(expected, 0.0)),
              "FFT cosine positive peak");
        check(close(spectrum[N - k0], Complex(expected, 0.0)),
              "FFT cosine negative peak");
        check(close(spectrum[0], Complex(0.0, 0.0)),
              "FFT cosine DC");
    }

    // 与朴素 DFT 对比
    {
        const std::initializer_list<std::size_t> sizes = {
            1, 2, 8, 16, 64, 256
        };

        for (std::size_t N : sizes) {
            const ComplexVector x = tests::make_random_complex(
                N, static_cast<Real>(-1.0), static_cast<Real>(1.0),
                static_cast<std::uint32_t>(N));

            const ComplexVector reference = tests::reference_dft(x);
            const ComplexVector spectrum = FFT(x);
            check_vectors(spectrum, reference, "FFT matches reference DFT");
        }
    }

    // FFT -> IFFT 往返
    {
        const std::initializer_list<std::size_t> sizes = {
            1, 2, 8, 64, 256, 1024
        };

        for (std::size_t N : sizes) {
            const ComplexVector x = tests::make_random_complex(
                N, static_cast<Real>(-1.0), static_cast<Real>(1.0),
                static_cast<std::uint32_t>(N));

            const ComplexVector restored = IFFT(FFT(x));
            check_vectors(restored, x, "IFFT(FFT(x)) round trip");
        }
    }

    // Parseval 能量关系
    {
        constexpr std::size_t N = 64;
        const ComplexVector x = tests::make_random_complex(
            N, static_cast<Real>(-1.0), static_cast<Real>(1.0), 99);
        const ComplexVector spectrum = FFT(x);

        double time_energy = 0.0;
        double frequency_energy = 0.0;

        for (std::size_t n = 0; n < N; ++n) {
            time_energy += std::norm(x[n]);
            frequency_energy += std::norm(spectrum[n]);
        }

        const double expected_frequency_energy =
            time_energy * static_cast<double>(N);

        check(std::fabs(frequency_energy - expected_frequency_energy)
                  <= 1e-4 * std::max(1.0, expected_frequency_energy),
              "FFT Parseval energy");
    }

    // 非 2 的幂长度
    check(throws_invalid_argument([&] {
              FFT(ComplexVector(3));
          }),
          "FFT rejects non-power-of-two");

    check(throws_invalid_argument([&] {
              IFFT(ComplexVector(3));
          }),
          "IFFT rejects non-power-of-two");

    if (g_failures == 0) {
        std::cout << "test_FFT: all passed\n";
    }
    return g_failures == 0 ? 0 : 1;
}
