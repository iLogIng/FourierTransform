#include <cmath>
#include <iostream>

#include "fourier/constant.hpp"
#include "fourier/dft.hpp"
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

void run_all_tests()
{
    constexpr size_t N = 16;
    constexpr fourier::Real pi = fourier::PI;

    // 单位冲激测试
    {
        fourier::ComplexVector impulse(N, fourier::Complex());
        impulse[0] = fourier::Complex(1.0, 0.0);

        const auto spectrum = fourier::DFT(impulse);
        for (size_t k = 0; k < N; ++k) {
            check(fourier::tests::approx_equal(
                      spectrum[k], fourier::Complex(1, 0)),
                  "DFT impulse spectrum");
        }
    }

    // 已知频率与振幅的余弦波（k0 = 3, 振幅 A = 2.0）
    {
        constexpr size_t k0 = 3;
        constexpr fourier::Real amp = 2.0;
        fourier::ComplexVector wave(N);
        for (size_t n = 0; n < N; ++n) {
            const fourier::Real val = amp * std::cos(2 * pi * k0 * n / N);
            wave[n] = fourier::Complex{val, 0};
        }

        const auto spectrum = fourier::DFT(wave);
        const fourier::Real expected_peak = (N * amp) / 2.0;
        check(fourier::tests::approx_equal(
                  std::abs(spectrum[k0]), expected_peak, 1e-4f),
              "DFT known frequency positive peak");
        check(fourier::tests::approx_equal(
                  std::abs(spectrum[N - k0]), expected_peak, 1e-4f),
              "DFT known frequency negative peak");
        check(std::abs(spectrum[0]) < 1e-4f, "DFT known frequency DC");
    }

    // 随机信号的往返还原（DFT -> IDFT）与能量守恒
    {
        const fourier::ComplexVector signal = fourier::tests::make_random_complex(N);
        fourier::Real time_energy = 0;
        for (size_t n = 0; n < N; ++n) {
            time_energy += std::norm(signal[n]);
        }

        const auto spectrum = fourier::DFT(signal);

        fourier::Real frequency_energy = 0;
        for (const auto& value : spectrum) {
            frequency_energy += std::norm(value);
        }
        check(fourier::tests::approx_equal(
                  time_energy, frequency_energy / N, 1e-3f),
              "DFT Parseval energy");

        const auto restored = fourier::IDFT(spectrum);
        for (size_t n = 0; n < N; ++n) {
            check(fourier::tests::approx_equal(signal[n], restored[n]),
                  "DFT round-trip");
        }
    }
}

} // namespace

int main()
{
    run_all_tests();

    if (g_failures == 0) {
        std::cout << "test_DFT: all passed\n";
    }
    return g_failures == 0 ? 0 : 1;
}
