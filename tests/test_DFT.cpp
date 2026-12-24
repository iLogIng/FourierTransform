#include <cassert>
#include <iostream>

#include "fourier/fourier.hpp"
#include "utils.hpp"

void run_all_tests();

int main()
{
    run_all_tests();
    return 0;
}

void run_all_tests()
{
    constexpr size_t N = 16;
    constexpr fourier::Real pi = fourier::PI;

    // 单位冲激测试
    {
        fourier::ComplexVector impulse(N, fourier::Complex());
        impulse[0] = fourier::Complex(1.0, 0.0);

        auto spec = fourier::DFT(impulse);
        for (size_t k = 0; k < N; ++k) {
            assert(fourier::tests::approx_equal(spec[k], fourier::Complex(1, 0)));
        }

        std::cout << "[PASS] 1. Impulse Test\n";
    }

    // 已知频率与振幅的余弦波（k0 = 3, 振幅 A = 2.0）
    {
        constexpr size_t k0 = 3;
        constexpr fourier::Real amp = 2.0;
        fourier::ComplexVector wave(N);
        for (size_t n = 0; n < N; ++n) {
            fourier::Real val = amp * std::cos(2 * pi * k0 * n / N);
            wave[n] = fourier::Complex{val, 0};
        }

        auto spec = fourier::DFT(wave);
        const fourier::Real expected_peak = (N * amp) / 2.0; // 16.0
        assert(fourier::tests::approx_equal(std::abs(spec[k0]), expected_peak, 1e-4));
        assert(fourier::tests::approx_equal(std::abs(spec[N - k0]), expected_peak, 1e-4));
        assert(std::abs(spec[0]) < 1e-4); // 无直流分量
        std::cout << "[PASS] 2. Known Frequency & Amplitude Test\n";
    }

    // 随机信号的往返还原（DFT -> IDFT）与能量守恒
    {
        fourier::ComplexVector signal = fourier::tests::make_random_complex(N);
        fourier::Real time_energy = 0;
        for (size_t n = 0; n < N; ++n) {
            time_energy += std::norm(signal[n]); // std::norm 返回 |z|^2
        }

        auto spec = fourier::DFT(signal);

        // 验证帕塞瓦尔能量守恒
        fourier::Real freq_energy = 0;
        for (const auto& c : spec) {
            freq_energy += std::norm(c);
        }
        assert(fourier::tests::approx_equal(time_energy, freq_energy / N, 1e-3));

        // 验证 IDFT 无损还原
        auto restored = fourier::IDFT(spec);
        for (size_t n = 0; n < N; ++n) {
            assert(fourier::tests::approx_equal(signal[n], restored[n]));
        }
        std::cout << "[PASS] 3 & 4. Round-trip & Parseval Energy Test\n";
    }
}
