#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <numbers>
#include <random>
#include <span>

#include "fourier/typedef.hpp"

namespace fourier::tests
{

// 浮点数近似相等：以 1 为下限的相对误差。
inline bool approx_equal(fourier::Complex a,
                         fourier::Complex b,
                         fourier::Real eps = static_cast<fourier::Real>(1e-5)) {
    const fourier::Real scale = std::max(
        fourier::Real{1},
        std::max(std::abs(a), std::abs(b)));
    return std::abs(a - b) <= eps * scale;
}

inline bool approx_equal(fourier::Real a,
                         fourier::Real b,
                         fourier::Real eps = static_cast<fourier::Real>(1e-5)) {
    const fourier::Real scale = std::max(
        fourier::Real{1},
        std::max(std::abs(a), std::abs(b)));
    return std::abs(a - b) <= eps * scale;
}

// 独立于被测 FFT 的双精度 DFT，用作测试参考。
inline fourier::ComplexVector reference_dft(std::span<const fourier::Complex> input) {
    const std::size_t n = input.size();
    fourier::ComplexVector result(n, fourier::Complex(0, 0));

    for (std::size_t k = 0; k < n; ++k) {
        std::complex<double> sum(0.0, 0.0);
        for (std::size_t j = 0; j < n; ++j) {
            const double angle =
                -2.0 * std::numbers::pi_v<double>
                * static_cast<double>(j)
                * static_cast<double>(k)
                / static_cast<double>(n);
            const std::complex<double> twiddle(std::cos(angle), std::sin(angle));
            const fourier::Complex value = input[j];
            sum += std::complex<double>(value.real(), value.imag()) * twiddle;
        }
        result[k] = fourier::Complex(
            static_cast<fourier::Real>(sum.real()),
            static_cast<fourier::Real>(sum.imag()));
    }
    return result;
}

// 生成随机实数序列
inline RealVector make_random_real(size_t num_samples,
                                   Real min_val = static_cast<Real>(-10.0),
                                   Real max_val = static_cast<Real>(10.0),
                                   uint32_t seed = 42) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<Real> dist(min_val, max_val);

    RealVector result(num_samples);
    for (auto& x : result) {
        x = dist(gen);
    }
    return result;
}

// 生成随机复数序列
inline ComplexVector make_random_complex(size_t num_samples,
                                         Real min_val = static_cast<Real>(-10.0),
                                         Real max_val = static_cast<Real>(10.0),
                                         uint32_t seed = 42) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<Real> dist(min_val, max_val);

    ComplexVector result(num_samples);
    for (auto& z : result) {
        z = Complex{dist(gen), dist(gen)};
    }
    return result;
}

} // namespace fourier::tests
