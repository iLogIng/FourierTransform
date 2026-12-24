#pragma once

#include <cmath>
#include <random>

#include "fourier/fourier.hpp"

namespace fourier::tests
{

// 浮点数近似相等
inline bool approx_equal(fourier::Complex a, fourier::Complex b, fourier::Real eps = static_cast<fourier::Real>(1e-5)) {
    return std::abs(a - b) <= eps;
}

inline bool approx_equal(fourier::Real a, fourier::Real b, fourier::Real eps = static_cast<fourier::Real>(1e-5)) {
    return std::abs(a - b) <= eps;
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
