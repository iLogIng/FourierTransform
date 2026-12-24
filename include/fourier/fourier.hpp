#pragma once

#include <complex>
#include <span>
#include <vector>
#include <numbers>
#include <cstddef>

#define FT_DEFAULT_REAL_TYPE double

namespace fourier
{

namespace type
{

using Real          = FT_DEFAULT_REAL_TYPE;         // 实数类型
using Complex       = std::complex<Real>;           // 复数类型

using RealVector    = std::vector<Real>;            // 实数列表
using ComplexVector = std::vector<Complex>;         // 复数列表

} // namespace type
using namespace type;

namespace constant
{

inline constexpr Real
    PI = std::numbers::pi_v<Real>;

inline constexpr Real
    TWO_PI = Real{2} * PI;

inline constexpr Real
    HALF_PI = PI / Real{2};

inline constexpr Real
    INV_PI = Real{1} / PI;

inline constexpr Real
    E = std::numbers::e_v<Real>;

inline constexpr Real
    TWO_E = Real{2} * E;

inline constexpr Real
    HALF_E = PI / Real{2};

inline constexpr Real
    INV_E = Real{1} / E;

inline constexpr Real
    INF = std::numeric_limits<Real>::infinity();

} // namespace constant
using namespace constant;

namespace detail
{

template<bool Inverse = false>
inline double phase_angle(size_t num_samples, size_t time_idx, size_t freq_bin) {
    double theta = (TWO_PI * time_idx * freq_bin) / num_samples;
    if constexpr (Inverse) {
        return theta;
    }
    else {
        return -theta;
    }
}

template<bool Inverse = false>
inline Complex twiddle(size_t num_samples, size_t time_idx, size_t freq_bin) {
    double theta = phase_angle<Inverse>(num_samples, time_idx, freq_bin);
    return std::polar(1.0, theta);
}

} // namespace detail

ComplexVector DFT(std::span<const Complex> input);
ComplexVector IDFT(std::span<const Complex> spectrum);

ComplexVector FFT(std::span<const Complex> input);
ComplexVector IFFT(std::span<const Complex> spectrum);

} // namespace fourier
