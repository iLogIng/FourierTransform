#pragma once

#include <limits>
#include <numbers>

#include "typedef.hpp"

namespace fourier
{

namespace constant
{

template<typename T>
inline constexpr T
    kPI = std::numbers::pi_v<T>;

inline constexpr Real
    PI = kPI<Real>;

inline constexpr Real
    TWO_PI = Real{2} * PI;

inline constexpr Real
    HALF_PI = PI / Real{2};

inline constexpr Real
    INV_PI = Real{1} / PI;

template<typename T>
inline constexpr T
    kE = std::numbers::e_v<T>;

inline constexpr Real
    E = kE<Real>;

inline constexpr Real
    TWO_E = Real{2} * E;

inline constexpr Real
    HALF_E = E / Real{2};

inline constexpr Real
    INV_E = Real{1} / E;

template<typename T>
inline constexpr T
    kINF = std::numeric_limits<T>::infinity();

inline constexpr Real
    INF = kINF<Real>;

inline constexpr size_t
    BYTE_WIDTH = std::numeric_limits<unsigned char>::digits;

template<std::floating_point T>
constexpr T EPSILON = std::numeric_limits<T>::epsilon();

} // namespace constant
using namespace constant;

} // namespace fourier
