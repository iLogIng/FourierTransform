#pragma once

#include <concepts>
#include <cstddef>
#include <type_traits>
#include <complex>
#include <vector>
#include <span>

#ifndef FT_DEFAULT_REAL_TYPE
    #define FT_DEFAULT_REAL_TYPE float
#endif
static_assert(std::is_floating_point_v<FT_DEFAULT_REAL_TYPE>,
        "MACRO 'FT_DEFAULT_REAL_TYPE' must be a floating-point type");

namespace fourier
{

namespace type
{

using Real          = FT_DEFAULT_REAL_TYPE;         // 实数类型
using Complex       = std::complex<Real>;           // 复数类型

using RealVector    = std::vector<Real>;            // 实数列表
using ComplexVector = std::vector<Complex>;         // 复数列表

using RealSpan      = std::span<const Real>;        // view of Real
using ComplexSpan   = std::span<const Complex>;     // view of Complex

} // namespace type
using namespace type;

} // namespace fourier

namespace xfourier
{

using Real = float;

struct Complex
{
    std::vector<Real> real;
    std::vector<Real> imag;
}; // struct Complex

} // namespace xfourier
