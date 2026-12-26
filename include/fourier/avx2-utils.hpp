#pragma once

#include "fourier/typedef.hpp"
#include <immintrin.h>

namespace xfourier
{

using Real = float;

struct ComplexSoA
{
    std::vector<Real> real;
    std::vector<Real> imag;

    bool empty() const noexcept { return real.empty(); }
    size_t size() const noexcept { return real.size(); }

    void reserve(size_t size) {
        real.reserve(size);
        imag.reserve(size);
    }

    void resize(size_t size) {
        real.resize(size);
        imag.resize(size);
    }

    void swap(ComplexSoA& other) {
        if (&other == this) {
            return;
        }
        std::swap(real, other.real);
        std::swap(imag, other.imag);
    }
}; // struct Complex

inline ComplexSoA to_SoA(fourier::ComplexSpan input)
{
    const size_t sz = input.size();
    if (sz <= 0) {
        return {};
    }
    ComplexSoA output;
    output.real.reserve(sz);
    output.imag.reserve(sz);

    for (const auto& c: input) {
        output.real.emplace_back(c.real());
        output.imag.emplace_back(c.imag());
    }

    return output;
}

inline fourier::ComplexVector to_AoS(const ComplexSoA& input)
{
    const size_t sz = input.real.size();
    if (sz <= 0) {
        return {};
    }
    fourier::ComplexVector output;
    output.reserve(sz);

    for (size_t i = 0; i < sz; ++i) {
        output.emplace_back(input.real[i], input.imag[i]);
    }

    return output;
}

// 复数乘法
static inline void complex_mul_8(
    __m256 ar, __m256 ai,
    __m256 br, __m256 bi,
    __m256& rr, __m256& ri) noexcept
{
    rr = _mm256_fmsub_ps(
        ar, br, _mm256_mul_ps(ai, bi));
    ri = _mm256_fmadd_ps(
        ar, bi, _mm256_mul_ps(ai, br));
}

// 复数加法
static inline void complex_add_8(
    __m256 ar, __m256 ai,
    __m256 br, __m256 bi,
    __m256& rr, __m256& ri) noexcept
{
    rr = _mm256_add_ps(ar, br);
    ri = _mm256_add_ps(ai, bi);
}

// 复数减法
static inline void complex_sub_8(
    __m256 ar, __m256 ai,
    __m256 br, __m256 bi,
    __m256& rr, __m256& ri) noexcept
{
    rr = _mm256_sub_ps(ar, br);
    ri = _mm256_sub_ps(ai, bi);
}

} // namespace xfourier
