#pragma once

#include "fourier/typedef.hpp"
#include "fourier/detail.hpp"

#include <immintrin.h>
#include <bit>
#include <stdexcept>

namespace fourier
{

template<bool Inverse = false>
inline void StockhamRadix2(ComplexSpan src, ComplexVector& dst, size_t s, size_t n_cur)
{
    const size_t m = n_cur / 2;

    for (size_t p = 0; p < m; ++p) {
        const Complex w = detail::twiddle<Inverse>(n_cur, p, 1);

        for (size_t q = 0; q < s; ++q) {
            const Complex a = src[s * p + q];
            const Complex b = src[s * (p + m) + q];

            dst[s * (2 * p) + q] = a + b;
            dst[s * (2 * p + 1) + q] = (a - b) * w;
        }
    }
}

template<bool Inverse = false>
inline void StockhamRadix4(ComplexSpan src, ComplexVector& dst, size_t s, size_t n_cur)
{
    const size_t m = n_cur / 4;

    for (size_t p = 0; p < m; ++p) {
        const Complex w1 = detail::twiddle<Inverse>(n_cur, p, 1);
        const Complex w2 = detail::twiddle<Inverse>(n_cur, 2 * p, 1);
        const Complex w3 = detail::twiddle<Inverse>(n_cur, 3 * p, 1);

        for (size_t q = 0; q < s; ++q) {
            Complex y0 = src[s * p + q];
            Complex y1 = src[s * (p + m) + q];
            Complex y2 = src[s * (p + 2 * m) + q];
            Complex y3 = src[s * (p + 3 * m) + q];

            detail::operator_radix4<Inverse>(y0, y1, y2, y3);

            dst[s * (4 * p) + q] = y0;
            dst[s * (4 * p + 1) + q] = y1 * w1;
            dst[s * (4 * p + 2) + q] = y2 * w2;
            dst[s * (4 * p + 3) + q] = y3 * w3;
        }
    }
}

template<bool Inverse = false>
inline ComplexVector StockhamFFT(ComplexSpan input)
{
    if (input.empty()) {
        return {};
    }
    if (!std::has_single_bit(input.size())) {
        throw std::invalid_argument("FFT: input length must be a power of two");
    }

    ComplexVector src(input.begin(), input.end());
    ComplexVector dst(src.size());

    size_t n_cur = src.size();
    size_t s = 1;

    while (n_cur > 1) {
        if (n_cur % 4 == 0) {
            StockhamRadix4<Inverse>(src, dst, s, n_cur);
            n_cur /= 4;
            s *= 4;
        } else {
            StockhamRadix2<Inverse>(src, dst, s, n_cur);
            n_cur /= 2;
            s *= 2;
        }

        src.swap(dst);
    }

    if constexpr (Inverse) {
        const Real scale = Real{1} / static_cast<Real>(input.size());
        for (auto& x : src) {
            x *= scale;
        }
    }

    return src;
}

} // namespace fourier
