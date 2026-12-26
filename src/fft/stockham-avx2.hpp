#pragma once

#include "fourier/typedef.hpp"
#include "fourier/detail.hpp"
#include "fourier/avx2-utils.hpp"

#include <immintrin.h>
#include <bit>
#include <stdexcept>

namespace xfourier
{

template<bool Inverse = false>
inline void StockhamRadix2(const ComplexSoA& src,ComplexSoA& dst, size_t s, size_t n_cur)
{
    const size_t m = n_cur / 2;

    if (s < 8 || (s & 7u) != 0) {
        for (std::size_t p = 0; p < m; ++p) {
            const fourier::Complex w =
                fourier::detail::twiddle<Inverse>(n_cur, p, 1);

            for (std::size_t q = 0; q < s; ++q) {
                const std::size_t ia = s * p + q;
                const std::size_t ib = s * (p + m) + q;

                const fourier::Complex a(src.real[ia], src.imag[ia]);
                const fourier::Complex b(src.real[ib], src.imag[ib]);

                const fourier::Complex sum = a + b;
                const fourier::Complex diff = (a - b) * w;

                const std::size_t o0 = s * (2 * p) + q;
                const std::size_t o1 = s * (2 * p + 1) + q;

                dst.real[o0] = sum.real();
                dst.imag[o0] = sum.imag();
                dst.real[o1] = diff.real();
                dst.imag[o1] = diff.imag();
            }
        }
        return;
    }

    for (std::size_t p = 0; p < m; ++p) {
        const fourier::Complex w =
            fourier::detail::twiddle<Inverse>(n_cur, p, 1);
        
        const __m256 wr = _mm256_set1_ps(w.real());
        const __m256 wi = _mm256_set1_ps(w.imag());

        const std::size_t a_base = s * p;
        const std::size_t b_base = s * (p + m);
        const std::size_t o0_base = s * (2 * p);
        const std::size_t o1_base = s * (2 * p + 1);

        for (std::size_t q = 0; q < s; q += 8) {
            // 加载
            const __m256 ar = _mm256_loadu_ps(
                src.real.data() + a_base + q);
            const __m256 ai = _mm256_loadu_ps(
                src.imag.data() + a_base + q);
            const __m256 br = _mm256_loadu_ps(
                src.real.data() + b_base + q);
            const __m256 bi = _mm256_loadu_ps(
                src.imag.data() + b_base + q);

            __m256 sr, si;
            __m256 dr, di;
            __m256 tr, ti;

            // 运算
            complex_add_8(ar, ai, br, bi, sr, si);
            complex_sub_8(ar, ai, br, bi, dr, di);
            complex_mul_8(dr, di, wr, wi, tr, ti);

            // 写入
            _mm256_storeu_ps(dst.real.data() + o0_base + q, sr);
            _mm256_storeu_ps(dst.imag.data() + o0_base + q, si);
            _mm256_storeu_ps(dst.real.data() + o1_base + q, tr);
            _mm256_storeu_ps(dst.imag.data() + o1_base + q, ti);
        }
    }
}

#if 0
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
#endif

template<bool Inverse = false>
inline ComplexSoA StockhamFFT(const ComplexSoA& input)
{
    if (input.empty()) {
        return {};
    }
    if (!std::has_single_bit(input.size())) {
        throw std::invalid_argument("FFT: input length must be a power of two");
    }

    const size_t sz = input.size();

    ComplexSoA src = input;
    ComplexSoA dst;
    dst.resize(sz);

    size_t n_cur = sz;
    size_t s = 1;

    while (n_cur > 1) {
        StockhamRadix2<Inverse>(src, dst, s, n_cur);
        n_cur /= 2;
        s *= 2;
        src.swap(dst);
    }

    if constexpr (Inverse) {
        const float scale =
            1.0f / static_cast<float>(sz);
        for (float& value : src.real) {
            value *= scale;
        }
        for (float& value : src.imag) {
            value *= scale;
        }
    }

    return src;
}

} // namespace xfourier
