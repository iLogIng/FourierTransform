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
inline void StockhamRadix2(const ComplexSoA& src,
                           ComplexSoA& dst,
                           size_t s,
                           size_t n_cur,
                           const fourier::Complex* w1_table = nullptr)
{
    const size_t m = n_cur / 2;

    if (s < 8 || (s & 7u) != 0) {
        for (std::size_t p = 0; p < m; ++p) {
            const fourier::Complex w = w1_table
                ? w1_table[p]
                : fourier::detail::twiddle<Inverse>(n_cur, p, 1);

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
        const fourier::Complex w = w1_table
            ? w1_table[p]
            : fourier::detail::twiddle<Inverse>(n_cur, p, 1);
        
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

template<bool Inverse = false>
inline void StockhamRadix4(const ComplexSoA& src,
                           ComplexSoA& dst,
                           size_t s,
                           size_t n_cur,
                           const fourier::Complex* w1_table = nullptr,
                           const fourier::Complex* w2_table = nullptr,
                           const fourier::Complex* w3_table = nullptr)
{
    const size_t m = n_cur / 4;

    if (s < 8 || (s & 7u) != 0) {
        for (size_t p = 0; p < m; ++p) {
            const fourier::Complex w1 = w1_table
                ? w1_table[p]
                : fourier::detail::twiddle<Inverse>(n_cur, p, 1);
            const fourier::Complex w2 = w2_table
                ? w2_table[p]
                : fourier::detail::twiddle<Inverse>(n_cur, 2 * p, 1);
            const fourier::Complex w3 = w3_table
                ? w3_table[p]
                : fourier::detail::twiddle<Inverse>(n_cur, 3 * p, 1);

            for (size_t q = 0; q < s; ++q) {
                const size_t ia = s * p + q;
                const size_t ib = s * (p + m) + q;
                const size_t ic = s * (p + 2 * m) + q;
                const size_t id = s * (p + 3 * m) + q;

                fourier::Complex y0(src.real[ia], src.imag[ia]);
                fourier::Complex y1(src.real[ib], src.imag[ib]);
                fourier::Complex y2(src.real[ic], src.imag[ic]);
                fourier::Complex y3(src.real[id], src.imag[id]);

                fourier::detail::operator_radix4<Inverse>(y0, y1, y2, y3);

                y1 *= w1;
                y2 *= w2;
                y3 *= w3;

                const size_t o0 = s * (4 * p) + q;
                const size_t o1 = s * (4 * p + 1) + q;
                const size_t o2 = s * (4 * p + 2) + q;
                const size_t o3 = s * (4 * p + 3) + q;

                dst.real[o0] = y0.real();
                dst.imag[o0] = y0.imag();
                dst.real[o1] = y1.real();
                dst.imag[o1] = y1.imag();
                dst.real[o2] = y2.real();
                dst.imag[o2] = y2.imag();
                dst.real[o3] = y3.real();
                dst.imag[o3] = y3.imag();
            }
        }
        return;
    }

    for (size_t p = 0; p < m; ++p) {
        const fourier::Complex w1 = w1_table
            ? w1_table[p]
            : fourier::detail::twiddle<Inverse>(n_cur, p, 1);
        const fourier::Complex w2 = w2_table
            ? w2_table[p]
            : fourier::detail::twiddle<Inverse>(n_cur, 2 * p, 1);
        const fourier::Complex w3 = w3_table
            ? w3_table[p]
            : fourier::detail::twiddle<Inverse>(n_cur, 3 * p, 1);

        const __m256 w1r = _mm256_set1_ps(w1.real());
        const __m256 w1i = _mm256_set1_ps(w1.imag());
        const __m256 w2r = _mm256_set1_ps(w2.real());
        const __m256 w2i = _mm256_set1_ps(w2.imag());
        const __m256 w3r = _mm256_set1_ps(w3.real());
        const __m256 w3i = _mm256_set1_ps(w3.imag());

        const size_t a_base = s * p;
        const size_t b_base = s * (p + m);
        const size_t c_base = s * (p + 2 * m);
        const size_t d_base = s * (p + 3 * m);

        const size_t o0_base = s * (4 * p);
        const size_t o1_base = s * (4 * p + 1);
        const size_t o2_base = s * (4 * p + 2);
        const size_t o3_base = s * (4 * p + 3);

        for (size_t q = 0; q < s; q += 8) {
            const __m256 ar = _mm256_loadu_ps(src.real.data() + a_base + q);
            const __m256 ai = _mm256_loadu_ps(src.imag.data() + a_base + q);
            const __m256 br = _mm256_loadu_ps(src.real.data() + b_base + q);
            const __m256 bi = _mm256_loadu_ps(src.imag.data() + b_base + q);
            const __m256 cr = _mm256_loadu_ps(src.real.data() + c_base + q);
            const __m256 ci = _mm256_loadu_ps(src.imag.data() + c_base + q);
            const __m256 dr = _mm256_loadu_ps(src.real.data() + d_base + q);
            const __m256 di = _mm256_loadu_ps(src.imag.data() + d_base + q);

            const __m256 t0r = _mm256_add_ps(ar, cr);
            const __m256 t0i = _mm256_add_ps(ai, ci);
            const __m256 t1r = _mm256_sub_ps(ar, cr);
            const __m256 t1i = _mm256_sub_ps(ai, ci);
            const __m256 t2r = _mm256_add_ps(br, dr);
            const __m256 t2i = _mm256_add_ps(bi, di);
            const __m256 t3r = _mm256_sub_ps(br, dr);
            const __m256 t3i = _mm256_sub_ps(bi, di);

            const __m256 y0r = _mm256_add_ps(t0r, t2r);
            const __m256 y0i = _mm256_add_ps(t0i, t2i);
            const __m256 y2r = _mm256_sub_ps(t0r, t2r);
            const __m256 y2i = _mm256_sub_ps(t0i, t2i);

            __m256 y1r, y1i, y3r, y3i;
            if constexpr (Inverse) {
                y1r = _mm256_sub_ps(t1r, t3i);
                y1i = _mm256_add_ps(t1i, t3r);
                y3r = _mm256_add_ps(t1r, t3i);
                y3i = _mm256_sub_ps(t1i, t3r);
            } else {
                y1r = _mm256_add_ps(t1r, t3i);
                y1i = _mm256_sub_ps(t1i, t3r);
                y3r = _mm256_sub_ps(t1r, t3i);
                y3i = _mm256_add_ps(t1i, t3r);
            }

            __m256 o1r, o1i, o2r, o2i, o3r, o3i;
            complex_mul_8(y1r, y1i, w1r, w1i, o1r, o1i);
            complex_mul_8(y2r, y2i, w2r, w2i, o2r, o2i);
            complex_mul_8(y3r, y3i, w3r, w3i, o3r, o3i);

            _mm256_storeu_ps(dst.real.data() + o0_base + q, y0r);
            _mm256_storeu_ps(dst.imag.data() + o0_base + q, y0i);
            _mm256_storeu_ps(dst.real.data() + o1_base + q, o1r);
            _mm256_storeu_ps(dst.imag.data() + o1_base + q, o1i);
            _mm256_storeu_ps(dst.real.data() + o2_base + q, o2r);
            _mm256_storeu_ps(dst.imag.data() + o2_base + q, o2i);
            _mm256_storeu_ps(dst.real.data() + o3_base + q, o3r);
            _mm256_storeu_ps(dst.imag.data() + o3_base + q, o3i);
        }
    }
}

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
