#pragma once

#include "fourier/typedef.hpp"
#include "fourier/detail.hpp"

#include <bit>
#include <stdexcept>

namespace fourier
{

template<bool Inverse = false>
inline void Radix4Recursion(ComplexVector& input)
{
    const size_t n = input.size();
    if (n <= 1) {
        return;
    }
    if (n == 2) {
        const Complex a = input[0];
        const Complex b = input[1];
        input[0] = a + b;
        input[1] = a - b;
        return;
    }

    const size_t m = n / 4;
    ComplexVector a0(m), a1(m), a2(m), a3(m);

    for (size_t j = 0; j < m; ++j) {
        a0[j] = input[4 * j];
        a1[j] = input[4 * j + 1];
        a2[j] = input[4 * j + 2];
        a3[j] = input[4 * j + 3];
    }

    Radix4Recursion<Inverse>(a0);
    Radix4Recursion<Inverse>(a1);
    Radix4Recursion<Inverse>(a2);
    Radix4Recursion<Inverse>(a3);

    for (size_t k = 0; k < m; ++k) {
        const Complex w1 = detail::twiddle<Inverse>(n, k, 1);
        const Complex w2 = detail::twiddle<Inverse>(n, 2 * k, 1);
        const Complex w3 = detail::twiddle<Inverse>(n, 3 * k, 1);

        Complex y0 = a0[k];
        Complex y1 = a1[k] * w1;
        Complex y2 = a2[k] * w2;
        Complex y3 = a3[k] * w3;

        detail::operator_radix4<Inverse>(y0, y1, y2, y3);

        input[k] = y0;
        input[k + m] = y1;
        input[k + 2 * m] = y2;
        input[k + 3 * m] = y3;
    }
}

// template<bool Inverse = false>
// inline void Radix4Iterative(ComplexVector& input);
// 

template<bool Inverse = false>
inline ComplexVector Radix4FFT(ComplexSpan input)
{
    if (input.empty()) {
        return {};
    }
    // 默认不进行补零对齐操作
    if (!std::has_single_bit(input.size())) {
        throw std::invalid_argument("FFT: input length must be a power of two");
    }

    ComplexVector spectrum(input.begin(), input.end());

    Radix4Recursion<Inverse>(spectrum);

    if constexpr (Inverse) {
        const Real scale =
            Real{1} / static_cast<Real>(spectrum.size());
        for (auto& x : spectrum) {
            x *= scale;
        }
    }

    return spectrum;
}


} // namespace fourier
