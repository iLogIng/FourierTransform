#include "fourier/fourier.hpp"
#include <bit>
#include <complex>
#include <stdexcept>

namespace fourier
{

template<bool Inverse = false>
inline void Radix2Recursion(ComplexVector& input)
{
    const size_t num_samples = input.size();
    if (num_samples <= 1) {
        return;
    }
    const size_t half_num_samples = num_samples / 2;

    ComplexVector a0(half_num_samples), a1(half_num_samples);
    // 奇偶序列划分
    for (size_t i = 0; i < half_num_samples; ++i) {
        size_t twice = 2*i;
        a0[i] = input[twice];
        a1[i] = input[twice+1];
    }

    Radix2Recursion<Inverse>(a0);
    Radix2Recursion<Inverse>(a1);

    // wstep: w_n in k times to w^k_n
    Complex wn(1), wstep(detail::omega<Inverse>(num_samples));

    for (size_t k = 0 ; 2 * k < num_samples; ++k) {
        // y_k = y^0_k + w^1_k y^1_k
        input[k] = a0[k] + wn * a1[k];
        // y_{k + n/2} = y^0_k + w^k_n y^1_k
        input[k + num_samples/2] = a0[k] - wn * a1[k];
        if constexpr (Inverse) {
            input[k] /= 2;
            input[k + num_samples/2] /= 2;
        }
        wn *= wstep; // w_n^k
    }
}

template<bool Inverse = false>
inline void Radix2Iterative(ComplexVector& input)
{
    const size_t num_samples = input.size();
    size_t lg_n = std::countr_zero(num_samples);
    for (size_t i = 0; i < num_samples; ++i) {
        size_t j = detail::bit_reverse(i, lg_n);
        if (i < j) {
            std::swap(input[i], input[j]);
        }
    }

    auto twiddles_table = detail::twiddles(num_samples);

    // 由于是将迭代展平，所以从 2 开始，按幂次递增到原长
    // 2 4 8 16 32 ... 2^k
    for (size_t len = 2; len <= num_samples; len <<= 1) {
        const size_t half_len = len/2;
        const size_t stride = num_samples / len;

        for (size_t i = 0; i < num_samples; i += len) {
            size_t table_pos = 0;
            for (size_t j = 0; j < len/2; ++j) {
                const size_t k = i + j;
                Complex wn = twiddles_table[table_pos];
                // w_n
                table_pos += stride;
                
                if constexpr (Inverse) {
                    wn = std::conj(wn);
                }

                const Complex a_0 = input[k];
                const Complex a_1 = input[k + half_len] * wn;
                input[k] = a_0 + a_1;
                input[k + half_len] = a_0 - a_1;
            }
        }
    }
    
    if constexpr (Inverse) {
        for (auto& x: input) {
            x /= static_cast<Real>(num_samples);
        }
    }
}

#ifndef FT_RADIX2_IS_ITERATIVE
    #define FT_RADIX2_IS_ITERATIVE true
#endif

// 默认不进行补零对齐操作
template<bool Inverse = false, bool Iterative = FT_RADIX2_IS_ITERATIVE>
inline ComplexVector Radix2FFT(std::span<const Complex> input)
{
    if (input.empty()) {
        return {};
    }
    // 默认不进行补零对齐操作
    if (!std::has_single_bit(input.size())) {
        throw std::invalid_argument("FFT: input length must be a power of two");
    }

    ComplexVector spectrum(input.begin(), input.end());

    if constexpr (Iterative) {
        Radix2Iterative<Inverse>(spectrum);
    }
    else {
        Radix2Recursion<Inverse>(spectrum);
    }

    return spectrum;
}

// 默认使用迭代版本
ComplexVector FFT(std::span<const Complex> input)
{
    return Radix2FFT<false>(input);
}

// 默认使用迭代版本
ComplexVector IFFT(std::span<const Complex> spectrum)
{
    return Radix2FFT<true>(spectrum);
}

} // namespace fourier
