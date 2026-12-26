#pragma once

#include "constant.hpp"

namespace fourier
{

namespace detail
{

template<bool Inverse = false>
inline Real phase_angle(size_t num_samples, size_t time_idx, size_t freq_bin) noexcept {
    // \pm\frac{2\pi k n}{N} i
    // \pm\theta i
    Real theta = (TWO_PI * time_idx * freq_bin) / num_samples;
    if constexpr (Inverse) {
        return theta;
    }
    else {
        return -theta;
    }
}

template<bool Inverse = false>
inline Complex twiddle(size_t num_samples, size_t time_idx, size_t freq_bin) noexcept {
    Real theta = phase_angle<Inverse>(num_samples, time_idx, freq_bin);
    // \cos\theta + i \sin\theta
    return std::polar(static_cast<Real>(1.0), theta);
}

template<bool Inverse = false>
inline ComplexVector twiddles(size_t num_samples)
{
    const size_t half_samples = num_samples / 2;
    constexpr double two_pi = 2.0 * kPI<double>;
    ComplexVector table(half_samples);

    for (size_t k = 0; k < half_samples; ++k) {
        double theta = two_pi * k / num_samples;
        if constexpr (!Inverse) {
            theta = -theta;
        }
        table[k] = Complex(
            static_cast<Real>(std::cos(theta)),
            static_cast<Real>(std::sin(theta))
        );
    }

    return table;
}

// Nth unit root
template<bool Inverse = false>
inline Complex omega(size_t num_samples) noexcept {
    // \omega = e^{\frac{2\pi i}{N}}
    Real theta = TWO_PI / static_cast<Real>(num_samples);
    if constexpr (!Inverse) {
        theta = -theta;
    }
    return std::polar(static_cast<Real>(1.0), theta);
}

template<typename Integer>
inline Integer reverse_bits(Integer x) noexcept {
    static_assert(std::is_unsigned_v<Integer> && sizeof(Integer) <= 8,
            "Integer must be an unsigned type and less than 64 bits");
    constexpr size_t typebits = sizeof(Integer) * BYTE_WIDTH;
    constexpr size_t half_typebits = typebits / 2;

    constexpr Integer seq1  = static_cast<Integer>(0x55'55'55'55'55'55'55'55ull);
    constexpr Integer seq2  = static_cast<Integer>(0x33'33'33'33'33'33'33'33ull);
    constexpr Integer seq4  = static_cast<Integer>(0x0F'0F'0F'0F'0F'0F'0F'0Full);
    constexpr Integer seq8  = static_cast<Integer>(0x00'FF'00'FF'00'FF'00'FFull);
    constexpr Integer seq16 = static_cast<Integer>(0x00'00'FF'FF'00'00'FF'FFull);

    // typebits <= 8
    x = ((x & seq1) << 1) | ((x >> 1) & seq1);
    x = ((x & seq2) << 2) | ((x >> 2) & seq2);
    x = ((x & seq4) << 4) | ((x >> 4) & seq4);
    if constexpr (typebits >= 16) {
        x = ((x & seq8) << 8) | ((x >> 8) & seq8);
    }
    if constexpr (typebits >= 32) {
        x = ((x & seq16) << 16) | ((x >> 16) & seq16);
    }
    if constexpr (typebits >= 64) {
        x = (x << 32) | (x >> 32);
    }
    return x;
}

template<bool Iterative = false>
inline size_t bit_reverse(size_t num, size_t lg_n) noexcept {
    if (lg_n == 0) {
        return 0;
    }
    if constexpr (Iterative) {
        size_t res = 0;
        for (size_t i = 0; i < lg_n; ++i) {
            if (num & (size_t{1} << i)) {
                res |= size_t{1} << (lg_n - 1 - i);
            }
        }
        return res;
    }
    else {
        constexpr size_t bit_width = sizeof(num) * BYTE_WIDTH;
        return reverse_bits(num) >> (bit_width - lg_n);
    }
}

// vector reorder
inline void bit_reverse_permute(ComplexVector& input) noexcept {
    const size_t n = input.size();
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) {
            j ^= bit;
        }
        j ^= bit;
        if (i < j) {
            std::swap(input[i], input[j]);
        }
    }
}

// 直接映射为实部
inline ComplexVector to_complex(RealSpan input) {
    const size_t num_samples = input.size();
    ComplexVector output;
    output.reserve(num_samples);
    for (const Real& x: input) {
        output.emplace_back(x);
    }
    return output;
}

// 直接提取实部
inline RealVector to_real(ComplexSpan input) {
    const size_t num_samples = input.size();
    RealVector output;
    output.reserve(num_samples);
    for (const Complex& x: input) {
        output.emplace_back(x.real());
    }
    return output;
}

// 偶实奇虚
inline ComplexVector pack_real(RealSpan input) {
    const size_t num_samples = input.size();
    ComplexVector output;
    output.reserve((num_samples + 1) / 2);
    for (size_t i = 0; i < num_samples; i += 2) {
        const Real real = input[i];
        const Real imag = (i + 1 < num_samples) ? input[i + 1] : static_cast<Real>(0.0);
        output.emplace_back(real, imag);
    }
    return output;
}

// 将实部与虚部提取为 RealVector
inline RealVector unpack_real(ComplexSpan input) {
    const size_t num_samples = input.size();
    RealVector output;
    output.reserve(num_samples*2);
    for (const Complex& x: input) {
        output.emplace_back(x.real());
        output.emplace_back(x.imag());
    }
    return output;
}

// packed_spectrum = FFT(pack_real(x))
// 输出 N/2+1 个实信号频点
inline ComplexVector unpack_spectrum(ComplexSpan packed_spectrum, size_t num_samples)
{
    const size_t half = num_samples / 2;
    ComplexVector spectrum(half + 1);

    const Complex z0 = packed_spectrum[0];
    spectrum[0] = Complex(z0.real() + z0.imag(), 0.0);
    spectrum[half] = Complex(z0.real() - z0.imag(), 0.0);

    for (size_t k = 1; k < half; ++k) {
        const Complex zk = packed_spectrum[k];
        const Complex zmk_conj = std::conj(packed_spectrum[half - k]);

        const Complex even = (zk + zmk_conj) * Real{0.5};
        const Complex odd = (zk - zmk_conj) * Complex(0.0, -0.5);

        const Complex w = detail::twiddle<false>(num_samples, k, 1);
        spectrum[k] = even + w * odd;
    }

    return spectrum;
}

// N/2+1 个实信号频点 -> N/2 点打包频谱
inline ComplexVector pack_spectrum(ComplexSpan spectrum, size_t num_samples)
{
    const size_t half = num_samples / 2;
    ComplexVector packed(half);

    const Complex dc(spectrum[0].real(), 0.0);
    const Complex nyquist(spectrum[half].real(), 0.0);

    for (size_t k = 0; k < half; ++k) {
        const Complex xk = (k == 0) ? dc : spectrum[k];
        const Complex xmk = (k == 0) ? nyquist : std::conj(spectrum[half - k]);

        const Complex even = (xk + xmk) * Real{0.5};
        Complex odd = (xk - xmk) * Real{0.5};

        if (k != 0) {
            // O[k] = (X[k] - conj(X[N/2-k])) / (2 * W_N^k)
            odd *= detail::twiddle<true>(num_samples, k, 1);
        }

        packed[k] = even + Complex(0.0, 1.0) * odd;
    }

    return packed;
}

template <bool Inverse = false>
inline void operator_radix4(Complex& x0, Complex& x1, Complex& x2, Complex& x3) noexcept {
    const Complex t0 = x0 + x2;
    const Complex t1 = x0 - x2;
    const Complex t2 = x1 + x3;
    const Complex t3 = x1 - x3;

    Complex t3_rot;
    if constexpr (!Inverse) {
        t3_rot = Complex(t3.imag(), -t3.real());
    } else {
        t3_rot = Complex(-t3.imag(), t3.real());
    }

    x0 = t0 + t2;
    x2 = t0 - t2;
    x1 = t1 + t3_rot;
    x3 = t1 - t3_rot;
}

} // namespace detail
using detail::to_complex;
using detail::to_real;

} // namespace fourier

