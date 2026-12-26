#pragma once

#include <complex>
#include <span>
#include <vector>
#include <numbers>
#include <limits>
#include <cstddef>
#include <type_traits>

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

} // namespace type
using namespace type;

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

} // namespace constant
using namespace constant;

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
inline ComplexVector to_complex(std::span<const Real> input) {
    const size_t num_samples = input.size();
    ComplexVector output;
    output.reserve(num_samples);
    for (const Real& x: input) {
        output.emplace_back(x);
    }
    return output;
}

// 直接提取实部
inline RealVector to_real(std::span<const Complex> input) {
    const size_t num_samples = input.size();
    RealVector output;
    output.reserve(num_samples);
    for (const Complex& x: input) {
        output.emplace_back(x.real());
    }
    return output;
}

// 偶实奇虚
inline ComplexVector pack_real(std::span<const Real> input) {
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
inline RealVector unpack_real(std::span<const Complex> input) {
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
inline ComplexVector unpack_spectrum(std::span<const Complex> packed_spectrum, size_t num_samples)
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
inline ComplexVector pack_spectrum(std::span<const Complex> spectrum, size_t num_samples)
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

} // namespace detail
using detail::to_complex;
using detail::to_real;

namespace window
{
RealVector Rectangle(size_t window_size);

RealVector Hann(size_t window_size);

RealVector Hamming(size_t window_size);
} // namespace window


// 朴素DFT
ComplexVector DFT(std::span<const Complex> input);
ComplexVector IDFT(std::span<const Complex> spectrum);

// 默认不进行补零对齐2次幂操作
ComplexVector FFT(std::span<const Complex> input);
ComplexVector IFFT(std::span<const Complex> spectrum);

// 实数FFT
ComplexVector RFFT(std::span<const Real> input);
RealVector IRFFT(std::span<const Complex> spectrum, std::size_t n);

// STFT 频谱图
class STFTSpectrum
{
public:
    STFTSpectrum();

    STFTSpectrum(const STFTSpectrum&) = delete;
    STFTSpectrum& operator =(const STFTSpectrum&) = delete;

    STFTSpectrum(STFTSpectrum&& other) noexcept;
    STFTSpectrum& operator =(STFTSpectrum&& other) noexcept;

    std::size_t size() const noexcept;

    Complex& operator [](size_t index) noexcept;
    const Complex& operator [](size_t index) const noexcept;

    const Complex& at(size_t index) const noexcept;
    Complex& at(size_t index) noexcept;

    std::span<const Complex> frame(size_t frame_idx) const;

    const Complex& operator ()(size_t m, size_t k) const noexcept;
    Complex& operator ()(size_t m, size_t k) noexcept;

    const Complex& at(size_t m, size_t k) const noexcept;
    Complex& at(size_t m, size_t k) noexcept;

    const ComplexVector& spectrogram() const noexcept;
    void swapSpectrogram(ComplexVector& values);

    void swap(STFTSpectrum& other);

    std::size_t frameCount() const noexcept;
    void frameCount(std::size_t value) noexcept;

    std::size_t binCount() const noexcept;
    void binCount(std::size_t value) noexcept;

    std::size_t frameSize() const noexcept;
    void frameSize(std::size_t value) noexcept;

    std::size_t fftSize() const noexcept;
    void fftSize(std::size_t value) noexcept;

    std::size_t hopSize() const noexcept;
    void hopSize(std::size_t value) noexcept;

private:
    std::size_t frame_count{};      // 帧数
    std::size_t bin_count{};        // 每帧频点数 fft_size / 2 + 1
    std::size_t frame_size{};       // 窗函数长度
    std::size_t fft_size{};         // 实际FFT长度
    std::size_t hop_size{};         // 帧移/步长，分析窗口在时间轴上每次向右滑动的距离/采样点数
    ComplexVector data;             // 二维频谱数据
}; // class STFTSpectrum

// STFT
STFTSpectrum STFT(std::span<const Real> input,
                std::span<const Real> window,
                std::size_t hop_size,
                std::size_t fft_size = 0);

// ISTFT
RealVector ISTFT(const STFTSpectrum& spectrum,
                 std::span<const Real> window,
                 std::size_t output_size = 0);

} // namespace fourier
