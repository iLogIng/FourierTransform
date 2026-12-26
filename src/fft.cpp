#include "fourier/fft.hpp"
#include "fourier/typedef.hpp"

#include "fft/radix-2.hpp"
#include "fft/radix-4.hpp"
#include "fft/stockham.hpp"

namespace fourier
{

// 默认使用迭代版本
ComplexVector FFT(ComplexSpan input)
{
    // return Radix2FFT<false>(input);
    // return Radix4FFT<false>(input);
    return StockhamFFT<false>(input);
}

// 默认使用迭代版本
ComplexVector IFFT(ComplexSpan spectrum)
{
    // return Radix2FFT<true>(spectrum);
    // return Radix4FFT<true>(spectrum);
    return StockhamFFT<true>(spectrum);
}

} // namespace fourier
