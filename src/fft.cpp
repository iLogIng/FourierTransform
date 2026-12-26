#include "fourier/fft.hpp"
#include "fourier/typedef.hpp"

#include "fft/radix-2.hpp"
#include "fft/radix-4.hpp"
#include "fft/stockham.hpp"

namespace fourier
{

template<bool Inverse = false>
inline ComplexVector FFTWithBackend(ComplexSpan input, FFTBackend backend)
{
    switch (backend) {
    case FFTBackend::Radix2Recursion:
        return Radix2FFT<Inverse, false>(input);
    case FFTBackend::Radix2Iterative:
        return Radix2FFT<Inverse, true>(input);
    case FFTBackend::Radix4Recursion:
        return Radix4FFT<Inverse>(input);
    case FFTBackend::Stockham:
        return StockhamFFT<Inverse>(input);
    }
    throw std::invalid_argument("FFT: invalid backend");
}

// 默认使用迭代版本
ComplexVector FFT(ComplexSpan input, FFTBackend backend)
{
    return FFTWithBackend<false>(input, backend);
}


// 默认使用迭代版本
ComplexVector IFFT(ComplexSpan spectrum, FFTBackend backend)
{
    return FFTWithBackend<true>(spectrum, backend);
}

} // namespace fourier
