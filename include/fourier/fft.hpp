#pragma once

#include "typedef.hpp"

namespace fourier
{


enum class FFTBackend
{
    Radix2Recursion,
    Radix2Iterative,
    Radix4Recursion,
    Stockham,
};

// 默认不进行补零对齐2次幂操作
ComplexVector FFT(ComplexSpan input, FFTBackend backend = FFTBackend::Stockham);
ComplexVector IFFT(ComplexSpan spectrum, FFTBackend backend = FFTBackend::Stockham);

} // namespace fourier
