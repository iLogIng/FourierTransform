#pragma once

#include "fourier/typedef.hpp"

namespace fourier
{

// 实数FFT
ComplexVector RFFT(RealSpan input);
RealVector IRFFT(ComplexSpan spectrum, std::size_t n);

} // namespace fourier
