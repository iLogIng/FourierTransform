#pragma once

#include "fourier/typedef.hpp"

namespace fourier
{

// 朴素DFT
ComplexVector DFT(ComplexSpan input);
ComplexVector IDFT(ComplexSpan spectrum);

} // namespace fourier
