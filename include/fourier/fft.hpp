#pragma once

#include "typedef.hpp"

namespace fourier
{

// 默认不进行补零对齐2次幂操作
ComplexVector FFT(ComplexSpan input);
ComplexVector IFFT(ComplexSpan spectrum);

} // namespace fourier
