#pragma once

#include "avx2-utils.hpp"

namespace xfourier
{

// 默认不进行补零对齐2次幂操作
ComplexSoA FFT(const ComplexSoA& input);
ComplexSoA IFFT(const ComplexSoA& spectrum);

} // namespace xfourier
