#include "fourier/fourier.hpp"

namespace fourier
{

RealVector RFFT(std::span<const Real> input);

RealVector IRFFT(std::span<const Real> spectrum, std::size_t n);

} // namespace fourier
