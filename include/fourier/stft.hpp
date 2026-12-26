#pragma once

#include "typedef.hpp"
#include "stft_spectrum.hpp"

namespace fourier
{

// STFT
STFTSpectrum STFT(RealSpan input,
                RealSpan window,
                std::size_t hop_size,
                std::size_t fft_size = 0);

// ISTFT
RealVector ISTFT(const STFTSpectrum& spectrum,
                 RealSpan window,
                 std::size_t output_size = 0);

} // namespace fourier
