#include "fourier/rfft.hpp"
#include "fourier/fft.hpp"
#include "fourier/detail.hpp"

#include <bit>
#include <stdexcept>

namespace fourier
{

inline ComplexVector BasedFFT(RealSpan input)
{
    if (input.empty()) {
        return {};
    }
    if (!std::has_single_bit(input.size())) {
        throw std::invalid_argument("RFFT: input length must be a power of two");
    }
    if (input.size() == 1) {
        return ComplexVector{Complex(input[0], 0.0)};
    }

    const ComplexVector packed = detail::pack_real(input);
    const ComplexVector spectrum = FFT(packed);
    return detail::unpack_spectrum(spectrum, input.size());
}

inline RealVector BasedIFFT(ComplexSpan spectrum, size_t n)
{
    if (n == 0) {
        if (spectrum.empty()) {
            return {};
        }
        throw std::invalid_argument("IRFFT: n must be greater than 0");
    }
    if (!std::has_single_bit(n)) {
        throw std::invalid_argument("IRFFT: n must be a power of two");
    }
    if (spectrum.size() != n / 2 + 1) {
        throw std::invalid_argument("IRFFT: spectrum size does not match n");
    }
    if (n == 1) {
        return RealVector{spectrum[0].real()};
    }

    const ComplexVector packed = detail::pack_spectrum(spectrum, n);
    const ComplexVector time = IFFT(packed);
    return detail::unpack_real(time);
}

ComplexVector RFFT(RealSpan input)
{
    return BasedFFT(input);
}

RealVector IRFFT(ComplexSpan spectrum, std::size_t n)
{
    return BasedIFFT(spectrum, n);
}

} // namespace fourier
