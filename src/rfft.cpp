#include "fourier/fourier.hpp"

#include <bit>
#include <stdexcept>

namespace fourier
{

ComplexVector RFFT(std::span<const Real> input)
{
    if (input.empty()) {
        return {};
    }

    const size_t num_samples = input.size();

    ComplexVector full(num_samples);
    for (size_t i = 0; i < num_samples; ++i) {
        full[i] = Complex(input[i], 0.0);
    }

    ComplexVector spectrum = FFT(full);
    spectrum.resize(num_samples / 2 + 1);
    return spectrum;
}

RealVector IRFFT(std::span<const Complex> spectrum, std::size_t n)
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

    const std::size_t expected_bins = n / 2 + 1;
    if (spectrum.size() != expected_bins) {
        throw std::invalid_argument("IRFFT: spectrum size does not match n");
    }

    ComplexVector full(n, Complex(0.0, 0.0));
    full[0] = Complex(spectrum[0].real(), 0.0);

    if (n > 1) {
        const std::size_t half = n / 2;
        for (std::size_t k = 1; k < half; ++k) {
            full[k] = spectrum[k];
            full[n - k] = std::conj(spectrum[k]);
        }
        full[half] = Complex(spectrum[half].real(), 0.0);
    }

    const ComplexVector time = IFFT(full);
    RealVector result(n);
    for (std::size_t i = 0; i < n; ++i) {
        result[i] = time[i].real();
    }
    return result;
}

} // namespace fourier
