#include "fourier/fourier.hpp"

namespace fourier
{

// DFT
// X[k] = \sum_{n=0}^{N-1} x[n] e^{-j * (2\PI * k * n)/N}, k = 0, 1, 2, ..., N-1
//
// IDFT
// x[n] = 1/N \sum_{k=0}^{N-1} X[k] e^{j * (2\PI * k * n)/N}, n = 0, 1, 2, ..., N-1
template<bool Inverse = false>
inline ComplexVector NaiveDFT(std::span<const Complex> input)
{
    if (input.empty()) {
        return {};
    }

    const size_t num_samples = input.size();
    ComplexVector spectrum(num_samples, Complex());

    for (size_t k = 0; k < num_samples; ++k) {
        Complex sum = 0.0;
        for (size_t n = 0 ; n < num_samples; ++n) {
            sum += detail::twiddle<Inverse>(num_samples, n, k) * input[n];
        }
        if constexpr (Inverse) {
            sum /= static_cast<Real>(num_samples);
        }
        spectrum[k] = sum;
    }
    return spectrum;
}

ComplexVector DFT(std::span<const Complex> input)
{
    return NaiveDFT<false>(input);
}

ComplexVector IDFT(std::span<const Complex> spectrum)
{
    return NaiveDFT<true>(spectrum);
}

} // namespace fourier
