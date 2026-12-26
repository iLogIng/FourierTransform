#include "fourier/fft-avx2.hpp"
#include "fft/stockham-avx2.hpp"

namespace xfourier
{

ComplexSoA FFT(const ComplexSoA& input)
{
    return StockhamFFT<false>(input);
}

ComplexSoA IFFT(const ComplexSoA& spectrum)
{
    return StockhamFFT<true>(spectrum);
}

}
