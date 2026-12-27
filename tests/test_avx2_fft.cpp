#include "fourier/fft-avx2.hpp"
#include "fourier/fftplan.hpp"
#include "fourier/fft.hpp"
#include "utils.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <stdexcept>

using namespace fourier;

namespace
{

int g_failures = 0;

void check(bool condition, const char* message)
{
    if (!condition) {
        std::cerr << "FAIL: " << message << '\n';
        ++g_failures;
    }
}

double relative_l2_error(const ComplexVector& a, const ComplexVector& b)
{
    double difference = 0.0;
    double reference = 0.0;

    for (std::size_t i = 0; i < a.size(); ++i) {
        difference += std::norm(a[i] - b[i]);
        reference += std::norm(b[i]);
    }

    if (reference == 0.0) {
        return std::sqrt(difference);
    }
    return std::sqrt(difference / reference);
}

bool avx2_available()
{
#if defined(__x86_64__) || defined(__i386__)
    return __builtin_cpu_supports("avx2") &&
           __builtin_cpu_supports("fma");
#else
    return false;
#endif
}

} // namespace

int main()
{
    if (!avx2_available()) {
        std::cout << "test_avx2_fft: skipped (AVX2/FMA unavailable)\n";
        return 0;
    }

    constexpr double tolerance = 1e-5;
    constexpr std::size_t sizes[] = {
        1, 2, 32, 256, 2048, 4096, 131072
    };

    for (const std::size_t n : sizes) {
        const ComplexVector input = tests::make_random_complex(
            n,
            static_cast<Real>(-1.0),
            static_cast<Real>(1.0),
            static_cast<std::uint32_t>(n));

        xfourier::ComplexSoA soa = xfourier::to_SoA(input);
        const xfourier::ComplexSoA original = soa;

        const xfourier::ComplexSoA spectrum_soa = xfourier::FFT(soa);
        check(soa.real == original.real && soa.imag == original.imag,
              "xfourier::FFT leaves input unchanged");

        const ComplexVector spectrum = xfourier::to_AoS(spectrum_soa);
        const ComplexVector reference =
            fourier::FFT(input, FFTBackend::Stockham);

        check(relative_l2_error(spectrum, reference) < tolerance,
              "xfourier::FFT matches scalar Stockham");

        const xfourier::ComplexSoA spectrum_copy = spectrum_soa;
        const xfourier::ComplexSoA restored_soa =
            xfourier::IFFT(spectrum_soa);
        check(spectrum_soa.real == spectrum_copy.real &&
                  spectrum_soa.imag == spectrum_copy.imag,
              "xfourier::IFFT leaves input unchanged");

        const ComplexVector restored = xfourier::to_AoS(restored_soa);
        check(relative_l2_error(restored, input) < tolerance,
              "xfourier::IFFT round-trip");

        xfourier::FFTPlan forward_plan(
            n, xfourier::FFTDirection::Forward);
        xfourier::ComplexSoA plan_spectrum;
        forward_plan.run(soa, plan_spectrum);

        const ComplexVector plan_spectrum_aos =
            xfourier::to_AoS(plan_spectrum);
        check(relative_l2_error(plan_spectrum_aos, reference) < tolerance,
              "FFTPlan forward matches scalar Stockham");
        check(soa.real == original.real && soa.imag == original.imag,
              "FFTPlan leaves input unchanged");

        const xfourier::ComplexSoA first_plan_spectrum = plan_spectrum;
        forward_plan.run(soa, plan_spectrum);
        check(plan_spectrum.real == first_plan_spectrum.real &&
                  plan_spectrum.imag == first_plan_spectrum.imag,
              "FFTPlan reuses output buffer consistently");

        xfourier::FFTPlan inverse_plan(
            n, xfourier::FFTDirection::Inverse);
        const xfourier::ComplexSoA plan_restored_soa =
            inverse_plan.run(spectrum_soa);
        const ComplexVector plan_restored =
            xfourier::to_AoS(plan_restored_soa);
        check(relative_l2_error(plan_restored, input) < tolerance,
              "FFTPlan inverse round-trip");
    }

    {
        const xfourier::ComplexSoA empty;
        check(xfourier::FFT(empty).empty(),
              "xfourier::FFT empty input");
        check(xfourier::IFFT(empty).empty(),
              "xfourier::IFFT empty input");
    }

    {
        xfourier::ComplexSoA invalid;
        invalid.resize(3);

        bool threw = false;
        try {
            xfourier::FFT(invalid);
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        check(threw, "xfourier::FFT rejects non-power-of-two input");
    }

    {
        bool threw = false;
        try {
            xfourier::FFTPlan invalid_plan(
                3, xfourier::FFTDirection::Forward);
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        check(threw, "FFTPlan rejects non-power-of-two size");
    }

    {
        xfourier::FFTPlan plan(32, xfourier::FFTDirection::Forward);
        xfourier::ComplexSoA small;
        small.resize(16);
        xfourier::ComplexSoA output;

        bool threw = false;
        try {
            plan.run(small, output);
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        check(threw, "FFTPlan rejects mismatched input size");
    }

    if (g_failures == 0) {
        std::cout << "test_avx2_fft: all passed\n";
    }
    return g_failures == 0 ? 0 : 1;
}
