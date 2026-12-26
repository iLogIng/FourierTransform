#include "fourier/fft.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <random>
#include <string_view>

namespace
{

using fourier::Complex;
using fourier::ComplexVector;
using fourier::FFTBackend;

struct Measurement
{
    double nanoseconds;
    std::size_t iterations;
    double checksum;
};

ComplexVector make_input(std::size_t size)
{
    std::mt19937 generator(2024);
    std::uniform_real_distribution<fourier::Real> distribution(
        static_cast<fourier::Real>(-1.0),
        static_cast<fourier::Real>(1.0));

    ComplexVector input(size);
    for (auto& value : input) {
        value = Complex(distribution(generator), distribution(generator));
    }
    return input;
}

std::string_view backend_name(FFTBackend backend)
{
    switch (backend) {
    case FFTBackend::Radix2Recursion:
        return "Radix2Recursion";
    case FFTBackend::Radix2Iterative:
        return "Radix2Iterative";
    case FFTBackend::Radix4Recursion:
        return "Radix4Recursion";
    case FFTBackend::Stockham:
        return "Stockham";
    }
    return "Unknown";
}

Measurement measure(const ComplexVector& input, FFTBackend backend)
{
    auto run_once = [&]() {
        const ComplexVector output = fourier::FFT(input, backend);
        return std::abs(output[0]);
    };

    // Warm-up, excluded from the measurement.
    run_once();

    constexpr auto target = std::chrono::milliseconds(100);

    const auto start = std::chrono::steady_clock::now();
    std::size_t iterations = 0;
    double checksum = 0.0;

    do {
        checksum += run_once();
        ++iterations;
    } while (std::chrono::steady_clock::now() - start < target);

    const double elapsed = std::chrono::duration<double, std::nano>(
        std::chrono::steady_clock::now() - start).count();

    return {
        elapsed / static_cast<double>(iterations),
        iterations,
        checksum
    };
}

void print_result(std::size_t size,
                  FFTBackend backend,
                  const Measurement& measurement)
{
    std::cout << std::left << std::setw(10) << size
              << std::setw(18) << backend_name(backend)
              << std::right << std::fixed << std::setprecision(3)
              << std::setw(12) << (measurement.nanoseconds / 1000.0)
              << " us  "
              << std::scientific << std::setprecision(3)
              << (measurement.checksum /
                  static_cast<double>(measurement.iterations))
              << "  iters=" << std::defaultfloat
              << measurement.iterations << '\n';
}

void benchmark(const ComplexVector& input, FFTBackend backend)
{
    const Measurement measurement = measure(input, backend);
    print_result(input.size(), backend, measurement);
}

} // namespace

int main()
{
    constexpr std::array<std::size_t, 6> sizes{
        32, 256, 2048, 4096, 131072, 0x1'00'00'00ull
    };

    constexpr std::array<FFTBackend, 4> backends{
        FFTBackend::Radix2Recursion,
        FFTBackend::Radix2Iterative,
        FFTBackend::Radix4Recursion,
        FFTBackend::Stockham
    };

    std::cout << "FFT benchmark\n"
              << "size      backend                  us/FFT    checksum/iter\n"
              << std::endl;

    for (const std::size_t size : sizes) {
        const ComplexVector input = make_input(size);

        for (const FFTBackend backend : backends) {
            benchmark(input, backend);
        }
        std::cout << std::endl;
    }

    return 0;
}
