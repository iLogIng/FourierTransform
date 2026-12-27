#include "fourier/fft.hpp"
#include "fourier/fft-avx2.hpp"
#include "fourier/fftplan.hpp"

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
using xfourier::ComplexSoA;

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

template<typename Fn>
Measurement measure_fn(Fn&& run_once)
{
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

Measurement measure(const ComplexVector& input, FFTBackend backend)
{
    return measure_fn([&] {
        const ComplexVector output = fourier::FFT(input, backend);
        return static_cast<double>(std::abs(output[0]));
    });
}

Measurement measure_avx2(const ComplexSoA& input)
{
    return measure_fn([&] {
        const ComplexSoA output = xfourier::FFT(input);
        return std::hypot(
            static_cast<double>(output.real[0]),
            static_cast<double>(output.imag[0]));
    });
}

Measurement measure_plan(xfourier::FFTPlan& plan,
                         const ComplexSoA& input,
                         ComplexSoA& output)
{
    return measure_fn([&] {
        plan.run(input, output);
        return std::hypot(
            static_cast<double>(output.real[0]),
            static_cast<double>(output.imag[0]));
    });
}

void print_result(std::size_t size,
                  std::string_view name,
                  const Measurement& measurement)
{
    std::cout << std::left << std::setw(10) << size
              << std::setw(18) << name
              << std::right << std::fixed << std::setprecision(3)
              << std::setw(12) << (measurement.nanoseconds / 1000.0)
              << " us  "
              << std::scientific << std::setprecision(3)
              << (measurement.checksum /
                  static_cast<double>(measurement.iterations))
              << "  iters=" << std::defaultfloat
              << measurement.iterations << '\n';
}

void print_result(std::size_t size,
                  FFTBackend backend,
                  const Measurement& measurement)
{
    print_result(size, backend_name(backend), measurement);
}

void benchmark(const ComplexVector& input, FFTBackend backend)
{
    const Measurement measurement = measure(input, backend);
    print_result(input.size(), backend, measurement);
}

void benchmark_avx2(const ComplexSoA& input)
{
    const Measurement measurement = measure_avx2(input);
    print_result(input.size(), "AVX2Stockham", measurement);
}

void benchmark_plan(xfourier::FFTPlan& plan,
                    const ComplexSoA& input,
                    ComplexSoA& output)
{
    const Measurement measurement = measure_plan(plan, input, output);
    print_result(input.size(), "AVX2StockhamPlan", measurement);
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
    constexpr std::array<std::size_t, 6> sizes{
        32, 256, 2048, 4096, 131072, 0x20'00'00ull
    };

    constexpr std::array<FFTBackend, 4> backends{
        FFTBackend::Radix2Recursion,
        FFTBackend::Radix2Iterative,
        FFTBackend::Radix4Recursion,
        FFTBackend::Stockham
    };

    std::cout << "FFT benchmark\n"
              << "size      backend                  us/FFT    checksum/iter\n"
              << "note: AVX2Stockham excludes AoS<->SoA conversion\n"
              << "note: AVX2StockhamPlan excludes plan construction\n"
              << std::endl;

    const bool use_avx2 = avx2_available();

    for (const std::size_t size : sizes) {
        const ComplexVector input = make_input(size);

        for (const FFTBackend backend : backends) {
            benchmark(input, backend);
        }

        if (use_avx2) {
            const ComplexSoA input_soa = xfourier::to_SoA(input);
            benchmark_avx2(input_soa);

            xfourier::FFTPlan plan(
                input.size(), xfourier::FFTDirection::Forward);
            ComplexSoA plan_output;
            benchmark_plan(plan, input_soa, plan_output);
        }
        std::cout << std::endl;
    }

    return 0;
}
