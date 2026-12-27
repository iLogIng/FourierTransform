#pragma once

#include "typedef.hpp"
#include "avx2-utils.hpp"

#include <cstddef>
#include <vector>

namespace xfourier
{

enum class FFTDirection
{
    Forward,
    Inverse
}; // enum class FFTDirection

class FFTPlan
{
public:
    FFTPlan(std::size_t size, FFTDirection direction);

    FFTPlan(const FFTPlan&) = delete;
    FFTPlan& operator=(const FFTPlan&) = delete;
    FFTPlan(FFTPlan&&) noexcept = default;
    FFTPlan& operator=(FFTPlan&&) noexcept = default;

    std::size_t size() const noexcept;
    FFTDirection direction() const noexcept;

    void run(const ComplexSoA& input, ComplexSoA& output);

    ComplexSoA run(const ComplexSoA& input);

private:
    struct Stage
    {
        bool radix4 = false;
        std::size_t s = 0;
        std::size_t n_cur = 0;
        fourier::ComplexVector w1;
        fourier::ComplexVector w2;
        fourier::ComplexVector w3;
    };

    std::size_t size_;
    FFTDirection direction_;
    std::vector<Stage> stages_;
    ComplexSoA scratch_;
}; // class FFTPlan

} // namespace xfourier
