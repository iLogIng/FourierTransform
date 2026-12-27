#include "fourier/fftplan.hpp"
#include "fourier/detail.hpp"
#include "fft/stockham-avx2.hpp"

#include <bit>
#include <stdexcept>
#include <utility>

namespace xfourier
{

namespace
{

fourier::Complex make_twiddle(FFTDirection direction,
                              std::size_t n_cur,
                              std::size_t p,
                              std::size_t k)
{
    if (direction == FFTDirection::Forward) {
        return fourier::detail::twiddle<false>(n_cur, p, k);
    }
    return fourier::detail::twiddle<true>(n_cur, p, k);
}

} // namespace

FFTPlan::FFTPlan(std::size_t size, FFTDirection direction)
    : size_(size)
    , direction_(direction)
{
    if (!std::has_single_bit(size_)) {
        throw std::invalid_argument("FFTPlan: size must be a power of two");
    }

    std::size_t n_cur = size_;
    std::size_t s = 1;

    while (n_cur > 1) {
        Stage stage;
        stage.s = s;
        stage.n_cur = n_cur;

        if (n_cur % 4 == 0) {
            stage.radix4 = true;
            const std::size_t m = n_cur / 4;
            stage.w1.resize(m);
            stage.w2.resize(m);
            stage.w3.resize(m);

            for (std::size_t p = 0; p < m; ++p) {
                stage.w1[p] = make_twiddle(direction_, n_cur, p, 1);
                stage.w2[p] = make_twiddle(direction_, n_cur, p, 2);
                stage.w3[p] = make_twiddle(direction_, n_cur, p, 3);
            }

            n_cur /= 4;
            s *= 4;
        } else {
            const std::size_t m = n_cur / 2;
            stage.w1.resize(m);

            for (std::size_t p = 0; p < m; ++p) {
                stage.w1[p] = make_twiddle(direction_, n_cur, p, 1);
            }

            n_cur /= 2;
            s *= 2;
        }

        stages_.push_back(std::move(stage));
    }

    scratch_.resize(size_);
}

std::size_t FFTPlan::size() const noexcept
{
    return size_;
}

FFTDirection FFTPlan::direction() const noexcept
{
    return direction_;
}

void FFTPlan::run(const ComplexSoA& input, ComplexSoA& output)
{
    if (input.size() != size_) {
        throw std::invalid_argument(
            "FFTPlan: input size does not match plan size");
    }
    if (&input == &output) {
        throw std::invalid_argument(
            "FFTPlan: input and output must be distinct");
    }

    output.resize(size_);
    scratch_.resize(size_);

    if (stages_.empty()) {
        output = input;
    } else {
        const ComplexSoA* src = &input;
        ComplexSoA* dst =
            (stages_.size() % 2 != 0) ? &output : &scratch_;

        for (const Stage& stage : stages_) {
            if (stage.radix4) {
                if (direction_ == FFTDirection::Forward) {
                    StockhamRadix4<false>(
                        *src, *dst, stage.s, stage.n_cur,
                        stage.w1.data(), stage.w2.data(), stage.w3.data());
                } else {
                    StockhamRadix4<true>(
                        *src, *dst, stage.s, stage.n_cur,
                        stage.w1.data(), stage.w2.data(), stage.w3.data());
                }
            } else {
                if (direction_ == FFTDirection::Forward) {
                    StockhamRadix2<false>(
                        *src, *dst, stage.s, stage.n_cur, stage.w1.data());
                } else {
                    StockhamRadix2<true>(
                        *src, *dst, stage.s, stage.n_cur, stage.w1.data());
                }
            }

            src = dst;
            dst = (dst == &output) ? &scratch_ : &output;
        }
    }

    if (direction_ == FFTDirection::Inverse) {
        const float scale = 1.0f / static_cast<float>(size_);
        for (float& value : output.real) {
            value *= scale;
        }
        for (float& value : output.imag) {
            value *= scale;
        }
    }
}

ComplexSoA FFTPlan::run(const ComplexSoA& input)
{
    ComplexSoA output;
    run(input, output);
    return output;
}

} // namespace xfourier
