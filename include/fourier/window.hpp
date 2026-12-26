#pragma once

#include "typedef.hpp"
#include "constant.hpp"

namespace fourier
{

namespace window
{

inline RealVector Rectangle(size_t window_size)
{

    if (window_size == 0) {
        return {};
    }
    RealVector window(window_size, Real{1});
    // w[n] = 1.0
    return window;
}

inline RealVector Hann(size_t window_size)
{
    if (window_size == 0) {
        return {};
    }
    RealVector window(window_size, Real{1});

    // 2\pi / N
    const Real step = TWO_PI / static_cast<Real>(window_size);
    for (size_t n = 0; n < window_size; ++n) {
        // \cos(\frac{2\pi n}{N})
        const Real cos_val = std::cos(step * static_cast<Real>(n));
        // w[n] = 0.5 (1.0 - \cos(\frac{2\pi n}{N})
        window[n] = Real{0.5} * (Real{1.0} - cos_val);
    }
    return window;
}

inline RealVector Hamming(size_t window_size)
{
    if (window_size == 0) {
        return {};
    }
    RealVector window(window_size, Real{1});

    // 2\pi / N
    const Real step = TWO_PI / static_cast<Real>(window_size);
    for (size_t n = 0; n < window_size; ++n) {
        // \cos(\frac{2\pi n}{N})
        const Real cos_val = std::cos(step * static_cast<Real>(n));
        // w[n] = 0.54 - 0.46 \cos(\frac{2\pi n}{N})
        window[n] = Real{0.54} - Real{0.46} * cos_val;
    }
    return window;
}

} // namespace window

} // namespace fourier
