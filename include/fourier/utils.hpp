#pragma once

#include "typedef.hpp"
#include "constant.hpp"

namespace fourier
{

// 幅度->分贝
template<std::floating_point T = Real>
inline T amp_to_dB(T amplitude, T C = Real{20.0}) noexcept {
    return C * std::log10(amplitude);
}

// 分贝->幅度
template<std::floating_point T = Real>
inline T dB_to_amp(T dB, T base = T{20.0}) {
    return std::pow(T{10.0}, dB / base);
}

// 能量->分贝
template<std::floating_point T = Real>
T power_to_dB(T power, T C = Real{10.0}, T min_val = EPSILON<T>, T ref = T{1.0}) noexcept {
    const T safe_power = std::max(power, min_val);
    const T safe_ref = std::max(ref, min_val);
    return C * std::log10(safe_power / safe_ref);
}

// 分贝->能量
template<std::floating_point T = Real>
T dB_to_power(T dB, T base, T ref = T{1.0}) noexcept {
    return ref * std::pow(base, dB / T{10.0});
}

} // namespace fourier
