#pragma once

#include "typedef.hpp"
#include <cstddef>

namespace fourier
{

// STFT 频谱图
class STFTSpectrum
{
public:
    STFTSpectrum();

    STFTSpectrum(const STFTSpectrum&) = delete;
    STFTSpectrum& operator =(const STFTSpectrum&) = delete;

    STFTSpectrum(STFTSpectrum&& other) noexcept;
    STFTSpectrum& operator =(STFTSpectrum&& other) noexcept;

    std::size_t size() const noexcept;

    Complex& operator [](size_t index) noexcept;
    const Complex& operator [](size_t index) const noexcept;

    const Complex& at(size_t index) const noexcept;
    Complex& at(size_t index) noexcept;

    ComplexSpan frame(size_t frame_idx) const;

    const Complex& operator ()(size_t m, size_t k) const noexcept;
    Complex& operator ()(size_t m, size_t k) noexcept;

    const Complex& at(size_t m, size_t k) const noexcept;
    Complex& at(size_t m, size_t k) noexcept;

    const ComplexVector& spectrogram() const noexcept;
    void swapSpectrogram(ComplexVector& values);

    void swap(STFTSpectrum& other);

    std::size_t frameCount() const noexcept;
    void frameCount(std::size_t value) noexcept;

    std::size_t binCount() const noexcept;
    void binCount(std::size_t value) noexcept;

    std::size_t frameSize() const noexcept;
    void frameSize(std::size_t value) noexcept;

    std::size_t fftSize() const noexcept;
    void fftSize(std::size_t value) noexcept;

    std::size_t hopSize() const noexcept;
    void hopSize(std::size_t value) noexcept;

private:
    std::size_t frame_count{};      // 帧数
    std::size_t bin_count{};        // 每帧频点数 fft_size / 2 + 1
    std::size_t frame_size{};       // 窗函数长度
    std::size_t fft_size{};         // 实际FFT长度
    std::size_t hop_size{};         // 帧移/步长，分析窗口在时间轴上每次向右滑动的距离/采样点数
    ComplexVector data;             // 二维频谱数据
}; // class STFTSpectrum


} // namespace fourier
