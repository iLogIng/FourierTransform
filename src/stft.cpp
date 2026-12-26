#pragma once

#include "fourier/fourier.hpp"

namespace fourier
{

// STFT 频谱图
class STFTSpectrum
{
public:
    STFTSpectrum() = default;

    STFTSpectrum(const STFTSpectrum&) = delete;
    STFTSpectrum& operator =(const STFTSpectrum&) = delete;

    STFTSpectrum(STFTSpectrum&& other) {
        swap(other);
    }
    STFTSpectrum& operator =(STFTSpectrum&& other) {
        swap(other);
        return *this;
    }

    std::size_t size() noexcept { return data.size(); }

    Complex& operator [](size_t index) noexcept {
        return data[index];
    }
    const Complex& operator [](size_t index) const noexcept {
        return data[index];
    }

    const Complex& at(size_t index) const noexcept {
        return data.at(index);
    }
    Complex& at(size_t index) noexcept {
        return data.at(index);
    }

    const Complex& operator ()(size_t m, size_t k) const noexcept {
        return data[m * bin_count + k];
    }
    Complex& operator ()(size_t m, size_t k) noexcept {
        return data[m * bin_count + k];
    }

    const Complex& at(size_t m, size_t k) const noexcept {
        return data.at(m * bin_count + k);
    }
    Complex& at(size_t m, size_t k) noexcept {
        return data.at(m * bin_count + k);
    }

    const ComplexVector& spectrogram() const noexcept { return data; }
    void swapSpectrogram(ComplexVector& values) {
        std::swap(data, values);
    }

    void swap(STFTSpectrum& other) {
        if (&other == this) {
            return;
        }
        std::swap(this->fft_size, other.fft_size);
        std::swap(this->frame_size, other.frame_size);
        std::swap(this->frame_count, other.frame_count);
        std::swap(this->bin_count, other.bin_count);
        std::swap(this->hop_size, other.hop_size);
        swapSpectrogram(other.data);
    }

    std::size_t frameCount() const noexcept { return frame_count; }
    void frameCount(std::size_t value) noexcept { frame_count = value; }

    std::size_t binCount() const noexcept { return bin_count; }
    void binCount(std::size_t value) noexcept { bin_count = value; }

    std::size_t frameSize() const noexcept { return frame_size; }
    void frameSize(std::size_t value) noexcept { frame_size = value; }

    std::size_t fftSize() const noexcept { return fft_size; }
    void fftSize(std::size_t value) noexcept { fft_size = value; }

    std::size_t hopSize() const noexcept { return hop_size; }
    void hopSize(std::size_t value) noexcept { hop_size = value; }

private:
    std::size_t frame_count{};      // 帧数
    std::size_t bin_count{};        // 每帧频点数 fft_size / 2 + 1
    std::size_t frame_size{};       // 窗函数长度
    std::size_t fft_size{};         // 实际FFT长度
    std::size_t hop_size{};         // 帧移/步长，分析窗口在时间轴上每次向右滑动的距离/采样点数
    ComplexVector data;             // 二维频谱数据
}; // class STFTSpectrum


STFTSpectrum STFT(std::span<const Real> input,
                std::span<const Real> window,
                std::size_t hop_size,
                std::size_t fft_size)
{
}

RealVector ISTFT(const STFTSpectrum& spectrum,
                 std::span<const Real> window,
                 std::size_t output_size)
{

}


} // namespace fourier
