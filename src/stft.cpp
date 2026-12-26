#include "fourier/fourier.hpp"

namespace fourier
{

STFTSpectrum::STFTSpectrum() = default;

STFTSpectrum::STFTSpectrum(STFTSpectrum&& other) noexcept {
    swap(other);
}
STFTSpectrum& STFTSpectrum::operator =(STFTSpectrum&& other) noexcept {
    swap(other);
    return *this;
}

std::size_t STFTSpectrum::size() const noexcept { return data.size(); }

Complex& STFTSpectrum::operator [](size_t index) noexcept {
    return data[index];
}
const Complex& STFTSpectrum::operator [](size_t index) const noexcept {
    return data[index];
}

const Complex& STFTSpectrum::at(size_t index) const noexcept {
    return data.at(index);
}
Complex& STFTSpectrum::at(size_t index) noexcept {
    return data.at(index);
}

std::span<const Complex> STFTSpectrum::frame(size_t frame_idx) const {
    return std::span<const Complex>(data).subspan(frame_idx * bin_count, bin_count);
}

const Complex& STFTSpectrum::operator ()(size_t m, size_t k) const noexcept {
    return data[m * bin_count + k];
}
Complex& STFTSpectrum::operator ()(size_t m, size_t k) noexcept {
    return data[m * bin_count + k];
}

const Complex& STFTSpectrum::at(size_t m, size_t k) const noexcept {
    return data.at(m * bin_count + k);
}
Complex& STFTSpectrum::at(size_t m, size_t k) noexcept {
    return data.at(m * bin_count + k);
}

const ComplexVector& STFTSpectrum::spectrogram() const noexcept { return data; }
void STFTSpectrum::swapSpectrogram(ComplexVector& values) {
    std::swap(data, values);
}

void STFTSpectrum::swap(STFTSpectrum& other) {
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

std::size_t STFTSpectrum::frameCount() const noexcept { return frame_count; }
void STFTSpectrum::frameCount(std::size_t value) noexcept { frame_count = value; }

std::size_t STFTSpectrum::binCount() const noexcept { return bin_count; }
void STFTSpectrum::binCount(std::size_t value) noexcept { bin_count = value; }

std::size_t STFTSpectrum::frameSize() const noexcept { return frame_size; }
void STFTSpectrum::frameSize(std::size_t value) noexcept { frame_size = value; }

std::size_t STFTSpectrum::fftSize() const noexcept { return fft_size; }
void STFTSpectrum::fftSize(std::size_t value) noexcept { fft_size = value; }

std::size_t STFTSpectrum::hopSize() const noexcept { return hop_size; }
void STFTSpectrum::hopSize(std::size_t value) noexcept { hop_size = value; }

STFTSpectrum STFT(std::span<const Real> input,
                std::span<const Real> window,
                std::size_t hop_size,
                std::size_t fft_size)
{
    if (input.empty() || window.empty() || input.size() < window.size()) {
        return {};
    }
    if (hop_size == 0) {
        throw std::invalid_argument("STFT: hop_size must be greater than 0");
    }
    if (fft_size == 0) {
        fft_size = window.size();
    }
    if (fft_size < window.size() || !std::has_single_bit(fft_size)) {
        throw std::invalid_argument("STFT: fft_size must be a power of two and >= window.size()");
    }

    const size_t win_size = window.size();
    const size_t bin_count = fft_size / 2 + 1;  // 由于使用RFFT所以是 fftSize / 2 + 1
    const size_t frame_count = (input.size() - window.size()) / hop_size + 1;

    STFTSpectrum result;
    ComplexVector spectrogram;
    spectrogram.reserve(frame_count * bin_count);

    RealVector windowed_frame(fft_size, Real{0});

    size_t frame_offset = 0;
    for (size_t m = 0; m < frame_count; ++m) {
        // 加窗柔化
        for (size_t n = 0; n < win_size; ++n) {
            windowed_frame[n] = input[frame_offset + n] * window[n];
        }

        // 计算帧
        const ComplexVector frame_bins = RFFT(windowed_frame);
        spectrogram.insert(spectrogram.end(), frame_bins.begin(), frame_bins.end());

        // mH
        frame_offset += hop_size;
    }

    result.frameSize(win_size);
    result.frameCount(frame_count);
    result.fftSize(fft_size);
    result.hopSize(hop_size);
    result.binCount(bin_count);
    result.swapSpectrogram(spectrogram);
    return result;
}

RealVector ISTFT(const STFTSpectrum& spectrum,
                 std::span<const Real> window,
                 std::size_t output_size)
{
    const size_t frame_count = spectrum.frameCount();
    const size_t win_size    = spectrum.frameSize();
    const size_t fft_size    = spectrum.fftSize();
    const size_t hop_size    = spectrum.hopSize();
    const size_t bin_count   = spectrum.binCount();

    if (frame_count == 0 || win_size == 0) {
        return {};
    }
    if (window.size() != win_size) {
        throw std::invalid_argument("ISTFT: window size must match spectrum.frameSize()");
    }
    if (hop_size == 0 || fft_size < win_size || !std::has_single_bit(fft_size)) {
        throw std::invalid_argument("ISTFT: invalid fft_size or hop_size in spectrum");
    }

    // 计算完整重叠相加缓冲区长度
    // W + (M - 1) * H
    const size_t total_len = win_size + (frame_count - 1) * hop_size;
    RealVector output(total_len, Real{0});
    // 记录每个采样点叠加的窗口能量平方和
    RealVector window_envelope(total_len, Real{0});

    const auto& raw_data = spectrum.spectrogram();

    if (bin_count != fft_size / 2 + 1) {
        throw std::invalid_argument("ISTFT: bin_bount must be equal to fft_size");
    }
    if (raw_data.size() != frame_count * bin_count) {
        throw std::invalid_argument("ISTFT: bin_count must be equal to fft_size / 2 + 1");
    }

    for (size_t m = 0; m < frame_count; ++m) {
        const size_t frame_offset = m * hop_size;

        // 获取第 m 帧的频谱切片
        std::span<const Complex> frame_bins(raw_data.data() + m * bin_count, bin_count);

        // 单帧逆变换还原到时域
        RealVector time_frame = IRFFT(frame_bins, fft_size);

        // 二次加窗
        for (size_t n = 0; n < win_size; ++n) {
            const Real w = window[n];
            output[frame_offset + n] += time_frame[n] * w;
            window_envelope[frame_offset + n] += w * w;
        }
    }

    // 窗口能量归一化
    constexpr Real kMinEnvelope = static_cast<Real>(1e-8);
    for (size_t i = 0; i < total_len; ++i) {
        if (window_envelope[i] > kMinEnvelope) {
            output[i] /= window_envelope[i];
        }
    }

    // 截断输出为期望长度
    if (output_size > 0 && output_size < output.size()) {
        output.resize(output_size);
    }

    return output;
}

} // namespace fourier
