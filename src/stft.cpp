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

    std::span<const Complex> frame(size_t frame_idx) const {
        return std::span<const Complex>(data).subspan(frame_idx * bin_count, bin_count);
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

        // std::fill(windowed_frame.begin(), windowed_frame.end(), Real{0});

        // 计算帧
        for (std::size_t n = 0; n < win_size; ++n) {
            windowed_frame[n] = input[frame_offset + n] * window[n];
        }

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
