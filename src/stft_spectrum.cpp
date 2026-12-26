#include "fourier/stft_spectrum.hpp"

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

} // namespace fourier
