# Fourier Transform

> 一个简单的无依赖的实现了 DFT FFT 方法的傅里叶变换数学库  
> 仅使用 SIMD 优化以及 C++ 标准库  
> 由于 SIMD 优化具有平台性，所以暂时只考虑当前的：  
> - 处理器： 12 × 12th Gen Intel® Core™ i5-1235U
> - 图形处理器： Intel® Iris® Xe Graphics

## TODO

产出目标：为PPMStreamer项目的音频FT提供功能支持
- [x] radix-2 FFT
- [x] Real FFT
- [x] window & STFT
- [x] refract the projects
- [x] radix-4 & Stockham
- [ ] SIMD
- [ ] Normal Mixed-Radix
- [ ] FFTPlan
    ```cpp
    class FFTPlan
    {
    public:
        FFTPlan(std::size_t size,
                FFTBackend backend = FFTBackend::Stockham);

        ComplexVector forward(ComplexSpan input) const;
        ComplexVector inverse(ComplexSpan input) const;

    private:
        std::size_t size_;
        FFTBackend backend_;
        // twiddle 表、阶段信息、临时空间等
    };
    ```

## END
