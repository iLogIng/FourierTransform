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
- [x] SIMD
- [ ] Normal Mixed-Radix
- [x] FFTPlan
    ```cpp
    namespace xfourier
    {
    class FFTPlan
    {
    public:
        FFTPlan(std::size_t size, FFTDirection direction);

        void run(const ComplexSoA& input, ComplexSoA& output);
        ComplexSoA run(const ComplexSoA& input);

    private:
        std::size_t size_;
        FFTDirection direction_;
        // stage 信息、twiddle 表、临时空间等
    };
    }
    ```

## END
