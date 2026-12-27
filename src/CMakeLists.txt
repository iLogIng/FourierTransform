target_sources(fourier PRIVATE
    dft.cpp
    fft.cpp
    rfft.cpp
    stft_spectrum.cpp
    stft.cpp
)

add_library(fourier_avx2 OBJECT
    fft-avx2.cpp
    fftplan.cpp
)

target_include_directories(fourier_avx2 PRIVATE
    ${PROJECT_SOURCE_DIR}/include
)

target_compile_options(fourier_avx2 PRIVATE -mavx2 -mfma)

target_link_libraries(fourier PRIVATE fourier_avx2)
