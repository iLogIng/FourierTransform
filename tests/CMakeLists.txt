function(fourier_add_unit_test target_name source_file)
    add_executable(${target_name} ${source_file})
    target_link_libraries(${target_name} PRIVATE fourier)
    target_include_directories(${target_name} PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}
    )
    add_test(NAME ${target_name} COMMAND ${target_name})
endfunction()

fourier_add_unit_test(test_dft test_DFT.cpp)
fourier_add_unit_test(test_fft test_FFT.cpp)
fourier_add_unit_test(test_rfft test_RFFT.cpp)
fourier_add_unit_test(test_stft test_STFT.cpp)
fourier_add_unit_test(test_avx2_fft test_avx2_fft.cpp)
