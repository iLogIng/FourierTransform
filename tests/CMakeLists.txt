add_executable(test_fourier
    test_DFT.cpp
    test_FFT.cpp
)

target_link_libraries(test_fourier PRIVATE fourier)
target_include_directories(test_fourier PRIVATE ${CMAKE_SOURCE_DIR}/include)

add_test(NAME test_fourier COMMAND test_fourier)
