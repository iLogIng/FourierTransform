cmake_minimum_required(VERSION 3.31)

project(fourier VERSION 0.1.0 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING
        "Build type: Debug, Release, RelWithDebInfo, or MinSizeRel" FORCE)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_subdirectory(external/WavProcesser)
add_subdirectory(external/PPMStreamer)

add_library(fourier)

target_include_directories(fourier
PUBLIC
    include
)

add_subdirectory(src)
add_subdirectory(examples)

option(FOURIER_BUILD_TESTS "Build unit tests" ON)
if(FOURIER_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

option(FOURIER_BUILD_BENCHMARKS "Build benchmarks" ON)

if(FOURIER_BUILD_BENCHMARKS)
    add_subdirectory(bench)
endif()
