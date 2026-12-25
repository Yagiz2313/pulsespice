cmake_minimum_required(VERSION 3.12)
project(PulseSPICE VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

add_library(pulsespice_core STATIC
    core/src/expr.cpp
    core/src/linalg.cpp
    core/src/parser.cpp
    core/src/devices.cpp
    core/src/fft.cpp
    core/src/solver.cpp
    core/src/montecarlo.cpp
    core/src/json_io.cpp
)

target_include_directories(pulsespice_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/core/include
)

if(MSVC)
    target_compile_options(pulsespice_core PRIVATE /W4 /O2)
else()
    target_compile_options(pulsespice_core PRIVATE -Wall -Wextra -O3)
endif()

if(NOT WIN32)
    find_package(Threads REQUIRED)
    target_link_libraries(pulsespice_core PUBLIC Threads::Threads)
endif()

add_executable(pulsespice core/src/main.cpp)
target_link_libraries(pulsespice PRIVATE pulsespice_core)

add_executable(pulsespice_tests tests/cpp_unit_tests.cpp)
target_link_libraries(pulsespice_tests PRIVATE pulsespice_core)
