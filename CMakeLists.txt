cmake_minimum_required(VERSION 3.20)
project(RiemannGUEPoC LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

if(MSVC)
    add_compile_options(/O2 /arch:AVX2)
else()
    add_compile_options(-O3 -march=native)
    add_link_options(-static-libgcc -static-libstdc++)
endif()

find_package(OpenMP REQUIRED)

include(FetchContent)
FetchContent_Declare(
    eigen
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG 3.4.0
    GIT_SHALLOW TRUE
)
set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(EIGEN_BUILD_TESTING OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(eigen)

add_executable(gue_poc main.cpp)
target_link_libraries(gue_poc PRIVATE Eigen3::Eigen OpenMP::OpenMP_CXX)

add_executable(zeta_poc zeta_sff.cpp)
target_link_libraries(zeta_poc PRIVATE OpenMP::OpenMP_CXX)

enable_testing()
add_executable(test_sff_engine tests/test_sff_engine.cpp)
add_test(NAME sff_engine_tests COMMAND test_sff_engine)
