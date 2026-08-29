cmake_minimum_required(VERSION 3.20)
project(CyclicChampMPI VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(MPI REQUIRED COMPONENTS CXX)

add_library(cyclicchamp_core
    src/config.cpp
    src/io.cpp
    src/json.cpp
    src/kernel_functions/coordinates.cpp
    src/kernel_functions/disulfide.cpp
    src/kernel_functions/hbond.cpp
    src/kernel_functions/omega.cpp
    src/kernel_functions/proposal.cpp
    src/kernel_functions/rama.cpp
    src/kernel_functions/repulsion.cpp
    src/kernel_functions/thioether.cpp
    src/model.cpp
    src/mpi_utils.cpp
    src/runtime.cpp
    src/sampler.cpp
    src/scoring.cpp
    src/target_grid.cpp
    src/target_grid_cache.cpp
    src/target_grid_mpi.cpp
    src/target_pdb.cpp
    src/target_sampling.cpp
    src/utility.cpp
)
target_include_directories(cyclicchamp_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_compile_features(cyclicchamp_core PUBLIC cxx_std_20)
target_link_libraries(cyclicchamp_core PUBLIC MPI::MPI_CXX)

if(MSVC)
    target_compile_options(cyclicchamp_core PRIVATE /W4)
else()
    target_compile_options(cyclicchamp_core PRIVATE -Wall -Wextra -Wpedantic)
endif()

add_executable(cyclicchamp_sampler src/main.cpp)
target_link_libraries(cyclicchamp_sampler PRIVATE cyclicchamp_core MPI::MPI_CXX)

add_executable(cyclicchamp_target_grid
    src/target_grid_main.cpp
)
target_link_libraries(cyclicchamp_target_grid PRIVATE cyclicchamp_core MPI::MPI_CXX)

add_executable(cyclicchamp_tests tests/unit_tests.cpp)
target_link_libraries(cyclicchamp_tests PRIVATE cyclicchamp_core)

enable_testing()
add_test(NAME cyclicchamp_unit_tests
    COMMAND cyclicchamp_tests ${CMAKE_CURRENT_SOURCE_DIR}/assets/v1)
