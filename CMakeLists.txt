cmake_minimum_required(VERSION 3.28)
project(NTHU_CFD_HW3 CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(MSVC)
    add_compile_options(/utf-8)
endif()

add_compile_definitions(NTHU_CFD_HW3 PRIVATE
    PROJECT_DIR="${CMAKE_SOURCE_DIR}"
)

add_library(nlohmann INTERFACE)
target_include_directories(nlohmann SYSTEM INTERFACE
    ${PROJECT_SOURCE_DIR}/third_party
)

add_subdirectory(modules/finiteVolume)
add_subdirectory(modules/solvers)

add_subdirectory(src)

