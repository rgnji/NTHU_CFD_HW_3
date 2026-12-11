cmake_minimum_required(VERSION 3.28)
project(NTHU_CFD_HW3 CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(MSVC)
    add_compile_options(/utf-8)
endif()

add_subdirectory(modules/utility)
add_subdirectory(modules/field)
add_subdirectory(modules/linearSolver)
add_subdirectory(modules/diffusionScheme)
add_subdirectory(modules/convectionScheme)
add_subdirectory(modules/boundaryCondition)
add_subdirectory(modules/interpolation)
add_subdirectory(modules/finiteVolume)
add_subdirectory(modules/matrix)

add_subdirectory(src)

add_compile_definitions(NTHU_CFD_HW3 PRIVATE
    PROJECT_DIR="${CMAKE_SOURCE_DIR}"
)