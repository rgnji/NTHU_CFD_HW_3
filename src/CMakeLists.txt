add_executable(NTHU_CFD_HW3 run.cpp)

target_compile_definitions(<exe> PRIVATE PROJECT_DIR="...")

target_link_libraries(NTHU_CFD_HW3 PRIVATE
    finiteVolume
    solvers
)