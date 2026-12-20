add_executable(NTHU_CFD_HW2 run.cpp)

target_link_libraries(NTHU_CFD_HW2 PRIVATE
    finiteVolume
    solvers
)