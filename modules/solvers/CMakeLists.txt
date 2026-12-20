add_library(solvers STATIC
    momentumPredictor.cpp
    pressureCorrector.cpp
    incompressible.cpp
)


target_include_directories(solvers PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
)


target_link_libraries(solvers PUBLIC
    finiteVolume
)