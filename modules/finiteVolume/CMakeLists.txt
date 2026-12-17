add_library(finiteVolume OBJECT
    src/boundaryCondition/Register.cpp
    src/finiteVolume/Register.cpp
    src/linearSolver/GaussSeidel.cpp
    src/linearSolver/linearSolver.cpp
    src/matrix/lduMatrix.cpp
    src/matrix/Register.cpp
    src/utility/orthoSquareMesh.cpp
    src/utility/Patch.cpp
)


target_include_directories(finiteVolume PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)


target_link_libraries(finiteVolume PUBLIC
    nlohmann
)