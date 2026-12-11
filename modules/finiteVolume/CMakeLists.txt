add_library(finiteVolume OBJECT
    src/Register.cpp
)


target_include_directories(finiteVolume PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)


target_link_libraries(finiteVolume PUBLIC
    field
    interpolation
    linearSolver
    utility
)