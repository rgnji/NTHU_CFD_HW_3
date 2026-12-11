add_library(matrix OBJECT
    src/lduMatrix.cpp
    src/Register.cpp
)


target_include_directories(matrix PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)


target_link_libraries(matrix PUBLIC
    utility
    field
)