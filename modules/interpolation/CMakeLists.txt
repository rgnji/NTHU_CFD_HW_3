add_library(interpolation OBJECT
    src/Register.cpp
)


target_include_directories(interpolation PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)


target_link_libraries(interpolation PUBLIC
    field
    utility
)