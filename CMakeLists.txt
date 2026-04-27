cmake_minimum_required(VERSION 3.16)
project(poseuille_2d CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

add_executable(poseuille_2d
    src/poseuille_2d.cpp
    src/solver_2d.cpp
    src/poseuille_solver_2d.cpp
    src/vtu_io.cpp
)

target_include_directories(poseuille_2d PRIVATE src)

target_compile_options(poseuille_2d PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra -Wpedantic>
    $<$<AND:$<CXX_COMPILER_ID:GNU,Clang,AppleClang>,$<CONFIG:Release>>:-O3>
    $<$<CXX_COMPILER_ID:MSVC>:/W4>
)

target_link_libraries(poseuille_2d PRIVATE
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:m>
)
