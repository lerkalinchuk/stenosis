cmake_minimum_required(VERSION 3.14)
project(stenosis_sim LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include_directories(include)

add_executable(stenosis_sim
    src/main.cpp
    src/wall_model.cpp
    src/stenosis.cpp
    src/solver.cpp
    src/experiments.cpp
)

if (MSVC)
    target_compile_options(stenosis_sim PRIVATE /O2)
else()
    target_compile_options(stenosis_sim PRIVATE -O2 -Wall -Wextra)
endif()