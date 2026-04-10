cmake_minimum_required(VERSION 3.10)
project(MyCAESolver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_executable(MyCAESolver
    src/main.cpp
    src/InpParser.cpp
    src/Material.cpp
    src/Element.cpp
    src/Solver.cpp
    src/PostProcessor.cpp
    src/ImageWriter.cpp
)

target_include_directories(MyCAESolver PRIVATE src)
