cmake_minimum_required(VERSION 3.16)

# Explicitly bind compiler executables immediately at the absolute top
set(CMAKE_C_COMPILER "C:/MinGW/bin/gcc.exe")
set(CMAKE_CXX_COMPILER "C:/MinGW/bin/g++.exe")

project(2D_FEM_HeatSolver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Add include directory and source files
include_directories(include)
file(GLOB_RECURSE SOURCES "src/*.cpp")

# Define target executable
add_executable(${PROJECT_NAME} ${SOURCES})