cmake_minimum_required(VERSION 3.14)
project(mesh_project)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(FetchContent)

# Polyscope
FetchContent_Declare(
    polyscope
    GIT_REPOSITORY https://github.com/nmwsharp/polyscope.git
    GIT_TAG        v2.2.1
)
FetchContent_MakeAvailable(polyscope)

# Eigen
FetchContent_Declare(
    eigen
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG        3.4.0
)
FetchContent_MakeAvailable(eigen)

add_executable(mesh_project
    src/main.cpp
    src/HalfEdgeMesh.cpp
    src/spatial/KDTree.cpp
    src/spatial/BVH.cpp
)
target_include_directories(mesh_project PRIVATE ${eigen_SOURCE_DIR})
target_link_libraries(mesh_project polyscope)

# KDTree benchmark
add_executable(benchmark_kdtree
    src/spatial/benchmark_kdtree.cpp
    src/spatial/KDTree.cpp
)
target_include_directories(benchmark_kdtree PRIVATE ${eigen_SOURCE_DIR})

# BVH benchmark
add_executable(benchmark_bvh
    src/spatial/benchmark_bvh.cpp
    src/spatial/BVH.cpp
    src/HalfEdgeMesh.cpp
    src/spatial/KDTree.cpp
)
target_include_directories(benchmark_bvh PRIVATE ${eigen_SOURCE_DIR})                        

