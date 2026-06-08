cmake_minimum_required(VERSION 3.10)

project(mesh_project)

set(CMAKE_CXX_STANDARD 17)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_subdirectory(external/polyscope)

add_executable(mesh_project
    src/main.cpp
    src/HalfEdgeMesh.cpp
    )


target_include_directories(mesh_project PRIVATE external/eigen)          
target_link_libraries(mesh_project polyscope) 

# KDTree benchmark
add_executable(benchmark_kdtree
    src/spatial/benchmark_kdtree.cpp
    src/spatial/KDTree.cpp
)
target_include_directories(benchmark_kdtree PRIVATE external/eigen)  

# BVH benchmark
add_executable(benchmark_bvh
    src/spatial/benchmark_bvh.cpp
    src/spatial/BVH.cpp
    src/HalfEdgeMesh.cpp
)
target_include_directories(benchmark_bvh PRIVATE external/eigen)                              

