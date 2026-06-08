# Mesh Project

This is a C++ mesh processing project. The main goal of the project is to load triangle meshes, build useful mesh data structures, and run geometry processing operations on them.

Right now the project works with simple OBJ files and uses a half-edge mesh structure to store connectivity. I also use Eigen for the math side and Polyscope to visualize the meshes and the results.

## Description

The project started as a way to understand how triangle meshes are represented and processed. Instead of only storing vertices and faces, I implemented a half-edge mesh so it is easier to move around the mesh, find neighboring vertices, detect boundary edges, and compute geometric values.

The project also includes spatial data structures like a KD-tree and a BVH. These are useful for faster nearest-neighbor queries, radius searches, ray intersection, and closest-point queries.

## Implemented Features

1. Loading triangle OBJ meshes.
2. Basic triangle mesh storage with vertices and faces.
3. Half-edge mesh construction.
4. One-ring vertex neighbor queries.
5. Face queries around a vertex.
6. Boundary edge detection.
7. Basic non-manifold edge and vertex detection.
8. Face normal and vertex normal computation.
9. Face area computation.
10. Cotangent weight computation.
11. Laplacian matrix construction.
12. Mean curvature computation.
13. Gaussian curvature computation.
14. Laplacian smoothing.
15. Taubin smoothing.
16. Polyscope visualization for meshes and scalar quantities.
17. KD-tree implementation for k-nearest-neighbor search.
18. KD-tree radius search.
19. KD-tree benchmark against brute force search.
20. BVH implementation for triangle meshes.
21. BVH closest-point queries.
22. BVH ray intersection support.
23. BVH benchmark against brute force closest-point search.

## Features I Still Want To Implement

There are still features I want to add and improve. The project is not finished yet, and some parts are still more like experiments than final tools.

1. Better OBJ loading, including support for more face formats.
2. More reliable boundary loop detection.
3. Better handling of non-manifold meshes.
4. Mesh simplification.
5. Mesh subdivision.
6. Mesh parameterization.
7. Curvature-based mesh analysis tools.
8. More smoothing options and better comparison between them.
9. Better visualization controls in Polyscope.
10. More tests for the mesh operations.
11. Cleaner benchmark output.
12. A better way to load different mesh files from the program.

## Build

The project uses CMake and C++17. It also includes external dependencies for Eigen and Polyscope.

Basic build steps:

```bash
cmake -S . -B build
cmake --build build
```

The main executable is `mesh_project`. There are also separate benchmark executables for the KD-tree and BVH.

## Running

The main program currently loads `sphere_ico.obj` and shows the original, noisy, Laplacian-smoothed, and Taubin-smoothed versions in Polyscope.

The BVH benchmark uses `bunny.obj` by default unless another OBJ file path is passed to it.

## Final Goal

At the end, I want this project to be a small mesh processing engine that can load meshes, analyze their geometry, edit or smooth them, and use acceleration structures to make geometric queries faster.
