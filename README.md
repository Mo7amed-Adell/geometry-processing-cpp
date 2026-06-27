A geometry processing engine built from scratch in C++ implementing core mesh data structures, differential geometry algorithms, spatial acceleration structures, and a mesh repair pipeline.

Built as a portfolio project targeting industrial 3D geometry processing 

i dived into computational geometry because i spent alot of time learning c++ and i also loved 3d math so i decided to make a project that combines both so i learned computational geometry main concepts  and decided to make this project to try to implement these concepts 

that is far near a production tool ofcourse .The goal was to understand and implement the fundamental algorithms of geometry processing from the ground up, and that goal was fully achieved.


---

## Demo

| Broken Mesh | Repaired Mesh |
|-------------|---------------|
| ![Broken mesh with holes and flipped faces](images/broken_mesh.png) | ![Repaired mesh after pipeline](images/repaired_mesh.png) |

**Side by side comparison (edges visible):**

![Before and after repair](images/side_by_side.png)

**Interactive GUI with repair stats:**


---

## What it does

The repair pipeline takes a broken mesh — the kind produced by AI 3D generators, mesh scanners, or bad CAD exports — and outputs a clean, printable mesh:

```
broken_mesh.obj → [merge duplicates → fix orientations → fill holes] → repaired_mesh.obj
```

Problems it detects and fixes:
- **Holes** — missing faces leaving open boundaries
- **Duplicate vertices** — two vertices at the same position causing connectivity splits
- **Inconsistent face orientations** — flipped normals, inside-out meshes

Problems it detects and reports:
- **Non-manifold edges** — edges shared by more than 2 faces
- **Non-manifold vertices** — bowtie configurations

---

## Architecture

### — Half-Edge Mesh
The core data structure. Every edge is represented as two directed half-edges, each storing pointers to its twin, next, face, and vertex. This enables O(1) adjacency traversal for all mesh operations.

- `HalfEdge`, `HEVertex`, `HEFace` structs
- One-ring neighbor traversal
- Boundary loop detection
- Manifold validation

### — Discrete Differential Geometry
Geometric quantities computed directly on the mesh:

- Cotangent Laplacian (sparse matrix via Eigen)
- Mean curvature via Laplace-Beltrami operator
- Gaussian curvature via angle defect
- Area-weighted vertex normals


### — Spatial Data Structures
Both structures built from scratch with benchmarks comparing against brute force:

**KD-Tree**
- k-nearest neighbor and radius search
- Used in `mergeDuplicateVertices` for proximity queries

**BVH (Bounding Volume Hierarchy)**
- Surface area heuristic (SAH) splitting
- Möller–Trumbore ray-triangle intersection
- Closest point on mesh query

**Benchmark results:**

![KD-Tree benchmark](images/kdtree_benchmark.png)
![BVH benchmark](images/bvh_benchmark.png)

### — Mesh Processing Algorithms
- Laplacian smoothing and Taubin smoothing (volume-preserving)
- Edge flip, split, and collapse (with manifold validity checks)
- Isotropic remeshing (Botsch-Kobbelt algorithm)

### — Mesh Repair Pipeline
- `mergeDuplicateVertices` — KD-tree radius search, epsilon from bounding box diagonal
- `fixFaceOrientations` — BFS flood fill for local consistency + signed volume check for globally inside-out meshes
- `fillAllHoles` — ear clipping triangulation with convexity and angle scoring

---

## Build

**Dependencies:**
- [Eigen](https://eigen.tuxfamily.org/) — linear algebra
- [Polyscope](https://polyscope.run/) — visualization and GUI
- CMake 3.10+, C++17, MSVC or GCC

**Steps:**
```bash
git clone https://github.com/Mo7amed-Adell/geometry-processing-cpp
cd geometry-processing-cpp
cmake -B build
cmake --build build
```

Run the main app:
```bash
./build/Debug/mesh_project.exe
```



Run benchmarks:
```bash
./build/Debug/benchmark_kdtree.exe bunny.obj
./build/Debug/benchmark_bvh.exe bunny.obj
```

> The benchmarks use the Stanford Bunny mesh. Download `bun_zipper.ply` from the [Stanford 3D Scanning Repository](http://graphics.stanford.edu/data/3Dscanrep/), convert it to OBJ using MeshLab or Blender, and rename it `bunny.obj`. Place it in the same directory as the executable before running the benchmarks.

---

## Usage
1.Place your OBJ files in the same directory as the executable
2. Launch the app
3. Enter the path to your OBJ file in the Load panel
4. Click **Load**
5. Click **Run Diagnosis** to see detected issues
6. Click **Run Full Repair Pipeline** to repair
7. Click **Export OBJ** to save the repaired mesh

---


