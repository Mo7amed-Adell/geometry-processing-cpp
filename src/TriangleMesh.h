#pragma once
#include <vector>
#include <string>

struct Vertex {
    float x, y, z;
};

struct Face {
    int v0, v1, v2;
};

class TriangleMesh {
public:
    std::vector<Vertex> vertices;
    std::vector<Face> faces;

    bool loadOBJ(const std::string& filename);
    void printStats();
};
