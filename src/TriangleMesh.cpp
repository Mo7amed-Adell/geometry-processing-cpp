#include "TriangleMesh.h"
#include <fstream>
#include <sstream>
#include <iostream>

bool TriangleMesh::loadOBJ(const std::string& filename)
{
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Could not open file: " << filename << std::endl;
        return false;
    }

    std::string line;
    while (std::getline(file, line)) {
        std::istringstream ss(line);
        std::string prefix;
        ss >> prefix;

        if (prefix == "v") {
            // read a vertex
            Vertex v;
            ss >> v.x >> v.y >> v.z;
            vertices.push_back(v);
        }
        else if (prefix == "f") {
            // read a face
            Face f;
            ss >> f.v0 >> f.v1 >> f.v2;
            // OBJ indices start at 1, we want 0
            f.v0--; f.v1--; f.v2--;
            faces.push_back(f);
        }
    }

    return true;
}

void TriangleMesh::printStats()
{
    std::cout << "Vertices: " << vertices.size() << std::endl;
    std::cout << "Faces: " << faces.size() << std::endl;
}

