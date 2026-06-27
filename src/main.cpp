#include <iostream>
#include <string>
#include "HalfEdgeMesh.h"
#include "polyscope/polyscope.h"
#include "polyscope/surface_mesh.h"
#include "imgui.h"
#include "spatial/BVH.h"

// global state
HalfEdgeMesh mesh;
bool meshLoaded = false;
bool meshRepaired = false;
char objPath[256] = "sphere_broken.obj";
static int smoothingIterations = 0;
static float smoothingLambda = 0.5f;
std::vector<std::array<int, 3>> originalFaceVertices;
std::vector<HEVertex> originalVertices;
std::vector<HEFace> originalFaces;

int holesFound = 0;
int verticesMerged = 0;
int facesFlipped = 0;
int totalErrors = 0;

void registerBrokenMesh() {
    std::vector<std::array<float, 3>> positions;
    for (auto& v : mesh.vertices)
        positions.push_back({ v.x - 2.0f, v.y, v.z });
    std::vector<std::array<int, 3>> faces;
    for (auto& fv : mesh.faceVertices)
        faces.push_back({ fv[0], fv[1], fv[2] });
    polyscope::registerSurfaceMesh("Original (broken)", positions, faces);
}

void registerRepairedMesh() {
    std::vector<std::array<float, 3>> positions;
    for (auto& v : mesh.vertices)
        positions.push_back({ v.x + 2.0f, v.y, v.z });
    std::vector<std::array<int, 3>> faces;
    for (int i = 0; i < (int)mesh.faces.size(); i++) {
        if (mesh.faces[i].halfedge == -1) continue;
        faces.push_back(mesh.faceVertices[i]);
    }
    polyscope::registerSurfaceMesh("Repaired", positions, faces);
}

void guiCallback() {
    ImGui::SetNextWindowSize(ImVec2(320, 500), ImGuiCond_FirstUseEver);
    ImGui::Begin("Mesh Repair Pipeline");

    // ---- LOAD ----
    ImGui::SeparatorText("Load Mesh");
    ImGui::InputText("OBJ Path", objPath, sizeof(objPath));
    if (ImGui::Button("Load", ImVec2(-1, 0))) {
        mesh = HalfEdgeMesh();
        meshLoaded = false;
        meshRepaired = false;
        holesFound = 0;
        verticesMerged = 0;
        facesFlipped = 0;
        if (mesh.loadOBJ(objPath)) {
            mesh.buildHalfEdges();
            int boundaryCount = 0;
            for (auto& he : mesh.halfedges) {
                if (he.twin == -1) boundaryCount++;
            }
             originalFaceVertices = mesh.faceVertices;
             originalVertices = mesh.vertices;
             originalFaces = mesh.faces;
            meshLoaded = true;
            registerBrokenMesh();
            polyscope::view::resetCameraToHomeView();
        }
        else {
            ImGui::OpenPopup("Load Error");
        }
    }
    if (ImGui::BeginPopup("Load Error")) {
        ImGui::Text("Failed to load OBJ file.");
        if (ImGui::Button("OK")) ImGui::CloseCurrentPopup();
        ImGui::EndPopup();
    }

    if (!meshLoaded) {
        ImGui::End();
        return;
    }

    // ---- MESH INFO ----
    ImGui::SeparatorText("Mesh Info");
    ImGui::Text("Vertices : %d", (int)mesh.vertices.size());
    ImGui::Text("Faces    : %d", (int)mesh.faces.size());
    ImGui::Text("HalfEdges: %d", (int)mesh.halfedges.size());

    // ---- DIAGNOSE ----
    ImGui::SeparatorText("Diagnose");
    if (ImGui::Button("Run Diagnosis", ImVec2(-1, 0))) {
        mesh.detectBoundaryLoops();
        holesFound = (int)mesh.boundaryLoops.size();
        totalErrors = 0;
        for (int i = 0; i < (int)mesh.halfedges.size(); i++) {
            if (mesh.halfedges[i].face == -1) continue;
            if (mesh.halfedges[i].vertex < 0 || mesh.halfedges[i].vertex >= (int)mesh.vertices.size()) totalErrors++;
            if (mesh.halfedges[i].next < 0 || mesh.halfedges[i].next >= (int)mesh.halfedges.size()) totalErrors++;
            if (mesh.halfedges[i].face < 0 || mesh.halfedges[i].face >= (int)mesh.faces.size()) totalErrors++;
        }
    }
    ImGui::Text("Holes found     : %d", holesFound);
    ImGui::Text("Topology errors : %d", totalErrors);

    // ---- REPAIR ----
    ImGui::SeparatorText("Repair");
    

    if (ImGui::Button("Run Full Repair Pipeline", ImVec2(-1, 0))) {
        mesh.faceVertices = originalFaceVertices;
        mesh.vertices = originalVertices;
        mesh.faces = originalFaces;
        mesh.buildHalfEdges();
        mesh.mergeDuplicateVertices();
      
        verticesMerged = 0;
        for (auto& v : mesh.vertices) if (!v.deleted) verticesMerged++;
        verticesMerged = (int)mesh.vertices.size() - verticesMerged;

        mesh.fixFaceOrientations();
        facesFlipped = mesh.lastFlipCount;

        mesh.fillAllHoles();
        if (smoothingIterations > 0)
            mesh.smoothLaplacian(smoothingIterations, (double)smoothingLambda);
        mesh.detectBoundaryLoops();
        holesFound = (int)mesh.boundaryLoops.size();

        

        
      

     




        meshRepaired = true;
        registerRepairedMesh();
    }

    // ---- STATS ----
    if (meshRepaired) {
        ImGui::SeparatorText("Repair Stats");
        ImGui::Text("Vertices merged : %d", verticesMerged);
        ImGui::Text("Holes filled    : %d", holesFound);
        ImGui::Text("Faces flipped   : %d", facesFlipped);
    }

    // ---- EXPORT ----
    if (meshRepaired) {
        ImGui::SeparatorText("Export");
        if (ImGui::Button("Export OBJ", ImVec2(-1, 0))) {
            mesh.exportOBJ("repaired.obj");
            ImGui::OpenPopup("Exported");
        }
        if (ImGui::BeginPopup("Exported")) {
            ImGui::Text("Saved to repaired.obj");
            if (ImGui::Button("OK")) ImGui::CloseCurrentPopup();
            ImGui::EndPopup();
        }
    }

    ImGui::End();
}

int main()
{
    polyscope::init();
    polyscope::state::userCallback = guiCallback;
    polyscope::show();
    return 0;
}