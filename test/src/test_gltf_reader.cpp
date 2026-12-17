/*
Visilib, an open source library for exact visibility computation.
Copyright(C) 2021 by Denis Haumont

This file is part of Visilib.

Visilib is free software : you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

Visilib is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with Visilib. If not, see <http://www.gnu.org/licenses/>
*/

/* The glTF reader of the demo's occluders (DemoGltfReader).

- A small GLB built here, byte by byte: one mesh of three primitives (a non-indexed triangle, an indexed strip, and
  lines, left out), instanced by two nodes, one translated, the other below a rotated and scaled parent. The triangles
  and the vertices read must be those expected, exactly: the transforms are chosen exact in floats.
- The same file damaged (an accessor past its buffer view, an index past its vertices): the read fails, and the
  container is left as it was.
- Every description of the GLB format in demo/data/occluders whose model is there loads through
  DemoHelper::loadOccluders: at least one triangle, finite vertices, fitted to the unit box. The models are not in
  the repository: a description without its file is skipped, and so is a model above 50 MB, unless the environment
  variable VISILIB_TEST_LARGE_GLB is set. */

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "../demo/demo_helper.h"
#include "../demo/demo_gltf_reader.h"
#include "../demo/demo_occluders_scene.h"
#include "test_definition.h"
#include "helper_triangle_mesh.h"
#include "helper_triangle_mesh_container.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
    void appendU32(std::vector<unsigned char>& aBytes, uint32_t aValue)
    {
        for (int i = 0; i < 4; i++)
            aBytes.push_back((unsigned char)(aValue >> (8 * i)));   // little-endian
    }

    void appendFloats(std::vector<unsigned char>& aBytes, std::initializer_list<float> someValues)
    {
        for (float value : someValues)
        {
            unsigned char bytes[4];
            std::memcpy(bytes, &value, 4);
            aBytes.insert(aBytes.end(), bytes, bytes + 4);
        }
    }

    /* A GLB of aJson and aBinary: the header, then the JSON chunk padded with spaces, the binary chunk with zeros. */
    std::vector<unsigned char> makeGlb(std::string aJson, std::vector<unsigned char> aBinary)
    {
        while (aJson.size() % 4 != 0)
            aJson += ' ';
        while (aBinary.size() % 4 != 0)
            aBinary.push_back(0);
        std::vector<unsigned char> file;
        appendU32(file, 0x46546C67);   // glTF
        appendU32(file, 2);
        appendU32(file, uint32_t(12 + 8 + aJson.size() + 8 + aBinary.size()));
        appendU32(file, uint32_t(aJson.size()));
        appendU32(file, 0x4E4F534A);   // JSON
        file.insert(file.end(), aJson.begin(), aJson.end());
        appendU32(file, uint32_t(aBinary.size()));
        appendU32(file, 0x004E4942);   // BIN
        file.insert(file.end(), aBinary.begin(), aBinary.end());
        return file;
    }

    /* The buffer: a triangle (3 positions, byte 0), a strip (4 positions, byte 36), the strip's indices (byte 84). */
    std::vector<unsigned char> makeBuffer(uint16_t aLastIndex)
    {
        std::vector<unsigned char> buffer;
        appendFloats(buffer, { 0, 0, 0, 1, 0, 0, 0, 1, 0 });
        appendFloats(buffer, { 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 1 });
        const uint16_t indices[4] = { 0, 1, 2, aLastIndex };
        const unsigned char* bytes = reinterpret_cast<const unsigned char*>(indices);
        buffer.insert(buffer.end(), bytes, bytes + sizeof(indices));
        return buffer;
    }

    /* The scene: node 0 holds the mesh, moved by (10, 0, 0); node 1 turns half a turn about z and doubles, and its
    child node 2 holds the mesh, moved by (0, 0, 1). aStripCount is the vertex count of the strip's accessor. */
    std::string makeJson(int aStripCount)
    {
        return std::string(R"({"asset":{"version":"2.0"},"scene":0,"scenes":[{"nodes":[0,1]}],)")
            + R"("nodes":[{"mesh":0,"translation":[10,0,0]},{"rotation":[0,0,1,0],"scale":[2,2,2],"children":[2]},{"mesh":0,"translation":[0,0,1]}],)"
            + R"("meshes":[{"primitives":[{"attributes":{"POSITION":0}},{"attributes":{"POSITION":1},"indices":2,"mode":5},{"attributes":{"POSITION":0},"mode":1}]}],)"
            + R"("accessors":[{"bufferView":0,"byteOffset":0,"count":3,"componentType":5126,"type":"VEC3","min":[0,0,0],"max":[1,1,0]},)"
            + R"({"bufferView":0,"byteOffset":36,"count":)" + std::to_string(aStripCount) + R"(,"componentType":5126,"type":"VEC3","min":[0,0,1],"max":[1,1,1]},)"
            + R"({"bufferView":1,"count":4,"componentType":5123,"type":"SCALAR"}],)"
            + R"("bufferViews":[{"buffer":0,"byteOffset":0,"byteLength":84},{"buffer":0,"byteOffset":84,"byteLength":8}],)"
            + R"("buffers":[{"byteLength":92}]})";
    }

    std::string writeFile(const std::filesystem::path& aFolder, const char* aName, const std::vector<unsigned char>& aBytes)
    {
        const std::string path = (aFolder / aName).string();
        std::ofstream stream(path, std::ios::binary);
        stream.write(reinterpret_cast<const char*>(aBytes.data()), std::streamsize(aBytes.size()));
        return path;
    }

    bool sameMesh(const HelperTriangleMesh* aMesh, const std::vector<float>& someVertices, const std::vector<int>& someTriangles)
    {
        const std::vector<MathVector3f>& vertices = aMesh->getVertices();
        if (vertices.size() * 3 != someVertices.size() || aMesh->getIndices() != someTriangles)
            return false;
        for (size_t i = 0; i < vertices.size(); i++)
        {
            if (vertices[i].x != someVertices[3 * i] || vertices[i].y != someVertices[3 * i + 1] || vertices[i].z != someVertices[3 * i + 2])
                return false;
        }
        return true;
    }

#define GLTF_CHECK(condition) do { if (!(condition)) { aReason = std::string("glTF: ") + #condition; return false; } } while (0)

    bool checkBuiltFile(const std::filesystem::path& aFolder, std::string& aReason)
    {
        const std::string path = writeFile(aFolder, "instances.glb", makeGlb(makeJson(4), makeBuffer(3)));
        HelperTriangleMeshContainer container;
        DemoGltfReader::Statistics statistics;
        std::string error;
        if (!DemoGltfReader::read(path, &container, error, &statistics))
        {
            aReason = "glTF: the built file does not read: " + error;
            return false;
        }
        GLTF_CHECK(statistics.nodes == 3 && statistics.meshInstances == 2 && statistics.triangles == 6 && statistics.skippedPrimitives == 2);
        GLTF_CHECK(container.getGeometryCount() == 2);
        // the triangle, then the strip (its second triangle turned over), each mesh in world coordinates
        const std::vector<int> triangles = { 0, 1, 2, 3, 4, 5, 5, 4, 6 };
        GLTF_CHECK(sameMesh(container.getMeshArray()[0], { 10, 0, 0, 11, 0, 0, 10, 1, 0, 10, 0, 1, 11, 0, 1, 10, 1, 1, 11, 1, 1 }, triangles));
        // half a turn about z after doubling, after the move by (0, 0, 1): (x, y, z) -> (-2x, -2y, 2(z + 1))
        GLTF_CHECK(sameMesh(container.getMeshArray()[1], { 0, 0, 2, -2, 0, 2, 0, -2, 2, 0, 0, 4, -2, 0, 4, 0, -2, 4, -2, -2, 4 }, triangles));
        std::cout << "  built GLB: 3 nodes, 2 instances of one mesh, 6 triangles, 2 primitives of lines left out" << std::endl;
        return true;
    }

    bool checkDamagedFiles(const std::filesystem::path& aFolder, std::string& aReason)
    {
        const std::pair<const char*, std::vector<unsigned char>> damaged[] = {
            { "past_view.glb", makeGlb(makeJson(40), makeBuffer(3)) },    // the strip reads 40 positions from a view of 7
            { "past_vertices.glb", makeGlb(makeJson(4), makeBuffer(9)) }, // the strip names a 10th vertex of 4
        };
        for (const auto& file : damaged)
        {
            HelperTriangleMeshContainer container;
            container.add(new HelperTriangleMesh(std::vector<float>{ 0, 0, 0, 1, 0, 0, 0, 1, 0 }, std::vector<int>{ 0, 1, 2 }));
            std::string error;
            const bool read = DemoGltfReader::read(writeFile(aFolder, file.first, file.second), &container, error);
            if (read || error.empty() || container.getGeometryCount() != 1)
            {
                aReason = std::string("glTF: the damaged file ") + file.first + " was read, or changed the container";
                return false;
            }
            std::cout << "  " << file.first << ": refused (" << error << ")" << std::endl;
        }
        return true;
    }

    /* The models of the data folder: each GLB description whose file is there. */
    bool checkDataModels(std::string& aReason)
    {
        const bool large = std::getenv("VISILIB_TEST_LARGE_GLB") != nullptr;
        size_t loaded = 0;
        for (const DemoOccludersScene& scene : DemoOccludersScene::list(DemoOccludersScene::folder(), false))
        {
            if (scene.format != DemoOccludersScene::GLB)
                continue;
            std::error_code error;
            const std::string path = scene.geometryPath();
            if (!std::filesystem::exists(path, error))
            {
                std::cout << "  " << scene.stem << ": " << path << " is not there, skipped" << std::endl;
                continue;
            }
            if (!large && std::filesystem::file_size(path, error) > 50u * 1024u * 1024u)
            {
                std::cout << "  " << scene.stem << ": above 50 MB, skipped (set VISILIB_TEST_LARGE_GLB to read it)" << std::endl;
                continue;
            }
            const auto start = std::chrono::steady_clock::now();
            HelperTriangleMeshContainer* container = DemoHelper::loadOccluders(scene, 1.0f);
            const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            if (container == nullptr)
            {
                aReason = "glTF: " + scene.stem + " does not load";
                return false;
            }
            size_t triangles = 0;
            float lower[3] = { 1e30f, 1e30f, 1e30f }, upper[3] = { -1e30f, -1e30f, -1e30f };
            bool finite = true;
            for (const HelperTriangleMesh* mesh : container->getMeshArray())
            {
                triangles += mesh->getIndices().size() / 3;
                for (const MathVector3f& v : mesh->getVertices())
                {
                    const float p[3] = { v.x, v.y, v.z };
                    for (int k = 0; k < 3; k++)
                    {
                        finite = finite && std::isfinite(p[k]);
                        lower[k] = std::min(lower[k], p[k]);
                        upper[k] = std::max(upper[k], p[k]);
                    }
                }
            }
            const float extent = std::max(upper[0] - lower[0], std::max(upper[1] - lower[1], upper[2] - lower[2]));
            bool inside = true;
            for (int k = 0; k < 3; k++)
                inside = inside && lower[k] >= -0.5f - 1e-5f && upper[k] <= 0.5f + 1e-5f;
            const size_t meshes = container->getGeometryCount();
            delete container;
            if (triangles == 0 || !finite || !inside || std::fabs(extent - 1.0f) > 1e-4f)
            {
                aReason = "glTF: " + scene.stem + ": " + std::to_string(triangles) + " triangles, finite " + (finite ? "yes" : "no")
                    + ", extent " + std::to_string(extent) + ": not fitted to the unit box";
                return false;
            }
            // the triangles of the file, before the degenerate ones are dropped by the load
            HelperTriangleMeshContainer raw;
            DemoGltfReader::Statistics statistics;
            std::string readError;
            DemoGltfReader::read(path, &raw, readError, &statistics);
            std::cout << "  " << scene.stem << ": " << meshes << " meshes, " << triangles << " triangles (" << statistics.triangles
                      << " in the file, " << statistics.nodes << " nodes), " << seconds << " s" << std::endl;
            loaded++;
        }
        std::cout << "  " << loaded << " GLB model(s) of the data folder loaded" << std::endl;
        return true;
    }
}

bool GltfReaderTest(std::string& aReason)
{
    const std::filesystem::path folder = std::filesystem::temp_directory_path() / "visilib_gltf_test";
    std::filesystem::create_directories(folder);
    return checkBuiltFile(folder, aReason) && checkDamagedFiles(folder, aReason) && checkDataModels(aReason);
}
