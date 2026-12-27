/*
Visilib, an open source library for exact visibility computation.
Copyright(C) 2021 by Denis Haumont

This file is part of Visilib.

Visilib is free software : you can redistribute it and / or modify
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

#pragma once

#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

#include "visilib.h"
#include "geometry_mesh_description.h"
#include "geometry_occluder_set.h"
#include "helper_trace_log.h"
#include "silhouette_mesh_face.h"

namespace visilib
{
    /** @brief A monster case (VisibilityExactQueryConfiguration::monsterCaseFolder): a query that ran longer than
    monsterCaseSeconds, or split a cell deeper than monsterCaseDepth, written so that it can be replayed alone (the
    demo opens it, see DemoMonsterCase).

    Two files of one name in the folder, monster_<date>_<time>_<counter>:
    - a JSON object: "kind" visilib_monster_case, the trigger ("time" or "depth") with the time and the depth reached,
      the two polygons as the query was given them ("vertices0", "vertices1"), the name of the OBJ, its counts, and
      every field of the configuration (HelperTraceLog::writeConfiguration, the enumerations by name);
    - an OBJ of the occluder faces the query looked at: those of the shaft, with their neighbours across an edge. A
      shaft edge keeps its two faces, so that it is a silhouette edge, or not, as it was (a missing neighbour would make
      it a border edge). The neighbours lie outside the shaft, and their other edges are rejected there. One object
      per occluder with faces left (geometry_<id>), its faces in their order in the scene, only the vertices they use;
      the coordinates read back to the bit. The faces are those of the scene, not clipped nor snapped: the replay does
      it again with the same configuration. The faces left out of the occluders (GeometryOccluderSet::setExcludedFaces)
      are not written.*/
    class HelperMonsterCase
    {
    public:
        /** @brief Write the case in the folder of aConfiguration; returns the path of the JSON, empty when it could not
        be written (anError then says why). aTrigger is "time" or "depth", aSeconds the time of the query then, aDepth
        the deepest split reached. someShaftFaces holds, by occluder, the faces of the shaft (see
        GeometryFaceBvh::collectInShaft); empty, every face of the scene is written.*/
        static std::string write(const VisibilityExactQueryConfiguration& aConfiguration, const char* aTrigger, double aSeconds, size_t aDepth,
            const std::vector<float>& someVertices0, const std::vector<float>& someVertices1, GeometryOccluderSet* aScene,
            const std::vector<std::vector<uint32_t>>& someShaftFaces, std::string& anError)
        {
            std::error_code error;
            const std::filesystem::path folder(aConfiguration.monsterCaseFolder);
            std::filesystem::create_directories(folder, error);
            if (error)
            {
                anError = "cannot create the folder " + folder.string() + ": " + error.message();
                return std::string();
            }
            const std::string stem = getStem();
            const std::filesystem::path objPath = folder / (stem + ".obj");
            const std::filesystem::path jsonPath = folder / (stem + ".json");

            size_t geometryCount = 0;
            size_t faceCount = 0;
            if (!writeObj(objPath.string(), aScene, someShaftFaces, geometryCount, faceCount))
            {
                anError = "cannot write " + objPath.string();
                return std::string();
            }

            std::ofstream json(jsonPath.string(), std::ios::binary);
            if (!json)
            {
                anError = "cannot write " + jsonPath.string();
                return std::string();
            }
            json << "{\n  \"kind\": \"visilib_monster_case\",\n  \"version\": 1"
                << ",\n  \"trigger\": " << HelperTraceLog::quote(aTrigger)
                << ",\n  \"seconds\": " << HelperTraceLog::writeDouble(aSeconds)
                << ",\n  \"depth\": " << aDepth
                << ",\n  \"vertices0\": " << HelperTraceLog::writeFloats(someVertices0.data(), someVertices0.size())
                << ",\n  \"vertices1\": " << HelperTraceLog::writeFloats(someVertices1.data(), someVertices1.size())
                << ",\n  \"occluders\": " << HelperTraceLog::quote(objPath.filename().string())
                << ",\n  \"geometries\": " << geometryCount
                << ",\n  \"faces\": " << faceCount
                << ",\n  \"sceneFaces\": " << getFaceCount(aScene)
                << ",\n  \"configuration\": " << HelperTraceLog::writeConfiguration(aConfiguration)
                << "\n}\n";
            if (!json)
            {
                anError = "cannot write " + jsonPath.string();
                return std::string();
            }
            return jsonPath.string();
        }

    private:
        /* monster_YYYYMMDD_HHMMSS_<counter>: the counter keeps apart the cases of the threads of one bake. */
        static std::string getStem()
        {
            static std::atomic<uint64_t> sCounter(0);
            const std::time_t now = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
            std::tm local{};
#ifdef _WIN32
            localtime_s(&local, &now);
#else
            localtime_r(&now, &local);
#endif
            char buffer[32];
            std::strftime(buffer, sizeof(buffer), "%Y%m%d_%H%M%S", &local);
            return std::string("monster_") + buffer + "_" + std::to_string(sCounter++);
        }

        static size_t getFaceCount(GeometryOccluderSet* aScene)
        {
            size_t count = 0;
            for (size_t i = 0; aScene != nullptr && i < aScene->getOccluderCount(); i++)
            {
                count += aScene->getOccluder(i)->faceCount;
            }
            return count;
        }

        /* The faces of the occluder aGeometry to write: those of the shaft (all when someShaftFaces is empty) and their
        neighbours across an edge, without the faces left out, in the order of the scene. */
        static std::set<size_t> getFaces(GeometryOccluderSet* aScene, size_t aGeometry, const std::vector<std::vector<uint32_t>>& someShaftFaces)
        {
            std::set<size_t> faces;
            const std::vector<SilhouetteMeshFace>* connected = aScene->getOccluderConnectedFaces(aGeometry);
            const size_t count = aScene->getOccluder(aGeometry)->faceCount;
            auto isKept = [&](size_t aFace)
            {
                return aFace < count && (connected == nullptr || aFace >= connected->size() || !(*connected)[aFace].isExcluded());
            };
            if (someShaftFaces.empty())
            {
                for (size_t f = 0; f < count; f++)
                {
                    if (isKept(f))
                    {
                        faces.insert(f);
                    }
                }
                return faces;
            }
            if (aGeometry >= someShaftFaces.size())
            {
                return faces;
            }
            for (uint32_t f : someShaftFaces[aGeometry])
            {
                if (!isKept(f))
                {
                    continue;
                }
                faces.insert(f);
                if (connected == nullptr || f >= connected->size())
                {
                    continue;
                }
                const SilhouetteMeshFace& face = (*connected)[f];
                for (size_t i = 0; i < face.getVertexCount(); i++)
                {
                    const int neighbour = face.getNeighbours(i);
                    if (neighbour >= 0 && isKept(size_t(neighbour)))
                    {
                        faces.insert(size_t(neighbour));
                    }
                }
            }
            return faces;
        }

        static bool writeObj(const std::string& aPath, GeometryOccluderSet* aScene, const std::vector<std::vector<uint32_t>>& someShaftFaces,
            size_t& aGeometryCount, size_t& aFaceCount)
        {
            std::ofstream obj(aPath, std::ios::binary);
            if (!obj)
            {
                return false;
            }
            obj << "# visilib monster case: the occluder faces of the shaft and their neighbours (see HelperMonsterCase)\n";
            obj << std::setprecision(std::numeric_limits<float>::max_digits10);
            size_t written = 0; // the vertices written so far: the OBJ numbers them across the objects
            for (size_t g = 0; aScene != nullptr && g < aScene->getOccluderCount(); g++)
            {
                const std::set<size_t> faces = getFaces(aScene, g, someShaftFaces);
                const GeometryDiscreteMeshDescription* mesh = aScene->getOccluder(g);
                if (faces.empty() || mesh->vertexArray == nullptr)
                {
                    continue;
                }
                std::map<int, size_t> numbers; // the vertex of the mesh, by its number in the OBJ
                std::vector<std::vector<int>> indices;
                for (size_t f : faces)
                {
                    indices.push_back(mesh->getIndices(f));
                    for (int v : indices.back())
                    {
                        numbers.insert(std::make_pair(v, 0));
                    }
                }
                obj << "o geometry_" << g << "\n";
                for (auto& number : numbers)
                {
                    number.second = ++written;
                    const float* p = mesh->vertexArray + 3 * size_t(number.first);
                    obj << "v " << p[0] << " " << p[1] << " " << p[2] << "\n";
                }
                for (const std::vector<int>& face : indices)
                {
                    obj << "f";
                    for (int v : face)
                    {
                        obj << " " << numbers[v];
                    }
                    obj << "\n";
                }
                aGeometryCount++;
                aFaceCount += faces.size();
            }
            return bool(obj);
        }
    };
}
