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

/* HelperTriangleMesh::removeDegeneratedTriangles: every flat triangle goes, wherever it is in the mesh (the last one
was never checked), a mesh of a single triangle is read through its indices (it was read as the first three
vertices), and the triangles kept stay whole.

HelperSyntheticMeshBuilder::splitLongEdges: no edge left over the limit, the area and the winding of the mesh kept, a
closed mesh still closed (each edge in two triangles, once each way), a limit over every edge leaving the mesh as it
was. */

#include <iostream>
#include <string>
#include <vector>

#include "test_definition.h"
#include "helper_triangle_mesh.h"
#include "helper_synthetic_mesh_builder.h"

#include <cmath>
#include <map>

using namespace visilib;

namespace
{
    /* The vertices: 0, 1, 2 a right triangle; 3, 4, 5 on one line (flat); 6 a copy of 0. */
    const std::vector<float> cVertices = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 2, 0, 0, 3, 0, 0, 0 };

    bool check(const char* aName, const std::vector<int>& someTriangles, const std::vector<int>& someExpected, std::string& aReason)
    {
        HelperTriangleMesh mesh(cVertices, someTriangles);
        mesh.removeDegeneratedTriangles(1e-6f);
        if (mesh.getIndices() != someExpected)
        {
            std::string kept;
            for (int index : mesh.getIndices())
                kept += std::to_string(index) + " ";
            aReason = std::string("removeDegeneratedTriangles, ") + aName + ": kept " + (kept.empty() ? "nothing" : kept);
            return false;
        }
        std::cout << "  " << aName << ": " << someExpected.size() / 3 << " of " << someTriangles.size() / 3 << " triangles kept" << std::endl;
        return true;
    }
}

namespace
{
    MathVector3d toDouble(const MathVector3f& v) { return MathVector3d(v.x, v.y, v.z); }

    /* The sum of the area normals (twice the area along each axis, as wound) and the total area. */
    void measure(const std::vector<int>& someIndices, const std::vector<MathVector3f>& someVertices, MathVector3d& aNormal, double& anArea, double& aLongest)
    {
        aNormal = MathVector3d(0, 0, 0);
        anArea = 0.0;
        aLongest = 0.0;
        for (size_t t = 0; t + 2 < someIndices.size(); t += 3)
        {
            const MathVector3d a = toDouble(someVertices[size_t(someIndices[t])]);
            const MathVector3d b = toDouble(someVertices[size_t(someIndices[t + 1])]);
            const MathVector3d c = toDouble(someVertices[size_t(someIndices[t + 2])]);
            const MathVector3d n = MathVector3d::cross(b - a, c - a);
            aNormal += n;
            anArea += 0.5 * n.getNorm();
            aLongest = std::max(aLongest, std::max((b - a).getNorm(), std::max((c - b).getNorm(), (a - c).getNorm())));
        }
    }

    /* Each directed edge once, and its reverse once: a closed, consistently wound mesh. */
    bool isClosed(const std::vector<int>& someIndices)
    {
        std::map<std::pair<int, int>, int> edges;
        for (size_t t = 0; t + 2 < someIndices.size(); t += 3)
            for (int k = 0; k < 3; k++)
                edges[std::make_pair(someIndices[t + k], someIndices[t + (k + 1) % 3])]++;
        for (const auto& edge : edges)
        {
            const auto reverse = edges.find(std::make_pair(edge.first.second, edge.first.first));
            if (edge.second != 1 || reverse == edges.end() || reverse->second != 1)
                return false;
        }
        return true;
    }

    bool checkSplit(const char* aName, std::vector<int> someIndices, std::vector<MathVector3f> someVertices, float aLimit, bool aClosed, std::string& aReason)
    {
        MathVector3d normalBefore, normalAfter;
        double areaBefore, areaAfter, longestBefore, longestAfter;
        measure(someIndices, someVertices, normalBefore, areaBefore, longestBefore);
        const std::vector<int> indicesBefore = someIndices;
        const bool complete = HelperSyntheticMeshBuilder::splitLongEdges(someIndices, someVertices, aLimit);
        measure(someIndices, someVertices, normalAfter, areaAfter, longestAfter);
        const double scale = std::max(1e-30, areaBefore);
        std::string problem;
        if (!complete)
            problem = "stopped before the end";
        else if (longestAfter > aLimit * (1.0 + 1e-6))
            problem = "an edge of " + std::to_string(longestAfter) + " over the limit";
        else if (std::fabs(areaAfter - areaBefore) > 1e-5 * scale || (normalAfter - normalBefore).getNorm() > 1e-5 * scale)
            problem = "the area or the winding changed";
        else if (aClosed && !isClosed(someIndices))
            problem = "no longer closed";
        else if (longestBefore <= aLimit && someIndices != indicesBefore)
            problem = "changed with every edge under the limit";
        if (!problem.empty())
        {
            aReason = std::string("splitLongEdges, ") + aName + ": " + problem;
            return false;
        }
        std::cout << "  split " << aName << ": " << indicesBefore.size() / 3 << " -> " << someIndices.size() / 3 << " triangles, longest edge "
                  << longestBefore << " -> " << longestAfter << std::endl;
        return true;
    }

    bool checkSplits(std::string& aReason)
    {
        std::vector<int> cube;
        std::vector<MathVector3f> cubeVertices;
        HelperSyntheticMeshBuilder::generateCube(cube, cubeVertices);
        const std::vector<MathVector3f> thin = { MathVector3f(0, 0, 0), MathVector3f(10, 0, 0), MathVector3f(0, 0.3f, 0) };
        // a quad of a long and a short triangle sharing an edge: only some edges too long
        const std::vector<MathVector3f> mixed = { MathVector3f(0, 0, 0), MathVector3f(1, 0, 0), MathVector3f(1, 1, 0), MathVector3f(0, 1, 0), MathVector3f(4, 0.5f, 0) };
        return checkSplit("a long thin triangle", { 0, 1, 2 }, thin, 1.0f, false, aReason)
            && checkSplit("a unit cube", cube, cubeVertices, 0.3f, true, aReason)
            && checkSplit("a unit cube, finely", cube, cubeVertices, 0.05f, true, aReason)
            && checkSplit("a mesh partly too long", { 0, 1, 2, 0, 2, 3, 1, 4, 2 }, mixed, 1.2f, false, aReason)
            && checkSplit("a limit over every edge", cube, cubeVertices, 2.0f, true, aReason);
    }
}

bool HelperTriangleMeshTest(std::string& aReason)
{
    return checkSplits(aReason)
        && check("the last triangle flat", { 0, 1, 2, 2, 1, 0, 3, 4, 5 }, { 0, 1, 2, 2, 1, 0 }, aReason)
        && check("the first and the last flat", { 3, 4, 5, 0, 1, 2, 0, 6, 1 }, { 0, 1, 2 }, aReason)
        && check("flat triangles in a row", { 0, 1, 2, 3, 4, 5, 4, 5, 3, 5, 3, 4, 1, 2, 0 }, { 0, 1, 2, 1, 2, 0 }, aReason)
        && check("a single flat triangle", { 3, 4, 5 }, {}, aReason)
        && check("a single triangle", { 0, 1, 2 }, { 0, 1, 2 }, aReason)
        && check("every triangle flat", { 3, 4, 5, 0, 6, 1 }, {}, aReason);
}
