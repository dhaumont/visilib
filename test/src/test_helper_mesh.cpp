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
vertices), and the triangles kept stay whole. */

#include <iostream>
#include <string>
#include <vector>

#include "test_definition.h"
#include "helper_triangle_mesh.h"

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

bool HelperTriangleMeshTest(std::string& aReason)
{
    return check("the last triangle flat", { 0, 1, 2, 2, 1, 0, 3, 4, 5 }, { 0, 1, 2, 2, 1, 0 }, aReason)
        && check("the first and the last flat", { 3, 4, 5, 0, 1, 2, 0, 6, 1 }, { 0, 1, 2 }, aReason)
        && check("flat triangles in a row", { 0, 1, 2, 3, 4, 5, 4, 5, 3, 5, 3, 4, 1, 2, 0 }, { 0, 1, 2, 1, 2, 0 }, aReason)
        && check("a single flat triangle", { 3, 4, 5 }, {}, aReason)
        && check("a single triangle", { 0, 1, 2 }, { 0, 1, 2 }, aReason)
        && check("every triangle flat", { 3, 4, 5, 0, 6, 1 }, {}, aReason);
}
