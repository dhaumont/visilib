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

#pragma once

#include "visilib.h"
#include "demo_helper.h"
#include "math_vector_3.h"
#include "helper_triangle_mesh_container.h"

namespace visilibDemo
{
    /* Triangles with a color per vertex: three floats each, for both arrays. */
    struct DemoColoredTriangles
    {
        std::vector<float> vertices;
        std::vector<float> colors;
    };

    class DemoDebugVisualisationGl
    {
    public:
        static size_t drawAperture(const float size, const visilib::MathVector3f& position );
        static size_t draw(const visilib::GeometryAABBf& aabb);
        static size_t drawPolygonEdges(const std::vector<float>& vertices);
        static size_t drawPolygonPoints(const std::vector<float>& vertices);
        static size_t drawPolygon(const std::vector<float>& vertices);
        static size_t drawScene(const visilib::HelperTriangleMeshContainer& aScene);
        static size_t drawMesh(const visilib::GeometryTriangleMeshDescription& aMesh);
        static size_t drawLines(const visilib::GeometryTriangleMeshDescription& info);
        static size_t drawRemovedEdges(const visilib::HelperVisualDebugger* debugger);
        static size_t drawTriangles(const visilib::GeometryTriangleMeshDescription& info);
        static size_t drawColoredTriangles(const DemoColoredTriangles& someTriangles);

        static size_t display(visilib::HelperVisualDebugger* debugger, const visilib::HelperTriangleMeshContainer& aScene, const std::vector<float>& v0, const std::vector<float>& v1, visilib::VisibilityResult result, const DemoDisplayOptions& options, float aApertureSize, const std::vector<visilib::ShadowDiscontinuityTrace>& someTraces, bool aCullSceneBackFaces = false, bool aDrawReceiver = true,
                              const visilib::MathMatrix4f* aSceneTransform = nullptr, const DemoColoredTriangles* aSceneColors = nullptr);
        static const int cGridHalfCells = 5;   /**< the grid spans this many cells on each side of the origin */
        /** @brief The floor and the cell size of the grid (drawGridAndAxes): aSceneFloor is the lowest height of the
        occluders (FLT_MAX without any). The grid spans cGridHalfCells cells each side of the origin, the axes as far. */
        static void getGrid(float aSceneFloor, const std::vector<float>& v0, const std::vector<float>& v1, float& aFloor, float& aCell);
        static void drawGridAndAxes(const visilib::HelperTriangleMeshContainer& aScene, const std::vector<float>& v0, const std::vector<float>& v1, const DemoDisplayOptions& options);
        static void drawShadowDiscontinuities(const std::vector<visilib::ShadowDiscontinuityTrace>& someTraces, const std::vector<float>& v0, const std::vector<float>& v1, const DemoDisplayOptions& options);
    };
}
