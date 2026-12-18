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

#include <cstdint>
#include <memory>
#include <vector>

#include "math_vector_3.h"
#include "helper_triangle_mesh_container.h"

namespace visilibDemo
{
    /* A triangle of the scene of the scene rendering mode: its mesh (the geometry id of the occluder set), its face in
    the mesh, and its vertices, as positions and as indices of the mesh (two triangles sharing an edge share its two
    vertex indices, as the occluder set reads the adjacency). */
    struct DemoSceneTriangle
    {
        size_t geometryId = 0;
        size_t face = 0;
        visilib::MathVector3d vertices[3];
        int indices[3] = { 0, 0, 0 };

        /* The normal of the winding (vertices 0, 1, 2), not normalized: twice the area. */
        visilib::MathVector3d getAreaNormal() const;
    };

    /* The triangles of a scene in one global order, mesh by mesh, face by face: the bake, its file and the renderer all
    index them so. */
    class DemoSceneTriangles
    {
    public:
        void build(const visilib::HelperTriangleMeshContainer& aContainer);

        size_t size() const { return mTriangles.size(); }
        const DemoSceneTriangle& operator[](size_t i) const { return mTriangles[i]; }
        const std::vector<DemoSceneTriangle>& getTriangles() const { return mTriangles; }

        /* The global index of the face aFace of the mesh aGeometryId. */
        size_t getIndex(size_t aGeometryId, size_t aFace) const { return mFirst[aGeometryId] + aFace; }

        /* The first triangle of each mesh, and one past the last after them (mesh m: [first[m], first[m + 1])). */
        const std::vector<size_t>& getFirst() const { return mFirst; }

        /* Whether a mesh is closed (every edge shared by exactly two of its triangles) and wound outward (a positive
        volume): only the front side of its triangles can be seen and lit. */
        bool isClosedOutward(size_t aGeometryId) const { return mClosedOutward[aGeometryId] != 0; }

    private:
        std::vector<DemoSceneTriangle> mTriangles;
        std::vector<size_t> mFirst;
        std::vector<char> mClosedOutward;
    };

    /* A receiver of the bake: one query from the light to its polygon, whose split tree lights the triangles of the
    patch. The polygon must be convex and planar (a query's receiver), and it must hold its triangles: the tree lights
    the points of the polygon only.
    - EXACT: the polygon is the union of its triangles (a triangle, or coplanar triangles whose union is convex), so the
      tree lights them exactly.
    A later kind (a proxy plane for the triangles of a silhouette) will light them by another rule: the renderer asks
    the patch, and neither the bake nor its file depend on the kind. */
    struct DemoReceiverPatch
    {
        enum Kind : uint8_t
        {
            EXACT,
            KIND_COUNT
        };
        Kind kind = EXACT;
        std::vector<visilib::MathVector3d> polygon;   /* counterclockwise about normal */
        std::vector<size_t> triangles;                /* the global indices of the triangles it lights (none for the ground) */
        visilib::MathVector3d normal = visilib::MathVector3d(0, 0, 1);   /* of unit length, the side its triangles face */
        bool ground = false;                          /* the ground of the lighting layout: lit, occludes nothing */
        bool oneSided = false;                        /* only the side of normal is seen (a closed mesh wound outward, the ground) */
    };

    /* How the triangles of the scene are grouped into receivers. */
    class DemoReceiverGrouping
    {
    public:
        enum Type
        {
            PER_TRIANGLE,      /* one patch per triangle */
            PLANAR_PATCHES,    /* the edge-adjacent coplanar triangles of a mesh, as long as their union stays convex */
            TYPE_COUNT
        };

        virtual ~DemoReceiverGrouping() = default;

        /* The patches of the triangles, appended to somePatches: every triangle in exactly one patch. */
        virtual void build(const DemoSceneTriangles& someTriangles, std::vector<DemoReceiverPatch>& somePatches) const = 0;

        /* The name of the grouping, stored in the bake file. */
        virtual const char* getName() const = 0;

        /* The grouping of aType; aMaximumEdge > 0 keeps every edge of the planar patches under it (see
        DemoPlanarPatchGrouping), 0 for no limit. */
        static std::unique_ptr<DemoReceiverGrouping> create(Type aType, double aMaximumEdge = 0.0);
        static const char* typeName(Type aType);

        /* The patch of a convex polygon: its normal, the polygon made counterclockwise about it. False when degenerate. */
        static bool makePatch(const std::vector<visilib::MathVector3d>& aPolygon, DemoReceiverPatch& aPatch);
        /* A convex polygon (counterclockwise about aNormal, of unit length) cut into tiles: the squares of side aSize of
        a grid of its plane, each clipped to the polygon, the slivers (area below 1e-9 of a square) left out. Each tile
        is convex and counterclockwise about aNormal; together they cover the polygon. False, and no tile, when the
        grid would have more than aMaximumTiles squares. */
        static bool splitPolygon(const std::vector<visilib::MathVector3d>& aPolygon, const visilib::MathVector3d& aNormal, double aSize,
            std::vector<std::vector<visilib::MathVector3d>>& someTiles, size_t aMaximumTiles = 1000000);
        /* The convex hull of points of a plane, counterclockwise about its normal aNormal (of unit length), without
        collinear vertices. */
        static std::vector<visilib::MathVector3d> getPlanarHull(const std::vector<visilib::MathVector3d>& somePoints, const visilib::MathVector3d& aNormal);
        /* Two unit vectors u, v of the plane of aNormal (of unit length), with u x v = aNormal. */
        static void getBasis(const visilib::MathVector3d& aNormal, visilib::MathVector3d& u, visilib::MathVector3d& v);
    };

    class DemoPerTriangleGrouping : public DemoReceiverGrouping
    {
    public:
        void build(const DemoSceneTriangles& someTriangles, std::vector<DemoReceiverPatch>& somePatches) const override;
        const char* getName() const override { return "per triangle"; }
    };

    /* Coplanar, same-facing, edge-adjacent triangles of a mesh, grown greedily from a seed: a neighbour joins when the
    2D convex hull of the patch with it has the area of their triangles (to a relative 1e-6: the scene is turned in
    floats, so coplanar faces are coplanar to the float rounding). The polygon is that hull, without collinear vertices,
    its vertices those of the triangles. With a maximum edge, a neighbour joins only when no edge of the grown hull is
    longer than it (the split scene: its triangles are not merged back into large receivers). */
    class DemoPlanarPatchGrouping : public DemoReceiverGrouping
    {
    public:
        explicit DemoPlanarPatchGrouping(double aMaximumEdge = 0.0) : mMaximumEdge(aMaximumEdge) {}
        void build(const DemoSceneTriangles& someTriangles, std::vector<DemoReceiverPatch>& somePatches) const override;
        const char* getName() const override { return "planar patches"; }

        /* The relative tolerance of the coplanarity and the convexity tests. */
        static constexpr double cTolerance = 1e-6;
    private:
        double mMaximumEdge = 0.0;   /* 0: no limit */
    };
}
