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

#include "demo_scene_receivers.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

using namespace visilib;

namespace visilibDemo
{
    namespace
    {
        /* A 2D point of a plane, and the 3D vertex it is the projection of. */
        struct PlanePoint
        {
            double u = 0.0, v = 0.0;
            MathVector3d vertex;
        };

        double cross2(const PlanePoint& o, const PlanePoint& a, const PlanePoint& b)
        {
            return (a.u - o.u) * (b.v - o.v) - (a.v - o.v) * (b.u - o.u);
        }

        /* The edges of the triangles of a mesh, with the corners they start from: corner k of triangle f, 3 f + k, starts
        the edge to corner k + 1. In one array, by the lowest vertex of the edge, then by the other one, then by corner:
        a few millions of edges cost a sort of some entries per vertex, and no allocation each. */
        class EdgeTable
        {
        public:
            struct Entry
            {
                int vertex;        /* the highest vertex of the edge */
                uint32_t corner;

                bool operator<(const Entry& anOther) const
                {
                    return vertex < anOther.vertex || (vertex == anOther.vertex && corner < anOther.corner);
                }
            };

            EdgeTable(const DemoSceneTriangle* someTriangles, size_t aCount)
            {
                int last = -1;
                for (size_t f = 0; f < aCount; f++)
                    for (int k = 0; k < 3; k++)
                        last = std::max(last, someTriangles[f].indices[k]);
                mFirst.assign(size_t(last + 1) + 1, 0);
                for (size_t f = 0; f < aCount; f++)
                    for (int k = 0; k < 3; k++)
                        mFirst[size_t(getLowest(someTriangles[f], k)) + 1]++;
                for (size_t v = 1; v < mFirst.size(); v++)
                    mFirst[v] += mFirst[v - 1];
                mEntries.resize(3 * aCount);
                std::vector<uint32_t> next(mFirst.begin(), mFirst.end() - 1);
                for (size_t f = 0; f < aCount; f++)
                    for (int k = 0; k < 3; k++)
                    {
                        const DemoSceneTriangle& triangle = someTriangles[f];
                        mEntries[next[size_t(getLowest(triangle, k))]++] = { std::max(triangle.indices[k], triangle.indices[(k + 1) % 3]), uint32_t(3 * f + size_t(k)) };
                    }
                for (size_t v = 0; v + 1 < mFirst.size(); v++)
                    std::sort(mEntries.begin() + mFirst[v], mEntries.begin() + mFirst[v + 1]);
            }

            /* The corners that start the edge of a and b, either way: [first, second). */
            std::pair<const Entry*, const Entry*> find(int a, int b) const
            {
                const size_t lowest = size_t(std::min(a, b));
                const int highest = std::max(a, b);
                const Entry* const end = mEntries.data() + mFirst[lowest + 1];
                const Entry* const begin = std::lower_bound(mEntries.data() + mFirst[lowest], end, Entry{ highest, 0 });
                const Entry* last = begin;
                while (last != end && last->vertex == highest)
                    last++;
                return { begin, last };
            }

            /* Whether each directed edge is met once, and its reverse once: closed and consistently wound. someTriangles
            are those of the constructor. */
            bool isClosed(const DemoSceneTriangle* someTriangles) const
            {
                for (size_t v = 0; v + 1 < mFirst.size(); v++)
                {
                    for (size_t i = mFirst[v]; i < mFirst[v + 1];)
                    {
                        // an edge from a vertex to itself is its own reverse
                        const size_t count = mEntries[i].vertex == int(v) ? 1 : 2;
                        size_t end = i + 1;
                        while (end < mFirst[v + 1] && mEntries[end].vertex == mEntries[i].vertex)
                            end++;
                        if (end - i != count || (count == 2 && getStart(someTriangles, mEntries[i]) == getStart(someTriangles, mEntries[i + 1])))
                            return false;
                        i = end;
                    }
                }
                return !mEntries.empty();
            }

        private:
            static int getLowest(const DemoSceneTriangle& aTriangle, int k)
            {
                return std::min(aTriangle.indices[k], aTriangle.indices[(k + 1) % 3]);
            }

            static int getStart(const DemoSceneTriangle* someTriangles, const Entry& anEntry)
            {
                return someTriangles[anEntry.corner / 3].indices[anEntry.corner % 3];
            }

            std::vector<uint32_t> mFirst;    /* the first entry of each lowest vertex, and one past the last */
            std::vector<Entry> mEntries;
        };

        /* The convex hull of the points, counterclockwise (Andrew's monotone chain), without the vertices whose turn
        is below aCollinear (collinear ones). The points are sorted; the hull is written to hull, whose memory is reused. */
        void getConvexHull(std::vector<PlanePoint>& somePoints, double aCollinear, std::vector<PlanePoint>& hull)
        {
            std::sort(somePoints.begin(), somePoints.end(), [](const PlanePoint& a, const PlanePoint& b)
            {
                return a.u < b.u || (a.u == b.u && a.v < b.v);
            });
            if (somePoints.size() < 3)
            {
                hull = somePoints;
                return;
            }
            hull.resize(2 * somePoints.size());
            size_t k = 0;
            for (size_t i = 0; i < somePoints.size(); i++)
            {
                while (k >= 2 && cross2(hull[k - 2], hull[k - 1], somePoints[i]) <= aCollinear)
                    k--;
                hull[k++] = somePoints[i];
            }
            for (size_t i = somePoints.size() - 1, lower = k + 1; i > 0; i--)
            {
                while (k >= lower && cross2(hull[k - 2], hull[k - 1], somePoints[i - 1]) <= aCollinear)
                    k--;
                hull[k++] = somePoints[i - 1];
            }
            hull.resize(k - 1);
        }

        double getArea(const std::vector<PlanePoint>& aPolygon)
        {
            double area = 0.0;
            for (size_t i = 0; i < aPolygon.size(); i++)
            {
                const PlanePoint& a = aPolygon[i];
                const PlanePoint& b = aPolygon[(i + 1) % aPolygon.size()];
                area += a.u * b.v - a.v * b.u;
            }
            return 0.5 * area;
        }

        void getBasis(const MathVector3d& n, MathVector3d& u, MathVector3d& v)
        {
            DemoReceiverGrouping::getBasis(n, u, v);
        }

        /* Whether an edge of the polygon is longer than aMaximum (0: no limit). */
        bool hasLongEdge(const std::vector<PlanePoint>& aPolygon, double aMaximum)
        {
            if (!(aMaximum > 0.0))
                return false;
            const double limit2 = aMaximum * aMaximum * (1.0 + 1e-9);
            for (size_t i = 0; i < aPolygon.size(); i++)
            {
                const PlanePoint& a = aPolygon[i];
                const PlanePoint& b = aPolygon[(i + 1) % aPolygon.size()];
                if ((b.u - a.u) * (b.u - a.u) + (b.v - a.v) * (b.v - a.v) > limit2)
                    return true;
            }
            return false;
        }
    }

    void DemoReceiverGrouping::getBasis(const MathVector3d& n, MathVector3d& u, MathVector3d& v)
    {
        const MathVector3d other = std::fabs(n.x) < 0.9 ? MathVector3d(1, 0, 0) : MathVector3d(0, 1, 0);
        u = MathVector3d::cross(other, n);
        u.normalize();
        v = MathVector3d::cross(n, u);
    }

    std::vector<MathVector3d> DemoReceiverGrouping::getPlanarHull(const std::vector<MathVector3d>& somePoints, const MathVector3d& aNormal)
    {
        MathVector3d u, v;
        getBasis(aNormal, u, v);
        std::vector<PlanePoint> points;
        double extent = 0.0;
        for (const MathVector3d& p : somePoints)
        {
            PlanePoint point;
            point.u = p.dot(u);
            point.v = p.dot(v);
            point.vertex = p;
            points.push_back(point);
            extent = std::max(extent, std::max(std::fabs(point.u), std::fabs(point.v)));
        }
        std::vector<PlanePoint> planeHull;
        getConvexHull(points, 1e-12 * extent * extent, planeHull);
        std::vector<MathVector3d> hull;
        for (const PlanePoint& p : planeHull)
            hull.push_back(p.vertex);
        return hull;
    }

    bool DemoReceiverGrouping::splitPolygon(const std::vector<MathVector3d>& aPolygon, const MathVector3d& aNormal, double aSize,
        std::vector<std::vector<MathVector3d>>& someTiles, size_t aMaximumTiles)
    {
        someTiles.clear();
        if (aPolygon.size() < 3 || !(aSize > 0.0))
            return false;
        MathVector3d u, v;
        getBasis(aNormal, u, v);
        const double offset = aNormal.dot(aPolygon[0]);
        std::vector<PlanePoint> polygon;
        double u0 = std::numeric_limits<double>::max(), v0 = u0, u1 = -u0, v1 = -u0;
        for (const MathVector3d& p : aPolygon)
        {
            PlanePoint point;
            point.u = p.dot(u);
            point.v = p.dot(v);
            polygon.push_back(point);
            u0 = std::min(u0, point.u);
            u1 = std::max(u1, point.u);
            v0 = std::min(v0, point.v);
            v1 = std::max(v1, point.v);
        }
        const double columns = std::max(1.0, std::ceil((u1 - u0) / aSize)), rows = std::max(1.0, std::ceil((v1 - v0) / aSize));
        if (columns * rows > double(aMaximumTiles))
            return false;
        // a square clipped to each edge of the convex polygon in turn (Sutherland-Hodgman)
        auto clip = [&polygon](std::vector<PlanePoint> aSubject)
        {
            for (size_t i = 0; i < polygon.size() && !aSubject.empty(); i++)
            {
                const PlanePoint& a = polygon[i];
                const PlanePoint& b = polygon[(i + 1) % polygon.size()];
                auto side = [&a, &b](const PlanePoint& p) { return (b.u - a.u) * (p.v - a.v) - (b.v - a.v) * (p.u - a.u); };
                std::vector<PlanePoint> kept;
                for (size_t j = 0; j < aSubject.size(); j++)
                {
                    const PlanePoint& p = aSubject[j];
                    const PlanePoint& q = aSubject[(j + 1) % aSubject.size()];
                    const double sp = side(p), sq = side(q);
                    if (sp >= 0.0)
                        kept.push_back(p);
                    if ((sp >= 0.0) != (sq >= 0.0))
                    {
                        const double t = sp / (sp - sq);
                        PlanePoint x;
                        x.u = p.u + t * (q.u - p.u);
                        x.v = p.v + t * (q.v - p.v);
                        kept.push_back(x);
                    }
                }
                aSubject.swap(kept);
            }
            return aSubject;
        };
        const double sliver = 1e-9 * aSize * aSize;
        for (int j = 0; j < int(rows); j++)
        {
            for (int i = 0; i < int(columns); i++)
            {
                // the last column and row end on the polygon's extent
                const double ua = u0 + i * aSize, ub = i + 1 == int(columns) ? u1 : u0 + (i + 1) * aSize;
                const double va = v0 + j * aSize, vb = j + 1 == int(rows) ? v1 : v0 + (j + 1) * aSize;
                std::vector<PlanePoint> square(4);
                square[0].u = ua; square[0].v = va;
                square[1].u = ub; square[1].v = va;
                square[2].u = ub; square[2].v = vb;
                square[3].u = ua; square[3].v = vb;
                const std::vector<PlanePoint> tile = clip(square);
                if (tile.size() < 3 || !(getArea(tile) > sliver))
                    continue;
                std::vector<MathVector3d> points;
                for (const PlanePoint& p : tile)
                    points.push_back(aNormal * offset + u * p.u + v * p.v);
                someTiles.push_back(points);
            }
        }
        return true;
    }

    MathVector3d DemoSceneTriangle::getAreaNormal() const
    {
        return MathVector3d::cross(vertices[1] - vertices[0], vertices[2] - vertices[0]);
    }

    void DemoSceneTriangles::build(const HelperTriangleMeshContainer& aContainer)
    {
        mTriangles.clear();
        mFirst.clear();
        mClosedOutward.clear();
        const std::vector<HelperTriangleMesh*>& meshes = aContainer.getMeshArray();
        size_t count = 0;
        for (const HelperTriangleMesh* mesh : meshes)
            count += mesh->getIndices().size() / 3;
        mTriangles.reserve(count);
        for (size_t id = 0; id < meshes.size(); id++)
        {
            mFirst.push_back(mTriangles.size());
            const std::vector<MathVector3f>& vertices = meshes[id]->getVertices();
            const std::vector<int>& indices = meshes[id]->getIndices();
            double volume = 0.0;
            for (size_t f = 0; 3 * f + 2 < indices.size(); f++)
            {
                DemoSceneTriangle triangle;
                triangle.geometryId = id;
                triangle.face = f;
                for (int k = 0; k < 3; k++)
                {
                    triangle.indices[k] = indices[3 * f + k];
                    { const MathVector3f& p = vertices[size_t(triangle.indices[k])]; triangle.vertices[k] = MathVector3d(p.x, p.y, p.z); }
                }
                volume += triangle.vertices[0].dot(MathVector3d::cross(triangle.vertices[1], triangle.vertices[2]));
                mTriangles.push_back(triangle);
            }
            bool closedOutward = false;
            if (volume > 0.0)
            {
                const DemoSceneTriangle* const first = mTriangles.data() + mFirst.back();
                closedOutward = EdgeTable(first, mTriangles.size() - mFirst.back()).isClosed(first);
            }
            mClosedOutward.push_back(closedOutward ? 1 : 0);
        }
        mFirst.push_back(mTriangles.size());
    }

    std::unique_ptr<DemoReceiverGrouping> DemoReceiverGrouping::create(Type aType, double aMaximumEdge)
    {
        if (aType == PLANAR_PATCHES)
            return std::make_unique<DemoPlanarPatchGrouping>(aMaximumEdge);
        return std::make_unique<DemoPerTriangleGrouping>();
    }

    const char* DemoReceiverGrouping::typeName(Type aType)
    {
        return aType == PLANAR_PATCHES ? "Planar patches" : "Per triangle";
    }

    bool DemoReceiverGrouping::makePatch(const std::vector<MathVector3d>& aPolygon, DemoReceiverPatch& aPatch)
    {
        // Newell's normal: twice the area along the normal
        MathVector3d normal(0, 0, 0);
        double size = 0.0;
        for (size_t i = 0; i < aPolygon.size(); i++)
        {
            const MathVector3d& a = aPolygon[i];
            const MathVector3d& b = aPolygon[(i + 1) % aPolygon.size()];
            normal += MathVector3d::cross(a, b);
            size = std::max(size, (b - a).getNorm());
        }
        const double length = normal.getNorm();
        if (aPolygon.size() < 3 || !(length > 1e-12 * size * size))
            return false;
        aPatch.polygon = aPolygon;
        aPatch.normal = normal * (1.0 / length);
        return true;
    }

    void DemoPerTriangleGrouping::build(const DemoSceneTriangles& someTriangles, std::vector<DemoReceiverPatch>& somePatches) const
    {
        for (size_t t = 0; t < someTriangles.size(); t++)
        {
            const DemoSceneTriangle& triangle = someTriangles[t];
            DemoReceiverPatch patch;
            if (!makePatch({ triangle.vertices[0], triangle.vertices[1], triangle.vertices[2] }, patch))
                continue;
            patch.triangles.push_back(t);
            patch.oneSided = someTriangles.isClosedOutward(triangle.geometryId);
            somePatches.push_back(patch);
        }
    }

    void DemoPlanarPatchGrouping::build(const DemoSceneTriangles& someTriangles, std::vector<DemoReceiverPatch>& somePatches) const
    {
        const std::vector<size_t>& first = someTriangles.getFirst();
        // of a patch, kept from one to the next for their memory
        std::vector<PlanePoint> points, hull, grown;
        std::vector<size_t> members, front;
        for (size_t mesh = 0; mesh + 1 < first.size(); mesh++)
        {
            const size_t begin = first[mesh], end = first[mesh + 1];
            if (begin == end)
                continue;
            // the size of the mesh, for the tolerances; the triangles sharing each edge
            const EdgeTable edges(&someTriangles[begin], end - begin);
            GeometryAABBd box(someTriangles[begin].vertices[0]);
            for (size_t t = begin; t < end; t++)
            {
                for (int k = 0; k < 3; k++)
                    box.grow(someTriangles[t].vertices[k]);
            }
            const double scale = std::max(1e-30, box.getDiagonal());
            const bool oneSided = someTriangles.isClosedOutward(mesh);

            std::vector<char> taken(end - begin, 0);
            for (size_t seed = begin; seed < end; seed++)
            {
                if (taken[seed - begin])
                    continue;
                taken[seed - begin] = 1;
                const DemoSceneTriangle& seedTriangle = someTriangles[seed];
                MathVector3d normal = seedTriangle.getAreaNormal();
                const double seedArea = 0.5 * normal.getNorm();
                if (!(seedArea > 1e-12 * scale * scale))
                {
                    // a degenerate triangle: no receiver of its own, nothing joins it
                    continue;
                }
                normal = normal * (1.0 / (2.0 * seedArea));
                const double offset = normal.dot(seedTriangle.vertices[0]);
                MathVector3d u, v;
                getBasis(normal, u, v);
                auto project = [&](const MathVector3d& p)
                {
                    PlanePoint point;
                    point.u = p.dot(u);
                    point.v = p.dot(v);
                    point.vertex = p;
                    return point;
                };
                const double collinear = 1e-9 * scale * scale;
                points.assign({ project(seedTriangle.vertices[0]), project(seedTriangle.vertices[1]), project(seedTriangle.vertices[2]) });
                getConvexHull(points, collinear, hull);
                double area = seedArea;
                members.assign(1, seed);
                front.assign(1, seed);
                while (!front.empty())
                {
                    const size_t current = front.back();
                    front.pop_back();
                    for (int k = 0; k < 3; k++)
                    {
                        const auto shared = edges.find(someTriangles[current].indices[k], someTriangles[current].indices[(k + 1) % 3]);
                        for (const EdgeTable::Entry* entry = shared.first; entry != shared.second; entry++)
                        {
                            const size_t next = begin + entry->corner / 3;
                            if (taken[next - begin])
                                continue;
                            const DemoSceneTriangle& candidate = someTriangles[next];
                            MathVector3d candidateNormal = candidate.getAreaNormal();
                            const double candidateArea = 0.5 * candidateNormal.getNorm();
                            if (!(candidateArea > 1e-12 * scale * scale) || candidateNormal.dot(normal) < (1.0 - cTolerance) * 2.0 * candidateArea)
                                continue;
                            bool coplanar = true;
                            for (int j = 0; j < 3; j++)
                                coplanar = coplanar && std::fabs(normal.dot(candidate.vertices[j]) - offset) <= cTolerance * scale;
                            if (!coplanar)
                                continue;
                            // convex: the hull of the union has the area of the triangles
                            points = hull;
                            for (int j = 0; j < 3; j++)
                                points.push_back(project(candidate.vertices[j]));
                            getConvexHull(points, collinear, grown);
                            if (std::fabs(getArea(grown) - (area + candidateArea)) > cTolerance * (area + candidateArea))
                                continue;
                            // the split scene: no receiver longer than the split
                            if (hasLongEdge(grown, mMaximumEdge))
                                continue;
                            hull.swap(grown);
                            area += candidateArea;
                            taken[next - begin] = 1;
                            members.push_back(next);
                            front.push_back(next);
                        }
                    }
                }
                std::vector<MathVector3d> polygon;
                polygon.reserve(hull.size());
                for (const PlanePoint& p : hull)
                    polygon.push_back(p.vertex);
                DemoReceiverPatch patch;
                if (!makePatch(polygon, patch))
                    continue;
                std::sort(members.begin(), members.end());
                patch.triangles = members;
                patch.oneSided = oneSided;
                somePatches.push_back(std::move(patch));
            }
        }
    }
}
