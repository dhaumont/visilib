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
#include <map>
#include <utility>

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

        /* The convex hull of the points, counterclockwise (Andrew's monotone chain), without the vertices whose turn
        is below aCollinear (collinear ones). */
        std::vector<PlanePoint> getConvexHull(std::vector<PlanePoint> somePoints, double aCollinear)
        {
            std::sort(somePoints.begin(), somePoints.end(), [](const PlanePoint& a, const PlanePoint& b)
            {
                return a.u < b.u || (a.u == b.u && a.v < b.v);
            });
            if (somePoints.size() < 3)
                return somePoints;
            std::vector<PlanePoint> hull(2 * somePoints.size());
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
            return hull;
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

        /* Two unit vectors u, v with u x v = n (n of unit length). */
        void getBasis(const MathVector3d& n, MathVector3d& u, MathVector3d& v)
        {
            const MathVector3d other = std::fabs(n.x) < 0.9 ? MathVector3d(1, 0, 0) : MathVector3d(0, 1, 0);
            u = MathVector3d::cross(other, n);
            u.normalize();
            v = MathVector3d::cross(n, u);
        }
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
        for (size_t id = 0; id < meshes.size(); id++)
        {
            mFirst.push_back(mTriangles.size());
            const std::vector<MathVector3f>& vertices = meshes[id]->getVertices();
            const std::vector<int>& indices = meshes[id]->getIndices();
            // the directed edges: closed and consistently wound when each one is met once, its reverse once
            std::map<std::pair<int, int>, int> edges;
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
                    edges[std::make_pair(indices[3 * f + k], indices[3 * f + (k + 1) % 3])]++;
                }
                volume += triangle.vertices[0].dot(MathVector3d::cross(triangle.vertices[1], triangle.vertices[2]));
                mTriangles.push_back(triangle);
            }
            bool closed = !edges.empty();
            for (const auto& edge : edges)
            {
                const auto reverse = edges.find(std::make_pair(edge.first.second, edge.first.first));
                if (edge.second != 1 || reverse == edges.end() || reverse->second != 1)
                {
                    closed = false;
                    break;
                }
            }
            mClosedOutward.push_back(closed && volume > 0.0 ? 1 : 0);
        }
        mFirst.push_back(mTriangles.size());
    }

    std::unique_ptr<DemoReceiverGrouping> DemoReceiverGrouping::create(Type aType)
    {
        if (aType == PLANAR_PATCHES)
            return std::make_unique<DemoPlanarPatchGrouping>();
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
        for (size_t mesh = 0; mesh + 1 < first.size(); mesh++)
        {
            const size_t begin = first[mesh], end = first[mesh + 1];
            if (begin == end)
                continue;
            // the size of the mesh, for the tolerances; the triangles sharing each edge
            MathVector3d lower = someTriangles[begin].vertices[0], upper = lower;
            std::map<std::pair<int, int>, std::vector<size_t>> edges;
            for (size_t t = begin; t < end; t++)
            {
                for (int k = 0; k < 3; k++)
                {
                    const MathVector3d& p = someTriangles[t].vertices[k];
                    lower = MathVector3d(std::min(lower.x, p.x), std::min(lower.y, p.y), std::min(lower.z, p.z));
                    upper = MathVector3d(std::max(upper.x, p.x), std::max(upper.y, p.y), std::max(upper.z, p.z));
                    const int a = someTriangles[t].indices[k], b = someTriangles[t].indices[(k + 1) % 3];
                    edges[std::make_pair(std::min(a, b), std::max(a, b))].push_back(t);
                }
            }
            const double scale = std::max(1e-30, (upper - lower).getNorm());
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
                std::vector<PlanePoint> hull = getConvexHull({ project(seedTriangle.vertices[0]), project(seedTriangle.vertices[1]), project(seedTriangle.vertices[2]) }, collinear);
                double area = seedArea;
                std::vector<size_t> members = { seed };
                std::vector<size_t> front = { seed };
                while (!front.empty())
                {
                    const size_t current = front.back();
                    front.pop_back();
                    for (int k = 0; k < 3; k++)
                    {
                        const int a = someTriangles[current].indices[k], b = someTriangles[current].indices[(k + 1) % 3];
                        for (size_t next : edges[std::make_pair(std::min(a, b), std::max(a, b))])
                        {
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
                            std::vector<PlanePoint> points = hull;
                            for (int j = 0; j < 3; j++)
                                points.push_back(project(candidate.vertices[j]));
                            std::vector<PlanePoint> grown = getConvexHull(points, collinear);
                            if (std::fabs(getArea(grown) - (area + candidateArea)) > cTolerance * (area + candidateArea))
                                continue;
                            hull = grown;
                            area += candidateArea;
                            taken[next - begin] = 1;
                            members.push_back(next);
                            front.push_back(next);
                        }
                    }
                }
                std::vector<MathVector3d> polygon;
                for (const PlanePoint& p : hull)
                    polygon.push_back(p.vertex);
                DemoReceiverPatch patch;
                if (!makePatch(polygon, patch))
                    continue;
                std::sort(members.begin(), members.end());
                patch.triangles = members;
                patch.oneSided = oneSided;
                somePatches.push_back(patch);
            }
        }
    }
}
