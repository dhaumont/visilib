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

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include "visilib.h"
#include "geometry_occluder_set.h"
#include "math_plane_3.h"
#include "math_vector_3.h"
#include "visibility_lazy_tree.h"

namespace visilib
{
    /** @brief The occluders of a lazy tree: the faces of a prepared occluder set that may block the lines between two
    polygons, or come near one, cut by the planes that bound these lines.

    A face crossed by the line of a segment beyond its ends does not block the segment, but the tree decides on lines:
    the part of a face behind the planes of the two ends is cut away, as VisibilityExactQuery_::clipOccluderFaces does for
    the exact queries. The set is only read: several threads may share it.*/
    class VisibilityLazyOccluders
    {
    public:
        /** @brief The part of a face in front of the cutting planes, and the line of each of its edges (from vertex i to
        the next one): that of the edge of the face it comes from, or its own along a cutting plane.*/
        struct Polygon
        {
            std::vector<MathVector3d> vertices;
            std::vector<std::pair<MathVector3d, MathVector3d>> lines;
            std::vector<int> origins;      /**< @brief Edge i is the whole edge origins[i] of the face (from its vertex k to the next), or -1: a part of one, or a cut*/
            GeometryFaceBvh::Face face{};  /**< @brief The face it comes from*/
        };

        /** @brief The planes around the lines from a polygon to another (a segment or a point will do), of unit normal,
        dot >= 0 inside: those through a vertex of one and an edge of the other leaving both on one side. Whatever the
        winding of the polygons.*/
        static std::vector<MathPlane3d> getShaftPlanes(const std::vector<MathVector3d>& aPolygon0, const std::vector<MathVector3d>& aPolygon1)
        {
            std::vector<MathPlane3d> planes;
            addShaftPlanes(aPolygon0, aPolygon1, planes);
            addShaftPlanes(aPolygon1, aPolygon0, planes);
            return planes;
        }

        /** @brief Give aVisitor(polygon) the faces that may block a segment between two polygons, someShaftPlanes the planes
        around these segments (getShaftPlanes), cut to the front of someCuts (planes of unit normal, dot >= 0 kept).*/
        template <class Visitor>
        static void collectInShaft(GeometryOccluderSet& aScene, const std::vector<MathPlane3d>& someShaftPlanes, const std::vector<MathPlane3d>& someCuts, Visitor&& aVisitor)
        {
            std::vector<MathPlane3d> planes = someShaftPlanes;
            planes.insert(planes.end(), someCuts.begin(), someCuts.end());
            const double tolerance = getTolerance(aScene);
            Polygon polygon;
            aScene.getFaceBvh().collectInShaft(planes, [&](const GeometryFaceBvh::Face& aFace)
            {
                if (clip(aScene, aFace, someCuts, tolerance, polygon) && !isOutside(polygon.vertices, someShaftPlanes, tolerance))
                {
                    aVisitor(polygon);
                }
            });
        }

        /** @brief Give aVisitor(polygon) the faces nearer than aRadius to the convex polygon aSurface, cut to the front of
        someCuts. A few farther ones may come too.*/
        template <class Visitor>
        static void collectAround(GeometryOccluderSet& aScene, const std::vector<MathVector3d>& aSurface, double aRadius, const std::vector<MathPlane3d>& someCuts, Visitor&& aVisitor)
        {
            if (aSurface.empty())
            {
                return;
            }
            const double tolerance = getTolerance(aScene);
            MathVector3d lower = aSurface[0], upper = aSurface[0], center(0, 0, 0);
            for (const MathVector3d& p : aSurface)
            {
                lower = MathVector3d(std::min(lower.x, p.x), std::min(lower.y, p.y), std::min(lower.z, p.z));
                upper = MathVector3d(std::max(upper.x, p.x), std::max(upper.y, p.y), std::max(upper.z, p.z));
                center += p;
            }
            center = center * (1.0 / double(aSurface.size()));
            double size = 0.0;
            for (const MathVector3d& p : aSurface)
            {
                size = std::max(size, (p - center).getNorm());
            }
            const double margin = aRadius + tolerance;
            const MathVector3d grow(margin, margin, margin);
            Polygon polygon;
            aScene.getFaceBvh().collect(convert<MathVector3f>(lower - grow), convert<MathVector3f>(upper + grow), [&](const GeometryFaceBvh::Face& aFace)
            {
                if (clip(aScene, aFace, someCuts, tolerance, polygon) && getDistance(polygon.vertices, center) <= size + margin)
                {
                    aVisitor(polygon);
                }
            });
        }

        /** @brief The distance under which a point of the scene is on a plane: the scene is in floats.*/
        static double getTolerance(GeometryOccluderSet& aScene)
        {
            return 1e-6 * std::max(aScene.getExtent(), 1e-30);
        }

        /** @brief The distance from a point to a convex polygon.*/
        static double getDistance(const std::vector<MathVector3d>& aPolygon, const MathVector3d& x)
        {
            MathVector3d normal(0, 0, 0);
            for (size_t i = 1; i + 1 < aPolygon.size(); i++)
            {
                normal += MathVector3d::cross(aPolygon[i] - aPolygon[0], aPolygon[i + 1] - aPolygon[0]);
            }
            const double length = normal.getNorm();
            bool inside = length > 0.0;
            double nearest = -1.0;
            for (size_t i = 0; i < aPolygon.size(); i++)
            {
                const MathVector3d& a = aPolygon[i];
                const MathVector3d edge = aPolygon[(i + 1) % aPolygon.size()] - a;
                const double squared = edge.dot(edge);
                const double s = squared > 0.0 ? std::max(0.0, std::min(1.0, (x - a).dot(edge) / squared)) : 0.0;
                const double distance = (a + edge * s - x).getNorm();
                nearest = nearest < 0.0 ? distance : std::min(nearest, distance);
                inside = inside && MathVector3d::cross(edge, x - a).dot(normal) >= 0.0;
            }
            return inside ? std::fabs(normal.dot(x - aPolygon[0])) / length : nearest;
        }

    private:
        static void addShaftPlanes(const std::vector<MathVector3d>& somePoints, const std::vector<MathVector3d>& aPolygon, std::vector<MathPlane3d>& somePlanes)
        {
            const size_t count = aPolygon.size();
            for (size_t e = 0; e < count && count > 1; e++)
            {
                if (count == 2 && e == 1)
                {
                    break;   // a segment has one edge
                }
                const MathVector3d& a = aPolygon[e];
                const MathVector3d& b = aPolygon[(e + 1) % count];
                for (const MathVector3d& p : somePoints)
                {
                    MathVector3d normal = MathVector3d::cross(b - a, p - a);
                    const double length = normal.getNorm();
                    const double size = std::max((b - a).getNorm(), (p - a).getNorm());
                    if (!(length > 1e-12 * size * size))
                    {
                        continue;
                    }
                    normal = normal * (1.0 / length);
                    const double offset = normal.dot(a);
                    double lowest = 0.0, highest = 0.0;
                    for (const std::vector<MathVector3d>* points : { &somePoints, &aPolygon })
                    {
                        for (const MathVector3d& x : *points)
                        {
                            const double distance = normal.dot(x) - offset;
                            lowest = std::min(lowest, distance);
                            highest = std::max(highest, distance);
                        }
                    }
                    const double tolerance = 1e-9 * size;
                    if (lowest >= -tolerance)
                    {
                        somePlanes.push_back(MathPlane3d(normal, -offset));
                    }
                    else if (highest <= tolerance)
                    {
                        somePlanes.push_back(MathPlane3d(normal * -1.0, offset));
                    }
                }
            }
        }

        static bool isOutside(const std::vector<MathVector3d>& aPolygon, const std::vector<MathPlane3d>& somePlanes, double aTolerance)
        {
            for (const MathPlane3d& plane : somePlanes)
            {
                bool outside = true;
                for (const MathVector3d& v : aPolygon)
                {
                    outside = outside && plane.dot(v) < -aTolerance;
                }
                if (outside)
                {
                    return true;
                }
            }
            return false;
        }

        /** @brief Cut a face to the front of the planes: false when nothing is left. A face on a plane, within the
        tolerance, is behind it.*/
        static bool clip(GeometryOccluderSet& aScene, const GeometryFaceBvh::Face& aFace, const std::vector<MathPlane3d>& someCuts, double aTolerance, Polygon& aPolygon)
        {
            const SilhouetteMeshFace& face = (*aScene.getOccluderConnectedFaces(aFace.geometryId))[aFace.face];
            aPolygon.vertices.clear();
            aPolygon.lines.clear();
            aPolygon.origins.clear();
            aPolygon.face = aFace;
            if (face.isExcluded())
            {
                return false;
            }
            const size_t count = face.getVertexCount();
            for (size_t i = 0; i < count; i++)
            {
                aPolygon.vertices.push_back(convert<MathVector3d>(face.getVertex(i)));
            }
            for (size_t i = 0; i < count; i++)
            {
                aPolygon.lines.push_back(std::make_pair(aPolygon.vertices[i], aPolygon.vertices[(i + 1) % count]));
                aPolygon.origins.push_back(int(i));
            }
            std::vector<double> distances;
            for (const MathPlane3d& plane : someCuts)
            {
                distances.clear();
                bool front = false, behind = false;
                for (const MathVector3d& v : aPolygon.vertices)
                {
                    double d = plane.dot(v);
                    if (std::fabs(d) <= aTolerance)
                    {
                        d = 0.0;
                    }
                    distances.push_back(d);
                    front = front || d > 0.0;
                    behind = behind || d < 0.0;
                }
                if (!front)
                {
                    return false;
                }
                if (!behind)
                {
                    continue;
                }
                Polygon kept;
                const size_t n = aPolygon.vertices.size();
                const MathVector3d nowhere(0, 0, 0);
                for (size_t i = 0; i < n; i++)
                {
                    const size_t j = (i + 1) % n;
                    const MathVector3d& a = aPolygon.vertices[i];
                    const MathVector3d& b = aPolygon.vertices[j];
                    const double da = distances[i], db = distances[j];
                    // the edge leaving a vertex on the plane toward its back, or cut on its way out, runs along the plane:
                    // its line is made below
                    if (da >= 0.0)
                    {
                        kept.vertices.push_back(a);
                        kept.lines.push_back(da == 0.0 && db < 0.0 ? std::make_pair(nowhere, nowhere) : aPolygon.lines[i]);
                        // whole only when its other end is kept too
                        kept.origins.push_back(db >= 0.0 ? aPolygon.origins[i] : -1);
                    }
                    if ((da > 0.0 && db < 0.0) || (da < 0.0 && db > 0.0))
                    {
                        kept.vertices.push_back(a + (b - a) * (da / (da - db)));
                        kept.lines.push_back(da > 0.0 ? std::make_pair(nowhere, nowhere) : aPolygon.lines[i]);
                        kept.origins.push_back(-1);
                    }
                }
                for (size_t i = 0; i < kept.vertices.size(); i++)
                {
                    if ((kept.lines[i].second - kept.lines[i].first).isZero(0.0))
                    {
                        kept.lines[i] = std::make_pair(kept.vertices[i], kept.vertices[(i + 1) % kept.vertices.size()]);
                    }
                }
                if (kept.vertices.size() < 3)
                {
                    return false;
                }
                aPolygon.vertices.swap(kept.vertices);
                aPolygon.lines.swap(kept.lines);
                aPolygon.origins.swap(kept.origins);
            }
            return true;
        }
    };
}
