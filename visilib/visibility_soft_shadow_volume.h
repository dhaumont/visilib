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
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <vector>

#include "visilib.h"
#include "geometry_occluder_set.h"
#include "math_plane_3.h"
#include "math_vector_3.h"
#include "visibility_lazy_occluders.h"

namespace visilib
{
    /** @brief Soft shadow volumes for ray tracing (Laine et al. 2005): which samples of an area light, or a segment one,
    a point sees, from the silhouette edges that overlap the light and one shadow ray, instead of one ray per sample.

    The edges of the occluders in the shaft between the light and a planar surface are projected from the point onto
    the plane of the light. Integrated along a path from a corner of the rectangle around the samples, they give the
    depth complexity of each sample (the number of faces the segment from the point to it crosses) up to a constant.
    One reference ray to a sample of lowest count fixes the constant: only the samples of lowest count can be visible.

    Two differences with the paper:
    - The candidate edges are those of the faces in the shaft of a group of points (no hemicube), and every face
      counts for itself (triangle soups, open meshes, edges of three faces): an edge is skipped only when the face
      across it is seen from the same side, the two contributions then cancelling exactly. When both faces are seen
      from the same side by every point of the group, reset drops the edge for all of them.
    - A sample near a projected edge (unsafe) gets a ray of its own whenever its doubtful contributions could make its
      count the lowest, where the paper leaves it to the integration.

    The answers (resolve) are those of the shadow rays to every sample, up to the samples within ~1e-9 of the size of
    the light of a projected edge, which get their own ray. One object serves one thread; the scene is only read.*/
    class VisibilitySoftShadowVolume
    {
    public:
        /** @brief What classify finds for the samples of one point, and the rays it still needs.*/
        struct Classification
        {
            std::vector<int> counts;      /**< @brief The relative depth complexity of each sample*/
            std::vector<int> unsafe;      /**< @brief The contributions to the count of a sample decided too near a projected edge to be trusted, each of which may be off by 1 (0: safe)*/
            std::vector<size_t> rays;     /**< @brief The samples to cast a shadow ray to: first the reference, if hasReference*/
            bool hasReference = false;    /**< @brief rays[0] is a safe sample of the lowest safe count*/
            int lowest = 0;               /**< @brief The lowest count of the safe samples (of all of them without a safe one)*/
            size_t tested = 0;            /**< @brief The edges tested*/
            size_t projected = 0;         /**< @brief The edges that overlap the light and were integrated*/
        };

        /** @brief Collect the faces that may block a segment from aLight (a convex polygon, or a segment) to aSurface, a
        convex polygon lit on the side of its unit normal aNormal. The points to classify lie in the prism over it, up to
        aThickness along aNormal. The surface must be on one side of the plane of the light.*/
        void reset(GeometryOccluderSet& aScene, const std::vector<MathVector3d>& aLight, const std::vector<MathVector3d>& aSurface, const MathVector3d& aNormal, double aThickness = 0.0)
        {
            mPolygons.clear();
            mFaces.clear();
            mClusters.clear();
            mFaceOrder.clear();
            mLight.clear();
            if (aSurface.empty() || aLight.size() < 2)
            {
                return;
            }
            const MathPlane3d surface(aNormal, -aNormal.dot(aSurface[0]));
            clipLight(aLight, surface);
            if (mLight.empty())
            {
                return;
            }
            std::vector<MathPlane3d> cuts{ surface };
            if (aLight.size() > 2)
            {
                MathVector3d normal = getNormal(aLight), center(0, 0, 0);
                for (const MathVector3d& p : aSurface)
                {
                    center += p * (1.0 / double(aSurface.size()));
                }
                const double length = normal.getNorm();
                if (length > 0.0)
                {
                    normal = normal * ((normal.dot(center - aLight[0]) < 0.0 ? -1.0 : 1.0) / length);
                    cuts.push_back(MathPlane3d(normal, -normal.dot(aLight[0])));
                }
            }
            std::unordered_map<uint64_t, size_t> faces;
            VisibilityLazyOccluders::collectInShaft(aScene, VisibilityLazyOccluders::getShaftPlanes(mLight, aSurface), cuts, [&](const VisibilityLazyOccluders::Polygon& aPolygon)
            {
                Face face;
                face.vertices = aPolygon.vertices;
                face.origins = aPolygon.origins;
                face.normal = getNormal(face.vertices);
                face.partners.assign(face.vertices.size(), -1);
                faces[getKey(aPolygon.face.geometryId, aPolygon.face.face)] = mPolygons.size();
                mFaces.push_back(aPolygon.face);
                mPolygons.push_back(std::move(face));
            });
            // the face across each whole edge, when it is collected and has the same edge whole
            for (size_t i = 0; i < mPolygons.size(); i++)
            {
                Face& face = mPolygons[i];
                const std::vector<SilhouetteMeshFace>& meshFaces = *aScene.getOccluderConnectedFaces(mFaces[i].geometryId);
                const SilhouetteMeshFace& meshFace = meshFaces[mFaces[i].face];
                const size_t count = face.vertices.size();
                for (size_t e = 0; e < count; e++)
                {
                    if (face.origins[e] < 0)
                    {
                        continue;
                    }
                    const int neighbour = meshFace.getNeighbours(size_t(face.origins[e]));
                    if (neighbour < 0)
                    {
                        continue;
                    }
                    const auto found = faces.find(getKey(mFaces[i].geometryId, uint32_t(neighbour)));
                    if (found == faces.end())
                    {
                        continue;
                    }
                    const Face& other = mPolygons[found->second];
                    const MathVector3d& a = face.vertices[e];
                    const MathVector3d& b = face.vertices[(e + 1) % count];
                    for (size_t k = 0; k < other.vertices.size(); k++)
                    {
                        if (other.origins[k] >= 0 && other.vertices[k] == b && other.vertices[(k + 1) % other.vertices.size()] == a)
                        {
                            face.partners[e] = int(found->second);
                            break;
                        }
                    }
                }
            }
            mFaces.clear();
            // the side of each face that holds the whole prism (0: neither), well clear of its plane, so that every point
            // of the prism finds the same side (getSide); an edge whose two faces have the same such side never counts
            std::vector<MathVector3d> prism = aSurface;
            for (const MathVector3d& p : aSurface)
            {
                prism.push_back(p + aNormal * aThickness);
            }
            std::vector<int> fixed(mPolygons.size(), 0);
            for (size_t i = 0; i < mPolygons.size(); i++)
            {
                const Face& face = mPolygons[i];
                double low = std::numeric_limits<double>::max(), high = -low, scale = 0.0;
                for (const MathVector3d& p : prism)
                {
                    const double d = face.normal.dot(face.vertices[0] - p);
                    low = std::min(low, d);
                    high = std::max(high, d);
                    scale = std::max(scale, (face.vertices[0] - p).getNorm());
                }
                const double margin = 1e-9 * face.normal.getNorm() * scale;
                fixed[i] = low > margin ? 1 : (high < -margin ? -1 : 0);
            }
            for (size_t i = 0; i < mPolygons.size(); i++)
            {
                Face& face = mPolygons[i];
                for (size_t e = 0; e < face.vertices.size(); e++)
                {
                    const int partner = face.partners[e];
                    if (partner < 0 || fixed[i] == 0 || fixed[i] != fixed[size_t(partner)])
                    {
                        face.candidates.push_back(e);
                    }
                }
            }
            buildClusters();
        }

        /** @brief Count the depth complexity of someSamples (points of the light) seen from x, a point of the surface, up
        to a constant, and choose the rays that settle it (see resolve).*/
        void classify(const MathVector3d& x, const std::vector<MathVector3d>& someSamples, Classification& aResult)
        {
            const size_t count = someSamples.size();
            aResult.counts.assign(count, 0);
            aResult.unsafe.assign(count, 0);
            aResult.rays.clear();
            aResult.hasReference = false;
            aResult.lowest = 0;
            aResult.tested = 0;
            aResult.projected = 0;
            if (count == 0)
            {
                return;
            }
            if (!mPolygons.empty())
            {
                // the side each face is seen from, found when needed
                mX = x;
                mSides.assign(mPolygons.size(), 0);
                if (mLight.size() == 2)
                {
                    integrateSegment(x, someSamples, aResult);
                }
                else
                {
                    integratePolygon(x, someSamples, aResult);
                }
            }
            chooseRays(aResult);
        }

        /** @brief The samples visible, from the answers of the rays of aClassification: someBlocked[i] tells whether the
        ray to the sample aClassification.rays[i] is blocked.*/
        static void resolve(const Classification& aClassification, const std::vector<char>& someBlocked, std::vector<char>& someVisible)
        {
            const size_t count = aClassification.counts.size();
            someVisible.assign(count, 0);
            const bool free = aClassification.hasReference && !someBlocked[0];
            for (size_t s = 0; s < count; s++)
            {
                someVisible[s] = free && !aClassification.unsafe[s] && aClassification.counts[s] == aClassification.lowest;
            }
            for (size_t i = aClassification.hasReference ? 1 : 0; i < aClassification.rays.size(); i++)
            {
                someVisible[aClassification.rays[i]] = !someBlocked[i];
            }
        }

        /** @brief The part of the light in front of the surface (empty: it is unlit).*/
        const std::vector<MathVector3d>& getLight() const { return mLight; }

        /** @brief The faces collected by reset.*/
        size_t getFaceCount() const { return mPolygons.size(); }

    private:
        /** @brief A face cut to the shaft: its vertices, the origin of each edge (see VisibilityLazyOccluders::Polygon), the
        collected face across each whole edge (-1: none), the edges that may count, and its normal from the order of its
        vertices.*/
        struct Face
        {
            std::vector<MathVector3d> vertices;
            std::vector<int> origins;
            std::vector<int> partners;
            std::vector<size_t> candidates;   // the edges that may count for some point of the prism
            MathVector3d normal;
        };

        static uint64_t getKey(uint32_t aGeometry, uint32_t aFace)
        {
            return (uint64_t(aGeometry) << 32) | uint64_t(aFace);
        }

        static MathVector3d getNormal(const std::vector<MathVector3d>& aPolygon)
        {
            MathVector3d normal(0, 0, 0);
            for (size_t i = 1; i + 1 < aPolygon.size(); i++)
            {
                normal += MathVector3d::cross(aPolygon[i] - aPolygon[0], aPolygon[i + 1] - aPolygon[0]);
            }
            return normal;
        }

        /** @brief Whether edge e of face i counts: not when the face across it is seen from the same side (they cancel).*/
        bool counts(size_t i, size_t e)
        {
            const int partner = mPolygons[i].partners[e];
            return partner < 0 || getSide(size_t(partner)) != getSide(i);
        }

        /** @brief The side face i is seen from by the point being classified: 1 when it is behind the plane of the face.*/
        int getSide(size_t i)
        {
            if (mSides[i] == 0)
            {
                mSides[i] = mPolygons[i].normal.dot(mPolygons[i].vertices[0] - mX) > 0.0 ? 1 : -1;
            }
            return mSides[i];
        }

        /** @brief Group the faces by place (Morton order of their centres), in clusters of a few faces with a bounding
        sphere, so that a cluster wholly outside a side of the cone from a point is skipped at once.*/
        void buildClusters()
        {
            const size_t count = mPolygons.size();
            if (count == 0)
            {
                return;
            }
            std::vector<MathVector3d> centers(count);
            MathVector3d low = mPolygons[0].vertices[0], high = low;
            size_t active = 0;
            for (size_t i = 0; i < count; i++)
            {
                if (mPolygons[i].candidates.empty())
                {
                    continue;
                }
                active++;
                MathVector3d center(0, 0, 0);
                for (const MathVector3d& p : mPolygons[i].vertices)
                {
                    center += p;
                }
                centers[i] = center * (1.0 / double(mPolygons[i].vertices.size()));
                for (int k = 0; k < 3; k++)
                {
                    (&low)[k] = std::min(low[k], centers[i][k]);
                    (&high)[k] = std::max(high[k], centers[i][k]);
                }
            }
            auto spread = [](uint32_t aValue)
            {
                uint64_t value = aValue & 0x1fffff;
                value = (value | value << 32) & 0x1f00000000ffffull;
                value = (value | value << 16) & 0x1f0000ff0000ffull;
                value = (value | value << 8) & 0x100f00f00f00f00full;
                value = (value | value << 4) & 0x10c30c30c30c30c3ull;
                value = (value | value << 2) & 0x1249249249249249ull;
                return value;
            };
            std::vector<std::pair<uint64_t, uint32_t>> codes;
            codes.reserve(active);
            for (size_t i = 0; i < count; i++)
            {
                if (mPolygons[i].candidates.empty())
                {
                    continue;
                }
                uint64_t code = 0;
                for (int k = 0; k < 3; k++)
                {
                    const double extent = high[k] - low[k];
                    const double t = extent > 0.0 ? (centers[i][k] - low[k]) / extent : 0.0;
                    code |= spread(uint32_t(std::min(1.0, std::max(0.0, t)) * 2097151.0)) << k;
                }
                codes.push_back(std::make_pair(code, uint32_t(i)));
            }
            std::sort(codes.begin(), codes.end());
            mFaceOrder.resize(active);
            for (size_t i = 0; i < active; i++)
            {
                mFaceOrder[i] = codes[i].second;
            }
            const size_t size = 8;
            for (size_t begin = 0; begin < active; begin += size)
            {
                Cluster cluster;
                cluster.begin = begin;
                cluster.end = std::min(active, begin + size);
                MathVector3d a = mPolygons[mFaceOrder[begin]].vertices[0], b = a;
                for (size_t k = cluster.begin; k < cluster.end; k++)
                {
                    for (const MathVector3d& p : mPolygons[mFaceOrder[k]].vertices)
                    {
                        for (int c = 0; c < 3; c++)
                        {
                            (&a)[c] = std::min(a[c], p[c]);
                            (&b)[c] = std::max(b[c], p[c]);
                        }
                    }
                }
                cluster.center = (a + b) * 0.5;
                cluster.radius = 0.0;
                for (size_t k = cluster.begin; k < cluster.end; k++)
                {
                    for (const MathVector3d& p : mPolygons[mFaceOrder[k]].vertices)
                    {
                        cluster.radius = std::max(cluster.radius, (p - cluster.center).getNorm());
                    }
                }
                cluster.radius = cluster.radius * (1.0 + 1e-9) + 1e-300;
                mClusters.push_back(cluster);
            }
        }

        /** @brief Cut the segment [a, b] to the front of the planes (dot >= 0): false when nothing is left. aCutA (aCutB)
        receives the index of the plane that moved a (b), or -1.*/
        static bool clipSegment(MathVector3d& a, MathVector3d& b, const MathPlane3d* somePlanes, size_t aCount, int& aCutA, int& aCutB)
        {
            aCutA = -1;
            aCutB = -1;
            for (size_t k = 0; k < aCount; k++)
            {
                const double da = somePlanes[k].dot(a), db = somePlanes[k].dot(b);
                if (da < 0.0 && db < 0.0)
                {
                    return false;
                }
                if (da < 0.0)
                {
                    a = a + (b - a) * (da / (da - db));
                    aCutA = int(k);
                }
                else if (db < 0.0)
                {
                    b = b + (a - b) * (db / (db - da));
                    aCutB = int(k);
                }
            }
            return true;
        }

        /** @brief The plane through x and the points p, q, facing the point inside.*/
        static MathPlane3d getSidePlane(const MathVector3d& x, const MathVector3d& p, const MathVector3d& q, const MathVector3d& anInside)
        {
            MathVector3d normal = MathVector3d::cross(p - x, q - x);
            if (normal.dot(anInside - x) < 0.0)
            {
                normal = normal * -1.0;
            }
            const double length = normal.getNorm();
            if (length > 0.0)
            {
                normal = normal * (1.0 / length);
            }
            return MathPlane3d(normal, -normal.dot(x));
        }

        /** @brief An area light: the edges projected from x onto the plane of the light, in the frame (u, v) of the
        rectangle R around the samples, integrated along the path from its corner (umin, vmin) up its left side, then
        right to each sample.*/
        void integratePolygon(const MathVector3d& x, const std::vector<MathVector3d>& someSamples, Classification& aResult)
        {
            const size_t count = someSamples.size();
            const MathVector3d origin = mLight[0];
            MathVector3d w = getNormal(mLight);
            const double length = w.getNorm();
            if (!(length > 0.0))
            {
                return;
            }
            w = w * (1.0 / length);
            const double height = w.dot(origin - x);
            if (height < 0.0)
            {
                w = w * -1.0;
            }
            if (!(std::fabs(height) > 0.0))
            {
                return;
            }
            // u x v = w, w from x toward the light: a face whose plane has x on its back projects counterclockwise
            MathVector3d u = mLight[1] - mLight[0];
            u = u * (1.0 / u.getNorm());
            const MathVector3d v = MathVector3d::cross(w, u);

            mU.resize(count);
            mV.resize(count);
            double umin = 0.0, umax = 0.0, vmin = 0.0, vmax = 0.0;
            for (size_t s = 0; s < count; s++)
            {
                mU[s] = u.dot(someSamples[s] - origin);
                mV[s] = v.dot(someSamples[s] - origin);
                umin = s == 0 ? mU[s] : std::min(umin, mU[s]);
                umax = s == 0 ? mU[s] : std::max(umax, mU[s]);
                vmin = s == 0 ? mV[s] : std::min(vmin, mV[s]);
                vmax = s == 0 ? mV[s] : std::max(vmax, mV[s]);
            }
            double size = std::max(umax - umin, vmax - vmin);
            for (const MathVector3d& p : mLight)
            {
                size = std::max(size, (p - origin).getNorm());
            }
            const double margin = 1e-6 * size + 1e-300;
            umin -= margin;
            umax += margin;
            vmin -= margin;
            vmax += margin;
            const double epsilon = 1e-9 * size;

            // the cone from x over R: its four sides (the left one first), the faces being cut to the front of the light
            const MathVector3d corners[4] = { origin + u * umin + v * vmax, origin + u * umin + v * vmin, origin + u * umax + v * vmin, origin + u * umax + v * vmax };
            const MathVector3d center = (corners[0] + corners[2]) * 0.5;
            const MathPlane3d planes[4] = { getSidePlane(x, corners[0], corners[1], center), getSidePlane(x, corners[1], corners[2], center),
                getSidePlane(x, corners[2], corners[3], center), getSidePlane(x, corners[3], corners[0], center) };

            // the samples by rows of v
            const size_t rows = std::max<size_t>(1, size_t(std::lround(std::sqrt(double(count)))));
            const double rowHeight = (vmax - vmin) / double(rows);
            auto getRow = [&](double aV)
            {
                const double r = std::floor((aV - vmin) / rowHeight);
                return size_t(std::max(0.0, std::min(double(rows - 1), r)));
            };
            mRowStarts.assign(rows + 1, 0);
            for (size_t s = 0; s < count; s++)
            {
                mRowStarts[getRow(mV[s]) + 1]++;
            }
            for (size_t r = 0; r < rows; r++)
            {
                mRowStarts[r + 1] += mRowStarts[r];
            }
            mRowSamples.resize(count);
            {
                std::vector<size_t>& next = mRowNext;
                next.assign(mRowStarts.begin(), mRowStarts.end() - 1);
                for (size_t s = 0; s < count; s++)
                {
                    mRowSamples[next[getRow(mV[s])]++] = s;
                }
            }
            // within a row, by u: a long edge then settles most of a row by two searches (see below); the v range of each row
            mRowLow.assign(rows, 0.0);
            mRowHigh.assign(rows, 0.0);
            mSortedU.resize(count);
            for (size_t r = 0; r < rows; r++)
            {
                const auto first = mRowSamples.begin() + long(mRowStarts[r]), last = mRowSamples.begin() + long(mRowStarts[r + 1]);
                std::sort(first, last, [&](size_t a, size_t b) { return mU[a] < mU[b]; });
                for (size_t k = mRowStarts[r]; k < mRowStarts[r + 1]; k++)
                {
                    const double sv = mV[mRowSamples[k]];
                    mRowLow[r] = k == mRowStarts[r] ? sv : std::min(mRowLow[r], sv);
                    mRowHigh[r] = k == mRowStarts[r] ? sv : std::max(mRowHigh[r], sv);
                    mSortedU[k] = mU[mRowSamples[k]];
                }
            }
            // what an edge adds to the samples of a row from one place on (in u): a difference along mRowSamples
            mSuffix.assign(count + 1, 0);
            // what the left side adds above a height: to whole rows at the end, to the samples of its own row now
            mRowAdd.assign(rows + 1, 0);

            const double scale = height < 0.0 ? -height : height;
            auto project = [&](const MathVector3d& p, double& aU, double& aV)
            {
                const MathVector3d d = p - x;
                const MathVector3d q = x + d * (scale / w.dot(d));
                aU = u.dot(q - origin);
                aV = v.dot(q - origin);
            };
            auto addAbove = [&](double aHeight, int aDelta)
            {
                // the samples above aHeight (strictly), the unsafe ones near it
                const size_t row = getRow(aHeight);
                mRowAdd[row + 1] += aDelta;
                for (size_t k = mRowStarts[row]; k < mRowStarts[row + 1]; k++)
                {
                    const size_t s = mRowSamples[k];
                    if (mV[s] > aHeight)
                    {
                        aResult.counts[s] += aDelta;
                    }
                }
                const size_t low = getRow(aHeight - epsilon), high = getRow(aHeight + epsilon);
                for (size_t r = low; r <= high; r++)
                {
                    for (size_t k = mRowStarts[r]; k < mRowStarts[r + 1]; k++)
                    {
                        const size_t s = mRowSamples[k];
                        if (std::fabs(mV[s] - aHeight) < epsilon)
                        {
                            aResult.unsafe[s]++;
                        }
                    }
                }
            };

            for (const Cluster& cluster : mClusters)
            {
                // the whole cluster outside one side of the cone (the planes have unit normals)
                bool away = false;
                for (size_t k = 0; k < 4 && !away; k++)
                {
                    away = planes[k].dot(cluster.center) < -cluster.radius;
                }
                if (away)
                {
                    continue;
                }
                for (size_t c = cluster.begin; c < cluster.end; c++)
                {
                    const size_t i = mFaceOrder[c];
                    const Face& face = mPolygons[i];
                    const size_t n = face.vertices.size();
                    // the whole face outside one side of the cone
                    bool outside = false;
                    for (size_t k = 0; k < 4 && !outside; k++)
                    {
                        outside = true;
                        for (const MathVector3d& p : face.vertices)
                        {
                            outside = outside && planes[k].dot(p) < 0.0;
                        }
                    }
                    if (outside)
                    {
                        continue;
                    }
                    // counterclockwise in (u, v) when x is behind the face
                    const int orientation = getSide(i);
                    for (const size_t e : face.candidates)
                    {
                        aResult.tested++;
                        if (!counts(i, e))
                        {
                            continue;
                        }
                        MathVector3d a = face.vertices[e], b = face.vertices[(e + 1) % n];
                        int cutA, cutB;
                        if (!clipSegment(a, b, planes, 4, cutA, cutB))
                        {
                            continue;
                        }
                        double ua, va, ub, vb;
                        project(a, ua, va);
                        project(b, ub, vb);
                        aResult.projected++;
                        // entering the left side (a on it): +orientation above it; leaving it (b on it): -orientation
                        if (cutA == 0)
                        {
                            addAbove(va, orientation);
                        }
                        if (cutB == 0)
                        {
                            addAbove(vb, -orientation);
                        }
                        // crossed by the horizontal legs at the heights it spans: upward, the samples on its right leave the face
                        const double low = std::min(va, vb), high = std::max(va, vb);
                        const int delta = vb > va ? -orientation : orientation;
                        const double slope = high > low ? (ub - ua) / (vb - va) : 0.0;
                        const double tolerance = epsilon * (1.0 + std::fabs(slope));
                        const size_t first = getRow(low - epsilon), last = getRow(high + epsilon);
                        for (size_t r = first; r <= last; r++)
                        {
                            size_t begin = mRowStarts[r], end = mRowStarts[r + 1];
                            if (begin == end)
                            {
                                continue;
                            }
                            if (mRowLow[r] >= low + epsilon && mRowHigh[r] < high - epsilon)
                            {
                                // the whole row within the heights of the edge, away from its ends: the samples clearly on its
                                // right get delta from the first of them on, those clearly on its left nothing, the others below
                                const double c0 = ua + (mRowLow[r] - va) * slope, c1 = ua + (mRowHigh[r] - va) * slope;
                                const double left = std::min(c0, c1) - tolerance, right = std::max(c0, c1) + tolerance;
                                const auto from = mSortedU.begin() + long(begin), to = mSortedU.begin() + long(end);
                                const size_t clear = size_t(std::upper_bound(from, to, right) - mSortedU.begin());
                                mSuffix[clear] += delta;
                                mSuffix[end] -= delta;
                                begin = size_t(std::lower_bound(from, to, left) - mSortedU.begin());
                                end = clear;
                            }
                            for (size_t k = begin; k < end; k++)
                            {
                                const size_t s = mRowSamples[k];
                                const double sv = mV[s], su = mU[s];
                                bool doubtful = false;
                                if (sv >= low && sv < high)
                                {
                                    const double crossing = ua + (sv - va) * slope;
                                    if (crossing < su)
                                    {
                                        aResult.counts[s] += delta;
                                    }
                                    doubtful = std::fabs(crossing - su) < tolerance;
                                }
                                // near an end: the next edge takes over there, but maybe not at the same place
                                doubtful = doubtful || (std::fabs(sv - va) < epsilon && ua < su + epsilon) || (std::fabs(sv - vb) < epsilon && ub < su + epsilon)
                                    || (low == high && std::fabs(sv - low) < epsilon && std::min(ua, ub) < su + epsilon);
                                if (doubtful)
                                {
                                    aResult.unsafe[s]++;
                                }
                            }
                        }
                    }
                }
            }
            // the parts of rows settled at once
            int suffix = 0;
            for (size_t k = 0; k < count; k++)
            {
                suffix += mSuffix[k];
                aResult.counts[mRowSamples[k]] += suffix;
            }
            // the left side, to the rows above
            int above = 0;
            for (size_t r = 0; r < rows; r++)
            {
                above += mRowAdd[r];
                if (above != 0)
                {
                    for (size_t k = mRowStarts[r]; k < mRowStarts[r + 1]; k++)
                    {
                        aResult.counts[mRowSamples[k]] += above;
                    }
                }
            }
        }

        /** @brief A segment light: where the edges cross the triangle (x, s0, s1), seen from x along the segment, from
        s0.*/
        void integrateSegment(const MathVector3d& x, const std::vector<MathVector3d>& someSamples, Classification& aResult)
        {
            const size_t count = someSamples.size();
            const MathVector3d& s0 = mLight[0];
            const MathVector3d& s1 = mLight[1];
            const MathVector3d normal = MathVector3d::cross(s0 - x, s1 - x);
            const double length = normal.getNorm();
            if (!(length > 0.0))
            {
                return;
            }
            const MathPlane3d plane(normal * (1.0 / length), -normal.dot(x) / length);
            const MathVector3d along = s1 - s0;
            const double squared = along.dot(along);
            // the parameter on the segment of the point of the plane p, seen from x
            auto getParameter = [&](const MathVector3d& p)
            {
                // s0 + t (s1 - s0) on the line x p: cross(p - x, s0 + t along - x) = 0
                const MathVector3d d = p - x;
                const MathVector3d c0 = MathVector3d::cross(d, s0 - x), c1 = MathVector3d::cross(d, along);
                const double denominator = c1.dot(c1);
                return denominator > 0.0 ? -c0.dot(c1) / denominator : -1.0;
            };
            mU.resize(count);
            for (size_t s = 0; s < count; s++)
            {
                mU[s] = squared > 0.0 ? (someSamples[s] - s0).dot(along) / squared : 0.0;
            }
            const double epsilon = 1e-9;
            mEvents.clear();
            for (size_t i = 0; i < mPolygons.size(); i++)
            {
                const Face& face = mPolygons[i];
                const size_t n = face.vertices.size();
                for (const size_t e : face.candidates)
                {
                    aResult.tested++;
                    if (!counts(i, e))
                    {
                        continue;
                    }
                    const MathVector3d& a = face.vertices[e];
                    const MathVector3d& b = face.vertices[(e + 1) % n];
                    const double da = plane.dot(a), db = plane.dot(b);
                    if ((da < 0.0 && db < 0.0) || (da > 0.0 && db > 0.0) || da == db)
                    {
                        continue;
                    }
                    const MathVector3d q = a + (b - a) * (da / (da - db));
                    // in front of x, toward the segment (not beyond it)
                    const MathVector3d d = q - x;
                    if (MathVector3d::cross(s0 - x, d).dot(normal) < 0.0 || MathVector3d::cross(d, s1 - x).dot(normal) < 0.0
                        || MathVector3d::cross(s1 - s0, q - s0).dot(normal) < 0.0)
                    {
                        continue;
                    }
                    const double t = getParameter(q);
                    if (t < 0.0 || t > 1.0)
                    {
                        continue;
                    }
                    aResult.projected++;
                    // the face is on the side of the edge N x (b - a); along the segment, t grows with cross(q - x, .) . normal > 0
                    const MathVector3d chord = MathVector3d::cross(face.normal, normal);
                    const MathVector3d inward = MathVector3d::cross(face.normal, b - a);
                    const MathVector3d into = chord * (chord.dot(inward) >= 0.0 ? 1.0 : -1.0);
                    const bool entering = MathVector3d::cross(d, into).dot(normal) > 0.0;
                    mEvents.push_back(std::make_pair(t, entering ? 1 : -1));
                }
            }
            std::sort(mEvents.begin(), mEvents.end());
            mOrder.resize(count);
            for (size_t s = 0; s < count; s++)
            {
                mOrder[s] = s;
            }
            std::sort(mOrder.begin(), mOrder.end(), [&](size_t a, size_t b) { return mU[a] < mU[b]; });
            size_t next = 0;
            int depth = 0;
            for (size_t s : mOrder)
            {
                while (next < mEvents.size() && mEvents[next].first < mU[s])
                {
                    depth += mEvents[next++].second;
                }
                aResult.counts[s] = depth;
            }
            for (const std::pair<double, int>& event : mEvents)
            {
                const auto low = std::lower_bound(mOrder.begin(), mOrder.end(), event.first - epsilon, [&](size_t s, double t) { return mU[s] < t; });
                for (auto k = low; k != mOrder.end() && mU[*k] < event.first + epsilon; ++k)
                {
                    aResult.unsafe[*k]++;
                }
            }
        }

        /** @brief The reference ray (a safe sample of the lowest safe count, the middle one in the order of the samples),
        and a ray to each unsafe sample whose count could be that lowest: its count, less its doubtful contributions, at
        most the lowest. A sample on a vertex, or on an edge of several faces, has more than one.*/
        static void chooseRays(Classification& aResult)
        {
            const size_t count = aResult.counts.size();
            bool anySafe = false;
            int lowestSafe = 0, lowestAll = 0;
            for (size_t s = 0; s < count; s++)
            {
                const int c = aResult.counts[s];
                lowestAll = s == 0 ? c : std::min(lowestAll, c);
                if (!aResult.unsafe[s])
                {
                    lowestSafe = anySafe ? std::min(lowestSafe, c) : c;
                    anySafe = true;
                }
            }
            aResult.lowest = anySafe ? lowestSafe : lowestAll;
            if (anySafe)
            {
                // the middle one of the candidates, in the order of the samples (stratified: near the middle of the light)
                size_t candidates = 0;
                for (size_t s = 0; s < count; s++)
                {
                    candidates += !aResult.unsafe[s] && aResult.counts[s] == lowestSafe;
                }
                size_t k = 0, chosen = 0;
                for (size_t s = 0; s < count; s++)
                {
                    if (!aResult.unsafe[s] && aResult.counts[s] == lowestSafe && k++ == candidates / 2)
                    {
                        chosen = s;
                        break;
                    }
                }
                aResult.rays.push_back(chosen);
                aResult.hasReference = true;
            }
            for (size_t s = 0; s < count; s++)
            {
                if (aResult.unsafe[s] != 0 && aResult.counts[s] - aResult.unsafe[s] <= aResult.lowest)
                {
                    aResult.rays.push_back(s);
                }
            }
        }

        void clipLight(const std::vector<MathVector3d>& aLight, const MathPlane3d& aSurface)
        {
            const size_t count = aLight.size();
            for (size_t i = 0; i < count; i++)
            {
                const double da = aSurface.dot(aLight[i]);
                if (da >= 0.0)
                {
                    mLight.push_back(aLight[i]);
                }
                if (count == 2 && i == 1)
                {
                    break;
                }
                const MathVector3d& b = aLight[(i + 1) % count];
                const double db = aSurface.dot(b);
                if ((da > 0.0 && db < 0.0) || (da < 0.0 && db > 0.0))
                {
                    mLight.push_back(aLight[i] + (b - aLight[i]) * (da / (da - db)));
                }
            }
            if (mLight.size() < std::min<size_t>(count, 3))
            {
                mLight.clear();
            }
        }

        std::vector<MathVector3d> mLight;
        std::vector<Face> mPolygons;
        std::vector<GeometryFaceBvh::Face> mFaces;   // while reset runs
        /** @brief A few faces near each other, mFaceOrder[begin, end), in a sphere.*/
        struct Cluster
        {
            MathVector3d center;
            double radius;
            size_t begin, end;
        };
        std::vector<int> mSides;                  // per face: 0 not found yet, else getSide
        MathVector3d mX;                          // the point being classified
        std::vector<Cluster> mClusters;
        std::vector<uint32_t> mFaceOrder;
        // scratch of classify
        std::vector<double> mU, mV;
        std::vector<size_t> mRowStarts, mRowSamples, mRowNext, mOrder;
        std::vector<int> mRowAdd, mSuffix;
        std::vector<double> mRowLow, mRowHigh, mSortedU;
        std::vector<std::pair<double, int>> mEvents;
    };
}
