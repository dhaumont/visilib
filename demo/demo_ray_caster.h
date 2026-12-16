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

#include <vector>
#include "math_vector_3.h"

#ifdef EMBREE
#include "embree4/rtcore.h"
#endif

namespace visilibDemo
{
    /* Rays cast together: ray i runs from origins[i] along directions[i], t in (0, ends[i]) (the origin and the end
    excluded). castClosest writes in hits the triangle met first (-1 for none) and in ends its t; castOccluded writes 1
    in hits when a triangle cuts the ray, else 0. With Embree, castClosest reaches a little beyond the end (see
    DemoRayCaster): the caller checks the triangle against the end it gave. */
    struct DemoRayBatch
    {
        std::vector<visilib::MathVector3d> origins;
        std::vector<visilib::MathVector3d> directions;
        std::vector<double> ends;
        std::vector<int> hits;

        size_t size() const { return origins.size(); }

        void clear()
        {
            origins.clear();
            directions.clear();
            ends.clear();
            hits.clear();
        }

        void add(const visilib::MathVector3d& anOrigin, const visilib::MathVector3d& aDirection, double anEnd)
        {
            origins.push_back(anOrigin);
            directions.push_back(aDirection);
            ends.push_back(anEnd);
            hits.push_back(-1);
        }
    };

    /* The ray casts of the demo renderer (DemoRayTracer), over triangles given as consecutive triples of points, in
    batches of rays.
    - Embree, when the demo is built with it: the batch is cut into packets of the width the device runs natively (16,
      8 or 4 rays), cast in float, with a margin of 1e-5 of the size of the scene. The origin of a ray is kept out by
      it, so that a surface does not shadow itself, and so is the end of a shadow ray (castOccluded). A view ray
      (castClosest) reaches beyond its end by the margin instead: a triangle lying on the receiver at the end, which
      the float cast cannot place before or after it, is decided by the caller in double.
    - Else a median-split BVH, one ray at a time, its tests in double, the ends kept out by 1e-9 of the ray.
    Once built, the caster is only read: the threads of a render cast in it at once, each with batches of its own. */
    class DemoRayCaster
    {
    public:
        DemoRayCaster() = default;
        DemoRayCaster(const DemoRayCaster&) = delete;
        DemoRayCaster& operator=(const DemoRayCaster&) = delete;
        ~DemoRayCaster() { clear(); }

        /* Build over someTriangles, which the caster reads without copying (the caller keeps them alive and
        unchanged): with Embree when anEmbree and the demo is built with it, else the BVH. aPacketWidth forces the
        width of the Embree packets (1, 4, 8 or 16; 0: the native one), to measure what the packets bring. */
        void build(const std::vector<visilib::MathVector3d>& someTriangles, bool anEmbree, int aPacketWidth = 0);

        /* The closest triangle of each ray of aBatch, and its t (see DemoRayBatch). */
        void castClosest(DemoRayBatch& aBatch) const;

        /* Whether a triangle cuts each ray of aBatch (see DemoRayBatch). */
        void castOccluded(DemoRayBatch& aBatch) const;

        bool isEmbree() const;
        /* The rays cast at once: the width of the Embree packets, 1 for the BVH. */
        int getPacketWidth() const { return mPacketWidth; }
        /* The diagonal of the box of the triangles (0 without any). */
        double getDiagonal() const { return mDiagonal; }

        /* Moller and Trumbore: the distance along the ray from o of direction d to the triangle (a, b, c), or a
        negative value when it misses it. */
        static double hitTriangle(const visilib::MathVector3d& o, const visilib::MathVector3d& d, const visilib::MathVector3d& a,
            const visilib::MathVector3d& b, const visilib::MathVector3d& c);

    private:
        struct Box
        {
            visilib::MathVector3d lower, upper;
        };
        struct BvhNode
        {
            Box box;
            int left = -1, right = -1;    /* children, -1 for a leaf */
            int first = 0, count = 0;     /* triangles of a leaf */
        };

        void clear();
        int buildNode(int aFirst, int aCount, int aDepth);
        int intersectBvh(const visilib::MathVector3d& anOrigin, const visilib::MathVector3d& aDirection, double& t) const;
        bool isOccludedBvh(const visilib::MathVector3d& anOrigin, const visilib::MathVector3d& aDirection, double anEnd) const;

        const std::vector<visilib::MathVector3d>* mTriangles = nullptr;
        std::vector<int> mOrder;          /* the triangles in the order of the leaves */
        std::vector<BvhNode> mNodes;
        double mDiagonal = 0.0;
        int mPacketWidth = 1;
#ifdef EMBREE
        RTCScene mScene = nullptr;
        double mMargin = 0.0;             /* the distance kept between a ray's ends and the triangles it may meet */
#endif
    };
}
