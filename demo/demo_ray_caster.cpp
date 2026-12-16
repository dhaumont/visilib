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

#include "demo_ray_caster.h"

#include <algorithm>
#include <cmath>
#include <limits>

using namespace visilib;

namespace visilibDemo
{
    namespace
    {
        /* The BVH: the ends of a ray kept out by this share of it. */
        const double cEpsilon = 1e-9;

        MathVector3d minimum(const MathVector3d& a, const MathVector3d& b) { return MathVector3d(std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)); }
        MathVector3d maximum(const MathVector3d& a, const MathVector3d& b) { return MathVector3d(std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)); }

        // the slab test: whether the ray meets the box before aMaximum
        bool hitBox(const MathVector3d& o, const MathVector3d& inverse, const MathVector3d& lower, const MathVector3d& upper, double aMaximum)
        {
            double t0 = 0.0, t1 = aMaximum;
            const double origins[3] = { o.x, o.y, o.z }, inverses[3] = { inverse.x, inverse.y, inverse.z };
            const double lowers[3] = { lower.x, lower.y, lower.z }, uppers[3] = { upper.x, upper.y, upper.z };
            for (int axis = 0; axis < 3; axis++)
            {
                double a = (lowers[axis] - origins[axis]) * inverses[axis];
                double b = (uppers[axis] - origins[axis]) * inverses[axis];
                if (a > b)
                    std::swap(a, b);
                t0 = std::max(t0, a);
                t1 = std::min(t1, b);
                if (t0 > t1)
                    return false;
            }
            return true;
        }

#ifdef EMBREE
        /* The Embree device of the demo renderer, created at the first call (thread safe). */
        RTCDevice getDevice()
        {
            static RTCDevice device = rtcNewDevice(nullptr);
            return device;
        }

        /* The packets of each width, by overloads. */
        void intersectPacket(const int* aValid, RTCScene aScene, RTCRayHit4& aPacket) { rtcIntersect4(aValid, aScene, &aPacket); }
        void intersectPacket(const int* aValid, RTCScene aScene, RTCRayHit8& aPacket) { rtcIntersect8(aValid, aScene, &aPacket); }
        void intersectPacket(const int* aValid, RTCScene aScene, RTCRayHit16& aPacket) { rtcIntersect16(aValid, aScene, &aPacket); }
        void occludedPacket(const int* aValid, RTCScene aScene, RTCRay4& aPacket) { rtcOccluded4(aValid, aScene, &aPacket); }
        void occludedPacket(const int* aValid, RTCScene aScene, RTCRay8& aPacket) { rtcOccluded8(aValid, aScene, &aPacket); }
        void occludedPacket(const int* aValid, RTCScene aScene, RTCRay16& aPacket) { rtcOccluded16(aValid, aScene, &aPacket); }

        /* Ray i of aBatch in lane k of a packet (RTCRay, RTCRay4, ...), its origin kept out by aMargin (a distance),
        its end too (anOpenEnd: a shadow ray, which the light ends), or else reached beyond it by aMargin (a view ray,
        which the caller decides at its end, see DemoRayTracer): false when nothing is left of it. */
        template <class Ray>
        bool setLane(Ray& aRay, int k, const DemoRayBatch& aBatch, size_t i, double aMargin, bool anOpenEnd)
        {
            const MathVector3d& o = aBatch.origins[i];
            const MathVector3d& d = aBatch.directions[i];
            const double length = d.getNorm();
            if (!(length > 0.0))
                return false;
            const double margin = aMargin / length;
            const double end = anOpenEnd ? aBatch.ends[i] - margin : aBatch.ends[i] + margin;
            if (!(end > margin))
                return false;
            aRay.org_x[k] = float(o.x); aRay.org_y[k] = float(o.y); aRay.org_z[k] = float(o.z);
            aRay.dir_x[k] = float(d.x); aRay.dir_y[k] = float(d.y); aRay.dir_z[k] = float(d.z);
            aRay.tnear[k] = float(margin);
            aRay.tfar[k] = float(end);
            aRay.time[k] = 0.0f;
            aRay.mask[k] = 0xFFFFFFFFu;
            aRay.id[k] = unsigned(k);
            aRay.flags[k] = 0;
            return true;
        }

        template <int N, class RayHit>
        void castClosestPackets(RTCScene aScene, DemoRayBatch& aBatch, double aMargin)
        {
            alignas(64) RayHit packet;
            alignas(64) int valid[N];
            for (size_t first = 0; first < aBatch.size(); first += N)
            {
                bool any = false;
                for (int k = 0; k < N; k++)
                {
                    const size_t i = first + size_t(k);
                    valid[k] = i < aBatch.size() && setLane(packet.ray, k, aBatch, i, aMargin, false) ? -1 : 0;
                    packet.hit.geomID[k] = RTC_INVALID_GEOMETRY_ID;
                    packet.hit.instID[0][k] = RTC_INVALID_GEOMETRY_ID;
                    any |= valid[k] != 0;
                }
                if (any)
                    intersectPacket(valid, aScene, packet);
                for (int k = 0; k < N && first + size_t(k) < aBatch.size(); k++)
                {
                    const size_t i = first + size_t(k);
                    const bool hit = valid[k] != 0 && packet.hit.geomID[k] != RTC_INVALID_GEOMETRY_ID;
                    aBatch.hits[i] = hit ? int(packet.hit.primID[k]) : -1;
                    if (hit)
                        aBatch.ends[i] = packet.ray.tfar[k];
                }
            }
        }

        template <int N, class Ray>
        void castOccludedPackets(RTCScene aScene, DemoRayBatch& aBatch, double aMargin)
        {
            alignas(64) Ray packet;
            alignas(64) int valid[N];
            for (size_t first = 0; first < aBatch.size(); first += N)
            {
                bool any = false;
                for (int k = 0; k < N; k++)
                {
                    const size_t i = first + size_t(k);
                    valid[k] = i < aBatch.size() && setLane(packet, k, aBatch, i, aMargin, true) ? -1 : 0;
                    any |= valid[k] != 0;
                }
                if (any)
                    occludedPacket(valid, aScene, packet);
                // a blocked ray comes back with tfar at -infinity
                for (int k = 0; k < N && first + size_t(k) < aBatch.size(); k++)
                    aBatch.hits[first + size_t(k)] = valid[k] != 0 && packet.tfar[k] < 0.0f ? 1 : 0;
            }
        }

        /* A single ray as a packet of one lane, to share setLane. */
        struct SingleRay
        {
            RTCRay& ray;
            struct Field
            {
                float& value;
                float& operator[](int) { return value; }
            };
            struct UnsignedField
            {
                unsigned int& value;
                unsigned int& operator[](int) { return value; }
            };
            Field org_x{ ray.org_x }, org_y{ ray.org_y }, org_z{ ray.org_z }, dir_x{ ray.dir_x }, dir_y{ ray.dir_y }, dir_z{ ray.dir_z };
            Field tnear{ ray.tnear }, tfar{ ray.tfar }, time{ ray.time };
            UnsignedField mask{ ray.mask }, id{ ray.id }, flags{ ray.flags };
        };
#endif
    }

    double DemoRayCaster::hitTriangle(const MathVector3d& o, const MathVector3d& d, const MathVector3d& a, const MathVector3d& b, const MathVector3d& c)
    {
        const MathVector3d e1 = b - a, e2 = c - a;
        const MathVector3d p = MathVector3d::cross(d, e2);
        const double det = e1.dot(p);
        if (std::fabs(det) < 1e-18)
            return -1.0;
        const double inv = 1.0 / det;
        const MathVector3d s = o - a;
        const double u = s.dot(p) * inv;
        if (u < 0.0 || u > 1.0)
            return -1.0;
        const MathVector3d q = MathVector3d::cross(s, e1);
        const double v = d.dot(q) * inv;
        if (v < 0.0 || u + v > 1.0)
            return -1.0;
        return e2.dot(q) * inv;
    }

    void DemoRayCaster::clear()
    {
        mNodes.clear();
        mOrder.clear();
        mDiagonal = 0.0;
        mPacketWidth = 1;
#ifdef EMBREE
        if (mScene != nullptr)
        {
            rtcReleaseScene(mScene);
            mScene = nullptr;
        }
        mMargin = 0.0;
#endif
    }

    bool DemoRayCaster::isEmbree() const
    {
#ifdef EMBREE
        return mScene != nullptr;
#else
        return false;
#endif
    }

    void DemoRayCaster::build(const std::vector<MathVector3d>& someTriangles, bool anEmbree, int aPacketWidth)
    {
        clear();
        mTriangles = &someTriangles;
        const size_t count = someTriangles.size() / 3;
        if (count == 0)
            return;
        Box box{ someTriangles[0], someTriangles[0] };
        for (size_t i = 0; i < 3 * count; i++)
        {
            box.lower = minimum(box.lower, someTriangles[i]);
            box.upper = maximum(box.upper, someTriangles[i]);
        }
        mDiagonal = (box.upper - box.lower).getNorm();
#ifdef EMBREE
        if (anEmbree)
        {
            RTCDevice device = getDevice();
            mScene = rtcNewScene(device);
            // robust traversal: no ray lost between adjacent triangles
            rtcSetSceneFlags(mScene, RTC_SCENE_FLAG_ROBUST);
            RTCGeometry mesh = rtcNewGeometry(device, RTC_GEOMETRY_TYPE_TRIANGLE);
            float* vertices = (float*)rtcSetNewGeometryBuffer(mesh, RTC_BUFFER_TYPE_VERTEX, 0, RTC_FORMAT_FLOAT3, 3 * sizeof(float), 3 * count);
            unsigned int* indices = (unsigned int*)rtcSetNewGeometryBuffer(mesh, RTC_BUFFER_TYPE_INDEX, 0, RTC_FORMAT_UINT3, 3 * sizeof(unsigned int), count);
            for (size_t i = 0; i < 3 * count; i++)
            {
                vertices[3 * i] = float(someTriangles[i].x);
                vertices[3 * i + 1] = float(someTriangles[i].y);
                vertices[3 * i + 2] = float(someTriangles[i].z);
                indices[i] = (unsigned int)i;
            }
            rtcCommitGeometry(mesh);
            rtcAttachGeometry(mScene, mesh);
            rtcReleaseGeometry(mesh);
            rtcCommitScene(mScene);
            // far above the float resolution of the coordinates (1e-7 of the scene), far below what an image shows
            mMargin = 1e-5 * std::max(mDiagonal, 1e-30);
            if (aPacketWidth == 1 || aPacketWidth == 4 || aPacketWidth == 8 || aPacketWidth == 16)
                mPacketWidth = aPacketWidth;
            else if (rtcGetDeviceProperty(device, RTC_DEVICE_PROPERTY_NATIVE_RAY16_SUPPORTED))
                mPacketWidth = 16;
            else if (rtcGetDeviceProperty(device, RTC_DEVICE_PROPERTY_NATIVE_RAY8_SUPPORTED))
                mPacketWidth = 8;
            else
                mPacketWidth = 4;
            return;
        }
#else
        (void)anEmbree;
        (void)aPacketWidth;
#endif
        mOrder.resize(count);
        for (size_t i = 0; i < count; i++)
            mOrder[i] = int(i);
        buildNode(0, int(count), 0);
    }

    int DemoRayCaster::buildNode(int aFirst, int aCount, int aDepth)
    {
        const std::vector<MathVector3d>& triangles = *mTriangles;
        const int index = int(mNodes.size());
        mNodes.push_back(BvhNode());
        Box box{ triangles[3 * mOrder[aFirst]], triangles[3 * mOrder[aFirst]] };
        Box centers{ box.lower, box.lower };
        for (int i = aFirst; i < aFirst + aCount; i++)
        {
            MathVector3d center(0, 0, 0);
            for (int k = 0; k < 3; k++)
            {
                const MathVector3d& v = triangles[3 * mOrder[i] + k];
                box.lower = minimum(box.lower, v);
                box.upper = maximum(box.upper, v);
                center += v;
            }
            center *= 1.0 / 3.0;
            centers.lower = minimum(centers.lower, center);
            centers.upper = maximum(centers.upper, center);
        }
        mNodes[index].box = box;
        if (aCount <= 4 || aDepth > 40)
        {
            mNodes[index].first = aFirst;
            mNodes[index].count = aCount;
            return index;
        }
        // the median of the triangle centers along the longest side of their box
        const MathVector3d extent = centers.upper - centers.lower;
        const int axis = extent.x >= extent.y && extent.x >= extent.z ? 0 : (extent.y >= extent.z ? 1 : 2);
        auto key = [&](int t)
        {
            const MathVector3d c = triangles[3 * t] + triangles[3 * t + 1] + triangles[3 * t + 2];
            return axis == 0 ? c.x : (axis == 1 ? c.y : c.z);
        };
        const int middle = aFirst + aCount / 2;
        std::nth_element(mOrder.begin() + aFirst, mOrder.begin() + middle, mOrder.begin() + aFirst + aCount,
            [&](int a, int b) { return key(a) < key(b); });
        const int left = buildNode(aFirst, middle - aFirst, aDepth + 1);
        const int right = buildNode(middle, aFirst + aCount - middle, aDepth + 1);
        mNodes[index].left = left;
        mNodes[index].right = right;
        return index;
    }

    int DemoRayCaster::intersectBvh(const MathVector3d& o, const MathVector3d& d, double& t) const
    {
        if (mNodes.empty())
            return -1;
        const std::vector<MathVector3d>& triangles = *mTriangles;
        int closest = -1;
        const MathVector3d inverse(1.0 / d.x, 1.0 / d.y, 1.0 / d.z);
        int stack[128];
        int top = 0;
        stack[top++] = 0;
        while (top > 0)
        {
            const BvhNode& node = mNodes[stack[--top]];
            if (!hitBox(o, inverse, node.box.lower, node.box.upper, t))
                continue;
            if (node.left < 0)
            {
                for (int i = node.first; i < node.first + node.count; i++)
                {
                    const int triangle = mOrder[i];
                    const double h = hitTriangle(o, d, triangles[3 * triangle], triangles[3 * triangle + 1], triangles[3 * triangle + 2]);
                    // closer than the end by more than the margin: a triangle lying on the receiver at the end leaves it in front
                    if (h > cEpsilon && h < t - cEpsilon)
                    {
                        t = h;
                        closest = triangle;
                    }
                }
            }
            else if (top + 2 <= 128)
            {
                stack[top++] = node.left;
                stack[top++] = node.right;
            }
        }
        return closest;
    }

    bool DemoRayCaster::isOccludedBvh(const MathVector3d& o, const MathVector3d& d, double anEnd) const
    {
        if (mNodes.empty())
            return false;
        const std::vector<MathVector3d>& triangles = *mTriangles;
        const MathVector3d inverse(1.0 / d.x, 1.0 / d.y, 1.0 / d.z);
        int stack[128];
        int top = 0;
        stack[top++] = 0;
        while (top > 0)
        {
            const BvhNode& node = mNodes[stack[--top]];
            if (!hitBox(o, inverse, node.box.lower, node.box.upper, anEnd))
                continue;
            if (node.left < 0)
            {
                for (int i = node.first; i < node.first + node.count; i++)
                {
                    const int triangle = mOrder[i];
                    const double h = hitTriangle(o, d, triangles[3 * triangle], triangles[3 * triangle + 1], triangles[3 * triangle + 2]);
                    if (h > cEpsilon && h < anEnd - cEpsilon)
                        return true;
                }
            }
            else if (top + 2 <= 128)
            {
                stack[top++] = node.left;
                stack[top++] = node.right;
            }
        }
        return false;
    }

    void DemoRayCaster::castClosest(DemoRayBatch& aBatch) const
    {
#ifdef EMBREE
        if (mScene != nullptr)
        {
            switch (mPacketWidth)
            {
            case 16: castClosestPackets<16, RTCRayHit16>(mScene, aBatch, mMargin); return;
            case 8: castClosestPackets<8, RTCRayHit8>(mScene, aBatch, mMargin); return;
            case 4: castClosestPackets<4, RTCRayHit4>(mScene, aBatch, mMargin); return;
            default:
                for (size_t i = 0; i < aBatch.size(); i++)
                {
                    RTCRayHit rayHit;
                    SingleRay ray{ rayHit.ray };
                    aBatch.hits[i] = -1;
                    if (!setLane(ray, 0, aBatch, i, mMargin, false))
                        continue;
                    rayHit.hit.geomID = RTC_INVALID_GEOMETRY_ID;
                    rayHit.hit.instID[0] = RTC_INVALID_GEOMETRY_ID;
                    rtcIntersect1(mScene, &rayHit);
                    if (rayHit.hit.geomID != RTC_INVALID_GEOMETRY_ID)
                    {
                        aBatch.hits[i] = int(rayHit.hit.primID);
                        aBatch.ends[i] = rayHit.ray.tfar;
                    }
                }
                return;
            }
        }
#endif
        for (size_t i = 0; i < aBatch.size(); i++)
            aBatch.hits[i] = intersectBvh(aBatch.origins[i], aBatch.directions[i], aBatch.ends[i]);
    }

    void DemoRayCaster::castOccluded(DemoRayBatch& aBatch) const
    {
#ifdef EMBREE
        if (mScene != nullptr)
        {
            switch (mPacketWidth)
            {
            case 16: castOccludedPackets<16, RTCRay16>(mScene, aBatch, mMargin); return;
            case 8: castOccludedPackets<8, RTCRay8>(mScene, aBatch, mMargin); return;
            case 4: castOccludedPackets<4, RTCRay4>(mScene, aBatch, mMargin); return;
            default:
                for (size_t i = 0; i < aBatch.size(); i++)
                {
                    RTCRay rtcRay;
                    SingleRay ray{ rtcRay };
                    aBatch.hits[i] = 0;
                    if (!setLane(ray, 0, aBatch, i, mMargin, true))
                        continue;
                    rtcOccluded1(mScene, &rtcRay);
                    aBatch.hits[i] = rtcRay.tfar < 0.0f ? 1 : 0;
                }
                return;
            }
        }
#endif
        for (size_t i = 0; i < aBatch.size(); i++)
            aBatch.hits[i] = isOccludedBvh(aBatch.origins[i], aBatch.directions[i], aBatch.ends[i]) ? 1 : 0;
    }
}
