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

#include "demo_raytracer.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <random>
#include <thread>

#ifdef _WIN32
#include <windows.h>
#endif
#include <GL/glu.h>

using namespace visilib;

namespace visilibDemo
{
    namespace
    {
        const double cEpsilon = 1e-9;

        MathVector3d minimum(const MathVector3d& a, const MathVector3d& b) { return MathVector3d(std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)); }
        MathVector3d maximum(const MathVector3d& a, const MathVector3d& b) { return MathVector3d(std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)); }

        // Moller and Trumbore: the distance along the ray, or a negative value
        double hitTriangle(const MathVector3d& o, const MathVector3d& d, const MathVector3d& a, const MathVector3d& b, const MathVector3d& c)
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
    }

    void DemoRayTracer::setTree(std::shared_ptr<const VisibilitySplitTree> aTree)
    {
        mMethod = SPLIT_TREE;
        mTree = aTree;
        mLight = aTree != nullptr ? aTree->getLight() : VisibilityLightGeometry();
    }

    void DemoRayTracer::setLight(const VisibilityLightGeometry& aLight, int aSamples)
    {
        mMethod = MONTE_CARLO;
        mTree = nullptr;
        mLight = aLight;
        mSamples = std::max(1, aSamples);
    }

    void DemoRayTracer::setScene(const VisibilityLightGeometry& aLight, bool aGround, std::shared_ptr<const DemoBakedScene> aBake, int aSamples)
    {
        mMethod = aBake != nullptr ? SPLIT_TREE : MONTE_CARLO;
        mSceneMode = true;
        mTree = nullptr;
        mEntries.clear();
        mPatchNormals.clear();
        mTrianglePatches.clear();
        mGroundPatch = -1;
        if (aBake != nullptr)
        {
            for (size_t p = 0; p < aBake->getPatches().size(); p++)
            {
                for (size_t side = 0; side < DemoBakedScene::SIDE_COUNT; side++)
                    mEntries.push_back(aBake->getEntry(0, p, side));
                mPatchNormals.push_back(aBake->getPatches()[p].normal);
            }
            mTrianglePatches = aBake->getTrianglePatches();
            mGroundPatch = aBake->getGroundPatch();
        }
        mLight = aLight;
        mGround = aGround ? aLight.getReceiver() : std::vector<MathVector3d>();
        mSamples = std::max(1, aSamples);
    }

    void DemoRayTracer::setTriangles(std::vector<MathVector3d> someTriangles)
    {
        mTriangles = std::move(someTriangles);
        build();
    }

    void DemoRayTracer::build()
    {
        mNodes.clear();
        mOrder.resize(mTriangles.size() / 3);
        for (size_t i = 0; i < mOrder.size(); i++)
            mOrder[i] = int(i);
        if (!mOrder.empty())
            buildNode(0, int(mOrder.size()), 0);
        mOffset = mNodes.empty() ? 1e-9 : 1e-7 * std::max(1e-30, (mNodes[0].box.upper - mNodes[0].box.lower).getNorm());
    }

    int DemoRayTracer::buildNode(int aFirst, int aCount, int aDepth)
    {
        const int index = int(mNodes.size());
        mNodes.push_back(BvhNode());
        Box box{ mTriangles[3 * mOrder[aFirst]], mTriangles[3 * mOrder[aFirst]] };
        Box centers{ box.lower, box.lower };
        for (int i = aFirst; i < aFirst + aCount; i++)
        {
            MathVector3d center(0, 0, 0);
            for (int k = 0; k < 3; k++)
            {
                const MathVector3d& v = mTriangles[3 * mOrder[i] + k];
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
            const MathVector3d c = mTriangles[3 * t] + mTriangles[3 * t + 1] + mTriangles[3 * t + 2];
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

    int DemoRayTracer::intersect(const MathVector3d& o, const MathVector3d& d, double& t) const
    {
        int closest = -1;
        // the receiver, a convex polygon
        {
            const std::vector<MathVector3d>& receiver = mSceneMode ? mGround : mLight.getReceiver();
            for (size_t i = 1; i + 1 < receiver.size(); i++)
            {
                const double h = hitTriangle(o, d, receiver[0], receiver[i], receiver[i + 1]);
                if (h > cEpsilon && h < t)
                {
                    t = h;
                    closest = -2;
                }
            }
        }
        if (mNodes.empty())
            return closest;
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
                    const double h = hitTriangle(o, d, mTriangles[3 * triangle], mTriangles[3 * triangle + 1], mTriangles[3 * triangle + 2]);
                    // the receiver first: a triangle lying in its plane leaves it in front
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

    bool DemoRayTracer::isOccluded(const MathVector3d& o, const MathVector3d& d) const
    {
        if (mNodes.empty())
            return false;
        const MathVector3d inverse(1.0 / d.x, 1.0 / d.y, 1.0 / d.z);
        int stack[128];
        int top = 0;
        stack[top++] = 0;
        while (top > 0)
        {
            const BvhNode& node = mNodes[stack[--top]];
            if (!hitBox(o, inverse, node.box.lower, node.box.upper, 1.0))
                continue;
            if (node.left < 0)
            {
                for (int i = node.first; i < node.first + node.count; i++)
                {
                    const int triangle = mOrder[i];
                    const double h = hitTriangle(o, d, mTriangles[3 * triangle], mTriangles[3 * triangle + 1], mTriangles[3 * triangle + 2]);
                    if (h > cEpsilon && h < 1.0 - cEpsilon)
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

    namespace
    {
        /* The part of a convex polygon where (s - x).n >= 0 (Sutherland and Hodgman). */
        std::vector<MathVector3d> clipInFront(const std::vector<MathVector3d>& aPolygon, const MathVector3d& x, const MathVector3d& n)
        {
            std::vector<MathVector3d> clipped;
            for (size_t i = 0; i < aPolygon.size(); i++)
            {
                const MathVector3d& a = aPolygon[i];
                const MathVector3d& b = aPolygon[(i + 1) % aPolygon.size()];
                const double da = (a - x).dot(n), db = (b - x).dot(n);
                if (da >= 0.0)
                    clipped.push_back(a);
                if ((da >= 0.0) != (db >= 0.0))
                    clipped.push_back(a + (b - a) * (da / (da - db)));
            }
            return clipped;
        }

        /* The form factor from x of normal n of the part of aPolygon in front of it. */
        double getFrontFormFactor(const MathVector3d& x, const MathVector3d& n, const std::vector<MathVector3d>& aPolygon)
        {
            const std::vector<MathVector3d> front = clipInFront(aPolygon, x, n);
            return front.size() < 3 ? 0.0 : MathLineForms::getFormFactor(x, n, front);
        }
    }

    double DemoRayTracer::sampleLight(const MathVector3d& x, const MathVector3d& n, double anUnoccluded, unsigned aSeed, size_t& aRays) const
    {
        if (anUnoccluded <= 0.0)
            return 0.0;
        switch (mLight.getKind())
        {
        case VisibilityLightGeometry::POINT:
            aRays++;
            return isOccluded(x, mLight.getPoint() - x) ? 0.0 : anUnoccluded;
        case VisibilityLightGeometry::DIRECTIONAL:
        {
            // the ray through x back to the plane of the light (anUnoccluded > 0: x is in the beam)
            const MathVector3d& axis = mLight.getAxis();
            const MathVector3d& normal = mLight.getSourceNormal();
            const double along = axis.dot(normal);
            if (along == 0.0)
                return 0.0;
            aRays++;
            const MathVector3d toLight = axis * ((mLight.getSource()[0] - x).dot(normal) / along);
            return isOccluded(x, toLight) ? 0.0 : anUnoccluded;
        }
        case VisibilityLightGeometry::AREA:
            break;
        default:
            return 0.0;
        }

        /* N points on the source, stratified: sqrt(N) x sqrt(N) jittered strata of the unit square, u picking the
        triangle of the fan by its share of the area (and rescaled within it), the pair mapped uniformly on it. The
        visible form factor is the unoccluded one (exact) times the kernel-weighted share of the free rays: a ratio
        estimator, exact without occluders. The points are taken on the part of the source in front of the surface,
        as the unoccluded form factor is: a light the surface plane cuts near its edge would otherwise get no sample
        on its lit sliver, and read as shadowed. */
        const std::vector<MathVector3d> source = clipInFront(mLight.getSource(), x, n);
        if (source.size() < 3)
            return 0.0;
        const MathVector3d& sourceNormal = mLight.getSourceNormal();
        std::vector<double> cumulative;
        double total = 0.0;
        for (size_t i = 1; i + 1 < source.size(); i++)
        {
            total += MathVector3d::cross(source[i] - source[0], source[i + 1] - source[0]).getNorm();
            cumulative.push_back(total);
        }
        if (total <= 0.0)
            return 0.0;
        std::mt19937 generator(aSeed);
        std::uniform_real_distribution<double> uniform(0.0, 1.0);
        const int side = std::max(1, int(std::lround(std::sqrt(double(mSamples)))));
        double weights = 0.0, free = 0.0;
        for (int i = 0; i < side; i++)
        {
            for (int j = 0; j < side; j++)
            {
                double u = (i + uniform(generator)) / side * total;
                double v = (j + uniform(generator)) / side;
                size_t t = 0;
                while (t + 1 < cumulative.size() && cumulative[t] < u)
                    t++;
                const double begin = t == 0 ? 0.0 : cumulative[t - 1];
                u = (u - begin) / (cumulative[t] - begin);
                // the unit square onto the triangle (source[0], source[t + 1], source[t + 2])
                if (u + v > 1.0)
                {
                    u = 1.0 - u;
                    v = 1.0 - v;
                }
                const MathVector3d s = source[0] + (source[t + 1] - source[0]) * u + (source[t + 2] - source[0]) * v;
                const MathVector3d d = s - x;
                const double r2 = d.dot(d);
                const double cosine = n.dot(d);
                if (r2 <= 0.0 || cosine <= 0.0)
                    continue;
                const double k = cosine * std::fabs(sourceNormal.dot(d)) / (r2 * r2);
                weights += k;
                aRays++;
                if (!isOccluded(x, d))
                    free += k;
            }
        }
        return weights > 0.0 ? anUnoccluded * free / weights : 0.0;
    }

    void DemoRayTracer::traceSample(const Camera& aCamera, double wx, double wy, unsigned aSeed, Sample& aSample, size_t& aVisited, size_t& aRays) const
    {
        // the ray from the near plane to the far plane of the view
        double nx, ny, nz, fx, fy, fz;
        if (gluUnProject(wx, wy, 0.0, aCamera.modelview, aCamera.projection, aCamera.viewport, &nx, &ny, &nz) != GL_TRUE
            || gluUnProject(wx, wy, 1.0, aCamera.modelview, aCamera.projection, aCamera.viewport, &fx, &fy, &fz) != GL_TRUE)
        {
            return;
        }
        const MathVector3d origin(nx, ny, nz);
        const MathVector3d direction(fx - nx, fy - ny, fz - nz);
        double t = 1.0;
        const int hit = intersect(origin, direction, t);
        if (hit == -1)
            return;
        const MathVector3d point = origin + direction * t;
        const MathVector3d unit = direction * (1.0 / direction.getNorm());
        aSample.hit = hit;
        if (mSceneMode)
        {
            traceSceneSample(point, hit, unit, aSeed, aSample, aVisited, aRays);
            return;
        }
        if (hit == -2)
        {
            aSample.kind = RECEIVER;
            if (mMethod == SPLIT_TREE)
            {
                const VisibilitySplitTree::Lighting lighting = mTree->light(point, mLight.getReceiverNormal());
                aSample.visible = float(lighting.visible);
                aSample.undecided = float(lighting.undecided);
                aSample.unoccluded = float(lighting.unoccluded);
                aVisited += lighting.visited;
            }
            else
            {
                // the side of the receiver the light is on
                MathVector3d normal = mLight.getReceiverNormal();
                if (normal.dot(mLight.getPoint() - point) < 0.0)
                    normal = normal * -1.0;
                const double unoccluded = mLight.getUnoccluded(point, normal);
                aSample.unoccluded = float(unoccluded);
                aSample.visible = float(sampleLight(point, normal, unoccluded, aSeed, aRays));
            }
            return;
        }
        // a surface of the scene: lit by a light at the eye
        const MathVector3d& a = mTriangles[3 * hit];
        MathVector3d normal = MathVector3d::cross(mTriangles[3 * hit + 1] - a, mTriangles[3 * hit + 2] - a);
        const double length = normal.getNorm();
        aSample.kind = SURFACE;
        aSample.shade = float(0.2 + 0.6 * (length > 0.0 ? std::fabs(normal.dot(unit)) / length : 0.0));
    }

    double DemoRayTracer::getUnoccluded(const MathVector3d& x, const MathVector3d& n) const
    {
        switch (mLight.getKind())
        {
        case VisibilityLightGeometry::AREA:
            return getFrontFormFactor(x, n, mLight.getSource());
        case VisibilityLightGeometry::POINT:
            return (mLight.getPoint() - x).dot(n) > 0.0 ? mLight.getUnoccluded(x, n) : 0.0;
        case VisibilityLightGeometry::DIRECTIONAL:
            return mLight.getAxis().dot(n) < 0.0 ? mLight.getUnoccluded(x, n) : 0.0;
        default:
            return 0.0;
        }
    }

    void DemoRayTracer::lightFromTree(const VisibilitySplitTree& aTree, const MathVector3d& x, const MathVector3d& n, Sample& aSample, size_t& aVisited) const
    {
        VisibilitySplitTree::Fragments fragments;
        aTree.queryFromPoint(x, fragments, true);
        aVisited += fragments.visited;
        const double unoccluded = getUnoccluded(x, n);
        double visible = 0.0, undecided = 0.0;
        if (aTree.getKind() == VisibilityLightGeometry::AREA)
        {
            for (const std::vector<MathVector3d>& fragment : fragments.visible)
                visible += getFrontFormFactor(x, n, fragment);
            for (const std::vector<MathVector3d>& fragment : fragments.undecided)
                undecided += getFrontFormFactor(x, n, fragment);
        }
        else
        {
            // the single line: all or nothing
            visible = fragments.visible.empty() ? 0.0 : unoccluded;
            undecided = fragments.undecided.empty() ? 0.0 : unoccluded;
        }
        aSample.kind = RECEIVER;
        aSample.visible = float(visible);
        aSample.undecided = float(undecided);
        aSample.unoccluded = float(unoccluded);
    }

    void DemoRayTracer::traceSceneSample(const MathVector3d& aPoint, int aHit, const MathVector3d& aUnit, unsigned aSeed, Sample& aSample, size_t& aVisited, size_t& aRays) const
    {
        // the normal of the surface, on the side the view ray meets
        MathVector3d normal = aHit == -2 ? mLight.getReceiverNormal()
            : MathVector3d::cross(mTriangles[3 * aHit + 1] - mTriangles[3 * aHit], mTriangles[3 * aHit + 2] - mTriangles[3 * aHit]);
        const double length = normal.getNorm();
        if (!(length > 0.0))
        {
            aSample.kind = SURFACE;
            aSample.shade = 0.2f;
            return;
        }
        normal = normal * (1.0 / length);
        if (normal.dot(aUnit) > 0.0)
            normal = normal * -1.0;

        if (mMethod == MONTE_CARLO)
        {
            const double unoccluded = getUnoccluded(aPoint, normal);
            aSample.kind = RECEIVER;
            aSample.unoccluded = float(unoccluded);
            aSample.visible = float(sampleLight(aPoint + normal * mOffset, normal, unoccluded, aSeed, aRays));
            return;
        }

        const int patch = aHit == -2 ? mGroundPatch : (size_t(aHit) < mTrianglePatches.size() ? mTrianglePatches[size_t(aHit)] : -1);
        // the side of the patch the view ray meets has its own tree
        static const DemoBakeEntry cPending;
        const bool known = patch >= 0 && size_t(patch) < mPatchNormals.size();
        const size_t side = known && mPatchNormals[size_t(patch)].dot(normal) < 0.0 ? DemoBakedScene::BACK : DemoBakedScene::FRONT;
        const DemoBakeEntry& entry = known ? mEntries[DemoBakedScene::SIDE_COUNT * size_t(patch) + side] : cPending;
        switch (entry.status)
        {
        case DemoBakeStatus::TREE:
            lightFromTree(*entry.tree, aPoint, normal, aSample, aVisited);
            return;
        case DemoBakeStatus::UNLIT:
            aSample.kind = RECEIVER;
            aSample.unoccluded = float(getUnoccluded(aPoint, normal));
            return;
        case DemoBakeStatus::TIMED_OUT:
        case DemoBakeStatus::FAILED:
            aSample.kind = UNRESOLVED;
            return;
        default:
            // not baked yet: the flat shading
            aSample.kind = SURFACE;
            aSample.shade = float(0.2 + 0.6 * std::fabs(normal.dot(aUnit)));
            return;
        }
    }

    void DemoRayTracer::tracePixel(const Camera& aCamera, int x, int y, Pixel& aPixel, size_t& aVisited, size_t& aRays) const
    {
        // a regular grid of side x side rays in the pixel (its center for one)
        const int side = mSupersampling;
        const double pixelWidth = aCamera.viewport[2] / double(mWidth);
        const double pixelHeight = aCamera.viewport[3] / double(mHeight);
        for (int j = 0; j < side; j++)
        {
            for (int i = 0; i < side; i++)
            {
                const double wx = aCamera.viewport[0] + (x + (i + 0.5) / side) * pixelWidth;
                const double wy = aCamera.viewport[1] + (mHeight - 1 - y + (j + 0.5) / side) * pixelHeight;
                // a seed per ray: the light samples differ from one ray of the pixel to the next
                const unsigned seed = ((unsigned(y) * unsigned(mWidth) + unsigned(x)) * unsigned(side * side) + unsigned(j * side + i)) * 2654435761u + 1u;
                Sample sample;
                traceSample(aCamera, wx, wy, seed, sample, aVisited, aRays);
                if (aPixel.samples == 0)
                    aPixel.hit = sample.hit;
                aPixel.samples++;
                if (sample.kind == SURFACE)
                {
                    aPixel.surface++;
                    aPixel.shade += sample.shade;
                }
                else if (sample.kind == UNRESOLVED)
                {
                    aPixel.unresolved++;
                }
                else if (sample.kind == RECEIVER)
                {
                    aPixel.receiver++;
                    aPixel.visible += sample.visible;
                    aPixel.undecided += sample.undecided;
                    aPixel.ratio += sample.unoccluded > 0.0f ? sample.visible / sample.unoccluded : 0.0f;
                    aPixel.unoccluded = std::max(aPixel.unoccluded, sample.unoccluded);
                }
            }
        }
    }

    void DemoRayTracer::render(const Camera& aCamera, int aWidth, std::atomic<float>& aProgress, const std::atomic<bool>& aStop)
    {
        const auto start = std::chrono::steady_clock::now();
        mWidth = std::max(1, aWidth);
        mHeight = std::max(1, int(std::lround(double(mWidth) * aCamera.viewport[3] / std::max(1, aCamera.viewport[2]))));
        mPixels.assign(size_t(mWidth) * mHeight, Pixel());
        mStatistics = Statistics();
        aProgress = 0.0f;

        // the rows are shared by the threads, interleaved
        const int threads = std::max(1, int(std::thread::hardware_concurrency()));
        std::atomic<int> rowsDone(0);
        std::vector<size_t> visited(threads, 0), rays(threads, 0);
        std::vector<std::thread> workers;
        for (int w = 0; w < threads; w++)
        {
            workers.emplace_back([&, w]()
            {
                for (int y = w; y < mHeight && !aStop; y += threads)
                {
                    for (int x = 0; x < mWidth; x++)
                        tracePixel(aCamera, x, y, mPixels[size_t(y) * mWidth + x], visited[w], rays[w]);
                    aProgress = float(++rowsDone) / float(mHeight);
                }
            });
        }
        for (std::thread& worker : workers)
            worker.join();

        size_t total = 0, receiverRays = 0;
        for (size_t v : visited)
            total += v;
        for (size_t r : rays)
            mStatistics.shadowRays += r;
        for (const Pixel& pixel : mPixels)
        {
            mStatistics.viewRays += pixel.samples;
            if (pixel.unresolved > 0)
                mStatistics.unresolvedPixels++;
            if (pixel.receiver == 0)
                continue;
            receiverRays += pixel.receiver;
            mStatistics.receiverPixels++;
            if (pixel.undecided > 0.0f)
                mStatistics.undecidedPixels++;
        }
        mStatistics.meanVisited = receiverRays > 0 ? double(total) / receiverRays : 0.0;
        mStatistics.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }

    void DemoRayTracer::getVisibilityRatios(std::vector<float>& someRatios) const
    {
        someRatios.resize(mPixels.size());
        for (size_t i = 0; i < mPixels.size(); i++)
        {
            const Pixel& pixel = mPixels[i];
            someRatios[i] = pixel.receiver == 0 ? -1.0f : pixel.ratio / pixel.receiver;
        }
    }

    void DemoRayTracer::getHits(std::vector<int>& someHits) const
    {
        someHits.resize(mPixels.size());
        for (size_t i = 0; i < mPixels.size(); i++)
            someHits[i] = mPixels[i].hit;
    }

    void DemoRayTracer::compose(Shading aShading, std::vector<unsigned char>& someRGBA) const
    {
        someRGBA.assign(size_t(mWidth) * mHeight * 4, 255);
        float brightest = 0.0f;
        for (const Pixel& pixel : mPixels)
            brightest = std::max(brightest, pixel.unoccluded);
        const float background[3] = { 0.12f, 0.12f, 0.14f };
        const float tint[3] = { 1.0f, 0.97f, 0.9f };
        const float unresolved[3] = { 0.85f, 0.2f, 0.75f };   /* scene mode: a patch whose query timed out or failed */
        for (size_t i = 0; i < mPixels.size(); i++)
        {
            const Pixel& pixel = mPixels[i];
            float r = background[0], g = background[1], b = background[2];
            if (pixel.samples > 0)
            {
                // the receiver: the mean of its rays, then the display gamma
                float value = 0.0f;
                if (pixel.receiver > 0)
                {
                    value = aShading == IRRADIANCE ? (brightest > 0.0f ? pixel.visible / pixel.receiver / brightest : 0.0f) : pixel.ratio / pixel.receiver;
                    value = std::pow(std::min(1.0f, std::max(0.0f, value)), 1.0f / 2.2f);
                }
                // the colors of the rays, by their share of the pixel: surfaces, receiver, and background for the others
                const float backgroundRays = float(pixel.samples - pixel.surface - pixel.receiver - pixel.unresolved);
                const float inverse = 1.0f / float(pixel.samples);
                float* channels[3] = { &r, &g, &b };
                for (int c = 0; c < 3; c++)
                    *channels[c] = (pixel.shade + float(pixel.receiver) * value * tint[c] + float(pixel.unresolved) * unresolved[c] + backgroundRays * background[c]) * inverse;
            }
            someRGBA[4 * i] = (unsigned char)std::lround(255.0f * r);
            someRGBA[4 * i + 1] = (unsigned char)std::lround(255.0f * g);
            someRGBA[4 * i + 2] = (unsigned char)std::lround(255.0f * b);
        }
    }
}
