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
#include <limits>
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
        /* The receiver test: the origin of the view ray kept out by this share of it (the triangles: see DemoRayCaster). */
        const double cEpsilon = 1e-9;

        /* The tiles of the image: square, of this many pixels a side. */
        const int cTileSide = 8;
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

    void DemoRayTracer::setScene(const VisibilityLightGeometry& aLight, std::vector<MathVector3d> aGround, std::shared_ptr<const DemoBakedScene> aBake, int aSamples,
        bool aLightGeometry)
    {
        mLightGeometry = aLightGeometry;
        mMethod = aBake != nullptr ? SPLIT_TREE : MONTE_CARLO;
        mSceneMode = true;
        mTree = nullptr;
        mEntries.clear();
        mPatchNormals.clear();
        mTrianglePatches.clear();
        mGroundPatch = -1;
        mGroundTiles = GroundTiles();
        if (aBake != nullptr)
        {
            for (size_t p = 0; p < aBake->getPatches().size(); p++)
            {
                for (size_t side = 0; side < DemoBakedScene::SIDE_COUNT; side++)
                    mEntries.push_back(aBake->getEntry(0, p, side));
                mPatchNormals.push_back(aBake->getPatches()[p].normal);
            }
            mTrianglePatches = aBake->getTrianglePatches();
            const std::vector<size_t>& grounds = aBake->getGroundPatches();
            if (grounds.size() == 1)
                mGroundPatch = int(grounds[0]);
            else if (grounds.size() > 1)
            {
                // the tiles of a split ground, binned on a grid of about one tile per cell
                GroundTiles& tiles = mGroundTiles;
                DemoReceiverGrouping::getBasis(aBake->getPatches()[grounds[0]].normal, tiles.u, tiles.v);
                double u0 = std::numeric_limits<double>::max(), v0 = u0, u1 = -u0, v1 = -u0, size = 0.0;
                for (size_t p : grounds)
                {
                    std::vector<std::pair<double, double>> polygon;
                    double tu0 = std::numeric_limits<double>::max(), tu1 = -tu0;
                    for (const MathVector3d& x : aBake->getPatches()[p].polygon)
                    {
                        polygon.push_back(std::make_pair(x.dot(tiles.u), x.dot(tiles.v)));
                        u0 = std::min(u0, polygon.back().first);
                        u1 = std::max(u1, polygon.back().first);
                        v0 = std::min(v0, polygon.back().second);
                        v1 = std::max(v1, polygon.back().second);
                        tu0 = std::min(tu0, polygon.back().first);
                        tu1 = std::max(tu1, polygon.back().first);
                    }
                    size = std::max(size, tu1 - tu0);
                    tiles.patches.push_back(int(p));
                    tiles.polygons.push_back(polygon);
                }
                tiles.cell = std::max(size, 1e-30);
                tiles.u0 = u0;
                tiles.v0 = v0;
                tiles.columns = std::max(1, int(std::ceil((u1 - u0) / tiles.cell)));
                tiles.rows = std::max(1, int(std::ceil((v1 - v0) / tiles.cell)));
                tiles.tolerance = 1e-9 * tiles.cell;
                tiles.bins.assign(size_t(tiles.columns) * size_t(tiles.rows), std::vector<int>());
                for (size_t t = 0; t < tiles.polygons.size(); t++)
                {
                    double a0 = std::numeric_limits<double>::max(), b0 = a0, a1 = -a0, b1 = -a0;
                    for (const std::pair<double, double>& x : tiles.polygons[t])
                    {
                        a0 = std::min(a0, x.first);
                        a1 = std::max(a1, x.first);
                        b0 = std::min(b0, x.second);
                        b1 = std::max(b1, x.second);
                    }
                    const int i0 = std::max(0, int(std::floor((a0 - u0) / tiles.cell))), i1 = std::min(tiles.columns - 1, int(std::floor((a1 - u0) / tiles.cell)));
                    const int j0 = std::max(0, int(std::floor((b0 - v0) / tiles.cell))), j1 = std::min(tiles.rows - 1, int(std::floor((b1 - v0) / tiles.cell)));
                    for (int j = j0; j <= j1; j++)
                        for (int i = i0; i <= i1; i++)
                            tiles.bins[size_t(j) * size_t(tiles.columns) + size_t(i)].push_back(int(t));
                }
            }
        }
        mLight = aLight;
        mGround = std::move(aGround);
        mSamples = std::max(1, aSamples);
    }

    int DemoRayTracer::findGroundPatch(const MathVector3d& aPoint) const
    {
        const GroundTiles& tiles = mGroundTiles;
        if (tiles.patches.empty())
            return mGroundPatch;
        const double pu = aPoint.dot(tiles.u), pv = aPoint.dot(tiles.v);
        const int i = int(std::floor((pu - tiles.u0) / tiles.cell)), j = int(std::floor((pv - tiles.v0) / tiles.cell));
        // the cell of the point, and its neighbours for a point on a border of the grid
        for (int dj = 0; dj <= 1; dj++)
        {
            for (int di = 0; di <= 1; di++)
            {
                const int ci = std::max(0, std::min(tiles.columns - 1, i - di)), cj = std::max(0, std::min(tiles.rows - 1, j - dj));
                for (int t : tiles.bins[size_t(cj) * size_t(tiles.columns) + size_t(ci)])
                {
                    const std::vector<std::pair<double, double>>& polygon = tiles.polygons[size_t(t)];
                    bool inside = true;
                    for (size_t k = 0; k < polygon.size() && inside; k++)
                    {
                        const std::pair<double, double>& a = polygon[k];
                        const std::pair<double, double>& b = polygon[(k + 1) % polygon.size()];
                        const double du = b.first - a.first, dv = b.second - a.second;
                        const double length = std::sqrt(du * du + dv * dv);
                        inside = du * (pv - a.second) - dv * (pu - a.first) >= -tiles.tolerance * length;
                    }
                    if (inside)
                        return tiles.patches[size_t(t)];
                }
            }
        }
        return -1;
    }

    void DemoRayTracer::setTriangles(std::vector<MathVector3d> someTriangles)
    {
        mTriangles = std::move(someTriangles);
        mCaster.build(mTriangles, mEmbree, mPacketWidth);
        mOffset = mTriangles.size() < 3 ? 1e-9 : 1e-7 * std::max(1e-30, mCaster.getDiagonal());
    }

    void DemoRayTracer::setEmbree(bool anEmbree, int aPacketWidth)
    {
        mEmbree = anEmbree;
        mPacketWidth = aPacketWidth;
        if (!mTriangles.empty())
            mCaster.build(mTriangles, mEmbree, mPacketWidth);
    }

    double DemoRayTracer::hitReceiver(const MathVector3d& o, const MathVector3d& d) const
    {
        // the receiver, a convex polygon
        const std::vector<MathVector3d>& receiver = mSceneMode ? mGround : mLight.getReceiver();
        double t = 1.0, found = -1.0;
        for (size_t i = 1; i + 1 < receiver.size(); i++)
        {
            const double h = DemoRayCaster::hitTriangle(o, d, receiver[0], receiver[i], receiver[i + 1]);
            if (h > cEpsilon && h < t)
            {
                t = h;
                found = h;
            }
        }
        return found;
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

        /* The part of a segment where (s - x).n >= 0 (empty when none is). */
        std::vector<MathVector3d> clipSegmentInFront(const std::vector<MathVector3d>& aSegment, const MathVector3d& x, const MathVector3d& n)
        {
            const MathVector3d& a = aSegment[0];
            const MathVector3d& b = aSegment[1];
            const double da = (a - x).dot(n), db = (b - x).dot(n);
            if (da >= 0.0 && db >= 0.0)
                return aSegment;
            if (da <= 0.0 && db <= 0.0)
                return std::vector<MathVector3d>();
            const MathVector3d middle = a + (b - a) * (da / (da - db));
            return da > 0.0 ? std::vector<MathVector3d>{ a, middle } : std::vector<MathVector3d>{ middle, b };
        }

        /* The form factor from x of normal n of the part of aPolygon in front of it; for a segment light, or a fragment
        of one (two vertices), its irradiance (see MathLineForms::getSegmentIrradiance). */
        double getFrontFormFactor(const MathVector3d& x, const MathVector3d& n, const std::vector<MathVector3d>& aPolygon)
        {
            if (aPolygon.size() == 2)
            {
                const std::vector<MathVector3d> segment = clipSegmentInFront(aPolygon, x, n);
                return segment.empty() ? 0.0 : MathLineForms::getSegmentIrradiance(x, n, segment[0], segment[1]);
            }
            const std::vector<MathVector3d> front = clipInFront(aPolygon, x, n);
            return front.size() < 3 ? 0.0 : MathLineForms::getFormFactor(x, n, front);
        }
    }

    void DemoRayTracer::addLightSamples(const MathVector3d& x, const MathVector3d& n, double anUnoccluded, size_t aView, Tile& aTile) const
    {
        LightEstimate& estimate = aTile.estimates[aView];
        estimate.sampled = true;
        estimate.unoccluded = anUnoccluded;
        auto add = [&](const MathVector3d& aDirection, double aWeight)
        {
            estimate.weights += aWeight;
            aTile.shadowRays.add(x, aDirection, 1.0);
            aTile.shadowViews.push_back(aView);
            aTile.shadowWeights.push_back(aWeight);
        };
        if (anUnoccluded <= 0.0)
            return;
        switch (mLight.getKind())
        {
        case VisibilityLightType::POINT:
            add(mLight.getPoint() - x, 1.0);
            return;
        case VisibilityLightType::DIRECTIONAL:
        {
            // the ray through x back to the plane of the light (anUnoccluded > 0: x is past it)
            const MathVector3d ray = mLight.getRayToLightPlane(x);
            if (!ray.isZero(0.0))
                add(ray, 1.0);
            return;
        }
        case VisibilityLightType::AREA:
            break;
        default:
            return;
        }

        if (mLight.getSource().size() == 2)
        {
            // a segment light: N points on its part in front of the surface, one per stratum, weighted by cos / r^2
            const std::vector<MathVector3d> segment = clipSegmentInFront(mLight.getSource(), x, n);
            if (segment.empty())
                return;
            std::mt19937 generator(aTile.seeds[aView]);
            std::uniform_real_distribution<double> uniform(0.0, 1.0);
            for (int i = 0; i < mSamples; i++)
            {
                const MathVector3d d = segment[0] + (segment[1] - segment[0]) * ((i + uniform(generator)) / mSamples) - x;
                const double r2 = d.dot(d);
                const double cosine = n.dot(d);
                if (r2 > 0.0 && cosine > 0.0)
                    add(d, cosine / (r2 * std::sqrt(r2)));
            }
            return;
        }

        /* N points on the source, stratified: sqrt(N) x sqrt(N) jittered strata of the unit square, u picking the
        triangle of the fan by its share of the area (and rescaled within it), the pair mapped uniformly on it. The
        visible form factor is the unoccluded one (exact) times the kernel-weighted share of the free rays: a ratio
        estimator, exact without occluders. The points are taken on the part of the source in front of the surface,
        as the unoccluded form factor is: a light the surface plane cuts near its edge would otherwise get no sample
        on its lit sliver, and read as shadowed. */
        const std::vector<MathVector3d> source = clipInFront(mLight.getSource(), x, n);
        if (source.size() < 3)
            return;
        const MathVector3d& sourceNormal = mLight.getSourceNormal();
        std::vector<double> cumulative;
        double total = 0.0;
        for (size_t i = 1; i + 1 < source.size(); i++)
        {
            total += MathVector3d::cross(source[i] - source[0], source[i + 1] - source[0]).getNorm();
            cumulative.push_back(total);
        }
        if (total <= 0.0)
            return;
        std::mt19937 generator(aTile.seeds[aView]);
        std::uniform_real_distribution<double> uniform(0.0, 1.0);
        const int side = std::max(1, int(std::lround(std::sqrt(double(mSamples)))));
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
                add(d, cosine * std::fabs(sourceNormal.dot(d)) / (r2 * r2));
            }
        }
    }

    void DemoRayTracer::shadeSample(const MathVector3d& point, int hit, const MathVector3d& unit, size_t aView, Tile& aTile, size_t& aVisited) const
    {
        Sample& sample = aTile.samples[aView];
        sample.hit = hit;
        if (mSceneMode)
        {
            shadeSceneSample(point, hit, unit, aView, aTile, aVisited);
            return;
        }
        if (hit == -2)
        {
            sample.kind = RECEIVER;
            if (!mShadows)
            {
                // no shadow: the whole light in front of the side of the receiver it is on
                MathVector3d normal = mLight.getReceiverNormal();
                if (normal.dot(mLight.getPoint() - point) < 0.0)
                    normal = normal * -1.0;
                sample.unoccluded = float(getUnoccluded(point, normal));
                sample.visible = sample.unoccluded;
                return;
            }
            if (mMethod == SPLIT_TREE)
            {
                const VisibilitySplitTree::Lighting lighting = mTree->light(point, mLight.getReceiverNormal());
                sample.visible = float(lighting.visible);
                sample.undecided = float(lighting.undecided);
                sample.unoccluded = float(lighting.unoccluded);
                aVisited += lighting.visited;
            }
            else
            {
                // the side of the receiver the light is on
                MathVector3d normal = mLight.getReceiverNormal();
                if (normal.dot(mLight.getPoint() - point) < 0.0)
                    normal = normal * -1.0;
                const double unoccluded = mLight.getUnoccluded(point, normal);
                sample.unoccluded = float(unoccluded);
                addLightSamples(point, normal, unoccluded, aView, aTile);
            }
            return;
        }
        // a surface of the scene: lit by a light at the eye
        const MathVector3d& a = mTriangles[3 * hit];
        MathVector3d normal = MathVector3d::cross(mTriangles[3 * hit + 1] - a, mTriangles[3 * hit + 2] - a);
        const double length = normal.getNorm();
        sample.kind = SURFACE;
        sample.shade = float(0.2 + 0.6 * (length > 0.0 ? std::fabs(normal.dot(unit)) / length : 0.0));
    }

    double DemoRayTracer::getUnoccluded(const MathVector3d& x, const MathVector3d& n) const
    {
        switch (mLight.getKind())
        {
        case VisibilityLightType::AREA:
            return getFrontFormFactor(x, n, mLight.getSource());
        case VisibilityLightType::POINT:
            return (mLight.getPoint() - x).dot(n) > 0.0 ? mLight.getUnoccluded(x, n) : 0.0;
        case VisibilityLightType::DIRECTIONAL:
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
        if (aTree.getKind() == VisibilityLightType::AREA)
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

    void DemoRayTracer::shadeSceneSample(const MathVector3d& aPoint, int aHit, const MathVector3d& aUnit, size_t aView, Tile& aTile, size_t& aVisited) const
    {
        Sample& aSample = aTile.samples[aView];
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

        // the ground only: the triangles get the flat shading (a bake without them has no patch for them either)
        if (aHit >= 0 && !mLightGeometry)
        {
            aSample.kind = SURFACE;
            aSample.shade = float(0.2 + 0.6 * std::fabs(normal.dot(aUnit)));
            return;
        }

        // no shadow: the whole light in front of the side met, without a tree or a shadow ray
        if (!mShadows)
        {
            aSample.kind = RECEIVER;
            aSample.unoccluded = float(getUnoccluded(aPoint, normal));
            aSample.visible = aSample.unoccluded;
            return;
        }

        if (mMethod == MONTE_CARLO)
        {
            const double unoccluded = getUnoccluded(aPoint, normal);
            aSample.kind = RECEIVER;
            aSample.unoccluded = float(unoccluded);
            addLightSamples(aPoint + normal * mOffset, normal, unoccluded, aView, aTile);
            return;
        }

        const int patch = aHit == -2 ? findGroundPatch(aPoint) : (size_t(aHit) < mTrianglePatches.size() ? mTrianglePatches[size_t(aHit)] : -1);
        // the side of the patch the view ray meets has its own tree
        static const DemoBakeEntry cPending;
        const bool known = patch >= 0 && size_t(patch) < mPatchNormals.size();
        const size_t side = known && mPatchNormals[size_t(patch)].dot(normal) < 0.0 ? DemoBakedScene::BACK : DemoBakedScene::FRONT;
        const DemoBakeEntry& entry = known ? mEntries[DemoBakedScene::SIDE_COUNT * size_t(patch) + side] : cPending;
        switch (entry.status)
        {
        case DemoBakeStatus::TREE:
            // a bake of the shadow discontinuities alone has no tree: the flat shading, as a patch not baked yet
            if (entry.tree == nullptr)
            {
                aSample.kind = SURFACE;
                aSample.shade = float(0.2 + 0.6 * std::fabs(normal.dot(aUnit)));
                return;
            }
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

    bool DemoRayTracer::isBackFace(int aHit, const MathVector3d& aDirection) const
    {
        const MathVector3d& a = mTriangles[3 * size_t(aHit)];
        return MathVector3d::cross(mTriangles[3 * size_t(aHit) + 1] - a, mTriangles[3 * size_t(aHit) + 2] - a).dot(aDirection) > 0.0;
    }

    void DemoRayTracer::castViewRays(Tile& aTile) const
    {
        DemoRayBatch& rays = aTile.viewRays;
        /* The closest triangle of a ray of aBatch, which runs along view ray r from its t aStart: the float cast of
        Embree reaches beyond the end (see DemoRayCaster), the triangle hides the end only when it is in front of it by
        more than the margin of the BVH, in double, as the BVH decides. */
        auto resolve = [this, &rays, &aTile](const DemoRayBatch& aBatch, size_t k, size_t r, double aStart)
        {
            const double end = aTile.groundEnds[r] >= 0.0 ? aTile.groundEnds[r] : 1.0;
            int hit = aBatch.hits[k];
            double t = hit >= 0 ? aBatch.ends[k] : end - aStart;
            if (hit >= 0 && mCaster.isEmbree())
            {
                const double h = DemoRayCaster::hitTriangle(aBatch.origins[k], aBatch.directions[k], mTriangles[3 * hit], mTriangles[3 * hit + 1], mTriangles[3 * hit + 2]);
                if (h > cEpsilon && h < end - aStart - cEpsilon)
                    t = h;
                else
                    hit = -1;
            }
            rays.hits[r] = hit;
            rays.ends[r] = hit >= 0 ? aStart + t : end;
        };
        mCaster.castClosest(rays);
        for (size_t r = 0; r < rays.size(); r++)
            resolve(rays, r, r, 0.0);
        if (!mBackfaceCulling)
            return;

        /* Backface culling: the rays on a back face cast again from just beyond it, until each meets a front face, or
        nothing before its end (given up after a number of back faces in a row, as if it met none). */
        const int cMaximumPasses = 32;
        const double cPass = 1e-7;   // the step beyond the back face, in the t of the ray (the near plane to the far one)
        aTile.passing.clear();
        for (size_t r = 0; r < rays.size(); r++)
            if (rays.hits[r] >= 0 && isBackFace(rays.hits[r], rays.directions[r]))
                aTile.passing.push_back(r);
        for (int pass = 0; pass < cMaximumPasses && !aTile.passing.empty(); pass++)
        {
            aTile.passRays.clear();
            aTile.passingNext.clear();
            std::vector<double> starts(aTile.passing.size());
            for (size_t k = 0; k < aTile.passing.size(); k++)
            {
                const size_t r = aTile.passing[k];
                const double end = aTile.groundEnds[r] >= 0.0 ? aTile.groundEnds[r] : 1.0;
                starts[k] = rays.ends[r] + cPass;
                aTile.passRays.add(rays.origins[r] + rays.directions[r] * starts[k], rays.directions[r], std::max(0.0, end - starts[k]));
            }
            mCaster.castClosest(aTile.passRays);
            for (size_t k = 0; k < aTile.passing.size(); k++)
            {
                const size_t r = aTile.passing[k];
                if (aTile.passRays.ends[k] <= 0.0)
                {
                    // the back face lies on the end: nothing in between
                    rays.hits[r] = -1;
                    rays.ends[r] = aTile.groundEnds[r] >= 0.0 ? aTile.groundEnds[r] : 1.0;
                    continue;
                }
                resolve(aTile.passRays, k, r, starts[k]);
                if (rays.hits[r] >= 0 && isBackFace(rays.hits[r], rays.directions[r]))
                    aTile.passingNext.push_back(r);
            }
            aTile.passing.swap(aTile.passingNext);
        }
        for (size_t r : aTile.passing)
        {
            rays.hits[r] = -1;
            rays.ends[r] = aTile.groundEnds[r] >= 0.0 ? aTile.groundEnds[r] : 1.0;
        }
    }

    void DemoRayTracer::traceTile(const visilib::DemoCamera& aCamera, int x0, int y0, int x1, int y1, Tile& aTile, size_t& aVisited, size_t& aRays)
    {
        aTile.viewRays.clear();
        aTile.groundEnds.clear();
        aTile.seeds.clear();
        aTile.pixels.clear();
        aTile.samples.clear();
        aTile.estimates.clear();
        aTile.shadowRays.clear();
        aTile.shadowViews.clear();
        aTile.shadowWeights.clear();
        std::vector<int> rays;   // the view ray of each sample (-1: the window point has no ray)

        // 1. the view rays: a regular grid of side x side rays in each pixel (its center for one), from the near plane
        // to the far plane of the view, and the receiver along each
        const int side = mSupersampling;
        const double pixelWidth = aCamera.viewport[2] / double(mWidth);
        const double pixelHeight = aCamera.viewport[3] / double(mHeight);
        for (int y = y0; y < y1; y++)
        {
            for (int x = x0; x < x1; x++)
            {
                for (int j = 0; j < side; j++)
                {
                    for (int i = 0; i < side; i++)
                    {
                        const double wx = aCamera.viewport[0] + (x + (i + 0.5) / side) * pixelWidth;
                        const double wy = aCamera.viewport[1] + (mHeight - 1 - y + (j + 0.5) / side) * pixelHeight;
                        // a seed per ray: the light samples differ from one ray of the pixel to the next
                        aTile.seeds.push_back(((unsigned(y) * unsigned(mWidth) + unsigned(x)) * unsigned(side * side) + unsigned(j * side + i)) * 2654435761u + 1u);
                        aTile.pixels.push_back(y * mWidth + x);
                        aTile.samples.push_back(Sample());
                        aTile.estimates.push_back(LightEstimate());
                        double nx, ny, nz, fx, fy, fz;
                        if (gluUnProject(wx, wy, 0.0, aCamera.modelview.data(), aCamera.projection.data(), aCamera.viewport, &nx, &ny, &nz) != GL_TRUE
                            || gluUnProject(wx, wy, 1.0, aCamera.modelview.data(), aCamera.projection.data(), aCamera.viewport, &fx, &fy, &fz) != GL_TRUE)
                        {
                            rays.push_back(-1);
                            continue;
                        }
                        const MathVector3d origin(nx, ny, nz);
                        const MathVector3d direction(fx - nx, fy - ny, fz - nz);
                        const double ground = hitReceiver(origin, direction);
                        rays.push_back(int(aTile.viewRays.size()));
                        // a triangle hides the receiver only when it is in front of it
                        aTile.viewRays.add(origin, direction, ground >= 0.0 ? ground : 1.0);
                        aTile.groundEnds.push_back(ground);
                    }
                }
            }
        }

        // 2. the view rays cast together, then what each meets
        castViewRays(aTile);
        for (size_t s = 0; s < aTile.samples.size(); s++)
        {
            const int r = rays[s];
            if (r < 0)
                continue;
            int hit = aTile.viewRays.hits[size_t(r)];
            const double ground = aTile.groundEnds[size_t(r)];
            const MathVector3d& origin = aTile.viewRays.origins[size_t(r)];
            const MathVector3d& direction = aTile.viewRays.directions[size_t(r)];
            const double t = aTile.viewRays.ends[size_t(r)];
            if (hit < 0 && ground < 0.0)
                continue;
            if (hit < 0)
                hit = -2;
            shadeSample(origin + direction * t, hit, direction * (1.0 / direction.getNorm()), s, aTile, aVisited);
        }

        // 3. Monte Carlo: the shadow rays of all the points cast together, the free ones summed back to their point
        mCaster.castOccluded(aTile.shadowRays);
        aRays += aTile.shadowRays.size();
        for (size_t k = 0; k < aTile.shadowRays.size(); k++)
            if (aTile.shadowRays.hits[k] == 0)
                aTile.estimates[aTile.shadowViews[k]].free += aTile.shadowWeights[k];
        for (size_t s = 0; s < aTile.samples.size(); s++)
        {
            const LightEstimate& estimate = aTile.estimates[s];
            if (estimate.sampled)
                aTile.samples[s].visible = float(estimate.weights > 0.0 ? estimate.unoccluded * estimate.free / estimate.weights : 0.0);
        }

        // 4. the pixels
        for (size_t s = 0; s < aTile.samples.size(); s++)
        {
            const Sample& sample = aTile.samples[s];
            Pixel& pixel = mPixels[size_t(aTile.pixels[s])];
            if (pixel.samples == 0)
                pixel.hit = sample.hit;
            pixel.samples++;
            if (sample.kind == SURFACE)
            {
                pixel.surface++;
                pixel.shade += sample.shade;
            }
            else if (sample.kind == UNRESOLVED)
            {
                pixel.unresolved++;
            }
            else if (sample.kind == RECEIVER)
            {
                pixel.receiver++;
                pixel.visible += sample.visible;
                pixel.undecided += sample.undecided;
                pixel.ratio += sample.unoccluded > 0.0f ? sample.visible / sample.unoccluded : 0.0f;
                pixel.unoccluded = std::max(pixel.unoccluded, sample.unoccluded);
            }
        }
    }

    void DemoRayTracer::render(const visilib::DemoCamera& aCamera, int aWidth, std::atomic<float>& aProgress, const std::atomic<bool>& aStop)
    {
        const auto start = std::chrono::steady_clock::now();
        mWidth = std::max(1, aWidth);
        mHeight = std::max(1, int(std::lround(double(mWidth) * aCamera.viewport[3] / std::max(1, aCamera.viewport[2]))));
        mPixels.assign(size_t(mWidth) * mHeight, Pixel());
        mStatistics = Statistics();
        aProgress = 0.0f;

        // the tiles are handed out to the threads one at a time
        const int tilesX = (mWidth + cTileSide - 1) / cTileSide, tilesY = (mHeight + cTileSide - 1) / cTileSide;
        const int tileCount = tilesX * tilesY;
        const int threads = std::max(1, int(std::thread::hardware_concurrency()));
        std::atomic<int> nextTile(0), tilesDone(0);
        std::vector<size_t> visited(threads, 0), rays(threads, 0);
        std::vector<std::thread> workers;
        for (int w = 0; w < threads; w++)
        {
            workers.emplace_back([&, w]()
            {
                Tile tile;
                for (int t = nextTile++; t < tileCount && !aStop; t = nextTile++)
                {
                    const int x0 = (t % tilesX) * cTileSide, y0 = (t / tilesX) * cTileSide;
                    traceTile(aCamera, x0, y0, std::min(mWidth, x0 + cTileSide), std::min(mHeight, y0 + cTileSide), tile, visited[w], rays[w]);
                    aProgress = float(++tilesDone) / float(tileCount);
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
        mStatistics.embree = mCaster.isEmbree();
        mStatistics.packetWidth = mCaster.getPacketWidth();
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
