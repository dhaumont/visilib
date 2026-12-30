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

#include "demo_helper.h"
#include "visibility_lazy_ambient_occlusion.h"
#include "visibility_lazy_shadow.h"
#include "visibility_soft_shadow_volume.h"
#include <array>
#include <map>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <mutex>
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

        /* Lazy: the view rays of a band of tiles (their points wait in memory), and the points of a group. */
        const size_t cBandSamples = 2000000;
        const size_t cGroupPoints = 256;
        /* Lazy ambient occlusion: the largest side of a group, in radii. The occluders of a point are around it, not in one
        direction as for a light: a larger group meets many more, and its tree cuts the hemisphere of each point by the
        edges of all of them. */
        const double cGroupExtent = 0.1;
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
        mAmbient = false;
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
                {
                    mEntries.push_back(std::vector<DemoBakeEntry>());
                    for (size_t light = 0; light < aBake->getLightCount(p); light++)
                        mEntries.back().push_back(aBake->getEntry(light, p, side));
                }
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

    void DemoRayTracer::setAmbientOcclusion(double aRadius, bool aFalloff)
    {
        mAmbient = true;
        mRadius = std::max(aRadius, 1e-30);
        mFalloff = aFalloff;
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
        mLazyOccluders.reset();
        mLazyMeshes.reset();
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

        getLightSamples(x, n, aTile.seeds[aView], aTile.lightDirections, aTile.lightWeights);
        for (size_t i = 0; i < aTile.lightDirections.size(); i++)
            add(aTile.lightDirections[i], aTile.lightWeights[i]);
    }

    void DemoRayTracer::getLightSamples(const MathVector3d& x, const MathVector3d& n, unsigned aSeed, std::vector<MathVector3d>& someDirections, std::vector<double>& someWeights) const
    {
        someDirections.clear();
        someWeights.clear();
        auto add = [&](const MathVector3d& aDirection, double aWeight)
        {
            someDirections.push_back(aDirection);
            someWeights.push_back(aWeight);
        };
        if (mLight.getSource().size() == 2)
        {
            // a segment light: N points on its part in front of the surface, one per stratum, weighted by cos / r^2
            const std::vector<MathVector3d> segment = clipSegmentInFront(mLight.getSource(), x, n);
            if (segment.empty())
                return;
            std::mt19937 generator(aSeed);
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
        std::mt19937 generator(aSeed);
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

    void DemoRayTracer::addAmbientSamples(const MathVector3d& x, const MathVector3d& n, size_t aView, Tile& aTile) const
    {
        // sqrt(N) x sqrt(N) jittered strata of a disc, lifted to the hemisphere: the density of the directions is the cosine
        LightEstimate& estimate = aTile.estimates[aView];
        estimate.sampled = true;
        estimate.unoccluded = 1.0;
        MathVector3d u, v;
        DemoReceiverGrouping::getBasis(n, u, v);
        std::mt19937 generator(aTile.seeds[aView]);
        std::uniform_real_distribution<double> uniform(0.0, 1.0);
        const int side = std::max(1, int(std::lround(std::sqrt(double(mSamples)))));
        for (int i = 0; i < side; i++)
        {
            for (int j = 0; j < side; j++)
            {
                const double r2 = (i + uniform(generator)) / side;
                const double angle = 2.0 * M_PI * (j + uniform(generator)) / side;
                const double r = std::sqrt(r2);
                estimate.weights += 1.0;
                aTile.shadowRays.add(x, (u * (r * std::cos(angle)) + v * (r * std::sin(angle)) + n * std::sqrt(1.0 - r2)) * mRadius, 1.0);
                aTile.shadowViews.push_back(aView);
                aTile.shadowWeights.push_back(1.0);
            }
        }
    }

    MathVector3d DemoRayTracer::getSurfaceNormal(int aHit) const
    {
        MathVector3d normal(0, 0, 0);
        if (aHit >= 0)
            normal = MathVector3d::cross(mTriangles[3 * size_t(aHit) + 1] - mTriangles[3 * size_t(aHit)], mTriangles[3 * size_t(aHit) + 2] - mTriangles[3 * size_t(aHit)]);
        else if (mAmbient)
            for (size_t i = 1; i + 1 < mGround.size(); i++)
                normal += MathVector3d::cross(mGround[i] - mGround[0], mGround[i + 1] - mGround[0]);
        else
            normal = mLight.getReceiverNormal();
        const double length = normal.getNorm();
        return length > 0.0 ? normal * (1.0 / length) : MathVector3d(0, 0, 0);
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

    void DemoRayTracer::openFromTrees(const std::vector<DemoBakeEntry>& someEntries, const MathVector3d& x, const MathVector3d& n, float aFlatShade, Sample& aSample, size_t& aVisited) const
    {
        // every tile is needed: one not baked yet gives the flat shading, one timed out or failed leaves it unresolved
        aSample.kind = RECEIVER;
        for (const DemoBakeEntry& entry : someEntries)
        {
            if (entry.status == DemoBakeStatus::TIMED_OUT || entry.status == DemoBakeStatus::FAILED)
            {
                aSample.kind = UNRESOLVED;
                return;
            }
            if (entry.status == DemoBakeStatus::PENDING || (entry.status == DemoBakeStatus::TREE && entry.tree == nullptr))
                aSample.kind = SURFACE;
        }
        if (aSample.kind == SURFACE)
        {
            aSample.shade = aFlatShade;
            return;
        }
        double visible = 0.0, undecided = 0.0;
        VisibilitySplitTree::Fragments fragments;
        for (const DemoBakeEntry& entry : someEntries)
        {
            if (entry.status != DemoBakeStatus::TREE)
                continue;   // the back of a one-sided patch: closed
            entry.tree->queryFromPoint(x, fragments, true);
            aVisited += fragments.visited;
            for (const std::vector<MathVector3d>& fragment : fragments.visible)
                visible += getFrontFormFactor(x, n, fragment);
            for (const std::vector<MathVector3d>& fragment : fragments.undecided)
                undecided += getFrontFormFactor(x, n, fragment);
        }
        aSample.visible = float(std::min(1.0, visible));
        aSample.undecided = float(undecided);
        aSample.unoccluded = 1.0f;
    }

    void DemoRayTracer::shadeSceneSample(const MathVector3d& aPoint, int aHit, const MathVector3d& aUnit, size_t aView, Tile& aTile, size_t& aVisited) const
    {
        Sample& aSample = aTile.samples[aView];
        // the normal of the surface, on the side the view ray meets
        MathVector3d normal = getSurfaceNormal(aHit);
        if (normal.isZero(0.0))
        {
            aSample.kind = SURFACE;
            aSample.shade = 0.2f;
            return;
        }
        const bool back = normal.dot(aUnit) > 0.0;
        if (back)
            normal = normal * -1.0;

        // the ground only: the triangles get the flat shading (a bake without them has no patch for them either)
        if (aHit >= 0 && !mLightGeometry)
        {
            aSample.kind = SURFACE;
            aSample.shade = float(0.2 + 0.6 * std::fabs(normal.dot(aUnit)));
            return;
        }

        auto addLazyPoint = [&](unsigned char aSide, double anUnoccluded)
        {
            LazyPoint point;
            point.position = aPoint;
            point.hit = aHit;
            point.side = aSide;
            point.pixel = aTile.pixels[aView];
            point.seed = aTile.seeds[aView];
            point.unoccluded = float(anUnoccluded);
            aTile.lazyPoints.push_back(point);
        };
        if (mAmbient && mMethod != SPLIT_TREE)   // with a bake, see below
        {
            aSample.kind = RECEIVER;
            aSample.unoccluded = 1.0f;
            if (mMethod == LAZY)
                addLazyPoint(back ? 1 : 0, 1.0);
            else
                addAmbientSamples(aPoint + normal * mOffset, normal, aView, aTile);
            return;
        }

        // no shadow: the whole light in front of the side met, without a tree or a shadow ray
        if (!mShadows && !mAmbient)
        {
            aSample.kind = RECEIVER;
            aSample.unoccluded = float(getUnoccluded(aPoint, normal));
            aSample.visible = aSample.unoccluded;
            return;
        }

        if ((mMethod == LAZY || mMethod == SOFT_SHADOW_VOLUME) && mLight.getKind() == VisibilityLightType::AREA)
        {
            const double unoccluded = getUnoccluded(aPoint, normal);
            aSample.kind = RECEIVER;
            aSample.unoccluded = float(unoccluded);
            const bool beyond = mLight.getSource().size() > 2 && mLight.getSourceNormal().dot(aPoint - mLight.getSource()[0]) < 0.0;
            if (unoccluded > 0.0)
                addLazyPoint((unsigned char)((back ? 1 : 0) | (beyond ? 2 : 0)), unoccluded);
            return;
        }

        if (mMethod != SPLIT_TREE)
        {
            const double unoccluded = getUnoccluded(aPoint, normal);
            aSample.kind = RECEIVER;
            aSample.unoccluded = float(unoccluded);
            addLightSamples(aPoint + normal * mOffset, normal, unoccluded, aView, aTile);
            return;
        }

        const int patch = aHit == -2 ? findGroundPatch(aPoint) : (size_t(aHit) < mTrianglePatches.size() ? mTrianglePatches[size_t(aHit)] : -1);
        // the side of the patch the view ray meets has its own tree
        static const std::vector<DemoBakeEntry> cPending(1);
        const bool known = patch >= 0 && size_t(patch) < mPatchNormals.size();
        const size_t side = known && mPatchNormals[size_t(patch)].dot(normal) < 0.0 ? DemoBakedScene::BACK : DemoBakedScene::FRONT;
        const std::vector<DemoBakeEntry>& entries = known && !mEntries[DemoBakedScene::SIDE_COUNT * size_t(patch) + side].empty()
            ? mEntries[DemoBakedScene::SIDE_COUNT * size_t(patch) + side] : cPending;
        if (mAmbient)
        {
            openFromTrees(entries, aPoint, normal, float(0.2 + 0.6 * std::fabs(normal.dot(aUnit))), aSample, aVisited);
            return;
        }
        const DemoBakeEntry& entry = entries[0];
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
                        aTile.seeds.push_back(((unsigned(y) * unsigned(mWidth) + unsigned(x)) * unsigned(side * side) + unsigned(j * side + i)) * 2654435761u + 1u + mSeed);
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
            size_t visited = 0;
            const size_t rayCount = aTile.shadowRays.size();
            shadeSample(origin + direction * t, hit, direction * (1.0 / direction.getNorm()), s, aTile, visited);
            aVisited += visited;
            aTile.samples[s].visited = unsigned(visited);
            aTile.samples[s].shadowRays = unsigned(aTile.shadowRays.size() - rayCount);
        }

        // 3. Monte Carlo: the shadow rays of all the points cast together, the free ones summed back to their point
        aRays += aTile.shadowRays.size();
        if (mAmbient && mFalloff)
        {
            // the ambient occlusion with its falloff: an occluder leaves open the square root of its share of the radius
            mCaster.castClosest(aTile.shadowRays);
            for (size_t k = 0; k < aTile.shadowRays.size(); k++)
                aTile.estimates[aTile.shadowViews[k]].free += aTile.shadowRays.hits[k] < 0 ? 1.0 : std::sqrt(std::max(0.0, std::min(1.0, aTile.shadowRays.ends[k])));
        }
        else
        {
            mCaster.castOccluded(aTile.shadowRays);
            for (size_t k = 0; k < aTile.shadowRays.size(); k++)
                if (aTile.shadowRays.hits[k] == 0)
                    aTile.estimates[aTile.shadowViews[k]].free += aTile.shadowWeights[k];
        }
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
            PixelWork& work = mPixelWork[size_t(aTile.pixels[s])];
            if (pixel.samples == 0)
            {
                pixel.hit = sample.hit;
                work = PixelWork();
            }
            pixel.samples++;
            work.visited += sample.visited;
            work.shadowRays += sample.shadowRays;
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

    void DemoRayTracer::shadeLazyPoints(std::vector<LazyPoint>& somePoints, std::atomic<float>& aProgress, float aBegin, float anEnd, const std::atomic<bool>& aStop)
    {
        // the points of one triangle, seen from one side and on one side of the light, next to one another
        std::sort(somePoints.begin(), somePoints.end(), [](const LazyPoint& a, const LazyPoint& b)
        {
            return a.hit != b.hit ? a.hit < b.hit : (a.side != b.side ? a.side < b.side : a.pixel < b.pixel);
        });
        typedef std::pair<size_t, size_t> Range;
        std::vector<Range> ranges;   // the work left, the last one first
        for (size_t begin = 0; begin < somePoints.size();)
        {
            size_t end = begin + 1;
            while (end < somePoints.size() && somePoints[end].hit == somePoints[begin].hit && somePoints[end].side == somePoints[begin].side)
                end++;
            ranges.push_back(Range(begin, end));
            begin = end;
        }
        std::stable_sort(ranges.begin(), ranges.end(), [](const Range& a, const Range& b) { return a.second - a.first < b.second - b.first; });

        // the work of each point: tree nodes, or shadow rays for the soft shadow volume (its place no longer changes when it is lit)
        const std::unique_ptr<unsigned[]> costs(new unsigned[somePoints.size()]);

        std::mutex mutex;
        std::condition_variable changed;
        size_t working = 0;   // the ranges some thread is on: it may give back halves of them
        std::atomic<size_t> done(0);
        const bool segment = mLight.getSource().size() == 2;

        /* Soft shadow volume: the samples of each point of the group classified, the rays they still need cast together,
        then the weights of the samples seen summed, as Monte Carlo does with its rays. */
        struct VolumeWork
        {
            VisibilitySoftShadowVolume volume;
            std::vector<VisibilitySoftShadowVolume::Classification> classifications;
            std::vector<std::vector<MathVector3d>> directions;
            std::vector<std::vector<double>> weights;
            std::vector<MathVector3d> samples;
            std::vector<char> blocked, visible;
            DemoRayBatch rays;
        };
        auto shadeVolume = [&](const Range& aRange, VolumeWork& aWork, const MathVector3d& n, const std::vector<MathVector3d>& aSurface, Statistics& aStatistics)
        {
            auto clock = std::chrono::steady_clock::now();
            auto lap = [&](int aPhase)
            {
                const auto now = std::chrono::steady_clock::now();
                aStatistics.volumeSeconds[aPhase] += std::chrono::duration<double>(now - clock).count();
                clock = now;
            };
            aWork.volume.reset(*mLazyOccluders, mLight.getSource(), aSurface, n, mOffset);
            lap(0);
            const size_t count = aRange.second - aRange.first;
            aWork.classifications.resize(std::max(aWork.classifications.size(), count));
            aWork.directions.resize(std::max(aWork.directions.size(), count));
            aWork.weights.resize(std::max(aWork.weights.size(), count));
            aWork.rays.clear();
            for (size_t k = 0; k < count && !aStop; k++)
            {
                const LazyPoint& point = somePoints[aRange.first + k];
                const MathVector3d x = point.position + n * mOffset;   // where the shadow rays of Monte Carlo leave
                getLightSamples(x, n, point.seed, aWork.directions[k], aWork.weights[k]);
                aWork.samples.resize(aWork.directions[k].size());
                for (size_t s = 0; s < aWork.samples.size(); s++)
                    aWork.samples[s] = x + aWork.directions[k][s];
                lap(1);
                VisibilitySoftShadowVolume::Classification& classification = aWork.classifications[k];
                aWork.volume.classify(x, aWork.samples, classification);
                lap(2);
                for (size_t s : classification.rays)
                    aWork.rays.add(x, aWork.directions[k][s], 1.0);
                aStatistics.volumeTested += classification.tested;
                aStatistics.volumeProjected += classification.projected;
                aStatistics.volumeRays += classification.rays.size();
                costs[aRange.first + k] = unsigned(classification.rays.size());
            }
            mCaster.castOccluded(aWork.rays);
            lap(3);
            size_t next = 0;
            for (size_t k = 0; k < count && !aStop; k++)
            {
                LazyPoint& point = somePoints[aRange.first + k];
                const VisibilitySoftShadowVolume::Classification& classification = aWork.classifications[k];
                aWork.blocked.resize(classification.rays.size());
                for (size_t i = 0; i < classification.rays.size(); i++)
                    aWork.blocked[i] = aWork.rays.hits[next++] != 0;
                VisibilitySoftShadowVolume::resolve(classification, aWork.blocked, aWork.visible);
                double all = 0.0, seen = 0.0;
                for (size_t s = 0; s < aWork.weights[k].size(); s++)
                {
                    all += aWork.weights[k][s];
                    seen += aWork.visible[s] ? aWork.weights[k][s] : 0.0;
                }
                point.visible = all > 0.0 ? float(point.unoccluded * seen / all) : 0.0f;
                const size_t finished = ++done;
                if ((finished & 255) == 0)
                    aProgress = aBegin + (anEnd - aBegin) * float(finished) / float(somePoints.size());
            }
            aStatistics.volumePoints += count;
            aStatistics.lazyTrees++;
            aStatistics.lazyOccluders += aWork.volume.getFaceCount();
        };

        auto shade = [&](const Range& aRange, visilib::VisibilityLazyShadow& aShadow, visilib::VisibilityLazyAmbientOcclusion& anAmbient, VolumeWork& aVolume, const MathVector3d& n,
            const std::vector<MathVector3d>& aSurface, Statistics& aStatistics)
        {
            if (mMethod == SOFT_SHADOW_VOLUME && !mAmbient)
            {
                shadeVolume(aRange, aVolume, n, aSurface, aStatistics);
                return;
            }
            VisibilityLazyTree& tree = mAmbient ? anAmbient.getTree() : aShadow.getTree();
            if (mAmbient)
                anAmbient.reset(*mLazyOccluders, aSurface, n, mRadius, mFalloff);
            else
                aShadow.reset(*mLazyOccluders, mLight.getSource(), aSurface, n);
            for (size_t i = aRange.first; i < aRange.second && !aStop; i++)
            {
                LazyPoint& point = somePoints[i];
                const size_t visited = tree.getStatistics().visited;
                if (mAmbient)
                {
                    point.visible = float(1.0 - anAmbient.getOcclusion(point.position));
                }
                else
                {
                    const VisibilitySplitTree::Lighting lighting = aShadow.light(point.position, n);
                    point.visible = lighting.unoccluded > 0.0 ? float(std::min(1.0, lighting.visible / lighting.unoccluded) * point.unoccluded) : 0.0f;
                }
                costs[i] = unsigned(tree.getStatistics().visited - visited);
                const size_t count = ++done;
                if ((count & 255) == 0)
                    aProgress = aBegin + (anEnd - aBegin) * float(count) / float(somePoints.size());
            }
            aStatistics.lazyTrees++;
            aStatistics.lazyOccluders += tree.getOccluderCount();
            aStatistics.lazyNodes += tree.getStatistics().nodes;
            aStatistics.meanVisited += double(tree.getStatistics().visited);
        };

        auto work = [&](Statistics& aStatistics)
        {
            VisibilityLazyShadow shadow;
            VisibilityLazyAmbientOcclusion ambient;
            VolumeWork volume;
            std::unique_lock<std::mutex> lock(mutex);
            while (true)
            {
                changed.wait(lock, [&] { return !ranges.empty() || working == 0 || aStop; });
                if (ranges.empty() || aStop)
                    return;
                const Range range = ranges.back();
                ranges.pop_back();
                working++;
                lock.unlock();

                // the rectangle of the points in the plane of the surface
                const LazyPoint& first = somePoints[range.first];
                const MathVector3d n = getSurfaceNormal(first.hit) * ((first.side & 1) != 0 ? -1.0 : 1.0);
                const MathVector3d origin = first.position;
                MathVector3d u, v;
                DemoReceiverGrouping::getBasis(n, u, v);
                double u0 = 0.0, u1 = 0.0, v0 = 0.0, v1 = 0.0;
                for (size_t i = range.first; i < range.second; i++)
                {
                    const MathVector3d d = somePoints[i].position - origin;
                    u0 = std::min(u0, d.dot(u));
                    u1 = std::max(u1, d.dot(u));
                    v0 = std::min(v0, d.dot(v));
                    v1 = std::max(v1, d.dot(v));
                }
                if (range.second - range.first > cGroupPoints || (mAmbient && range.second - range.first > 1 && std::max(u1 - u0, v1 - v0) > cGroupExtent * mRadius))
                {
                    // too many, or too far apart: two halves, across the longer side
                    const size_t middle = (range.first + range.second) / 2;
                    const MathVector3d axis = u1 - u0 > v1 - v0 ? u : v;
                    std::nth_element(somePoints.begin() + long(range.first), somePoints.begin() + long(middle), somePoints.begin() + long(range.second),
                        [&axis](const LazyPoint& a, const LazyPoint& b) { return a.position.dot(axis) < b.position.dot(axis); });
                    lock.lock();
                    ranges.push_back(Range(range.first, middle));
                    ranges.push_back(Range(middle, range.second));
                    working--;
                    changed.notify_all();
                    continue;
                }
                // a little wider than the points, which are then inside; the part of it on their side of the light
                const double margin = 1e-9 * std::max(u1 - u0, v1 - v0);
                std::vector<MathVector3d> surface;
                if (margin > 0.0)
                {
                    u0 -= margin;
                    u1 += margin;
                    v0 -= margin;
                    v1 += margin;
                    surface = { origin + u * u0 + v * v0, origin + u * u1 + v * v0, origin + u * u1 + v * v1, origin + u * u0 + v * v1 };
                    if (!mAmbient && !segment)
                        surface = clipInFront(surface, mLight.getSource()[0], mLight.getSourceNormal() * ((first.side & 2) != 0 ? -1.0 : 1.0));
                }
                if (surface.size() >= 3)
                {
                    shade(range, shadow, ambient, volume, n, surface, aStatistics);
                }
                else
                {
                    // a single point, or points along the plane of the light: a tree for each
                    for (size_t i = range.first; i < range.second && !aStop; i++)
                        shade(Range(i, i + 1), shadow, ambient, volume, n, { somePoints[i].position }, aStatistics);
                }
                lock.lock();
                working--;
                if (working == 0 && ranges.empty())
                    changed.notify_all();
            }
        };
        const int threads = std::max(1, int(std::thread::hardware_concurrency()));
        std::vector<Statistics> statistics(static_cast<size_t>(threads));
        std::vector<std::thread> workers;
        for (int w = 0; w < threads; w++)
            workers.emplace_back([&, w]() { work(statistics[size_t(w)]); });
        for (std::thread& worker : workers)
            worker.join();
        for (const Statistics& s : statistics)
        {
            mStatistics.lazyTrees += s.lazyTrees;
            mStatistics.lazyOccluders += s.lazyOccluders;
            mStatistics.lazyNodes += s.lazyNodes;
            mStatistics.meanVisited += s.meanVisited;
            mStatistics.volumePoints += s.volumePoints;
            mStatistics.volumeTested += s.volumeTested;
            mStatistics.volumeProjected += s.volumeProjected;
            mStatistics.volumeRays += s.volumeRays;
            for (int phase = 0; phase < 4; phase++)
                mStatistics.volumeSeconds[phase] += s.volumeSeconds[phase];
            mStatistics.shadowRays += s.volumeRays;
        }

        if (aStop)
            return;
        unsigned PixelWork::* const cost = mMethod == SOFT_SHADOW_VOLUME && !mAmbient ? &PixelWork::shadowRays : &PixelWork::visited;
        for (size_t i = 0; i < somePoints.size(); i++)
        {
            const LazyPoint& point = somePoints[i];
            Pixel& pixel = mPixels[size_t(point.pixel)];
            pixel.visible += point.visible;
            pixel.ratio += point.unoccluded > 0.0f ? point.visible / point.unoccluded : 0.0f;
            mPixelWork[size_t(point.pixel)].*cost += costs[i];
        }
    }

    void DemoRayTracer::render(const visilib::DemoCamera& aCamera, int aWidth, std::atomic<float>& aProgress, const std::atomic<bool>& aStop)
    {
        const auto start = std::chrono::steady_clock::now();
        mWidth = std::max(1, aWidth);
        mHeight = std::max(1, int(std::lround(double(mWidth) * aCamera.viewport[3] / std::max(1, aCamera.viewport[2]))));
        mPixels.assign(size_t(mWidth) * mHeight, Pixel());
        mPixelWork.reset(new PixelWork[mPixels.size()]);
        mStatistics = Statistics();
        aProgress = 0.0f;

        // the tiles are handed out to the threads one at a time
        const int tilesX = (mWidth + cTileSide - 1) / cTileSide, tilesY = (mHeight + cTileSide - 1) / cTileSide;
        const int tileCount = tilesX * tilesY;
        const int threads = std::max(1, int(std::thread::hardware_concurrency()));
        std::vector<size_t> visited(threads, 0), rays(threads, 0);
        const bool areaShadows = !mAmbient && mShadows && mLight.getKind() == VisibilityLightType::AREA;
        const bool lazy = mSceneMode && ((mMethod == LAZY && (mAmbient || areaShadows)) || (mMethod == SOFT_SHADOW_VOLUME && areaShadows));
        if (lazy && mLazyOccluders == nullptr)
        {
            // the vertices of equal position merged: the faces then know their neighbours (the soft shadow volume skips
            // the edges between two faces seen from the same side)
            std::vector<float> vertices;
            std::vector<int> indices;
            std::map<std::array<float, 3>, int> welded;
            for (const MathVector3d& p : mTriangles)
            {
                const std::array<float, 3> key{ float(p.x), float(p.y), float(p.z) };
                const auto found = welded.emplace(key, int(vertices.size() / 3));
                if (found.second)
                    vertices.insert(vertices.end(), key.begin(), key.end());
                indices.push_back(found.first->second);
            }
            mLazyMeshes.reset(new HelperTriangleMeshContainer());
            if (!indices.empty())
                mLazyMeshes->add(new HelperTriangleMesh(vertices, indices));
            mLazyOccluders.reset(DemoHelper::createOccluderSet(mLazyMeshes.get(), mBvhLeafSize));
            mStatistics.occluderSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        }
        // the lazy method takes the rows of tiles by bands, lighting the points of a band together; the others, all at once
        const size_t rowSamples = size_t(mWidth) * size_t(cTileSide) * size_t(mSupersampling) * size_t(mSupersampling);
        const int bandRows = lazy ? int(std::max<size_t>(1, std::min<size_t>(size_t(tilesY), cBandSamples / std::max<size_t>(1, rowSamples)))) : tilesY;
        for (int row = 0; row < tilesY && !aStop; row += bandRows)
        {
            const int endTile = std::min(tilesY, row + bandRows) * tilesX;
            const float begin = float(row * tilesX) / float(tileCount), end = float(endTile) / float(tileCount);
            const float share = lazy ? 0.05f : 1.0f;   // the part of the time of a band its view rays are given
            const auto bandStart = std::chrono::steady_clock::now();
            std::atomic<int> nextTile(row * tilesX), tilesDone(0);
            std::vector<std::vector<LazyPoint>> points(static_cast<size_t>(threads));
            std::vector<std::thread> workers;
            for (int w = 0; w < threads; w++)
            {
                workers.emplace_back([&, w]()
                {
                    Tile tile;
                    for (int t = nextTile++; t < endTile && !aStop; t = nextTile++)
                    {
                        const int x0 = (t % tilesX) * cTileSide, y0 = (t / tilesX) * cTileSide;
                        traceTile(aCamera, x0, y0, std::min(mWidth, x0 + cTileSide), std::min(mHeight, y0 + cTileSide), tile, visited[w], rays[w]);
                        aProgress = begin + (end - begin) * share * float(++tilesDone) / float(endTile - row * tilesX);
                    }
                    points[size_t(w)].swap(tile.lazyPoints);
                });
            }
            for (std::thread& worker : workers)
                worker.join();
            if (lazy)
            {
                std::vector<LazyPoint> all;
                for (std::vector<LazyPoint>& some : points)
                {
                    all.insert(all.end(), some.begin(), some.end());
                    std::vector<LazyPoint>().swap(some);
                }
                mStatistics.viewSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - bandStart).count();
                shadeLazyPoints(all, aProgress, begin + (end - begin) * share, end, aStop);
            }
        }
        aProgress = 1.0f;

        size_t total = size_t(mStatistics.meanVisited), receiverRays = 0;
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
        // not part of the time of the image
        mStatistics.visitedPerPixel = getPixelCost(&PixelWork::visited);
        mStatistics.shadowRaysPerPixel = getPixelCost(&PixelWork::shadowRays);
    }

    DemoRayTracer::PixelCost DemoRayTracer::getPixelCost(unsigned PixelWork::* aCost) const
    {
        PixelCost cost;
        std::vector<unsigned> values;
        for (size_t i = 0; i < mPixels.size(); i++)
        {
            if (mPixels[i].samples == 0)
                continue;
            const unsigned value = mPixelWork[i].*aCost;
            cost.total += value;
            if (mPixels[i].receiver == 0)
                continue;
            if (values.empty() || value > cost.max)
            {
                cost.max = value;
                cost.worstX = int(i % size_t(mWidth));
                cost.worstY = int(i / size_t(mWidth));
            }
            values.push_back(value);
        }
        if (values.empty())
            return cost;
        cost.mean = double(cost.total) / double(values.size());
        // the nearest rank: the value of a pixel, never one in between
        auto getRank = [&](double aShare)
        {
            const size_t rank = std::min(values.size() - 1, size_t(std::max(0.0, std::ceil(aShare * double(values.size())) - 1.0)));
            std::nth_element(values.begin(), values.begin() + long(rank), values.end());
            return size_t(values[rank]);
        };
        cost.median = getRank(0.5);
        cost.p95 = getRank(0.95);
        return cost;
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

    void DemoRayTracer::compose(Shading aShading, float anIntensity, std::vector<unsigned char>& someRGBA) const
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
                    value = std::pow(std::min(1.0f, std::max(0.0f, anIntensity * value)), 1.0f / 2.2f);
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
