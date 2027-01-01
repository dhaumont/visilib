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

#include "demo_scene_baker.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>

#include "demo_helper.h"

#include "helper_binary_stream.h"

using namespace visilib;

namespace visilibDemo
{
    VisibilityExactQueryConfiguration DemoSceneBaker::makeConfiguration(const VisibilityExactQueryConfiguration& aConfiguration, bool aTree, bool anArcs)
    {
        VisibilityExactQueryConfiguration config(aConfiguration);
        if (config.solverType != VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER)
            config.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
        config.detectApertureOnly = false;
        // kept: the ground is baked on its enlarged receiver when asked (computeVisibility itself does not read it)
        // what is extracted of each receiver: its split tree (the shadow), its shadow discontinuities, or both
        config.postProcessing = (aTree ? VisibilityExactQueryConfiguration::LIGHTING : 0)
            | (anArcs ? VisibilityExactQueryConfiguration::SHADOW_DISCONTINUITIES : 0);
        config.computeShadowDiscontinuities = false;
        config.computeVisibilityMeasure = false;
        config.splitTree = nullptr;
        config.shadowMonitor = nullptr;
        // the occluders between the planes of the light and of the receiver only (see the class)
        config.clipOccludersToSources = true;
        return config;
    }

    uint64_t DemoSceneBaker::computeHash(const DemoSceneTriangles& someTriangles, const DemoBakedScene& aScene, const std::vector<float>& aLight,
        const VisibilityExactQueryConfiguration& aConfiguration)
    {
        DemoBakeFile::Hasher bytes;
        for (const DemoSceneTriangle& triangle : someTriangles.getTriangles())
        {
            HelperBinaryStream::write(bytes, uint64_t(triangle.geometryId));
            for (const MathVector3d& v : triangle.vertices)
                HelperBinaryStream::write(bytes, v);
        }
        for (const DemoReceiverPatch& patch : aScene.getPatches())
        {
            HelperBinaryStream::write(bytes, uint8_t(patch.kind));
            HelperBinaryStream::write(bytes, uint8_t((patch.ground ? 1 : 0) | (patch.oneSided ? 2 : 0)));
            HelperBinaryStream::write(bytes, patch.polygon);
            for (size_t t : patch.triangles)
                HelperBinaryStream::write(bytes, uint64_t(t));
        }
        for (float f : aLight)
            HelperBinaryStream::write(bytes, f);
        const VisibilityExactQueryConfiguration& c = aConfiguration;
        HelperBinaryStream::write(bytes, int32_t(c.getLightType()));
        HelperBinaryStream::write(bytes, int32_t(c.solverType));
        if (c.enlargedReceiver && !aScene.getGroundPatches().empty())   // only when on: the bakes made before it stay valid
            HelperBinaryStream::write(bytes, uint8_t(0xE1));
        // what is extracted, only when it is not the split tree alone: the bakes made before it stay valid
        if (c.postProcessing != VisibilityExactQueryConfiguration::LIGHTING)
            HelperBinaryStream::write(bytes, uint32_t(0xE2000000u | c.postProcessing));
        if (c.getLightType() == VisibilityLightType::AREA && aLight.size() == 6)   // a segment light: the bakes made before it had its trees failed
            HelperBinaryStream::write(bytes, uint8_t(0xE3));
        HelperBinaryStream::write(bytes, int32_t(c.precision));
        HelperBinaryStream::write(bytes, int32_t(c.normalization));
        HelperBinaryStream::write(bytes, c.tolerance);
        if (c.edgeChainTolerance != -1.0)   // only when not the default: the bakes made before it stay valid
            HelperBinaryStream::write(bytes, c.edgeChainTolerance);
        HelperBinaryStream::write(bytes, uint8_t(c.silhouetteOptimization));
        HelperBinaryStream::write(bytes, uint8_t(c.optimisedRepresentativeLine));
        HelperBinaryStream::write(bytes, int32_t(c.occluderOrdering));
        HelperBinaryStream::write(bytes, uint64_t(c.orderingRayCount));
        HelperBinaryStream::write(bytes, uint8_t(c.largeOccluders));
        HelperBinaryStream::write(bytes, uint8_t(c.rejectUselessEdges));
        HelperBinaryStream::write(bytes, uint8_t(c.exactMinimumAperture));
        HelperBinaryStream::write(bytes, c.minimumNormalizedApertureSize);
        HelperBinaryStream::write(bytes, uint8_t(c.integerPredicates));
        HelperBinaryStream::write(bytes, uint8_t(c.simulationOfSimplicity));
        return bytes.getHash();
    }

    uint64_t DemoSceneBaker::computeHash(const DemoSceneTriangles& someTriangles, const DemoBakedScene& aScene, const Job& aJob)
    {
        const uint64_t hash = computeHash(someTriangles, aScene, aJob.light, aJob.config);
        if (!aJob.ambientOcclusion)
            return hash;
        DemoBakeFile::Hasher bytes;
        HelperBinaryStream::write(bytes, hash);
        HelperBinaryStream::write(bytes, uint8_t(0xE4));
        HelperBinaryStream::write(bytes, aJob.radius);
        HelperBinaryStream::write(bytes, aJob.hemisphereEdge);
        return bytes.getHash();
    }

    namespace
    {
        /* The box of the ambient occlusion: the rectangle of a patch along the basis of its plane, grown by the radius. */
        struct AmbientBox
        {
            MathVector3d u, v;
            double u0 = 0.0, u1 = 0.0, v0 = 0.0, v1 = 0.0;

            AmbientBox(const DemoReceiverPatch& aPatch, double aRadius)
            {
                DemoReceiverGrouping::getBasis(aPatch.normal, u, v);
                for (size_t i = 0; i < aPatch.polygon.size(); i++)
                {
                    const double pu = aPatch.polygon[i].dot(u), pv = aPatch.polygon[i].dot(v);
                    u0 = i == 0 ? pu : std::min(u0, pu);
                    u1 = i == 0 ? pu : std::max(u1, pu);
                    v0 = i == 0 ? pv : std::min(v0, pv);
                    v1 = i == 0 ? pv : std::max(v1, pv);
                }
                u0 -= aRadius;
                u1 += aRadius;
                v0 -= aRadius;
                v1 += aRadius;
            }
        };

        /* The parts of an edge cut so that none is longer than aMaximum (0: one). */
        double getPartCount(double aLength, double aMaximum)
        {
            return aMaximum > 0.0 ? std::max(1.0, std::ceil(aLength / aMaximum - 1e-9)) : 1.0;
        }
    }

    double DemoSceneBaker::getAmbientTileCount(const DemoReceiverPatch& aPatch, double aRadius, double anEdge)
    {
        const AmbientBox box(aPatch, aRadius);
        const double nu = getPartCount(box.u1 - box.u0, anEdge), nv = getPartCount(box.v1 - box.v0, anEdge), nh = getPartCount(aRadius, anEdge);
        return nu * nv + 2.0 * (nu + nv) * nh;
    }

    std::vector<std::vector<MathVector3d>> DemoSceneBaker::getAmbientTiles(const DemoReceiverPatch& aPatch, size_t aSide, double aRadius, double anEdge)
    {
        std::vector<std::vector<MathVector3d>> tiles;
        if (aPatch.polygon.empty())
            return tiles;
        const AmbientBox box(aPatch, aRadius);
        const MathVector3d n = aSide == DemoBakedScene::BACK ? aPatch.normal * -1.0 : aPatch.normal;
        const MathVector3d base = aPatch.normal * aPatch.normal.dot(aPatch.polygon[0]);
        const MathVector3d center = base + box.u * (0.5 * (box.u0 + box.u1)) + box.v * (0.5 * (box.v0 + box.v1)) + n * (0.5 * aRadius);
        // the rectangle of sides a and b from o, its parts turned toward the center of the box
        auto add = [&](const MathVector3d& o, const MathVector3d& a, const MathVector3d& b)
        {
            const int na = int(getPartCount(a.getNorm(), anEdge)), nb = int(getPartCount(b.getNorm(), anEdge));
            const bool inward = MathVector3d::cross(a, b).dot(center - o) > 0.0;
            for (int i = 0; i < na; i++)
            {
                for (int j = 0; j < nb; j++)
                {
                    auto at = [&](int s, int t) { return o + a * (double(s) / na) + b * (double(t) / nb); };
                    if (inward)
                        tiles.push_back({ at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1) });
                    else
                        tiles.push_back({ at(i, j), at(i, j + 1), at(i + 1, j + 1), at(i + 1, j) });
                }
            }
        };
        const MathVector3d corner = base + box.u * box.u0 + box.v * box.v0;
        const MathVector3d alongU = box.u * (box.u1 - box.u0), alongV = box.v * (box.v1 - box.v0);
        const MathVector3d low = corner + n * (cAmbientGap * aRadius), up = n * ((1.0 - cAmbientGap) * aRadius);
        add(corner + n * aRadius, alongU, alongV);
        add(low, alongU, up);
        add(low + alongV, alongU, up);
        add(low, alongV, up);
        add(low + alongU, alongV, up);
        return tiles;
    }

    bool DemoSceneBaker::isUnlit(const DemoReceiverPatch& aPatch, size_t aSide, const std::vector<float>& aLight, bool aDirectional)
    {
        if ((aPatch.oneSided && aSide == DemoBakedScene::BACK) || aPatch.polygon.empty())
            return true;
        const MathVector3d normal = aSide == DemoBakedScene::BACK ? aPatch.normal * -1.0 : aPatch.normal;
        if (aDirectional)
        {
            // the side must face the rays: grazing ones light nothing (the query finds it hidden)
            MathVector3d center(0, 0, 0);
            for (size_t i = 0; i + 2 < aLight.size(); i += 3)
                center += MathVector3d(aLight[i], aLight[i + 1], aLight[i + 2]) * (3.0 / double(aLight.size()));
            const MathVector3d rays = VisibilityLightGeometry::getDirectionalAxis(center);
            return !(normal.dot(rays) < -1e-9 * std::max(1e-30, normal.getNorm()));
        }
        const double offset = normal.dot(aPatch.polygon[0]);
        for (size_t i = 0; i + 2 < aLight.size(); i += 3)
        {
            if (normal.dot(MathVector3d(aLight[i], aLight[i + 1], aLight[i + 2])) > offset)
                return false;
        }
        return true;
    }

    namespace
    {
        std::vector<MathVector3d> toPoints(const std::vector<float>& someCoordinates)
        {
            std::vector<MathVector3d> points;
            for (size_t i = 0; i + 2 < someCoordinates.size(); i += 3)
                points.push_back(MathVector3d(someCoordinates[i], someCoordinates[i + 1], someCoordinates[i + 2]));
            return points;
        }

        MathVector3d getCenter(const std::vector<MathVector3d>& somePoints)
        {
            MathVector3d center(0, 0, 0);
            for (const MathVector3d& p : somePoints)
                center += p;
            return somePoints.empty() ? center : center * (1.0 / double(somePoints.size()));
        }

        /* The normal of a polygon (Newell), of unit length, zero when degenerate. */
        MathVector3d getNormal(const std::vector<MathVector3d>& aPolygon)
        {
            MathVector3d normal(0, 0, 0);
            for (size_t i = 0; i < aPolygon.size(); i++)
                normal += MathVector3d::cross(aPolygon[i], aPolygon[(i + 1) % aPolygon.size()]);
            const double length = normal.getNorm();
            return length > 0.0 ? normal * (1.0 / length) : MathVector3d(0, 0, 0);
        }

    }

    std::vector<float> DemoSceneBaker::getReceiver(const DemoReceiverPatch& aPatch, size_t aSide)
    {
        // counterclockwise about the normal: it faces the side of the normal (the query clips the light to its front)
        const bool flip = aSide == DemoBakedScene::BACK;
        std::vector<float> receiver;
        for (size_t i = 0; i < aPatch.polygon.size(); i++)
        {
            const MathVector3d& v = aPatch.polygon[flip ? aPatch.polygon.size() - 1 - i : i];
            receiver.push_back(float(v.x));
            receiver.push_back(float(v.y));
            receiver.push_back(float(v.z));
        }
        return receiver;
    }

    DemoSceneBaker::Occluders::Occluders(const DemoSceneTriangles& someTriangles, size_t aBvhLeafSize)
        : mMeshes(createOccluders(someTriangles)), mSet(DemoHelper::createOccluderSet(mMeshes.get(), aBvhLeafSize)), mBvhLeafSize(aBvhLeafSize)
    {
    }

    HelperTriangleMeshContainer* DemoSceneBaker::createOccluders(const DemoSceneTriangles& someTriangles)
    {
        HelperTriangleMeshContainer* container = new HelperTriangleMeshContainer();
        const std::vector<size_t>& first = someTriangles.getFirst();
        for (size_t mesh = 0; mesh + 1 < first.size(); mesh++)
        {
            // the vertices of the mesh, by their index in it: the faces sharing one are connected
            std::vector<float> vertices;
            int last = -1;
            for (size_t t = first[mesh]; t < first[mesh + 1]; t++)
                for (int k = 0; k < 3; k++)
                    last = std::max(last, someTriangles[t].indices[k]);
            std::vector<int> ids(size_t(last + 1), -1);   // mesh index -> new id
            std::vector<int> indices;
            indices.reserve(3 * (first[mesh + 1] - first[mesh]));
            for (size_t t = first[mesh]; t < first[mesh + 1]; t++)
            {
                const DemoSceneTriangle& triangle = someTriangles[t];
                for (int k = 0; k < 3; k++)
                {
                    int& id = ids[size_t(triangle.indices[k])];
                    if (id < 0)
                    {
                        id = int(vertices.size() / 3);
                        vertices.push_back(float(triangle.vertices[k].x));
                        vertices.push_back(float(triangle.vertices[k].y));
                        vertices.push_back(float(triangle.vertices[k].z));
                    }
                    indices.push_back(id);
                }
            }
            if (!indices.empty())
                container->add(new HelperTriangleMesh(vertices, indices));
        }
        return container;
    }

    std::vector<float> DemoSceneBaker::getLightFacing(const std::vector<float>& aLight, const std::vector<float>& aReceiver, VisibilityLightType aType)
    {
        const std::vector<MathVector3d> light = toPoints(aLight), receiver = toPoints(aReceiver);
        if (aType != VisibilityLightType::AREA || light.size() < 3 || receiver.empty()
            || getNormal(light).dot(getCenter(receiver) - light[0]) >= 0.0)
            return aLight;
        std::vector<float> reversed;
        for (size_t i = light.size(); i-- > 0;)
            for (double x : { light[i].x, light[i].y, light[i].z })
                reversed.push_back(float(x));
        return reversed;
    }

    bool DemoSceneBaker::isBehindLight(const std::vector<float>& aLight, const std::vector<float>& aReceiver, double aTolerance, bool aDirectional)
    {
        const std::vector<MathVector3d> light = toPoints(aLight), receiver = toPoints(aReceiver);
        if (aDirectional)
        {
            // nothing past the light plane, along the rays
            const MathVector3d center = VisibilityLightGeometry::getCenter(light);
            const MathVector3d rays = VisibilityLightGeometry::getDirectionalAxis(center);
            for (const MathVector3d& r : receiver)
                if ((r - center).dot(rays) > aTolerance)
                    return false;
            return true;
        }
        if (light.size() < 3 || receiver.empty())
            return false;
        MathVector3d normal = getNormal(light);
        if (normal.dot(getCenter(receiver) - light[0]) < 0.0)
            normal = normal * -1.0;
        const double offset = normal.dot(light[0]);
        for (const MathVector3d& r : receiver)
            if (normal.dot(r) > offset + aTolerance)
                return false;
        return true;
    }

    bool DemoSceneBaker::start(std::shared_ptr<DemoBakedScene> aScene, const Job& aJob)
    {
        poll();
        if (isRunning() || aScene == nullptr || (aJob.light.empty() && !aJob.ambientOcclusion) || aJob.triangles == nullptr)
            return false;
        mScene = aScene;
        mJob = aJob;
        mStop = false;
        mMonsterCaseCount = 0;
        mRunning = true;
        {
            std::lock_guard<std::mutex> lock(mMutex);
            mError.clear();
        }
        mThread = std::thread([this]() { run(); mRunning = false; });
        return true;
    }

    void DemoSceneBaker::requestStop()
    {
        mStop = true;
        std::lock_guard<std::mutex> lock(mMutex);
        for (const std::shared_ptr<VisibilityQueryResult>& current : mCurrent)
            if (current != nullptr)
                current->getTimeout().requestStop();
    }

    void DemoSceneBaker::stop()
    {
        if (!mThread.joinable())
            return;
        requestStop();
        mThread.join();
    }

    bool DemoSceneBaker::poll()
    {
        if (mThread.joinable() && !mRunning)
        {
            mThread.join();
            return true;
        }
        return false;
    }

    std::vector<DemoSceneBaker::Query> DemoSceneBaker::getCurrentQueries() const
    {
        std::lock_guard<std::mutex> lock(mMutex);
        std::vector<Query> queries;
        for (size_t slot = 0; slot < mCurrent.size(); slot++)
        {
            if (mCurrent[slot] != nullptr)
            {
                Query query;
                query.patch = mCurrentPatches[slot];
                query.seconds = mCurrent[slot]->getTimeout().getElapsed();
                queries.push_back(query);
            }
        }
        return queries;
    }

    std::string DemoSceneBaker::getError() const
    {
        std::lock_guard<std::mutex> lock(mMutex);
        return mError;
    }

    size_t DemoSceneBaker::getThreadCount(const Job& aJob)
    {
#if ENABLE_LEDA
        // LEDA is built without LEDA_MULTI_THREAD: its memory manager is not thread safe
        if (aJob.config.precision == VisibilityExactQueryConfiguration::LEDA_REAL)
            return 1;
#endif
        return aJob.threads > 0 ? aJob.threads : std::max<size_t>(1, std::thread::hardware_concurrency());
    }

    std::shared_ptr<VisibilityQueryResult> DemoSceneBaker::runQuery(const std::vector<float>& aLight, const std::vector<float>& aReceiver,
        const VisibilityExactQueryConfiguration& aConfiguration, size_t aPatch, size_t aSlot, Cost& aCost)
    {
        // no debugger: the bake runs many queries, and their debug data would only slow it down
        std::shared_ptr<VisibilityQueryResult> result = std::make_shared<VisibilityQueryResult>();
        if (mJob.maximumSeconds > 0.0)
            result->getTimeout().setMaximumDuration(std::max(1e-3, mJob.maximumSeconds - aCost.seconds));
        {
            std::lock_guard<std::mutex> lock(mMutex);
            mCurrent[aSlot] = result;
            mCurrentPatches[aSlot] = aPatch;
        }
        if (!mStop)   // a stop asked before the query was registered: requestStop did not see it
            visilib::computeVisibility(mOccluderSet, &aLight[0], aLight.size() / 3, &aReceiver[0], aReceiver.size() / 3, aConfiguration, *result);
        {
            std::lock_guard<std::mutex> lock(mMutex);
            mCurrent[aSlot] = nullptr;
        }
        aCost.queries++;
        aCost.seconds += result->getTimeout().getElapsed();
        aCost.statistics.add(result->getStatistics());
        if (!result->getMonsterCasePath().empty())
            mMonsterCaseCount++;
        if (mJob.maximumSeconds > 0.0 && result->getTimeout().isOver())
            aCost.seconds = std::max(aCost.seconds, mJob.maximumSeconds);
        return result;
    }

    bool DemoSceneBaker::bakeSegment(const std::vector<MathVector3d>& aReceiver, const VisibilityExactQueryConfiguration& aConfiguration,
        size_t aPatch, size_t aSlot, int aNode, VisibilitySplitTree& aTree, Cost& aCost)
    {
        const double cMaximumAngle = 140.0 * M_PI / 180.0;   // of the receiver, seen along the segment, for one strip
        /* Of the length. The tree is cut by the segment, not by the strip: any width gives the same light, exactly. A thin
        strip has nearly flat cells, which the solvers leave undecided or lose. */
        const double cStripWidth = 0.7;
        const int cMaximumCuts = 8;

        const MathVector3d a = aTree.getSource()[0], b = aTree.getSource()[1];
        const double length = (b - a).getNorm();
        if (!(length > 0.0))
            return false;
        const MathVector3d u = (b - a) * (1.0 / length);
        auto getAcross = [&](const MathVector3d& v) { return v - a - u * (v - a).dot(u); };

        // the receiver seen along the segment, a point there: the angles of its vertices about the direction of its center
        MathVector3d axis = getAcross(getCenter(aReceiver));
        if (!(axis.getNorm() > 1e-9 * length))   // the line goes through the center: any direction
            axis = MathVector3d::cross(u, std::fabs(u.x) < 0.7 ? MathVector3d(1, 0, 0) : MathVector3d(0, 1, 0));
        axis = axis * (1.0 / axis.getNorm());
        const MathVector3d side = MathVector3d::cross(u, axis);
        double smallest = 0.0, largest = 0.0;
        for (const MathVector3d& v : aReceiver)
        {
            const MathVector3d d = getAcross(v);
            const double angle = std::atan2(d.dot(side), d.dot(axis));
            smallest = std::min(smallest, angle);
            largest = std::max(largest, angle);
        }

        if (largest - smallest > cMaximumAngle && aTree.getNodes()[aNode].depth < cMaximumCuts)
        {
            /* Cut by the plane of the segment and the axis. The split is the hyperplane of a line parallel to the segment in
            that plane: the lines from a receiver point to the segment pass on one side of it or the other as the point does. */
            const MathVector3d c = a + axis * length;
            MathVector3d location = MathVector3d::cross(c, u);
            const double scale = 1.0 / std::sqrt(1.0 + location.dot(location));
            location = location * scale;
            const std::pair<int, int> children = aTree.split(aNode, u * scale, location, c, c + u * length, 0);
            MathLineHalfSpace plane;
            plane.gradient = side;
            plane.constant = -a.dot(side);
            std::vector<MathVector3d> parts[2];
            MathLineForms::split(aReceiver, plane, parts[0], parts[1]);
            for (const std::vector<MathVector3d>& part : parts)
            {
                if (part.size() < 3)
                    continue;
                const bool negative = MathLineForms::throughReceiverPoint(u * scale, location, 1.0, getCenter(part)).evaluate((a + b) * 0.5) <= 0.0;
                if (!bakeSegment(part, aConfiguration, aPatch, aSlot, negative ? children.first : children.second, aTree, aCost))
                    return false;
            }
            return true;
        }

        // the strip, its normal toward the middle of the receiver
        const double middle = 0.5 * (smallest + largest);
        const MathVector3d normal = axis * std::cos(middle) + side * std::sin(middle);
        const MathVector3d e = MathVector3d::cross(normal, u) * (0.5 * cStripWidth * length);
        auto toFloats = [](const std::vector<MathVector3d>& somePoints)
        {
            std::vector<float> floats;
            for (const MathVector3d& v : somePoints)
                for (double x : { v.x, v.y, v.z })
                    floats.push_back(float(x));
            return floats;
        };
        std::shared_ptr<VisibilityQueryResult> result = runQuery(toFloats({ a - e, b - e, b + e, a + e }), toFloats(aReceiver), aConfiguration, aPatch, aSlot, aCost);
        std::shared_ptr<const VisibilitySplitTree> tree = result->getSplitTree();
        if (mStop || !result->isComplete() || tree == nullptr || !tree->isValid())
            return false;
        aTree.graft(aNode, *tree);
        return true;
    }

    bool DemoSceneBaker::bakeSide(size_t aPatch, size_t aSide, size_t aTile, double aTolerance, size_t aSlot, DemoBakeEntry& anEntry, Cost& aCost)
    {
        const DemoReceiverPatch& patch = mScene->getPatches()[aPatch];
        anEntry = DemoBakeEntry();
        aCost = Cost();
        std::vector<float> receiver = getReceiver(patch, aSide);
        if (mJob.ambientOcclusion)
        {
            const std::vector<std::vector<MathVector3d>> tiles = getAmbientTiles(patch, aSide, mJob.radius, mJob.hemisphereEdge);
            if ((patch.oneSided && aSide == DemoBakedScene::BACK) || aTile >= tiles.size())
            {
                anEntry.status = DemoBakeStatus::UNLIT;
                return !mStop;
            }
            std::vector<float> source;
            for (const MathVector3d& p : tiles[aTile])
                for (double x : { p.x, p.y, p.z })
                    source.push_back(float(x));
            const std::shared_ptr<VisibilityQueryResult> result = runQuery(source, receiver, mJob.config, aPatch, aSlot, aCost);
            anEntry.seconds = float(aCost.seconds);
            if (mStop)
                return false;
            anEntry.tree = result->getSplitTree();
            anEntry.status = result->isComplete() && anEntry.tree != nullptr && anEntry.tree->isValid() ? DemoBakeStatus::TREE
                : mJob.maximumSeconds > 0.0 && aCost.seconds >= mJob.maximumSeconds ? DemoBakeStatus::TIMED_OUT : DemoBakeStatus::FAILED;
            if (anEntry.status != DemoBakeStatus::TREE)
                anEntry.tree = nullptr;
            return true;
        }
        const bool directional = mJob.config.getLightType() == VisibilityLightType::DIRECTIONAL;
        if (isUnlit(patch, aSide, mJob.light, directional) || isBehindLight(mJob.light, receiver, aTolerance, directional))
        {
            anEntry.status = DemoBakeStatus::UNLIT;
            return !mStop;
        }
        GeometryOccluderSet* occluderSet = mOccluderSet;   // shared by the workers, only read
        const std::vector<float> light = getLightFacing(mJob.light, receiver, mJob.config.getLightType());
        if (patch.ground && mJob.config.enlargedReceiver && !mJob.groundSplit)
        {
            /* The ground enlarged to hold every shadow of the occluders (of the slab), as the shadow mode traces them:
            computed here, in the worker, since it may take long. The tree keeps it as its receiver (see
            DemoBakedScene::getGroundPolygon). */
            const std::vector<float> given = receiver;
            visilib::computeShadowReceiver(occluderSet, &light[0], light.size() / 3, &given[0], given.size() / 3, receiver, mJob.config);
            if (receiver.size() < 9)
                receiver = given;
        }
        const bool wantsTree = mJob.config.isRequested(VisibilityExactQueryConfiguration::LIGHTING);
        const bool wantsArcs = mJob.config.isRequested(VisibilityExactQueryConfiguration::SHADOW_DISCONTINUITIES);
        const bool segment = mJob.config.getLightType() == VisibilityLightType::AREA && mJob.light.size() == 6;
        std::shared_ptr<const VisibilitySplitTree> tree;
        bool complete = true, arcsRequired = wantsArcs;
        if (segment && wantsTree)
        {
            VisibilityExactQueryConfiguration config = mJob.config;
            config.postProcessing = VisibilityExactQueryConfiguration::LIGHTING;
            std::shared_ptr<VisibilitySplitTree> segmentTree = std::make_shared<VisibilitySplitTree>();
            segmentTree->reset(VisibilityLightType::AREA, toPoints(mJob.light), toPoints(receiver), MathVector3d(0, 0, 0));
            complete = bakeSegment(toPoints(receiver), config, aPatch, aSlot, 0, *segmentTree, aCost);
            segmentTree->finish(complete);
            tree = segmentTree;
        }
        std::shared_ptr<VisibilityQueryResult> result;
        if (!(segment && wantsTree) || (wantsArcs && complete))
        {
            VisibilityExactQueryConfiguration config = mJob.config;
            if (segment && wantsTree)
                config.postProcessing = VisibilityExactQueryConfiguration::SHADOW_DISCONTINUITIES;
            result = runQuery(light, receiver, config, aPatch, aSlot, aCost);
            if (segment && wantsTree)
            {
                // the arcs of the segment itself: its query fails on some receivers, the tree is kept without them
                arcsRequired = false;
            }
            else
            {
                complete = result->isComplete();
                tree = result->getSplitTree();
            }
        }
        anEntry.seconds = float(aCost.seconds);
        if (mStop)
            return false;   // stopped: the query is dropped
        std::vector<ShadowDiscontinuityArc> arcs;
        if (complete && (!wantsTree || (tree != nullptr && tree->isValid()))
            && ((wantsArcs && result != nullptr && result->isComplete() && result->computeShadowDiscontinuities(arcs)) || !arcsRequired))
        {
            anEntry.status = DemoBakeStatus::TREE;
            if (wantsTree)
                anEntry.tree = tree;
            // the arcs as the shadow mode draws them: by their traces
            for (const ShadowDiscontinuityArc& arc : arcs)
                anEntry.traces.push_back(ShadowDiscontinuityTrace(arc));
        }
        else if (mJob.maximumSeconds > 0.0 && aCost.seconds >= mJob.maximumSeconds)
        {
            anEntry.status = DemoBakeStatus::TIMED_OUT;
        }
        else
        {
            anEntry.status = DemoBakeStatus::FAILED;
        }
        return true;
    }

    std::vector<DemoSceneBaker::Side> DemoSceneBaker::getSidesToBake(const DemoBakedScene& aScene, const Job& aJob, size_t& anInsideCount)
    {
        /* The receivers are sorted, not their sides, and each with what it is compared by: millions of them are sorted in
        memory order. */
        struct Receiver
        {
            double depth, area;
            uint32_t patch;
            uint32_t group;          /* 0: in the frustum, 1: the ground out of it, 2: the others */
            size_t first, count;     /* its sides in sides */

            bool operator<(const Receiver& anOther) const
            {
                if (group != anOther.group)
                    return group < anOther.group;
                if (depth != anOther.depth)
                    return depth < anOther.depth;
                if (area != anOther.area)
                    return area > anOther.area;
                return patch < anOther.patch;
            }
        };
        const std::vector<DemoReceiverPatch>& patches = aScene.getPatches();
        std::vector<Side> sides;
        std::vector<Receiver> receivers;
        receivers.reserve(patches.size());
        anInsideCount = 0;
        for (size_t p = 0; p < patches.size(); p++)
        {
            const size_t first = sides.size();
            for (size_t side = 0; side < (aJob.frontOnly ? size_t(1) : DemoBakedScene::SIDE_COUNT); side++)
            {
                for (size_t light = 0; light < aScene.getLightCount(p); light++)
                {
                    const DemoBakeStatus status = aScene.getEntryStatus(light, p, side);
                    if (status == DemoBakeStatus::PENDING || (aJob.retryFailed && (status == DemoBakeStatus::TIMED_OUT || status == DemoBakeStatus::FAILED)))
                        sides.push_back(Side{ uint32_t(p), uint32_t(light), uint32_t(side) });
                }
            }
            if (sides.size() == first)
                continue;
            const std::vector<MathVector3d>& polygon = patches[p].polygon;
            Receiver receiver{ 0.0, 0.0, uint32_t(p), 0, first, sides.size() - first };
            for (size_t i = 1; i + 1 < polygon.size(); i++)
                receiver.area += 0.5 * MathVector3d::cross(polygon[i] - polygon[0], polygon[i + 1] - polygon[0]).getNorm();
            if (!aJob.hasFrustum || DemoCamera::isInFrustum(aJob.frustum, polygon))
            {
                receiver.depth = aJob.hasFrustum ? DemoCamera::getViewDepth(aJob.depth, polygon) : 0.0;
                anInsideCount++;
            }
            else
                receiver.group = patches[p].ground ? 1 : 2;
            receivers.push_back(receiver);
        }
        std::sort(receivers.begin(), receivers.end());
        std::vector<Side> sorted;
        sorted.reserve(sides.size());
        for (const Receiver& receiver : receivers)
            sorted.insert(sorted.end(), sides.begin() + std::ptrdiff_t(receiver.first), sides.begin() + std::ptrdiff_t(receiver.first + receiver.count));
        return sorted;
    }

    void DemoSceneBaker::run()
    {
        // the default precision of GMP is global, that of MPFR per thread (set again by each worker)
#if ENABLE_GMP
        MathGmpFloat::set_default_precision(MathArithmetic<MathGmpFloat>::bitsCount());
#endif
        // out of the job, which the baker keeps: they are freed at the end of the bake
        std::shared_ptr<Occluders> occluders = std::move(mJob.occluders);
        const std::vector<DemoReceiverPatch>& patches = mScene->getPatches();
        // the tolerance of the clipping: the scene is turned in floats, its coplanar faces are so to the float rounding
        double extent = 0.0;
        for (const DemoSceneTriangle& triangle : mJob.triangles->getTriangles())
            for (const MathVector3d& v : triangle.vertices)
                extent = std::max(extent, std::max(std::fabs(v.x), std::max(std::fabs(v.y), std::fabs(v.z))));
        const double tolerance = 1e-6 * std::max(extent, 1e-30);

        // a new view needs a new bake: the order is made here only
        size_t insideCount = 0;
        const std::vector<Side> work = getSidesToBake(*mScene, mJob, insideCount);
        mInsideCount = insideCount;
        if (work.empty())
            return;
        /* The occluders: the whole scene, its connectivity and its face hierarchy (and Embree scene) made once, here,
        or by the enlargement of a split ground (see Job::occluders), and only read by the queries of the workers, which clip
        it to their slab (see the class). */
        if (occluders == nullptr || occluders->getBvhLeafSize() != mJob.bvhLeafSize)
        {
            occluders.reset();   // before the new ones are made: each may be large
            occluders = std::make_shared<Occluders>(*mJob.triangles, mJob.bvhLeafSize);
        }
        mOccluderSet = occluders->getSet();

        const size_t threads = std::max<size_t>(1, std::min(getThreadCount(mJob), work.size()));
        mThreadCount = threads;
        {
            std::lock_guard<std::mutex> lock(mMutex);
            mCurrent.assign(threads, nullptr);
            mCurrentPatches.assign(threads, 0);
        }
        std::atomic<size_t> next{ 0 };
        size_t records = 0;   // under mFileMutex
        auto worker = [&](size_t aSlot)
        {
#if ENABLE_MPFR
            MathMpfr::set_default_precision(MathArithmetic<MathMpfr>::bitsCount());
#endif
            while (!mStop)
            {
                const size_t w = next++;
                if (w >= work.size())
                    break;
                const size_t p = work[w].patch, side = work[w].side, light = work[w].light;
                DemoBakeEntry entry;
                Cost cost;
                if (!bakeSide(p, side, light, tolerance, aSlot, entry, cost))
                    break;
                if (mJob.simplifyTrees && entry.tree != nullptr)
                {
                    std::shared_ptr<VisibilitySplitTree> simplified = std::make_shared<VisibilitySplitTree>(*entry.tree);
                    simplified->simplify();
                    entry.tree = simplified;
                }
                std::lock_guard<std::mutex> lock(mFileMutex);
                if (mStop)
                    break;   // stopped (or the record count reached) while this query ended: dropped
                if (!DemoBakeFile::append(mJob.path, p, light, side, entry))
                {
                    {
                        std::lock_guard<std::mutex> errorLock(mMutex);
                        mError = "cannot write the bake file " + mJob.path;
                    }
                    requestStop();
                    break;
                }
                mScene->setEntry(light, p, side, entry);
                if (mJob.onRecord)
                    mJob.onRecord(p, side, light, entry, cost);
                if (mJob.maximumRecords > 0 && ++records >= mJob.maximumRecords)
                    requestStop();
            }
        };
        std::vector<std::thread> pool;
        for (size_t slot = 1; slot < threads; slot++)
            pool.emplace_back(worker, slot);
        worker(0);
        for (std::thread& thread : pool)
            thread.join();
        mOccluderSet = nullptr;
    }
}
