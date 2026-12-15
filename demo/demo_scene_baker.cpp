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
#include <map>
#include <sstream>
#include <tuple>

#include "demo_helper.h"

#include "helper_binary_stream.h"

using namespace visilib;

namespace visilibDemo
{
    VisibilityExactQueryConfiguration DemoSceneBaker::makeConfiguration(const VisibilityExactQueryConfiguration& aConfiguration)
    {
        VisibilityExactQueryConfiguration config(aConfiguration);
        if (config.solverType != VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER)
            config.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
        config.detectApertureOnly = false;
        // kept: the ground is baked on its enlarged receiver when asked (computeVisibility itself does not read it)
        config.postProcessing = VisibilityExactQueryConfiguration::LIGHTING;
        config.computeShadowDiscontinuities = false;
        config.computeVisibilityMeasure = false;
        config.splitTree = nullptr;
        config.shadowMonitor = nullptr;
        return config;
    }

    uint64_t DemoSceneBaker::computeHash(const DemoSceneTriangles& someTriangles, const DemoBakedScene& aScene, const std::vector<float>& aLight,
        const VisibilityExactQueryConfiguration& aConfiguration)
    {
        std::ostringstream bytes(std::ios::binary);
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
        if (c.enlargedReceiver && aScene.getGroundPatch() >= 0)   // only when on: the bakes made before it stay valid
            HelperBinaryStream::write(bytes, uint8_t(0xE1));
        HelperBinaryStream::write(bytes, int32_t(c.precision));
        HelperBinaryStream::write(bytes, int32_t(c.normalization));
        HelperBinaryStream::write(bytes, c.tolerance);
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
        return DemoBakeFile::hash(bytes.str());
    }

    bool DemoSceneBaker::isUnlit(const DemoReceiverPatch& aPatch, size_t aSide, const std::vector<float>& aLight)
    {
        if ((aPatch.oneSided && aSide == DemoBakedScene::BACK) || aPatch.polygon.empty())
            return true;
        const MathVector3d normal = aSide == DemoBakedScene::BACK ? aPatch.normal * -1.0 : aPatch.normal;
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

        /* A plane n.x = offset, n of unit length: the side kept is n.x > offset. */
        struct ClipPlane
        {
            MathVector3d normal;
            double offset = 0.0;
        };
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

    HelperTriangleMeshContainer* DemoSceneBaker::clipOccluders(const DemoSceneTriangles& someTriangles, const std::vector<float>& aLight,
        const std::vector<float>& aReceiver, double aTolerance)
    {
        const std::vector<MathVector3d> light = toPoints(aLight), receiver = toPoints(aReceiver);
        if (light.empty() || receiver.size() < 3)
            return nullptr;
        // the receiver plane, the light on its positive side
        std::vector<ClipPlane> planes;
        ClipPlane receiverPlane;
        receiverPlane.normal = getNormal(receiver);
        receiverPlane.offset = receiverPlane.normal.dot(receiver[0]);
        planes.push_back(receiverPlane);
        // the light plane, the receiver on its positive side
        ClipPlane lightPlane;
        if (light.size() >= 3)
        {
            lightPlane.normal = getNormal(light);
            if (lightPlane.normal.dot(getCenter(receiver) - light[0]) < 0.0)
                lightPlane.normal = lightPlane.normal * -1.0;
            lightPlane.offset = lightPlane.normal.dot(light[0]);
            bool front = false;
            for (const MathVector3d& r : receiver)
                front = front || lightPlane.normal.dot(r) > lightPlane.offset + aTolerance;
            if (!front)
                return nullptr;
        }
        else
        {
            lightPlane.normal = receiverPlane.normal * -1.0;
            lightPlane.offset = lightPlane.normal.dot(light[0]);
        }
        planes.push_back(lightPlane);

        HelperTriangleMeshContainer* container = new HelperTriangleMeshContainer();
        const std::vector<size_t>& first = someTriangles.getFirst();
        for (size_t mesh = 0; mesh + 1 < first.size(); mesh++)
        {
            /* The vertices: those of the mesh (by their index in it), then the points where a plane cuts an edge, shared
            by the two faces of the edge (an edge is a pair of vertex ids, the cut one of the vertices made here). */
            std::vector<float> vertices;
            std::map<int, int> ids;                                   // mesh index -> new id
            std::map<std::tuple<int, int, int>, int> cuts;            // (id, id, plane) -> new id
            std::vector<MathVector3d> positions;
            auto addVertex = [&](const MathVector3d& p)
            {
                positions.push_back(p);
                vertices.push_back(float(p.x));
                vertices.push_back(float(p.y));
                vertices.push_back(float(p.z));
                return int(positions.size() - 1);
            };
            std::vector<int> indices;
            for (size_t t = first[mesh]; t < first[mesh + 1]; t++)
            {
                const DemoSceneTriangle& triangle = someTriangles[t];
                std::vector<int> polygon;
                for (int k = 0; k < 3; k++)
                {
                    auto found = ids.find(triangle.indices[k]);
                    if (found == ids.end())
                        found = ids.emplace(triangle.indices[k], addVertex(triangle.vertices[k])).first;
                    polygon.push_back(found->second);
                }
                for (size_t plane = 0; plane < planes.size() && !polygon.empty(); plane++)
                {
                    const ClipPlane& c = planes[plane];
                    std::vector<double> distances;
                    bool inside = false;
                    for (int id : polygon)
                    {
                        double d = c.normal.dot(positions[size_t(id)]) - c.offset;
                        if (std::fabs(d) <= aTolerance)
                            d = 0.0;
                        distances.push_back(d);
                        inside = inside || d > 0.0;
                    }
                    if (!inside)
                    {
                        polygon.clear();   // on the plane or behind it: blocks no segment
                        break;
                    }
                    std::vector<int> clipped;
                    for (size_t i = 0; i < polygon.size(); i++)
                    {
                        const size_t j = (i + 1) % polygon.size();
                        if (distances[i] >= 0.0)
                            clipped.push_back(polygon[i]);
                        if ((distances[i] > 0.0 && distances[j] < 0.0) || (distances[i] < 0.0 && distances[j] > 0.0))
                        {
                            const int a = std::min(polygon[i], polygon[j]), b = std::max(polygon[i], polygon[j]);
                            const auto key = std::make_tuple(a, b, int(plane));
                            auto cut = cuts.find(key);
                            if (cut == cuts.end())
                            {
                                const MathVector3d& pa = positions[size_t(a)];
                                const MathVector3d& pb = positions[size_t(b)];
                                const double da = c.normal.dot(pa) - c.offset, db = c.normal.dot(pb) - c.offset;
                                cut = cuts.emplace(key, addVertex(pa + (pb - pa) * (da / (da - db)))).first;
                            }
                            clipped.push_back(cut->second);
                        }
                    }
                    polygon = clipped;
                }
                for (size_t i = 1; i + 1 < polygon.size(); i++)
                {
                    indices.push_back(polygon[0]);
                    indices.push_back(polygon[i]);
                    indices.push_back(polygon[i + 1]);
                }
            }
            if (!indices.empty())
                container->add(new HelperTriangleMesh(vertices, indices));
        }
        return container;
    }

    bool DemoSceneBaker::start(std::shared_ptr<DemoBakedScene> aScene, const Job& aJob)
    {
        poll();
        if (isRunning() || aScene == nullptr || aJob.light.empty() || aJob.triangles == nullptr)
            return false;
        mScene = aScene;
        mJob = aJob;
        mStop = false;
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

    bool DemoSceneBaker::bakeSide(size_t aPatch, size_t aSide, double aTolerance, size_t aSlot, DemoBakeEntry& anEntry)
    {
        const DemoReceiverPatch& patch = mScene->getPatches()[aPatch];
        anEntry = DemoBakeEntry();
        std::vector<float> receiver = getReceiver(patch, aSide);
        HelperTriangleMeshContainer* occluders = isUnlit(patch, aSide, mJob.light) ? nullptr : clipOccluders(*mJob.triangles, mJob.light, receiver, aTolerance);
        if (occluders == nullptr)
        {
            anEntry.status = DemoBakeStatus::UNLIT;
            return !mStop;
        }
        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(occluders);
        if (patch.ground && mJob.config.enlargedReceiver)
        {
            /* The ground enlarged to hold every shadow of the occluders (of the slab), as the shadow mode traces them:
            computed here, in the worker, since it may take long. The tree keeps it as its receiver (see
            DemoBakedScene::getGroundPolygon). */
            const std::vector<float> given = receiver;
            visilib::computeShadowReceiver(occluderSet, &mJob.light[0], mJob.light.size() / 3, &given[0], given.size() / 3, receiver, mJob.config);
            if (receiver.size() < 9)
                receiver = given;
        }
        // no debugger: the bake runs many queries, and their debug data would only slow it down
        std::shared_ptr<VisibilityQueryResult> result = std::make_shared<VisibilityQueryResult>();
        if (mJob.maximumSeconds > 0.0)
            result->getTimeout().setMaximumDuration(mJob.maximumSeconds);
        {
            std::lock_guard<std::mutex> lock(mMutex);
            mCurrent[aSlot] = result;
            mCurrentPatches[aSlot] = aPatch;
        }
        if (!mStop)   // a stop asked before the query was registered: requestStop did not see it
            visilib::computeVisibility(occluderSet, &mJob.light[0], mJob.light.size() / 3, &receiver[0], receiver.size() / 3, mJob.config, *result);
        {
            std::lock_guard<std::mutex> lock(mMutex);
            mCurrent[aSlot] = nullptr;
        }
        delete occluderSet;
        delete occluders;
        anEntry.seconds = float(result->getTimeout().getElapsed());
        if (mStop)
            return false;   // stopped: the query is dropped
        std::shared_ptr<const VisibilitySplitTree> tree = result->getSplitTree();
        if (result->isComplete() && tree != nullptr && tree->isValid())
        {
            anEntry.status = DemoBakeStatus::TREE;
            anEntry.tree = tree;
        }
        else if (mJob.maximumSeconds > 0.0 && result->getTimeout().isOver())
        {
            anEntry.status = DemoBakeStatus::TIMED_OUT;
        }
        else
        {
            anEntry.status = DemoBakeStatus::FAILED;
        }
        return true;
    }

    void DemoSceneBaker::run()
    {
        // the default precision of GMP is global, that of MPFR per thread (set again by each worker)
#if ENABLE_GMP
        MathGmpFloat::set_default_precision(MathArithmetic<MathGmpFloat>::bitsCount());
#endif
        const size_t light = 0;
        const std::vector<DemoReceiverPatch>& patches = mScene->getPatches();
        // the tolerance of the clipping: the scene is turned in floats, its coplanar faces are so to the float rounding
        double extent = 0.0;
        for (const DemoSceneTriangle& triangle : mJob.triangles->getTriangles())
            for (const MathVector3d& v : triangle.vertices)
                extent = std::max(extent, std::max(std::fabs(v.x), std::max(std::fabs(v.y), std::fabs(v.z))));
        const double tolerance = 1e-6 * std::max(extent, 1e-30);

        // the sides to bake, the largest receivers first: their queries tend to be the longest, and started last they
        // would leave the other workers idle at the end
        std::vector<std::pair<size_t, size_t>> work;
        std::vector<double> areas(patches.size(), 0.0);
        for (size_t p = 0; p < patches.size(); p++)
        {
            const std::vector<MathVector3d>& polygon = patches[p].polygon;
            for (size_t i = 1; i + 1 < polygon.size(); i++)
                areas[p] += 0.5 * MathVector3d::cross(polygon[i] - polygon[0], polygon[i + 1] - polygon[0]).getNorm();
            for (size_t side = 0; side < DemoBakedScene::SIDE_COUNT; side++)
            {
                const DemoBakeStatus status = mScene->getEntry(light, p, side).status;
                if (status == DemoBakeStatus::PENDING || (mJob.retryFailed && (status == DemoBakeStatus::TIMED_OUT || status == DemoBakeStatus::FAILED)))
                    work.push_back(std::make_pair(p, side));
            }
        }
        // the ground before all: its query is the longest (the largest receiver, enlarged or not, seeing every occluder)
        const int ground = mScene->getGroundPatch();
        if (ground >= 0)
            areas[size_t(ground)] = std::numeric_limits<double>::infinity();
        std::stable_sort(work.begin(), work.end(), [&areas](const std::pair<size_t, size_t>& a, const std::pair<size_t, size_t>& b) { return areas[a.first] > areas[b.first]; });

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
                const size_t p = work[w].first, side = work[w].second;
                DemoBakeEntry entry;
                if (!bakeSide(p, side, tolerance, aSlot, entry))
                    break;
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
    }
}
