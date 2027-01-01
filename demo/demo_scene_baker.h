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

#include <atomic>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "visilib.h"
#include "demo_bake_file.h"
#include "demo_camera.h"

namespace visilibDemo
{
    /* The bake of the scene rendering mode: one exact query from the light to each receiver patch, its split tree
    written to the bake file as soon as it is found. Runs in a thread of its own, the queries in a pool of worker
    threads (one query each at a time, in the order of run: the receivers in the view first); stopped, it drops the queries in progress and
    keeps every record already written, and a new start resumes from the file. The queries of the LEDA precision run
    one at a time: LEDA is built without its thread support.

    For each side of each patch not baked yet (see DemoBakedScene::Side):
    - a side the light is wholly behind, the back of a one-sided patch, or a patch wholly behind the light, is UNLIT,
      without a query;
    - otherwise the query runs on the occluders clipped to the slab between the plane of the patch and the plane of the
      light (VisibilityExactQueryConfiguration::clipOccludersToSources, in the query), from the light to the patch
      polygon facing that side, with the LIGHTING
      post-processing only, an exact solver and every line searched (the query clips the light to the front of the
      receiver: a light the plane of the patch cuts lights each side by its own part);
    - its record: TREE (a complete query: its split tree, its shadow discontinuities, or both, as the configuration asks),
      TIMED_OUT (the budget per receiver ran out) or FAILED.

    A segment light (an area light of two vertices): its lines to a receiver make a family of one dimension less, whose
    cells the solvers cannot certify, and its query records no split tree. The tree comes from the query of a strip
    about the segment, facing the receiver, and is cut by the segment itself (see bakeSegment).

    Why the slab: the query decides on lines, not on segments. The planes of the light and of the receiver do not bound
    the shaft of its silhouette extraction, and a face the line crosses beyond the receiver (the other faces of the
    object the receiver lies on) or behind the light blocks it as one between them would. The segments from the light
    to the receiver lie in the slab: what is out of it blocks none of them, and is cut away. The faces of the patch, on
    its plane, go with it.

    The bake of the ambient occlusion (Job::ambientOcclusion) has no light. The queries of a side run to the box of the
    points around the patch within a radius: its rectangle grown by the radius, and as high. Each of its five faces, or
    each of their tiles, plays the light (see getAmbientTiles). The lines from the patch that reach them free are the open
    part of its hemisphere: the same for any split of the faces, which only makes the sources smaller.

    The occluders are the whole scene in one occluder set, made at the start of the bake or before it (Job::occluders; its connectivity, its face
    hierarchy, and its Embree scene with Embree) and shared by the workers: a query only reads it, the clip being in the
    faces of the query. */
    class DemoSceneBaker
    {
    public:
        /* The occluders of the queries: the meshes of createOccluders and their occluder set, prepared, with the largest
        number of faces of a leaf of its face BVH. */
        class Occluders
        {
        public:
            Occluders(const DemoSceneTriangles& someTriangles, size_t aBvhLeafSize);

            visilib::GeometryOccluderSet* getSet() const { return mSet.get(); }
            size_t getBvhLeafSize() const { return mBvhLeafSize; }

        private:
            std::unique_ptr<visilib::HelperTriangleMeshContainer> mMeshes;   /* read by the set: freed after it */
            std::unique_ptr<visilib::GeometryOccluderSet> mSet;
            size_t mBvhLeafSize;
        };

        /* What the queries of a side of a patch cost, added up (a segment light may run several), whatever they found. */
        struct Cost
        {
            size_t queries = 0;                                 /* none for an UNLIT side */
            double seconds = 0.0;                               /* the budget of the receiver they used */
            visilib::HelperQueryStatistics statistics;
        };

        struct Job
        {
            std::string path;                                   /* the bake file */
            uint64_t hash = 0;                                  /* see computeHash */
            std::vector<float> light;                           /* the light polygon of the query (a point light: one vertex) */
            visilib::VisibilityExactQueryConfiguration config;  /* the settings of the queries */
            std::shared_ptr<const DemoSceneTriangles> triangles; /* the scene triangles, in the order of the patches */
            std::shared_ptr<Occluders> occluders;               /* those of the triangles above when they were made already, else null: the bake makes them */
            double maximumSeconds = 0.0;                        /* the budget per receiver (per tile of the box: ambient occlusion), 0 for none */
            bool ambientOcclusion = false;                      /* the light is not read: see the class */
            double radius = 0.0;                                /* of the ambient occlusion */
            double hemisphereEdge = 0.0;                        /* the longest edge of the tiles of the box (0: its five faces) */
            bool retryFailed = false;                           /* query again the patches TIMED_OUT or FAILED */
            bool frontOnly = false;                             /* backface culling: the FRONT sides alone, the BACK ones left PENDING */
            bool simplifyTrees = false;                         /* remove the useless splits of each tree before it is written (VisibilitySplitTree::simplify). Not in the hash: the verdicts are the same, a file may mix both */
            bool groundSplit = false;                           /* the ground patches are tiles, enlarged before the split when asked: no query enlarges its own */
            size_t maximumRecords = 0;                          /* stop once this many records are written (0: all), as a stop would */
            size_t threads = 0;                                 /* the worker threads (0: one per core) */
            size_t bvhLeafSize = visilib::GeometryFaceBvh::cDefaultLeafSize; /* the largest number of faces of a leaf of the face BVH of the occluders */
            bool hasFrustum = false;                            /* the view frustum below is set: the receivers in it are baked first */
            visilib::GeometryConvexHull frustum;                /* the view frustum at the start of the bake (DemoCamera::getFrustum) */
            visilib::MathPlane3d depth;                         /* the depth along that view (DemoCamera::getDepthPlane): the receivers in the frustum are baked front to back */
            /* Called with each record just written: its patch, side, light, entry and cost. In the thread of the worker,
            one call at a time (under the lock of the file): a slow one holds the bake. */
            std::function<void(size_t aPatch, size_t aSide, size_t aLight, const DemoBakeEntry& anEntry, const Cost& aCost)> onRecord;
        };

        ~DemoSceneBaker() { stop(); }

        /* The configuration of the queries of the bake, from the configuration of the demo: each extracts the split tree
        of its receiver (aTree, the shadow), its shadow discontinuities (anArcs), or both. */
        static visilib::VisibilityExactQueryConfiguration makeConfiguration(const visilib::VisibilityExactQueryConfiguration& aConfiguration,
            bool aTree = true, bool anArcs = false);

        /* The hash of what the trees depend on: the scene triangles, the patches, the light and the query settings. */
        static uint64_t computeHash(const DemoSceneTriangles& someTriangles, const DemoBakedScene& aScene, const std::vector<float>& aLight,
            const visilib::VisibilityExactQueryConfiguration& aConfiguration);
        /* The same for a job, whose ambient occlusion and its settings enter it. */
        static uint64_t computeHash(const DemoSceneTriangles& someTriangles, const DemoBakedScene& aScene, const Job& aJob);

        /* The faces of the box of the ambient occlusion around a side of a patch, turned toward it, cut into tiles no edge
        of which is longer than anEdge (0: the faces themselves). The four side faces start a little above the plane of
        the patch: a source may not touch it. What they leave out, at grazing angles, is 1e-8
        of the hemisphere. */
        static std::vector<std::vector<visilib::MathVector3d>> getAmbientTiles(const DemoReceiverPatch& aPatch, size_t aSide, double aRadius, double anEdge);
        /* Their number, the same for both sides, without making them (a double: it may be huge). */
        static double getAmbientTileCount(const DemoReceiverPatch& aPatch, double aRadius, double anEdge);
        static constexpr double cAmbientGap = 1e-4;   /* the start of the side faces, in radii */

        /* Whether the light is wholly behind a side of a patch (a light vertex on its plane counts as behind), or the
        side is the back of a one-sided patch. A directional light (aDirectional, aLight its center) lights the sides
        facing its rays, not those they graze (see visilib::VisibilityLightGeometry). */
        static bool isUnlit(const DemoReceiverPatch& aPatch, size_t aSide, const std::vector<float>& aLight, bool aDirectional = false);

        /* The receiver polygon of the query of a side of a patch: facing that side. */
        static std::vector<float> getReceiver(const DemoReceiverPatch& aPatch, size_t aSide);

        /* The occluders of the bake: the scene triangles, each mesh on its own, its faces connected by their shared
        vertices. */
        static visilib::HelperTriangleMeshContainer* createOccluders(const DemoSceneTriangles& someTriangles);

        /* Whether the receiver aReceiver lies in the plane of an area light (within aTolerance): an area light lights
        both its sides, as the ray tracer reads it (see getLightFacing). False for a point light. A directional light
        (aDirectional) lights what lies past its plane, across its rays through its center. */
        /* The light of the query of aReceiver: an area light turned to face it (the side of its centre), since the query
        lights the front of the light polygon only and the ray tracer both its sides (Monte Carlo weighs |cos| at the
        light): a receiver behind the light, a wall or the ceiling of a room lit from inside, failed. Else aLight. A
        receiver across the plane of the light keeps the part on the side of its centre (one query per side of a patch). */
        static std::vector<float> getLightFacing(const std::vector<float>& aLight, const std::vector<float>& aReceiver, visilib::VisibilityLightType aType);

        static bool isBehindLight(const std::vector<float>& aLight, const std::vector<float>& aReceiver, double aTolerance, bool aDirectional = false);

        /* Bake the pending patches of aScene (and the timed out or failed ones with retryFailed) into the file, from
        another thread. aScene must have been read from the file (DemoBakeFile::open). False when a bake runs. */
        bool start(std::shared_ptr<DemoBakedScene> aScene, const Job& aJob);

        /* Ask the bake to stop: the queries in progress end at their next check, and are not recorded. */
        void requestStop();

        /* Stop the bake and wait for its thread. */
        void stop();

        /* Join the thread once the bake has ended by itself; true when it was joined now. */
        bool poll();

        bool isRunning() const { return mThread.joinable(); }

        /* A query in progress: its patch, and the time it has run. */
        struct Query
        {
            size_t patch = 0;
            double seconds = 0.0;
        };

        /* The queries in progress, one per busy worker. */
        std::vector<Query> getCurrentQueries() const;

        /* The worker threads of the bake that runs (or ran last). */
        size_t getThreadCount() const { return mThreadCount; }

        /* The worker threads a bake of these settings gets (see Job::threads). */
        static size_t getThreadCount(const Job& aJob);

        /* A query of the bake: a side of a receiver, for a light (0, or the tile of the ambient occlusion). */
        struct Side
        {
            uint32_t patch, light, side;
        };

        /* The sides of aScene left to bake, in this order: the receivers in the view frustum of the start of the bake first
        (the view the user looks at fills in first), approximately front to back (by the depth of their nearest vertex, those
        reaching the camera plane first, the largest first among equals); then the others, the ground before the occluders
        (its query is the longest: the largest receiver, enlarged or not, seeing every occluder; the tiles of a split ground
        are ground too), then the largest receivers first (their queries tend to be the longest, and started last they would
        leave the other workers idle at the end). Equal receivers are in the order of the scene, and the sides of a receiver
        together. anInsideCount gets the number of receivers in the frustum with a side left. */
        static std::vector<Side> getSidesToBake(const DemoBakedScene& aScene, const Job& aJob, size_t& anInsideCount);

        /* The receivers of the bake that runs (or ran last) found in the view frustum, of those to bake. */
        size_t getInsideCount() const { return mInsideCount; }

        /* The monster cases the queries of the bake that runs (or ran last) wrote (see
        VisibilityExactQueryConfiguration::monsterCaseFolder): each stopped its query, whose side is then timed out or failed. */
        size_t getMonsterCaseCount() const { return mMonsterCaseCount; }

        /* What went wrong (the bake file could not be written), empty otherwise. */
        std::string getError() const;

    private:
        void run();

        /* The bake of one side of one patch, for the light, or for the tile aTile of the ambient occlusion: its record, or
        false when stopped (the query is dropped), and its cost. aSlot is the worker's, in mCurrent. */
        bool bakeSide(size_t aPatch, size_t aSide, size_t aTile, double aTolerance, size_t aSlot, DemoBakeEntry& anEntry, Cost& aCost);

        /* A query of the bake, from aLight to aReceiver, in what is left of the budget of the receiver: aCost is what
        its queries have cost, this one added. */
        std::shared_ptr<visilib::VisibilityQueryResult> runQuery(const std::vector<float>& aLight, const std::vector<float>& aReceiver,
            const visilib::VisibilityExactQueryConfiguration& aConfiguration, size_t aPatch, size_t aSlot, Cost& aCost);

        /* The split tree of the part aReceiver of the receiver of a segment light, put in the leaf aNode of aTree. The strip
        queried must have the whole receiver on its front: a receiver seen from the segment under a wide angle (or that
        its line pierces) is cut in two by a plane through the segment, a split of the tree, and each part has its own
        strip. False when a query failed, ran out of time or was stopped. */
        bool bakeSegment(const std::vector<visilib::MathVector3d>& aReceiver, const visilib::VisibilityExactQueryConfiguration& aConfiguration,
            size_t aPatch, size_t aSlot, int aNode, visilib::VisibilitySplitTree& aTree, Cost& aCost);

        std::shared_ptr<DemoBakedScene> mScene;
        Job mJob;
        std::thread mThread;
        std::atomic<bool> mRunning{ false };
        std::atomic<bool> mStop{ false };
        std::atomic<size_t> mThreadCount{ 0 };
        std::atomic<size_t> mInsideCount{ 0 };
        std::atomic<size_t> mMonsterCaseCount{ 0 };
        mutable std::mutex mMutex;                                   /* guards the three below */
        std::vector<std::shared_ptr<visilib::VisibilityQueryResult>> mCurrent;   /* per worker: its query in progress, or null */
        std::vector<size_t> mCurrentPatches;                         /* per worker: the patch of that query */
        std::string mError;
        visilib::GeometryOccluderSet* mOccluderSet = nullptr;       /* the occluders of the bake that runs, shared by its workers */
        std::mutex mFileMutex;                                       /* one record written at a time */
    };
}
