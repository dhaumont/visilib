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
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <queue>
#include <random>
#include <set>
#include <utility>
#include <vector>

#include "geometry_aabbox.h"
#include "geometry_convex_polygon.h"
#include "helper_statistic_collector.h"
#include "math_vector_3.h"
#include "silhouette.h"
#include "silhouette_mesh_face.h"
#include "visilib.h"

namespace visilib
{
    /** @brief The key of no occluder: a face of no silhouette patch (outside the shaft of the query).*/
    static const size_t cNoOccluderKey = size_t(-1);

    /** @brief An occluder as the solvers see it before subtracting it: one silhouette patch (the faces of a geometry the
    flood fill of SilhouetteProcessor::extractSilhouette gathers between its potential silhouette edges; every face is a
    patch of its own with the silhouette optimisation off), and the bounding sphere of the vertices of its faces (in
    double precision, whatever the arithmetic of the query).*/
    struct VisibilityOccluderCandidate
    {
        size_t geometryId;                       /**< @brief The geometry the patch is a part of*/
        const std::vector<Silhouette*>* patches; /**< @brief The patch, alone in its vector*/
        MathVector3d center;
        double radius;
        /** @brief Silhouette edges (a face and an edge index) the solver leaves out: an ordering marks the edges it has
        proved useless, for instance hidden behind an occluder it takes first (see VisibilityLargeOccluderOrdering).*/
        std::set<std::pair<const SilhouetteMeshFace*, size_t>> skippedEdges;
        /** @brief An occluder an ordering takes first, before the others (see VisibilityLargeOccluderOrdering).*/
        bool large = false;
        /** @brief The identity of the occluder for the orderings: the index of its patch in the silhouettes of the query.*/
        size_t key = cNoOccluderKey;
    };

    /** @brief The occluders a sample ray hits: (occluder key, face) pairs, the key of the silhouette patch of the face.*/
    typedef std::vector<std::pair<size_t, const SilhouetteMeshFace*>> VisibilitySampleHits;

    /** @brief The sample rays of VisibilityRaySamplingOrdering, for the time of one query.

    A ray is a line of the query (its two ends, on the two polygons) and the occluders (silhouette patches, by key) it
    hits. The sequential solver subtracts one occluder at a time, and the cells left after it are the lines that miss it
    and every occluder before it: a ray is subtracted (no longer alive) as soon as one of the occluders it hits has been
    processed, which is decided here, combinatorially, without asking the cells. The count of an occluder is the number
    of its rays still alive; the occluders are popped from a max-heap on that count, whose stale entries (a count changed
    since, or an occluder processed) are skipped.*/
    class VisibilitySampleRays
    {
    public:
        struct Ray
        {
            MathVector3d begin;
            MathVector3d end;
            std::vector<size_t> occluders;
            bool alive;
        };

        /** @brief The key breaking the ties between occluders of the same count, the smallest first (for the occluders
        no ray hits, the order of the heuristic it stands for).*/
        void setTieKey(size_t aGeometry, double aKey)
        {
            mTieKeys[aGeometry] = aKey;
        }

        /** @brief Add a ray: one that hits nothing is dropped (false); one that hits an occluder already processed is kept
        subtracted; any other is alive and counts for each occluder it hits.*/
        bool add(const MathVector3d& aBegin, const MathVector3d& anEnd, const VisibilitySampleHits& someHits)
        {
            std::vector<size_t> occluders;
            for (const auto& hit : someHits)
            {
                if (std::find(occluders.begin(), occluders.end(), hit.first) == occluders.end())
                {
                    occluders.push_back(hit.first);
                }
            }
            if (occluders.empty())
            {
                return false;
            }
            bool alive = true;
            for (size_t g : occluders)
            {
                if (mProcessed.count(g) != 0)
                {
                    alive = false;
                }
            }
            const size_t id = mRays.size();
            mRays.push_back(Ray{ aBegin, anEnd, occluders, alive });
            for (size_t g : occluders)
            {
                mRaysOf[g].push_back(id);
                if (alive)
                {
                    mCounts[g]++;
                    push(g);
                }
            }
            return true;
        }

        /** @brief The occluder has been processed: its rays still alive are subtracted, and no longer count for the other
        occluders they hit.*/
        void subtract(size_t aGeometry)
        {
            mProcessed.insert(aGeometry);
            auto rays = mRaysOf.find(aGeometry);
            if (rays == mRaysOf.end())
            {
                return;
            }
            for (size_t id : rays->second)
            {
                Ray& ray = mRays[id];
                if (!ray.alive)
                {
                    continue;
                }
                ray.alive = false;
                for (size_t g : ray.occluders)
                {
                    V_ASSERT(mCounts[g] > 0);
                    mCounts[g]--;
                    if (mProcessed.count(g) == 0)
                    {
                        push(g);
                    }
                }
            }
        }

        /** @brief The number of rays still alive that hit the occluder.*/
        size_t getCount(size_t aGeometry) const
        {
            auto count = mCounts.find(aGeometry);
            return count == mCounts.end() ? 0 : count->second;
        }

        double getTieKey(size_t aGeometry) const
        {
            auto key = mTieKeys.find(aGeometry);
            return key == mTieKeys.end() ? 0.0 : key->second;
        }

        bool isProcessed(size_t aGeometry) const
        {
            return mProcessed.count(aGeometry) != 0;
        }

        const std::vector<Ray>& getRays() const
        {
            return mRays;
        }

        /** @brief The occluder of someAllowed hit by the most rays alive, ties broken by the tie key, then the key; the one
        of smallest tie key when none of them is hit. False when someAllowed is empty.*/
        bool getBest(const std::set<size_t>& someAllowed, size_t& aGeometry)
        {
            while (!mHeap.empty())
            {
                const Entry top = mHeap.top();
                if (mProcessed.count(top.geometry) != 0 || getCount(top.geometry) != top.count || someAllowed.count(top.geometry) == 0)
                {
                    mHeap.pop();
                    continue;
                }
                if (top.count == 0)
                {
                    break;
                }
                aGeometry = top.geometry;
                return true;
            }
            bool found = false;
            for (size_t g : someAllowed)
            {
                if (!found || getTieKey(g) < getTieKey(aGeometry))
                {
                    aGeometry = g;
                    found = true;
                }
            }
            return found;
        }

    private:
        struct Entry
        {
            size_t count;
            double tieKey;
            size_t geometry;

            // the lowest priority is the smallest count, then the largest tie key, then the largest key
            bool operator<(const Entry& other) const
            {
                if (count != other.count)
                    return count < other.count;
                if (tieKey != other.tieKey)
                    return tieKey > other.tieKey;
                return geometry > other.geometry;
            }
        };

        void push(size_t aGeometry)
        {
            mHeap.push(Entry{ getCount(aGeometry), getTieKey(aGeometry), aGeometry });
        }

        std::vector<Ray> mRays;
        std::map<size_t, std::vector<size_t>> mRaysOf;
        std::map<size_t, size_t> mCounts;
        std::map<size_t, double> mTieKeys;
        std::set<size_t> mProcessed;
        std::priority_queue<Entry> mHeap;
    };

    /** @brief What an ordering keeps for the time of a query, held by the solver (an ordering is const, and may serve
    several queries).*/
    struct VisibilityOrderingStorage
    {
        std::unique_ptr<VisibilitySampleRays> samples;   /**< @brief The sample rays of VisibilityRaySamplingOrdering*/
    };

    /** @brief What an ordering may read of the query: the two polygons, and the centers the beam axis runs between.*/
    struct VisibilityOrderingContext
    {
        const GeometryConvexPolygon* light;
        const GeometryConvexPolygon* receiver;
        MathVector3d lightCenter;
        MathVector3d receiverCenter;
        VisibilityOrderingStorage* storage = nullptr; /**< @brief What an ordering keeps for the query, owned by the solver*/
        /** @brief Draw a line of the query, as Monte Carlo draws them: false when the draw is no line (to draw again).
        Empty when the query offers no sampling.*/
        std::function<bool(MathVector3d&, MathVector3d&)> sampleLine;
        /** @brief Cast a line against the whole scene, every occluder patch it hits reported; true when it hits any face
        of the scene (in a patch or not). Empty when the query offers none.*/
        std::function<bool(const MathVector3d&, const MathVector3d&, VisibilitySampleHits&)> castRay;
        /** @brief Show a sample line (the sampling lines of the visual debugger), blocked when it hits an occluder. Empty
        without one.*/
        std::function<void(const MathVector3d&, const MathVector3d&, bool)> showSamplingLine;
        /** @brief The key of the silhouette patch of a face of the scene (cNoOccluderKey for none). Empty when the query
        offers none.*/
        std::function<size_t(const SilhouetteMeshFace*)> patchOf;
        size_t rayCount = 0;                           /**< @brief The sample rays to cast before the query*/
        HelperStatisticCollector* statistic = nullptr;

        /** @brief The unit vector from the light center to the receiver center.*/
        MathVector3d getAxis() const
        {
            MathVector3d axis = receiverCenter - lightCenter;
            const double length = axis.getNorm();
            return length > 0.0 ? axis * (1.0 / length) : MathVector3d(0.0, 0.0, 1.0);
        }

        /** @brief The distance from a point to the segment from the light center to the receiver center.*/
        double getDistanceToAxis(const MathVector3d& aPoint) const
        {
            const MathVector3d axis = receiverCenter - lightCenter;
            const double length = axis.getSquaredNorm();
            const double t = length > 0.0 ? std::max(0.0, std::min(1.0, (aPoint - lightCenter).dot(axis) / length)) : 0.0;
            return (aPoint - (lightCenter + axis * t)).getNorm();
        }

        /** @brief The distance from a point to the plane of the light.*/
        double getDistanceToLight(const MathVector3d& aPoint) const
        {
            if (light == nullptr || light->getVertexCount() < 3)
            {
                return (aPoint - lightCenter).getNorm();
            }
            const MathPlane3d& plane = light->getPlane();
            return std::fabs(plane.mNormal.dot(aPoint) + plane.d);
        }
    };

    /** @brief The order in which the sequential solver subtracts the occluders, and the faces of each occluder (see
    VisibilitySequentialSolver::resolve). The answer of the query does not depend on it; the number of cells cut does:
    an occluder that blocks much of the beam, taken early, prunes the arrangement before the others are cut into it.

    The edges of a face stay together (its planes in a row, so that a cell that lies behind the face dies at the last of
    them): an ordering orders faces, not edges. The occluders are the silhouette patches (see VisibilityOccluderCandidate).
    The default keeps the order they come in: by geometry id, then patch by patch, the faces by their first appearance
    among the silhouette edges.

    A caller can implement its own (VisibilityExactQueryConfiguration::customOccluderOrdering); the built-in ones are
    made by makeOccluderOrdering.*/
    class VisibilityOccluderOrdering
    {
    public:
        virtual ~VisibilityOccluderOrdering()
        {
        }

        /** @brief Choose the occluders before they are ordered: mark some to be taken first (VisibilityOccluderCandidate::large),
        and the edges of others the solver can leave out (skippedEdges). Nothing by default.*/
        virtual void selectOccluders(std::vector<VisibilityOccluderCandidate>& /*occluders*/, const VisibilityOrderingContext& /*aContext*/) const
        {
        }

        /** @brief Reorder the occluders, in place.*/
        virtual void orderOccluders(std::vector<VisibilityOccluderCandidate>& /*occluders*/, const VisibilityOrderingContext& /*aContext*/) const
        {
        }

        /** @brief Reorder the faces of one occluder, in place: its edges are subtracted face by face, in this order.*/
        virtual void orderFaces(std::vector<const SilhouetteMeshFace*>& /*faces*/, const VisibilityOrderingContext& /*aContext*/) const
        {
        }

        /** @brief Reorder the edges of one face (their indices in the face), in place: the edges of a face are cut one
        after the other, in this order.*/
        virtual void orderFaceEdges(const SilhouetteMeshFace& /*aFace*/, std::vector<size_t>& /*edgeIndices*/, const VisibilityOrderingContext& /*aContext*/) const
        {
        }

        /** @brief A dynamic ordering picks the next occluder with nextOccluder, told of each one processed and of the
        lines met on the way; a static one is read once from orderOccluders.*/
        virtual bool isDynamic() const
        {
            return false;
        }

        /** @brief The index in remaining of the occluder to process next (dynamic orderings).*/
        virtual size_t nextOccluder(const std::vector<VisibilityOccluderCandidate>& /*remaining*/, const VisibilityOrderingContext& /*aContext*/) const
        {
            return 0;
        }

        /** @brief The occluder has been subtracted from every cell (dynamic orderings).*/
        virtual void occluderProcessed(const VisibilityOccluderCandidate& /*anOccluder*/, const VisibilityOrderingContext& /*aContext*/) const
        {
        }

        /** @brief A line of the query still free of the occluders processed so far, to learn from (dynamic orderings).*/
        virtual void addSample(const MathVector3d& /*aBegin*/, const MathVector3d& /*anEnd*/, const VisibilityOrderingContext& /*aContext*/) const
        {
        }

        /** @brief The name of the ordering, for the statistics.*/
        virtual const char* getName() const
        {
            return "geometry id";
        }

        /** @brief The center of a face: the mean of its vertices.*/
        static MathVector3d getFaceCenter(const SilhouetteMeshFace& aFace)
        {
            MathVector3d center = MathVector3d::Zero();
            for (size_t i = 0; i < aFace.getVertexCount(); i++)
            {
                const MathVector3f& v = aFace.getVertex(i);
                center += MathVector3d(v.x, v.y, v.z);
            }
            return aFace.getVertexCount() > 0 ? center * (1.0 / double(aFace.getVertexCount())) : center;
        }

        /** @brief The area of a (convex) face: a fan of triangles from its first vertex.*/
        static double getFaceArea(const SilhouetteMeshFace& aFace)
        {
            MathVector3d sum = MathVector3d::Zero();
            for (size_t i = 1; i + 1 < aFace.getVertexCount(); i++)
            {
                const MathVector3f& a = aFace.getVertex(0);
                const MathVector3f& b = aFace.getVertex(i);
                const MathVector3f& c = aFace.getVertex(i + 1);
                sum += MathVector3d::cross(convert<MathVector3d>(b - a), convert<MathVector3d>(c - a));
            }
            return 0.5 * sum.getNorm();
        }
    };

    /** @brief An ordering by a key, the smallest first; ties keep the order they came in.*/
    class VisibilityKeyOrdering : public VisibilityOccluderOrdering
    {
    public:
        void orderOccluders(std::vector<VisibilityOccluderCandidate>& occluders, const VisibilityOrderingContext& aContext) const override
        {
            std::stable_sort(occluders.begin(), occluders.end(), [&](const VisibilityOccluderCandidate& a, const VisibilityOccluderCandidate& b)
                             { return getKey(a, aContext) < getKey(b, aContext); });
        }

        void orderFaces(std::vector<const SilhouetteMeshFace*>& faces, const VisibilityOrderingContext& aContext) const override
        {
            std::stable_sort(faces.begin(), faces.end(), [&](const SilhouetteMeshFace* a, const SilhouetteMeshFace* b)
                             { return getKey(*a, aContext) < getKey(*b, aContext); });
        }

    protected:
        virtual double getKey(const VisibilityOccluderCandidate& anOccluder, const VisibilityOrderingContext& aContext) const = 0;
        virtual double getKey(const SilhouetteMeshFace& aFace, const VisibilityOrderingContext& aContext) const = 0;
    };

    /** @brief The occluders (and faces) closest to the plane of the light first.*/
    class VisibilityLightDistanceOrdering : public VisibilityKeyOrdering
    {
    public:
        const char* getName() const override { return "closest to the light"; }

    protected:
        double getKey(const VisibilityOccluderCandidate& o, const VisibilityOrderingContext& c) const override
        {
            return std::max(0.0, c.getDistanceToLight(o.center) - o.radius);
        }
        double getKey(const SilhouetteMeshFace& f, const VisibilityOrderingContext& c) const override
        {
            return c.getDistanceToLight(getFaceCenter(f));
        }
    };

    /** @brief The occluders (and faces) closest to the axis of the beam first: the ones most likely to block the bulk of it.*/
    class VisibilityBeamAxisOrdering : public VisibilityKeyOrdering
    {
    public:
        const char* getName() const override { return "closest to the beam axis"; }

    protected:
        double getKey(const VisibilityOccluderCandidate& o, const VisibilityOrderingContext& c) const override
        {
            return std::max(0.0, c.getDistanceToAxis(o.center) - o.radius);
        }
        double getKey(const SilhouetteMeshFace& f, const VisibilityOrderingContext& c) const override
        {
            return c.getDistanceToAxis(getFaceCenter(f));
        }
    };

    /** @brief The occluders (and faces) of the largest apparent size first, seen from the axis of the beam: the radius of
    the bounding sphere over its distance to the axis (the area of a face over its squared distance).*/
    class VisibilityApparentSizeOrdering : public VisibilityKeyOrdering
    {
    public:
        const char* getName() const override { return "largest apparent size"; }

    protected:
        double getKey(const VisibilityOccluderCandidate& o, const VisibilityOrderingContext& c) const override
        {
            return -o.radius / std::max(c.getDistanceToAxis(o.center), 1e-9 * (1.0 + o.radius));
        }
        double getKey(const SilhouetteMeshFace& f, const VisibilityOrderingContext& c) const override
        {
            const double area = getFaceArea(f);
            const double distance = std::max(c.getDistanceToAxis(getFaceCenter(f)), 1e-9);
            return -area / (distance * distance);
        }
    };

    /** @brief The occluders hit by the most sample rays still free first (ordering.md).

    The occluders are the silhouette patches. Before the query, rayCount lines of the query are drawn as Monte Carlo
    draws them, cast against the whole scene, and kept when they hit a patch (VisibilitySampleRays). The sequential
    solver then asks for the next occluder each time it is done with one: the one whose rays still alive are the most
    numerous, after the rays of the occluders processed have been subtracted, and with the representative lines of the
    cells left added on the way (addSample). The aperture finder orders cell by cell: each cell holds the rays it
    contains, shared out at each split, and its next edge is of the patch most of them hit (see
    VisibilityApertureFinder). Ties, and the occluders no ray hits, go by apparent size.

    Within an occluder, the faces with the longest edge in projection on the receiver first, and within a face its
    edges by that length: the projection is parallel, along the axis of the query.*/
    class VisibilityRaySamplingOrdering : public VisibilityOccluderOrdering
    {
    public:
        const char* getName() const override { return "ray sampling"; }

        bool isDynamic() const override
        {
            return true;
        }

        void orderOccluders(std::vector<VisibilityOccluderCandidate>& occluders, const VisibilityOrderingContext& aContext) const override
        {
            VisibilitySampleRays* samples = prepare(occluders, aContext);
            std::stable_sort(occluders.begin(), occluders.end(), [&](const VisibilityOccluderCandidate& a, const VisibilityOccluderCandidate& b)
            {
                const size_t countA = samples != nullptr ? samples->getCount(a.key) : 0;
                const size_t countB = samples != nullptr ? samples->getCount(b.key) : 0;
                if (countA != countB)
                {
                    return countA > countB;
                }
                return getTieKey(a, aContext) < getTieKey(b, aContext);
            });
        }

        size_t nextOccluder(const std::vector<VisibilityOccluderCandidate>& remaining, const VisibilityOrderingContext& aContext) const override
        {
            VisibilitySampleRays* samples = prepare(remaining, aContext);
            if (samples == nullptr || remaining.empty())
            {
                return 0;
            }
            std::set<size_t> allowed;
            std::map<size_t, size_t> indexOf;
            for (size_t i = 0; i < remaining.size(); i++)
            {
                allowed.insert(remaining[i].key);
                indexOf.insert(std::make_pair(remaining[i].key, i));
            }
            size_t key = 0;
            return samples->getBest(allowed, key) ? indexOf[key] : 0;
        }

        void occluderProcessed(const VisibilityOccluderCandidate& anOccluder, const VisibilityOrderingContext& aContext) const override
        {
            if (aContext.storage != nullptr && aContext.storage->samples)
            {
                aContext.storage->samples->subtract(anOccluder.key);
            }
        }

        void addSample(const MathVector3d& aBegin, const MathVector3d& anEnd, const VisibilityOrderingContext& aContext) const override
        {
            if (aContext.storage == nullptr || !aContext.storage->samples || !aContext.castRay)
            {
                return;
            }
            VisibilitySampleHits hits;
            const bool blocked = aContext.castRay(aBegin, anEnd, hits);
            // drawn with the lines of the initial sampling
            if (aContext.showSamplingLine)
            {
                aContext.showSamplingLine(aBegin, anEnd, blocked);
            }
            if (aContext.storage->samples->add(aBegin, anEnd, hits) && aContext.statistic != nullptr)
            {
                aContext.statistic->inc(ORDERING_RAY_ADDED_COUNT);
            }
        }

        void orderFaces(std::vector<const SilhouetteMeshFace*>& faces, const VisibilityOrderingContext& aContext) const override
        {
            std::map<const SilhouetteMeshFace*, double> keys;
            for (const SilhouetteMeshFace* face : faces)
            {
                double longest = 0.0;
                for (size_t i = 0; i < face->getVertexCount(); i++)
                {
                    longest = std::max(longest, getProjectedEdgeLength(*face, i, aContext));
                }
                keys[face] = longest;
            }
            std::stable_sort(faces.begin(), faces.end(), [&](const SilhouetteMeshFace* a, const SilhouetteMeshFace* b)
                             { return keys[a] > keys[b]; });
        }

        void orderFaceEdges(const SilhouetteMeshFace& aFace, std::vector<size_t>& edgeIndices, const VisibilityOrderingContext& aContext) const override
        {
            std::stable_sort(edgeIndices.begin(), edgeIndices.end(), [&](size_t a, size_t b)
                             { return getProjectedEdgeLength(aFace, a, aContext) > getProjectedEdgeLength(aFace, b, aContext); });
        }

        /** @brief The length of edge i of the face projected on the plane of the receiver along the axis of the query (on
        the plane across the axis when the receiver is no polygon, or lies along the axis).*/
        static double getProjectedEdgeLength(const SilhouetteMeshFace& aFace, size_t i, const VisibilityOrderingContext& aContext)
        {
            const MathVector2i edge = aFace.getEdge(i);
            const MathVector3f& a = aFace.getVertex(edge.x);
            const MathVector3f& b = aFace.getVertex(edge.y);
            const MathVector3d e(double(b.x) - a.x, double(b.y) - a.y, double(b.z) - a.z);
            const MathVector3d axis = aContext.getAxis();
            if (aContext.receiver != nullptr && aContext.receiver->getVertexCount() >= 3)
            {
                const MathVector3d n = aContext.receiver->getPlane().mNormal;
                const double na = n.dot(axis);
                if (std::fabs(na) > 1e-6 * n.getNorm())
                {
                    return (e - axis * (n.dot(e) / na)).getNorm();
                }
            }
            return (e - axis * axis.dot(e)).getNorm();
        }

    private:
        static double getTieKey(const VisibilityOccluderCandidate& o, const VisibilityOrderingContext& c)
        {
            // the key of VisibilityApparentSizeOrdering
            return -o.radius / std::max(c.getDistanceToAxis(o.center), 1e-9 * (1.0 + o.radius));
        }

        /* The sample rays of the query, cast the first time they are asked for; nullptr when the query offers no storage
        or no way to cast. */
        VisibilitySampleRays* prepare(const std::vector<VisibilityOccluderCandidate>& occluders, const VisibilityOrderingContext& aContext) const
        {
            if (aContext.storage == nullptr || !aContext.sampleLine || !aContext.castRay)
            {
                return nullptr;
            }
            if (!aContext.storage->samples)
            {
                aContext.storage->samples.reset(new VisibilitySampleRays());
                VisibilitySampleRays& samples = *aContext.storage->samples;
                for (const VisibilityOccluderCandidate& o : occluders)
                {
                    samples.setTieKey(o.key, getTieKey(o, aContext));
                }
                /* A draw that is no line of the query is drawn again, as Monte Carlo does: with small polygons far apart
                most cosine directions miss the other one, and the draws cost no cast. A bound all the same, for polygons
                that see each other through no direction at all. */
                const size_t maximumDraws = std::max<size_t>(1000000, 10000 * aContext.rayCount);
                size_t cast = 0;
                for (size_t draw = 0; cast < aContext.rayCount && draw < maximumDraws; draw++)
                {
                    MathVector3d begin, end;
                    if (!aContext.sampleLine(begin, end))
                    {
                        continue;
                    }
                    cast++;
                    VisibilitySampleHits hits;
                    const bool blocked = aContext.castRay(begin, end, hits);
                    if (aContext.showSamplingLine)
                    {
                        aContext.showSamplingLine(begin, end, blocked);
                    }
                    const bool kept = samples.add(begin, end, hits);
                    if (aContext.statistic != nullptr)
                    {
                        aContext.statistic->inc(ORDERING_RAY_CAST_COUNT);
                        if (kept)
                        {
                            aContext.statistic->inc(ORDERING_RAY_KEPT_COUNT);
                        }
                    }
                }
            }
            return aContext.storage->samples.get();
        }
    };

    /** @brief A shuffle, reproducible from its seed: to compare the heuristics, and to test that the answer does not depend
    on the order.*/
    class VisibilityRandomOrdering : public VisibilityOccluderOrdering
    {
    public:
        explicit VisibilityRandomOrdering(unsigned int aSeed) : mSeed(aSeed)
        {
        }

        void orderOccluders(std::vector<VisibilityOccluderCandidate>& occluders, const VisibilityOrderingContext&) const override
        {
            std::mt19937 generator(mSeed);
            std::shuffle(occluders.begin(), occluders.end(), generator);
        }

        void orderFaces(std::vector<const SilhouetteMeshFace*>& faces, const VisibilityOrderingContext&) const override
        {
            // a stream of its own for each occluder, from the seed and the faces it holds
            std::mt19937 generator(mSeed + unsigned(faces.size()) * 2654435761u);
            std::shuffle(faces.begin(), faces.end(), generator);
        }

        const char* getName() const override { return "random"; }

    private:
        unsigned int mSeed;
    };

    /** @brief The built-in ordering of aType.*/
    inline std::unique_ptr<VisibilityOccluderOrdering> makeOccluderOrdering(VisibilityExactQueryConfiguration::OccluderOrderingType aType, unsigned int aSeed)
    {
        switch (aType)
        {
        case VisibilityExactQueryConfiguration::LIGHT_DISTANCE_ORDERING: return std::unique_ptr<VisibilityOccluderOrdering>(new VisibilityLightDistanceOrdering());
        case VisibilityExactQueryConfiguration::BEAM_AXIS_ORDERING: return std::unique_ptr<VisibilityOccluderOrdering>(new VisibilityBeamAxisOrdering());
        case VisibilityExactQueryConfiguration::APPARENT_SIZE_ORDERING: return std::unique_ptr<VisibilityOccluderOrdering>(new VisibilityApparentSizeOrdering());
        case VisibilityExactQueryConfiguration::RANDOM_ORDERING: return std::unique_ptr<VisibilityOccluderOrdering>(new VisibilityRandomOrdering(aSeed));
        case VisibilityExactQueryConfiguration::RAY_SAMPLING_ORDERING: return std::unique_ptr<VisibilityOccluderOrdering>(new VisibilityRaySamplingOrdering());
        default: return std::unique_ptr<VisibilityOccluderOrdering>(new VisibilityOccluderOrdering());
        }
    }

    /** @brief The occluder candidates of a set of silhouettes: one per silhouette patch that has faces or edges, in the
    order of someSilhouettes (by geometry id, then patch by patch), keyed by the index of the patch in someSilhouettes,
    with the bounding sphere of the vertices of its faces. someGroups holds the one-patch lists the candidates point to,
    by key: it must outlive them.*/
    inline void buildOccluderCandidates(const std::vector<Silhouette*>& someSilhouettes, std::map<size_t, std::vector<Silhouette*>>& someGroups,
                                        std::vector<VisibilityOccluderCandidate>& someCandidates)
    {
        someGroups.clear();
        someCandidates.clear();
        for (size_t key = 0; key < someSilhouettes.size(); key++)
        {
            Silhouette* patch = someSilhouettes[key];
            if (patch->getSilhouetteFaces().empty() && patch->getEdges().empty())
            {
                continue; // the faces outside the shaft: nothing a line of the query can meet
            }
            std::vector<Silhouette*>& group = someGroups[key];
            group.push_back(patch);
            GeometryAABBd box;
            const SilhouetteFaceTable& faces = patch->getMeshFaces();
            for (size_t faceIndex : patch->getSilhouetteFaces())
            {
                const SilhouetteMeshFace& face = faces[faceIndex];
                for (size_t i = 0; i < face.getVertexCount(); i++)
                {
                    const MathVector3f& v = face.getVertex(i);
                    box.grow(convert<MathVector3d>(v));
                }
            }
            const bool empty = box.isEmpty();
            const MathVector3d center = empty ? MathVector3d::Zero() : box.getCenter();
            const double radius = empty ? 0.0 : box.getDiagonal() * 0.5;
            VisibilityOccluderCandidate candidate{ patch->getGeometryId(), &group, center, radius };
            candidate.key = key;
            someCandidates.push_back(candidate);
        }
    }

    /** @brief The rank of each edge (the face, and the index of the edge in the face) within its face, as
    anOrdering.orderFaceEdges orders them; a face whose edges the ordering leaves in place has no rank (nought for all).*/
    inline std::map<std::pair<const SilhouetteMeshFace*, size_t>, size_t> rankFaceEdges(const std::vector<const SilhouetteMeshFace*>& someFaces,
                                                                                    const VisibilityOccluderOrdering& anOrdering, const VisibilityOrderingContext& aContext)
    {
        std::map<std::pair<const SilhouetteMeshFace*, size_t>, size_t> ranks;
        for (const SilhouetteMeshFace* face : someFaces)
        {
            std::vector<size_t> indices(face->getVertexCount());
            for (size_t i = 0; i < indices.size(); i++)
            {
                indices[i] = i;
            }
            anOrdering.orderFaceEdges(*face, indices, aContext);
            bool reordered = false;
            for (size_t r = 0; r < indices.size(); r++)
            {
                reordered = reordered || indices[r] != r;
            }
            if (!reordered)
            {
                // left as they are: the edges of the face keep the order they come in (every rank nought)
                continue;
            }
            for (size_t r = 0; r < indices.size(); r++)
            {
                ranks[std::make_pair(face, indices[r])] = r;
            }
        }
        return ranks;
    }

    /** @brief The order the aperture finder tries the silhouette edges in, as anOrdering says: the occluders as
    orderOccluders orders them, and within each occluder its edges grouped by face, the faces as orderFaces orders them
    (the faces first in the order they appear among the edges, the edges of a face keeping their order, as the sequential
    solver does). selectOccluders is not called: the aperture finder adds no occluder and skips no edge.*/
    inline void buildEdgeOrder(const std::vector<Silhouette*>& someSilhouettes, const VisibilityOccluderOrdering& anOrdering,
                               const VisibilityOrderingContext& aContext, std::vector<std::pair<Silhouette*, size_t>>& someEdges)
    {
        someEdges.clear();
        std::map<size_t, std::vector<Silhouette*>> groups;
        std::vector<VisibilityOccluderCandidate> candidates;
        buildOccluderCandidates(someSilhouettes, groups, candidates);
        anOrdering.orderOccluders(candidates, aContext);

        for (const VisibilityOccluderCandidate& candidate : candidates)
        {
            std::vector<std::pair<Silhouette*, size_t>> edges;
            std::vector<const SilhouetteMeshFace*> faces;
            std::map<const SilhouetteMeshFace*, size_t> faceRank;
            for (Silhouette* patch : *candidate.patches)
            {
                for (size_t e = 0; e < patch->getEdges().size(); e++)
                {
                    for (size_t piece : patch->getEdges()[e].mPieces)
                    {
                        const SilhouetteMeshFace* face = patch->getMeshEdges()[piece].mFace;
                        if (faceRank.insert(std::make_pair(face, faces.size())).second)
                        {
                            faces.push_back(face);
                        }
                    }
                    edges.push_back(std::make_pair(patch, e));
                }
            }
            anOrdering.orderFaces(faces, aContext);
            for (size_t f = 0; f < faces.size(); f++)
            {
                faceRank[faces[f]] = f;
            }
            const auto edgeRank = rankFaceEdges(faces, anOrdering, aContext);
            // an edge ranks as the best ranked of its pieces
            auto rankOf = [&](const std::pair<Silhouette*, size_t>& anEdge)
            {
                const SilhouetteEdge& edge = anEdge.first->getEdges()[anEdge.second];
                std::pair<size_t, size_t> best(std::numeric_limits<size_t>::max(), std::numeric_limits<size_t>::max());
                for (size_t piece : edge.mPieces)
                {
                    const SilhouetteMeshEdge& meshEdge = anEdge.first->getMeshEdges()[piece];
                    auto rank = edgeRank.find(std::make_pair(static_cast<const SilhouetteMeshFace*>(meshEdge.mFace), meshEdge.mEdgeIndex));
                    best = std::min(best, std::make_pair(faceRank[meshEdge.mFace], rank != edgeRank.end() ? rank->second : size_t(0)));
                }
                return best;
            };
            std::stable_sort(edges.begin(), edges.end(), [&](const std::pair<Silhouette*, size_t>& a, const std::pair<Silhouette*, size_t>& b)
            {
                return rankOf(a) < rankOf(b);
            });
            someEdges.insert(someEdges.end(), edges.begin(), edges.end());
        }
    }
}
