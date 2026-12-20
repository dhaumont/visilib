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
#include "geometry_occluder_set.h"
#include "visilib.h"
#include "math_vector_2.h"
#include "math_vector_3.h"
namespace visilib
{

 /** @brief
   Store a set of silhouettes, representing occluder surfaces as seen from the sources. The silhouettes are used to compute ray intersection during visibility computation.
*/

class SilhouetteContainer
{
public:
    SilhouetteContainer()
    {
    }

    ~SilhouetteContainer()
    {
        for (auto s : mSilhouettes)
            delete s;
    }

    const std::vector<Silhouette*>& getSilhouettes()
    {
        return mSilhouettes;
    }

    void addSilhouette(Silhouette* aSilhouette)
    {
        if (std::find(mSilhouettes.begin(), mSilhouettes.end(), aSilhouette) == mSilhouettes.end())
            mSilhouettes.push_back(aSilhouette);
    }

    /** @brief Cast the rays in the faces of a prepared occluder set (its BVH, and its Embree scene for the thin rays when
    anEmbree and the set has one), instead of visiting the faces of every silhouette. Nothing is built per query. A set
    left unprepared (no BVH), or nullptr, keeps the visit of every silhouette face.*/
    void setOccluders(const GeometryOccluderSet* anOccluders, bool anEmbree)
    {
        mOccluders = anOccluders;
        mEmbree = anEmbree;
    }

    /** @brief Test the ray, or a beam capsule along it, against the faces of the container

    With both radii nought the test is the thin ray as ever. With a radius at each end it is
    the beam capsule whose axis is the ray segment: every line joining a point of the first
    disk to a point of the second passes through the body, which is what makes the cast one
    that cannot miss an occluder of the cell those disks were drawn from.

    A thin ray reports, per silhouette, the first of its faces (in the order of getSilhouetteFaces) the line meets; a
    capsule, every face it meets; both in the order of the silhouettes and then of their faces. The cast in the
    shared faces (see setOccluders) gives the same: the faces it finds that are no face of a silhouette are left out,
    and the others are ordered so.*/
    virtual bool intersect(VisibilityRay* aRay, double radiusAtStart = 0, double radiusAtEnd = 0)
    {
        GeometryRay myGeometryRay(*aRay);

        const bool thin = (radiusAtStart == 0.0 && radiusAtEnd == 0.0);

        MathVector3f beamEnd;
        if (!thin)
        {
            beamEnd = MathVector3f(myGeometryRay.getStart());
            MathVector3f travel(myGeometryRay.getDirection());
            travel *= aRay->tfar;
            beamEnd += travel;
        }

        auto hits = [&](const SilhouetteMeshFace& face)
        {
            if (thin)
            {
                return MathGeometry::hitsTriangle<float>(myGeometryRay, face.getVertex(0), face.getVertex(1), face.getVertex(2));
            }
            return MathGeometry::hitsBeamCapsule<float>(myGeometryRay.getStart(), beamEnd, (float)radiusAtStart, (float)radiusAtEnd, face.getVertex(0), face.getVertex(1), face.getVertex(2));
        };

        if (mShared)
        {
            return intersectShared(aRay, myGeometryRay, thin, beamEnd, std::max(radiusAtStart, radiusAtEnd), hits);
        }

        bool hasIntersection = false;
        for (auto s : mSilhouettes)
        {
            const auto& myMeshFaces = s->getMeshFaces();
            for (auto faceIndex : s->getSilhouetteFaces())
            {
                if (hits(myMeshFaces[faceIndex]))
                {
                    aRay->addIntersection(s->getGeometryId(), faceIndex, 0.0);
                    hasIntersection = true;
                    if (thin)
                    {
                        break;
                    }
                }
            }

        }

        return hasIntersection;
    }

    template<class P, class S>
    static bool isOccluded(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron, const std::vector <Silhouette*>& aSilhouettes, const std::vector<P>& polytopeLines, S myTolerance, bool aStrict = false)
    {
        for (auto iter = aSilhouettes.begin(); iter != aSilhouettes.end(); iter++)
        {
            Silhouette* s = (*iter);
            const auto& edgesProcessed = s->getEdgesProcessed();

            if (s->getAvailableEdgeCount() == 0)
            {
                /* Only the negative child of a split pushes its edge as processed: an edge the cell went to the
                positive side of, or that never crossed the cell, is deactivated without being recorded. The cell
                is behind the silhouette only when it lies on the negative side of every one of its edges, so a
                silhouette with an edge left unrecorded proves nothing: the lines may pass beyond that edge.

                The strict reading is what a complete partition of the visible lines needs (the shadow
                discontinuities): the loose one also drops cells whose representative line is visible. It is
                kept for the plain queries, whose answer it does not change in the test suites, and which the
                strict one slows down (more cells are explored before they are concluded). */
                bool allAreBlocked = aStrict ? (!edgesProcessed.empty() && edgesProcessed.size() == s->getEdges().size()) : true;

                for (size_t edgeIndex : edgesProcessed)
                {
                    SilhouetteEdge silhouetteEdge = s->getEdge(edgeIndex);
                    size_t hyperplaneIndex = silhouetteEdge.mHyperPlaneIndex;
                    V_ASSERT(hyperplaneIndex > 0);

                    const P& myHyperplane = polyhedron->get(hyperplaneIndex);

                    for (auto line : polytopeLines)
                    {
                        GeometryPositionType position = silhouetteEdge.getEdgeSide(MathPredicates::getVertexPlaneRelativePosition(myHyperplane, line, myTolerance));
                        if (position != ON_NEGATIVE_SIDE)
                        {
                            allAreBlocked = false;
                            break;
                        }
                    }

                    if (!allAreBlocked)
                        break;
                }
                if (allAreBlocked)
                    return true;
            }
        }
        return false;
    }

    /** @brief Ready the container for the casts, once its silhouettes are all added: for the cast in the shared faces,
    the place of each silhouette face (its silhouette and its position in it) and the box of them all.*/
    virtual void prepare()
    {
        mShared = mOccluders != nullptr && mOccluders->getFaceBvh().size() > 0;
        mSlots.clear();
        mFirstSlot.clear();
        mBox = GeometryFaceBvh::Box();
        if (!mShared)
        {
            return;
        }
        for (size_t rank = 0; rank < mSilhouettes.size(); rank++)
        {
            const Silhouette* s = mSilhouettes[rank];
            const auto& myMeshFaces = s->getMeshFaces();
            const std::vector<size_t>& faces = s->getSilhouetteFaces();
            for (size_t position = 0; position < faces.size(); position++)
            {
                const SilhouetteMeshFace& face = myMeshFaces[faces[position]];
                for (size_t i = 0; i < face.getVertexCount(); i++)
                {
                    mBox.grow(face.getVertex(i));
                }
                // the face of the occluder set the face is, or was clipped from: the one the BVH and Embree know
                const uint64_t key = getKey(s->getGeometryId(), myMeshFaces.getOrigin(faces[position]));
                auto inserted = mFirstSlot.emplace(key, uint32_t(mSlots.size()));
                const uint32_t next = inserted.second ? cNoSlot : inserted.first->second;
                inserted.first->second = uint32_t(mSlots.size());
                mSlots.push_back(Slot{ uint32_t(rank), uint32_t(position), next });
            }
        }
    }

private:
    /** @brief A face of a silhouette: the silhouette (its rank in the container), the position of the face in it, and
    the next slot of the same face of the occluder set (a face clipped into several), cNoSlot after the last*/
    struct Slot
    {
        uint32_t rank;
        uint32_t position;
        uint32_t next;
    };

    static constexpr uint32_t cNoSlot = 0xffffffffu;

    static uint64_t getKey(size_t aGeometryId, size_t aFace)
    {
        return (uint64_t(aGeometryId) << 32) | uint64_t(aFace);
    }

    /* The part of the line anOrigin + t aDirection in the box grown by a relative epsilon: [aT0, aT1], false if none.*/
    static bool clipLine(const MathVector3f& anOrigin, const MathVector3f& aDirection, const GeometryFaceBvh::Box& aBox, double& aT0, double& aT1)
    {
        aT0 = -std::numeric_limits<double>::infinity();
        aT1 = std::numeric_limits<double>::infinity();
        for (int c = 0; c < 3; c++)
        {
            const double slack = 1e-4 * (std::fabs(double(aBox.bounds.getMin()[c])) + std::fabs(double(aBox.bounds.getMax()[c])) + 1.0);
            const double lo = aBox.bounds.getMin()[c] - slack, hi = aBox.bounds.getMax()[c] + slack;
            const double o = anOrigin[c], d = aDirection[c];
            if (d == 0.0)
            {
                if (o < lo || o > hi)
                {
                    return false;
                }
                continue;
            }
            double a = (lo - o) / d, b = (hi - o) / d;
            if (a > b)
            {
                std::swap(a, b);
            }
            aT0 = std::max(aT0, a);
            aT1 = std::min(aT1, b);
            if (aT0 > aT1)
            {
                return false;
            }
        }
        return true;
    }

    /* The cast in the shared faces (see setOccluders). A thin ray's test is that of the whole line (MathGeometry::hitsTriangle):
    the line is cut to the box of the silhouette faces, out of which it meets none of them, and that part is cast.*/
    template <class Hits>
    bool intersectShared(VisibilityRay* aRay, const GeometryRay& aGeometryRay, bool aThin, const MathVector3f& aBeamEnd, double aRadius, Hits& aHits)
    {
        if (mSlots.empty())
        {
            return false;
        }
        std::vector<std::pair<uint32_t, uint32_t>> found; // (rank, position) of the faces hit
        auto visit = [&](const GeometryFaceBvh::Face& aFace)
        {
            auto iter = mFirstSlot.find(getKey(aFace.geometryId, aFace.face));
            if (iter == mFirstSlot.end())
            {
                return; // no face of a silhouette of this query
            }
            for (uint32_t slot = iter->second; slot != cNoSlot; slot = mSlots[slot].next)
            {
                const Slot& place = mSlots[slot];
                const Silhouette* s = mSilhouettes[place.rank];
                if (aHits(s->getMeshFaces()[s->getSilhouetteFaces()[place.position]]))
                {
                    found.push_back(std::make_pair(place.rank, place.position));
                }
            }
        };

        const MathVector3f& start = aGeometryRay.getStart();
        const MathVector3f& direction = aGeometryRay.getDirection();
        if (aThin)
        {
            double t0, t1;
            if (!clipLine(start, direction, mBox, t0, t1))
            {
                return false;
            }
            MathVector3f origin = direction;
            origin *= float(t0);
            origin += start;
            const float length = float(t1 - t0);
            if (mEmbree && mOccluders->getFaceEmbree().isAvailable())
            {
                mOccluders->getFaceEmbree().intersect(origin, direction, 0.0f, length, visit);
            }
            else
            {
                mOccluders->getFaceBvh().collectAlong(origin, direction, length, 0.0f, visit);
            }
        }
        else
        {
            MathVector3f axis = aBeamEnd;
            axis -= start;
            mOccluders->getFaceBvh().collectAlong(start, axis, 1.0f, float(aRadius) + MathArithmetic<float>::Tolerance(), visit);
        }

        std::sort(found.begin(), found.end());
        found.erase(std::unique(found.begin(), found.end()), found.end());
        uint32_t lastRank = cNoSlot;
        for (const auto& hit : found)
        {
            if (aThin && hit.first == lastRank)
            {
                continue; // the first face of the silhouette that the line meets only
            }
            lastRank = hit.first;
            const Silhouette* s = mSilhouettes[hit.first];
            aRay->addIntersection(s->getGeometryId(), s->getSilhouetteFaces()[hit.second], 0.0);
        }
        return !found.empty();
    }

    std::vector<Silhouette*> mSilhouettes;
    const GeometryOccluderSet* mOccluders = nullptr;            /**< @brief The prepared occluder set the rays are cast in (see setOccluders)*/
    bool mEmbree = false;                                       /**< @brief Thin rays in its Embree scene*/
    bool mShared = false;                                       /**< @brief The cast in the shared faces, set by prepare*/
    std::vector<Slot> mSlots;                                   /**< @brief The faces of the silhouettes*/
    std::unordered_map<uint64_t, uint32_t> mFirstSlot;          /**< @brief Per face of the occluder set, its last slot*/
    GeometryFaceBvh::Box mBox;                                  /**< @brief The box of the faces of the silhouettes*/
};
}

