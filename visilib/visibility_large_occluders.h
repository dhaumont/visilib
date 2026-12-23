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
#include <map>
#include <memory>
#include <set>
#include <utility>
#include <vector>

#include "visibility_occluder_ordering.h"

namespace visilib
{
    /** @brief A convex planar patch of an occluder: adjacent coplanar triangles merged while their union stays convex.*/
    struct VisibilityOccluderPatch
    {
        size_t geometryId = 0;
        std::vector<MathVector3d> polygon;                  /**< @brief The vertices, counterclockwise around the normal*/
        MathVector3d normal = MathVector3d::Zero();         /**< @brief Unit*/
        double offset = 0.0;                                /**< @brief The plane: normal . x + offset = 0*/
        std::set<const SilhouetteMeshFace*> faces;          /**< @brief The triangles of the occluder it is made of*/
    };

    /** @brief The large occluders of Charneau, Aveneau and Fuchs (Exact, robust and efficient full visibility computation in
    Plucker space, 2007, section 3.2.1), as an occluder ordering of the sequential solver.

    An occluder is large by what it hides, not by its size: a silhouette edge E is hidden by a convex planar piece O when
    every line from a vertex of a source to a vertex of E crosses O between them. Then every line through E crosses O (O
    is planar and convex: the lines through the source and E cross its plane in the hull of the crossings of those
    vertex lines), and so does every line close enough to E (the test is strict, with a margin). O is a part of a
    silhouette patch P: once P is subtracted, no cell left holds a line near E, and the hyperplane of E has nothing left
    to separate. The ordering
    - merges the faces of each geometry into convex pieces (adjacent coplanar triangles), the proofs of the hiding;
    - gives each silhouette patch the edges its pieces hide (not its own: its pass needs them);
    - takes, greedily, the patch hiding the most silhouette edges not hidden yet, as long as it hides at least
      mMinimumHidden of them and fewer than mMaximumCount patches are taken;
    - marks each chosen patch large, to be taken first, and the edges it hides as skipped in their occluders.
    An edge is hidden when it is hidden from the light or from the receiver: every line of the query passes through both.
    The rest is ordered by the ordering it wraps (any of the heuristics, or the caller's).*/
    class VisibilityLargeOccluderOrdering : public VisibilityOccluderOrdering
    {
    public:
        VisibilityLargeOccluderOrdering(const VisibilityOccluderOrdering* aWrapped, size_t aMinimumHidden, size_t aMaximumCount)
            : mWrapped(aWrapped), mMinimumHidden(aMinimumHidden), mMaximumCount(aMaximumCount)
        {
        }

        void selectOccluders(std::vector<VisibilityOccluderCandidate>& occluders, const VisibilityOrderingContext& aContext) const override
        {
            selectLargeOccluders(occluders, aContext);
            mWrapped->selectOccluders(occluders, aContext);
        }

        void orderOccluders(std::vector<VisibilityOccluderCandidate>& occluders, const VisibilityOrderingContext& aContext) const override
        {
            // the large occluders first, in the order they were chosen; the others as the wrapped ordering says
            std::vector<VisibilityOccluderCandidate> large, others;
            for (VisibilityOccluderCandidate& o : occluders)
            {
                (o.large ? large : others).push_back(std::move(o));
            }
            std::stable_sort(large.begin(), large.end(), [this](const VisibilityOccluderCandidate& a, const VisibilityOccluderCandidate& b)
                             { return getRank(a) < getRank(b); });
            mWrapped->orderOccluders(others, aContext);
            occluders = std::move(large);
            for (VisibilityOccluderCandidate& o : others)
            {
                occluders.push_back(std::move(o));
            }
        }

        void orderFaces(std::vector<const SilhouetteMeshFace*>& faces, const VisibilityOrderingContext& aContext) const override
        {
            mWrapped->orderFaces(faces, aContext);
        }

        void orderFaceEdges(const SilhouetteMeshFace& aFace, std::vector<size_t>& edgeIndices, const VisibilityOrderingContext& aContext) const override
        {
            mWrapped->orderFaceEdges(aFace, edgeIndices, aContext);
        }

        bool isDynamic() const override
        {
            return mWrapped->isDynamic();
        }

        // the large occluders first, in the order they were chosen; then the next one the wrapped ordering picks
        size_t nextOccluder(const std::vector<VisibilityOccluderCandidate>& remaining, const VisibilityOrderingContext& aContext) const override
        {
            size_t best = remaining.size();
            for (size_t i = 0; i < remaining.size(); i++)
            {
                if (remaining[i].large && (best == remaining.size() || getRank(remaining[i]) < getRank(remaining[best])))
                {
                    best = i;
                }
            }
            return best < remaining.size() ? best : mWrapped->nextOccluder(remaining, aContext);
        }

        void occluderProcessed(const VisibilityOccluderCandidate& anOccluder, const VisibilityOrderingContext& aContext) const override
        {
            mWrapped->occluderProcessed(anOccluder, aContext);
        }

        void addSample(const MathVector3d& aBegin, const MathVector3d& anEnd, const VisibilityOrderingContext& aContext) const override
        {
            mWrapped->addSample(aBegin, anEnd, aContext);
        }

        const char* getName() const override { return "large occluders"; }

        /** @brief Whether the face i is left out of the query by the clip (see SilhouetteFaceTable::skip)*/
        static bool isSkipped(const SilhouetteFaceTable& someFaces, size_t i)
        {
            return someFaces.isSkipped(i);
        }

        /** @brief Plain faces: none is left out*/
        static bool isSkipped(const std::vector<SilhouetteMeshFace>&, size_t)
        {
            return false;
        }

        /** @brief The convex patches of the faces of one occluder.*/
        template <class Faces>
        static std::vector<VisibilityOccluderPatch> buildPatches(const Faces& someFaces, size_t aGeometryId)
        {
            std::vector<VisibilityOccluderPatch> patches;
            std::vector<char> taken(someFaces.size(), 0);
            for (size_t seed = 0; seed < someFaces.size(); seed++)
            {
                MathVector3d normal;
                double offset = 0.0;
                if (taken[seed] || someFaces[seed].isExcluded() || isSkipped(someFaces, seed) || someFaces[seed].getVertexCount() < 3 || !getPlane(someFaces[seed], normal, offset))
                {
                    continue;
                }
                std::vector<size_t> members = { seed };
                taken[seed] = 1;
                std::vector<size_t> front = { seed };
                while (!front.empty())
                {
                    const size_t f = front.back();
                    front.pop_back();
                    for (size_t e = 0; e < someFaces[f].getVertexCount(); e++)
                    {
                        const int n = someFaces[f].getNeighbours(e);
                        if (n < 0 || size_t(n) >= someFaces.size() || taken[n] || isSkipped(someFaces, size_t(n)))
                        {
                            continue;
                        }
                        MathVector3d otherNormal;
                        double otherOffset = 0.0;
                        if (!getPlane(someFaces[n], otherNormal, otherOffset) || otherNormal.dot(normal) < 1.0 - 1e-9
                            || std::fabs(otherOffset - offset) > 1e-9 * (1.0 + std::fabs(offset)))
                        {
                            continue;
                        }
                        std::vector<size_t> grown = members;
                        grown.push_back(size_t(n));
                        if (isConvexUnion(someFaces, grown, normal))
                        {
                            members = grown;
                            taken[n] = 1;
                            front.push_back(size_t(n));
                        }
                    }
                }
                VisibilityOccluderPatch patch;
                patch.geometryId = aGeometryId;
                patch.normal = normal;
                patch.offset = offset;
                for (size_t m : members)
                {
                    patch.faces.insert(&someFaces[m]);
                }
                patch.polygon = getHull(someFaces, members, normal);
                if (patch.polygon.size() >= 3)
                {
                    patches.push_back(patch);
                }
            }
            return patches;
        }

        /** @brief Whether every segment from a vertex of the source to a vertex of the edge [e1, e2] crosses the patch strictly
        between its ends, and strictly inside it (aMargin, relative to the size of the patch, from its edges).*/
        static bool isHiddenFrom(const MathVector3d& e1, const MathVector3d& e2, const VisibilityOccluderPatch& aPatch,
                                 const GeometryConvexPolygon& aSource, double aMargin)
        {
            double size = 0.0;
            for (size_t i = 0; i < aPatch.polygon.size(); i++)
            {
                size = std::max(size, (aPatch.polygon[i] - aPatch.polygon[0]).getNorm());
            }
            const double margin = aMargin * size;
            for (size_t i = 0; i < aSource.getVertexCount(); i++)
            {
                const MathVector3d s = aSource.getVertex(i);
                for (const MathVector3d& e : { e1, e2 })
                {
                    const double ds = aPatch.normal.dot(s) + aPatch.offset;
                    const double de = aPatch.normal.dot(e) + aPatch.offset;
                    // the source and the edge strictly on the two sides of the patch: the patch between them
                    if (!((ds > margin && de < -margin) || (ds < -margin && de > margin)))
                    {
                        return false;
                    }
                    const MathVector3d p = s + (e - s) * (ds / (ds - de));
                    for (size_t k = 0; k < aPatch.polygon.size(); k++)
                    {
                        const MathVector3d& a = aPatch.polygon[k];
                        const MathVector3d& b = aPatch.polygon[(k + 1) % aPatch.polygon.size()];
                        const MathVector3d side = b - a;
                        const double length = side.getNorm();
                        if (!(length > 0.0) || MathVector3d::cross(side, p - a).dot(aPatch.normal) / length <= margin)
                        {
                            return false;
                        }
                    }
                }
            }
            return true;
        }

        static constexpr double cMargin = 1e-9;

    private:
        /** @brief The unit normal and the offset of the plane of a face. False when it is degenerate.*/
        static bool getPlane(const SilhouetteMeshFace& aFace, MathVector3d& aNormal, double& anOffset)
        {
            const MathVector3d a = toDouble(aFace.getVertex(0)), b = toDouble(aFace.getVertex(1)), c = toDouble(aFace.getVertex(2));
            aNormal = MathVector3d::cross(b - a, c - a);
            const double norm = aNormal.getNorm();
            if (!(norm > 0.0))
            {
                return false;
            }
            aNormal *= 1.0 / norm;
            anOffset = -aNormal.dot(a);
            return true;
        }

        static MathVector3d toDouble(const MathVector3f& v)
        {
            return MathVector3d(v.x, v.y, v.z);
        }

        /** @brief A basis of the plane of normal aNormal.*/
        static void getBasis(const MathVector3d& aNormal, MathVector3d& u, MathVector3d& v)
        {
            const MathVector3d axis = std::fabs(aNormal.x) < 0.6 ? MathVector3d(1, 0, 0) : MathVector3d(0, 1, 0);
            u = MathVector3d::cross(aNormal, axis);
            u.normalize();
            v = MathVector3d::cross(aNormal, u);
        }

        /** @brief The convex hull of the vertices of the faces, in the plane, counterclockwise around aNormal (Andrew's
        monotone chain), as 3D points.*/
        template <class Faces>
        static std::vector<MathVector3d> getHull(const Faces& someFaces, const std::vector<size_t>& someMembers, const MathVector3d& aNormal)
        {
            MathVector3d u, v;
            getBasis(aNormal, u, v);
            std::vector<std::pair<std::pair<double, double>, MathVector3d>> points;
            for (size_t m : someMembers)
            {
                for (size_t i = 0; i < someFaces[m].getVertexCount(); i++)
                {
                    const MathVector3d p = toDouble(someFaces[m].getVertex(i));
                    points.push_back(std::make_pair(std::make_pair(p.dot(u), p.dot(v)), p));
                }
            }
            std::sort(points.begin(), points.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            points.erase(std::unique(points.begin(), points.end(), [](const auto& a, const auto& b) { return a.first == b.first; }), points.end());
            if (points.size() < 3)
            {
                return std::vector<MathVector3d>();
            }
            auto cross = [](const std::pair<double, double>& o, const std::pair<double, double>& a, const std::pair<double, double>& b)
            {
                return (a.first - o.first) * (b.second - o.second) - (a.second - o.second) * (b.first - o.first);
            };
            std::vector<size_t> hull(2 * points.size());
            size_t k = 0;
            for (size_t i = 0; i < points.size(); i++)
            {
                while (k >= 2 && cross(points[hull[k - 2]].first, points[hull[k - 1]].first, points[i].first) <= 0.0) k--;
                hull[k++] = i;
            }
            for (size_t i = points.size() - 1, t = k + 1; i > 0; i--)
            {
                while (k >= t && cross(points[hull[k - 2]].first, points[hull[k - 1]].first, points[i - 1].first) <= 0.0) k--;
                hull[k++] = i - 1;
            }
            std::vector<MathVector3d> polygon;
            for (size_t i = 0; i + 1 < k; i++)
            {
                polygon.push_back(points[hull[i]].second);
            }
            return polygon; // counterclockwise in (u, v), with u x v = aNormal
        }

        /** @brief Whether the union of the faces is convex: its hull has the area of the faces.*/
        template <class Faces>
        static bool isConvexUnion(const Faces& someFaces, const std::vector<size_t>& someMembers, const MathVector3d& aNormal)
        {
            double area = 0.0;
            for (size_t m : someMembers)
            {
                area += getFaceArea(someFaces[m]);
            }
            const std::vector<MathVector3d> hull = getHull(someFaces, someMembers, aNormal);
            double hullArea = 0.0;
            for (size_t i = 1; i + 1 < hull.size(); i++)
            {
                hullArea += 0.5 * MathVector3d::cross(hull[i] - hull[0], hull[i + 1] - hull[0]).getNorm();
            }
            return std::fabs(hullArea - area) <= 1e-9 * std::max(area, 1e-300);
        }

        void selectLargeOccluders(std::vector<VisibilityOccluderCandidate>& occluders, const VisibilityOrderingContext& aContext) const
        {
            mRanks.clear();
            if (mMaximumCount == 0 || aContext.light == nullptr || aContext.receiver == nullptr || !aContext.patchOf)
            {
                return;
            }

            // the silhouette edges of every occluder, each once, with its candidate; the candidate of each patch key
            struct Edge
            {
                const SilhouetteMeshFace* face;
                size_t index;
                size_t candidate;
                MathVector3d a, b;
            };
            std::vector<Edge> edges;
            std::set<std::pair<const SilhouetteMeshFace*, size_t>> seen;
            std::map<size_t, size_t> candidateOf;
            std::set<size_t> geometries;
            std::vector<VisibilityOccluderPatch> pieces;
            for (size_t c = 0; c < occluders.size(); c++)
            {
                if (occluders[c].patches == nullptr || occluders[c].patches->empty())
                {
                    continue;
                }
                candidateOf[occluders[c].key] = c;
                for (Silhouette* s : *occluders[c].patches)
                {
                    for (const SilhouetteMeshEdge& edge : s->getMeshEdges())
                    {
                        if (seen.insert(std::make_pair(edge.mFace, edge.mEdgeIndex)).second)
                        {
                            const MathVector2i ends = edge.mFace->getEdge(edge.mEdgeIndex);
                            edges.push_back(Edge{ edge.mFace, edge.mEdgeIndex, c, toDouble(edge.mFace->getVertex(ends.x)), toDouble(edge.mFace->getVertex(ends.y)) });
                        }
                    }
                }
                // the convex pieces of the geometry, once per geometry: its patches share its faces
                if (geometries.insert(occluders[c].geometryId).second)
                {
                    const std::vector<VisibilityOccluderPatch> own = buildPatches((*occluders[c].patches)[0]->getMeshFaces(), occluders[c].geometryId);
                    pieces.insert(pieces.end(), own.begin(), own.end());
                }
            }

            // what each patch hides: the edges its pieces hide, not its own
            std::map<size_t, std::set<size_t>> hiddenOf; // candidate -> edges
            for (const VisibilityOccluderPatch& piece : pieces)
            {
                /* The patch of the piece: the one all its faces belong to. A piece is coplanar, and with the silhouette
                optimisation no silhouette edge runs inside it; without it, every face is a patch of its own, and a piece
                of several faces lies in no single patch: subtracting one of them would not subtract the piece, and the
                piece proves nothing. A face in no patch is taken as one too: the shaft test of the silhouette processor
                reads the edges of a face, not its inside. */
                size_t key = cNoOccluderKey;
                bool single = true;
                for (const SilhouetteMeshFace* face : piece.faces)
                {
                    const size_t k = aContext.patchOf(face);
                    single = single && k != cNoOccluderKey && (key == cNoOccluderKey || key == k);
                    key = k;
                }
                auto candidate = candidateOf.find(key);
                if (!single || key == cNoOccluderKey || candidate == candidateOf.end())
                {
                    continue;
                }
                for (size_t e = 0; e < edges.size(); e++)
                {
                    if (edges[e].candidate == candidate->second || piece.faces.count(edges[e].face) != 0)
                    {
                        continue; // its own edges
                    }
                    if (isHiddenFrom(edges[e].a, edges[e].b, piece, *aContext.light, cMargin)
                        || isHiddenFrom(edges[e].a, edges[e].b, piece, *aContext.receiver, cMargin))
                    {
                        hiddenOf[candidate->second].insert(e);
                    }
                }
            }

            // greedily, the patch hiding the most edges not hidden yet
            std::vector<char> done(edges.size(), 0);
            for (size_t count = 0; count < mMaximumCount; count++)
            {
                size_t best = occluders.size();
                size_t bestCount = 0;
                for (const auto& entry : hiddenOf)
                {
                    if (occluders[entry.first].large)
                    {
                        continue;
                    }
                    size_t n = 0;
                    for (size_t e : entry.second)
                    {
                        n += done[e] ? 0 : 1;
                    }
                    if (n > bestCount)
                    {
                        best = entry.first;
                        bestCount = n;
                    }
                }
                if (best == occluders.size() || bestCount < std::max<size_t>(mMinimumHidden, 1))
                {
                    break;
                }
                occluders[best].large = true;
                mRanks[occluders[best].key] = count;
                for (size_t e : hiddenOf[best])
                {
                    /* The large occluders are subtracted first, in the order chosen: an edge of one chosen before this
                    one is cut by its own pass before this one is subtracted, and stays. */
                    if (!done[e] && !occluders[edges[e].candidate].large)
                    {
                        done[e] = 1;
                        occluders[edges[e].candidate].skippedEdges.insert(std::make_pair(edges[e].face, edges[e].index));
                    }
                }
            }
        }

        // the order a large occluder was chosen in
        size_t getRank(const VisibilityOccluderCandidate& anOccluder) const
        {
            auto rank = mRanks.find(anOccluder.key);
            return rank == mRanks.end() ? size_t(-1) : rank->second;
        }

        const VisibilityOccluderOrdering* mWrapped;
        size_t mMinimumHidden;
        size_t mMaximumCount;
        mutable std::map<size_t, size_t> mRanks; /**< @brief The order the large occluders were chosen in, by key (for the query being prepared)*/
    };
}
