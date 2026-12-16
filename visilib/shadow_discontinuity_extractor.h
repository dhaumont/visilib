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

#include <map>
#include <set>
#include <utility>
#include <vector>

#include "geometry_convex_polygon.h"
#include "math_combinatorial.h"
#include "math_conic_2.h"
#include "math_frame_3.h"
#include "math_geometry.h"
#include "math_plucker_6.h"
#include "math_plucker_traits.h"
#include "plucker_polyhedron.h"
#include "plucker_polytope.h"
#include "shadow_containment.h"
#include "shadow_event_family.h"
#include "visibility_event.h"
#include "visibility_event_registry.h"

namespace visilib
{
    /** @brief Collects the shadow discontinuities of the visible cells of a query, and traces them on the receiver plane.

    Query polygon 0 is the light, query polygon 1 the receiver. Each visible cell of the occlusion tree is a set of free
    lines from the light to the receiver, bounded by the hyperplanes of edges. A visibility event of the cell is a set of
    its hyperplanes whose common lines form a one parameter family: three of them in the general space, the lines
    meeting three edges (cCommonFacetsForEdge), one in the directional family, the rays meeting one edge. The free part
    of the event is the range of the family the cell holds: inside every other facet, and meeting the real segments of
    the edges, not only their lines.

    The candidates are the subsets of cCommonFacetsForEdge facets of each vertex of the cell: a face of the cell carrying
    an event has vertices, and they lie on its facets. Each candidate is read through the registry of the edges:
    - an edge of the receiver: the lines run along the boundary of the receiver, not a shadow. Left out.
    - two edges sharing a real vertex v: the lines through v meeting the remaining edge (a VE event). The other lines
      meeting both edges lie in their plane, the plane of the light or of a face of an occluder, and are left out.
    - three edges pairwise skew: their transversals (an EEE event).
    - two coplanar edges with no common vertex (parallel, or crossing outside one of them) and a third edge crossing
      their plane at q: the lines of the plane through q meeting both (an EE_COPLANAR event, the walls of a crack, say;
      see addCoplanarEvent). Left out when their plane is that of a face of an occluder (the lines lie in the face), and
      when two or three of the pairs are coplanar.

    The same event is found by every cell along it, possibly through different hyperplanes of the same edge: the free
    ranges are gathered by the edges of the event (the feature ids of the registry) and joined, so that each maximal
    range gives one arc.

    Each cell also gives the traces of the ranges it adds, as they are drawn (see addVisibleCell): computed once per
    cell, they show the discontinuities found so far while the query runs, without tracing the events again.*/
    template<class P, class S>
    class ShadowDiscontinuityExtractor
    {
    public:
        /** @brief Prepare the extraction for aLight and aReceiver, the hyperplanes being described by aRegistry; anAxis runs
        from the light to the receiver (see VisibilityExactQuery_::getRayAxis): the direction of the rays of a directional
        light, else from the center of the light to the center of the receiver. The center of the light is the point of a point light.*/
        ShadowDiscontinuityExtractor(const VisibilityEventRegistry* aRegistry, const GeometryConvexPolygon& aLight, const GeometryConvexPolygon& aReceiver, const MathVector3d& anAxis)
            : mRegistry(aRegistry),
            mVisibleCellCount(0),
            mCandidateCount(0),
            mDegenerateCount(0)
        {
            const MathVector3d receiverCenter = MathGeometry::getGravityCenter(aReceiver);
            mOrientation = anAxis;
            mLightPoint = MathGeometry::getGravityCenter(aLight);

            MathVector3d axis = MathVector3d::X();
            if (aReceiver.getVertexCount() >= 2)
            {
                axis = aReceiver.getVertex(1) - aReceiver.getVertex(0);
            }
            MathVector3d normal = aReceiver.getPlane().mNormal;
            if (MathVector3d::cross(normal, axis).getSquaredNorm() <= 1e-24 * normal.getSquaredNorm() * axis.getSquaredNorm())
            {
                MathVector3d v;
                MathGeometry::getTangentBasis(normal.getNormalized(), axis, v);
            }
            mFrame = MathFrame3d(receiverCenter, normal, axis);
        }

        /** @brief A hyperplane of an event, and the side of it the cell lies on (see PluckerPolytope::CellFacet).*/
        struct EventPlane
        {
            MathPlucker6d mPlane;
            double mSign;
        };

        /** @brief What the extraction reads of a visible cell, read once from the live cell (see gatherCell): the
        incidences of the polyhedron keep changing as the query goes on, the events of the cell are those it had when it
        was found visible. Kept with the result, it lets the extraction be run again after the query (see addCell).

        Only indices and sides are kept: the hyperplanes themselves are those of the polyhedron, which never change once
        added, and addCell reads them there.*/
        struct CellInput
        {
            std::vector<uint32_t> mFacets;                        /**< @brief The registered hyperplanes the cell lies on one side of (its facets), in the order of the registry*/
            std::vector<int8_t> mFacetSigns;                      /**< @brief The side of each (see PluckerPolytope::CellFacet)*/
            std::vector<uint32_t> mCandidates;                    /**< @brief The candidate events whose hyperplanes all carry an edge: cCommonFacetsForEdge hyperplanes each, one after the other*/
            MathPlucker6d mCenter = MathPlucker6d::Zero();        /**< @brief A line inside the cell (see addFreeRanges)*/
            size_t mCandidateCount = 0;                           /**< @brief The candidate events, known or not*/
        };

        /** @brief Read what the extraction needs of a visible cell (see CellInput), its hyperplanes described by aRegistry.
        The cell must be alive: its vertices and facets are read in place.*/
        static void gatherCell(const VisibilityEventRegistry* aRegistry, PluckerPolyhedron<P>* aPolyhedron, PluckerPolytope<P>* aPolytope, const S& aTolerance, CellInput& anInput)
        {
            anInput = CellInput();

            /* The cell is bounded by every edge it lies behind, not only by the hyperplanes tight on its vertices: those
            are a part of the facets of the hull of the vertices, and lines that satisfy them alone can leave the cell
            (across an edge of the receiver, say). Every registered edge the cell lies behind is a bound, among them all
            the splits from the root to the cell. */
            std::vector<typename PluckerPolytope<P>::CellFacet> cellFacets;
            bool flat = false;
            aPolytope->getCellFacets(aPolyhedron, aTolerance, aRegistry->getHyperplanes(), cellFacets, flat);
            anInput.mFacets.reserve(cellFacets.size());
            anInput.mFacetSigns.reserve(cellFacets.size());
            for (const auto& f : cellFacets)
            {
                anInput.mFacets.push_back(uint32_t(f.index));
                anInput.mFacetSigns.push_back(int8_t(f.sign));
            }

            /* A line inside the cell: the sum of its vertices, each brought to a unit norm. Moving a line of an event a little
            towards it gives a free line of the cell next to the event (see addFreeRanges). */
            if constexpr (!MathPluckerCellTraits<P>::cAllLinesReal)
            {
                for (size_t vertex : aPolytope->getVertices())
                {
                    const MathPlucker6d x = convert<MathPlucker6d>(aPolyhedron->get(vertex));
                    const double norm = std::sqrt(x.scalarDot(x));
                    if (norm > 0.0)
                    {
                        anInput.mCenter += x * (1.0 / norm);
                    }
                }
            }

            std::set<std::vector<size_t>> candidates;
            for (size_t vertex : aPolytope->getVertices())
            {
                MathCombinatorial::forEachSubset(aPolyhedron->getFacetsDescription(vertex), MathPluckerCellTraits<P>::cCommonFacetsForEdge,
                    [&](const std::vector<size_t>& subset) { candidates.insert(subset); });
            }

            for (const std::vector<size_t>& candidate : candidates)
            {
                anInput.mCandidateCount++;
                bool known = true;
                for (size_t hyperplane : candidate)
                {
                    if (aRegistry->getFeatureId(hyperplane) == VisibilityEventRegistry::cNoFeature)
                    {
                        known = false;
                        break;
                    }
                }
                if (known)
                {
                    for (size_t hyperplane : candidate)
                    {
                        anInput.mCandidates.push_back(uint32_t(hyperplane));
                    }
                }
            }
        }

        /** @brief Gather the free events of a visible cell, as read by gatherCell from aPolyhedron, and append to
        someTraces the traces of the free ranges the cell adds, one per range, for their visualisation (see
        ShadowDiscontinuityTrace); no traces when someTraces is null.*/
        void addCell(const CellInput& anInput, const PluckerPolyhedron<P>* aPolyhedron, std::vector<ShadowDiscontinuityTrace>* someTraces)
        {
            mVisibleCellCount++;
            mCandidateCount += anInput.mCandidateCount;
            mCellRanges.clear();
            mCellCenter = anInput.mCenter;

            // the facets of the cell, rebuilt from the planes of the polyhedron (as PluckerPolytope::getCellFacets made them)
            std::vector<ShadowCellFacet> facets;
            facets.reserve(anInput.mFacets.size());
            std::map<size_t, double> sides; // the side of each hyperplane the cell lies on, for the containment of its events
            for (size_t i = 0; i < anInput.mFacets.size(); i++)
            {
                const size_t index = anInput.mFacets[i];
                const double sign = double(anInput.mFacetSigns[i]);
                const PlaneCache& plane = getPlane(aPolyhedron, index);
                if (!plane.mHasFacet)
                {
                    continue;
                }
                const size_t id = mRegistry->getFeatureId(index);
                facets.push_back(ShadowCellFacet{ plane.mFacet.direction, plane.mFacet.location, sign, id == VisibilityEventRegistry::cNoFeature ? VisibilityEventRegistry::cNoFeature : mRegistry->getGroupId(id) });
                sides[index] = sign;
            }

            const size_t width = MathPluckerCellTraits<P>::cCommonFacetsForEdge;
            std::vector<size_t> features(width);
            std::vector<EventPlane> planes;
            for (size_t c = 0; c + width <= anInput.mCandidates.size(); c += width)
            {
                planes.clear();
                for (size_t k = 0; k < width; k++)
                {
                    const size_t hyperplane = anInput.mCandidates[c + k];
                    features[k] = mRegistry->getFeatureId(hyperplane);
                    // the hyperplane as the cell was split with, and the side the cell lies on (0 when unknown); the
                    // directional events are not classified
                    if constexpr (!MathPluckerCellTraits<P>::cAllLinesReal)
                    {
                        const auto side = sides.find(hyperplane);
                        planes.push_back(EventPlane{ getPlane(aPolyhedron, hyperplane).mPlane, side == sides.end() ? 0.0 : side->second });
                    }
                }

                if constexpr (MathPluckerCellTraits<P>::cAllLinesReal)
                {
                    const size_t group = mRegistry->getGroupId(features[0]);
                    std::vector<ShadowCellFacet> others;
                    for (const ShadowCellFacet& facet : facets)
                    {
                        if (facet.mGroup != group)
                        {
                            others.push_back(facet);
                        }
                    }
                    for (size_t piece : mRegistry->getCollinearFeatures(features[0]))
                    {
                        addLightEvent(piece, others);
                    }
                }
                else
                {
                    addEvent(features, planes, facets);
                }
            }

            // the traces of the ranges this cell added, computed once, for the view of the discontinuities found so far
            for (const auto& range : mCellRanges)
            {
                ShadowDiscontinuityArc arc;
                if (someTraces != nullptr && traceArc(*range.first, range.second.first, range.second.second, arc))
                {
                    someTraces->push_back(ShadowDiscontinuityTrace(arc));
                }
            }
            mCellRanges.clear();
        }

        /** @brief Gather the free events of a visible cell (gatherCell, then addCell).*/
        void addVisibleCell(PluckerPolyhedron<P>* aPolyhedron, PluckerPolytope<P>* aPolytope, const S& aTolerance, std::vector<ShadowDiscontinuityTrace>& someTraces)
        {
            CellInput input;
            gatherCell(mRegistry, aPolyhedron, aPolytope, aTolerance, input);
            addCell(input, aPolyhedron, &someTraces);
        }

        /** @brief Trace the gathered events on the receiver plane: append one arc per maximal free range.*/
        void getArcs(std::vector<ShadowDiscontinuityArc>& arcs) const
        {
            for (const auto& entry : mEvents)
            {
                const EventRecord& record = entry.second;
                std::vector<std::pair<double, double>> ranges = record.mRanges;
                std::sort(ranges.begin(), ranges.end());

                std::vector<std::pair<double, double>> joined;
                for (const auto& range : ranges)
                {
                    if (!joined.empty() && range.first <= joined.back().second + 1e-9)
                    {
                        joined.back().second = std::max(joined.back().second, range.second);
                    }
                    else
                    {
                        joined.push_back(range);
                    }
                }

                for (const auto& range : joined)
                {
                    ShadowDiscontinuityArc arc;
                    if (traceArc(record, range.first, range.second, arc) && !isDirectionalDuplicate(arc, arcs))
                    {
                        arcs.push_back(arc);
                    }
                }
            }
        }

        const MathFrame3d& getFrame() const { return mFrame; }
        size_t getVisibleCellCount() const { return mVisibleCellCount; }
        size_t getCandidateCount() const { return mCandidateCount; }
        size_t getDegenerateCount() const { return mDegenerateCount; }
        size_t getEventCount() const { return mEvents.size(); }

    private:
        /** @brief A hyperplane of the polyhedron in double, converted once per extractor: as an event plane, and as a
        facet (see PluckerPolytope::makeCellFacet).*/
        struct PlaneCache
        {
            bool mFilled = false;
            bool mHasFacet = false;
            MathPlucker6d mPlane;
            typename PluckerPolytope<P>::CellFacet mFacet;
        };

        const PlaneCache& getPlane(const PluckerPolyhedron<P>* aPolyhedron, size_t anIndex)
        {
            if (anIndex >= mPlanes.size())
            {
                mPlanes.resize(std::max(anIndex + 1, aPolyhedron->getLinesCount()));
            }
            PlaneCache& entry = mPlanes[anIndex];
            if (!entry.mFilled)
            {
                const P& plane = aPolyhedron->get(anIndex);
                if constexpr (!MathPluckerCellTraits<P>::cAllLinesReal)
                {
                    // the event planes of the general family only (see addCell)
                    entry.mPlane = convert<MathPlucker6d>(plane);
                }
                entry.mHasFacet = PluckerPolytope<P>::makeCellFacet(plane, anIndex, 1.0, entry.mFacet);
                entry.mFilled = true;
            }
            return entry;
        }


        /** @brief An event and the free ranges of its family gathered over the cells.*/
        struct EventRecord
        {
            ShadowDiscontinuityArc::Event mEvent;
            ShadowEventFamily mFamily;
            std::vector<MathVector3d> mEdges;   // the three lines (two points each) the conic of an EEE event is made of, or the edges of a VE event
            std::vector<std::pair<double, double>> mRanges;
            /* The containment of the event, gathered over the cells that hold it (see addFreeRanges): a cell with free lines on
            both sides of it, the side of the free lines of the one sided cells, a cell the test did not apply to.*/
            bool mTwoSided = false;
            int mSide = 0;
            bool mIndeterminate = false;

            ShadowDiscontinuityArc::Containment getContainment() const
            {
                if (mTwoSided) return ShadowDiscontinuityArc::INTERNAL;
                if (mSide != 0) return ShadowDiscontinuityArc::UMBRA_BOUNDARY;
                if (mIndeterminate) return ShadowDiscontinuityArc::INDETERMINATE;
                return ShadowDiscontinuityArc::UNCLASSIFIED;
            }
        };

        /** @brief The key of an event: its kind, then the ids and coordinates that make its family.*/
        typedef std::vector<double> EventKey;

        /** @brief Read the event of three facets on every piece of their lines.

        A facet carries a line, and the edges of that line (its collinear group) are all pieces of the boundary the
        facet stands for: the event is read for each choice of one piece per facet, the clipping keeping the lines that
        lean on the piece itself. Two facets on the same line are one constraint, not two: their lines meet along all
        of it, and the triple is not an event.*/
        void addEvent(const std::vector<size_t>& someFeatures, const std::vector<EventPlane>& somePlanes, const std::vector<ShadowCellFacet>& someFacets)
        {
            size_t group[3];
            for (int i = 0; i < 3; i++)
            {
                if (mRegistry->getFeature(someFeatures[i]).mFlat)
                {
                    return; // an edge inside a flat region of an occluder: the lines leaning on it cross the occluder
                }
                group[i] = mRegistry->getGroupId(someFeatures[i]);
            }
            if (group[0] == group[1] || group[0] == group[2] || group[1] == group[2])
            {
                return;
            }

            /* The lines of the event lie on the hyperplanes of its own lines: on the three facets, and on the hyperplanes
            of the other pieces of the same lines, which only the rounding of the coordinates keeps from being the same
            planes. Clipping the family by them would read that rounding as a side: they are left out. */
            std::vector<ShadowCellFacet> facets;
            facets.reserve(someFacets.size());
            for (const ShadowCellFacet& facet : someFacets)
            {
                if (facet.mGroup != group[0] && facet.mGroup != group[1] && facet.mGroup != group[2])
                {
                    facets.push_back(facet);
                }
            }

            for (size_t a : mRegistry->getCollinearFeatures(someFeatures[0]))
            {
                for (size_t b : mRegistry->getCollinearFeatures(someFeatures[1]))
                {
                    for (size_t c : mRegistry->getCollinearFeatures(someFeatures[2]))
                    {
                        // the event of the pieces, identified by their ids in a canonical order; each keeps its hyperplane
                        std::vector<std::pair<size_t, size_t>> order = { { a, 0 }, { b, 1 }, { c, 2 } };
                        std::sort(order.begin(), order.end());
                        const std::vector<size_t> pieces = { order[0].first, order[1].first, order[2].first };
                        const EventPlane planes[3] = { somePlanes[order[0].second], somePlanes[order[1].second], somePlanes[order[2].second] };
                        addSegmentEvent(pieces, planes, facets);
                    }
                }
            }
        }

        void addSegmentEvent(const std::vector<size_t>& someFeatures, const EventPlane somePlanes[3], const std::vector<ShadowCellFacet>& someFacets)
        {
            const VisibilityFeature* f[3];
            for (int i = 0; i < 3; i++)
            {
                f[i] = &mRegistry->getFeature(someFeatures[i]);
                if (f[i]->mKind == VisibilityFeature::RECEIVER_EDGE)
                {
                    return;
                }
            }

            // the vertices shared by two of the edges: each one gives the pencil over the third edge
            bool hasVertex = false;
            for (int i = 0; i < 3; i++)
            {
                for (int j = i + 1; j < 3; j++)
                {
                    const int shared = f[i]->getSharedRealEndpoint(*f[j]);
                    if (shared < 0)
                    {
                        continue;
                    }
                    hasVertex = true;
                    const int k = 3 - i - j;
                    const MathVector3d& vertex = f[i]->mEndpoints[shared];
                    const VisibilityFeature& edge = *f[k];
                    if (edge.mSynthetic || edge.getSharedRealEndpoint(*f[i]) >= 0 || edge.getSharedRealEndpoint(*f[j]) >= 0)
                    {
                        // the third edge is padding, or touches the vertex too: the lines lie in a plane of the light or of an occluder
                        continue;
                    }
                    const bool lightVertex = f[i]->mKind == VisibilityFeature::LIGHT_EDGE && f[j]->mKind == VisibilityFeature::LIGHT_EDGE;
                    if (lightVertex && edge.mKind == VisibilityFeature::LIGHT_EDGE)
                    {
                        continue;
                    }
                    if (!lightVertex && (f[i]->mKind == VisibilityFeature::LIGHT_EDGE || f[j]->mKind == VisibilityFeature::LIGHT_EDGE))
                    {
                        // a light edge and an occluder edge sharing a point: the light touches the occluder
                        mDegenerateCount++;
                        continue;
                    }

                    EventKey key = { double(lightVertex ? ShadowDiscontinuityArc::VE_LIGHT_VERTEX : ShadowDiscontinuityArc::VE_OCCLUDER_VERTEX),
                                     vertex.x, vertex.y, vertex.z, double(someFeatures[k]) };
                    auto iter = mEvents.find(key);
                    if (iter == mEvents.end())
                    {
                        EventRecord record;
                        record.mEvent = lightVertex ? ShadowDiscontinuityArc::VE_LIGHT_VERTEX : ShadowDiscontinuityArc::VE_OCCLUDER_VERTEX;
                        if (!record.mFamily.buildVertexPencil(vertex, edge.mEndpoints[0], edge.mEndpoints[1], mOrientation))
                        {
                            mDegenerateCount++;
                            continue;
                        }
                        record.mEdges = { f[i]->mEndpoints[0], f[i]->mEndpoints[1], f[j]->mEndpoints[0], f[j]->mEndpoints[1], edge.mEndpoints[0], edge.mEndpoints[1] };
                        iter = mEvents.insert(std::make_pair(key, record)).first;
                    }
                    // the events of a vertex of the light are left unclassified: the containment does not hold there yet
                    addFreeRanges(iter->second, somePlanes, someFacets, !lightVertex);
                }
            }
            if (hasVertex)
            {
                return;
            }

            // no shared vertex: three edges, at most one of them on the light
            size_t lightEdges = 0;
            for (int i = 0; i < 3; i++)
            {
                if (f[i]->mSynthetic)
                {
                    return;
                }
                lightEdges += f[i]->mKind == VisibilityFeature::LIGHT_EDGE ? 1 : 0;
            }
            if (lightEdges > 1)
            {
                return; // two edges of the light: the lines meeting both lie in its plane
            }

            MathPlucker6d lines[3];
            for (int i = 0; i < 3; i++)
            {
                lines[i] = MathPlucker6d(f[i]->mEndpoints[0], f[i]->mEndpoints[1]);
            }
            int coplanarPairs = 0;
            int coplanar[2] = { -1, -1 };
            for (int i = 0; i < 3; i++)
            {
                for (int j = i + 1; j < 3; j++)
                {
                    if (isCoplanar(lines[i], lines[j]))
                    {
                        coplanarPairs++;
                        coplanar[0] = i;
                        coplanar[1] = j;
                    }
                }
            }
            if (coplanarPairs == 1)
            {
                addCoplanarEvent(someFeatures, f, coplanar[0], coplanar[1], somePlanes, someFacets);
                return;
            }
            if (coplanarPairs > 1)
            {
                mDegenerateCount++;
                return;
            }

            EventKey key = { double(ShadowDiscontinuityArc::EEE), double(someFeatures[0]), double(someFeatures[1]), double(someFeatures[2]) };
            auto iter = mEvents.find(key);
            if (iter == mEvents.end())
            {
                EventRecord record;
                record.mEvent = ShadowDiscontinuityArc::EEE;
                const MathVector3d b[3] = { f[0]->mEndpoints[0], f[1]->mEndpoints[0], f[2]->mEndpoints[0] };
                const MathVector3d e[3] = { f[0]->mEndpoints[1], f[1]->mEndpoints[1], f[2]->mEndpoints[1] };
                if (!record.mFamily.buildTransversals(b, e, mOrientation))
                {
                    mDegenerateCount++;
                    return;
                }
                record.mEdges = { b[0], e[0], b[1], e[1], b[2], e[2] };
                iter = mEvents.insert(std::make_pair(key, record)).first;
            }
            addFreeRanges(iter->second, somePlanes, someFacets, true);
        }

        /** @brief The event of two coplanar edges i and j with no common vertex, and a third edge k crossing their plane P.

        The lines meeting the three lines lie in P through the point q where k crosses it, or go through the point where
        the lines of i and j cross (at infinity when they are parallel). The second set misses the light or the receiver
        in the cases met (the walls of a crack): only the first one is kept, the pencil of the lines of P through q
        meeting both segments. Seen from q, each segment covers an arc of directions (modulo pi): the pencil is spanned
        by their intersection, one or two arcs, each one carried on segment i. Its ranges are left unclassified. A plane
        of a face of an occluder along i or j (the two edges of a wall) is left out: its lines lie in the face.*/
        void addCoplanarEvent(const std::vector<size_t>& someFeatures, const VisibilityFeature* const f[3], int i, int j, const EventPlane somePlanes[3], const std::vector<ShadowCellFacet>& someFacets)
        {
            const int k = 3 - i - j;
            const MathVector3d& ai = f[i]->mEndpoints[0];
            const MathVector3d di = f[i]->mEndpoints[1] - ai;
            const MathVector3d& aj = f[j]->mEndpoints[0];
            const MathVector3d dj = f[j]->mEndpoints[1] - aj;
            const MathVector3d& ak = f[k]->mEndpoints[0];
            const MathVector3d dk = f[k]->mEndpoints[1] - ak;

            // the normal of P: from the two directions, or from one of them and the offset when they are parallel
            MathVector3d n = MathVector3d::cross(di, dj);
            const MathVector3d n2 = MathVector3d::cross(di, aj - ai);
            if (n2.getSquaredNorm() > n.getSquaredNorm())
            {
                n = n2;
            }
            const double nn = n.getNorm();
            const double scale = std::max(di.getNorm(), std::max(dj.getNorm(), dk.getNorm()));
            if (!(nn > 0.0) || !(scale > 0.0))
            {
                mDegenerateCount++;
                return;
            }
            n = n * (1.0 / nn);
            if (f[i]->isFacePlane(n) || f[j]->isFacePlane(n))
            {
                return; // the plane of a face of an occluder: the lines lie in the face, as for VE events
            }

            // q: k crossing P strictly inside its segment
            const double nd = n.dot(dk);
            if (!(std::fabs(nd) > 1e-9 * dk.getNorm()))
            {
                mDegenerateCount++; // k parallel to P, or in it
                return;
            }
            const double t = n.dot(ai - ak) / nd;
            if (!(t > 1e-9) || !(t < 1.0 - 1e-9))
            {
                return; // k crosses the plane outside its segment: no line meets the three segments there
            }
            const MathVector3d q = ak + dk * t;

            // the directions from q in P: angles in the frame (u, v) of P, modulo pi
            const MathVector3d u = di * (1.0 / di.getNorm());
            const MathVector3d v = MathVector3d::cross(n, u);
            auto angle = [&](const MathVector3d& x) { const MathVector3d w = x - q; return std::atan2(w.dot(v), w.dot(u)); };
            auto arc = [&](const MathVector3d& a, const MathVector3d& b, double& start, double& length) -> bool
            {
                const MathVector3d wa = a - q;
                const MathVector3d wb = b - q;
                const double cross = MathVector3d::cross(wa, wb).dot(n);
                const double reach = wa.getNorm() * wb.getNorm();
                if (!(std::fabs(cross) > 1e-12 * reach) && wa.dot(wb) > 0.0)
                {
                    return false; // q on the line of the segment, outside it
                }
                length = std::atan2(cross, wa.dot(wb));
                start = angle(a);
                if (length < 0.0)
                {
                    start += length;
                    length = -length;
                }
                return length < M_PI - 1e-12; // q on the segment itself: the edges touch, left out
            };
            double si, li, sj, lj;
            if (!arc(f[i]->mEndpoints[0], f[i]->mEndpoints[1], si, li) || !arc(f[j]->mEndpoints[0], f[j]->mEndpoints[1], sj, lj))
            {
                mDegenerateCount++;
                return;
            }

            // the arc of j relative to the start of the arc of i, modulo pi: it meets [0, li] once or twice
            double delta = std::fmod(sj - si, M_PI);
            if (delta < 0.0)
            {
                delta += M_PI;
            }
            std::vector<std::pair<double, double>> pieces;
            for (double offset : { delta, delta - M_PI })
            {
                const double lo = std::max(0.0, offset);
                const double hi = std::min(li, offset + lj);
                if (hi - lo > 1e-9)
                {
                    pieces.push_back(std::make_pair(lo, hi));
                }
            }

            // the point of segment i in the direction si + theta from q
            auto onSegmentI = [&](double theta) -> MathVector3d
            {
                const MathVector3d w = u * std::cos(si + theta) + v * std::sin(si + theta);
                const double den = MathVector3d::cross(w, di).dot(n);
                double s = std::fabs(den) > 0.0 ? MathVector3d::cross(w, q - ai).dot(n) / den : 0.0;
                s = std::min(1.0, std::max(0.0, s));
                return ai + di * s;
            };

            for (size_t piece = 0; piece < pieces.size(); piece++)
            {
                EventKey key = { double(ShadowDiscontinuityArc::EE_COPLANAR), double(someFeatures[0]), double(someFeatures[1]), double(someFeatures[2]), double(piece) };
                auto iter = mEvents.find(key);
                if (iter == mEvents.end())
                {
                    EventRecord record;
                    record.mEvent = ShadowDiscontinuityArc::EE_COPLANAR;
                    if (!record.mFamily.buildVertexPencil(q, onSegmentI(pieces[piece].first), onSegmentI(pieces[piece].second), mOrientation))
                    {
                        mDegenerateCount++;
                        continue;
                    }
                    record.mEdges = { f[i]->mEndpoints[0], f[i]->mEndpoints[1], f[j]->mEndpoints[0], f[j]->mEndpoints[1], f[k]->mEndpoints[0], f[k]->mEndpoints[1] };
                    iter = mEvents.insert(std::make_pair(key, record)).first;
                }
                addFreeRanges(iter->second, somePlanes, someFacets, false);
            }
        }

        /** @brief Add the free ranges of the event in the cell, and classify the event from a line L of them.

        The containment function of Teller (see ShadowContainment) assumes the free lines near L make one convex set, as
        they do through a sequence of holes. Past occluders they need not: around a vertex of an occluder they fill three
        of the four quadrants of its two edges, and several cells hold the event, each one convex. Each cell is classified
        on its own, and the event gathers them:
        - a cell whose vectors can be contained holds free lines on both sides of the event: the event is internal;
        - a cell whose vectors cannot holds free lines on one side only. That side is read from a free line of the cell
          next to L, L moved a little towards the inside of the cell, by the side of the trace of the event it crosses
          the receiver plane on;
        - two cells with free lines on opposite sides make the event internal as well. An event every cell of which is
          one sided, on the same side, bounds the umbra: on its other side no line reaches the light.
        The events of a vertex of the light (aClassify false) only gather their ranges, and stay UNCLASSIFIED: checked
        against the light seen from the receiver, the test disagrees on many of them, and is not trusted there yet. */
        void addFreeRanges(EventRecord& aRecord, const EventPlane somePlanes[3], const std::vector<ShadowCellFacet>& someFacets, bool aClassify)
        {
            std::vector<std::pair<double, double>> ranges;
            aRecord.mFamily.getFreeIntervals(someFacets, cTolerance, ranges);
            for (const auto& range : ranges)
            {
                mCellRanges.push_back(std::make_pair(&aRecord, range));
            }
            if (ranges.empty() || !aClassify)
            {
                aRecord.mRanges.insert(aRecord.mRanges.end(), ranges.begin(), ranges.end());
                return;
            }
            aRecord.mRanges.insert(aRecord.mRanges.end(), ranges.begin(), ranges.end());

            const double t = 0.5 * (ranges[0].first + ranges[0].second);
            MathPlucker6d line;
            if (!aRecord.mFamily.getLine(t, line))
            {
                return;
            }
            const MathPlucker6d planes[3] = { somePlanes[0].mPlane, somePlanes[1].mPlane, somePlanes[2].mPlane };
            const double signs[3] = { somePlanes[0].mSign, somePlanes[1].mSign, somePlanes[2].mSign };
            const ShadowDiscontinuityArc::Containment containment = ShadowContainment::classify(line, planes, signs);

            if (containment == ShadowDiscontinuityArc::INTERNAL)
            {
                aRecord.mTwoSided = true;
            }
            else if (containment == ShadowDiscontinuityArc::UMBRA_BOUNDARY)
            {
                const int side = getFreeSide(aRecord, t, line);
                if (side == 0)
                {
                    aRecord.mIndeterminate = true;
                }
                else if (aRecord.mSide == 0)
                {
                    aRecord.mSide = side;
                }
                else if (aRecord.mSide != side)
                {
                    aRecord.mTwoSided = true;
                }
            }
            else
            {
                aRecord.mIndeterminate = true;
            }
        }

        /** @brief The point where aLine crosses the receiver plane. False when it is parallel to the plane.*/
        bool getReceiverPoint(const MathPlucker6d& aLine, MathVector3d& aPoint) const
        {
            const MathVector3d d = aLine.getDirection();
            const double dn = d.dot(mFrame.getNormal());
            if (!(std::fabs(dn) > 1e-12 * d.getNorm()))
            {
                return false;
            }
            // the point of the line closest to the origin, slid along the line to the plane
            const MathVector3d p = MathVector3d::cross(d, aLine.getLocation()) * (1.0 / d.getSquaredNorm());
            aPoint = p - d * (mFrame.getSignedDistance(p) / dn);
            return true;
        }

        /** @brief The side of the trace of the event, on the receiver plane, the free lines of the current cell next to the
        line aLine = L(t) cross it on: +1 or -1 (relative to the direction of the trace as t grows), 0 when it cannot be told.*/
        int getFreeSide(const EventRecord& aRecord, double t, const MathPlucker6d& aLine) const
        {
            const double h = 1e-4;
            MathPlucker6d before, after;
            MathVector3d x, x0, x1;
            if (!getReceiverPoint(aLine, x) || !aRecord.mFamily.getLine(t - h, before) || !aRecord.mFamily.getLine(t + h, after)
                || !getReceiverPoint(before, x0) || !getReceiverPoint(after, x1))
            {
                return 0;
            }
            const MathVector3d normal = MathVector3d::cross(mFrame.getNormal(), x1 - x0); // across the trace, in the plane

            // L moved a little towards the cell: the cell holds its points with one orientation, the line is taken in it
            const double centerNorm = std::sqrt(mCellCenter.scalarDot(mCellCenter));
            const double lineNorm = std::sqrt(aLine.scalarDot(aLine));
            if (!(centerNorm > 0.0) || !(lineNorm > 0.0))
            {
                return 0;
            }
            const double orientation = mCellCenter.getDirection().dot(mOrientation) < 0.0 ? -1.0 : 1.0;
            const double epsilon = 1e-3;
            const MathPlucker6d moved = MathGeometry::getProjectionOnQuadric<MathPlucker6d, double>(
                aLine * (orientation / lineNorm) + mCellCenter * (epsilon / centerNorm));
            MathVector3d y;
            if (!getReceiverPoint(moved, y))
            {
                return 0;
            }
            const double across = (y - x).dot(normal);
            if (!(std::fabs(across) > 1e-9 * (y - x).getNorm() * normal.getNorm()))
            {
                return 0;
            }
            return across > 0.0 ? 1 : -1;
        }

        /** @brief The event of an occluder edge in a family of real lines: the rays of the light meeting it, those of a
        directional light (the direction of the axis of the query) or those from a point light (the pencil of its point).*/
        void addLightEvent(size_t aFeature, const std::vector<ShadowCellFacet>& someFacets)
        {
            const VisibilityFeature& feature = mRegistry->getFeature(aFeature);
            if (feature.mKind != VisibilityFeature::OCCLUDER_EDGE || feature.mFlat)
            {
                return; // the rays along the outline of the light or of the receiver
            }
            constexpr bool perspective = MathPluckerCellTraits<P>::cPerspectiveScreen;
            /* An edge along the rays (within a sine of 1e-6: the direction of the rays is read from a cell, to the rounding
            of its vertices), or whose line goes through the point of the light, traces a point on the receiver, not a
            discontinuity. */
            const MathVector3d edge = feature.mEndpoints[1] - feature.mEndpoints[0];
            const MathVector3d along = perspective ? feature.mEndpoints[0] - mLightPoint : mOrientation;
            if (MathVector3d::cross(edge, along).getSquaredNorm() <= 1e-12 * edge.getSquaredNorm() * along.getSquaredNorm())
            {
                return;
            }
            const ShadowDiscontinuityArc::Event event = perspective ? ShadowDiscontinuityArc::POINT_LIGHT : ShadowDiscontinuityArc::DIRECTIONAL;
            EventKey key = { double(event), double(aFeature) };
            auto iter = mEvents.find(key);
            if (iter == mEvents.end())
            {
                EventRecord record;
                record.mEvent = event;
                const bool built = perspective
                    ? record.mFamily.buildVertexPencil(mLightPoint, feature.mEndpoints[0], feature.mEndpoints[1], mOrientation)
                    : record.mFamily.buildDirectional(mOrientation, feature.mEndpoints[0], feature.mEndpoints[1]);
                if (!built)
                {
                    mDegenerateCount++;
                    return;
                }
                record.mEdges = { feature.mEndpoints[0], feature.mEndpoints[1] };
                iter = mEvents.insert(std::make_pair(key, record)).first;
            }
            const size_t before = iter->second.mRanges.size();
            iter->second.mFamily.getFreeIntervals(someFacets, cTolerance, iter->second.mRanges);
            for (size_t i = before; i < iter->second.mRanges.size(); i++)
            {
                mCellRanges.push_back(std::make_pair(&iter->second, iter->second.mRanges[i]));
            }
        }

        /** @brief Whether a directional (or point light) arc traces the same segment as one already given, in either
        direction: the edges of one line of the screen (see VisibilityEventRegistry::setProjection), the front and the back
        edge of a box seen along an axis say, trace the same discontinuity.*/
        static bool isDirectionalDuplicate(const ShadowDiscontinuityArc& anArc, const std::vector<ShadowDiscontinuityArc>& someArcs)
        {
            if (anArc.mEvent != ShadowDiscontinuityArc::DIRECTIONAL && anArc.mEvent != ShadowDiscontinuityArc::POINT_LIGHT)
            {
                return false;
            }
            // the direction of the rays is read from a cell: the traces of the edges of one screen line agree to its rounding
            const double tolerance = 1e-6 * (1.0 + anArc.mEndpoints[0].getNorm() + anArc.mEndpoints[1].getNorm());
            for (const ShadowDiscontinuityArc& other : someArcs)
            {
                if (other.mEvent != anArc.mEvent)
                {
                    continue;
                }
                const bool same = (other.mEndpoints[0] - anArc.mEndpoints[0]).getNorm() <= tolerance && (other.mEndpoints[1] - anArc.mEndpoints[1]).getNorm() <= tolerance;
                const bool reversed = (other.mEndpoints[0] - anArc.mEndpoints[1]).getNorm() <= tolerance && (other.mEndpoints[1] - anArc.mEndpoints[0]).getNorm() <= tolerance;
                if (same || reversed)
                {
                    return true;
                }
            }
            return false;
        }

        static bool isCoplanar(const MathPlucker6d& a, const MathPlucker6d& b)
        {
            /* the Klein form vanishes for lines meeting or parallel, relative to the length of the directions and the size of
            the moments. The edges come from float coordinates: two parallel edges of a rotated model give about 1e-10 */
            const double scale = a.getDirection().getNorm() * b.getLocation().getNorm() + a.getLocation().getNorm() * b.getDirection().getNorm()
                + a.getDirection().getNorm() * b.getDirection().getNorm();
            return std::fabs(a.dot(b)) <= 1e-6 * scale;
        }

        bool traceArc(const EventRecord& aRecord, double t0, double t1, ShadowDiscontinuityArc& arc) const
        {
            arc.mEvent = aRecord.mEvent;
            arc.mContainment = aRecord.getContainment();
            arc.mType = aRecord.mEvent == ShadowDiscontinuityArc::EEE ? ShadowDiscontinuityArc::CONIC : ShadowDiscontinuityArc::SEGMENT;
            arc.mFrame = mFrame;
            arc.mT0 = t0;
            arc.mT1 = t1;
            arc.mDirection = aRecord.mFamily.getDirectionCoefficients();
            arc.mLocation = aRecord.mFamily.getLocationCoefficients();
            arc.mEventEdges = aRecord.mEdges;

            if (!arc.getPoint(t0, arc.mEndpoints[0]) || !arc.getPoint(t1, arc.mEndpoints[1]))
            {
                return false;
            }
            if (t1 - t0 < cMinimumRange || (arc.mEndpoints[0] - arc.mEndpoints[1]).getNorm() <= 1e-12 * (1.0 + arc.mEndpoints[0].getNorm()))
            {
                return false; // the family shrinks to a single line on the receiver: a point, not a curve
            }

            arc.mLineCoefficients = MathVector2d::getHomogeneousLine(arc.mEndpoints[0], arc.mEndpoints[1]);
            if (arc.mType == ShadowDiscontinuityArc::CONIC)
            {
                MathPlucker6d lines[3];
                for (int i = 0; i < 3; i++)
                {
                    lines[i] = MathPlucker6d(aRecord.mEdges[2 * i], aRecord.mEdges[2 * i + 1]);
                }
                arc.mConic = MathConic2d::fromTransversalsOfThreeLines(lines, mFrame);
            }
            return true;
        }

        static constexpr double cMinimumRange = 1e-6; /**< @brief The range of the parameter, along an edge of unit length, under which an arc is a point*/
        static constexpr double cTolerance = 1e-9; /**< @brief How far outside a facet, as a distance, a line is still taken as in*/

        const VisibilityEventRegistry* mRegistry;
        MathFrame3d mFrame;
        MathVector3d mOrientation;
        MathVector3d mLightPoint;      /**< @brief The center of the light, the point of a point light*/
        std::map<EventKey, EventRecord> mEvents;
        size_t mVisibleCellCount;
        size_t mCandidateCount;
        size_t mDegenerateCount;
        MathPlucker6d mCellCenter;   /**< @brief A line inside the current cell (see addVisibleCell)*/
        std::vector<PlaneCache> mPlanes; /**< @brief The hyperplanes read so far, by index in the polyhedron (see getPlane)*/
        std::vector<std::pair<const EventRecord*, std::pair<double, double>>> mCellRanges; /**< @brief The free ranges the current cell added, with their event (see addVisibleCell)*/
    };
}
