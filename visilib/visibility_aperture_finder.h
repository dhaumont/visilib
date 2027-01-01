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

#include "visibility_solver.h"

#include "geometry_convex_polygon.h"
#include "silhouette_mesh_face.h"
#include "math_plucker_2.h"
#include "math_predicates.h"
#include "plucker_polyhedron.h"
#include "plucker_polytope.h"
#include "plucker_polytope_complex.h"
#include "plucker_polytope_splitter.h"
#include "visibility_exact_query.h"
#include "visibility_occluder_ordering.h"
#include "silhouette.h"
#include <fstream>
#include <sstream>
#include <map>
#include <unordered_map>
namespace visilib
{
    template<class P>
    class  PluckerPolytope;

    /** @brief Exact visibility determination algorithm based on an aperture finder heuristic. The algorithm stops as soon as an aperture was detected.

    This class manage the CSG operations sheduling in Plucker space.
    It implements an algorithm that searches if at least on aperture exist between the two source polygons, such that at least one line that is intersecting
    the two source polygons is not blocked by any occluder. */

    template<class P, class S>
    class VisibilityApertureFinder : public VisibilitySolver<P, S>
    {
    public:
        VisibilityApertureFinder(VisibilityExactQuery_<P, S>* aSolver,
            const MathPluckerNormalization<P, S>& normalization,
            S tolerance,
            bool detectApertureOnly);

        VisibilityResult resolve();
    private:
        /** @brief Search a cell. aHasFreeLine: the query needs every visible cell, and aPolytopeLines holds a line of this one
        known to meet no occluder (that of the parent, on this side of the split): the cell is then never taken for hidden by
        the edges of its occluders. aFirstEdge: every edge before this position of getEdgeOrder is inactive (see
        VisibilityExactQuery_::findNextEdge); 0 in the root.*/
        VisibilityResult resolveInternal(VisibilityResult& aGlobalResult, PluckerPolytope<P>* aPolytope, const std::string& occlusionTreeNodeSymbol, const std::vector<Silhouette*>& anOccluders, const std::vector<P>& aPolytopeLines, const std::vector<size_t>& aCellRays, size_t aFirstEdge, int aDepth, bool aHasFreeLine = false);
        void resize(size_t myInitiaLineCount, PluckerPolyhedron<P>* myPolyhedron, PluckerPolytope<P>* aPolytope);

        /** @brief A sample ray, for the order cell by cell: the line, as a point of the space of the cells, and the keys of
        the silhouette patches it hits.*/
        struct CellRay
        {
            P line;
            std::vector<size_t> patches;
        };

        /** @brief Prepare the order cell by cell (see VisibilityExactQuery_::isCellAdaptiveOrder): the sample rays as lines
        of the space of the cells, all of them in the root, and the edges of each patch in the order of getEdgeOrder.
        False when the query asks for the fixed order, or when the cells live in a space of rays (a point or a directional
        light) a segment of the scene gives no point of: the fixed order is kept.*/
        bool prepareCellOrder(std::vector<size_t>& someRootRays);

        /** @brief The next edge to try in a cell, ordered cell by cell: the first active edge (in the order of getEdgeOrder)
        of the patch most rays of the cell hit, ties to the patch coming first in that order; without a ray on a patch
        with an active edge, the first active edge of that order (see VisibilityExactQuery_::findNextEdge for
        aFirstPosition).*/
        bool findNextCellEdge(const std::vector<size_t>& someCellRays, size_t& aFirstPosition, size_t& anEdgeIndex, Silhouette*& aSilhouette);

        MathPluckerNormalization<P, S> mNormalization;
        bool mDetectApertureOnly;
        S mTolerance;
        bool mCellOrder = false;                               /**< @brief Whether the edges are ordered cell by cell*/
        std::vector<CellRay> mCellRays;                         /**< @brief The sample rays, by id, the added ones after the others*/
        std::unordered_map<size_t, std::vector<size_t>> mEdgesOfPatch; /**< @brief The positions in getEdgeOrder of the edges of each patch*/
    };

    template<class P, class S>
    VisibilityApertureFinder<P, S>::VisibilityApertureFinder(VisibilityExactQuery_<P, S>* mQuery, const MathPluckerNormalization<P, S>& normalization, S tolerance, bool detectApertureOnly)
        : VisibilitySolver<P, S>(mQuery),
        mNormalization(normalization),
        mTolerance(tolerance),
        mDetectApertureOnly(detectApertureOnly)
    {
    }

    template <class P, class S>
    VisibilityResult VisibilityApertureFinder<P, S>::resolve()
    {
        VisibilityResult myGlobalResult = HIDDEN;

        std::vector<size_t> myRootRays;
        mCellOrder = prepareCellOrder(myRootRays);

        resolveInternal(myGlobalResult, reinterpret_cast<PluckerPolytope<P>*>(VisibilitySolver<P, S>::mQuery->getComplex()->getRoot()), "*", std::vector<Silhouette*>(), std::vector<P>(), myRootRays, 0, 0);

        return VisibilitySolver<P, S>::conclude(myGlobalResult);
    }

    template <class P, class S>
    bool VisibilityApertureFinder<P, S>::prepareCellOrder(std::vector<size_t>& someRootRays)
    {
        mCellRays.clear();
        mEdgesOfPatch.clear();
        someRootRays.clear();
        VisibilityExactQuery_<P, S>* query = VisibilitySolver<P, S>::mQuery;
        if constexpr (MathPluckerCellTraits<P>::cAllLinesReal)
        {
            return false;
        }
        else
        {
            const VisibilitySampleRays* samples = query->getApertureFinderSamples();
            if (!query->isCellAdaptiveOrder() || samples == nullptr || query->getEdgeOrder().empty())
            {
                return false;
            }
            const std::vector<std::pair<Silhouette*, size_t>>& order = query->getEdgeOrder();
            for (size_t position = 0; position < order.size(); position++)
            {
                mEdgesOfPatch[query->getSilhouetteIndex(order[position].first)].push_back(position);
            }
            // every line of the query is a line of the root: the rays are all there
            for (const VisibilitySampleRays::Ray& ray : samples->getRays())
            {
                CellRay cellRay;
                cellRay.line = mNormalization.normalizePoint(MathGeometry::createEdgeFromPoints<P>(ray.begin, ray.end));
                cellRay.patches = ray.occluders;
                someRootRays.push_back(mCellRays.size());
                mCellRays.push_back(cellRay);
            }
            return true;
        }
    }

    template <class P, class S>
    bool VisibilityApertureFinder<P, S>::findNextCellEdge(const std::vector<size_t>& someCellRays, size_t& aFirstPosition, size_t& anEdgeIndex, Silhouette*& aSilhouette)
    {
        const std::vector<std::pair<Silhouette*, size_t>>& order = VisibilitySolver<P, S>::mQuery->getEdgeOrder();
        // the position of the first active edge of a patch, the size of the order when it has none (read once per patch)
        std::unordered_map<size_t, size_t> firstActive;
        auto getFirstActive = [&](size_t aPatch)
        {
            auto known = firstActive.find(aPatch);
            if (known != firstActive.end())
            {
                return known->second;
            }
            size_t first = order.size();
            auto edges = mEdgesOfPatch.find(aPatch);
            if (edges != mEdgesOfPatch.end())
            {
                for (size_t position : edges->second)
                {
                    if (order[position].first->getEdges()[order[position].second].mIsActive)
                    {
                        first = position;
                        break;
                    }
                }
            }
            firstActive[aPatch] = first;
            return first;
        };

        std::unordered_map<size_t, size_t> counts;
        for (size_t id : someCellRays)
        {
            for (size_t patch : mCellRays[id].patches)
            {
                if (getFirstActive(patch) < order.size())
                {
                    counts[patch]++;
                }
            }
        }
        size_t best = order.size();
        size_t bestCount = 0;
        for (const auto& count : counts)
        {
            const size_t first = getFirstActive(count.first);
            if (count.second > bestCount || (count.second == bestCount && first < best))
            {
                best = first;
                bestCount = count.second;
            }
        }
        if (best == order.size())
        {
            // no ray of the cell on a patch left to try: the fixed order
            return VisibilitySolver<P, S>::mQuery->findNextEdge(aFirstPosition, anEdgeIndex, aSilhouette);
        }
        aSilhouette = order[best].first;
        anEdgeIndex = order[best].second;
        return true;
    }

    template<class P, class S>
    VisibilityResult VisibilityApertureFinder<P, S>::resolveInternal(VisibilityResult& aGlobalResult, PluckerPolytope<P>* aPolytope, const std::string& occlusionTreeNodeSymbol, const std::vector<Silhouette*>& anOccluders, const std::vector<P>& aPolytopeLines, const std::vector<size_t>& aCellRays, size_t aFirstEdge, int aDepth, bool aHasFreeLine)
    {
        PluckerPolyhedron<P>* myPolyhedron = reinterpret_cast<PluckerPolyhedron<P>*> (VisibilitySolver<P, S>::mQuery->getComplex()->getPolyhedron());
        size_t myInitiaLineCount = myPolyhedron->getLinesCount();

#ifdef OUTPUT_DEBUG_FILE
        std::ofstream& debugOutput = VisibilitySolver<P, S>::mDebugger->getDebugOutput();
        V_LOG(debugOutput, "Resolve internal ", occlusionTreeNodeSymbol);
        aPolytope->outputProperties(debugOutput, myPolyhedron);
#endif
        if (aDepth > VisibilitySolver<P, S>::mQuery->getConfiguration().maximumRecursionDepth)
        {
            std::cerr << "Overflow detected: more than " << VisibilitySolver<P, S>::mQuery->getConfiguration().maximumRecursionDepth << " recursive calls...." << std::endl;
#ifdef OUTPUT_DEBUG_FILE
            V_LOG(debugOutput, "RESULT FAILURE: Overflow detected : more than " + std::to_string(VisibilitySolver<P, S>::mQuery->getConfiguration().maximumRecursionDepth) + " recursive calls....", occlusionTreeNodeSymbol);
#endif
            aGlobalResult = FAILURE;
            return FAILURE;
        }
        if (VisibilitySolver<P, S>::isTimedOut())
        {
  #ifdef OUTPUT_DEBUG_FILE
            V_LOG(debugOutput, "RESULT FAILURE: time budget over", occlusionTreeNodeSymbol);
#endif
            aGlobalResult = FAILURE;
            return FAILURE;
        }
        {
            HelperScopedTimer timer(VisibilitySolver<P, S>::mQuery->getStatistic(), STABBING_LINE_EXTRACTION);
            /* the splits of other cells since this one was made may have proven some of its vertices one point; a merge moves
            the vertex it keeps, which can collapse another edge */
            while (aPolytope->updateCollapsedEdges(myPolyhedron, mTolerance, VisibilitySolver<P, S>::mQuery->getStatistic()))
            {
            }
            aPolytope->computeEdgesIntersectingQuadric(myPolyhedron, mTolerance, VisibilitySolver<P, S>::mQuery->getStatistic());
        }
        if (!aPolytope->containsRealLines())
        {
#ifdef OUTPUT_DEBUG_FILE
            V_LOG(debugOutput, "RESULT HIDDEN: polytope does not contains real line", occlusionTreeNodeSymbol);
#endif
            VisibilitySolver<P, S>::mQuery->onCellHidden(aPolytope, myPolyhedron);
            VisibilitySolver<P, S>::mQuery->onCellEmpty(aPolytope);
            return HIDDEN;
        }

        aPolytope->checkValidity(myPolyhedron, mNormalization.isUnitNorm(), mTolerance);

        bool hasRay = false;
        bool myHasFreeLine = aHasFreeLine;
        std::vector<Silhouette*> myOccluders = anOccluders;
        std::vector<P> polytopeLines = aPolytopeLines;
        std::vector<size_t> myCellRays = aCellRays;
        if (myOccluders.empty())
        {
            int result = VisibilitySolver<P, S>::mQuery->collectAllOccluders(aPolytope, myPolyhedron, myOccluders, polytopeLines);
            /* Ordered cell by cell, the line cast for the cell is a sample like the others: it lies in the cell, and the
            patches it met are the ones the cell still has to be cut by. */
            if (mCellOrder && result == 1 && !polytopeLines.empty())
            {
                CellRay cellRay;
                cellRay.line = polytopeLines[0];
                for (Silhouette* occluder : myOccluders)
                {
                    const size_t key = VisibilitySolver<P, S>::mQuery->getSilhouetteIndex(occluder);
                    if (key != cNoOccluderKey && std::find(cellRay.patches.begin(), cellRay.patches.end(), key) == cellRay.patches.end())
                    {
                        cellRay.patches.push_back(key);
                    }
                }
                if (!cellRay.patches.empty())
                {
                    myCellRays.push_back(mCellRays.size());
                    mCellRays.push_back(cellRay);
                    VisibilitySolver<P, S>::mQuery->getStatistic()->inc(ORDERING_RAY_ADDED_COUNT);
                }
            }
            if (result == -1)
            {
#ifdef OUTPUT_DEBUG_FILE
                V_LOG(debugOutput, "RAY REJECTED (INVALID)", occlusionTreeNodeSymbol);
#endif
                if (!VisibilitySolver<P, S>::mQuery->isKeepingEveryVisibleCell())
                {
                    // given up without a line of it: neither seen visible nor hidden
                    VisibilitySolver<P, S>::mQuery->onCellUndecided(aPolytope, myPolyhedron);
                    return HIDDEN;
                }
                /* No line of the cell could be cast, which says nothing of the lines it holds: a query that needs
                every visible cell does not drop it, but splits it further by the edges of all the silhouettes, without
                the occluders a ray would have narrowed them to. Its leaves are certified one by one. */
                myOccluders.clear();
                polytopeLines.clear();
            }
            else if (result == 0)
            {
#ifdef OUTPUT_DEBUG_FILE
                    V_LOG(debugOutput, "RAY: IS VISIBLE", occlusionTreeNodeSymbol);
#endif
                    hasRay = true;
                    myHasFreeLine = VisibilitySolver<P, S>::mQuery->isKeepingEveryVisibleCell();
                    aGlobalResult = VISIBLE;
                    VisibilitySolver<P, S>::mQuery->onVisibilityProven();
                if (mDetectApertureOnly)
                {
                    return VISIBLE;
                }
            }
            else
            {
#ifdef OUTPUT_DEBUG_FILE
                V_LOG(debugOutput, "RAY: IS OCCLUDED", occlusionTreeNodeSymbol);
#endif
            }
        }

        /* A cell smaller than the minimum aperture is not searched any further (see exactMinimumAperture): an optimization
        that spares the splits of the small cells. Its ray has been cast first, above: a hole smaller than the aperture
        that the ray goes through still answers visible. The initial cell is the measure of the others, never dropped. */
        if (aDepth > 0 && VisibilitySolver<P, S>::mQuery->isCellBelowMinimumAperture(aPolytope, myPolyhedron))
        {
#ifdef OUTPUT_DEBUG_FILE
            V_LOG(debugOutput, "RESULT HIDDEN: cell smaller than the minimum aperture", occlusionTreeNodeSymbol);
#endif
            VisibilitySolver<P, S>::mQuery->onCellHidden(aPolytope, myPolyhedron);
            return HIDDEN;
        }

        /* The cell on the negative side of the edges of a patch is behind it, when a line of the cell hits the patch. The
        occluders of a free line are those near it, found by the beam: the lines of the cell may all pass beside one of
        them, on the negative side of the few edges it has in the shaft. A cell with a free line is never all hidden: it is
        split further, down to its leaves, by a query that needs every visible cell. The answer of the others is known since
        the free line, and they keep the shorter search (see SilhouetteContainer::isOccluded).*/
{
        HelperScopedTimer timer(VisibilitySolver<P, S>::mQuery->getStatistic(), OCCLUDER_TREATMENT);
        if (!myHasFreeLine && VisibilitySolver<P, S>::mQuery->isOccluded(aPolytope, myPolyhedron, myOccluders, polytopeLines))
        {
#ifdef OUTPUT_DEBUG_FILE
            V_LOG(debugOutput, "COUNT: IS OCCLUDED", occlusionTreeNodeSymbol);
#endif
            VisibilitySolver<P, S>::mQuery->onCellHidden(aPolytope, myPolyhedron);
            return HIDDEN;
        }
        else
        {
#ifdef OUTPUT_DEBUG_FILE
            V_LOG(debugOutput, "COUNT: maybe VISIBLE", occlusionTreeNodeSymbol);
#endif

        }
}
        Silhouette* mySilhouette = nullptr;
        size_t mySilhouetteEdgeIndex = 0;

        bool hasEdge = false;
        bool isVisible = false;

        /* The edges are tried one after the other on the cell. An edge that does not cross it, or whose hyperplane leaves
        it whole, is set aside (inactive, and processed when the cell lies on its negative side) and the next one is tried
        on the same cell: in place of a recursive call on the same cell, which made the depth count the edges examined
        rather than the splits, and overflowed in scenes of many silhouettes. An edge that splits the cell sends the search
        into the two children, and ends the loop. The edges set aside are put back when the call returns. */
        std::vector<std::pair<Silhouette*, size_t>> myExaminedEdges;
        std::vector<std::pair<Silhouette*, size_t>> myProcessedEdges;
        auto restoreEdges = [&]()
        {
            for (auto it = myProcessedEdges.rbegin(); it != myProcessedEdges.rend(); ++it)
            {
                it->first->popEdgeProcessed(it->second);
            }
            for (auto it = myExaminedEdges.rbegin(); it != myExaminedEdges.rend(); ++it)
            {
                it->first->setEdgeActive(it->second, true);
            }
            myProcessedEdges.clear();
            myExaminedEdges.clear();
        };

        // a candidate edge: the polytope is split with its hyperplane
        while ((hasEdge = mCellOrder ? findNextCellEdge(myCellRays, aFirstEdge, mySilhouetteEdgeIndex, mySilhouette)
                                     : VisibilitySolver<P, S>::mQuery->findNextEdge(aFirstEdge, mySilhouetteEdgeIndex, mySilhouette)))
        {
            SilhouetteEdge& myVisibilitySilhouetteEdge = mySilhouette->getEdge(mySilhouetteEdgeIndex);
            // the first piece stands for the edge where one segment is needed: the hyperplane, the split tree, the logs
            const SilhouetteMeshEdge& myFirstPiece = mySilhouette->getPiece(myVisibilitySilhouetteEdge, 0);
            SilhouetteMeshFace* face = myFirstPiece.mFace;

            V_ASSERT(myVisibilitySilhouetteEdge.mIsActive);
            // deactivate the candidate edge for further recursion
            mySilhouette->setEdgeActive(mySilhouetteEdgeIndex, false);

            MathVector2i edge = face->getEdge(myFirstPiece.mEdgeIndex);

            // Create the Plucker representation of the edge and add hyperplane of the edge and add it to the polyhedron

            MathVector3d a = convert<MathVector3d>(face->getVertex(edge.x));
            MathVector3d b = convert<MathVector3d>(face->getVertex(edge.y));

            bool intersect = false;

            {
                HelperScopedTimer timer(VisibilitySolver<P, S>::mQuery->getStatistic(), OCCLUDER_TREATMENT);
                /* The edge crosses the cell when one of its pieces does. The hyperplane of a piece holds every line
                through its supporting line, and may cut the cell where no line of the cell meets the segment itself (a
                piece hidden behind an occluder already subtracted): the lines from the source and the receiver through
                the piece are then all beyond one facet of the cell, and the piece is set aside as one that does not
                cross it. */
                for (size_t piece = 0; piece < myVisibilitySilhouetteEdge.mPieces.size() && !intersect; piece++)
                {
                    const SilhouetteMeshEdge& myPiece = mySilhouette->getPiece(myVisibilitySilhouetteEdge, piece);
                    const MathVector2i pieceEnds = myPiece.mFace->getEdge(myPiece.mEdgeIndex);
                    const MathVector3d pieceA = convert<MathVector3d>(myPiece.mFace->getVertex(pieceEnds.x));
                    const MathVector3d pieceB = convert<MathVector3d>(myPiece.mFace->getVertex(pieceEnds.y));
                    intersect = MathGeometry::isEdgeInsidePolytope(pieceA, pieceB, aPolytope, VisibilitySolver<P, S>::mQuery->getApproximateNormal(), myPolyhedron, mTolerance)
                        && !VisibilitySolver<P, S>::mQuery->isEdgeUselessForCell(myPiece, aPolytope, myPolyhedron);
                }
            }
            if (intersect)
            {
                size_t myPolyhedronFace = myVisibilitySilhouetteEdge.mHyperPlaneIndex;

                if (myPolyhedronFace == 0)
                {
                    int myOrientation = 1;
                    myPolyhedronFace = VisibilitySolver<P, S>::mQuery->getLineHyperplane(myFirstPiece, myPolyhedron, myOrientation);
                    myVisibilitySilhouetteEdge.mHyperPlaneIndex = myPolyhedronFace;
                    myVisibilitySilhouetteEdge.mHyperPlaneSign = myOrientation;
                    if (VisibilitySolver<P, S>::mQuery->isComputingShadowDiscontinuities())
                    {
                        // every piece is an edge the hyperplane carries
                        for (size_t piece : myVisibilitySilhouetteEdge.mPieces)
                        {
                            const SilhouetteMeshEdge& myPiece = mySilhouette->getMeshEdges()[piece];
                            const MathVector2i pieceEnds = myPiece.mFace->getEdge(myPiece.mEdgeIndex);
                            VisibilitySolver<P, S>::registerOccluderEdge(myPolyhedronFace, convert<MathVector3d>(myPiece.mFace->getVertex(pieceEnds.x)),
                                                                         convert<MathVector3d>(myPiece.mFace->getVertex(pieceEnds.y)), myPiece);
                        }
                    }
                }

                if (VisibilitySolver<P, S>::mDebugger != nullptr)
                {
                    // the edge is known by its hyperplane: the index of the polyhedron facet it splits with
                    VisibilitySolver<P, S>::mDebugger->addRemovedEdge(myPolyhedronFace, face->getVertex(edge.x), face->getVertex(edge.y));
                }

                P myHyperplane = myPolyhedron->get(myPolyhedronFace);

                GeometryPositionType myResult = ON_NEGATIVE_SIDE;

                PluckerPolytope<P>* myPolytopeLeft = new PluckerPolytope<P>();
                PluckerPolytope<P>* myPolytopeRight = new PluckerPolytope<P>();

                /* A cell on one side of the plane of a split of its ancestors (an edge on the same line, of another
                silhouette, cut it there): the split cannot cut it, and its side is known in an exact arithmetic (see
                MathPredicates::getSplitHistorySide). */
                const GeometryPositionType knownSide = MathPredicates::getSplitHistorySide<P, S>(aPolytope, myPolyhedronFace);
                if (knownSide != ON_UNKNOWN_POSITION)
                {
                    VisibilitySolver<P, S>::mQuery->getStatistic()->inc(SPLIT_PLANE_SKIPPED_COUNT);
                    myResult = knownSide;
                }
                else
                {
                    HelperScopedTimer timer(VisibilitySolver<P, S>::mQuery->getStatistic(), POLYTOPE_SPLIT);

#ifdef OUTPUT_DEBUG_FILE
                    V_LOG(debugOutput, "PERFORM THE SPLIT", occlusionTreeNodeSymbol);
#endif
                    myResult = PluckerPolytopeSplitter<P, S>::split(myPolyhedron, myHyperplane, aPolytope, myPolytopeLeft, myPolytopeRight, myPolyhedronFace, mNormalization, mTolerance, VisibilitySolver<P, S>::mQuery->getStatistic());
                    VisibilitySolver<P, S>::mQuery->getStatistic()->countSplit(myResult);

                    if (myResult == ON_BOTH_SIDES && !VisibilitySolver<P, S>::mQuery->getConfiguration().silent && VisibilitySolver<P, S>::mQuery->getStatistic()->hasToDisplaySplitCount())
                    {
                        VisibilitySolver<P, S>::mQuery->getStatistic()->displayCounts();
                        std::cout << std::endl;
                    }
                }
                VisibilitySolver<P, S>::mQuery->onSplitDone(aPolytope, myPolytopeLeft, myPolytopeRight, myPolyhedron, myPolyhedronFace, myResult);

                std::vector <PluckerPolytope<P>*> myPolytopes;
                std::vector <std::string> postFix;
                std::vector<bool> reuseOccluders;
                std::vector<std::vector<size_t>> myChildRays; // ordered cell by cell: the rays each child holds

                if (myResult == ON_BOTH_SIDES)
                {
                    V_ASSERT(myPolytopeLeft && myPolytopeRight);
                    // the two cells join the complex while they are searched (see PluckerPolytopeComplex::releasePolytope)
                    VisibilitySolver<P, S>::mQuery->getComplex()->appendPolytope(myPolytopeLeft);
                    VisibilitySolver<P, S>::mQuery->getComplex()->appendPolytope(myPolytopeRight);
                    VisibilitySolver<P, S>::mQuery->onCellSplit(aPolytope, myPolytopeLeft, myPolytopeRight, myPolyhedron, myPolyhedronFace, a, b);
#ifdef OUTPUT_DEBUG_FILE
                    V_LOG(debugOutput, "SPLIT SUCCESS ->recurse on Left and right childs", occlusionTreeNodeSymbol);
#endif
                    // without a line of the cell (see the invalid ray above), the occluders are collected again on each side
                    auto position = polytopeLines.empty() ? ON_BOUNDARY : MathPredicates::getVertexPlaneRelativePosition(myHyperplane, polytopeLines[0], mTolerance);
                    const bool canReuse = !polytopeLines.empty();

                    // left split
                    reuseOccluders.push_back(canReuse && position != ON_POSITIVE_SIDE);
                    myPolytopes.push_back(myPolytopeLeft);
                    postFix.push_back("L");

                    // right split
                    reuseOccluders.push_back(canReuse && position != ON_NEGATIVE_SIDE);
                    myPolytopes.push_back(myPolytopeRight);
                    postFix.push_back("R");

                    /* The rays of the cell, shared out by the side of the hyperplane they lie on (the left child is its
                    negative side); a ray on the hyperplane goes to both. */
                    myChildRays.resize(2);
                    if (mCellOrder)
                    {
                        for (size_t id : myCellRays)
                        {
                            const GeometryPositionType side = MathPredicates::getVertexPlaneRelativePosition(myHyperplane, mCellRays[id].line, mTolerance);
                            if (side != ON_POSITIVE_SIDE)
                            {
                                myChildRays[0].push_back(id);
                            }
                            if (side != ON_NEGATIVE_SIDE)
                            {
                                myChildRays[1].push_back(id);
                            }
                        }
                    }
                }
                else
                {
#ifdef OUTPUT_DEBUG_FILE
                    V_LOG(debugOutput, "NO SPLIT OCCURS -> next edge on the same polytope", occlusionTreeNodeSymbol);
#endif
                    delete myPolytopeLeft;  myPolytopeLeft = nullptr;
                    delete myPolytopeRight; myPolytopeRight = nullptr;

                    // the cell lies on one side: the edge is processed for it when that side is its negative side
                    if (myVisibilitySilhouetteEdge.getEdgeSide(myResult) == ON_NEGATIVE_SIDE)
                    {
                        mySilhouette->pushEdgeProcessed(mySilhouetteEdgeIndex);
                        myProcessedEdges.push_back(std::make_pair(mySilhouette, mySilhouetteEdgeIndex));
                    }
                    myExaminedEdges.push_back(std::make_pair(mySilhouette, mySilhouetteEdgeIndex));
                    if (VisibilitySolver<P, S>::isTimedOut())
                    {
                        restoreEdges();
                        aGlobalResult = FAILURE;
                        return FAILURE;
                    }
                    // the processed edges count in the occlusion test: it is made again, as the recursive call did
                    {
                        HelperScopedTimer timer(VisibilitySolver<P, S>::mQuery->getStatistic(), OCCLUDER_TREATMENT);
                        if (!myHasFreeLine && VisibilitySolver<P, S>::mQuery->isOccluded(aPolytope, myPolyhedron, myOccluders, polytopeLines))
                        {
                            restoreEdges();
                            VisibilitySolver<P, S>::mQuery->onCellHidden(aPolytope, myPolyhedron);
                            return HIDDEN;
                        }
                    }
                    continue;
                }

                for (size_t i = 0; i < myPolytopes.size(); i++)
                {
                    bool hasBeenAdded = false;

                    /* The edge is processed in the child lying on its negative side: the left child (the negative side of
                    the hyperplane) for an edge with the orientation of its hyperplane, the right one for an edge merged
                    the other way. */
                    const GeometryPositionType myChildSide = myResult == ON_BOTH_SIDES ? (i == 0 ? ON_NEGATIVE_SIDE : ON_POSITIVE_SIDE) : myResult;
                    if (myVisibilitySilhouetteEdge.getEdgeSide(myChildSide) == ON_NEGATIVE_SIDE)
                    {
                        mySilhouette->pushEdgeProcessed(mySilhouetteEdgeIndex);
                        hasBeenAdded = true;
                    }


                    std::stringstream ss;
#ifdef OUTPUT_DEBUG_FILE
                    ss << occlusionTreeNodeSymbol << "|" << face->getFaceIndex() << "-" << myFirstPiece.mEdgeIndex << postFix[i];
#endif
                    VisibilityResult result;

                    if (reuseOccluders[i])
                    {
                        result = resolveInternal(aGlobalResult, myPolytopes[i], ss.str(), myOccluders, polytopeLines, myChildRays[i], aFirstEdge, aDepth + 1, myHasFreeLine);
                    }
                    else
                    {
                        result = resolveInternal(aGlobalResult, myPolytopes[i], ss.str(), std::vector<Silhouette*>(), std::vector<P>(), myChildRays[i], aFirstEdge, aDepth + 1);
                    }
                    if (result == FAILURE)
                    {
                        aGlobalResult = FAILURE;
                        return FAILURE;
                    }
                    if (result == VISIBLE)
                    {
                        aGlobalResult = VISIBLE;
                        if (mDetectApertureOnly) // Early stop - an aperture has been found
                        {
#ifdef OUTPUT_DEBUG_FILE
                            V_LOG(debugOutput, "EARLY STOP - aperture found");
#endif
                            VisibilitySolver<P, S>::mQuery->getComplex()->releasePolytope(myPolytopeLeft);  myPolytopeLeft = nullptr;
                            VisibilitySolver<P, S>::mQuery->getComplex()->releasePolytope(myPolytopeRight); myPolytopeRight = nullptr;

                            return VISIBLE;
                        }
                    }
                    if (hasBeenAdded)
                        mySilhouette->popEdgeProcessed(mySilhouetteEdgeIndex);

                }
                // the search of the two cells is done: they go, unless kept as results
                VisibilitySolver<P, S>::mQuery->getComplex()->releasePolytope(myPolytopeLeft);  myPolytopeLeft = nullptr;
                VisibilitySolver<P, S>::mQuery->getComplex()->releasePolytope(myPolytopeRight); myPolytopeRight = nullptr;

            }
            else
            {
                // the edge does not cross the cell: the next edge is tried on the same cell
                myExaminedEdges.push_back(std::make_pair(mySilhouette, mySilhouetteEdgeIndex));
                if (VisibilitySolver<P, S>::isTimedOut())
                {
                    restoreEdges();
                    aGlobalResult = FAILURE;
                    return FAILURE;
                }
                continue;
            }
            // reactivate the edge: the cell was split, and its children have been searched
            mySilhouette->setEdgeActive(mySilhouetteEdgeIndex, true);
            break;
        }
        restoreEdges();

        // No valid candidate edge has been found in the occluder set: all the set of lines represented by the polytope are blocked by at least one occluder: the recursion can stops.
        // When it is the case for all the sub-polytopes created during the recursive traversal, the two polygons are mutually hidden.

        if (!mDetectApertureOnly)
        {
            if (!hasEdge)
            {
                //No silhouette edge of the occluder set crosses the polytope: check that the polytope really contains an unoccluded
                //line of sight before certifying an aperture. A representative line already validated by the occluder collection is a witness.
                int leafResult = hasRay ? 1 : VisibilitySolver<P, S>::mQuery->validateLeafPolytope(aPolytope, myPolyhedron);
                if (leafResult == 1)
                {
                    //We found a final polytope visible
#ifdef OUTPUT_DEBUG_FILE
                    V_LOG(debugOutput, "visible polytope found: exporting stabbing lines", occlusionTreeNodeSymbol);
#endif
                    VisibilitySolver<P, S>::extractStabbingLines(myPolyhedron, aPolytope,mTolerance);
                    VisibilitySolver<P, S>::mQuery->addVisibleCell(myPolyhedron, aPolytope);
                    aGlobalResult = VISIBLE;
                    if (mDetectApertureOnly) // Early stop - an aperture has been found
                    {
                        return VISIBLE;
                    }
                }
                else
                {
#ifdef OUTPUT_DEBUG_FILE
                    V_LOG(debugOutput, "LEAF REJECTED", occlusionTreeNodeSymbol);
#endif
                    // hidden (its line hits the scene), or undecided (no line of it was a witness)
                    if (leafResult == 0)
                    {
                        VisibilitySolver<P, S>::mQuery->onCellHidden(aPolytope, myPolyhedron);
                    }
                    else
                    {
                        VisibilitySolver<P, S>::mQuery->onCellUndecided(aPolytope, myPolyhedron);
                    }
                }
            }
        }

        if (myPolyhedron->getLinesCount() != myInitiaLineCount)
        {
       //     resize(myInitiaLineCount, myPolyhedron, aPolytope);
        }
        return UNKNOWN;

    }

    template<class P, class S>
    void VisibilityApertureFinder<P, S>::resize(size_t anInitiaLineCount, PluckerPolyhedron<P>* myPolyhedron, PluckerPolytope<P>* aPolytope)
    {
        HelperScopedTimer timer(VisibilitySolver<P, S>::mQuery->getStatistic(), POLYTOPE_SPLIT);

        myPolyhedron->resize(anInitiaLineCount);
        for (auto v : aPolytope->getVertices())
        {
            std::vector<size_t>& facets = myPolyhedron->getFacetsDescription(v);
            for (size_t i = 0; i < facets.size(); i++)
            {
                if (facets[i] >= anInitiaLineCount)
                {
                    facets.resize(i);
                }
            }
        }
    }



}
