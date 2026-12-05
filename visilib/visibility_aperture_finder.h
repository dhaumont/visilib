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
#include "silhouette.h"
#include <fstream>
#include <sstream>
#include <map>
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
        VisibilityResult resolveInternal(VisibilityResult& aGlobalResult, PluckerPolytope<P>* aPolytope, const std::string& occlusionTreeNodeSymbol, const std::vector<Silhouette*>& anOccluders, const std::vector<P>& aPolytopeLines, int depth);
        void resize(size_t myInitiaLineCount, PluckerPolyhedron<P>* myPolyhedron, PluckerPolytope<P>* aPolytope);

        MathPluckerNormalization<P, S> mNormalization;
        bool mDetectApertureOnly;
        S mTolerance;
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

        resolveInternal(myGlobalResult, reinterpret_cast<PluckerPolytope<P>*>(VisibilitySolver<P, S>::mQuery->getComplex()->getRoot()), "*", std::vector<Silhouette*>(), std::vector<P>(), 0);

        return VisibilitySolver<P, S>::conclude(myGlobalResult);
    }

    template<class P, class S>
    VisibilityResult VisibilityApertureFinder<P, S>::resolveInternal(VisibilityResult& aGlobalResult, PluckerPolytope<P>* aPolytope, const std::string& occlusionTreeNodeSymbol, const std::vector<Silhouette*>& anOccluders, const std::vector<P>& aPolytopeLines, int aDepth)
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
            aPolytope->computeEdgesIntersectingQuadric(myPolyhedron, mTolerance, VisibilitySolver<P, S>::mQuery->getStatistic());
        }
        if (!aPolytope->containsRealLines())
        {
#ifdef OUTPUT_DEBUG_FILE
            V_LOG(debugOutput, "RESULT HIDDEN: polytope does not contains real line", occlusionTreeNodeSymbol);
#endif
            return HIDDEN;
        }

        V_ASSERT(aPolytope->isValid(myPolyhedron, mNormalization.isUnitNorm(), mTolerance));

        bool hasRay = false;
        std::vector<Silhouette*> myOccluders = anOccluders;
        std::vector<P> polytopeLines = aPolytopeLines;
        if (myOccluders.empty())
        {
            int result = VisibilitySolver<P, S>::mQuery->collectAllOccluders(aPolytope, myPolyhedron, myOccluders, polytopeLines);
            if (result == -1)
            {
#ifdef OUTPUT_DEBUG_FILE
                V_LOG(debugOutput, "RAY REJECTED (INVALID)", occlusionTreeNodeSymbol);
#endif
                if (!VisibilitySolver<P, S>::mQuery->isComputingShadowDiscontinuities())
                {
                    return HIDDEN;
                }
                /* No line of the cell could be cast, which says nothing of the lines it holds: the shadow
                discontinuities need every visible cell, so the cell is not dropped but split further by the edges
                of all the silhouettes, without the occluders a ray would have narrowed them to. Its leaves are
                certified one by one. */
                myOccluders.clear();
                polytopeLines.clear();
            }
            else if (result == 0)
            {
#ifdef OUTPUT_DEBUG_FILE
                    V_LOG(debugOutput, "RAY: IS VISIBLE", occlusionTreeNodeSymbol);
#endif
                    hasRay = true;
                    aGlobalResult = VISIBLE;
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
            return HIDDEN;
        }

{
        HelperScopedTimer timer(VisibilitySolver<P, S>::mQuery->getStatistic(), OCCLUDER_TREATMENT);
        if (VisibilitySolver<P, S>::mQuery->isOccluded(aPolytope, myPolyhedron, myOccluders, polytopeLines))
        {
#ifdef OUTPUT_DEBUG_FILE
            V_LOG(debugOutput, "COUNT: IS OCCLUDED", occlusionTreeNodeSymbol);
#endif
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
        while ((hasEdge = VisibilitySolver<P, S>::mQuery->findNextEdge(mySilhouetteEdgeIndex, mySilhouette, aPolytope, occlusionTreeNodeSymbol)))
        {
            SilhouetteEdge& myVisibilitySilhouetteEdge = mySilhouette->getEdge(mySilhouetteEdgeIndex);
            SilhouetteMeshFace* face = myVisibilitySilhouetteEdge.mFace;

            V_ASSERT(myVisibilitySilhouetteEdge.mIsActive);
            // deactivate the candidate edge for further recursion
            mySilhouette->setEdgeActive(mySilhouetteEdgeIndex, false);

            MathVector2i edge = face->getEdge(myVisibilitySilhouetteEdge.mEdgeIndex);

            // Create the Plucker representation of the edge and add hyperplane of the edge and add it to the polyhedron

            MathVector3d a = convert<MathVector3d>(face->getVertex(edge.x));
            MathVector3d b = convert<MathVector3d>(face->getVertex(edge.y));

            bool intersect = false;

            {
                HelperScopedTimer timer(VisibilitySolver<P, S>::mQuery->getStatistic(), OCCLUDER_TREATMENT);
                intersect = MathGeometry::isEdgeInsidePolytope(a, b, aPolytope, VisibilitySolver<P, S>::mQuery->getApproximateNormal(), myPolyhedron, mTolerance);
                /* The hyperplane of the edge holds every line through its supporting line, and may cut the cell where
                no line of the cell meets the segment itself (an edge hidden behind an occluder already subtracted): the
                lines from the source and the receiver through the edge are then all beyond one facet of the cell, and
                the edge is set aside as one that does not cross it. */
                if (intersect && VisibilitySolver<P, S>::mQuery->isEdgeUselessForCell(myVisibilitySilhouetteEdge, aPolytope, myPolyhedron))
                {
                    intersect = false;
                }
            }
            if (intersect)
            {
                size_t myPolyhedronFace = myVisibilitySilhouetteEdge.mHyperPlaneIndex;

                if (myPolyhedronFace == 0)
                {
                    P myHyperplane = MathGeometry::createEdgeFromPoints<P>(a, b);
                    myHyperplane = mNormalization.normalizeHyperplane(myHyperplane);
                    int myOrientation = 1;
                    bool hasMerged = false;
                    myPolyhedronFace = myPolyhedron->addHyperplane(myHyperplane, mNormalization.isUnitNorm(), mTolerance, myOrientation, hasMerged);
                    myVisibilitySilhouetteEdge.mHyperPlaneIndex = myPolyhedronFace;
                    myVisibilitySilhouetteEdge.mHyperPlaneSign = myOrientation;
                    if (hasMerged)
                    {
                        VisibilitySolver<P, S>::mQuery->getStatistic()->inc(HYPERPLANE_MERGED_COUNT);
                    }
                    else
                    {
                        const MathIntegerGrid& myGrid = VisibilitySolver<P, S>::mQuery->getGrid();
                        if (myGrid.isOnGrid(a) && myGrid.isOnGrid(b))
                        {
                            myPolyhedron->setInputLine(myPolyhedronFace, myGrid.toInteger(a), myGrid.toInteger(b));
                        }
                        // the symbolic perturbation of the new hyperplane (Simulation of Simplicity, exact arithmetic)
                        if constexpr (MathSoSSupported<P, S>::value)
                        {
                            if (myPolyhedron->isSymbolic())
                            {
                                myPolyhedron->setPerturbation(myPolyhedronFace, MathSoS<P, S>::perturbationOf(myPolyhedronFace));
                            }
                        }
                    }
                    if (VisibilitySolver<P, S>::mQuery->isComputingShadowDiscontinuities())
                    {
                        VisibilitySolver<P, S>::mQuery->registerOccluderEdge(myPolyhedronFace, a, b, VisibilitySolver<P, S>::isFlatEdge(face, myVisibilitySilhouetteEdge.mEdgeIndex));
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

                {
                    HelperScopedTimer timer(VisibilitySolver<P, S>::mQuery->getStatistic(), POLYTOPE_SPLIT);
                    VisibilitySolver<P, S>::mQuery->getStatistic()->inc(POLYTOPE_SPLIT_COUNT);

#ifdef OUTPUT_DEBUG_FILE
                    V_LOG(debugOutput, "PERFORM THE SPLIT", occlusionTreeNodeSymbol);
#endif
                    myResult = PluckerPolytopeSplitter<P, S>::split(myPolyhedron, myHyperplane, aPolytope, myPolytopeLeft, myPolytopeRight, myPolyhedronFace, mNormalization, mTolerance, VisibilitySolver<P, S>::mQuery->getStatistic());

                    if (VisibilitySolver<P, S>::mQuery->getStatistic()->hasToDisplaySplitCount())
                    {
                        VisibilitySolver<P, S>::mQuery->getStatistic()->displayCounts();
                        std::cout << std::endl;
                    }
                }

                std::vector <PluckerPolytope<P>*> myPolytopes;
                std::vector <std::string> postFix;
                std::vector<bool> reuseOccluders;

                if (myResult == ON_BOTH_SIDES)
                {
                    V_ASSERT(myPolytopeLeft && myPolytopeRight);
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
                        if (VisibilitySolver<P, S>::mQuery->isOccluded(aPolytope, myPolyhedron, myOccluders, polytopeLines))
                        {
                            restoreEdges();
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
                    ss << occlusionTreeNodeSymbol << "|" << face->getFaceIndex() << "-" << myVisibilitySilhouetteEdge.mEdgeIndex << postFix[i];
#endif
                    VisibilityResult result;

                    if (reuseOccluders[i])
                    {
                        result = resolveInternal(aGlobalResult, myPolytopes[i], ss.str(), myOccluders, polytopeLines, aDepth + 1);
                    }
                    else
                    {
                        result = resolveInternal(aGlobalResult, myPolytopes[i], ss.str(), std::vector<Silhouette*>(), std::vector<P>(), aDepth + 1);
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
                            delete myPolytopeLeft;  myPolytopeLeft = nullptr;
                            delete myPolytopeRight; myPolytopeRight = nullptr;

                            return VISIBLE;
                        }
                    }
                    if (hasBeenAdded)
                        mySilhouette->popEdgeProcessed(mySilhouetteEdgeIndex);

                }
                delete myPolytopeLeft;  myPolytopeLeft = nullptr;
                delete myPolytopeRight; myPolytopeRight = nullptr;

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
