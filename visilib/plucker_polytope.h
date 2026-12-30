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
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <map>
#include <type_traits>
#include <set>
#include <string>
#include <unordered_set>
#include "visibility_cell_status.h"
#include "math_plucker_6.h"
#include "math_geometry.h"
#include "math_combinatorial.h"
#include "geometry_position_type.h"
#include "plucker_polyhedron.h"
#include "visibility_event.h"

namespace visilib
{
    template<class P> struct RepresentativeLine;

    template<class P>
    class PluckerPolyhedron;

    class Silhouette;

    /** @brief Store a polytope in Plucker space.

    Only the skeleton (vertices and edges) of the polytope is encoded .*/

    template<class P>
    class PluckerPolytope
    {
    public:
        PluckerPolytope<P>();

        ~PluckerPolytope<P>();

        /** @brief Return an extremal stabbing line ESL of the polytope.

        The ESL lies at the intersection of the edges of the polytope with the Plucker quadric
        @param i: index of the ESL
        @return: the ESL equation
        */
        inline const P getExtremalStabbingLine(size_t i)
        {
            return mExtremalStabbingLines[i];
        }


        /** @brief Return the number of extremal stabbing lines */
        inline size_t getExtremalStabbingLinesCount() const
        {
            return mExtremalStabbingLines.size();
        }


        /** @brief Return the number of edges of the polytope */

        inline size_t getEdgeCount() const
        {
            return mEdges.size();
        }

        /** @brief Return the edges of the polytope, wich are hyperlines joining two vertices
        @return: a set containing all the edges <i,j> joining the vertices i and j
        */
        inline const std::set<std::pair<size_t, size_t>>& getEdges() const
        {
            return mEdges;
        }


        /** @brief Return the number of vertices of the polytope */
        inline const std::unordered_set<size_t>& getVertices() const
        {
            return mVertices;
        }

        /** @brief Return the subset of edges of the polytope that have an intersection with the Plucker Quadric (ie reprsents real line)
       @return: a set containing all the edges <i,j> joining the vertices i and j with an intersection with the Plucker Quadric;
       when no edge has one, the other segments between two vertices that do (their real lines are in the cell, not extremal)
       */

        inline const std::set<std::pair<size_t, size_t>>& getEdgesIntersectingQuadric()
        {
            return mEdgesIntersectingQuadric;
        }

        /** @brief Add an edge to the polytope
        @param aVertex0: the first vertex of the edge
        @param aVertex1: the second vertex of the edge
        @param aPolyhedron: the polyhedron that contains the vertices equation
        */
        void addEdge(size_t aVertex0, size_t aVertex1, PluckerPolyhedron<P>* aPolyhedron);


        /** @brief Test if the polytope is valid (fast check)

        A polytope is containsRealLines if it has edges and if at least one edge, or one segment between
        two vertices, crosses the Plucker Quadric (see computeEdgesIntersectingQuadric)
        */
        inline bool containsRealLines() const;

        /** @brief Test if the polytope is degenerated (the length of all edges are below the given tolerance).

        @param polyhedron: the polyhedron containing all the vertices definition
        @param S: the tolerance against which the length of the edges is tested
        */

        template<class S> bool hasSomeEdgesCollapsed(PluckerPolyhedron<P>* polyhedron, S Tolerance);

        /** @brief Remove the collasped edge (the length of all edges are below the given tolerance).

        @param polyhedron: the polyhedron containing all the vertices definition
        @param S: the tolerance against which the length of the edges is tested
        @return true when vertices were merged: the edges crossing the quadric and the extremal stabbing lines have to be
        computed again
        */

        template<class S> bool removeCollapsedEdges(PluckerPolyhedron<P>* polyhedron, S Tolerance, HelperStatisticCollector* aStatistic = nullptr);

        /** @brief removeCollapsedEdges, when the description of a vertex has changed since it last ran on this polytope.

        A split leaves no collapsed edge in the cells it makes, but the cells share their vertices: the split of another
        cell may add to two of them hyperplanes that prove them one point. So a solver calls this on each cell it comes
        back to.*/
        template<class S> bool updateCollapsedEdges(PluckerPolyhedron<P>* aPolyhedron, S aTolerance, HelperStatisticCollector* aStatistic = nullptr);


        /** @brief Compute the extremal stabbing lines of the polytope.

        They are where the edges cross the quadric: roots of quadratics, square roots that have no exact value in an
        exact arithmetic. They are approximate there, and only output (the stabbing lines) or candidates (made real before
        they are checked, see MathGeometry::toRealLine): never a decision of the CSG.*/
        template<class S> void computeExtremalStabbingLines(PluckerPolyhedron<P>* polyhedron, S Tolerance);


        /** @brief Compute the list of edges intersecting the Plucker quadric, or of the segments between two vertices when no
        edge does (see getEdgesIntersectingQuadric)*/
        template<class S> void computeEdgesIntersectingQuadric(PluckerPolyhedron<P>* aPolyhedron, S Tolerance, HelperStatisticCollector* aStatistic = nullptr);


        /** @brief The extremal stabbing lines that are lines of the query, in 3D: each one as its segment from the first
        query polygon to the second.

        Not every intersection of an edge with the quadric is one: a line lying in the plane of a polygon meets the lines
        of all its edges, and a line may cross a plane outside the polygon. Those are left out: they are no line from the
        source to the receiver (the ESL ending a shadow discontinuity surface is one). The ESL kept in the polytope are
        not filtered: they are the vertices of the cell on the quadric, on which the witnesses are built.
        @param aStabbingLines: the segments, replaced
        @param aPolygon0: the first query polygon (the source, or the light)
        @param aPolygon1: the second query polygon (the receiver)
      */
        void getExtremalStabbingLinesBackTo3D(std::vector<std::pair<MathVector3d, MathVector3d> >& aStabbingLines, const GeometryConvexPolygon& aPolygon0, const GeometryConvexPolygon& aPolygon1);


        /** @brief Add an extremal stabbing line to the polytope.

        The ESL lies at the intersection of the edges of the polytope with the Plucker quadric
        */
        void addExtremalStabbingLine(const P& aStabbingLine)
        {
            mExtremalStabbingLines.push_back(aStabbingLine);
        }

        /** @brief Whether the traces of the shadow discontinuities of the polytope, a visible cell, have been computed
        (see setShadowTraces): they are computed once per polytope, like its extremal stabbing lines.*/
        bool hasShadowTraces() const
        {
            return mHasShadowTraces;
        }

        /** @brief Store the traces of the shadow discontinuities the polytope holds, for their visualisation.*/
        void setShadowTraces(std::vector<ShadowDiscontinuityTrace>&& someTraces)
        {
            mShadowTraces = std::move(someTraces);
            mHasShadowTraces = true;
        }

        /** @brief The traces of the shadow discontinuities the polytope holds (see setShadowTraces).*/
        const std::vector<ShadowDiscontinuityTrace>& getShadowTraces() const
        {
            return mShadowTraces;
        }


        /** @brief Output in the console the properties of the polytope.*/
        void outputProperties(std::ostream& out, PluckerPolyhedron<P>* polyhedron = nullptr);


        /** @brief Returns the list of all the faces (ie the equation of the hyperplane) defining the polytope.

        The hypeplanes are stored in a polyhedon , and their facets is represented as an index list inside the polyhedron
        */
        void getFacets(std::set<size_t>& facets, PluckerPolyhedron<P>* polyhedron);

        /** @brief  One facet of the polytope, in double precision, with the side the polytope lies on

        The plane is divided by its norm, so that the value it takes on a point of unit norm is a distance.*/
        struct CellFacet
        {
            MathVector3d direction;   /**< @brief The direction part of the plane*/
            MathVector3d location;    /**< @brief The location part of the plane*/
            double sign;              /**< @brief 1 when the cell lies where the plane is negative, -1 where it is positive, 0 when the whole cell lies in the plane*/
            size_t index;             /**< @brief The index of the plane in the polyhedron*/
        };

        /** @brief The facet of the plane anIndex of the polyhedron (aPlane), with the side aSign of the cell: the plane
        divided by its norm (see CellFacet). False when the plane has no norm. A facet is rebuilt from its index and its
        sign exactly as getCellFacets made it: the planes of the polyhedron never change once added.*/
        static bool makeCellFacet(const P& aPlane, size_t anIndex, double aSign, CellFacet& aFacet)
        {
            /* The plane read in its own coordinates: the conversion to MathPlucker6d
            carried the same parts through, and its scalar product with itself is the
            six dimensional norm they make, whichever space holds them. */
            const MathVector3d planeDirection = convert<MathVector3d>(aPlane.getDirection());
            const MathVector3d planeLocation = convert<MathVector3d>(aPlane.getLocation());
            const double norm = MathArithmetic<double>::getSqrt(planeDirection.dot(planeDirection) + planeLocation.dot(planeLocation));
            if (!(norm > 0.0))
            {
                return false;
            }
            aFacet.index = anIndex;
            aFacet.sign = aSign;
            aFacet.direction = MathVector3d(planeDirection.x / norm, planeDirection.y / norm, planeDirection.z / norm);
            aFacet.location = MathVector3d(planeLocation.x / norm, planeLocation.y / norm, planeLocation.z / norm);
            return true;
        }

        /** @brief  Collect the facets of the polytope, that is the planes tight on one of its vertices

        Every facet of the convex hull of the vertices carries one of these planes, so they describe the cell
        completely. A plane the whole cell lies in comes back with a sign of nought, an equality a line of the cell
        has to lie in as well, and is what the flat flag tells of: behind such a plane there is no interior to reach.*/
        template<class S> size_t getCellFacets(PluckerPolyhedron<P>* polyhedron, const S & tolerance, std::vector<CellFacet>& facets, bool& flat);

        /** @brief  Collect, among the planes of someCandidates, those the polytope lies on one side of (or in), with that side

        The planes tight on a vertex are not all the planes the cell lies behind: a plane that cut an ancestor of the cell,
        or an edge of a source, can leave every vertex strictly on one side, and the hyperplanes the cell records are only a
        part of the facets of the convex hull of its vertices in the six dimensional space. Their intersection holds lines
        the hull does not; any plane the cell lies behind is a valid bound of the hull, and adding them gives back the real
        lines of the cell. The planes with vertices on both sides are left out.*/
        template<class S, class I> size_t getCellFacets(PluckerPolyhedron<P>* polyhedron, const S & tolerance, const I& someCandidates, std::vector<CellFacet>& facets, bool& flat);

        /** @brief The hyperplanes the ancestors of the cell were split with, the oldest first (see PluckerPolytopeSplitter).
        With the facets of the initial cell, they are every hyperplane bounding it, which its vertices alone do not tell
        (see getCellFacets): the measure of its lines reads them (see VisibilityLineMeasure).*/
        const std::vector<size_t>& getSplitPlanes() const
        {
            return mSplitPlanes;
        }

        /** @brief The side of each split plane the cell lies on, in the order of getSplitPlanes.*/
        const std::vector<GeometryPositionType>& getSplitSides() const
        {
            return mSplitSides;
        }

        /** @brief What the lattice check last found on the cell (see PluckerPolytopeLatticeChecker): 0 not checked, 1
        consistent, 2 inconsistent.*/
        int getLatticeState() const
        {
            return mLatticeState;
        }

        void setLatticeState(int aState)
        {
            mLatticeState = int8_t(aState);
        }

        /** @brief The split planes of a cell made by splitting aParent with the hyperplane aPlane, the cell lying on the
        side aSide of it (ON_NEGATIVE_SIDE or ON_POSITIVE_SIDE).*/
        void inheritSplitPlanes(const PluckerPolytope<P>* aParent, size_t aPlane, GeometryPositionType aSide)
        {
            mSplitPlanes = aParent->mSplitPlanes;
            mSplitPlanes.push_back(aPlane);
            mSplitSides = aParent->mSplitSides;
            mSplitSides.push_back(aSide);
        }

        /** @brief The side of the hyperplane aPlane the cell lies on when an ancestor was split with it (ON_NEGATIVE_SIDE or
        ON_POSITIVE_SIDE), else ON_UNKNOWN_POSITION. A cell made by a split lies on one side of its plane, and so do the
        cells split from it, whether or not the plane is still one of their facets: a split with that plane cannot cut
        it, and gives that side (a cell made without the history of its splits finds no plane).*/
        GeometryPositionType getSplitPlaneSide(size_t aPlane) const
        {
            for (size_t i = 0; i < mSplitPlanes.size(); i++)
            {
                if (mSplitPlanes[i] == aPlane)
                {
                    return mSplitSides[i];
                }
            }
            return ON_UNKNOWN_POSITION;
        }

        /** @brief The node of the cell in the split tree of the query (see VisibilitySplitTree), -1 when none.*/
        int getHistoryNode() const
        {
            return mHistoryNode;
        }

        void setHistoryNode(int aNode)
        {
            mHistoryNode = aNode;
        }

        /** @brief What the query concluded on the cell (UNSET, VISIBLE or UNDECIDED): UNSET while it searches it (it goes when the search is done with
        it), VISIBLE or UNDECIDED for a cell kept in the result (see PluckerPolytopeComplex::keepCell).*/
        VisibilityCellStatus getCellStatus() const
        {
            return mCellStatus;
        }

        void setCellStatus(VisibilityCellStatus aStatus)
        {
            mCellStatus = aStatus;
        }

        /** @brief The slot of the cell in the complex holding it (see PluckerPolytopeComplex), -1 when none.*/
        int getComplexIndex() const
        {
            return mComplexIndex;
        }

        void setComplexIndex(int anIndex)
        {
            mComplexIndex = anIndex;
        }

        /** @brief A facet as it is kept: the index of its plane in the polyhedron and the side of the cell (see
        makeCellFacet, which rebuilds it).*/
        struct KeptFacet
        {
            uint32_t index;
            int8_t sign;
        };

        /** @brief The facets the cell was measured with when it got its verdict (see VisibilityCellComplex_::keepMeasuredFacets),
        null when none were kept. The incidences of the polyhedron keep changing after it (new hyperplanes, merged ones):
        read later, the same cell could take facets it was never bounded by in the search. Only the planes and the sides
        are kept: the planes themselves are those of the polyhedron.*/
        const std::vector<KeptFacet>* getKeptFacets() const
        {
            return mHasKeptFacets ? &mKeptFacets : nullptr;
        }

        void setKeptFacets(const std::vector<CellFacet>& someFacets)
        {
            mKeptFacets.clear();
            mKeptFacets.reserve(someFacets.size());
            for (const CellFacet& facet : someFacets)
            {
                mKeptFacets.push_back(KeptFacet{ uint32_t(facet.index), int8_t(facet.sign) });
            }
            mHasKeptFacets = true;
        }

        /** @brief Add a silhouette to the polyptope */
        void addSilhouette(Silhouette* silhouette)
        {
            if (mSilhouettes.find(silhouette) == mSilhouettes.end())
            {
                mSilhouettes.insert(silhouette);
            }
        }

        /** @brief The representative line found for the polytope (see MathGeometry::representativeLine), zero while none
        is known for its current skeleton.*/
        P getRepresentativeLine() const
        {
            return mCachedRepresentative ? mCachedRepresentative->line : P::Zero();
        }

        /** @brief How far the representative line stands from the nearest facet of the polytope, in its own arithmetic,
        -1 while none is known.

        A representative line is what the search casts when it wants to know about a cell, and the margin is what says
        how much room the cast has: a line of no margin was accepted as good as by luck, and is the one to look at when
        the cast and the cell disagree. */
        double getRepresentativeLineMargin() const
        {
            return mCachedRepresentative ? mCachedRepresentative->margin : -1.0;
        }

        /** @brief Test if the polytope is valid (complete check)

        The test performs a complete validation of the validity of the polytope
        */
        template<class S> bool isValid(PluckerPolyhedron<P>* polyhedron, bool normalization, S tolerance);

        /** @brief Whether checkValidity tests the cells: the environment variable VISILIB_CHECK_POLYTOPES is set, to
        something else than 0. Off by default, in release as in debug. The variable is read once, at the first cell.*/
        static bool isValidityCheckEnabled();

        /** @brief When isValidityCheckEnabled, test the polytope with isValid, and stop the program on an invalid one, its
        errors written on the error output. Not an assertion: it runs in release too.*/
        template<class S> void checkValidity(PluckerPolyhedron<P>* aPolyhedron, bool aNormalization, S aTolerance);

        /** @brief The representative line found for the polytope in the polyhedron (see MathGeometry::representativeLine),
        while the polytope and the facet descriptions of the polyhedron have not changed since: write it to aLine and
        return true. It is the one representative line the polytope keeps (see getRepresentativeLine).

        A cell is asked for its line several times (its occluders are collected, then it is validated as a leaf), and
        the facets and the line are the costly part of each: they are kept rather than computed again.*/
        bool getCachedRepresentativeLine(const PluckerPolyhedron<P>* polyhedron, bool optimised, RepresentativeLine<P>& aLine) const
        {
            if (!mCachedRepresentative || mCachedRepresentativePolyhedron != polyhedron || mCachedRepresentativeOptimised != optimised
                || mCachedRepresentativeVersion != polyhedron->getDescriptionVersion())
            {
                return false;
            }
            aLine = *mCachedRepresentative;
            return true;
        }

        /** @brief Keep the representative line found for the polytope (see getCachedRepresentativeLine).*/
        void setCachedRepresentativeLine(const PluckerPolyhedron<P>* polyhedron, bool optimised, const RepresentativeLine<P>& aLine)
        {
            mCachedRepresentative = std::make_shared<RepresentativeLine<P>>(aLine);
            mCachedRepresentativePolyhedron = polyhedron;
            mCachedRepresentativeOptimised = optimised;
            mCachedRepresentativeVersion = polyhedron->getDescriptionVersion();
        }

        /** @brief The search is done with the cell, kept as a result (see PluckerPolytopeComplex::finish): what only the
        search read goes (the cached facets and representative line, the silhouettes, the edges processed, the traces of
        the live view). The skeleton, the split planes, the history node and the kept facets stay.*/
        void releaseSearchData()
        {
            invalidateCaches();
            std::vector<CellFacet>().swap(mCachedFacets);
            std::unordered_set<Silhouette*>().swap(mSilhouettes);
            std::set<std::pair<size_t, size_t>>().swap(mEdgesProcessed);
            std::vector<ShadowDiscontinuityTrace>().swap(mShadowTraces);
        }

    private:
        /** @brief Forget what was derived from the skeleton: it has changed.*/
        void invalidateCaches()
        {
            mHasCachedFacets = false;
            mCachedRepresentative.reset();
        }

        std::vector<CellFacet> mCachedFacets;                            /** < @brief The facets of the cell (see getCellFacets), while valid*/
        bool mCachedFlat = false;
        bool mHasCachedFacets = false;
        const void* mCachedFacetsPolyhedron = nullptr;
        unsigned long long mCachedFacetsVersion = 0;
        unsigned long long mCollapseVersion = 0;                         /** < @brief The version of the descriptions when removeCollapsedEdges last ran (see updateCollapsedEdges)*/
        bool mHasCollapseVersion = false;                                /** < @brief Whether removeCollapsedEdges has run*/
        std::shared_ptr<RepresentativeLine<P>> mCachedRepresentative;    /** < @brief The representative line (see getCachedRepresentativeLine)*/
        const void* mCachedRepresentativePolyhedron = nullptr;
        bool mCachedRepresentativeOptimised = false;
        unsigned long long mCachedRepresentativeVersion = 0;

        int mHistoryNode = -1;                                           /** < @brief The node of the cell in the split tree (see getHistoryNode)*/
        VisibilityCellStatus mCellStatus = VisibilityCellStatus::UNSET;                              /** < @brief See getCellStatus*/
        int8_t mLatticeState = 0;                                        /** < @brief See getLatticeState*/
        int mComplexIndex = -1;                                          /** < @brief See getComplexIndex*/
        std::vector<KeptFacet> mKeptFacets;                              /** < @brief See getKeptFacets*/
        bool mHasKeptFacets = false;                                     /** < @brief See getKeptFacets*/
        std::vector<size_t> mSplitPlanes;                                /** < @brief The hyperplanes of the splits of the ancestors (see getSplitPlanes)*/
        std::vector<GeometryPositionType> mSplitSides;                   /** < @brief The side of each of them the cell lies on (see getSplitPlaneSide)*/
        /** @brief Whether two vertices strictly on one side of the quadric have a product of the sign of that side: the
        segment between them does not cross it. False when it is not known without the full test (isSegmentCrossingQuadric).*/
        static bool isProductOnSideOfEnds(size_t aVertex0, size_t aVertex1, PluckerPolyhedron<P>* aPolyhedron);

        /** @brief Whether the segment between two vertices crosses the Plucker quadric*/
        template<class S> static bool isSegmentCrossingQuadric(const std::pair<size_t, size_t>& aSegment, PluckerPolyhedron<P>* aPolyhedron, S aTolerance, HelperStatisticCollector* aStatistic);

        std::set<std::pair<size_t, size_t> > mEdges;                      /** < @brief The edges of the polytope, each edge is defined by the indices of the two vertices supporting it*/
        std::set<std::pair<size_t, size_t> > mEdgesProcessed;
        std::vector<P> mExtremalStabbingLines;                           /** < @brief The ESL of the polytope, at the intersection of an edge and the Plucker Quadric*/
        std::vector<ShadowDiscontinuityTrace> mShadowTraces;             /** < @brief The traces of the shadow discontinuities of the cell (see setShadowTraces)*/
        bool mHasShadowTraces = false;
        std::set<std::pair<size_t, size_t> > mEdgesIntersectingQuadric;   /** < @brief The edges containing an intersection with the Plucker Quadric.*/
        std::unordered_set<Silhouette*> mSilhouettes;          /** < @brief The set of silhouettes associated to the polytope*/
        std::unordered_set<size_t> mVertices;                            /** < @brief The indices of the vertices of the polytope*/
        double mRadius;
    };

    template<class P>
    PluckerPolytope<P>::PluckerPolytope()
        :    mRadius(0)
    {
    }

    template<class P>
    PluckerPolytope<P>::~PluckerPolytope()
    {
    }

    template<class P>
    void PluckerPolytope<P>::addEdge(size_t aVertex0, size_t aVertex1, PluckerPolyhedron<P>* aPolyhedron)
    {
        invalidateCaches();
        size_t min = aVertex0;
        size_t max = aVertex1;
        if (aVertex0 > aVertex1)
        {
            min = aVertex1;
            max = aVertex0;
        }
        V_ASSERT(aVertex0 != aVertex1);
        V_ASSERT(MathCombinatorial::haveAtLeastNCommonFacets(aPolyhedron->getFacetsDescription(aVertex0), aPolyhedron->getFacetsDescription(aVertex1), aPolyhedron->getCommonFacetsForEdge()));
        if (mEdges.find(std::pair<size_t, size_t>(min, max)) == mEdges.end())
        {
            mEdges.insert(std::pair<size_t, size_t>(min, max));
        }

        if (mVertices.find(aVertex0) == mVertices.end())
        {
            mVertices.insert(aVertex0);
        }
        if (mVertices.find(aVertex1) == mVertices.end())
        {
            mVertices.insert(aVertex1);
        }
    }

    template<class P>
    void PluckerPolytope<P>::getExtremalStabbingLinesBackTo3D(std::vector<std::pair<MathVector3d, MathVector3d>>& aStabbingLines, const GeometryConvexPolygon& aPolygon0, const GeometryConvexPolygon& aPolygon1)
    {
        aStabbingLines.clear();
        auto size = [](const GeometryConvexPolygon& aPolygon)
        {
            double extent = 0.0;
            for (size_t i = 0; i < aPolygon.getVertexCount(); i++)
            {
                for (size_t j = i + 1; j < aPolygon.getVertexCount(); j++)
                {
                    extent = std::max(extent, (aPolygon.getVertex(i) - aPolygon.getVertex(j)).getNorm());
                }
            }
            return extent;
        };
        const double tolerance = 1e-6 * (1.0 + std::max(size(aPolygon0), size(aPolygon1)));
        for (size_t i = 0; i < mExtremalStabbingLines.size(); i++)
        {
            const P& line = mExtremalStabbingLines[i];
            MathVector3d direction = convert<MathVector3d>(line.getDirection());
            if (!(direction.normalize() > 0.0))
            {
                continue; // a line at infinity
            }
            const MathVector3d anchor = MathGeometry::getAnchorPoint(line);
            std::pair<MathVector3d, MathVector3d> segment;
            // a line in the plane of a polygon, or parallel to it, does not cross it
            if (!MathGeometry::getPlaneIntersection(aPolygon0.getPlane(), anchor, direction, segment.first, 1e-9)
                || !MathGeometry::getPlaneIntersection(aPolygon1.getPlane(), anchor, direction, segment.second, 1e-9))
            {
                continue;
            }
            if (MathGeometry::isPointInsidePolygon(aPolygon0, segment.first, tolerance) && MathGeometry::isPointInsidePolygon(aPolygon1, segment.second, tolerance))
            {
                aStabbingLines.push_back(segment);
            }
        }
    }

    template<class P>
    void PluckerPolytope<P>::outputProperties(std::ostream& o, PluckerPolyhedron<P>* polyhedron)
    {
        o << "Polytope ESL: " << mExtremalStabbingLines.size() << std::endl;
        o << "Polytope Edges: " << mEdges.size() << std::endl;
        o << "Polytope Vertices: " << mVertices.size() << std::endl;
        o << "Polytope representative line margin: " << getRepresentativeLineMargin() << std::endl;

        if (polyhedron != nullptr)
        {
            o << "Polyhedron Lines:" << polyhedron->getLinesCount() << std::endl;
            std::set<size_t> myFacets;
            getFacets(myFacets, polyhedron);

            o << "Facets: {";

            for (auto i = myFacets.begin(); i != myFacets.end(); i++)
            {
                o << *i << ", ";
    }
            o << "}" << std::endl;

            o << "Polytope vertices facets: " << std::endl;
            for (auto iter = mVertices.begin(); iter != mVertices.end(); iter++)
            {
                const std::vector<size_t>& facets = polyhedron->getFacetsDescription(*iter);
                o << " v[" << *iter << "] : facets{";
                for (size_t i = 0; i < facets.size(); i++)
                {
                    o << facets[i] << ", ";
                }
                o << "}";

                o << polyhedron->get(*iter);
                o << std::endl;
            }

        }
            o << "Polytope edges facets: " << std::endl;

            int line = 0;
            for (auto iter = mEdges.begin(); iter != mEdges.end(); iter++)
            {
                o << " e[" << iter->first << "," << iter->second << "]";
            }
            o << std::endl;

        }
    template<class P> template<class S>
    bool PluckerPolytope<P>::removeCollapsedEdges(PluckerPolyhedron<P>* polyhedron, S tolerance, HelperStatisticCollector* aStatistic)
    {
        /* An edge collapses when its two ends are one point:
        - within the tolerance of each other, or, with the symbolic perturbation, equal in every term of epsilon (an
          edge epsilon long joins two different points of the perturbed scene, and merging them would change the
          combinatorics the perturbation keeps consistent);
        - or, in double or float and in the space of all lines, on common hyperplanes that fix a point (see
          PluckerPolyhedron::fixesPoint): a degenerate point met by many occluder edges is carried by several vertices a
          few tolerances apart, left by the splits of the hyperplanes through it. Such a pair is merged only when the
          point all the hyperplanes of both fix lies on each of them within the tolerance, and the merged vertex is moved
          there; a multiprecision point is not rewritten from a double, and keeps its copies.
        The ends of the collapsed edges are merged (the lowest index stands for its group, and lies on every hyperplane
        of the group), and the other edges are carried to the merged vertices, the ones joining a group to itself left
        out. */
        mCollapseVersion = polyhedron->getDescriptionVersion();
        mHasCollapseVersion = true;

        bool symbolic = false;
        if constexpr (MathSoSSupported<P, S>::value)
        {
            symbolic = polyhedron->isSymbolic();
        }
        constexpr bool canMove = !MathPluckerCellTraits<P>::cAllLinesReal && std::is_floating_point<S>::value;

        std::map<size_t, size_t> parent;
        auto find = [&](size_t v)
        {
            auto it = parent.find(v);
            while (it != parent.end() && it->second != v)
            {
                v = it->second;
                it = parent.find(v);
            }
            return v;
        };

        // the edges whose ends are one point: true when known by the distance, false when by the hyperplanes
        std::vector<std::pair<std::pair<size_t, size_t>, bool>> collapsedEdges;
        for (const auto& edge : mEdges)
        {
            const size_t i1 = edge.first;
            const size_t i2 = edge.second;
            bool collapsed = false;
            if constexpr (MathSoSSupported<P, S>::value)
            {
                if (symbolic)
                {
                    collapsed = polyhedron->template areSymbolicPointsEqual<S>(i1, i2);
                }
            }
            if (!symbolic)
            {
                collapsed = MathPredicates::isEdgeCollapsed(polyhedron->get(i1), polyhedron->get(i2), tolerance);
                if (collapsed)
                {
                    collapsedEdges.push_back(std::make_pair(edge, true));
                    continue;
                }
                if constexpr (canMove)
                {
                    std::vector<size_t> common;
                    MathCombinatorial::getCommonFacets(polyhedron->getFacetsDescription(i1), polyhedron->getFacetsDescription(i2), common);
                    if (common.size() >= 5 && polyhedron->fixesPoint(common, i1, i2))
                    {
                        collapsedEdges.push_back(std::make_pair(edge, false));
                    }
                }
                continue;
            }
            if (collapsed)
            {
                collapsedEdges.push_back(std::make_pair(edge, true));
            }
        }

        /* The two ends of an edge can come to lie on the same hyperplanes, which fix a point, when the rounding keeps them
        apart: the edge joins two copies of that point. When they cannot be merged, the edge is left out. */
        std::set<std::pair<size_t, size_t>> dropped;
        auto dropSameFacets = [&](const std::pair<size_t, size_t>& anEdge)
        {
            if (polyhedron->getFacetsDescription(anEdge.first) == polyhedron->getFacetsDescription(anEdge.second))
            {
                dropped.insert(anEdge);
            }
        };

        bool merged = false;
        for (const auto& entry : collapsedEdges)
        {
            const size_t a = find(entry.first.first);
            const size_t b = find(entry.first.second);
            if (a == b)
            {
                continue;
            }
            const size_t keep = std::min(a, b);
            const size_t drop = std::max(a, b);

            std::vector<size_t> myFacets;
            MathCombinatorial::initFacets(polyhedron->getFacetsDescription(keep), polyhedron->getFacetsDescription(drop), myFacets);

            if constexpr (canMove)
            {
                if (!entry.second)
                {
                    /* by the hyperplanes: the point they all fix, scaled to the kept vertex (the closest point of its line
                    through the origin), must lie on each of them; a vertex of the input grid is exact, and is kept */
                    MathPlucker6d x;
                    if (!polyhedron->getCommonPoint(myFacets, x))
                    {
                        dropSameFacets(entry.first);
                        continue;
                    }
                    const MathPlucker6d current = convert<MathPlucker6d>(polyhedron->get(keep));
                    const double length = x.getDirection().dot(x.getDirection()) + x.getLocation().dot(x.getLocation());
                    const double scale = (current.getDirection().dot(x.getDirection()) + current.getLocation().dot(x.getLocation())) / length;
                    if (!(std::fabs(scale) > 0.0))
                    {
                        dropSameFacets(entry.first);
                        continue;
                    }
                    const MathVector3d d = x.getDirection() * scale;
                    const MathVector3d m = x.getLocation() * scale;
                    const P moved(S(d.x), S(d.y), S(d.z), S(m.x), S(m.y), S(m.z));
                    bool onAll = true;
                    for (size_t f : myFacets)
                    {
                        if (MathPredicates::getVertexPlaneRelativePosition(polyhedron->get(f), moved, tolerance) != ON_BOUNDARY)
                        {
                            onAll = false;
                            break;
                        }
                    }
                    if (!onAll)
                    {
                        dropSameFacets(entry.first);
                        continue;
                    }
                    MathIntegerPoint g0, g1;
                    if (!polyhedron->getInputLine(keep, g0, g1))
                    {
                        polyhedron->movePoint(keep, moved, MathPredicates::getQuadricRelativePosition(moved, tolerance));
                    }
                }
            }

            if constexpr (canMove)
            {
                if (entry.second && !symbolic)
                {
                    /* by the distance: the kept vertex takes the hyperplanes of the other, which it can be more than a
                    tolerance off. The other vertex, or their middle, may lie on all of them. When neither does
                    (seen once in 430000 splits), the vertex stays where it is. */
                    auto isOnAll = [&](const P& aPoint)
                    {
                        return std::all_of(myFacets.begin(), myFacets.end(), [&](size_t f)
                        {
                            return MathPredicates::getVertexPlaneRelativePosition(polyhedron->get(f), aPoint, tolerance) == ON_BOUNDARY;
                        });
                    };
                    const P keptPoint = polyhedron->get(keep);
                    const P droppedPoint = polyhedron->get(drop);
                    MathIntegerPoint g0, g1;
                    if (!isOnAll(keptPoint) && !polyhedron->getInputLine(keep, g0, g1))
                    {
                        for (const P& candidate : { droppedPoint, (keptPoint + droppedPoint) * S(0.5) })
                        {
                            if (isOnAll(candidate))
                            {
                                polyhedron->movePoint(keep, candidate, MathPredicates::getQuadricRelativePosition(candidate, tolerance));
                                break;
                            }
                        }
                    }
                }
            }

            V_TRACE("collapsed edge detected: " << entry.first.first << " " << entry.first.second);
            if (aStatistic != nullptr)
            {
                aStatistic->inc(COLLAPSED_EDGE_MERGED_COUNT);
            }
            parent[keep] = keep;
            parent[drop] = keep;
            polyhedron->setFacetsDescription(keep, myFacets);
            merged = true;
        }

        if (!merged && dropped.empty())
        {
            return false;
        }

        const std::set<std::pair<size_t, size_t>> edges = mEdges;
        mEdges.clear();
        mVertices.clear();
        mEdgesIntersectingQuadric.clear();
        mExtremalStabbingLines.clear();
        invalidateCaches();
        for (const auto& edge : edges)
        {
            if (dropped.count(edge) != 0)
            {
                continue;
            }
            const size_t a = find(edge.first);
            const size_t b = find(edge.second);
            if (a != b)
            {
                addEdge(a, b, polyhedron);
            }
        }
        return true;
    }

    template<class P> template<class S>
    bool PluckerPolytope<P>::updateCollapsedEdges(PluckerPolyhedron<P>* aPolyhedron, S aTolerance, HelperStatisticCollector* aStatistic)
    {
        const bool hasChanged = !mHasCollapseVersion || std::any_of(mVertices.begin(), mVertices.end(), [&](size_t aVertex)
        {
            return aPolyhedron->getDescriptionVersion(aVertex) > mCollapseVersion;
        });
        return hasChanged && removeCollapsedEdges(aPolyhedron, aTolerance, aStatistic);
    }

    template<class P> template<class S>
    bool PluckerPolytope<P>::hasSomeEdgesCollapsed(PluckerPolyhedron<P>* polyhedron, S tolerance)
    {
        /* With the symbolic perturbation, two ends are one point when they are equal in every term of epsilon, as in
        removeCollapsedEdges: an edge epsilon long joins two different points of the perturbed scene, and is kept.*/
        bool symbolic = false;
        if constexpr (MathSoSSupported<P, S>::value)
        {
            symbolic = polyhedron->isSymbolic();
        }

        for (auto iter = mEdges.begin(); iter != mEdges.end(); iter++)
        {
            const P& v1 = polyhedron->get(iter->first);
            const P& v2 = polyhedron->get(iter->second);

            if constexpr (MathSoSSupported<P, S>::value)
            {
                if (symbolic && polyhedron->template areSymbolicPointsEqual<S>(iter->first, iter->second))
                {
                    return true;
                }
            }
            if (!symbolic && MathPredicates::isEdgeCollapsed(v1, v2, tolerance))
            {
                return true;
            }
            const std::vector<size_t>& facets1 = polyhedron->getFacetsDescription(iter->first);
            const std::vector<size_t>& facets2 = polyhedron->getFacetsDescription(iter->second);

            // two ends on the same hyperplanes are one point when these fix it (see PluckerPolyhedron::fixesPoint)
            if (facets1.size() == facets2.size() && std::equal(facets1.begin(), facets1.end(), facets2.begin()) && polyhedron->fixesPoint(facets1, iter->first, iter->second))
            {
                return true;
            }
        }

        return false;
    }

    template<class P> template<class S>
    void PluckerPolytope<P>::computeExtremalStabbingLines(PluckerPolyhedron<P>* polyhedron, S tolerance)
    {
        V_ASSERT(mExtremalStabbingLines.empty());
        V_ASSERT(!mEdgesIntersectingQuadric.empty());

        for (auto iter = mEdgesIntersectingQuadric.begin(); iter != mEdgesIntersectingQuadric.end(); iter++)
        {
            const P& v1 = polyhedron->get(iter->first);
            const P& v2 = polyhedron->get(iter->second);
            GeometryPositionType p1 = polyhedron->getQuadricRelativePosition(iter->first);
            GeometryPositionType p2 = polyhedron->getQuadricRelativePosition(iter->second);

            std::vector<P> p;

            if (MathGeometry::findPluckerEdgeWithQuadricIntersection<P, S>(v1, v2, p1, p2, p, tolerance))
            {
                for (size_t index = 0; index < p.size(); index++)
                {
                    //	V_ASSERT(MathPredicates<P>::isNormalized(p[index]));
                    addExtremalStabbingLine(p[index]);
                }
            }
            else
            {
                V_ASSERT(MathGeometry::hasPluckerEdgeWithQuadricIntersection(v1, v2, p1, p2, tolerance));
            }
        }
    }

    template<class P>
    bool PluckerPolytope<P>::containsRealLines() const
    {
        if (mEdgesIntersectingQuadric.size() == 0)
        {
            return false;
        }

        if (mEdges.size() == 0)
        {
            return false;
        }
        V_ASSERT(mVertices.size() > 0);
        return true;
    }

    template<class P> template<class S>
    bool PluckerPolytope<P>::isValid(PluckerPolyhedron<P>* polyhedron, bool normalization, S tolerance)
    {
        bool isValid = true;

        if (mEdgesIntersectingQuadric.size() == 0)
        {
            std::cerr << "   IsValid error: no stabbing line..." << std::endl;
            isValid = false;
        }

        if (mEdges.size() == 0)
        {
            std::cerr << "   IsValid error: no edge..." << std::endl;

            isValid = false;
        }

        size_t edgeMax = 20000;
        if ((size_t)mEdges.size() > edgeMax)
        {
            std::cerr << "   IsValid error: more than " << edgeMax << " edges..." << std::endl;

            isValid = false;
        }

        if (hasSomeEdgesCollapsed(polyhedron, tolerance))
        {
            std::cerr << "   IsValid error: hasSomeEdgesCollapsed" << std::endl;
            outputProperties(std::cerr);

            isValid = false;
        }

        for (auto iter = mVertices.begin(); iter != mVertices.end(); iter++)
        {
            if (normalization)
            {
                if (!MathPredicates::isNormalized(polyhedron->get(*iter), tolerance))
                {
                    std::cerr << "   IsValid error: vertex " << *iter << " not normalized" << std::endl;

                    isValid = false;
                }
            }
            std::vector<size_t>& myFacets = polyhedron->getFacetsDescription(*iter);

            for (auto i = myFacets.begin(); i != myFacets.end(); i++)
            {
                const P& v1 = polyhedron->get(*iter);
                const P& v2 = polyhedron->get(*i);

                if (MathPredicates::getVertexPlaneRelativePosition(v1, v2, tolerance) != ON_BOUNDARY)
                {
                    std::cerr << "   IsValid error: polytope vertex " << *iter << " is not on the facet " << *i << std::endl;
                    std::cerr << "        P:" << polyhedron->get(*iter) << std::endl;
                    std::cerr << "        Facet:" << polyhedron->get(*i) << std::endl;
                    std::cerr << "        Facet.dot(P):" <<  polyhedron->get(*iter).dot(polyhedron->get(*i)) << std::endl;
                    isValid = false;
                }
            }
        }

        if (!isValid)
        {
            outputProperties(std::cerr, polyhedron);
        }

        return isValid;
    }

    template<class P>
    bool PluckerPolytope<P>::isValidityCheckEnabled()
    {
        static const bool isEnabled = []()
        {
            const char* value = std::getenv("VISILIB_CHECK_POLYTOPES");
            return value != nullptr && std::string(value) != "" && std::string(value) != "0";
        }();
        return isEnabled;
    }

    template<class P> template<class S>
    void PluckerPolytope<P>::checkValidity(PluckerPolyhedron<P>* aPolyhedron, bool aNormalization, S aTolerance)
    {
        if (isValidityCheckEnabled() && !isValid(aPolyhedron, aNormalization, aTolerance))
        {
            std::cerr << "Error: invalid polytope, the program is stopped (VISILIB_CHECK_POLYTOPES is set)" << std::endl;
            std::abort();
        }
    }

    template<class P> template<class S>
    bool PluckerPolytope<P>::isSegmentCrossingQuadric(const std::pair<size_t, size_t>& aSegment, PluckerPolyhedron<P>* aPolyhedron, S aTolerance, HelperStatisticCollector* aStatistic)
    {
        const P& v1 = aPolyhedron->get(aSegment.first);
        const P& v2 = aPolyhedron->get(aSegment.second);
        const GeometryPositionType p1 = aPolyhedron->getQuadricRelativePosition(aSegment.first);
        const GeometryPositionType p2 = aPolyhedron->getQuadricRelativePosition(aSegment.second);
        /* With the symbolic perturbation the positions of the ends are exact, and so is the decision: the signs of the
        quadric at the ends, and the exact comparisons of the apex of the quadratic. A tangency is one real line and no
        interior. */
        if constexpr (MathSoSSupported<P, S>::value)
        {
            /* An exact arithmetic, with or without the perturbation: the decision by exact comparisons, with no square
            root (the roots of the quadratic have no exact value, and nothing is taken for zero). */
            bool tangent = false;
            const MathPlucker6d* approximation1 = nullptr;
            const MathPlucker6d* approximation2 = nullptr;
            if constexpr (MathHasSignFilter<S>::value)
            {
                if (p1 == p2 && p1 != ON_BOUNDARY)
                {
                    aPolyhedron->getApproximation(aSegment.first); // both computed before the addresses are taken
                    approximation2 = &aPolyhedron->getApproximation(aSegment.second);
                    approximation1 = &aPolyhedron->getApproximation(aSegment.first);
                }
            }
            const bool crosses = MathSoS<P, S>::edgeCrossesQuadric(v1, v2, p1, p2, tangent, approximation1, approximation2);
            if (tangent && aStatistic != nullptr)
            {
                aStatistic->inc(SOS_TANGENCY_COUNT);
            }
            return crosses;
        }
        else
        {
            return MathGeometry::hasPluckerEdgeWithQuadricIntersection(v1, v2, p1, p2, aTolerance);
        }
    }

    template<class P>
    bool PluckerPolytope<P>::isProductOnSideOfEnds(size_t aVertex0, size_t aVertex1, PluckerPolyhedron<P>* aPolyhedron)
    {
        typedef typename std::remove_cv<typename std::remove_reference<decltype(aPolyhedron->get(aVertex0).getDirection().x)>::type>::type S;
        const GeometryPositionType side = aPolyhedron->getQuadricRelativePosition(aVertex0);
        if (side == ON_BOUNDARY || side != aPolyhedron->getQuadricRelativePosition(aVertex1))
        {
            return false;
        }
        const int sign = side == ON_POSITIVE_SIDE ? 1 : -1;
        if constexpr (MathHasSignFilter<S>::value && MathSoSSupported<P, S>::value)
        {
            aPolyhedron->getApproximation(aVertex0); // both computed before the references are taken
            const MathPlucker6d& approximation1 = aPolyhedron->getApproximation(aVertex1);
            return MathSignFilter::sign(aPolyhedron->getApproximation(aVertex0), approximation1) == sign;
        }
        else
        {
            return getExactSign(aPolyhedron->get(aVertex0).dot(aPolyhedron->get(aVertex1))) == sign;
        }
    }

    template<class P> template<class S>
    void PluckerPolytope<P>::computeEdgesIntersectingQuadric(PluckerPolyhedron<P>* polyhedron, S tolerance, HelperStatisticCollector* aStatistic)
    {
        //Only compute if the function has not been called already
        if (mEdgesIntersectingQuadric.empty())
        {
            /* Every edge is looked at, even when the vertices all lie on one side of the quadric: an edge can cross it
            twice between two ends on the same side, and the cell holds real lines then. */
            if (mEdges.size() > 0)
            {
                V_ASSERT(!mVertices.empty());

                for (const std::pair<size_t, size_t>& edge : mEdges)
                {
                    V_ASSERT(std::find(mVertices.begin(), mVertices.end(), edge.first) != mVertices.end());
                    V_ASSERT(std::find(mVertices.begin(), mVertices.end(), edge.second) != mVertices.end());

                    if (isSegmentCrossingQuadric(edge, polyhedron, tolerance, aStatistic))
                    {
                        mEdgesIntersectingQuadric.insert(edge);
                    }
                }

                /* The quadric can enter the cell through a face and leave its edges alone. The segment between any two
                vertices is in the cell: one that crosses the quadric holds real lines of the cell, and stands for an edge.
                The vertices are then all strictly on one side of the quadric, and the form on their combinations is a sum
                of their products: a segment only crosses when the product of its ends is of the other sign, which nearly
                no pair has. That sign is read first, before the edges are searched for the pair. */
                if (mEdgesIntersectingQuadric.empty())
                {
                    for (auto first = mVertices.begin(); first != mVertices.end(); first++)
                    {
                        for (auto second = std::next(first); second != mVertices.end(); second++)
                        {
                            if (isProductOnSideOfEnds(*first, *second, polyhedron))
                            {
                                continue;
                            }
                            const std::pair<size_t, size_t> segment(std::min(*first, *second), std::max(*first, *second));
                            // the edges have been looked at above
                            if (mEdges.count(segment) == 0 && mEdges.count(std::make_pair(segment.second, segment.first)) == 0
                                && isSegmentCrossingQuadric(segment, polyhedron, tolerance, aStatistic))
                            {
                                mEdgesIntersectingQuadric.insert(segment);
                            }
                        }
                    }
                }
            }
            else
            {
                return;
            }
            if (!containsRealLines())
            {
                    mEdgesIntersectingQuadric.clear();         
                   return;
            }
            V_ASSERT(mEdgesIntersectingQuadric.size() > 0);
        }
    }
    template<class P>
    void PluckerPolytope<P>::getFacets(std::set<size_t>& facets, PluckerPolyhedron<P>* polyhedron)
    {
        for (auto iter = mVertices.begin(); iter != mVertices.end(); iter++)
        {
            const std::vector<size_t>& f = polyhedron->getFacetsDescription(*iter);
            facets.insert(f.begin(), f.end());
        }
    }

    template<class P> template<class S>
    size_t PluckerPolytope<P>::getCellFacets(PluckerPolyhedron<P>* polyhedron, const S & tolerance, std::vector<CellFacet>& facets, bool& flat)
    {
        /* The facets depend on the skeleton of the cell and on the facet descriptions of its vertices: kept while
        neither changes (the tolerance is the one of the query).*/
        if (mHasCachedFacets && mCachedFacetsPolyhedron == polyhedron && mCachedFacetsVersion == polyhedron->getDescriptionVersion())
        {
            facets = mCachedFacets;
            flat = mCachedFlat;
            return facets.size();
        }

        std::set<size_t> myFacetIndices;
        getFacets(myFacetIndices, polyhedron);

        const size_t count = getCellFacets(polyhedron, tolerance, myFacetIndices, facets, flat);

        mCachedFacets = facets;
        mCachedFlat = flat;
        mHasCachedFacets = true;
        mCachedFacetsPolyhedron = polyhedron;
        mCachedFacetsVersion = polyhedron->getDescriptionVersion();
        return count;
    }

    template<class P> template<class S, class I>
    size_t PluckerPolytope<P>::getCellFacets(PluckerPolyhedron<P>* polyhedron, const S & tolerance, const I& someCandidates, std::vector<CellFacet>& facets, bool& flat)
    {
        facets.clear();
        flat = false;

        for (auto index = someCandidates.begin(); index != someCandidates.end(); index++)
        {
            // the hyperplane itself, not a copy: its sides are then recorded in the polyhedron (see getCachedSide)
            const P& plane = polyhedron->get(*index);

            const GeometryPositionType position = MathPredicates::getRelativePosition(this, polyhedron, plane, tolerance, size_t(*index));

            /* The cell lies on one side of its own facets, and the side is read from its vertices. A plane the whole
            cell lies in is kept too, as an equality: a line that leaves it is outside the cell, however well it
            satisfies the rest. A plane with vertices on both sides is not a facet of the hull and is left out. */
            if (position == ON_BOTH_SIDES) continue;

            const double sign = position == ON_BOUNDARY ? 0.0 : (position == ON_NEGATIVE_SIDE ? 1.0 : -1.0);
            CellFacet facet;
            if (!makeCellFacet(plane, size_t(*index), sign, facet)) continue;
            flat = flat || position == ON_BOUNDARY;
            facets.push_back(facet);
        }

        return facets.size();
    }
}
