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
#include <array>
#include <cmath>
#include <unordered_map>
#include "geometry_position_type.h"
#include "math_plucker_normalization.h"
#include "math_predicates.h"
#include "math_geometry.h"
#include "math_combinatorial.h"
#include "plucker_polytope.h"
#include "plucker_polyhedron.h"

namespace visilib
{
    /** @brief Split a convex polytope into two polytopes, following an hyperplane.

    The polytopes are represented by their skeleton (myVertices and edges) only. The splitting is based on the combinatorial facet description of the vertices and edges */

    template<class P, class S>
    class PluckerPolytopeSplitter
    {
    public:
        /** @brief Split a polytope by an hyperplane
        @param polyhedron: the polyhedron containing the vertices of the polytopes
        @param aPlane: the splitting hyperplane equation
        @param aPolytope: the input polytope
        @param aPlaneId: the hyperplane facet number (index of the hyperplane in the polyhedron)
        @param aNormalization: how the new vertices are normalized
        @param tolerance: a tolerance to determine  wheter a point lies on the splitting hyperplane or not
        @param aLeft: the resulting splitted polytope at the negative side of the hyperplane (must be instanciated before calling the function)
        @param aRight: the resulting splitted polytope at the positive side of the hyperplane  (must be instanciated before calling the function)
        @param aStatistic: where the incidences and the merges are counted (optional)
       */
        static GeometryPositionType split(PluckerPolyhedron<P>* polyhedron, const P& aPlane, PluckerPolytope<P>* aPolytope, PluckerPolytope<P>* aLeft, PluckerPolytope<P>* aRight, size_t aPlaneId, const MathPluckerNormalization<P, S>& aNormalization, S tolerance, HelperStatisticCollector* aStatistic = nullptr);

    private:
        static constexpr size_t cNoVertex = static_cast<size_t>(-1); /**< @brief No vertex (see split)*/

        /** @brief Whether two vertices are the same point: within the tolerance, or, with the symbolic perturbation, equal
        in every term of epsilon (an edge only epsilon long joins two different points and is kept).*/
        static bool areSameVertex(const PluckerPolyhedron<P>* aPolyhedron, size_t a, size_t b, S tolerance)
        {
            if constexpr (MathSoSSupported<P, S>::value)
            {
                if (aPolyhedron->isSymbolic())
                {
                    return MathSoS<P, S>::areEqual(aPolyhedron->getSymbolicPoint(a), aPolyhedron->getSymbolicPoint(b));
                }
            }
            return MathPredicates::isEdgeCollapsed(aPolyhedron->get(a), aPolyhedron->get(b), tolerance);
        }

        typedef std::array<double, 6> CutPoint;

        static constexpr double cSameCrossing = 1e-5;  /**< @brief Two crossings on the same hyperplanes, on the unit sphere, are copies of one point below this distance (rounded arithmetics only)*/
        static constexpr double cSameDirection = 1e-7; /**< @brief A vertex is on the line of a segment below this distance, relative to the segment (see isFaceDiagonal)*/

        /** @brief The vertices in double, in the chart of their mean direction. Empty when they do not all lie on its
        positive side: the segments between them are then not those of a chart.*/
        static std::vector<CutPoint> getCutPoints(const PluckerPolyhedron<P>* aPolyhedron, const std::vector<size_t>& someVertices);

        /** @brief Whether the segment from aFirst to aSecond is no edge of the face whose vertices are these two and
        someOthers: a diagonal, or the union of two edges. The hyperplanes the two share hold all of these vertices, which
        are on a line or in a plane when three of the hyperplanes are independent. False when the points do not tell: a
        diagonal taken for an edge is a segment inside the cell, an edge left out can lose real lines.*/
        static bool isFaceDiagonal(const std::vector<CutPoint>& somePoints, size_t aFirst, size_t aSecond, const std::vector<size_t>& someOthers);

        /** @brief Whether the vertex aVertex of the cut is no end of the line its hyperplanes leave: two others, farther
        apart, are on all of them. It is then no corner of the cell, but the end of a diagonal taken for an edge.*/
        static bool isInsideLine(PluckerPolyhedron<P>* aPolyhedron, const std::vector<CutPoint>& somePoints, const std::vector<size_t>& someVertices, size_t aVertex);

        /** @brief The vertex among someVertices that is on the hyperplanes someFacets, all of them and no other, and is the
        same point as aVertex, or else, in a rounded arithmetic, the nearest within cSameCrossing: the copies of a
        degenerate point are scattered farther than the tolerance. cNoVertex if none.*/
        static size_t findSameCrossing(PluckerPolyhedron<P>* aPolyhedron, const std::vector<size_t>& someVertices, const std::vector<size_t>& someFacets, size_t aVertex, S aTolerance);

        /** @brief Whether the polyhedron carries the symbolic perturbation (only ever for an exact arithmetic)*/
        static bool isSymbolic(const PluckerPolyhedron<P>* aPolyhedron)
        {
            if constexpr (MathSoSSupported<P, S>::value)
            {
                return aPolyhedron->isSymbolic();
            }
            return false;
        }

        /** @brief The side of the vertex aVertex of the perturbed hyperplane aPlaneID (see MathSoS::sign)*/
        static GeometryPositionType symbolicSide(const PluckerPolyhedron<P>* aPolyhedron, const P& aPlane, size_t aPlaneID, size_t aVertex, HelperStatisticCollector* aStatistic)
        {
            if constexpr (MathSoSSupported<P, S>::value)
            {
                // the order 0 term is the stored point: it decides almost always, without building the symbolic point, and
                // its sign is almost always far enough from zero for the double approximations to tell it
                if constexpr (MathHasSignFilter<S>::value)
                {
                    const int filtered = MathSignFilter::sign(MathSignFilter::approximate(aPlane), aPolyhedron->getApproximation(aVertex));
                    if (filtered != 0)
                    {
                        return filtered > 0 ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE;
                    }
                }
                const int leading = getExactSign(aPlane.dot(aPolyhedron->get(aVertex)));
                if (leading != 0)
                {
                    return leading > 0 ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE;
                }
                size_t order = 0;
                const int s = MathSoS<P, S>::sign(aPlane, aPolyhedron->getPerturbation(aPlaneID), aPolyhedron->getSymbolicPoint(aVertex), order);
                if (aStatistic != nullptr)
                {
                    if (s == 0)
                    {
                        aStatistic->inc(SOS_RESIDUAL_COUNT);
                    }
                    else if (order > 0)
                    {
                        aStatistic->inc(SOS_TIE_BREAK_COUNT);
                    }
                }
                return s > 0 ? ON_POSITIVE_SIDE : (s < 0 ? ON_NEGATIVE_SIDE : ON_BOUNDARY);
            }
            return ON_BOUNDARY;
        }

        /** @brief Build, normalize and add the vertex where the edge from aNegative to aPositive crosses the perturbed
        hyperplane aPlaneID; its side of the quadric is the sign of its symbolic quadric. Return its index.*/
        static size_t addSymbolicCrossing(PluckerPolyhedron<P>* aPolyhedron, const P& aPlane, size_t aPlaneID, size_t aNegative, size_t aPositive,
                                          const MathPluckerNormalization<P, S>& aNormalization, S tolerance)
        {
            if constexpr (MathSoSSupported<P, S>::value)
            {
                MathSymbolicPoint<P> crossing = MathSoS<P, S>::crossing(aPlane, aPolyhedron->getPerturbation(aPlaneID),
                                                                         aPolyhedron->getSymbolicPoint(aNegative), aPolyhedron->getSymbolicPoint(aPositive));
                aNormalization.normalizeSymbolic(crossing);
                size_t order = 0;
                const int q = MathSoS<P, S>::quadricSign(crossing, order);
                const GeometryPositionType quadric = q > 0 ? ON_POSITIVE_SIDE : (q < 0 ? ON_NEGATIVE_SIDE : ON_BOUNDARY);
                const size_t index = aPolyhedron->add(crossing.leading(), quadric, aNormalization.isUnitNorm(), tolerance);
                aPolyhedron->setSymbolicPoint(index, crossing);
                return index;
            }
            return 0;
        }
    };

    template<class P, class S>
    inline std::vector<typename PluckerPolytopeSplitter<P, S>::CutPoint> PluckerPolytopeSplitter<P, S>::getCutPoints(const PluckerPolyhedron<P>* aPolyhedron, const std::vector<size_t>& someVertices)
    {
        std::vector<CutPoint> points;
        CutPoint mean{};
        for (size_t vertex : someVertices)
        {
            const MathPlucker6d x = convert<MathPlucker6d>(aPolyhedron->get(vertex));
            const MathPlucker6d unit = x * (1.0 / std::sqrt(x.scalarDot(x)));
            const MathVector3d d = unit.getDirection();
            const MathVector3d m = unit.getLocation();
            points.push_back({ d.x, d.y, d.z, m.x, m.y, m.z });
            for (size_t k = 0; k < 3; k++)
            {
                mean[k] += points.back()[k];
            }
        }
        for (CutPoint& point : points)
        {
            const double value = point[0] * mean[0] + point[1] * mean[1] + point[2] * mean[2];
            if (!(value > 1e-9))
            {
                return std::vector<CutPoint>();
            }
            for (double& c : point)
            {
                c /= value;
            }
        }
        return points;
    }

    template<class P, class S>
    inline bool PluckerPolytopeSplitter<P, S>::isFaceDiagonal(const std::vector<CutPoint>& somePoints, size_t aFirst, size_t aSecond, const std::vector<size_t>& someOthers)
    {
        if (somePoints.empty() || someOthers.empty())
        {
            return false;
        }
        const CutPoint& first = somePoints[aFirst];
        auto dot = [](const CutPoint& a, const CutPoint& b)
        {
            double sum = 0.0;
            for (size_t k = 0; k < 6; k++)
            {
                sum += a[k] * b[k];
            }
            return sum;
        };
        auto subtract = [](const CutPoint& a, const CutPoint& b)
        {
            CutPoint difference;
            for (size_t k = 0; k < 6; k++)
            {
                difference[k] = a[k] - b[k];
            }
            return difference;
        };

        CutPoint axis = subtract(somePoints[aSecond], first);
        const double length = std::sqrt(dot(axis, axis));
        if (!(length > 1e-9))
        {
            return false;
        }
        for (double& c : axis)
        {
            c /= length;
        }

        bool hasReference = false;
        bool hasBothSides = false;
        CutPoint reference{};
        for (size_t other : someOthers)
        {
            CutPoint offset = subtract(somePoints[other], first);
            const double along = dot(offset, axis);
            for (size_t k = 0; k < 6; k++)
            {
                offset[k] -= along * axis[k];
            }
            const double distance = std::sqrt(dot(offset, offset));
            if (distance <= cSameDirection * length)
            {
                // on the line of the segment: between its ends, the segment is two edges
                if (along > cSameDirection * length && along < (1.0 - cSameDirection) * length)
                {
                    return true;
                }
                continue;
            }
            for (double& c : offset)
            {
                c /= distance;
            }
            if (!hasReference)
            {
                reference = offset;
                hasReference = true;
                continue;
            }
            const double cosine = dot(reference, offset);
            if (std::fabs(std::fabs(cosine) - 1.0) > 1e-6)
            {
                return false; // more than a plane: the hyperplanes are dependent, and their common vertices tell nothing
            }
            hasBothSides = hasBothSides || cosine < 0.0;
        }
        return hasBothSides;
    }

    template<class P, class S>
    inline bool PluckerPolytopeSplitter<P, S>::isInsideLine(PluckerPolyhedron<P>* aPolyhedron, const std::vector<CutPoint>& somePoints, const std::vector<size_t>& someVertices, size_t aVertex)
    {
        const std::vector<size_t>& facets = aPolyhedron->getFacetsDescription(someVertices[aVertex]);
        std::vector<size_t> line; // the vertices on the hyperplanes, this one included
        for (size_t i = 0; i < someVertices.size(); i++)
        {
            const std::vector<size_t>& others = aPolyhedron->getFacetsDescription(someVertices[i]);
            if (std::includes(others.begin(), others.end(), facets.begin(), facets.end()))
            {
                line.push_back(i);
            }
        }
        if (line.size() < 3)
        {
            return false;
        }
        /* The two ends are the farthest pair. The points are not tested to be in line: near a degenerate point the rounding
        scatters them across it far more than the tolerance. */
        double largest = -1.0;
        bool isEnd = false;
        for (size_t i = 0; i < line.size(); i++)
        {
            for (size_t j = i + 1; j < line.size(); j++)
            {
                double distance = 0.0;
                for (size_t k = 0; k < 6; k++)
                {
                    const double difference = somePoints[line[i]][k] - somePoints[line[j]][k];
                    distance += difference * difference;
                }
                if (distance > largest)
                {
                    largest = distance;
                    isEnd = line[i] == aVertex || line[j] == aVertex;
                }
            }
        }
        return !isEnd;
    }

    template<class P, class S>
    inline size_t PluckerPolytopeSplitter<P, S>::findSameCrossing(PluckerPolyhedron<P>* aPolyhedron, const std::vector<size_t>& someVertices, const std::vector<size_t>& someFacets, size_t aVertex, S aTolerance)
    {
        auto unit = [&](size_t v)
        {
            const MathPlucker6d x = convert<MathPlucker6d>(aPolyhedron->get(v));
            return x * (1.0 / std::sqrt(x.scalarDot(x)));
        };
        size_t nearest = cNoVertex;
        double nearestDistance = cSameCrossing;
        for (size_t vertex : someVertices)
        {
            if (aPolyhedron->getFacetsDescription(vertex) != someFacets)
            {
                continue;
            }
            if (areSameVertex(aPolyhedron, vertex, aVertex, aTolerance))
            {
                return vertex;
            }
            if constexpr (!MathIsExact<S>::value)
            {
                const MathPlucker6d offset = unit(vertex) - unit(aVertex);
                const double distance = std::sqrt(offset.scalarDot(offset));
                if (distance < nearestDistance)
                {
                    nearestDistance = distance;
                    nearest = vertex;
                }
            }
        }
        return nearest;
    }

    template<class P, class S>
    inline GeometryPositionType PluckerPolytopeSplitter<P, S>::split(PluckerPolyhedron<P>* aPolyhedron, const P& aPlane, PluckerPolytope<P>* aPolytope, PluckerPolytope<P>* aLeft, PluckerPolytope<P>* aRight, size_t aPlaneID, const MathPluckerNormalization<P, S>& normalization, S tolerance, HelperStatisticCollector* aStatistic)
    {
        bool hasPointOnTheLeft = false;
        bool hasPointOnTheRight = false;

        std::vector<size_t> myWait;
        std::unordered_set<size_t> myVertices;
        std::vector<size_t> myQueryList;

        std::unordered_map<size_t, int> myStatus;
        std::unordered_map<size_t, S>	myArrayOfPlanePosition;

        V_ASSERT(aPolytope->getEdgeCount() > 0);

        size_t edge[2];


        // Step 1 - edge classification

        // We iterate through all the edges to inspect the relative position of the two myVertices of the edge with regards to the splitting hyperplane

        for (auto iter = aPolytope->getEdges().begin(); iter != aPolytope->getEdges().end(); iter++)
        {
            edge[0] = iter->first;
            edge[1] = iter->second;

            for (size_t i = 0; i < 2; i++)
            {
                size_t a = edge[i];

                if (myVertices.find(a) == myVertices.end())
                {
                    myVertices.insert(a);

                    /* A vertex the splitting hyperplane is already a facet of lies on it by construction: the answer is
                    read from its facet description, and the rounded value of the product, which may stand a little
                    off zero, is never used for it. Only the other vertices are classified numerically. */
                    S result(0);
                    GeometryPositionType position = ON_BOUNDARY;
                    if (MathCombinatorial::hasFacet(aPolyhedron->getFacetsDescription(a), aPlaneID))
                    {
                        if (aStatistic != nullptr)
                        {
                            aStatistic->inc(INCIDENCE_COMBINATORIAL_COUNT);
                        }
                    }
                    else if (isSymbolic(aPolyhedron))
                    {
                        /* Simulation of Simplicity: the side is the sign of the polynomial of epsilon of the perturbed
                        hyperplane at the symbolic vertex. A polynomial vanishing to every order kept is an incidence by
                        construction, answered like the recorded ones. */
                        position = symbolicSide(aPolyhedron, aPlane, aPlaneID, a, aStatistic);
                    }
                    else
                    {
                        result = aPlane.dot(aPolyhedron->get(a));

                        /* A vertex and a hyperplane that are both lines through grid points: the side is the exact sign of
                        their Klein product, and a zero is a true incidence. The rounded value is kept for the
                        interpolation only. The other vertices are classified numerically. */
                        int exactSign = 0;
                        if (aPolyhedron->getExactSign(aPlaneID, a, exactSign))
                        {
                            position = exactSign > 0 ? ON_POSITIVE_SIDE : (exactSign < 0 ? ON_NEGATIVE_SIDE : ON_BOUNDARY);
                            if (aStatistic != nullptr)
                            {
                                aStatistic->inc(INCIDENCE_EXACT_COUNT);
                            }
                        }
                        else
                        {
                            position = MathPredicates::getRelativePosition(result, tolerance);
                            V_ASSERT(position == MathPredicates::getVertexPlaneRelativePosition(aPlane, aPolyhedron->get(a), tolerance));
                            if (position == ON_BOUNDARY && aStatistic != nullptr)
                            {
                                aStatistic->inc(INCIDENCE_NUMERIC_BOUNDARY_COUNT);
                            }
                        }
                    }

                    myArrayOfPlanePosition.insert(std::pair<size_t, S>(a, result));

                    if (position == ON_NEGATIVE_SIDE)
                    {
                        myStatus.insert(std::pair<size_t, int>(a, -1));
                        hasPointOnTheLeft = true;
                    }
                    else if (position == ON_POSITIVE_SIDE)
                    {
                        myStatus.insert(std::pair<size_t, int>(a, 1));
                        hasPointOnTheRight = true;
                    }
                    else
                    {
                        V_ASSERT(position == ON_BOUNDARY);
                        myStatus.insert(std::pair<size_t, int>(a, 0));
                        myWait.push_back(a);
                        myQueryList.push_back(a);
                    }
                }
            }
        }

        // Step 2 - Treat the special cases, when the hyperplane does not split with the polytope

        if (!hasPointOnTheLeft && !hasPointOnTheRight)
        {
            // Step 2 - Case 1 - the hyperplanes contains all the myVertices of the polytope
            //			   	   - no split is required, the hyperplane is added to the facets description of the myVertices contained in the hyperplane.

            for (auto iter = aPolytope->getEdges().begin(); iter != aPolytope->getEdges().end(); iter++)
            {
                size_t myI1 = iter->first;
                size_t myI2 = iter->second;
                aLeft->addEdge(myI1, myI2, aPolyhedron);
                aRight->addEdge(myI1, myI2, aPolyhedron);
            }
            V_ASSERT(aLeft->getEdgeCount() > 0);
            V_ASSERT(aRight->getEdgeCount() > 0);
            for (size_t index = 0; index < myWait.size(); index++)
            {
                if (!MathCombinatorial::hasFacet(aPolyhedron->getFacetsDescription(myWait[index]), aPlaneID))
                {
                    aPolyhedron->addToFacetsDescription(myWait[index], aPlaneID);
                }
            }
            return ON_BOUNDARY;
        }
        if (!hasPointOnTheLeft)
        {
            // Step 2 - Case 2  - the polytope is entierly on the positive side. Nothing to do.
            return ON_POSITIVE_SIDE;
        }
        else if (!hasPointOnTheRight)
        {
            // Step 2 - Case 3  - the polytope is on entierly the negative side. Nothing to do.
            return ON_NEGATIVE_SIDE;
        }


        // Step 3 - P processing
        //			We are in the generic case, where the hyperplane split the polytope in two convex polytopes.
        //          We first process all the myVertices and creates the new myVertices if required
        //

        // The hyperplane is added to the facets description of the myVertices contained in the hyperplane.
        for (size_t index = 0; index < myWait.size(); index++)
        {
            if (!MathCombinatorial::hasFacet(aPolyhedron->getFacetsDescription(myWait[index]), aPlaneID))
            {
                aPolyhedron->addToFacetsDescription(myWait[index], aPlaneID);
            }
        }

        /* The points in double tell the corners and the sides of a face, except those of the line families, whose cells are
        polygons and need nothing more than the descriptions, and those the symbolic perturbation sets apart: many are one
        point in double. The descriptions decide alone there, and a face cut in more than two points gets its diagonals. */
        const bool myHasGeometry = !MathPluckerCellTraits<P>::cAllLinesReal && !isSymbolic(aPolyhedron);

        std::vector<std::array<size_t, 3>> myCrossings; // the negative end, the crossing and the positive end of each edge cut
        bool myHasSameFacets = false;                   // whether some crossings are on the same hyperplanes

        // We iterate though all the edges to determine the operation required for each edge
        size_t initialNumberOfVertices = aPolyhedron->getLinesCount();

        for (auto iter = aPolytope->getEdges().begin(); iter != aPolytope->getEdges().end(); iter++)
        {
            size_t myI1 = iter->first;
            size_t myI2 = iter->second;

            int sum = myStatus[myI1] + myStatus[myI2];

            //  myStatus[myI1]   |   + + 0      | + 0 - |  0  -  -    |  position of vertex 0
            //  myStatus[myI2]   |   + 0 +      | - 0 + |  -  0  -    |  position of vertex 1
            //                  |   =======    |=======|==========   |
            // sum              |   2 1 1      | 0 0 0 | -1 -1 -2    |  the sum
            // operation	    | add to right | split | add to left |  the operation to perform

            if (sum < 0) // add edge to left polytope
            {
                aLeft->addEdge(myI1, myI2, aPolyhedron);
            }
            else if (sum > 0)// add edge to right polytope
            {
                aRight->addEdge(myI1, myI2, aPolyhedron);
            }
            else // split edge
            {
                if (myStatus[myI1] != 0)
                {
                    // the edge crosses the hyperplane: a new vertex is created at the intersection the edge and the hyperplane

                    if (myStatus[myI1] > 0)
                    {
                        size_t temp = myI1;
                        myI1 = myI2;
                        myI2 = temp;
                    }

                   const std::vector<size_t>& facetsI1 = aPolyhedron->getFacetsDescription(myI1);
                   const std::vector<size_t>& facetsI2 = aPolyhedron->getFacetsDescription(myI2);

                    std::vector<size_t> myFacets;
                    MathCombinatorial::initFacets(facetsI1,
                                                  facetsI2,
                                                  aPlaneID,
                                                  myFacets,
                                                  MathPluckerCellTraits<P>::cCommonFacetsForEdge);


                    /* A vertex on the same hyperplanes, when these fix a point (see PluckerPolyhedron::fixesPoint), is
                    that point: an old vertex lying on the hyperplane (it has aPlaneID in its description since step 3),
                    or a vertex already created by this split on another edge. A degenerate point, met by many occluder
                    edges, can be carried by vertices a few tolerances apart, which rounding scatters on both sides of a
                    hyperplane through it: the crossing then lands back on one of them, and is that vertex, not a copy
                    of it. The edge is joined to it on both sides. */
                    auto sameFacets = [&](size_t aVertex)
                    {
                        const std::vector<size_t>& existingFacets = aPolyhedron->getFacetsDescription(aVertex);
                        return existingFacets.size() == myFacets.size() && std::equal(existingFacets.begin(), existingFacets.end(), myFacets.begin());
                    };
                    const bool myFixed = aPolyhedron->fixesPoint(myFacets);
                    size_t myExisting = cNoVertex;
                    for (size_t index = 0; myFixed && index < myWait.size() && myExisting == cNoVertex; index++)
                    {
                        if (sameFacets(myWait[index]))
                            myExisting = myWait[index];
                    }
                    bool myCreated = false; // a vertex of this split on the same hyperplanes
                    for (size_t test = initialNumberOfVertices; test < aPolyhedron->getLinesCount() && myExisting == cNoVertex && !myCreated; test++)
                    {
                        if (sameFacets(test))
                        {
                            if (myFixed)
                                myExisting = test;
                            else
                                myCreated = true;
                        }
                    }

                    if (myExisting != cNoVertex)
                    {
                        aLeft->addEdge(myI1, myExisting, aPolyhedron);
                        aRight->addEdge(myExisting, myI2, aPolyhedron);
                        continue;
                    }
                    if (myCreated && (!myHasGeometry || !aPolyhedron->leavesLine(myFacets)))
                    {
                        /* Dependent hyperplanes, such as those of edges in one plane of the scene, leave a plane of points or
                        more, and any number of crossings: they do not tell the corners among them. Nor do the points in double
                        with the symbolic perturbation (see myHasGeometry). The crossing is left out
                        (the vertex of this split on the same hyperplanes carries the edges of the cut there). */
                        continue;
                    }

                    // Compute vertex position, at the intersection of the edge and the splitting hyperplane
                    size_t vertexIndex = 0;
                    if (isSymbolic(aPolyhedron))
                    {
                        // the exact crossing of the perturbed hyperplane, carrying its terms of epsilon (myI1 is the negative end)
                        vertexIndex = addSymbolicCrossing(aPolyhedron, aPlane, aPlaneID, myI1, myI2, normalization, tolerance);
                    }
                    else
                    {
                        P  myIntersection = MathGeometry::interpolate(myArrayOfPlanePosition[myI1], myArrayOfPlanePosition[myI2], aPolyhedron->get(myI1), aPolyhedron->get(myI2), tolerance);
                        myIntersection = normalization.normalizePoint(myIntersection);

                        vertexIndex = aPolyhedron->add(myIntersection, MathPredicates::getQuadricRelativePosition(myIntersection, tolerance), normalization.isUnitNorm(), tolerance);
                    }

                    if (myCreated)
                    {
                        /* When the hyperplanes leave a line of points, two sides of a face can be cut in two points of it.
                        Both are vertices, unless they are one point: the edge is then joined to the first, and the new
                        point is left without a use. Hyperplanes that leave more than a line were passed over above. */
                        if constexpr (!MathPluckerCellTraits<P>::cAllLinesReal)
                        {
                            const size_t same = findSameCrossing(aPolyhedron, myQueryList, myFacets, vertexIndex, tolerance);
                            if (same != cNoVertex)
                            {
                                myCrossings.push_back({ myI1, same, myI2 });
                                continue;
                            }
                        }
                    }

                    // Prepare for new edges creation
                    myQueryList.push_back(vertexIndex);
                    myHasSameFacets = myHasSameFacets || myCreated;

                    aPolyhedron->initFacetsDescription(vertexIndex, myFacets);

                    V_ASSERT(aPolyhedron->checkFacetsDescription(vertexIndex, myI1, myI2, aPlaneID));

                    // The edges are added to the left and to the right once all the crossings are known
                    myCrossings.push_back({ myI1, vertexIndex, myI2 });
                }
                else
                {
                    // the myVertices are on the hyperplane, we do not have to split the edge

                    aLeft->addEdge(myI1, myI2, aPolyhedron);
                    aRight->addEdge(myI1, myI2, aPolyhedron);
                }
            }
        }

        //** @brief
        // Step 4 - Creation of the edges of the polytope skeleton

        /* Two vertices of the cut are joined when they share cCommonFacetsForEdge hyperplanes, are not one point, and when
        the segment between them is an edge of the face these hyperplanes hold. A face can be cut in more than two points:
        the four lines joining the ends of two edges of the scene lie on the hyperplanes of both, and are not in one plane.
        The points of the cut are then in a plane, and the sharing alone would join the diagonals too. */
        std::vector<CutPoint> myCutPoints;
        if constexpr (!MathPluckerCellTraits<P>::cAllLinesReal)
        {
            if (myHasGeometry)
            {
                myCutPoints = getCutPoints(aPolyhedron, myQueryList);
            }
        }
        if (myHasSameFacets && !myCutPoints.empty())
        {
            /* The line the same hyperplanes leave has two corners of the cell at most. A crossing between two others is the
            end of a diagonal taken for an edge: it goes, with its edge, or each split would add its own. */
            std::unordered_set<size_t> hasSameFacets; // the crossings on the same hyperplanes as another
            for (size_t i = 0; i < myQueryList.size(); i++)
            {
                for (size_t j = i + 1; j < myQueryList.size(); j++)
                {
                    if (myQueryList[i] >= initialNumberOfVertices && myQueryList[j] >= initialNumberOfVertices
                        && aPolyhedron->getFacetsDescription(myQueryList[i]) == aPolyhedron->getFacetsDescription(myQueryList[j]))
                    {
                        hasSameFacets.insert(myQueryList[i]);
                        hasSameFacets.insert(myQueryList[j]);
                    }
                }
            }
            std::vector<size_t> kept;
            std::vector<CutPoint> keptPoints;
            std::unordered_set<size_t> inside;
            for (size_t i = 0; i < myQueryList.size(); i++)
            {
                if (hasSameFacets.count(myQueryList[i]) != 0 && isInsideLine(aPolyhedron, myCutPoints, myQueryList, i))
                {
                    inside.insert(myQueryList[i]);
                    continue;
                }
                kept.push_back(myQueryList[i]);
                keptPoints.push_back(myCutPoints[i]);
            }
            myQueryList.swap(kept);
            myCutPoints.swap(keptPoints);
            myCrossings.erase(std::remove_if(myCrossings.begin(), myCrossings.end(), [&](const std::array<size_t, 3>& aCrossing) { return inside.count(aCrossing[1]) != 0; }), myCrossings.end());
        }
        for (const std::array<size_t, 3>& crossing : myCrossings)
        {
            aLeft->addEdge(crossing[0], crossing[1], aPolyhedron);
            aRight->addEdge(crossing[1], crossing[2], aPolyhedron);
        }
        std::vector<size_t> myCommonFacets;
        std::vector<size_t> myOthers;
        for (size_t m = 0; m < myQueryList.size(); m++)
        {
            for (size_t n = m + 1; n < myQueryList.size(); n++)
            {
                const size_t Qm = myQueryList[m];
                const size_t Qn = myQueryList[n];

                const std::vector<size_t>& facetsQm = aPolyhedron->getFacetsDescription(Qm);
                const std::vector<size_t>& facetsQn = aPolyhedron->getFacetsDescription(Qn);

                myCommonFacets.clear();
                MathCombinatorial::getCommonFacets(facetsQm, facetsQn, myCommonFacets);
                if (myCommonFacets.size() < MathPluckerCellTraits<P>::cCommonFacetsForEdge)
                {
                    continue;
                }
                V_ASSERT(Qm != Qn);
                if (areSameVertex(aPolyhedron, Qn, Qm, tolerance))
                {
                    continue;
                }
                /* Two vertices on the same hyperplanes are joined when these leave a line only: the two are its ends. When they
                fix a point, the two are that point, whatever the distance rounding left between them (a crossing is never
                made a copy of a vertex, see above, but copies made by earlier splits remain); when they leave more than a
                line, the description cannot tell an edge from a diagonal. */
                if (facetsQm == facetsQn && (myCutPoints.empty() || !aPolyhedron->leavesLine(myCommonFacets)))
                {
                    continue;
                }
                if (!myCutPoints.empty())
                {
                    myOthers.clear();
                    for (size_t w = 0; w < myQueryList.size(); w++)
                    {
                        const std::vector<size_t>& facets = aPolyhedron->getFacetsDescription(myQueryList[w]);
                        if (w != m && w != n && std::includes(facets.begin(), facets.end(), myCommonFacets.begin(), myCommonFacets.end()))
                        {
                            myOthers.push_back(w);
                        }
                    }
                    if (isFaceDiagonal(myCutPoints, m, n, myOthers))
                    {
                        continue;
                    }
                }
                aLeft->addEdge(Qm, Qn, aPolyhedron);
                aRight->addEdge(Qm, Qn, aPolyhedron);
            }
        }

        aLeft->removeCollapsedEdges(aPolyhedron, tolerance, aStatistic);
        aRight->removeCollapsedEdges(aPolyhedron, tolerance, aStatistic);
        // a merge in one of them changes vertices of the other: until neither has any (each merge takes an edge away)
        while (aLeft->updateCollapsedEdges(aPolyhedron, tolerance, aStatistic) || aRight->updateCollapsedEdges(aPolyhedron, tolerance, aStatistic))
        {
        }
        V_ASSERT(aLeft->getEdgeCount() > 0);
        V_ASSERT(aRight->getEdgeCount() > 0);
        //V_ASSERT(aLeft->isValid(aPolyhedron, normalization.isUnitNorm(), tolerance));
        //V_ASSERT(aRight->isValid(aPolyhedron, normalization.isUnitNorm(), tolerance));

        // the left cell on the negative side of the plane, the right one on its positive side
        aLeft->inheritSplitPlanes(aPolytope, aPlaneID, ON_NEGATIVE_SIDE);
        aRight->inheritSplitPlanes(aPolytope, aPlaneID, ON_POSITIVE_SIDE);
        return ON_BOTH_SIDES;
    }
}
