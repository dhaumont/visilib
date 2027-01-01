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
#include <bitset>
#include <cmath>
#include <cstdint>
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

    A polytope is the convex hull of its vertices, represented by its skeleton (vertices and edges) only. The splitting is based on the combinatorial facet description of the vertices and edges */

    template<class P, class S>
    class PluckerPolytopeSplitter
    {
    public:
        /** @brief The edges of the hull of someVertices, the vertices of a cut, as pairs of positions in it: two vertices are
        joined when no third one lies on all the hyperplanes they share. These hyperplanes hold the smallest face with both,
        which is then the segment between them. The descriptions have to list every facet of the cell on each vertex.*/
        static void findHullEdges(PluckerPolyhedron<P>* aPolyhedron, const std::vector<size_t>& someVertices, std::vector<std::pair<size_t, size_t>>& someEdges);

        /** @brief Whether the vertices someHolders (bits, by position in someVertices) lie on one segment, a and b following
        each other on it. In double, one point can be carried by several vertices a few tolerances apart, all on the
        hyperplanes of an edge that ends there: each of them is then the third vertex that denies the edge to the others,
        and the cell would lose it. Never in an exact arithmetic, where the third vertex is always off the segment.*/
        static bool areNeighboursOnSegment(PluckerPolyhedron<P>* aPolyhedron, const std::vector<size_t>& someVertices, const std::vector<uint64_t>& someHolders, size_t a, size_t b);
        /** @brief Whether more than two bits are set*/
        static bool hasThirdBit(const std::vector<uint64_t>& someBits)
        {
            size_t count = 0;
            for (uint64_t word : someBits)
            {
                for (; word != 0; word &= word - 1)
                {
                    if (++count > 2)
                    {
                        return true;
                    }
                }
            }
            return false;
        }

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

        /** @brief The vertices of the cell to split, each with its side of the hyperplane, in the order the edges give them.

        Every split fills one, and most splits cut nothing: two allocations, whatever the number of vertices. A vertex is
        found by a table of the positions, at least half empty: the slot is the low bits of its index (the indices of a cell
        are close to each other), or the next free one.*/
        class ClassifiedVertices
        {
        public:
            struct Vertex
            {
                size_t mIndex;  /**< @brief The index of the vertex in the polyhedron*/
                int mSide;      /**< @brief -1 on the negative side of the hyperplane, 1 on the positive one, 0 on it*/
                S mValue;       /**< @brief The product with the hyperplane, for the interpolation*/
            };

            /** @brief aMaximumCount: the number of vertices it can hold*/
            explicit ClassifiedVertices(size_t aMaximumCount)
            {
                size_t size = 16;
                while (size < 2 * aMaximumCount)
                {
                    size *= 2;
                }
                mSlots.assign(size, cFree);
                mVertices.reserve(aMaximumCount);
            }

            /** @brief Add the vertex anIndex, its side still to be set; null when it is there already.*/
            Vertex* add(size_t anIndex)
            {
                const size_t slot = findSlot(anIndex);
                if (mSlots[slot] != cFree)
                {
                    return nullptr;
                }
                V_ASSERT(2 * mVertices.size() < mSlots.size());
                mSlots[slot] = uint32_t(mVertices.size());
                mVertices.push_back(Vertex{ anIndex, 0, S(0) });
                return &mVertices.back();
            }

            /** @brief The vertex anIndex, that was added.*/
            const Vertex& get(size_t anIndex) const
            {
                const size_t slot = findSlot(anIndex);
                V_ASSERT(mSlots[slot] != cFree);
                return mVertices[mSlots[slot]];
            }

        private:
            static constexpr uint32_t cFree = static_cast<uint32_t>(-1); /**< @brief A slot without a vertex*/

            size_t findSlot(size_t anIndex) const
            {
                size_t slot = anIndex & (mSlots.size() - 1);
                while (mSlots[slot] != cFree && mVertices[mSlots[slot]].mIndex != anIndex)
                {
                    slot = (slot + 1) & (mSlots.size() - 1);
                }
                return slot;
            }

            std::vector<Vertex> mVertices;
            std::vector<uint32_t> mSlots;  /**< @brief The position in mVertices, by slot; a power of two of them*/
        };

        static size_t countBits(uint64_t aWord)
        {
            return std::bitset<64>(aWord).count();
        }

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
                // the order 0 term is the stored point: it decides almost always, without the higher terms, and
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
                size_t order = 1;
                S value(0);
                const int s = aPolyhedron->template getSymbolicSign<S>(aPlane, aPolyhedron->getPerturbation(aPlaneID), aVertex, order, value);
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

        /** @brief Add the vertex where the edge from aNegative to aPositive crosses the perturbed hyperplane aPlaneID (see
        PluckerPolyhedron::addSymbolicCrossing), and return its index. It has the normalization of the ends: the chart keeps the
        points between two of its points. someValues keeps the first term of the hyperplane at the ends, for the other edges of the split.*/
        static size_t addSymbolicCrossing(PluckerPolyhedron<P>* aPolyhedron, size_t aPlaneID, size_t aNegative, size_t aPositive, S tolerance,
                                          std::unordered_map<size_t, std::pair<size_t, S>>& someValues)
        {
            if constexpr (MathSoSSupported<P, S>::value)
            {
                for (size_t vertex : { aNegative, aPositive })
                {
                    if (someValues.find(vertex) == someValues.end())
                    {
                        std::pair<size_t, S> first(0, S(0));
                        aPolyhedron->template getSymbolicSign<S>(aPolyhedron->get(aPlaneID), aPolyhedron->getPerturbation(aPlaneID), vertex, first.first, first.second);
                        someValues.insert(std::make_pair(vertex, first));
                    }
                }
                const std::pair<size_t, S>& negative = someValues.find(aNegative)->second;
                const std::pair<size_t, S>& positive = someValues.find(aPositive)->second;
                return aPolyhedron->template addSymbolicCrossing<S>(aPlaneID, aNegative, aPositive, negative.first, negative.second, positive.first, positive.second, tolerance);
            }
            return 0;
        }
    };

    template<class P, class S>
    inline bool PluckerPolytopeSplitter<P, S>::areNeighboursOnSegment(PluckerPolyhedron<P>* aPolyhedron, const std::vector<size_t>& someVertices, const std::vector<uint64_t>& someHolders, size_t a, size_t b)
    {
        if constexpr (!std::is_same<S, double>::value)
        {
            return false;
        }
        else
        {
            if (isSymbolic(aPolyhedron))
            {
                return false; // two points epsilon apart are two corners of the perturbed cell
            }
            typedef std::array<double, 6> Point;
            auto dot = [](const Point& p, const Point& q)
            {
                return p[0] * q[0] + p[1] * q[1] + p[2] * q[2] + p[3] * q[3] + p[4] * q[4] + p[5] * q[5];
            };
            auto unit = [&](size_t aPosition)
            {
                const P& vertex = aPolyhedron->get(someVertices[aPosition]);
                const MathVector3d d = convert<MathVector3d>(vertex.getDirection());
                const MathVector3d l = convert<MathVector3d>(vertex.getLocation());
                const double k = 1.0 / std::sqrt(d.dot(d) + l.dot(l));
                return Point{ d.x * k, d.y * k, d.z * k, l.x * k, l.y * k, l.z * k };
            };
            // the part of p off q (a unit point), and its length
            auto partOff = [&](const Point& p, const Point& q, double& aLength)
            {
                const double along = dot(p, q);
                Point part;
                for (size_t k = 0; k < 6; k++)
                {
                    part[k] = p[k] - along * q[k];
                }
                aLength = std::sqrt(dot(part, part));
                return part;
            };
            const double width = 1000.0 * MathArithmetic<double>::Tolerance();

            /* The axis of the segment: from a to the holder farthest from it. Nearly every set of holders is a true face, and
            is told by its first vertex off the axis from a to b, unless these two are one point. */
            const Point origin = unit(a);
            double length = 0.0;
            Point axis = partOff(unit(b), origin, length);
            const bool isShort = !(length > width);
            std::vector<Point> points;
            std::vector<size_t> positions;
            for (size_t w = 0; w < someHolders.size(); w++)
            {
                for (uint64_t bits = someHolders[w]; bits != 0; bits &= bits - 1)
                {
                    const size_t position = w * 64 + countBits((bits & (~bits + 1)) - 1);
                    if (position >= someVertices.size())
                    {
                        break;
                    }
                    const Point point = unit(position);
                    double distance = 0.0;
                    const Point part = partOff(point, origin, distance);
                    if (!isShort)
                    {
                        const double t = dot(part, axis) / (length * length);
                        double off = 0.0;
                        for (size_t k = 0; k < 6; k++)
                        {
                            off += (part[k] - t * axis[k]) * (part[k] - t * axis[k]);
                        }
                        const double scale = std::max(1.0, std::fabs(t));
                        if (off > width * width * scale * scale)
                        {
                            return false;
                        }
                    }
                    points.push_back(part);
                    positions.push_back(position);
                }
            }

            // the same axis for every pair of these holders: between the two farthest apart
            size_t first = 0;
            size_t last = 0;
            auto distance2 = [&](size_t i, size_t j)
            {
                Point d;
                for (size_t k = 0; k < 6; k++)
                {
                    d[k] = points[i][k] - points[j][k];
                }
                return dot(d, d);
            };
            for (size_t i = 0; i < points.size(); i++)
            {
                first = distance2(0, i) > distance2(0, first) ? i : first;
            }
            for (size_t i = 0; i < points.size(); i++)
            {
                last = distance2(first, i) > distance2(first, last) ? i : last;
            }
            const double extent = std::sqrt(distance2(first, last));
            if (!(extent > width))
            {
                return true; // all of them one point: joined, and merged later
            }
            Point direction;
            for (size_t k = 0; k < 6; k++)
            {
                direction[k] = (points[last][k] - points[first][k]) / extent;
            }
            std::vector<std::pair<double, size_t>> order;
            for (size_t i = 0; i < points.size(); i++)
            {
                Point d;
                for (size_t k = 0; k < 6; k++)
                {
                    d[k] = points[i][k] - points[first][k];
                }
                const double t = dot(d, direction);
                if (dot(d, d) - t * t > 4.0 * width * width)
                {
                    return false;
                }
                order.push_back(std::make_pair(t, positions[i]));
            }
            std::sort(order.begin(), order.end());
            for (size_t i = 0; i + 1 < order.size(); i++)
            {
                if ((order[i].second == a && order[i + 1].second == b) || (order[i].second == b && order[i + 1].second == a))
                {
                    return true;
                }
            }
            return false;
        }
    }

    template<class P, class S>
    inline void PluckerPolytopeSplitter<P, S>::findHullEdges(PluckerPolyhedron<P>* aPolyhedron, const std::vector<size_t>& someVertices, std::vector<std::pair<size_t, size_t>>& someEdges)
    {
        const size_t n = someVertices.size();
        const size_t required = aPolyhedron->getCommonFacetsForEdge();
        someEdges.clear();

        // the incidences as bits, both ways: the facets of each vertex, and the vertices of each facet
        std::vector<size_t> facets;
        for (size_t vertex : someVertices)
        {
            const std::vector<size_t>& description = aPolyhedron->getFacetsDescription(vertex);
            facets.insert(facets.end(), description.begin(), description.end());
        }
        std::sort(facets.begin(), facets.end());
        facets.erase(std::unique(facets.begin(), facets.end()), facets.end());

        const size_t facetWords = (facets.size() + 63) / 64;
        const size_t vertexWords = (n + 63) / 64;
        std::vector<uint64_t> facetsOf(n * facetWords, 0);
        std::vector<uint64_t> verticesOf(facets.size() * vertexWords, 0);
        for (size_t v = 0; v < n; v++)
        {
            for (size_t facet : aPolyhedron->getFacetsDescription(someVertices[v]))
            {
                const size_t f = std::lower_bound(facets.begin(), facets.end(), facet) - facets.begin();
                facetsOf[v * facetWords + f / 64] |= uint64_t(1) << (f % 64);
                verticesOf[f * vertexWords + v / 64] |= uint64_t(1) << (v % 64);
            }
        }

        std::vector<uint64_t> shared(facetWords);
        std::vector<uint64_t> holders(vertexWords);
        for (size_t a = 0; a < n; a++)
        {
            for (size_t b = a + 1; b < n; b++)
            {
                size_t count = 0;
                for (size_t w = 0; w < facetWords; w++)
                {
                    shared[w] = facetsOf[a * facetWords + w] & facetsOf[b * facetWords + w];
                    count += countBits(shared[w]);
                }
                if (count < required)
                {
                    continue;
                }
                // the vertices on all of them: the two are always there, a third one makes the face larger than an edge
                std::fill(holders.begin(), holders.end(), ~uint64_t(0));
                for (size_t w = 0; w < facetWords; w++)
                {
                    for (uint64_t bits = shared[w]; bits != 0; bits &= bits - 1)
                    {
                        const uint64_t* ofFacet = &verticesOf[(w * 64 + countBits((bits & (~bits + 1)) - 1)) * vertexWords];
                        for (size_t k = 0; k < vertexWords; k++)
                        {
                            holders[k] &= ofFacet[k];
                        }
                    }
                }
                if (n == 2 || !hasThirdBit(holders) || areNeighboursOnSegment(aPolyhedron, someVertices, holders, a, b))
                {
                    someEdges.push_back(std::make_pair(a, b));
                }
            }
        }
    }

    template<class P, class S>
    inline GeometryPositionType PluckerPolytopeSplitter<P, S>::split(PluckerPolyhedron<P>* aPolyhedron, const P& aPlane, PluckerPolytope<P>* aPolytope, PluckerPolytope<P>* aLeft, PluckerPolytope<P>* aRight, size_t aPlaneID, const MathPluckerNormalization<P, S>& normalization, S tolerance, HelperStatisticCollector* aStatistic)
    {
        bool hasPointOnTheLeft = false;
        bool hasPointOnTheRight = false;

        std::vector<size_t> myWait;

        V_ASSERT(aPolytope->getEdgeCount() > 0);
        // every vertex of the cell is the end of an edge, and counted by the cell
        ClassifiedVertices myVertices(aPolytope->getVertices().size());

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

                typename ClassifiedVertices::Vertex* myVertex = myVertices.add(a);
                if (myVertex != nullptr)
                {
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

                    myVertex->mValue = result;

                    if (position == ON_NEGATIVE_SIDE)
                    {
                        myVertex->mSide = -1;
                        hasPointOnTheLeft = true;
                    }
                    else if (position == ON_POSITIVE_SIDE)
                    {
                        myVertex->mSide = 1;
                        hasPointOnTheRight = true;
                    }
                    else
                    {
                        V_ASSERT(position == ON_BOUNDARY);
                        myWait.push_back(a);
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

        std::vector<size_t> myQueryList = myWait; // the vertices of the cut: those on the hyperplane, then the new ones
        std::unordered_map<size_t, std::pair<size_t, S>> mySymbolicValues; // the first term of the perturbed hyperplane at the ends of the edges cut

        // We iterate though all the edges to determine the operation required for each edge
        for (auto iter = aPolytope->getEdges().begin(); iter != aPolytope->getEdges().end(); iter++)
        {
            size_t myI1 = iter->first;
            size_t myI2 = iter->second;

            const typename ClassifiedVertices::Vertex* myEnd1 = &myVertices.get(myI1);
            const typename ClassifiedVertices::Vertex* myEnd2 = &myVertices.get(myI2);
            int sum = myEnd1->mSide + myEnd2->mSide;

            //  myEnd1->mSide   |   + + 0      | + 0 - |  0  -  -    |  position of vertex 0
            //  myEnd2->mSide   |   + 0 +      | - 0 + |  -  0  -    |  position of vertex 1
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
                if (myEnd1->mSide != 0)
                {
                    // the edge crosses the hyperplane: a new vertex is created at the intersection the edge and the hyperplane

                    if (myEnd1->mSide > 0)
                    {
                        std::swap(myI1, myI2);
                        std::swap(myEnd1, myEnd2);
                    }

                   const std::vector<size_t>& facetsI1 = aPolyhedron->getFacetsDescription(myI1);
                   const std::vector<size_t>& facetsI2 = aPolyhedron->getFacetsDescription(myI2);

                    std::vector<size_t> myFacets;
                    MathCombinatorial::initFacets(facetsI1,
                                                  facetsI2,
                                                  aPlaneID,
                                                  myFacets,
                                                  aPolyhedron->getCommonFacetsForEdge());


                    /* A vertex on all these hyperplanes is the crossing: an old vertex lying on the hyperplane (it has
                    aPlaneID in its description since step 3), or a vertex already created by this split on another edge. An
                    edge crosses a hyperplane in one point of its own, so this only happens where rounding has the last word:
                    a degenerate point, met by many occluder edges, can be carried by vertices a few tolerances apart,
                    scattered on both sides of a hyperplane through it. The crossing then lands back on one of them, and is
                    that vertex, not a copy of it. The edge is joined to it on both sides. */
                    size_t myExisting = cNoVertex;
                    for (size_t index = 0; index < myQueryList.size() && myExisting == cNoVertex; index++)
                    {
                        const std::vector<size_t>& existingFacets = aPolyhedron->getFacetsDescription(myQueryList[index]);
                        if (existingFacets.size() >= myFacets.size() && std::includes(existingFacets.begin(), existingFacets.end(), myFacets.begin(), myFacets.end()))
                        {
                            myExisting = myQueryList[index];
                        }
                    }
                    if (myExisting != cNoVertex)
                    {
                        aLeft->addEdge(myI1, myExisting, aPolyhedron);
                        aRight->addEdge(myExisting, myI2, aPolyhedron);
                        continue;
                    }

                    // Compute vertex position, at the intersection of the edge and the splitting hyperplane
                    size_t vertexIndex = 0;
                    if (isSymbolic(aPolyhedron))
                    {
                        // the exact crossing of the perturbed hyperplane, its terms of epsilon left for later (myI1 is the negative end)
                        vertexIndex = addSymbolicCrossing(aPolyhedron, aPlaneID, myI1, myI2, tolerance, mySymbolicValues);
                    }
                    else
                    {
                        P  myIntersection = MathGeometry::interpolate(myEnd1->mValue, myEnd2->mValue, aPolyhedron->get(myI1), aPolyhedron->get(myI2), tolerance);
                        myIntersection = normalization.normalizePoint(myIntersection);

                        vertexIndex = aPolyhedron->add(myIntersection, MathPredicates::getQuadricRelativePosition(myIntersection, tolerance), normalization.isUnitNorm(), tolerance);
                    }

                    // Prepare for new edges creation
                    myQueryList.push_back(vertexIndex);

                    aPolyhedron->initFacetsDescription(vertexIndex, myFacets);

                    V_ASSERT(aPolyhedron->checkFacetsDescription(vertexIndex, myI1, myI2, aPlaneID));

                    // Add the edges to the left and to the right
                    aLeft->addEdge(myI1, vertexIndex, aPolyhedron);
                    aRight->addEdge(vertexIndex, myI2, aPolyhedron);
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

        /* The cut is a polytope too, of one dimension less: its edges are common to both sides. Two ends that are one point
        are joined all the same, and merged below.*/
        std::vector<std::pair<size_t, size_t>> myCutEdges;
        findHullEdges(aPolyhedron, myQueryList, myCutEdges);
        for (const std::pair<size_t, size_t>& cutEdge : myCutEdges)
        {
            aLeft->addEdge(myQueryList[cutEdge.first], myQueryList[cutEdge.second], aPolyhedron);
            aRight->addEdge(myQueryList[cutEdge.first], myQueryList[cutEdge.second], aPolyhedron);
        }

        aLeft->removeCollapsedEdges(aPolyhedron, tolerance, aStatistic);
        aRight->removeCollapsedEdges(aPolyhedron, tolerance, aStatistic);
        // a merge in one of them changes vertices of the other: until neither has any (each merge takes an edge away)
        while (aLeft->updateCollapsedEdges(aPolyhedron, tolerance, aStatistic) || aRight->updateCollapsedEdges(aPolyhedron, tolerance, aStatistic))
        {
        }

        /* A side thinner than the tolerance is merged into the hyperplane: none of its vertices is left off it. The polytope
        is then not cut, but whole on the other side: the caller keeps it, and no line is lost.*/
        auto isOffPlane = [&](const PluckerPolytope<P>* aSide)
        {
            return std::any_of(aSide->getVertices().begin(), aSide->getVertices().end(), [&](size_t aVertex)
            {
                return !MathCombinatorial::hasFacet(aPolyhedron->getFacetsDescription(aVertex), aPlaneID);
            });
        };
        if (!isOffPlane(aLeft))
        {
            return ON_POSITIVE_SIDE;
        }
        if (!isOffPlane(aRight))
        {
            return ON_NEGATIVE_SIDE;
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
