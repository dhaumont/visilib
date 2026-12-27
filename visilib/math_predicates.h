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

#include "math_combinatorial.h"
#include "math_sos.h"
#include <type_traits>
#include "math_plucker_6.h"
#include "geometry_position_type.h"

namespace visilib
{
    class GeometryConvexPolygon;
    template<class S>
    class PluckerPolytope;

    template<class S>
    class PluckerPolyhedron;

    /** @brief Contains geometry predicates function */

    class MathPredicates
    {
    public:
        template <class P>          static bool                 isPointOnQuadric(const P& point);
        template <class P, class S> static bool                 isEdgeCollapsed(const P& a, const P& b, S tolerance);
        template <class P, class S> static int                  getProportionality(const P& a, const P& b, S tolerance);
        template <class P, class S> static bool                 isNormalized(const P& point, S tolerance);
        template <class S>          static GeometryPositionType getRelativePosition(S dot, S epsilon);
        template <class P, class S> static GeometryPositionType getVertexPlaneRelativePosition(const P& plane, const P& point, S epsilon);
        template <class P, class S> static GeometryPositionType getQuadricRelativePosition(const P& point, S epsilon);
        template <class P>          static bool                 hasPluckerPolytopeIntersectionWithQuadric(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron);
        template <class P>          static GeometryPositionType getRelativePosition(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron, const P& aPlane0, const P& aPlane1, const P& aPlane2);
        /** @brief The position of a polytope relative to a hyperplane. When aPlaneIndex is the index of the hyperplane in
        the polyhedron, a vertex that has it in its facet description lies on it without any computation (see
        PluckerPolytopeSplitter::split): pass cNoPlaneIndex for a hyperplane that is not in the polyhedron.*/
        template <class P, class S> static GeometryPositionType getRelativePosition(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron, const P& aPlane, S tolerance, size_t aPlaneIndex = cNoPlaneIndex);

        static constexpr size_t cNoPlaneIndex = static_cast<size_t>(-1);

        /** @brief In an exact arithmetic, the side of the hyperplane aPlaneIndex the polytope lies on when it split an
        ancestor of the polytope (see PluckerPolytope::getSplitPlaneSide), else ON_UNKNOWN_POSITION. The polytope is the
        part of that ancestor on one side, whatever splits followed, and the history answers before the vertices: the
        solvers skip that split, and getRelativePosition answers the same. Asked of a vertex created later at a
        degenerate point (on the hyperplane, without it in its facet description), the symbolic perturbation can put it
        on the other side, and the predicates would disagree with the splits that made the cell. A cell that came to lie
        in the hyperplane answers its side as well.
        In floating point the computed signs decide, as they did when the splits were made: a cell the rounding shows
        across the hyperplane is cut, and the predicates agree with the splits. Taking the history there changed answers
        on grazing cells and slowed some queries down (breakfast room, 2026-12-27).*/
        template <class P, class S> static GeometryPositionType getSplitHistorySide(const PluckerPolytope<P>* aPolytope, size_t aPlaneIndex)
        {
            if constexpr (MathIsExact<S>::value)
            {
                return aPolytope->getSplitPlaneSide(aPlaneIndex);
            }
            else
            {
                return ON_UNKNOWN_POSITION;
            }
        }

        /** @brief With the symbolic perturbation of an exact arithmetic (see MathSoS), the side of the vertex v of the
        hyperplane aPlane, perturbed when it is the polyhedron hyperplane aPlaneIndex: write it to aPosition and return
        true. Return false, leaving aPosition, when the polyhedron does not carry the perturbation.*/
        template <class P>
        static bool getSymbolicSide(const PluckerPolyhedron<P>* aPolyhedron, const P& aPlane, size_t aPlaneIndex, size_t v, GeometryPositionType& aPosition);

        static GeometryPositionType getRelativePosition(const std::vector<MathVector3d>& points, const MathPlane3d& aPlane);
    };

    template <class P>
    inline bool MathPredicates::isPointOnQuadric(const P& a)
    {
        return getRelativePosition(a, a) == ON_BOUNDARY;
    }

    template <class P, class S>
    inline bool MathPredicates::isEdgeCollapsed(const P& a, const P& b, S tolerance)
    {
      P difference(a);
      difference -= b;
      return difference.isZero(tolerance);
    }

    /** @brief Whether the two Plucker points are proportional, the same hyperplane up to scale: +1 for a positive
    factor, -1 for a negative one (the same plane, oriented the other way), 0 when they are not proportional.

    Two vectors are proportional when every 2x2 minor a_i b_j - a_j b_i vanishes. Each minor is compared to the
    tolerance times the product of the largest coordinates of the two vectors, so that the test does not depend on
    their scale: a plane the numerical incidence test would not tell apart from the other is the same plane. */
    template <class P, class S>
    inline int MathPredicates::getProportionality(const P& a, const P& b, S tolerance)
    {
        const S ca[6] = { a.getDirection().x, a.getDirection().y, a.getDirection().z, a.getLocation().x, a.getLocation().y, a.getLocation().z };
        const S cb[6] = { b.getDirection().x, b.getDirection().y, b.getDirection().z, b.getLocation().x, b.getLocation().y, b.getLocation().z };

        S maxA(0);
        S maxB(0);
        int pivot = 0;
        for (int i = 0; i < 6; i++)
        {
            const S absA = MathArithmetic<S>::getAbs(ca[i]);
            if (absA > maxA)
            {
                maxA = absA;
                pivot = i;
            }
            const S absB = MathArithmetic<S>::getAbs(cb[i]);
            if (absB > maxB)
            {
                maxB = absB;
            }
        }
        if (!(maxA > S(0)) || !(maxB > S(0)))
        {
            return 0;
        }

        const S bound = tolerance * maxA * maxB;
        for (int i = 0; i < 6; i++)
        {
            for (int j = i + 1; j < 6; j++)
            {
                if (MathArithmetic<S>::getAbs(ca[i] * cb[j] - ca[j] * cb[i]) > bound)
                {
                    return 0;
                }
            }
        }
        // proportional: the factor has the sign of the ratio at the largest coordinate of a
        return (ca[pivot] > S(0)) == (cb[pivot] > S(0)) ? 1 : -1;
    }

    template <class P, class S>
    inline GeometryPositionType MathPredicates::getVertexPlaneRelativePosition(const P& plane, const P& point, S tolerance)
    {
        if constexpr (MathSoSSupported<P, S>::value && MathHasSignFilter<S>::value)
        {
            /* An exact arithmetic: the double approximations tell the sign when it is far from zero (see MathSignFilter),
            above the tolerance (rounded up) under which the exact test calls it zero.*/
            const double threshold = std::fabs(MathArithmetic<S>::to_double(tolerance)) * 1.01;
            const int filtered = MathSignFilter::sign(MathSignFilter::approximate(plane), MathSignFilter::approximate(point), threshold);
            if (filtered != 0)
            {
                return filtered > 0 ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE;
            }
        }
        auto result = plane.dot(point);
        return getRelativePosition(result, tolerance);
    }

    template <class S>
    inline GeometryPositionType MathPredicates::getRelativePosition(S dot, S epsilon)
    {        
        if (dot < -epsilon)
        {
            return ON_NEGATIVE_SIDE;
        }
        else if (dot > epsilon)
        {
            return ON_POSITIVE_SIDE;
        }

        return ON_BOUNDARY;
    }
    template <class P, class S>
    inline GeometryPositionType MathPredicates::getQuadricRelativePosition(const P& a, S tolerance)
    {
        return getVertexPlaneRelativePosition(a, a, tolerance);
    }

    template <class P>
    inline bool MathPredicates::hasPluckerPolytopeIntersectionWithQuadric(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron)
    {
        bool hasPointOnTheLeft = false;
        bool hasPointOnTheRight = false;

        auto myVertices = polytope->getVertices();

        for (auto iter = myVertices.begin(); iter != myVertices.end(); iter++)
        {
            size_t v = *iter;
            GeometryPositionType position = polyhedron->getQuadricRelativePosition(v);

            if (position == ON_BOUNDARY)
            {
                return true;
            }
            else if (position == ON_NEGATIVE_SIDE)
            {
                hasPointOnTheLeft = true;
            }
            else
            {
                V_ASSERT(position == ON_POSITIVE_SIDE);
                hasPointOnTheRight = true;
            }

            if (hasPointOnTheLeft && hasPointOnTheRight)
            {
                return true;
            }
        }

        V_ASSERT(!hasPointOnTheLeft || !hasPointOnTheRight);

        if (hasPointOnTheLeft)
        {
            return false;
        }
        else if (hasPointOnTheRight)
        {
            return  false;
        }

        return true;
    }

    template<typename P, class S>
    inline bool MathPredicates::isNormalized(const P & a, S tolerance)
    {
        //P norm = a.R6DotProduct(a);
        auto norm = a.getLocation().getSquaredNorm()+a.getDirection().getSquaredNorm();
        return (MathArithmetic<S>::getAbs(norm - (S)1.0) <= tolerance);
    }

    inline GeometryPositionType MathPredicates::getRelativePosition(const std::vector<MathVector3d> & points, const MathPlane3d & aPlane)
    {
        int	myRight = 0;
        int	myLeft = 0;

        for (size_t i = 0; i < points.size(); i++)
        {
            double d = aPlane.dot(points[i]);

            if (d > MathArithmetic<double>::Tolerance())
            {
                myRight++;
            }
            else if (d < -MathArithmetic<double>::Tolerance())
            {
                myLeft++;
            }
            if (myRight > 0 && myLeft > 0)
            {
                return ON_BOUNDARY;
            }
        }

        if (myRight == 0 && myLeft == 0 && points.size() > 0)
        {
            // Relative position is on the boundary if all points were on the plane.
            return ON_BOUNDARY;
        }
        else if (myRight == 0)
        {
            V_ASSERT(myLeft > 0);
            return ON_NEGATIVE_SIDE;
        }
        else if (myLeft == 0)
        {
            V_ASSERT(myRight > 0);
            return ON_POSITIVE_SIDE;
        }
        V_ASSERT(0);
        return ON_BOUNDARY;
    }

    template <class P>
    inline GeometryPositionType MathPredicates::getRelativePosition(PluckerPolytope<P> * polytope, PluckerPolyhedron<P> * polyhedron, const P & aPlane0, const P & aPlane1, const P & aPlane2)
    {
        GeometryPositionType position0 = getRelativePosition(polytope, polyhedron, aPlane0);
        if (position0 == ON_POSITIVE_SIDE)
            return ON_POSITIVE_SIDE;
        GeometryPositionType position1 = getRelativePosition(polytope, polyhedron, aPlane1);
        if (position1 == ON_POSITIVE_SIDE)
            return ON_POSITIVE_SIDE;
        GeometryPositionType position2 = getRelativePosition(polytope, polyhedron, aPlane2);
        if (position2 == ON_POSITIVE_SIDE)
            return ON_POSITIVE_SIDE;

        if (position0 == ON_NEGATIVE_SIDE && position1 == ON_NEGATIVE_SIDE && position2 == ON_NEGATIVE_SIDE)
            return ON_NEGATIVE_SIDE;

        return ON_BOUNDARY;
    }

    template <class P, class S>
    inline GeometryPositionType MathPredicates::getRelativePosition(PluckerPolytope<P> * aPolytope, PluckerPolyhedron<P> * aPolyhedron, const P & aPlane, S tolerance, size_t aPlaneIndex)
    {
        bool hasPointOnTheLeft = false;
        bool hasPointOnTheRight = false;
        bool hasPointOnBoundary = false;

        // a hyperplane that split an ancestor of the polytope, in an exact arithmetic: the history answers (see getSplitHistorySide)
        if (aPlaneIndex != cNoPlaneIndex)
        {
            const GeometryPositionType knownSide = getSplitHistorySide<P, S>(aPolytope, aPlaneIndex);
            if (knownSide != ON_UNKNOWN_POSITION)
            {
                return knownSide;
            }
        }

        const auto& myVertices = aPolytope->getVertices();

        /* In an exact arithmetic, the side of a vertex of a hyperplane of the polyhedron is recorded the first time it is
        computed (see PluckerPolyhedron::getCachedSide): only when aPlane is that hyperplane itself, not a copy that
        could differ from it.*/
        const bool cached = MathIsExact<S>::value && aPlaneIndex != cNoPlaneIndex && &aPlane == &aPolyhedron->get(aPlaneIndex);

        for (auto iter = myVertices.begin(); iter != myVertices.end(); iter++)
        {
            int v = *iter;

            GeometryPositionType position = ON_BOUNDARY;
            int exactSign = 0;
            bool known = false; // decided without computing: nothing to record
            if (aPlaneIndex != cNoPlaneIndex && MathCombinatorial::hasFacet(aPolyhedron->getFacetsDescription(v), aPlaneIndex))
            {
                // a facet of the vertex: on it by construction
                known = true;
            }
            else if (cached && aPolyhedron->getCachedSide(v, aPlaneIndex, position))
            {
                // recorded the first time it was computed
                known = true;
            }
            else if (getSymbolicSide(aPolyhedron, aPlane, aPlaneIndex, v, position))
            {
                // Simulation of Simplicity: the side in the perturbed scene
            }
            else if (aPlaneIndex != cNoPlaneIndex && aPolyhedron->getExactSign(aPlaneIndex, v, exactSign))
            {
                // two lines through grid points: the exact side
                position = exactSign > 0 ? ON_POSITIVE_SIDE : (exactSign < 0 ? ON_NEGATIVE_SIDE : ON_BOUNDARY);
            }
            else
            {
                S result = aPlane.dot(aPolyhedron->get(v));
                position = MathPredicates::getRelativePosition(result, tolerance);
                V_ASSERT(position == MathPredicates::getVertexPlaneRelativePosition(aPlane, aPolyhedron->get(v), tolerance));
            }
            if (cached && !known)
            {
                aPolyhedron->setCachedSide(v, aPlaneIndex, position);
            }
           
            if (position == ON_NEGATIVE_SIDE)
            {
                hasPointOnTheLeft = true;
            }
            else if (position == ON_POSITIVE_SIDE)
            {
                V_ASSERT(position == ON_POSITIVE_SIDE);
                hasPointOnTheRight = true;
            }
            else
            {
                V_ASSERT(position == ON_BOUNDARY);
                hasPointOnBoundary = true;            
            }

            if (hasPointOnTheLeft && hasPointOnTheRight)
            {
                return ON_BOTH_SIDES;
            }
        }

        V_ASSERT(!hasPointOnTheLeft || !hasPointOnTheRight);

        if (!hasPointOnTheLeft && !hasPointOnTheRight)
        {
            V_ASSERT(hasPointOnBoundary);
            return ON_BOUNDARY;
        }
        if (!hasPointOnTheLeft)
        {
            return ON_POSITIVE_SIDE;
        }
        else if (!hasPointOnTheRight)
        {
            return  ON_NEGATIVE_SIDE;
        }
        V_ASSERT(0);
        return ON_BOTH_SIDES;
    }
    template <class P>
    inline bool MathPredicates::getSymbolicSide(const PluckerPolyhedron<P>* aPolyhedron, const P& aPlane, size_t aPlaneIndex, size_t v, GeometryPositionType& aPosition)
    {
        typedef typename std::remove_cv<typename std::remove_reference<decltype(aPlane.getDirection().x)>::type>::type S;
        if constexpr (MathSoSSupported<P, S>::value)
        {
            if (aPolyhedron->isSymbolic())
            {
                // the order 0 term is the stored point: it decides almost always, without building the symbolic point, and
                // its sign is almost always far enough from zero for the double approximations to tell it
                if constexpr (MathHasSignFilter<S>::value)
                {
                    const int filtered = MathSignFilter::sign(MathSignFilter::approximate(aPlane), aPolyhedron->getApproximation(v));
                    if (filtered != 0)
                    {
                        aPosition = filtered > 0 ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE;
                        return true;
                    }
                }
                const int leading = getExactSign(aPlane.dot(aPolyhedron->get(v)));
                if (leading != 0)
                {
                    aPosition = leading > 0 ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE;
                    return true;
                }
                size_t order = 0;
                const P* perturbation = aPlaneIndex == cNoPlaneIndex ? nullptr : aPolyhedron->getPerturbation(aPlaneIndex);
                const int s = MathSoS<P, S>::sign(aPlane, perturbation, aPolyhedron->getSymbolicPoint(v), order);
                aPosition = s > 0 ? ON_POSITIVE_SIDE : (s < 0 ? ON_NEGATIVE_SIDE : ON_BOUNDARY);
                return true;
            }
        }
        return false;
    }
}
