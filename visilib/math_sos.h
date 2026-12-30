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
#include <type_traits>
#include <vector>

#include "geometry_position_type.h"
#include "math_plucker_6.h"
#include "visilib_core.h"

namespace visilib
{
    /** @brief Whether the arithmetic S is exact: its sums, products and quotients carry no rounding, and its signs are
    true. Only then does Simulation of Simplicity make sense: a perturbation can only break ties that are real zeros.*/
    template<class S>
    struct MathIsExact
    {
        static constexpr bool value = false;
    };

#ifdef ENABLE_GMP
    template<>
    struct MathIsExact<MathGmpRational>
    {
        static constexpr bool value = true;
    };
#endif
#if defined(ENABLE_GMP)
    /* The lazy rational has the values of GMP rational: its comparisons are exact, only decided by intervals first.*/
    template<>
    struct MathIsExact<MathLazyRational>
    {
        static constexpr bool value = true;
    };
#endif

    /** @brief Whether the double sign filter (MathSignFilter) applies to the arithmetic S: its conversion to double
    must round the exact value once. The lazy rational converts to the middle of an interval, which can be wide, and
    filters its comparisons itself.*/
    template<class S>
    struct MathHasSignFilter
    {
        static constexpr bool value = false;
    };
#ifdef ENABLE_GMP
    template<>
    struct MathHasSignFilter<MathGmpRational>
    {
        static constexpr bool value = true;
    };
#endif

    /** @brief Whether Simulation of Simplicity applies to the Plucker points P of the arithmetic S: an exact arithmetic,
    and the general lines (the directional family re-projects its moment after each sum, which a polynomial of epsilon
    cannot carry through).*/
    template<class P, class S>
    struct MathSoSSupported
    {
        static constexpr bool value = MathIsExact<S>::value && std::is_same<P, MathPlucker6<S>>::value;
    };

    /** @brief A floating-point filter for the sign of the Plucker product of two exact points.

    The exact coordinates of the deep vertices of the CSG grow to thousands of bits, and an exact product of them costs
    far more than its sign is worth: almost every sign is far from zero. The filter computes the product of the double
    approximations with a bound of its error, and tells the sign only when the bound cannot change it; otherwise (0)
    the exact product decides. The bound:
    - each coordinate is rounded once (mpq_get_d truncates: a relative error below 2^-52), or flushed to zero below
      the normal range (an absolute error below 2^-1021);
    - the six products and their sum in double add at most 7 roundings of 2^-53, relative to the sum of the absolute
      products.
    So |exact - computed| <= 16 * 2^-52 * sum |a_i| |b_j| + 2^-1000 * (sum |a_i| + sum |b_j|) * (1 + max), well inside
    the bound below. Infinite or not-a-number approximations (a coordinate beyond the double range) decide nothing.*/
    struct MathSignFilter
    {
        /** @brief The approximation of a point: its coordinates rounded to double.*/
        template<class S>
        static MathPlucker6d approximate(const MathPlucker6<S>& aPoint)
        {
            return convert<MathPlucker6d>(aPoint);
        }

        /** @brief The sign of the Plucker product of the exact points that a and b approximate, or 0 when the
        approximations cannot tell it. With aThreshold, the sign is told only when the absolute value of the product is
        also above it (a tolerance that calls the smaller values zero).*/
        static int sign(const MathPlucker6d& a, const MathPlucker6d& b, double aThreshold = 0.0)
        {
            double value = 0.0;
            double bound = 0.0;
            if (!getProduct(a, b, value, bound))
            {
                return 0;
            }
            const double limit = bound + aThreshold;
            return value > limit ? 1 : (value < -limit ? -1 : 0);
        }

        /** @brief The sign of (a.b)^2 - (a.a)(b.b) for the exact points that a and b approximate, or 0 when the
        approximations cannot tell it (see exactEdgeCrossesQuadric).*/
        static int discriminantSign(const MathPlucker6d& a, const MathPlucker6d& b)
        {
            double ab = 0.0, aa = 0.0, bb = 0.0;
            double abBound = 0.0, aaBound = 0.0, bbBound = 0.0;
            if (!getProduct(a, b, ab, abBound) || !getProduct(a, a, aa, aaBound) || !getProduct(b, b, bb, bbBound))
            {
                return 0;
            }
            if (!((aa > aaBound && bb > bbBound) || (aa < -aaBound && bb < -bbBound)))
            {
                return 0;
            }
            // the ends of the intervals of the two terms, the rounding of these few operations in the factors
            const double low = std::max(0.0, std::fabs(ab) - abBound);
            const double high = std::fabs(ab) + abBound;
            const double termLow = (std::fabs(aa) - aaBound) * (std::fabs(bb) - bbBound);
            const double termHigh = (std::fabs(aa) + aaBound) * (std::fabs(bb) + bbBound);
            if (!std::isfinite(high * high) || !std::isfinite(termHigh) || termLow < 1.0e-250)
            {
                return 0;
            }
            return low * low * (1.0 - 1.0e-14) > termHigh * (1.0 + 1.0e-14) ? 1 : (high * high * (1.0 + 1.0e-14) < termLow * (1.0 - 1.0e-14) ? -1 : 0);
        }

    private:
        /** @brief The Plucker product of a and b in double, with the bound of its error to the exact one. False when the
        filter cannot decide anything.*/
        static bool getProduct(const MathPlucker6d& a, const MathPlucker6d& b, double& aValue, double& aBound)
        {
            const double value = a.dot(b);
            const MathVector3d& ad = a.getDirection();
            const MathVector3d& al = a.getLocation();
            const MathVector3d& bd = b.getDirection();
            const MathVector3d& bl = b.getLocation();
            const double magnitude = std::fabs(ad.x * bl.x) + std::fabs(ad.y * bl.y) + std::fabs(ad.z * bl.z)
                                   + std::fabs(al.x * bd.x) + std::fabs(al.y * bd.y) + std::fabs(al.z * bd.z);
            const double sizeA = std::fabs(ad.x) + std::fabs(ad.y) + std::fabs(ad.z) + std::fabs(al.x) + std::fabs(al.y) + std::fabs(al.z);
            const double sizeB = std::fabs(bd.x) + std::fabs(bd.y) + std::fabs(bd.z) + std::fabs(bl.x) + std::fabs(bl.y) + std::fabs(bl.z);
            // beyond the double range, or so small that the products underflow: the filter does not decide
            if (!std::isfinite(value) || !std::isfinite(magnitude) || !std::isfinite(sizeA) || !std::isfinite(sizeB) || magnitude < 1.0e-250)
            {
                return false;
            }
            aValue = value;
            aBound = 4.0e-15 * magnitude + 1.0e-290 * (sizeA + sizeB) * (1.0 + sizeA + sizeB);
            return true;
        }
    };

    /** @brief The exact sign of a value: -1, 0 or +1*/
    template<class S>
    inline int getExactSign(const S& x)
    {
        return (x > S(0)) ? 1 : ((x < S(0)) ? -1 : 0);
    }

    /** @brief Whether the edge [v1, v2] of a cell crosses the Plucker quadric, decided by exact comparisons, with no square
    root: for an exact arithmetic S and any point type P with a quadric form (dot). anEnd1 and anEnd2 are the sides of the
    quadric its ends lie on. The ends on opposite sides cross it. On the same side, the form along the edge is
    (1 - t)^2 v1.v1 + 2 t (1 - t) v1.v2 + t^2 v2.v2, its first and last terms of the sign of the ends: it reaches the other
    side when v1.v2 has the opposite sign, and (v1.v2)^2 > (v1.v1)(v2.v2). A tangency (equality) is one real line, no
    interior: isTangent, and no crossing. The sign of v1.v2 answers for most edges.

    anApproximation1 and anApproximation2, when given, are the ends in double (see MathSignFilter): the exact products are
    then computed only when these cannot tell.*/
    template<class P, class S>
    inline bool exactEdgeCrossesQuadric(const P& v1, const P& v2, GeometryPositionType anEnd1, GeometryPositionType anEnd2, bool& isTangent,
                                        const MathPlucker6d* anApproximation1 = nullptr, const MathPlucker6d* anApproximation2 = nullptr)
    {
        isTangent = false;
        if (anEnd1 == ON_BOUNDARY || anEnd2 == ON_BOUNDARY)
        {
            return true;
        }
        if (anEnd1 != anEnd2)
        {
            return true;
        }

        const int sideOfEnds = anEnd1 == ON_POSITIVE_SIDE ? 1 : -1;
        const bool hasFilter = MathHasSignFilter<S>::value && anApproximation1 != nullptr && anApproximation2 != nullptr;
        int productSign = hasFilter ? MathSignFilter::sign(*anApproximation1, *anApproximation2) : 0;
        if (productSign == 0)
        {
            productSign = getExactSign(v1.dot(v2));
        }
        if (productSign != -sideOfEnds)
        {
            return false;
        }
        int discriminantSign = hasFilter ? MathSignFilter::discriminantSign(*anApproximation1, *anApproximation2) : 0;
        if (discriminantSign == 0)
        {
            const S product = v1.dot(v2);
            const S squared = product * product;
            const S ends = v1.dot(v1) * v2.dot(v2);
            discriminantSign = squared > ends ? 1 : (squared < ends ? -1 : 0);
        }
        isTangent = discriminantSign == 0;
        return discriminantSign > 0;
    }

    /** @brief Whether the hull of points strictly on one side of the Plucker quadric reaches its other side.

    x = sum(l_i v_i), l_i >= 0, has x.x = sum(l_i l_j v_i.v_j). Take the smallest group of points whose simplex reaches the
    other side: it does so inside only. If its span held two independent directions on the other side, a line of such
    points would run to the border of the simplex. It holds one, and at most three of the side of the points, the signature
    of the quadric being (3, 3): the group has four points at most. With G its products, signed for the side of the points,
    and no smaller group reaching the other side, it does if and only if det G <= 0 and every cofactor of G is positive
    (Hadeler's criterion of copositivity). A tangency (det G = 0) is no crossing, as for an edge.

    Combinatorial in the points: for the checks (see PluckerPolytopeLatticeChecker). On 65000 cells of 23 scenes no group of
    three or four was ever needed, and the solvers look at the pairs only.*/
    struct MathQuadricCrossing
    {
        /** @brief The size of the smallest group reaching the other side, 0 when none does: the hull is then on one side.*/
        template<class P, class S>
        static size_t findSmallestGroup(const std::vector<P>& somePoints)
        {
            const size_t n = somePoints.size();
            if (n == 0)
            {
                return 0;
            }
            const bool positive = somePoints[0].dot(somePoints[0]) > S(0);
            std::vector<std::vector<S>> products(n, std::vector<S>(n, S(0)));
            std::vector<size_t> candidates; // with a product of the other sign: the others belong to no smallest group
            for (size_t i = 0; i < n; i++)
            {
                bool isCandidate = false;
                for (size_t j = 0; j < n; j++)
                {
                    const S product = somePoints[i].dot(somePoints[j]);
                    products[i][j] = positive ? product : S(0) - product;
                    isCandidate = isCandidate || products[i][j] < S(0);
                }
                if (isCandidate)
                {
                    candidates.push_back(i);
                }
            }
            for (size_t size = 2; size <= 4; size++)
            {
                std::vector<size_t> group;
                if (hasGroup(products, candidates, 0, size, group))
                {
                    return size;
                }
            }
            return 0;
        }

    private:
        template<class S>
        static bool hasGroup(const std::vector<std::vector<S>>& someProducts, const std::vector<size_t>& someCandidates, size_t aFirst, size_t aSize, std::vector<size_t>& aGroup)
        {
            if (aGroup.size() == aSize)
            {
                return isReaching(someProducts, aGroup);
            }
            for (size_t i = aFirst; i < someCandidates.size(); i++)
            {
                aGroup.push_back(someCandidates[i]);
                if (hasGroup(someProducts, someCandidates, i + 1, aSize, aGroup))
                {
                    return true;
                }
                aGroup.pop_back();
            }
            return false;
        }

        template<class S>
        static bool isReaching(const std::vector<std::vector<S>>& someProducts, const std::vector<size_t>& aGroup)
        {
            const size_t n = aGroup.size();
            std::vector<std::vector<S>> g(n, std::vector<S>(n, S(0)));
            size_t negativeCount = 0;
            for (size_t i = 0; i < n; i++)
            {
                for (size_t j = 0; j < n; j++)
                {
                    g[i][j] = someProducts[aGroup[i]][aGroup[j]];
                    negativeCount += i < j && g[i][j] < S(0) ? 1 : 0;
                }
            }
            // the negative products join the points of a smallest group
            if (negativeCount + 1 < n)
            {
                return false;
            }
            S determinant(0);
            for (size_t i = 0; i < n; i++)
            {
                for (size_t j = i; j < n; j++)
                {
                    const S value = getMinor(g, i, j);
                    const S cofactor = (i + j) % 2 == 0 ? value : S(0) - value;
                    if (!(cofactor > S(0)))
                    {
                        return false;
                    }
                    if (i == 0)
                    {
                        determinant = determinant + g[0][j] * cofactor;
                    }
                }
            }
            return determinant < S(0);
        }

        /** @brief The determinant of a matrix of size 1 to 3*/
        template<class S>
        static S getDeterminant(const std::vector<std::vector<S>>& aMatrix)
        {
            if (aMatrix.size() == 1)
            {
                return aMatrix[0][0];
            }
            S result(0);
            for (size_t j = 0; j < aMatrix.size(); j++)
            {
                const S term = aMatrix[0][j] * getMinor(aMatrix, 0, j);
                result = j % 2 == 0 ? result + term : result - term;
            }
            return result;
        }

        template<class S>
        static S getMinor(const std::vector<std::vector<S>>& aMatrix, size_t aRow, size_t aColumn)
        {
            std::vector<std::vector<S>> minor;
            for (size_t i = 0; i < aMatrix.size(); i++)
            {
                if (i != aRow)
                {
                    std::vector<S> row;
                    for (size_t j = 0; j < aMatrix.size(); j++)
                    {
                        if (j != aColumn)
                        {
                            row.push_back(aMatrix[i][j]);
                        }
                    }
                    minor.push_back(row);
                }
            }
            return getDeterminant(minor);
        }
    };

    /** @brief Simulation of Simplicity for the Plucker CSG (Edelsbrunner and Mucke), in an exact arithmetic.

    The silhouette hyperplanes are perturbed: the hyperplane of index i becomes h_i + epsilon u_i, u_i a small integer
    vector derived from i, different from one hyperplane to the next. The vertices the splits build from them are then
    series of epsilon, v(epsilon) = v_0 + v_1 epsilon + v_2 epsilon^2 + ...: v_0 is the point the polyhedron stores, and the
    higher terms are computed when a tie asks for them (see PluckerPolyhedron::getSymbolicTerm). Every decision is the
    sign of a series, read from its first coefficient that does not vanish: the decisions are the ones of a single scene in
    general position, epsilon being as small as needed, and the CSG only meets the generic case.

    A series that vanishes to the order below is not an accident the perturbation can break: it is zero, and the vertex lies on
    the hyperplane (or on the quadric) by construction, as every combination of two lines through one vertex of the
    light is again such a line. It is answered as an incidence, as the facet descriptions answer the recorded ones.*/
    template<class P, class S>
    class MathSoS
    {
    public:
        /** @brief The order a series that is not zero has a term at, at the latest, for the product of a hyperplane and a vertex.

        A vertex of the chart is the solution of a linear system of five perturbed hyperplanes, so a quotient of polynomials of
        epsilon of degree 5. Its product with a sixth hyperplane has a determinant of degree 6 as numerator, which is zero when its
        terms up to epsilon^6 are, and the denominator only lowers the order.*/
        static constexpr size_t cOrder = 6;

        /** @brief The same for the difference of two vertices: a numerator of degree 10*/
        static constexpr size_t cPointOrder = 10;

        /** @brief The last order the quadric is read to at a vertex. A proof would take 10, but one vertex in 15 is a real line by
        construction, on which every term is computed: a query then takes several times longer. Of a million vertices of the test
        scenes, order 1 decided 11%, order 2 100 vertices, orders 3 to 5 none. A vertex left undecided is taken for a real line: the cell
        is kept, and no line is lost.*/
        static constexpr size_t cQuadricOrder = 2;

        static bool isZero(const P& p)
        {
            return getExactSign(p.getDirection().x) == 0 && getExactSign(p.getDirection().y) == 0 && getExactSign(p.getDirection().z) == 0
                && getExactSign(p.getLocation().x) == 0 && getExactSign(p.getLocation().y) == 0 && getExactSign(p.getLocation().z) == 0;
        }

        /** @brief The perturbation direction of the hyperplane anIndex: six integers in [-7, 7], not all zero, a
        deterministic hash of the index.*/
        static P perturbationOf(size_t anIndex)
        {
            uint64_t x = uint64_t(anIndex) * 0x9E3779B97F4A7C15ull + 0x632BE59BD9B4E019ull;
            int c[6];
            bool allZero = true;
            for (int k = 0; k < 6; k++)
            {
                x ^= x >> 31;
                x *= 0xBF58476D1CE4E5B9ull;
                x ^= x >> 29;
                c[k] = int(x % 15) - 7;
                allZero &= c[k] == 0;
            }
            if (allZero)
            {
                c[0] = 1;
            }
            return P(S(c[0]), S(c[1]), S(c[2]), S(c[3]), S(c[4]), S(c[5]));
        }

        /** @brief Whether the edge between two points of the polyhedron holds a real line, decided exactly (see
        exactEdgeCrossesQuadric). anEnd1 and anEnd2 are the positions of the ends relative to the quadric, as the polyhedron
        recorded them (an end on the quadric is a real line: the edge holds one).*/
        static bool edgeCrossesQuadric(const P& v1, const P& v2, GeometryPositionType anEnd1, GeometryPositionType anEnd2, bool& isTangent,
                                       const MathPlucker6d* anApproximation1 = nullptr, const MathPlucker6d* anApproximation2 = nullptr)
        {
            return exactEdgeCrossesQuadric<P, S>(v1, v2, anEnd1, anEnd2, isTangent, anApproximation1, anApproximation2);
        }
    };
}
