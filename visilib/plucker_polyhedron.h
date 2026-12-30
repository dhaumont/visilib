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
#include <utility>
#include <vector>

#include "geometry_position_type.h"
#include "math_integer_predicates.h"
#include "math_sos.h"
#include "math_combinatorial.h"
#include "math_plucker_6.h"
#include "math_plucker_parallel_6.h"
#include "math_plucker_perspective_6.h"

namespace visilib
{
    /** @brief Container containing the line coordinates in Plucker space, as well as the facets description of each line.

    The facets description of a line is the list of edges incident to the lines in 3D space.
    In Plucker space, it is list of hyperplanes that meet at the Plucker point of the line.
    For efficiency and precision reasons, the PluckerPolyhedron also store if each line is normalized and its relative position relative to the Plucker quadric

    */

    template<class P>
    class PluckerPolyhedron
    {
    public:
        PluckerPolyhedron();
        ~PluckerPolyhedron();

        /**@brief Return the number of point stored in the polyhedron*/
        size_t getLinesCount() const
        {
            return mLines.size();
        }

        /**@brief Return a point stored in the polyhedron

        @param aNumber: the index of the point
        */
        const P& get(size_t aNumber) const
        {
            return mLines[aNumber];
        }

        /**@brief Return the position of a point with respect to the Plucker Quadric

        @param aNumber: the index of the point
        */
        GeometryPositionType getQuadricRelativePosition(size_t aNumber) const
        {
            return mQuadricRelativePositions[aNumber];
        }

        /**@brief Returns if the point is normalized
        @param aNumber: the index of the point
        */
        bool isNormalized(size_t aNumber) const
        {
            return mNormalizations[aNumber];
        }

        /**@brief Add a point to the polyhedron

        @param aLine: the point in Plucker space
        @param aPosition: the relative position of the point with respect to the Plucker Quadric
        @param aLine: the normalization status of the point
        @param tolerance: tolerancee used for verification of the data structure

        */
        template<class S> size_t add(const P& aLine, GeometryPositionType aPosition, bool aNormalization, S tolerance);

        /**@brief Add a splitting hyperplane: the line of silhouette edges or of a diagonal of an outline.

        Every such line is added once (see SilhouetteLineTable): two hyperplanes of the same plane would make a vertex
        lying on one be found on the other by the numerical test only, if at all, where one hyperplane gives the
        incidence from the facet descriptions. A debug build asserts that no splitting hyperplane carries the same line
        (proportional, see MathPredicates::getProportionality).*/
        template<class S> size_t addSplittingHyperplane(const P& aLine, bool aNormalization, S tolerance);

        /**@brief Record that the point anIndex is the line through the grid points a and b, oriented from a to b (the line
        MathPlucker6(a, b), up to a positive scale): its predicates with the other lines through grid points are then
        exact (MathIntegerPredicates::kleinSign).*/
        void setInputLine(size_t anIndex, const MathIntegerPoint& a, const MathIntegerPoint& b)
        {
            mInputLines[anIndex] = { a, b };
            mHasInputLine[anIndex] = 1;
        }

        /**@brief Whether the points carry their symbolic perturbation (Simulation of Simplicity, see MathSoS): set for the
        exact arithmetics, where every decision of the CSG is the sign of a polynomial of epsilon.*/
        void setSymbolic(bool isSymbolic) { mIsSymbolic = isSymbolic; }
        bool isSymbolic() const { return mIsSymbolic; }

        /**@brief The term of epsilon^anOrder of the point anIndex (see MathSoS): the stored point at order 0; zero above it for a
        point of the input. Those of a crossing are computed the first time they are asked, from the terms of its ends, and kept: they
        are exact, whatever the ties the crossing was built on.*/
        const P& getSymbolicTerm(size_t anIndex, size_t anOrder) const
        {
            static const P zero = P::Zero();
            if (anOrder == 0)
            {
                return mLines[anIndex];
            }
            if (!isCrossing(anIndex))
            {
                return zero;
            }
            while (mHigherTerms[anIndex].size() < anOrder)
            {
                addSymbolicTerm(anIndex);
            }
            return mHigherTerms[anIndex][anOrder - 1];
        }

        /**@brief The coefficient of epsilon^anOrder of the Klein product of the hyperplane aPlane + epsilon aPerturbation (null: not
        perturbed) with the point aPoint*/
        auto getSymbolicValue(const P& aPlane, const P* aPerturbation, size_t aPoint, size_t anOrder) const
        {
            decltype(aPlane.dot(aPlane)) value(0);
            if (anOrder == 0 || isCrossing(aPoint))
            {
                value = aPlane.dot(getSymbolicTerm(aPoint, anOrder));
            }
            if (aPerturbation != nullptr && anOrder > 0 && (anOrder == 1 || isCrossing(aPoint)))
            {
                value = value + aPerturbation->dot(getSymbolicTerm(aPoint, anOrder - 1));
            }
            return value;
        }

        /**@brief The sign of that product, the one of its first coefficient that is not zero, from epsilon^anOrder up (the terms
        before are known to be zero). anOrder and aValue return this coefficient. 0, and MathSoS::cOrder + 1, when the product is
        zero: an incidence by construction.*/
        template<class S>
        int getSymbolicSign(const P& aPlane, const P* aPerturbation, size_t aPoint, size_t& anOrder, S& aValue) const
        {
            const size_t last = isCrossing(aPoint) ? MathSoS<P, S>::cOrder : 1;
            for (; anOrder <= last; anOrder++)
            {
                aValue = getSymbolicValue(aPlane, aPerturbation, aPoint, anOrder);
                const int sign = visilib::getExactSign(aValue);
                if (sign != 0)
                {
                    return sign;
                }
            }
            anOrder = MathSoS<P, S>::cOrder + 1;
            return 0;
        }

        /**@brief The sign of the quadric at the point aPoint: 0 for a real line by construction (see MathSoS::cQuadricOrder)*/
        template<class S>
        int getSymbolicQuadricSign(size_t aPoint) const
        {
            for (size_t order = 0; order <= (isCrossing(aPoint) ? MathSoS<P, S>::cQuadricOrder : 0); order++)
            {
                S value(0);
                for (size_t a = 0; 2 * a <= order; a++)
                {
                    const P& last = getSymbolicTerm(aPoint, order - a); // the longest first: it can move the others
                    const S product = getSymbolicTerm(aPoint, a).dot(last);
                    value = value + (2 * a == order ? product : S(product + product));
                }
                const int sign = visilib::getExactSign(value);
                if (sign != 0)
                {
                    return sign;
                }
            }
            return 0;
        }

        /**@brief Add the point where the edge from aNegative to aPositive crosses the perturbed hyperplane aPlane, with its side of
        the quadric.

        With s_n and s_p the products of the hyperplane with the two ends (negative and positive), it is
        (s_p v_n - s_n v_p) / (s_p - s_n): the weights are positive, the point is on the segment between the ends, and in the
        chart when they are, in every term of epsilon. Only the first term is computed here, from the first coefficients of s_n and s_p,
        anOrderN and aValueN, anOrderP and aValueP (see getSymbolicSign).*/
        template<class S>
        size_t addSymbolicCrossing(size_t aPlane, size_t aNegative, size_t aPositive, size_t anOrderN, const S& aValueN, size_t anOrderP, const S& aValueP, S aTolerance)
        {
            const size_t order = std::min(anOrderN, anOrderP);
            const S sn = anOrderN == order ? aValueN : S(0);
            const S sp = anOrderP == order ? aValueP : S(0);
            const S factor = S(1) / S(sp - sn);
            P point = P::Zero();
            if (anOrderP == order)
            {
                point += mLines[aNegative] * S(sp * factor);
            }
            if (anOrderN == order)
            {
                point -= mLines[aPositive] * S(sn * factor);
            }
            const size_t index = add(point, ON_BOUNDARY, false, aTolerance);
            mCrossings[index] = { aNegative, aPositive, aPlane, order };
            const int side = getSymbolicQuadricSign<S>(index);
            mQuadricRelativePositions[index] = side > 0 ? ON_POSITIVE_SIDE : (side < 0 ? ON_NEGATIVE_SIDE : ON_BOUNDARY);
            return index;
        }

        /**@brief The double approximation of the point anIndex, for the sign filter of the exact arithmetics (see
        MathSignFilter): computed with its first use, and kept until the point is removed by resize.*/
        const MathPlucker6d& getApproximation(size_t anIndex) const
        {
            if (!mHasApproximation[anIndex])
            {
                mApproximations[anIndex] = MathSignFilter::approximate(mLines[anIndex]);
                mHasApproximation[anIndex] = 1;
            }
            return mApproximations[anIndex];
        }

        /**@brief Whether two symbolic points are equal in every term of epsilon (see MathSoS::areEqual). Equal values are
        rounded to the same doubles: approximations that differ tell different points, without the exact values.*/
        template<class S>
        bool areSymbolicPointsEqual(size_t anIndex0, size_t anIndex1) const
        {
            if constexpr (MathHasSignFilter<S>::value)
            {
                const MathPlucker6d a = getApproximation(anIndex0);
                const MathPlucker6d b = getApproximation(anIndex1);
                const MathVector3d da = a.getDirection(), db = b.getDirection();
                const MathVector3d ma = a.getLocation(), mb = b.getLocation();
                if (da.x != db.x || da.y != db.y || da.z != db.z || ma.x != mb.x || ma.y != mb.y || ma.z != mb.z)
                {
                    return false;
                }
            }
            const size_t last = isCrossing(anIndex0) || isCrossing(anIndex1) ? MathSoS<P, S>::cPointOrder : 0;
            for (size_t order = 0; order <= last; order++)
            {
                if (!MathSoS<P, S>::isZero(getSymbolicTerm(anIndex0, order) - getSymbolicTerm(anIndex1, order)))
                {
                    return false;
                }
            }
            return true;
        }

        /**@brief Record the perturbation direction of the hyperplane anIndex*/
        void setPerturbation(size_t anIndex, const P& aPerturbation)
        {
            mPerturbations[anIndex] = aPerturbation;
            mHasPerturbation[anIndex] = 1;
        }

        /**@brief The perturbation direction of the hyperplane anIndex, null for a hyperplane that is not perturbed*/
        const P* getPerturbation(size_t anIndex) const
        {
            return mHasPerturbation[anIndex] ? &mPerturbations[anIndex] : nullptr;
        }

        /**@brief Whether the point anIndex is a line through two grid points, and which (see setInputLine)*/
        bool getInputLine(size_t anIndex, MathIntegerPoint& a, MathIntegerPoint& b) const
        {
            if (!mHasInputLine[anIndex])
            {
                return false;
            }
            a = mInputLines[anIndex][0];
            b = mInputLines[anIndex][1];
            return true;
        }

        /**@brief The exact sign of the Klein product of two points of the polyhedron that are both lines through grid points:
        +1, -1, or 0 when the lines are coplanar. Return false, leaving aSign, when one of them is not such a line.*/
        bool getExactSign(size_t aPlane, size_t aPoint, int& aSign) const
        {
            if (aPlane >= mHasInputLine.size() || aPoint >= mHasInputLine.size() || !mHasInputLine[aPlane] || !mHasInputLine[aPoint])
            {
                return false;
            }
            aSign = MathIntegerPredicates::kleinSign(mInputLines[aPlane][0], mInputLines[aPlane][1], mInputLines[aPoint][0], mInputLines[aPoint][1]);
            return true;
        }

        /**@brief Return the facet description of a point*/
        std::vector<size_t>& getFacetsDescription(size_t v)
        {
            return mFacetsDescription[v];
        }

        /** @brief The facets the two ends of an edge share at least: one less than the dimension of the cells. It is
        MathPluckerCellTraits::cCommonFacetsForEdge, or less when a source is a point or a segment (see
        PluckerPolytopeBuilder::addHullFacets).*/
        size_t getCommonFacetsForEdge() const { return mCommonFacetsForEdge; }
        void setCommonFacetsForEdge(size_t aCount) { mCommonFacetsForEdge = aCount; }

        /** @brief Whether the hyperplanes of someFacets meet in a single point of the space, so that two vertices lying on
        all of them are the same point, whatever the distance rounding left between them.

        In the space of all lines, a point is fixed by hyperplanes of rank 5: four hyperplanes in general position leave
        a line of points (the two transversals of four lines both lie on it), and the hyperplanes of edges in one plane
        of the scene, any line of that plane meets them all, can be many and still of rank 4. The rank is read in
        double, on the unit hyperplanes, against a relative threshold far above the rounding of their coordinates. In the
        families of real lines (a directional or a point light), the cells are polygons of a screen, on which two
        hyperplanes fix a point: equal descriptions are one point there, as the screen cells are built.*/
        bool fixesPoint(const std::vector<size_t>& someFacets) const
        {
            if constexpr (MathPluckerCellTraits<P>::cAllLinesReal)
            {
                return true;
            }
            else
            {
                MathPlucker6d point;
                return getCommonPoint(someFacets, point);
            }
        }

        /** @brief fixesPoint(someFacets), for hyperplanes the points aVertex0 and aVertex1 lie on: the same answer, most often
        without the singular values.

        On an orthonormal basis of the plane of R6 through the two points, the norm of the matrix of the unit hyperplanes
        bounds its fifth singular value. Below cRankThreshold (the largest singular value is at least one), the
        hyperplanes hold the line of the two points, and fix none: this is what an edge of a cell looks like.*/
        bool fixesPoint(const std::vector<size_t>& someFacets, size_t aVertex0, size_t aVertex1) const
        {
            if constexpr (MathPluckerCellTraits<P>::cAllLinesReal)
            {
                return true;
            }
            else
            {
                auto dot = [](const MathPlucker6d& a, const MathPlucker6d& b)
                {
                    return a.getDirection().dot(b.getDirection()) + a.getLocation().dot(b.getLocation());
                };
                const MathPlucker6d p = convert<MathPlucker6d>(mLines[aVertex0]);
                const MathPlucker6d q = convert<MathPlucker6d>(mLines[aVertex1]);
                const double pp = dot(p, p);
                const double projection = dot(p, q) / pp;
                const MathVector3d d = q.getDirection() - p.getDirection() * projection; // the part of q normal to p
                const MathVector3d m = q.getLocation() - p.getLocation() * projection;
                const double uu = d.dot(d) + m.dot(m);
                double sum = 0.0;
                for (size_t f : someFacets)
                {
                    const MathPlucker6d h = convert<MathPlucker6d>(mLines[f]);
                    const double onP = h.dot(p);
                    const double onU = h.getLocation().dot(d) + h.getDirection().dot(m);
                    sum += (onP * onP / pp + onU * onU / uu) / dot(h, h);
                }
                if (sum < 0.25 * cRankThreshold * cRankThreshold) // false when a division by zero left no number
                {
                    return false;
                }
                return fixesPoint(someFacets);
            }
        }

        /** @brief The point the hyperplanes of someFacets meet in, in double, when they fix one (see fixesPoint): the right
        singular vector of their matrix for its smallest singular value, a point of the projective space: its scale and
        its sign are arbitrary. On hyperplanes
        that do not quite agree (the descriptions of copies of a point merged together), it is the least squares point,
        the one of smallest residual over all of them. They fix a point when the matrix has rank 5: its fifth singular
        value is above cRankThreshold times the first, and its sixth below (rank 6, no point lies on all of them). False
        otherwise. In the space of all lines only.

        The singular values are those of MathArithmetic::getSingularValueDecomposition, accurate for the small ones.*/
        bool getCommonPoint(const std::vector<size_t>& someFacets, MathPlucker6d& aPoint) const
        {
            // the columns of the matrix whose rows h are such that h . x is the Klein form of the hyperplane h and the
            // point x (x as direction then location): (location, direction), each row of unit norm
            const size_t n = someFacets.size();
            if (n < 5)
            {
                return false;
            }
            std::vector<std::array<double, 6>> rows;
            rows.reserve(n);
            for (size_t f : someFacets)
            {
                const MathPlucker6d h = convert<MathPlucker6d>(mLines[f]);
                std::array<double, 6> row = { h.getLocation().x, h.getLocation().y, h.getLocation().z, h.getDirection().x, h.getDirection().y, h.getDirection().z };
                double norm = 0.0;
                for (double c : row) norm += c * c;
                norm = std::sqrt(norm);
                if (!(norm > 0.0)) continue;
                for (double& c : row) c /= norm;
                rows.push_back(row);
            }
            const size_t m = rows.size();
            if (m < 5)
            {
                return false;
            }

            std::array<std::array<double, 6>, 6> V;
            std::array<double, 6> sigma;
            MathArithmetic<double>::getSingularValueDecomposition<6>(rows, V, sigma);
            const double largest = sigma[0];
            if (!(largest > 0.0) || !(sigma[4] > cRankThreshold * largest) || sigma[5] > cRankThreshold * largest)
            {
                return false; // rank below 5 (a line of points or more), or 6 (no common point)
            }
            // a point of the projective space: the column of V as it is (unit, V being a product of rotations)
            aPoint = MathPlucker6d(V[0][5], V[1][5], V[2][5], V[3][5], V[4][5], V[5][5]);
            return true;
        }

        /** @brief Move the point anIndex to aPoint, with its position aPosition to the quadric: the same point, better
        placed (see PluckerPolytope::removeCollapsedEdges). Its cached sides and approximation are dropped.*/
        void movePoint(size_t anIndex, const P& aPoint, GeometryPositionType aPosition)
        {
            mLines[anIndex] = aPoint;
            mQuadricRelativePositions[anIndex] = aPosition;
            mHasApproximation[anIndex] = 0;
            mSerials[anIndex] = mNextSerial++;
            mSideCache[anIndex].clear();
            mDescriptionVersions[anIndex] = ++mDescriptionVersion;
        }

        /** @brief Add a facet (index of an hyperplane) to the combinatorial description of a vertex

        @param aVertice: the index of the vertex
        @param aFace: the index of the facet (index of the hyperplane in mLines)
        */
        void addToFacetsDescription(size_t aVertice, size_t aFace);

        /** @brief Initialize the combinatorial description of a vertex

        @param aVerticeDestination: the index of the vertex
        @param source: the list of facets (index of hyperplane in mLines)
        */
        void initFacetsDescription(size_t aVerticeDestination, const std::vector<size_t> & source);

        /** @brief Replace the combinatorial description of a vertex by someFacets, sorted and without repetition (a merge of
        vertices, see PluckerPolytope::removeCollapsedEdges; initFacetsDescription appends).*/
        void setFacetsDescription(size_t aVertex, const std::vector<size_t>& someFacets)
        {
            std::vector<size_t>& facets = getFacetsDescription(aVertex);
            facets = someFacets;
            std::sort(facets.begin(), facets.end());
            facets.erase(std::unique(facets.begin(), facets.end()), facets.end());
            mDescriptionVersions[aVertex] = ++mDescriptionVersion;
        }


        /** @brief Check the combinatorial description of a vertex defined at the intersection of an edge and an hyperplane

        The combinatorial description of the edge is computed by performing the intersection of the facet description of its two vertices.

        @param aVerticeDestination: the index of the new vertex
        @param aVerticeSource1: the first vertex index of the edge
        @param aVerticeSource2: the second vertex index of the edge
        @param aReplacement: the index of the splitting hyperplane
        */
        bool checkFacetsDescription(size_t aVerticeDestination, size_t aVerticeSource1, size_t aVerticeSource2, size_t aReplacement);

        /** @brief Return true if the container contains another line with the same facet description*/
        bool containsOtherLinesWithSameFacetsDescription(size_t duplicatedLine) const;

        void resize(size_t size);

        /** @brief The side of the point aVertex of the hyperplane aPlane, when it has been recorded with setCachedSide:
        write it to aPosition and return true.

        The side of a vertex of a hyperplane is asked again and again, by every cell that holds them both (see
        PluckerPolytope::getCellFacets), and in an exact arithmetic each answer can cost the exact value of the vertex.
        The points of the polyhedron never change: the side is recorded once. The entries are keyed by the serial
        numbers of the points, which are never reused, so that a point removed by resize leaves no stale entry.*/
        bool getCachedSide(size_t aVertex, size_t aPlane, GeometryPositionType& aPosition) const
        {
            const unsigned long long serial = mSerials[aPlane];
            for (const auto& entry : mSideCache[aVertex])
            {
                if (entry.first == serial)
                {
                    aPosition = GeometryPositionType(entry.second);
                    return true;
                }
            }
            return false;
        }

        /** @brief Record the side of the point aVertex of the hyperplane aPlane (see getCachedSide).*/
        void setCachedSide(size_t aVertex, size_t aPlane, GeometryPositionType aPosition)
        {
            mSideCache[aVertex].push_back(std::make_pair(mSerials[aPlane], static_cast<signed char>(aPosition)));
        }

        /** @brief A number that changes whenever the facet description of an existing point changes, or points are
        removed: what was derived from the facet descriptions of a cell (its facets, its representative line, see
        PluckerPolytope) is valid while it does not change.*/
        unsigned long long getDescriptionVersion() const
        {
            return mDescriptionVersion;
        }

        /** @brief The version of the descriptions (see getDescriptionVersion) when the one of the vertex aVertex last changed,
        or when the vertex was added.*/
        unsigned long long getDescriptionVersion(size_t aVertex) const
        {
            return mDescriptionVersions[aVertex];
        }

    private:
        static constexpr size_t cNoPoint = static_cast<size_t>(-1);

        /** @brief A point where an edge crosses a perturbed hyperplane (see addSymbolicCrossing). Its ends and its hyperplane come before
        it in the polyhedron: they are there as long as it is (see resize).*/
        struct Crossing
        {
            size_t mNegative = cNoPoint;
            size_t mPositive = cNoPoint;
            size_t mPlane = cNoPoint;
            size_t mOrder = 0;       /**< @brief The order of the first term of the products of the hyperplane with the ends*/
        };

        bool isCrossing(size_t anIndex) const { return mCrossings[anIndex].mNegative != cNoPoint; }

        /** @brief Compute one term more of the crossing anIndex: the series of addSymbolicCrossing divided term by term. The division by
        a series that starts at epsilon^mOrder asks for as many terms more of the ends.*/
        void addSymbolicTerm(size_t anIndex) const
        {
            typedef decltype(mLines[0].dot(mLines[0])) S;
            const Crossing& crossing = mCrossings[anIndex];
            const size_t k = mHigherTerms[anIndex].size() + 1;
            const size_t last = k + crossing.mOrder;
            // the longest first: the terms are not moved any more below
            getSymbolicTerm(crossing.mNegative, last);
            getSymbolicTerm(crossing.mPositive, last);
            const P& plane = mLines[crossing.mPlane];
            const P* perturbation = getPerturbation(crossing.mPlane);
            P term = P::Zero();
            S first(0);
            for (size_t a = crossing.mOrder; a <= last; a++)
            {
                const S sn = getSymbolicValue(plane, perturbation, crossing.mNegative, a);
                const S sp = getSymbolicValue(plane, perturbation, crossing.mPositive, a);
                const S weight = sp - sn;
                if (visilib::getExactSign(sp) != 0)
                {
                    term += getSymbolicTerm(crossing.mNegative, last - a) * sp;
                }
                if (visilib::getExactSign(sn) != 0)
                {
                    term -= getSymbolicTerm(crossing.mPositive, last - a) * sn;
                }
                if (a == crossing.mOrder)
                {
                    first = weight;
                }
                else if (visilib::getExactSign(weight) != 0)
                {
                    term -= getSymbolicTerm(anIndex, last - a) * weight;
                }
            }
            mHigherTerms[anIndex].push_back(term * S(S(1) / first));
        }

        /**@brief Check that the vertex has a valid facet description

        The check verify that the facet description is sorted
        */
        bool isValid(size_t aVertice);

        std::vector<P> mLines;                                        /** < @brief The list of Plucker points (Plucker vertices and hyperplanes). */
        size_t mCommonFacetsForEdge = MathPluckerCellTraits<P>::cCommonFacetsForEdge; /** < @brief See getCommonFacetsForEdge*/
        static constexpr double cRankThreshold = 1e-6;                /** < @brief A singular value below it, relative to the largest, on unit hyperplanes, adds no rank (see getCommonPoint)*/
        std::vector<GeometryPositionType> mQuadricRelativePositions;  /** < @brief The relative position of the Plucker point relative to the Plucker quadric*/
        std::vector<bool> mNormalizations;                            /** < @brief The normalization status of each Plucker point*/
        std::vector<std::array<MathIntegerPoint, 2>> mInputLines;     /** < @brief The grid points of each point that is a line through two of them*/
        std::vector<char> mHasInputLine;                              /** < @brief Whether each point is a line through two grid points*/
        std::vector<size_t> mSplittingHyperplanes;                    /** < @brief The hyperplanes added with addSplittingHyperplane*/
        bool mIsSymbolic = false;                                     /** < @brief Whether the points carry their symbolic perturbation*/
        mutable std::vector<std::vector<P>> mHigherTerms;             /** < @brief The terms of epsilon of each point beyond the stored one, as far as they were asked (see getSymbolicTerm)*/
        std::vector<Crossing> mCrossings;                             /** < @brief How each point was built by a symbolic split*/
        std::vector<unsigned long long> mSerials;                     /** < @brief The serial number of each point, never reused (see getCachedSide)*/
        unsigned long long mNextSerial = 0;                           /** < @brief The serial number of the next point*/
        std::vector<std::vector<std::pair<unsigned long long, signed char>>> mSideCache; /** < @brief The sides of each point of the hyperplanes, by their serial number*/
        unsigned long long mDescriptionVersion = 0;                   /** < @brief See getDescriptionVersion*/
        std::vector<unsigned long long> mDescriptionVersions;         /** < @brief The version of the last change of each point (see getDescriptionVersion)*/
        mutable std::vector<MathPlucker6d> mApproximations;           /** < @brief The double approximation of each point, once asked (see getApproximation)*/
        mutable std::vector<char> mHasApproximation;                  /** < @brief Whether the approximation of each point has been computed*/
        std::vector<P> mPerturbations;                                /** < @brief The perturbation direction of each perturbed hyperplane*/
        std::vector<char> mHasPerturbation;                           /** < @brief Whether each hyperplane is perturbed*/
        std::vector<std::vector<size_t> > mFacetsDescription;          /** < @brief The facet description (list of all the hyperplanes intersecting at that point) of each Plucker point mLines*/
    };

    template<class P>
    template<class S>
    size_t PluckerPolyhedron<P>::add(const P& aLine, GeometryPositionType aPosition, bool aNormalization, S tolerance)
    {
        V_ASSERT(!aLine.isZero(tolerance));
        V_ASSERT(!aNormalization || MathPredicates::isNormalized(aLine, tolerance));
        mLines.push_back(aLine);
        mQuadricRelativePositions.push_back(aPosition);
        mNormalizations.push_back(aNormalization);
        mFacetsDescription.push_back(std::vector<size_t>());
        mInputLines.push_back({ MathIntegerPoint{ 0, 0, 0 }, MathIntegerPoint{ 0, 0, 0 } });
        mHasInputLine.push_back(0);
        mHigherTerms.push_back(std::vector<P>());
        mCrossings.push_back(Crossing());
        mSerials.push_back(mNextSerial++);
        mDescriptionVersions.push_back(mDescriptionVersion);
        mSideCache.push_back(std::vector<std::pair<unsigned long long, signed char>>());
        mApproximations.push_back(MathPlucker6d::Zero());
        mHasApproximation.push_back(0);
        mPerturbations.push_back(aLine);
        mHasPerturbation.push_back(0);
        return mLines.size() - 1;
    }

    template<class P>
    template<class S>
    size_t PluckerPolyhedron<P>::addSplittingHyperplane(const P& aLine, bool aNormalization, S tolerance)
    {
#ifndef NDEBUG
        for (size_t index : mSplittingHyperplanes)
        {
            V_ASSERT(MathPredicates::getProportionality(mLines[index], aLine, tolerance) == 0);
        }
#endif
        const size_t index = add(aLine, ON_BOUNDARY, aNormalization, tolerance);
        mSplittingHyperplanes.push_back(index);
        return index;
    }

    template<class P>
    void PluckerPolyhedron<P>::resize(size_t size)
    {
        mSplittingHyperplanes.erase(std::remove_if(mSplittingHyperplanes.begin(), mSplittingHyperplanes.end(),
                                                   [size](size_t index) { return index >= size; }),
                                    mSplittingHyperplanes.end());
        mLines.resize(size);
        mInputLines.resize(size);
        mHasInputLine.resize(size);
        mHigherTerms.resize(size);
        mCrossings.resize(size);
        while (mSerials.size() < size)
        {
            mSerials.push_back(mNextSerial++);
        }
        mSerials.resize(size);
        mDescriptionVersions.resize(size, mDescriptionVersion);
        mSideCache.resize(size);
        mDescriptionVersion++;
        mApproximations.resize(size, MathPlucker6d::Zero());
        mHasApproximation.resize(size, 0);
        mPerturbations.resize(size);
        mHasPerturbation.resize(size);
        mQuadricRelativePositions.resize(size);
        mNormalizations.resize(size);
        mFacetsDescription.resize(size);
    }

    template<class P>
    PluckerPolyhedron<P>::PluckerPolyhedron()
    {
    }

    template<class P>
    PluckerPolyhedron<P>::~PluckerPolyhedron()
    {
    }

    template<class P>
    void PluckerPolyhedron<P>::addToFacetsDescription(size_t aVertice, size_t aFace)
    {
        V_ASSERT(isValid(aVertice));
        mDescriptionVersions[aVertice] = ++mDescriptionVersion;

        size_t length = mFacetsDescription[aVertice].size();

        mFacetsDescription[aVertice].resize(length + 1);
        size_t i = length;

        for (; i > 0 && mFacetsDescription[aVertice][i - 1] > aFace; --i)
        {
            mFacetsDescription[aVertice][i] = mFacetsDescription[aVertice][i - 1];
        }
        mFacetsDescription[aVertice][i] = aFace;

        V_ASSERT(isValid(aVertice));
    }

    template<class P>
    void PluckerPolyhedron<P>::initFacetsDescription(size_t aVerticeDestination, const std::vector<size_t> & source)
    {
        //V_ASSERT(mFacetsDescription.size() == aVerticeDestination);

        // a Source is sortded in place, so it can be modified by the function
        std::vector<size_t>& facets = getFacetsDescription(aVerticeDestination);
        for (size_t i = 0; i < source.size(); i++)
        {
            facets.push_back(source[i]);
        }
        std::sort(facets.begin(), facets.end());

        V_ASSERT(isValid(aVerticeDestination));
    }

    template<class P>
    bool PluckerPolyhedron<P>::checkFacetsDescription(size_t aVerticeDestination, size_t aVerticeSource1, size_t aVerticeSource2, size_t aReplacement)
    {
        if (aVerticeDestination >= mFacetsDescription.size())
        {
            return false;
        }

        // sanity checks
        if (!MathCombinatorial::haveAtLeastNCommonFacets(getFacetsDescription(aVerticeSource1), getFacetsDescription(aVerticeSource2), getCommonFacetsForEdge()))
            return false;

#ifdef FULL_VALIDITY_CHECK
        if (containsOtherLinesWithSameFacetsDescription(aVerticeDestination))
            return false;
#endif
        if (!isValid(aVerticeDestination))
            return false;
        if (!isValid(aVerticeSource1))
            return false;
        if (!isValid(aVerticeSource2))
            return false;
        if (!MathCombinatorial::haveAtLeastNCommonFacets(getFacetsDescription(aVerticeSource1), getFacetsDescription(aVerticeDestination), getCommonFacetsForEdge()))
            return false;
        if (!MathCombinatorial::haveAtLeastNCommonFacets(getFacetsDescription(aVerticeSource2), getFacetsDescription(aVerticeDestination), getCommonFacetsForEdge()))
            return false;
        return true;
    }

    template<class P>
    bool PluckerPolyhedron<P>::isValid(size_t aVertice)
    {
        std::vector<size_t>& facets = getFacetsDescription(aVertice);
        return std::is_sorted(facets.begin(), facets.end());
    }

    template<class P>
    bool PluckerPolyhedron<P>::containsOtherLinesWithSameFacetsDescription(size_t aVerticeDestination) const
    {
        const std::vector<size_t>& source = mFacetsDescription[aVerticeDestination];
        for (size_t i = 0; i < getLinesCount(); i++)
        {
            if (i != aVerticeDestination)
            {
                const std::vector<size_t>& facets = mFacetsDescription[i];
                if (source.size() == facets.size() && std::equal(source.begin(), source.end(), facets.begin()))
                    return true;
            }
        }
        return false;
    }
}
