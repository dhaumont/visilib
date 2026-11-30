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

        /**@brief Add a hyperplane, or return the hyperplane already added with addHyperplane that carries the same line
        (proportional, see MathPredicates::getProportionality).

        A mesh edge seen from two silhouettes, or the collinear pieces of a subdivided side, carry the same line: added
        twice, it would be two hyperplanes of the same plane, and a vertex lying on one would only be found on the other
        by the numerical test, if at all. Merged, the incidence is known from the facet descriptions.
        @param anOrientation: +1 when the returned hyperplane has the orientation of aLine, -1 when it is opposite
        @param hasMerged: whether an existing hyperplane was returned
        */
        template<class S> size_t addHyperplane(const P& aLine, bool aNormalization, S tolerance, int& anOrientation, bool& hasMerged);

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

        /**@brief The symbolic point anIndex: the stored point and the higher terms of its perturbation*/
        MathSymbolicPoint<P> getSymbolicPoint(size_t anIndex) const
        {
            MathSymbolicPoint<P> result(mLines[anIndex]);
            result.c.insert(result.c.end(), mHigherTerms[anIndex].begin(), mHigherTerms[anIndex].end());
            return result;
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

        /**@brief Record the higher terms of the symbolic point anIndex (its leading term is the stored point)*/
        void setSymbolicPoint(size_t anIndex, const MathSymbolicPoint<P>& aPoint)
        {
            mHigherTerms[anIndex].assign(aPoint.c.begin() + 1, aPoint.c.end());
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

        /** @brief The point the hyperplanes of someFacets meet in, in double, when they fix one (see fixesPoint): the null
        vector of their matrix, of unit norm, its sign arbitrary. False when they do not fix a point. In the space of all
        lines only.*/
        bool getCommonPoint(const std::vector<size_t>& someFacets, MathPlucker6d& aPoint) const
        {
            // the rows h such that h . x is the Klein form of the hyperplane h and the point x: (location, direction)
            std::vector<std::array<double, 6>> rows;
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
            // Gaussian elimination with partial pivoting, to the reduced row echelon form
            std::array<int, 6> pivotRow = { -1, -1, -1, -1, -1, -1 };
            size_t rank = 0;
            for (size_t column = 0; column < 6 && rank < rows.size(); column++)
            {
                size_t pivot = rank;
                for (size_t r = rank + 1; r < rows.size(); r++)
                {
                    if (std::fabs(rows[r][column]) > std::fabs(rows[pivot][column])) pivot = r;
                }
                if (std::fabs(rows[pivot][column]) <= cRankThreshold) continue;
                std::swap(rows[pivot], rows[rank]);
                const double inverse = 1.0 / rows[rank][column];
                for (size_t c = 0; c < 6; c++) rows[rank][c] *= inverse;
                for (size_t r = 0; r < rows.size(); r++)
                {
                    if (r == rank) continue;
                    const double factor = rows[r][column];
                    if (factor == 0.0) continue;
                    for (size_t c = 0; c < 6; c++) rows[r][c] -= factor * rows[rank][c];
                }
                pivotRow[column] = int(rank);
                rank++;
            }
            if (rank < 5)
            {
                return false;
            }
            // the free column is 1, each pivot variable is minus its row's entry in the free column
            size_t free = 0;
            while (free < 6 && pivotRow[free] >= 0) free++;
            if (free == 6)
            {
                return false; // rank 6: no point lies on all of them
            }
            std::array<double, 6> x = { 0, 0, 0, 0, 0, 0 };
            x[free] = 1.0;
            for (size_t c = 0; c < 6; c++)
            {
                if (pivotRow[c] >= 0) x[c] = -rows[pivotRow[c]][free];
            }
            double norm = 0.0;
            for (double c : x) norm += c * c;
            norm = std::sqrt(norm);
            aPoint = MathPlucker6d(x[0] / norm, x[1] / norm, x[2] / norm, x[3] / norm, x[4] / norm, x[5] / norm);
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
            mDescriptionVersion++;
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
            mDescriptionVersion++;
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

    private:
        /**@brief Check that the vertex has a valid facet description

        The check verify that the facet description is sorted
        */
        bool isValid(size_t aVertice);

        std::vector<P> mLines;                                        /** < @brief The list of Plucker points (Plucker vertices and hyperplanes). */
        static constexpr double cRankThreshold = 1e-6;                /** < @brief A pivot below it, on unit hyperplanes, adds no rank (see fixesPoint)*/
        std::vector<GeometryPositionType> mQuadricRelativePositions;  /** < @brief The relative position of the Plucker point relative to the Plucker quadric*/
        std::vector<bool> mNormalizations;                            /** < @brief The normalization status of each Plucker point*/
        std::vector<std::array<MathIntegerPoint, 2>> mInputLines;     /** < @brief The grid points of each point that is a line through two of them*/
        std::vector<char> mHasInputLine;                              /** < @brief Whether each point is a line through two grid points*/
        std::vector<size_t> mMergeableHyperplanes;
        bool mIsSymbolic = false;                                     /** < @brief Whether the points carry their symbolic perturbation*/
        std::vector<std::vector<P>> mHigherTerms;                     /** < @brief The terms of epsilon of each point beyond the stored one*/
        std::vector<unsigned long long> mSerials;                     /** < @brief The serial number of each point, never reused (see getCachedSide)*/
        unsigned long long mNextSerial = 0;                           /** < @brief The serial number of the next point*/
        std::vector<std::vector<std::pair<unsigned long long, signed char>>> mSideCache; /** < @brief The sides of each point of the hyperplanes, by their serial number*/
        unsigned long long mDescriptionVersion = 0;                   /** < @brief See getDescriptionVersion*/
        mutable std::vector<MathPlucker6d> mApproximations;           /** < @brief The double approximation of each point, once asked (see getApproximation)*/
        mutable std::vector<char> mHasApproximation;                  /** < @brief Whether the approximation of each point has been computed*/
        std::vector<P> mPerturbations;                                /** < @brief The perturbation direction of each perturbed hyperplane*/
        std::vector<char> mHasPerturbation;                           /** < @brief Whether each hyperplane is perturbed*/                    /** < @brief The hyperplanes added with addHyperplane, candidates for a merge*/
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
        mSerials.push_back(mNextSerial++);
        mSideCache.push_back(std::vector<std::pair<unsigned long long, signed char>>());
        mApproximations.push_back(MathPlucker6d::Zero());
        mHasApproximation.push_back(0);
        mPerturbations.push_back(aLine);
        mHasPerturbation.push_back(0);
        return mLines.size() - 1;
    }

    template<class P>
    template<class S>
    size_t PluckerPolyhedron<P>::addHyperplane(const P& aLine, bool aNormalization, S tolerance, int& anOrientation, bool& hasMerged)
    {
        for (size_t index : mMergeableHyperplanes)
        {
            const int orientation = MathPredicates::getProportionality(mLines[index], aLine, tolerance);
            if (orientation != 0)
            {
                anOrientation = orientation;
                hasMerged = true;
                return index;
            }
        }
        const size_t index = add(aLine, ON_BOUNDARY, aNormalization, tolerance);
        mMergeableHyperplanes.push_back(index);
        anOrientation = 1;
        hasMerged = false;
        return index;
    }

    template<class P>
    void PluckerPolyhedron<P>::resize(size_t size)
    {
        // the hyperplanes removed with the points are no longer candidates for a merge
        mMergeableHyperplanes.erase(std::remove_if(mMergeableHyperplanes.begin(), mMergeableHyperplanes.end(),
                                                   [size](size_t index) { return index >= size; }),
                                    mMergeableHyperplanes.end());
        mLines.resize(size);
        mInputLines.resize(size);
        mHasInputLine.resize(size);
        mHigherTerms.resize(size);
        while (mSerials.size() < size)
        {
            mSerials.push_back(mNextSerial++);
        }
        mSerials.resize(size);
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
        mDescriptionVersion++;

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
        if (!MathCombinatorial::haveAtLeastNCommonFacets(getFacetsDescription(aVerticeSource1), getFacetsDescription(aVerticeSource2), MathPluckerCellTraits<P>::cCommonFacetsForEdge))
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
        if (!MathCombinatorial::haveAtLeastNCommonFacets(getFacetsDescription(aVerticeSource1), getFacetsDescription(aVerticeDestination), MathPluckerCellTraits<P>::cCommonFacetsForEdge))
            return false;
        if (!MathCombinatorial::haveAtLeastNCommonFacets(getFacetsDescription(aVerticeSource2), getFacetsDescription(aVerticeDestination), MathPluckerCellTraits<P>::cCommonFacetsForEdge))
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
