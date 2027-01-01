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
#include <vector>

#include "helper_index_table.h"
#include "math_arithmetic.h"
#include "math_predicates.h"
#include "math_vector_3.h"

namespace visilib
{
    /** @brief The lines of the silhouette edges of a query: every edge of the mesh on the same 3D line, whatever its
    occluder, shares one line and, once the CSG needs it, one hyperplane.

    Two segments are on the same line when their hyperplanes are proportional (MathPredicates::getProportionality,
    the test PluckerPolyhedron made when it merged the hyperplanes as they were added). The candidates are found by a
    hash of the line: its unit direction and its point nearest the origin, quantized in cells far larger than the
    differences the test accepts. A key near the boundary of a cell probes the neighbour cell too, and the direction is
    probed both ways: no pair the test accepts is missed.*/
    template <class P, class S>
    class SilhouetteLineTable
    {
    public:
        /** @brief A line*/
        struct Line
        {
            P mPlucker;                 /**< @brief The hyperplane of the first segment of the line, normalized: the orientation of the line*/
            MathVector3d mStart;        /**< @brief The first segment of the line: its hyperplane is built from it, oriented as the line*/
            MathVector3d mEnd;
            size_t mHyperPlaneIndex;    /**< @brief The hyperplane of the line in the polyhedron of the query, 0 until it is created*/
            int mHyperPlaneSign;        /**< @brief The orientation of that hyperplane relative to the line*/
            size_t mSegmentCount;       /**< @brief The number of segments found on the line*/
        };

        SilhouetteLineTable()
            : mDirectionCell(1.0),
            mPositionCell(1.0),
            mMargin(0.25)
        {
        }

        /** @brief Empty the table, for segments of coordinates up to aRadius and the tolerance aTolerance of the
        predicates. The cells are four times the largest difference getProportionality accepts between two lines.*/
        void reset(double aRadius, double aTolerance)
        {
            mLines.clear();
            mNext.clear();
            mLast.clear();
            mBuckets.clear();
            const double radius = std::max(1.0, aRadius);
            const double tolerance = std::fabs(aTolerance);
            /* Two lines of unit directions u, v and points nearest the origin p, q are proportional to the tolerance t
            when every minor of their Plucker coordinates is at most t times the product of their largest coordinates,
            both below R = max(1, |p|, |q|): the sine of their angle is then below sqrt(3) t R^2, and their distance
            below 3 t R^2. Their points nearest the origin are apart by that distance plus the angle times R. */
            const double angle = 8.0 * tolerance * radius * radius;
            const double distance = angle * (1.0 + radius);
            mDirectionCell = std::max(angle / mMargin, 1e-9);
            mPositionCell = std::max(distance / mMargin, 1e-9 * radius);
        }

        /** @brief The line of the segment from a to b, of hyperplane aPlucker (normalized as the hyperplanes of the
        query), added when the table has none. anOrientation is the orientation of the segment relative to the line.*/
        size_t findOrAdd(const MathVector3d& a, const MathVector3d& b, const P& aPlucker, S aTolerance, int& anOrientation)
        {
            MathVector3d direction = b - a;
            const double length = direction.getNorm();
            if (!(length > 0.0))
            {
                // a segment of no length has no line to share
                anOrientation = 1;
                return addLine(aPlucker, a, b);
            }
            direction = direction * (1.0 / length);
            const MathVector3d nearest = a - direction * a.dot(direction);

            for (int way = 0; way < 2; way++)
            {
                const MathVector3d d = way == 0 ? direction : direction * -1.0;
                const double coordinates[6] = { d.x / mDirectionCell, d.y / mDirectionCell, d.z / mDirectionCell,
                                                nearest.x / mPositionCell, nearest.y / mPositionCell, nearest.z / mPositionCell };
                int64_t cells[6];
                int neighbours[6];
                int shiftable = 0;   // the coordinates near a boundary of the cell, as bits
                for (int i = 0; i < 6; i++)
                {
                    const double cell = std::floor(coordinates[i]);
                    const double fraction = coordinates[i] - cell;
                    cells[i] = static_cast<int64_t>(cell);
                    neighbours[i] = fraction < mMargin ? -1 : (fraction > 1.0 - mMargin ? 1 : 0);
                    shiftable |= neighbours[i] != 0 ? 1 << i : 0;
                }
                // the cell of the key, and its neighbours along the coordinates near a boundary of the cell
                int combination = 0;
                do
                {
                    int64_t probe[6];
                    for (int i = 0; i < 6; i++)
                    {
                        probe[i] = cells[i] + ((combination >> i) & 1 ? neighbours[i] : 0);
                    }
                    for (uint32_t line = mBuckets.find(getHash(probe)); line != HelperIndexTable::cNone; line = mNext[line])
                    {
                        const int orientation = MathPredicates::getProportionality(mLines[line].mPlucker, aPlucker, aTolerance);
                        if (orientation != 0)
                        {
                            anOrientation = orientation;
                            mLines[line].mSegmentCount++;
                            return line;
                        }
                    }
                    combination = (combination - shiftable) & shiftable;   // the next subset of these bits, 0 after the last
                }
                while (combination != 0);
            }

            const double coordinates[6] = { direction.x / mDirectionCell, direction.y / mDirectionCell, direction.z / mDirectionCell,
                                            nearest.x / mPositionCell, nearest.y / mPositionCell, nearest.z / mPositionCell };
            int64_t cells[6];
            for (int i = 0; i < 6; i++)
            {
                cells[i] = static_cast<int64_t>(std::floor(coordinates[i]));
            }
            anOrientation = 1;
            const size_t line = addLine(aPlucker, a, b);
            // after the other lines of the cell
            const uint32_t first = mBuckets.insert(getHash(cells), uint32_t(line));
            if (first != line)
            {
                mNext[mLast[first]] = uint32_t(line);
            }
            mLast[first] = uint32_t(line);
            return line;
        }

        /** @brief The line anIndex*/
        Line& getLine(size_t anIndex) { return mLines[anIndex]; }

        const Line& getLine(size_t anIndex) const { return mLines[anIndex]; }

        /** @brief The number of lines*/
        size_t getLineCount() const { return mLines.size(); }

    private:
        size_t addLine(const P& aPlucker, const MathVector3d& a, const MathVector3d& b)
        {
            mLines.push_back(Line{ aPlucker, a, b, 0, 1, 1 });
            mNext.push_back(HelperIndexTable::cNone);
            mLast.push_back(HelperIndexTable::cNone);
            return mLines.size() - 1;
        }

        static uint64_t getHash(const int64_t someCells[6])
        {
            uint64_t hash = 1469598103934665603ULL;
            for (int i = 0; i < 6; i++)
            {
                hash ^= static_cast<uint64_t>(someCells[i]) + 0x9e3779b97f4a7c15ULL + (hash << 6) + (hash >> 2);
            }
            return hash;
        }

        std::vector<Line> mLines;                                   /**< @brief The lines*/
        HelperIndexTable mBuckets;                                  /**< @brief The first line of a cell of the hash*/
        std::vector<uint32_t> mNext;                                /**< @brief By line, the next one of its cell, cNone after the last*/
        std::vector<uint32_t> mLast;                                /**< @brief By line, for the first of a cell: the last one of the cell*/
        double mDirectionCell;                                      /**< @brief The size of a cell along a coordinate of the unit direction*/
        double mPositionCell;                                       /**< @brief The size of a cell along a coordinate of the nearest point*/
        const double mMargin;                                       /**< @brief The part of a cell, at each of its ends, whose keys probe the neighbour cell too*/
    };
}
