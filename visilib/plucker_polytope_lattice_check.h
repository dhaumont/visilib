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
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "geometry_position_type.h"
#include "helper_statistic_collector.h"
#include "math_combinatorial.h"
#include "math_geometry.h"
#include "math_linear_program.h"
#include "math_plucker_traits.h"
#include "math_predicates.h"
#include "math_sos.h"
#include "plucker_polyhedron.h"
#include "plucker_polytope.h"

namespace visilib
{
    /** @brief The switch of the lattice check (PluckerPolytopeLatticeChecker), and the totals of the program.

    The environment variable VISILIB_CHECK_LATTICE turns it on, in release as in debug: unset, empty or 0 is off (the
    default), a number n checks every n-th split of a query, anything else every split. It is read once, at the first query. When the
    program ends, the totals of all its queries are written on the error output. VISILIB_CHECK_LATTICE_FILE names a file
    that gets one JSON object per line for each inconsistent cell, appended.*/
    class PluckerLatticeCheckSwitch
    {
    public:
        static bool isEnabled()
        {
            return getPeriod() > 0;
        }

        /** @brief One split in how many is checked, 0 when the check is off*/
        static size_t getPeriod()
        {
            static const size_t period = []()
            {
                const char* value = std::getenv("VISILIB_CHECK_LATTICE");
                return value == nullptr ? size_t(0) : parsePeriod(value);
            }();
            return period;
        }

        /** @brief The period a value of the variable stands for (see PluckerLatticeCheckSwitch)*/
        static size_t parsePeriod(const std::string& aValue)
        {
            if (aValue.empty())
            {
                return 0;
            }
            if (aValue.find_first_not_of("0123456789") != std::string::npos)
            {
                return 1;
            }
            return size_t(std::strtoull(aValue.c_str(), nullptr, 10));
        }

        /** @brief Add the counters of a query to the totals of the program (from any thread)*/
        static void addTotals(const std::vector<size_t>& someCounts)
        {
            Totals& totals = getTotals();
            std::lock_guard<std::mutex> lock(totals.mutex);
            totals.queries++;
            for (size_t i = 0; i < someCounts.size(); i++)
            {
                totals.counts[i] += someCounts[i];
            }
        }

        /** @brief Append a line to the file of VISILIB_CHECK_LATTICE_FILE, if any (from any thread)*/
        static void writeLine(const std::string& aLine)
        {
            Totals& totals = getTotals();
            std::lock_guard<std::mutex> lock(totals.mutex);
            std::ofstream output(getFile(), std::ios::app);
            output << aLine << "\n";
            if (!output && !totals.hasWriteFailed)
            {
                totals.hasWriteFailed = true;
                std::cerr << "Error: cannot write " << getFile() << " (VISILIB_CHECK_LATTICE_FILE)" << std::endl;
            }
        }

        static const std::string& getFile()
        {
            static const std::string file = []()
            {
                const char* value = std::getenv("VISILIB_CHECK_LATTICE_FILE");
                return std::string(value == nullptr ? "" : value);
            }();
            return file;
        }

        static constexpr size_t cCounterCount = size_t(COUNTER_LAST) - size_t(LATTICE_CHECKED_CELL_COUNT); /**< @brief The counters of the check*/

    private:
        struct Totals
        {
            std::mutex mutex;
            size_t queries = 0;
            std::array<size_t, cCounterCount> counts{};
            bool hasWriteFailed = false;

            ~Totals()
            {
                if (queries == 0)
                {
                    return;
                }
                std::cerr << "Lattice check (VISILIB_CHECK_LATTICE), " << queries << " queries:" << std::endl;
                for (size_t i = 0; i < cCounterCount; i++)
                {
                    if (counts[i] > 0 || i < 2)
                    {
                        std::cerr << "  " << HelperStatisticCollector::getLatticeName(int(LATTICE_CHECKED_CELL_COUNT + i)) << ": " << counts[i] << std::endl;
                    }
                }
            }
        };

        static Totals& getTotals()
        {
            static Totals totals;
            return totals;
        }
    };

    /** @brief Measure how far the cells of the splits are from what the full face lattice of a polytope would give.

    PluckerPolytopeSplitter keeps the skeleton of a cell only, and joins two vertices of a cut when no third one lies on
    all the hyperplanes they share. That rule holds under hypotheses nothing else checks: the descriptions are right for
    the cell, and list all its facets (the vertices are then all the corners of the region the hyperplanes bound).
    This class counts where they fail (see LATTICE_CHECKED_CELL_COUNT and the counters after it). It reports, and
    neither corrects nor stops anything: it only reads the cells, and the answers of the query do not change, save for
    the time it takes from a query with a time limit.

    The incidences are computed again, whatever the descriptions say, by the rules of the splitter: the exact sign for
    lines through grid points, the sign of the polynomial of epsilon with the symbolic perturbation, else the value
    against the tolerance. From them:
    - a facet of the cell is a hyperplane with every vertex on one side, and enough vertices on it to span it;
    - two vertices are joined when the hyperplanes of both have rank getCommonFacetsForEdge at least, and the segment
      between them is an edge of the hull of the vertices lying on all of these: always when they are the only two.
      Where rounding cannot tell, the edge is undecided; when the rank is lower but no other vertex lies on the
      hyperplanes, it is dependent. Both are counted apart, neither as missing nor as spurious.
    A spurious edge is a segment inside the cell: it adds lines that are not extremal, never one outside the cell. A
    missing one can hide the real lines of the cell.

    The region is the one of the hyperplanes that cut the cell: the facets of the initial cell, and the planes of the
    splits of its ancestors, each on its side (see PluckerPolytope::getSplitPlanes). In the space of all lines, linear
    programs in double compare it to the hull of the vertices.*/
    template<class P, class S>
    class PluckerPolytopeLatticeChecker
    {
    public:
        typedef std::pair<size_t, size_t> Edge;

        /** @brief What was found on a cell: a count per counter of the lattice check, and the edges concerned*/
        struct Report
        {
            std::array<size_t, PluckerLatticeCheckSwitch::cCounterCount> counts{};
            std::vector<Edge> missingEdges;
            std::vector<Edge> spuriousEdges;
            std::vector<std::array<double, 6>> missingVertices;   /**< @brief The corners the linear programs found beyond the vertices (direction, location)*/
            std::vector<std::vector<size_t>> missingVertexPlanes; /**< @brief The hyperplanes through each of them*/

            size_t& operator[](CounterType aCounter) { return counts[size_t(aCounter) - size_t(LATTICE_CHECKED_CELL_COUNT)]; }
            size_t operator[](CounterType aCounter) const { return counts[size_t(aCounter) - size_t(LATTICE_CHECKED_CELL_COUNT)]; }

            /** @brief Whether the skeleton is not the one of the cell. The non simple vertices, the foreign hyperplanes, the
            incidences not recorded and the corners beyond the vertices are causes or facts of the method, not by
            themselves an error of the skeleton.*/
            bool isInconsistent() const
            {
                const Report& r = *this;
                return r[LATTICE_MISSING_EDGE_COUNT] || r[LATTICE_SPURIOUS_EDGE_COUNT] || r[LATTICE_WRONG_INCIDENCE_COUNT] || r[LATTICE_DISCONNECTED_COUNT]
                    || r[LATTICE_REAL_LINES_MISSED_COUNT] || r[LATTICE_REAL_LINES_SPURIOUS_COUNT] || r[LATTICE_OUTSIDE_VERTEX_COUNT];
            }
        };

        /** @brief A checker for the cells of one query.
        @param aTolerance: the tolerance of the splits
        @param aStatistic: where the counts of the query go (optional)
        @param aPeriod: one split in how many is checked*/
        PluckerPolytopeLatticeChecker(S aTolerance, HelperStatisticCollector* aStatistic, size_t aPeriod = PluckerLatticeCheckSwitch::getPeriod())
            : mTolerance(aTolerance), mStatistic(aStatistic), mPeriod(std::max(size_t(1), aPeriod)), mCounts(PluckerLatticeCheckSwitch::cCounterCount, 0)
        {
        }

        ~PluckerPolytopeLatticeChecker()
        {
            if (mStatistic != nullptr)
            {
                PluckerLatticeCheckSwitch::addTotals(mCounts);
            }
        }

        PluckerPolytopeLatticeChecker(const PluckerPolytopeLatticeChecker&) = delete;
        PluckerPolytopeLatticeChecker& operator=(const PluckerPolytopeLatticeChecker&) = delete;

        /** @brief Keep the facets of the initial cell of the query, which bound every cell, and check it*/
        void setInitialCell(PluckerPolyhedron<P>* aPolyhedron, PluckerPolytope<P>* aPolytope)
        {
            mInitialFacets.clear();
            std::set<size_t> candidates;
            aPolytope->getFacets(candidates, aPolyhedron);
            for (size_t plane : candidates)
            {
                bool negative = false, positive = false;
                for (size_t v : aPolytope->getVertices())
                {
                    const GeometryPositionType side = getSide(aPolyhedron, plane, v);
                    negative = negative || side == ON_NEGATIVE_SIDE;
                    positive = positive || side == ON_POSITIVE_SIDE;
                }
                if (negative != positive)
                {
                    mInitialFacets.push_back(std::make_pair(plane, negative ? ON_NEGATIVE_SIDE : ON_POSITIVE_SIDE));
                }
            }
            if (!aPolytope->getVertices().empty())
            {
                checkCell(aPolyhedron, aPolytope, nullptr, cNoPlane, "initial");
            }
        }

        /** @brief Check the cells of the split of aParent by the hyperplane aPlane that gave aResult: the two children of
        a cut, or the parent when it lies in the hyperplane. Nothing on the other results, which leave the cell alone.*/
        void checkSplit(PluckerPolyhedron<P>* aPolyhedron, PluckerPolytope<P>* aParent, PluckerPolytope<P>* aLeft, PluckerPolytope<P>* aRight, size_t aPlane, GeometryPositionType aResult)
        {
            if ((aResult != ON_BOTH_SIDES && aResult != ON_BOUNDARY) || mSplitCount++ % mPeriod != 0)
            {
                return;
            }
            if (aResult == ON_BOUNDARY)
            {
                checkCell(aPolyhedron, aParent, aParent, aPlane, "boundary");
                return;
            }
            if (aParent->getLatticeState() == cUnchecked)
            {
                // the split of the parent was not checked: whether it was consistent tells who introduced an error
                Report report;
                analyse(aPolyhedron, aParent, report, aPlane);
                aParent->setLatticeState(report.isInconsistent() ? cInconsistent : cConsistent);
            }
            checkCell(aPolyhedron, aLeft, aParent, aPlane, "left");
            checkCell(aPolyhedron, aRight, aParent, aPlane, "right");
        }

        /** @brief Compare the skeleton of a cell to its hyperplanes. The cell and the polyhedron are only read.
        @param anIgnoredPlane: a hyperplane left out of the descriptions (the one that split the cell since)*/
        void analyse(PluckerPolyhedron<P>* aPolyhedron, PluckerPolytope<P>* aPolytope, Report& aReport, size_t anIgnoredPlane = cNoPlane) const
        {
            Cell cell;
            cell.vertices.assign(aPolytope->getVertices().begin(), aPolytope->getVertices().end());
            std::sort(cell.vertices.begin(), cell.vertices.end());
            const size_t n = cell.vertices.size();
            aReport[LATTICE_CHECKED_CELL_COUNT] = 1;
            if (n == 0)
            {
                return;
            }
            computePoints(aPolyhedron, cell);
            aReport[CounterType(LATTICE_DIMENSION_0_COUNT + std::min(size_t(5), getPointsRank(cell) - 1))]++;

            computeIncidences(aPolyhedron, aPolytope, cell, anIgnoredPlane, aReport);
            checkVertices(aPolyhedron, cell, aReport);
            checkEdges(aPolyhedron, aPolytope, cell, aReport);
            if constexpr (!MathPluckerCellTraits<P>::cAllLinesReal)
            {
                checkRegion(aPolyhedron, cell, aReport);
            }
        }

        static constexpr size_t cNoPlane = static_cast<size_t>(-1);
        static constexpr int cUnchecked = 0;      /**< @brief The states of a cell (see PluckerPolytope::getLatticeState)*/
        static constexpr int cConsistent = 1;
        static constexpr int cInconsistent = 2;

    private:
        typedef std::vector<uint64_t> Bits;       /**< @brief A set of the hyperplanes of a cell, by their position in Cell::planes*/
        typedef std::array<double, 6> Vector6;

        /** @brief A cell under check: its vertices and hyperplanes, and which lie on which*/
        struct Cell
        {
            std::vector<size_t> vertices;
            std::vector<Vector6> points;                              /**< @brief The vertices in double, in one affine chart when isInChart, else of unit norm*/
            bool isInChart = false;
            MathVector3d chart;                                       /**< @brief The chart: direction . chart = 1*/
            std::vector<size_t> planes;                               /**< @brief The hyperplanes the cell lies on one side of*/
            std::vector<bool> isFacet;                                /**< @brief Those with enough vertices to be a facet*/
            std::vector<std::pair<size_t, GeometryPositionType>> region; /**< @brief The hyperplanes that cut the cell, and its side of each*/
            std::vector<Bits> tight;                                  /**< @brief The hyperplanes each vertex lies on*/
        };

        /** @brief The hyperplanes two vertices share: their rank, and the vertices lying on all of them*/
        struct Face
        {
            size_t rank = 0;
            std::vector<size_t> vertices;
        };

        enum EdgeAnswer { NOT_AN_EDGE, IS_AN_EDGE, EDGE_DEPENDENT, EDGE_UNDECIDED };

        /** @brief The side of the hyperplane aPlane the vertex aVertex lies on, whatever its description says (see PluckerPolytopeSplitter::split)*/
        GeometryPositionType getSide(PluckerPolyhedron<P>* aPolyhedron, size_t aPlane, size_t aVertex) const
        {
            int sign = 0;
            if constexpr (MathSoSSupported<P, S>::value)
            {
                if (aPolyhedron->isSymbolic())
                {
                    if constexpr (MathHasSignFilter<S>::value)
                    {
                        sign = MathSignFilter::sign(aPolyhedron->getApproximation(aPlane), aPolyhedron->getApproximation(aVertex));
                        if (sign != 0)
                        {
                            return toPosition(sign);
                        }
                    }
                    size_t order = 0;
                    sign = MathSoS<P, S>::sign(aPolyhedron->get(aPlane), aPolyhedron->getPerturbation(aPlane), aPolyhedron->getSymbolicPoint(aVertex), order);
                    /* The last order kept is not reliable at a vertex whose first terms vanished: MathSoS::crossing
                    divided them out, and the last terms are then missing. A recorded incidence holds by construction. */
                    if (sign != 0 && order == MathSoS<P, S>::cOrder && MathCombinatorial::hasFacet(aPolyhedron->getFacetsDescription(aVertex), aPlane))
                    {
                        return ON_BOUNDARY;
                    }
                    return toPosition(sign);
                }
            }
            if (aPolyhedron->getExactSign(aPlane, aVertex, sign))
            {
                return toPosition(sign);
            }
            return MathPredicates::getVertexPlaneRelativePosition(aPolyhedron->get(aPlane), aPolyhedron->get(aVertex), mTolerance);
        }

        static GeometryPositionType toPosition(int aSign)
        {
            return aSign > 0 ? ON_POSITIVE_SIDE : (aSign < 0 ? ON_NEGATIVE_SIDE : ON_BOUNDARY);
        }

        /** @brief Whether the edge between two vertices holds a real line, as PluckerPolytope::computeEdgesIntersectingQuadric decides*/
        bool crossesQuadric(const PluckerPolyhedron<P>* aPolyhedron, const Edge& anEdge) const
        {
            const P& v1 = aPolyhedron->get(anEdge.first);
            const P& v2 = aPolyhedron->get(anEdge.second);
            const GeometryPositionType p1 = aPolyhedron->getQuadricRelativePosition(anEdge.first);
            const GeometryPositionType p2 = aPolyhedron->getQuadricRelativePosition(anEdge.second);
            if constexpr (MathSoSSupported<P, S>::value)
            {
                bool tangent = false;
                return MathSoS<P, S>::edgeCrossesQuadric(v1, v2, p1, p2, tangent);
            }
            else
            {
                return MathGeometry::hasPluckerEdgeWithQuadricIntersection(v1, v2, p1, p2, mTolerance);
            }
        }

        static size_t countBits(const Bits& someBits)
        {
            size_t count = 0;
            for (uint64_t word : someBits)
            {
                for (; word != 0; word &= word - 1)
                {
                    count++;
                }
            }
            return count;
        }

        /** @brief Whether every element of a is in b*/
        static bool isSubset(const Bits& a, const Bits& b)
        {
            for (size_t i = 0; i < a.size(); i++)
            {
                if ((a[i] & ~b[i]) != 0)
                {
                    return false;
                }
            }
            return true;
        }

        static bool hasBit(const Bits& someBits, size_t anIndex)
        {
            return (someBits[anIndex / 64] >> (anIndex % 64)) & 1;
        }

        static Vector6 toVector(const P& aPoint)
        {
            const MathVector3d d = convert<MathVector3d>(aPoint.getDirection());
            const MathVector3d m = convert<MathVector3d>(aPoint.getLocation());
            return { d.x, d.y, d.z, m.x, m.y, m.z };
        }

        static double dot(const Vector6& a, const Vector6& b)
        {
            double sum = 0.0;
            for (size_t k = 0; k < 6; k++)
            {
                sum += a[k] * b[k];
            }
            return sum;
        }

        static void scale(Vector6& a, double aFactor)
        {
            for (double& value : a)
            {
                value *= aFactor;
            }
        }

        static Vector6 subtract(const Vector6& a, const Vector6& b)
        {
            Vector6 result = a;
            for (size_t k = 0; k < 6; k++)
            {
                result[k] -= b[k];
            }
            return result;
        }

        /** @brief The rank of some vectors, by elimination with a full pivot: a pivot counts above aThreshold*/
        template<class T>
        static size_t getRank(std::vector<std::array<T, 6>>& someRows, const T& aThreshold)
        {
            size_t rank = 0;
            std::array<bool, 6> isUsed{};
            for (; rank < 6 && rank < someRows.size(); rank++)
            {
                size_t row = rank, column = 6;
                T best = aThreshold;
                for (size_t i = rank; i < someRows.size(); i++)
                {
                    for (size_t j = 0; j < 6; j++)
                    {
                        if (isUsed[j])
                        {
                            continue;
                        }
                        const T value = MathArithmetic<T>::getAbs(someRows[i][j]);
                        if (value > best)
                        {
                            best = value;
                            row = i;
                            column = j;
                        }
                    }
                }
                if (column == 6)
                {
                    break;
                }
                std::swap(someRows[rank], someRows[row]);
                isUsed[column] = true;
                for (size_t i = rank + 1; i < someRows.size(); i++)
                {
                    const T factor = someRows[i][column] / someRows[rank][column];
                    for (size_t j = 0; j < 6; j++)
                    {
                        if (!isUsed[j])
                        {
                            someRows[i][j] = someRows[i][j] - factor * someRows[rank][j];
                        }
                    }
                }
            }
            return rank;
        }

        /** @brief The rank of the hyperplanes of a set: exact in an exact arithmetic, with their perturbation at a small
        value of epsilon (its rank there is the one of almost every epsilon); in double on unit vectors otherwise*/
        size_t getPlanesRank(const PluckerPolyhedron<P>* aPolyhedron, const Cell& aCell, const Bits& somePlanes) const
        {
            if constexpr (MathIsExact<S>::value)
            {
                std::vector<std::array<S, 6>> rows;
                const S epsilon(1.0 / 1048576.0);
                for (size_t i = 0; i < aCell.planes.size(); i++)
                {
                    if (!hasBit(somePlanes, i))
                    {
                        continue;
                    }
                    P plane = aPolyhedron->get(aCell.planes[i]);
                    if constexpr (MathSoSSupported<P, S>::value)
                    {
                        const P* perturbation = aPolyhedron->isSymbolic() ? aPolyhedron->getPerturbation(aCell.planes[i]) : nullptr;
                        if (perturbation != nullptr)
                        {
                            plane += *perturbation * epsilon;
                        }
                    }
                    const auto d = plane.getDirection();
                    const auto m = plane.getLocation();
                    rows.push_back({ d.x, d.y, d.z, m.x, m.y, m.z });
                }
                return getRank<S>(rows, S(0));
            }
            else
            {
                std::vector<Vector6> rows;
                for (size_t i = 0; i < aCell.planes.size(); i++)
                {
                    if (hasBit(somePlanes, i))
                    {
                        rows.push_back(toVector(aPolyhedron->get(aCell.planes[i])));
                        scale(rows.back(), 1.0 / std::sqrt(std::max(dot(rows.back(), rows.back()), 1e-300)));
                    }
                }
                return getRank<double>(rows, cRankThreshold);
            }
        }

        static size_t getPointsRank(const Cell& aCell)
        {
            std::vector<Vector6> rows = aCell.points;
            for (Vector6& row : rows)
            {
                scale(row, 1.0 / std::sqrt(std::max(dot(row, row), 1e-300)));
            }
            return std::max(size_t(1), getRank<double>(rows, cRankThreshold));
        }

        /** @brief The dimension of the cells: five in the space of all lines, less when a source is a point or a segment*/
        static size_t getDimension(const PluckerPolyhedron<P>* aPolyhedron)
        {
            return aPolyhedron->getCommonFacetsForEdge() + 1;
        }

        /** @brief The vertices in double, in the chart of their mean direction when they all lie on its positive side*/
        static void computePoints(const PluckerPolyhedron<P>* aPolyhedron, Cell& aCell)
        {
            MathVector3d mean(0, 0, 0);
            for (size_t v : aCell.vertices)
            {
                Vector6 point = toVector(aPolyhedron->get(v));
                scale(point, 1.0 / std::sqrt(std::max(dot(point, point), 1e-300)));
                mean = mean + MathVector3d(point[0], point[1], point[2]);
                aCell.points.push_back(point);
            }
            const double norm = std::sqrt(mean.dot(mean));
            aCell.isInChart = norm > 0.0;
            if (aCell.isInChart)
            {
                aCell.chart = mean * (1.0 / norm);
                for (const Vector6& point : aCell.points)
                {
                    aCell.isInChart = aCell.isInChart && getChartValue(aCell, point) > 1e-9;
                }
            }
            for (Vector6& point : aCell.points)
            {
                if (aCell.isInChart)
                {
                    scale(point, 1.0 / getChartValue(aCell, point));
                }
            }
        }

        static double getChartValue(const Cell& aCell, const Vector6& aPoint)
        {
            return aPoint[0] * aCell.chart.x + aPoint[1] * aCell.chart.y + aPoint[2] * aCell.chart.z;
        }

        /** @brief The hyperplanes of the cell, and the vertices on each of them, compared to their descriptions*/
        void computeIncidences(PluckerPolyhedron<P>* aPolyhedron, PluckerPolytope<P>* aPolytope, Cell& aCell, size_t anIgnoredPlane, Report& aReport) const
        {
            aCell.region = mInitialFacets;
            for (size_t i = 0; i < aPolytope->getSplitPlanes().size(); i++)
            {
                aCell.region.push_back(std::make_pair(aPolytope->getSplitPlanes()[i], aPolytope->getSplitSides()[i]));
            }
            std::map<size_t, GeometryPositionType> candidates; // the hyperplanes, and the side of the cell when it is known
            for (const auto& bound : aCell.region)
            {
                candidates[bound.first] = bound.second;
            }
            for (size_t v : aCell.vertices)
            {
                for (size_t plane : aPolyhedron->getFacetsDescription(v))
                {
                    if (plane != anIgnoredPlane)
                    {
                        candidates.insert(std::make_pair(plane, ON_UNKNOWN_POSITION));
                    }
                }
            }

            const size_t n = aCell.vertices.size();
            std::vector<bool> isOutside(n, false);
            std::vector<std::vector<bool>> isTight;
            for (const auto& candidate : candidates)
            {
                std::vector<size_t> on;
                std::vector<bool> onPlane(n, false);
                bool negative = false, positive = false;
                for (size_t i = 0; i < n; i++)
                {
                    const GeometryPositionType side = getSide(aPolyhedron, candidate.first, aCell.vertices[i]);
                    if (side == ON_BOUNDARY)
                    {
                        on.push_back(i);
                        onPlane[i] = true;
                        continue;
                    }
                    negative = negative || side == ON_NEGATIVE_SIDE;
                    positive = positive || side == ON_POSITIVE_SIDE;
                    if (candidate.second != ON_UNKNOWN_POSITION && side != candidate.second)
                    {
                        isOutside[i] = true;
                    }
                }
                for (size_t i = 0; i < n; i++)
                {
                    if (!onPlane[i] && MathCombinatorial::hasFacet(aPolyhedron->getFacetsDescription(aCell.vertices[i]), candidate.first))
                    {
                        aReport[LATTICE_WRONG_INCIDENCE_COUNT]++;
                    }
                }
                bool isFacet = false;
                if (!negative || !positive)
                {
                    if (on.size() >= getDimension(aPolyhedron))
                    {
                        Cell face;
                        for (size_t i : on)
                        {
                            face.points.push_back(aCell.points[i]);
                        }
                        isFacet = getPointsRank(face) >= getDimension(aPolyhedron);
                    }
                    aCell.planes.push_back(candidate.first);
                    aCell.isFacet.push_back(isFacet);
                    isTight.push_back(onPlane);
                }
                for (size_t i : on)
                {
                    const bool isRecorded = MathCombinatorial::hasFacet(aPolyhedron->getFacetsDescription(aCell.vertices[i]), candidate.first);
                    if (isRecorded && !isFacet)
                    {
                        aReport[LATTICE_FOREIGN_FACET_COUNT]++;
                    }
                    else if (!isRecorded && isFacet)
                    {
                        aReport[LATTICE_MISSING_INCIDENCE_COUNT]++;
                    }
                }
            }
            aReport[LATTICE_OUTSIDE_VERTEX_COUNT] += size_t(std::count(isOutside.begin(), isOutside.end(), true));

            aCell.tight.assign(n, Bits((aCell.planes.size() + 63) / 64, 0));
            for (size_t p = 0; p < aCell.planes.size(); p++)
            {
                for (size_t i = 0; i < n; i++)
                {
                    if (isTight[p][i])
                    {
                        aCell.tight[i][p / 64] |= uint64_t(1) << (p % 64);
                    }
                }
            }
        }

        /** @brief The vertices: simple, and corners of the cell*/
        void checkVertices(const PluckerPolyhedron<P>* aPolyhedron, const Cell& aCell, Report& aReport) const
        {
            const size_t n = aCell.vertices.size();
            // two facets with the same vertices are one
            std::map<std::vector<size_t>, size_t> facets;
            Bits distinct((aCell.planes.size() + 63) / 64, 0);
            for (size_t p = 0; p < aCell.planes.size(); p++)
            {
                std::vector<size_t> on;
                for (size_t i = 0; aCell.isFacet[p] && i < n; i++)
                {
                    if (hasBit(aCell.tight[i], p))
                    {
                        on.push_back(i);
                    }
                }
                if (aCell.isFacet[p] && facets.insert(std::make_pair(on, p)).second)
                {
                    distinct[p / 64] |= uint64_t(1) << (p % 64);
                }
            }
            for (size_t i = 0; i < n; i++)
            {
                Bits own = aCell.tight[i];
                for (size_t k = 0; k < own.size(); k++)
                {
                    own[k] &= distinct[k];
                }
                const size_t count = countBits(own);
                if (count > getDimension(aPolyhedron))
                {
                    // the lines of a family live in a plane: two independent hyperplanes fix a point there
                    const size_t rank = MathPluckerCellTraits<P>::cAllLinesReal ? getDimension(aPolyhedron) : getPlanesRank(aPolyhedron, aCell, own);
                    aReport[LATTICE_NON_SIMPLE_VERTEX_COUNT] += count > rank ? 1 : 0;
                }
                bool isInside = getRankBelow(aPolyhedron, aCell, aCell.tight[i], getDimension(aPolyhedron));
                bool isDuplicate = false;
                for (size_t j = 0; j < n && !(isInside && isDuplicate); j++)
                {
                    if (j != i && isSubset(aCell.tight[i], aCell.tight[j]))
                    {
                        const bool isSame = isSubset(aCell.tight[j], aCell.tight[i]);
                        isDuplicate = isDuplicate || (isSame && j < i);
                        isInside = isInside || !isSame;
                    }
                }
                aReport[LATTICE_NON_VERTEX_COUNT] += isInside ? 1 : 0;
                aReport[LATTICE_DUPLICATE_VERTEX_COUNT] += isDuplicate ? 1 : 0;
            }
        }

        bool getRankBelow(const PluckerPolyhedron<P>* aPolyhedron, const Cell& aCell, const Bits& somePlanes, size_t aRank) const
        {
            return countBits(somePlanes) < aRank || getPlanesRank(aPolyhedron, aCell, somePlanes) < aRank;
        }

        /** @brief Whether the vertices i and j are joined: the segment is an edge of the hull of the vertices of aFace, which
        lie in a line or a plane, the hyperplanes of the face having rank getCommonFacetsForEdge at least*/
        static EdgeAnswer isEdge(const PluckerPolyhedron<P>* aPolyhedron, const Cell& aCell, const Face& aFace, size_t i, size_t j)
        {
            if (aFace.rank < aPolyhedron->getCommonFacetsForEdge())
            {
                // the only two vertices there: the hull of the vertices has that edge, though the hyperplanes do not fix it
                return aFace.vertices.size() == 2 ? EDGE_DEPENDENT : NOT_AN_EDGE;
            }
            if (aFace.vertices.size() == 2)
            {
                return IS_AN_EDGE;
            }
            Vector6 axis = subtract(aCell.points[j], aCell.points[i]);
            const double length = std::sqrt(dot(axis, axis));
            if (!(length > cSameDirection))
            {
                return EDGE_UNDECIDED;
            }
            scale(axis, 1.0 / length);
            bool isUndecided = false;
            bool hasReference = false;
            Vector6 reference{};
            for (size_t w : aFace.vertices)
            {
                if (w == i || w == j)
                {
                    continue;
                }
                Vector6 offset = subtract(aCell.points[w], aCell.points[i]);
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
                        return NOT_AN_EDGE;
                    }
                    isUndecided = isUndecided || (along > -cSameDirection * length && along < (1.0 + cSameDirection) * length);
                    continue;
                }
                scale(offset, 1.0 / distance);
                if (!hasReference)
                {
                    reference = offset;
                    hasReference = true;
                }
                else if (dot(reference, offset) < 0.0)
                {
                    return NOT_AN_EDGE; // vertices on both sides: a diagonal
                }
            }
            return isUndecided ? EDGE_UNDECIDED : IS_AN_EDGE;
        }

        /** @brief The edges of the skeleton against those of the lattice, and whether each finds a real line*/
        void checkEdges(PluckerPolyhedron<P>* aPolyhedron, PluckerPolytope<P>* aPolytope, const Cell& aCell, Report& aReport) const
        {
            const size_t n = aCell.vertices.size();
            const std::set<Edge>& edges = aPolytope->getEdges();
            std::map<Bits, Face> faces;
            bool trueReal = false;
            bool skeletonReal = false;
            std::vector<size_t> degrees(n, 0);
            std::vector<size_t> components(n);
            for (size_t i = 0; i < n; i++)
            {
                components[i] = i;
            }
            auto find = [&](size_t i)
            {
                while (components[i] != i)
                {
                    i = components[i];
                }
                return i;
            };

            for (size_t i = 0; i < n; i++)
            {
                for (size_t j = i + 1; j < n; j++)
                {
                    const Edge edge(aCell.vertices[i], aCell.vertices[j]);
                    const bool isJoined = edges.find(edge) != edges.end();
                    if (isJoined)
                    {
                        degrees[i]++;
                        degrees[j]++;
                        components[find(i)] = find(j);
                    }
                    Bits common = aCell.tight[i];
                    for (size_t k = 0; k < common.size(); k++)
                    {
                        common[k] &= aCell.tight[j][k];
                    }
                    EdgeAnswer answer = NOT_AN_EDGE;
                    if (countBits(common) >= aPolyhedron->getCommonFacetsForEdge())
                    {
                        auto found = faces.find(common);
                        if (found == faces.end())
                        {
                            Face face;
                            face.rank = getPlanesRank(aPolyhedron, aCell, common);
                            for (size_t w = 0; w < n; w++)
                            {
                                if (isSubset(common, aCell.tight[w]))
                                {
                                    face.vertices.push_back(w);
                                }
                            }
                            found = faces.insert(std::make_pair(common, face)).first;
                        }
                        answer = isEdge(aPolyhedron, aCell, found->second, i, j);
                    }
                    if (!isJoined && (answer == NOT_AN_EDGE || answer == EDGE_DEPENDENT))
                    {
                        continue;
                    }
                    const bool crosses = crossesQuadric(aPolyhedron, edge);
                    skeletonReal = skeletonReal || (isJoined && crosses);
                    // an edge the lattice does not settle is taken as the skeleton has it
                    trueReal = trueReal || (crosses && (answer == IS_AN_EDGE || (answer != NOT_AN_EDGE && isJoined)));
                    if (answer == EDGE_UNDECIDED || answer == EDGE_DEPENDENT)
                    {
                        aReport[answer == EDGE_UNDECIDED ? LATTICE_UNDECIDED_EDGE_COUNT : LATTICE_DEPENDENT_EDGE_COUNT]++;
                    }
                    else if (!isJoined)
                    {
                        aReport[LATTICE_MISSING_EDGE_COUNT]++;
                        aReport[LATTICE_MISSED_ESL_COUNT] += crosses ? 1 : 0;
                        aReport.missingEdges.push_back(edge);
                    }
                    else if (answer == NOT_AN_EDGE)
                    {
                        aReport[LATTICE_SPURIOUS_EDGE_COUNT]++;
                        aReport[LATTICE_SPURIOUS_ESL_COUNT] += crosses ? 1 : 0;
                        aReport.spuriousEdges.push_back(edge);
                    }
                }
            }
            if constexpr (!MathPluckerCellTraits<P>::cAllLinesReal)
            {
                /* No edge crosses the quadric: the cell can still reach it by a group of two to four of its vertices. The
                solvers look at the pairs (see PluckerPolytope::computeEdgesIntersectingQuadric): they would miss the others. */
                if (!skeletonReal && !trueReal)
                {
                    std::vector<P> points;
                    for (size_t vertex : aCell.vertices)
                    {
                        points.push_back(aPolyhedron->get(vertex));
                    }
                    trueReal = MathQuadricCrossing::findSmallestGroup<P, S>(points) > 2;
                }
            }
            aReport[LATTICE_REAL_LINES_MISSED_COUNT] = trueReal && !skeletonReal ? 1 : 0;
            aReport[LATTICE_REAL_LINES_SPURIOUS_COUNT] = skeletonReal && !trueReal ? 1 : 0;

            size_t componentCount = 0;
            for (size_t i = 0; i < n; i++)
            {
                aReport[LATTICE_LOW_DEGREE_VERTEX_COUNT] += degrees[i] < getDimension(aPolyhedron) ? 1 : 0;
                componentCount += find(i) == i ? 1 : 0;
            }
            aReport[LATTICE_DISCONNECTED_COUNT] = componentCount > 1 ? 1 : 0;
        }

        /** @brief The hull of the vertices against the region of the hyperplanes that cut the cell: the farthest point of
        each, along the facets and a few fixed directions. The region is taken inside a box far larger than the cell: a
        farthest point on the box says that the region is open there, a point beyond the vertices is a corner of the
        region that no split created.*/
        void checkRegion(const PluckerPolyhedron<P>* aPolyhedron, const Cell& aCell, Report& aReport) const
        {
            const size_t n = aCell.points.size();
            Vector6 center{};
            for (const Vector6& point : aCell.points)
            {
                for (size_t k = 0; k < 6; k++)
                {
                    center[k] += point[k] / double(n);
                }
            }
            double extent = 0.0;
            for (const Vector6& point : aCell.points)
            {
                const Vector6 offset = subtract(point, center);
                extent = std::max(extent, std::sqrt(dot(offset, offset)));
            }
            if (!aCell.isInChart || !(extent > cSameDirection))
            {
                aReport[LATTICE_LP_UNRESOLVED_COUNT]++;
                return;
            }

            // the unknown y: the point is center + extent * y, on the chart when direction(y) . chart = 0
            std::vector<std::vector<double>> A;
            std::vector<double> b;
            std::vector<Vector6> normals;
            const Vector6 chart = { aCell.chart.x, aCell.chart.y, aCell.chart.z, 0.0, 0.0, 0.0 };
            for (const auto& bound : aCell.region)
            {
                const Vector6 h = toVector(aPolyhedron->get(bound.first));
                Vector6 row = { h[3], h[4], h[5], h[0], h[1], h[2] };
                scale(row, (bound.second == ON_NEGATIVE_SIDE ? 1.0 : -1.0) / std::sqrt(std::max(dot(row, row), 1e-300)));
                const double slack = -dot(row, center) / extent;
                if (slack < -cRegionTolerance)
                {
                    aReport[LATTICE_LP_UNRESOLVED_COUNT]++; // the mean of the vertices is out: no point to start from
                    return;
                }
                normals.push_back(row);
                A.push_back(std::vector<double>(row.begin(), row.end()));
                b.push_back(std::max(0.0, slack));
            }
            for (double sign : { 1.0, -1.0 })
            {
                A.push_back(std::vector<double>(chart.begin(), chart.end()));
                for (double& value : A.back())
                {
                    value *= sign;
                }
                b.push_back(0.0);
            }
            for (size_t k = 0; k < 6; k++)
            {
                for (double sign : { 1.0, -1.0 })
                {
                    A.push_back(std::vector<double>(6, 0.0));
                    A.back()[k] = sign;
                    b.push_back(cBoxSize);
                }
            }

            std::vector<Vector6> objectives;
            uint64_t seed = 0x9E3779B97F4A7C15ull;
            for (size_t i = 0; i < cDirectionCount; i++)
            {
                Vector6 direction;
                for (double& value : direction)
                {
                    seed ^= seed << 13;
                    seed ^= seed >> 7;
                    seed ^= seed << 17;
                    value = double(seed >> 11) / 4503599627370496.0 - 1.0;
                }
                objectives.push_back(direction);
            }
            objectives.insert(objectives.end(), normals.begin(), normals.end());

            bool isOpen = false, isUnresolved = false;
            const std::vector<double> origin(6, 0.0);
            for (Vector6& objective : objectives)
            {
                // along the chart only
                const double part = dot(objective, chart);
                for (size_t k = 0; k < 6; k++)
                {
                    objective[k] -= part * chart[k];
                }
                const double norm = std::sqrt(dot(objective, objective));
                if (!(norm > 1e-9))
                {
                    continue;
                }
                scale(objective, 1.0 / norm);
                double hull = 0.0;
                for (const Vector6& point : aCell.points)
                {
                    hull = std::max(hull, dot(objective, subtract(point, center)) / extent);
                }
                std::vector<double> y;
                if (!MathLinearProgram::maximize(std::vector<double>(objective.begin(), objective.end()), A, b, origin, y))
                {
                    isUnresolved = true;
                    continue;
                }
                Vector6 corner;
                double farthest = 0.0;
                for (size_t k = 0; k < 6; k++)
                {
                    corner[k] = y[k];
                    farthest = std::max(farthest, std::fabs(y[k]));
                }
                if (!(dot(objective, corner) > hull + cRegionTolerance))
                {
                    continue;
                }
                if (farthest > 0.999 * cBoxSize)
                {
                    isOpen = true;
                    continue;
                }
                std::vector<size_t> planes;
                for (size_t i = 0; i < normals.size(); i++)
                {
                    if (dot(normals[i], corner) > b[i] - cRegionTolerance)
                    {
                        planes.push_back(aCell.region[i].first);
                    }
                }
                for (size_t k = 0; k < 6; k++)
                {
                    corner[k] = center[k] + extent * corner[k];
                }
                aReport.missingVertices.push_back(corner);
                aReport.missingVertexPlanes.push_back(planes);
            }
            aReport[LATTICE_MISSING_VERTEX_COUNT] = aReport.missingVertices.empty() ? 0 : 1;
            aReport[LATTICE_OPEN_CELL_COUNT] = isOpen ? 1 : 0;
            aReport[LATTICE_LP_UNRESOLVED_COUNT] = isUnresolved ? 1 : 0;
        }

        /** @brief Check a cell and count what is found; aParent is null for the initial cell*/
        void checkCell(PluckerPolyhedron<P>* aPolyhedron, PluckerPolytope<P>* aPolytope, const PluckerPolytope<P>* aParent, size_t aPlane, const char* aRole)
        {
            Report report;
            analyse(aPolyhedron, aPolytope, report);
            const bool isInconsistent = report.isInconsistent();
            const bool isIntroduced = isInconsistent && (aParent == nullptr || aParent->getLatticeState() != cInconsistent);
            report[LATTICE_INCONSISTENT_CELL_COUNT] = isInconsistent ? 1 : 0;
            report[LATTICE_INTRODUCED_COUNT] = isIntroduced ? 1 : 0;
            aPolytope->setLatticeState(isInconsistent ? cInconsistent : cConsistent);
            for (size_t i = 0; i < report.counts.size(); i++)
            {
                mCounts[i] += report.counts[i];
                if (mStatistic != nullptr && report.counts[i] > 0)
                {
                    mStatistic->add(CounterType(LATTICE_CHECKED_CELL_COUNT + i), report.counts[i]);
                }
            }
            if (isInconsistent && mStatistic != nullptr && !PluckerLatticeCheckSwitch::getFile().empty())
            {
                writeReport(aPolyhedron, aPolytope, report, aPlane, aRole);
            }
        }

        static void writeList(std::ostream& anOutput, const std::vector<size_t>& someValues)
        {
            anOutput << "[";
            for (size_t i = 0; i < someValues.size(); i++)
            {
                anOutput << (i > 0 ? "," : "") << someValues[i];
            }
            anOutput << "]";
        }

        static void writeEdges(std::ostream& anOutput, PluckerPolyhedron<P>* aPolyhedron, const std::vector<Edge>& someEdges)
        {
            anOutput << "[";
            for (size_t i = 0; i < someEdges.size(); i++)
            {
                anOutput << (i > 0 ? "," : "") << "{\"vertices\":[" << someEdges[i].first << "," << someEdges[i].second << "],\"facets\":[";
                writeList(anOutput, aPolyhedron->getFacetsDescription(someEdges[i].first));
                anOutput << ",";
                writeList(anOutput, aPolyhedron->getFacetsDescription(someEdges[i].second));
                anOutput << "]}";
            }
            anOutput << "]";
        }

        /** @brief One line of the file of VISILIB_CHECK_LATTICE_FILE*/
        void writeReport(PluckerPolyhedron<P>* aPolyhedron, const PluckerPolytope<P>* aPolytope, const Report& aReport, size_t aPlane, const char* aRole) const
        {
            std::ostringstream line;
            line.precision(17);
            line << "{\"query\":\"" << static_cast<const void*>(this) << "\",\"split\":" << mSplitCount << ",\"cell\":\"" << aRole << "\"";
            if (aPlane != cNoPlane)
            {
                line << ",\"plane\":" << aPlane;
            }
            line << ",\"splitPlanes\":";
            writeList(line, aPolytope->getSplitPlanes());
            line << ",\"vertexCount\":" << aPolytope->getVertices().size() << ",\"edgeCount\":" << aPolytope->getEdges().size() << ",\"counts\":{";
            bool isFirst = true;
            for (size_t i = 0; i < aReport.counts.size(); i++)
            {
                if (aReport.counts[i] > 0)
                {
                    line << (isFirst ? "" : ",") << "\"" << HelperStatisticCollector::getLatticeName(int(LATTICE_CHECKED_CELL_COUNT + i)) << "\":" << aReport.counts[i];
                    isFirst = false;
                }
            }
            line << "},\"missingEdges\":";
            writeEdges(line, aPolyhedron, aReport.missingEdges);
            line << ",\"spuriousEdges\":";
            writeEdges(line, aPolyhedron, aReport.spuriousEdges);
            line << ",\"missingVertices\":[";
            for (size_t i = 0; i < aReport.missingVertices.size(); i++)
            {
                line << (i > 0 ? "," : "") << "{\"point\":[";
                for (size_t k = 0; k < 6; k++)
                {
                    line << (k > 0 ? "," : "") << aReport.missingVertices[i][k];
                }
                line << "],\"facets\":";
                writeList(line, aReport.missingVertexPlanes[i]);
                line << "}";
            }
            line << "]}";
            PluckerLatticeCheckSwitch::writeLine(line.str());
        }

        static constexpr double cRankThreshold = 1e-6;    /**< @brief A pivot below it adds no rank, on unit vectors, in double (see PluckerPolyhedron::getCommonPoint)*/
        static constexpr double cSameDirection = 1e-7;    /**< @brief The relative distance below which rounding cannot tell a point from a line or another point*/
        static constexpr double cRegionTolerance = 1e-6;  /**< @brief How far beyond the vertices a corner of the region has to be, relative to the cell*/
        static constexpr double cBoxSize = 1000.0;        /**< @brief The half size of the box around the region, relative to the cell*/
        static constexpr size_t cDirectionCount = 8;      /**< @brief The fixed directions the region is measured along*/

        S mTolerance;                                     /**< @brief The tolerance of the splits*/
        HelperStatisticCollector* mStatistic;             /**< @brief Where the counts of the query go, may be null*/
        size_t mPeriod;                                   /**< @brief One split in how many is checked*/
        size_t mSplitCount = 0;                           /**< @brief The splits seen*/
        std::vector<size_t> mCounts;                      /**< @brief The counts of the query*/
        std::vector<std::pair<size_t, GeometryPositionType>> mInitialFacets; /**< @brief The facets of the initial cell, and its side of each*/
    };
}
