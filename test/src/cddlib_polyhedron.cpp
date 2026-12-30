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

#include "cddlib_polyhedron.h"

#include <algorithm>

#include <gmpxx.h>
#include <cddlib/setoper.h>
#include <cddlib/cdd.h>

#ifndef GMPRATIONAL
#error "cddlib computes in rationals only with GMPRATIONAL, defined by test/CMakeLists.txt"
#endif

namespace
{
    typedef std::array<mpq_class, 3> Point;
    typedef std::array<mpq_class, 6> Row;

    std::vector<Point> toRational(const CddlibPolygon& aPolygon)
    {
        std::vector<Point> points;
        for (const std::array<double, 3>& v : aPolygon)
        {
            points.push_back({ mpq_class(v[0]), mpq_class(v[1]), mpq_class(v[2]) });
        }
        return points;
    }

    Point getCenter(const std::vector<Point>& somePoints)
    {
        Point center;
        for (const Point& p : somePoints)
        {
            for (size_t k = 0; k < 3; k++)
            {
                center[k] += p[k] / mpq_class(static_cast<unsigned long>(somePoints.size()));
            }
        }
        return center;
    }

    /** @brief The inequalities (b, A), b + A x >= 0, of the hull of some points (1, x), without its equalities, and the pairs of
    points joined by an edge*/
    bool findInequalities(const std::vector<Row>& somePoints, std::vector<Row>& someInequalities, size_t& anEqualityCount, std::vector<std::pair<size_t, size_t>>& someEdges, std::string& anError)
    {
        static const bool initialized = []() { dd_set_global_constants(); return true; }();
        (void)initialized;

        dd_MatrixPtr points = dd_CreateMatrix(static_cast<dd_rowrange>(somePoints.size()), 6);
        points->representation = dd_Generator;
        points->numbtype = dd_Rational;
        for (size_t i = 0; i < somePoints.size(); i++)
        {
            for (size_t k = 0; k < 6; k++)
            {
                mpq_set(points->matrix[i][k], somePoints[i][k].get_mpq_t());
            }
        }

        dd_ErrorType error = dd_NoError;
        dd_PolyhedraPtr polyhedron = dd_DDMatrix2Poly(points, &error);
        const bool isDone = polyhedron != nullptr && error == dd_NoError;
        if (isDone)
        {
            dd_MatrixPtr inequalities = dd_CopyInequalities(polyhedron);
            anEqualityCount = static_cast<size_t>(set_card(inequalities->linset));
            for (dd_rowrange i = 0; i < inequalities->rowsize; i++)
            {
                if (set_member(i + 1, inequalities->linset))
                {
                    continue;
                }
                Row row;
                for (size_t k = 0; k < 6; k++)
                {
                    row[k] = mpq_class(inequalities->matrix[i][k]);
                }
                someInequalities.push_back(row);
            }
            dd_FreeMatrix(inequalities);

            // a point inside an edge or a face has no neighbour
            dd_SetFamilyPtr adjacency = dd_CopyInputAdjacency(polyhedron);
            for (size_t i = 0; i < somePoints.size(); i++)
            {
                for (size_t j = i + 1; j < somePoints.size(); j++)
                {
                    if (set_member(static_cast<long>(j + 1), adjacency->set[i]))
                    {
                        someEdges.push_back(std::make_pair(i, j));
                    }
                }
            }
            dd_FreeSetFamily(adjacency);
        }
        else
        {
            anError = "cddlib error " + std::to_string(static_cast<int>(error));
        }
        if (polyhedron != nullptr)
        {
            dd_FreePolyhedra(polyhedron);
        }
        dd_FreeMatrix(points);
        return isDone;
    }
}

bool computeCddlibHull(const CddlibPolygon& aSource, const CddlibPolygon& aReceiver, CddlibHull& aHull, std::string& anError)
{
    aHull = CddlibHull();
    const std::vector<Point> source = toRational(aSource);
    const std::vector<Point> receiver = toRational(aReceiver);

    // the chart: the direction along the axis of the centers, n, is brought to one, and takes the place of a coordinate of
    // the direction, one n is not zero along
    const Point from = getCenter(source);
    const Point to = getCenter(receiver);
    Point n;
    size_t replaced = 0;
    for (size_t k = 0; k < 3; k++)
    {
        n[k] = to[k] - from[k];
        replaced = abs(n[k]) > abs(n[replaced]) ? k : replaced;
    }

    std::vector<Row> lines;
    for (const Point& p : source)
    {
        for (const Point& q : receiver)
        {
            const Point d = { mpq_class(q[0] - p[0]), mpq_class(q[1] - p[1]), mpq_class(q[2] - p[2]) };
            const mpq_class scale = d[0] * n[0] + d[1] * n[1] + d[2] * n[2];
            if (scale <= 0)
            {
                anError = "a line does not go from the first polygon to the second along the axis of their centers";
                return false;
            }
            Row line;
            line[0] = 1;
            line[1] = d[(replaced + 1) % 3] / scale;
            line[2] = d[(replaced + 2) % 3] / scale;
            for (size_t k = 0; k < 3; k++)
            {
                const size_t k1 = (k + 1) % 3;
                const size_t k2 = (k + 2) % 3;
                line[3 + k] = (p[k1] * q[k2] - p[k2] * q[k1]) / scale;
            }
            lines.push_back(line);
        }
    }

    // each line once for cddlib: an edge of a polygon aligned with a vertex of the other gives one line twice
    std::vector<Row> distinct;
    std::vector<size_t> numbers;
    for (size_t i = 0; i < lines.size(); i++)
    {
        const size_t first = static_cast<size_t>(std::find(lines.begin(), lines.end(), lines[i]) - lines.begin());
        aHull.mRepresentatives.push_back(first);
        if (first == i)
        {
            distinct.push_back(lines[i]);
            numbers.push_back(i);
        }
    }

    std::vector<Row> inequalities;
    size_t equalityCount = 0;
    std::vector<std::pair<size_t, size_t>> edges;
    if (!findInequalities(distinct, inequalities, equalityCount, edges, anError))
    {
        return false;
    }
    aHull.mRank = 6 - equalityCount;
    for (const std::pair<size_t, size_t>& edge : edges)
    {
        aHull.mEdges.push_back(std::make_pair(numbers[edge.first], numbers[edge.second]));
    }

    for (const Row& inequality : inequalities)
    {
        std::vector<size_t> facet;
        for (size_t i = 0; i < lines.size(); i++)
        {
            mpq_class value;
            for (size_t k = 0; k < 6; k++)
            {
                value += inequality[k] * lines[i][k];
            }
            if (value < 0)
            {
                anError = "a line is outside a facet of cddlib";
                return false;
            }
            if (value == 0)
            {
                facet.push_back(i);
            }
        }
        // the inequality 1 >= 0 of the homogeneous cone, tight nowhere, is no facet
        if (!facet.empty())
        {
            aHull.mFacets.push_back(facet);
        }
    }
    std::sort(aHull.mFacets.begin(), aHull.mFacets.end());
    return true;
}
