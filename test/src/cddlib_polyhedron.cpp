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

#include <cddlib/setoper.h>
#include <cddlib/cdd.h>

#ifndef GMPRATIONAL
#error "cddlib computes in rationals only with GMPRATIONAL, defined by test/CMakeLists.txt"
#endif

namespace
{
    typedef std::array<mpq_class, 3> Point;
    typedef CddlibVector Row;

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

    void initializeCddlib()
    {
        static const bool initialized = []() { dd_set_global_constants(); return true; }();
        (void)initialized;
    }

    /** @brief The chart: the direction along the axis of the centers, n, is brought to one, and takes the place of a coordinate of
    the direction, one n is not zero along*/
    CddlibChart getChart(const std::vector<Point>& aSource, const std::vector<Point>& aReceiver)
    {
        const Point from = getCenter(aSource);
        const Point to = getCenter(aReceiver);
        CddlibChart chart;
        for (size_t k = 0; k < 3; k++)
        {
            chart.mAxis[k] = to[k] - from[k];
            chart.mReplaced = abs(chart.mAxis[k]) > abs(chart.mAxis[chart.mReplaced]) ? k : chart.mReplaced;
        }
        return chart;
    }

    /** @brief The line, already in the chart, as a point (1, x) of cddlib*/
    Row toPoint(const CddlibChart& aChart, const CddlibVector& aLine)
    {
        return { mpq_class(1), aLine[(aChart.mReplaced + 1) % 3], aLine[(aChart.mReplaced + 2) % 3], aLine[3], aLine[4], aLine[5] };
    }

    CddlibVector fromPoint(const CddlibChart& aChart, const Row& aPoint)
    {
        const size_t r = aChart.mReplaced;
        CddlibVector line;
        line[(r + 1) % 3] = aPoint[1];
        line[(r + 2) % 3] = aPoint[2];
        line[r] = (aPoint[0] - aChart.mAxis[(r + 1) % 3] * aPoint[1] - aChart.mAxis[(r + 2) % 3] * aPoint[2]) / aChart.mAxis[r];
        for (size_t k = 3; k < 6; k++)
        {
            line[k] = aPoint[k];
        }
        return line;
    }

    /** @brief The row (b, A) whose value at toPoint(line) is the one of the form at the line*/
    Row toRow(const CddlibChart& aChart, const CddlibVector& aForm)
    {
        const size_t r = aChart.mReplaced;
        const mpq_class b = aForm[r] / aChart.mAxis[r];
        return { b, aForm[(r + 1) % 3] - b * aChart.mAxis[(r + 1) % 3], aForm[(r + 2) % 3] - b * aChart.mAxis[(r + 2) % 3], aForm[3], aForm[4], aForm[5] };
    }

    /** @brief The same half-space in the smallest integers: cddlib is twice faster on short numbers*/
    void shorten(Row& aRow)
    {
        mpz_class denominator(1);
        mpz_class factor(0);
        for (const mpq_class& c : aRow)
        {
            denominator = lcm(denominator, c.get_den());
        }
        for (mpq_class& c : aRow)
        {
            c *= denominator;
            factor = gcd(factor, c.get_num());
        }
        for (mpq_class& c : aRow)
        {
            c = factor == 0 ? c : mpq_class(c / factor);
        }
    }

    CddlibVector fromRow(const CddlibChart& aChart, const Row& aRow)
    {
        const size_t r = aChart.mReplaced;
        CddlibVector form;
        form[r] = aRow[0] * aChart.mAxis[r];
        form[(r + 1) % 3] = aRow[1] + aRow[0] * aChart.mAxis[(r + 1) % 3];
        form[(r + 2) % 3] = aRow[2] + aRow[0] * aChart.mAxis[(r + 2) % 3];
        for (size_t k = 3; k < 6; k++)
        {
            form[k] = aRow[k];
        }
        return form;
    }

    /** @brief The lines from the vertices of a source to those of the other, in the chart*/
    bool getLines(const std::vector<Point>& aSource, const std::vector<Point>& aReceiver, const CddlibChart& aChart, std::vector<CddlibVector>& someLines, std::string& anError)
    {
        for (const Point& p : aSource)
        {
            for (const Point& q : aReceiver)
            {
                CddlibVector line;
                for (size_t k = 0; k < 3; k++)
                {
                    const size_t k1 = (k + 1) % 3;
                    const size_t k2 = (k + 2) % 3;
                    line[k] = q[k] - p[k];
                    line[3 + k] = p[k1] * q[k2] - p[k2] * q[k1];
                }
                if (!toCddlibChart(aChart, line))
                {
                    anError = "a line does not go from the first polygon to the second along the axis of their centers";
                    return false;
                }
                someLines.push_back(line);
            }
        }
        return true;
    }

    /** @brief The inequalities (b, A), b + A x >= 0, of the hull of some points (1, x), its equalities, and the pairs of
    points joined by an edge*/
    bool findInequalities(const std::vector<Row>& somePoints, std::vector<Row>& someInequalities, std::vector<Row>& someEqualities, std::vector<std::pair<size_t, size_t>>& someEdges, std::string& anError)
    {
        initializeCddlib();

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
            for (dd_rowrange i = 0; i < inequalities->rowsize; i++)
            {
                Row row;
                for (size_t k = 0; k < 6; k++)
                {
                    row[k] = mpq_class(inequalities->matrix[i][k]);
                }
                (set_member(i + 1, inequalities->linset) ? someEqualities : someInequalities).push_back(row);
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

    const CddlibChart chart = getChart(source, receiver);
    std::vector<CddlibVector> chartLines;
    if (!getLines(source, receiver, chart, chartLines, anError))
    {
        return false;
    }
    std::vector<Row> lines;
    for (const CddlibVector& line : chartLines)
    {
        lines.push_back(toPoint(chart, line));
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
    std::vector<Row> equalities;
    std::vector<std::pair<size_t, size_t>> edges;
    if (!findInequalities(distinct, inequalities, equalities, edges, anError))
    {
        return false;
    }
    aHull.mRank = 6 - equalities.size();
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

bool toCddlibChart(const CddlibChart& aChart, CddlibVector& aLine)
{
    const mpq_class scale = aLine[0] * aChart.mAxis[0] + aLine[1] * aChart.mAxis[1] + aLine[2] * aChart.mAxis[2];
    if (scale <= 0)
    {
        return false;
    }
    for (mpq_class& c : aLine)
    {
        c /= scale;
    }
    return true;
}

mpq_class evaluateCddlibForm(const CddlibVector& aForm, const CddlibVector& aLine)
{
    mpq_class value;
    for (size_t k = 0; k < 6; k++)
    {
        value += aForm[k] * aLine[k];
    }
    return value;
}

size_t getCddlibRank(std::vector<CddlibVector> someVectors)
{
    size_t rank = 0;
    for (size_t column = 0; column < 6 && rank < someVectors.size(); column++)
    {
        size_t pivot = rank;
        while (pivot < someVectors.size() && someVectors[pivot][column] == 0)
        {
            pivot++;
        }
        if (pivot == someVectors.size())
        {
            continue;
        }
        std::swap(someVectors[rank], someVectors[pivot]);
        for (size_t i = rank + 1; i < someVectors.size(); i++)
        {
            const mpq_class factor = someVectors[i][column] / someVectors[rank][column];
            for (size_t k = column; k < 6 && factor != 0; k++)
            {
                someVectors[i][k] -= factor * someVectors[rank][k];
            }
        }
        rank++;
    }
    return rank;
}

bool computeCddlibHalfSpaces(const CddlibPolygon& aSource, const CddlibPolygon& aReceiver, CddlibHalfSpaces& aCell, std::string& anError)
{
    aCell = CddlibHalfSpaces();
    const std::vector<Point> source = toRational(aSource);
    const std::vector<Point> receiver = toRational(aReceiver);
    aCell.mChart = getChart(source, receiver);
    std::vector<CddlibVector> lines;
    if (!getLines(source, receiver, aCell.mChart, lines, anError))
    {
        return false;
    }
    std::vector<Row> points;
    for (const CddlibVector& line : lines)
    {
        const Row point = toPoint(aCell.mChart, line);
        if (std::find(points.begin(), points.end(), point) == points.end())
        {
            points.push_back(point);
        }
    }
    std::vector<Row> inequalities;
    std::vector<Row> equalities;
    std::vector<std::pair<size_t, size_t>> edges;
    if (!findInequalities(points, inequalities, equalities, edges, anError))
    {
        return false;
    }
    for (const Row& row : inequalities)
    {
        aCell.mHalfSpaces.push_back(fromRow(aCell.mChart, row));
    }
    for (const Row& row : equalities)
    {
        aCell.mEqualities.push_back(fromRow(aCell.mChart, row));
    }
    return true;
}

bool computeCddlibCell(const CddlibHalfSpaces& someHalfSpaces, CddlibCell& aCell, std::string& anError)
{
    initializeCddlib();
    aCell = CddlibCell();
    std::vector<Row> rows;
    for (const CddlibVector& form : someHalfSpaces.mEqualities)
    {
        rows.push_back(toRow(someHalfSpaces.mChart, form));
    }
    for (const CddlibVector& form : someHalfSpaces.mHalfSpaces)
    {
        rows.push_back(toRow(someHalfSpaces.mChart, form));
    }
    std::for_each(rows.begin(), rows.end(), shorten);
    dd_MatrixPtr matrix = dd_CreateMatrix(static_cast<dd_rowrange>(rows.size()), 6);
    matrix->representation = dd_Inequality;
    matrix->numbtype = dd_Rational;
    for (size_t i = 0; i < rows.size(); i++)
    {
        for (size_t k = 0; k < 6; k++)
        {
            mpq_set(matrix->matrix[i][k], rows[i][k].get_mpq_t());
        }
        if (i < someHalfSpaces.mEqualities.size())
        {
            set_addelem(matrix->linset, static_cast<long>(i + 1));
        }
    }

    dd_ErrorType error = dd_NoError;
    dd_PolyhedraPtr polyhedron = dd_DDMatrix2Poly(matrix, &error);
    bool isDone = polyhedron != nullptr && error == dd_NoError;
    if (isDone)
    {
        dd_MatrixPtr generators = dd_CopyGenerators(polyhedron);
        isDone = generators->rowsize > 0 && set_card(generators->linset) == 0;
        for (dd_rowrange i = 0; i < generators->rowsize && isDone; i++)
        {
            Row point;
            for (size_t k = 0; k < 6; k++)
            {
                point[k] = mpq_class(generators->matrix[i][k]);
            }
            isDone = point[0] == 1; // 0: a direction the cell goes to infinity in
            aCell.mVertices.push_back(fromPoint(someHalfSpaces.mChart, point));
        }
        if (isDone)
        {
            dd_SetFamilyPtr adjacency = dd_CopyAdjacency(polyhedron);
            for (size_t i = 0; i < aCell.mVertices.size(); i++)
            {
                for (size_t j = i + 1; j < aCell.mVertices.size(); j++)
                {
                    if (set_member(static_cast<long>(j + 1), adjacency->set[i]))
                    {
                        aCell.mEdges.push_back(std::make_pair(i, j));
                    }
                }
            }
            dd_FreeSetFamily(adjacency);
        }
        else
        {
            anError = "the cell is empty or not bounded";
        }
        dd_FreeMatrix(generators);
    }
    else
    {
        anError = "cddlib error " + std::to_string(static_cast<int>(error));
    }
    if (polyhedron != nullptr)
    {
        dd_FreePolyhedra(polyhedron);
    }
    dd_FreeMatrix(matrix);
    return isDone;
}

bool computeCddlibLargestMinimum(const std::vector<std::vector<double>>& someRows, mpq_class& aValue)
{
    initializeCddlib();
    const size_t columns = someRows.empty() ? 0 : someRows[0].size();
    if (columns == 0)
    {
        return false;
    }
    // the unknowns: x, then t. Each row is a constant, then the coefficients, positive or zero
    const size_t rows = someRows.size();
    dd_MatrixPtr matrix = dd_CreateMatrix(static_cast<dd_rowrange>(rows + columns + 1), static_cast<dd_colrange>(columns + 2));
    matrix->representation = dd_Inequality;
    matrix->numbtype = dd_Rational;
    for (size_t r = 0; r < rows; r++)
    {
        for (size_t c = 0; c < columns; c++)
        {
            mpq_set_d(matrix->matrix[r][c + 1], someRows[r][c]);
        }
        mpq_set_si(matrix->matrix[r][columns + 1], -1, 1);
    }
    for (size_t c = 0; c < columns; c++)
    {
        mpq_set_si(matrix->matrix[rows + c][c + 1], 1, 1);
        mpq_set_si(matrix->matrix[rows + columns][c + 1], -1, 1);
    }
    mpq_set_si(matrix->matrix[rows + columns][0], 1, 1);
    set_addelem(matrix->linset, static_cast<long>(rows + columns + 1));
    matrix->objective = dd_LPmax;
    mpq_set_si(matrix->rowvec[columns + 1], 1, 1);

    dd_ErrorType error = dd_NoError;
    dd_LPPtr program = dd_Matrix2LP(matrix, &error);
    bool isSolved = false;
    if (program != nullptr && error == dd_NoError && dd_LPSolve(program, dd_DualSimplex, &error) && error == dd_NoError && program->LPS == dd_Optimal)
    {
        aValue = mpq_class(program->optvalue);
        isSolved = true;
    }
    if (program != nullptr)
    {
        dd_FreeLPData(program);
    }
    dd_FreeMatrix(matrix);
    return isSolved;
}
