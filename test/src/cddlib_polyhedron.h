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

#include <array>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include <gmpxx.h>

/** @brief The convex hull of the lines joining the vertices of two polygons, by cddlib, in rational numbers.

The reference of the tests of the initial cell (see SolverHullCddlibTest). It shares no code with visilib on purpose, and
includes none of its headers. The line (i, j) joins the vertex i of the first polygon to the vertex j of the second; its
number is i * (size of the second) + j.*/
struct CddlibHull
{
    std::vector<std::vector<size_t>> mFacets;  /**< @brief The lines on each facet, sorted*/
    std::vector<std::pair<size_t, size_t>> mEdges; /**< @brief The pairs of lines (smallest first) joined by an edge, by cddlib*/
    std::vector<size_t> mRepresentatives;      /**< @brief For each line, the first one equal to it (itself most often)*/
    size_t mRank = 0;                          /**< @brief The rank of the lines: 6, or less for a point or a segment*/
};

typedef std::vector<std::array<double, 3>> CddlibPolygon;

/** @brief Compute the hull. False, with the reason in anError, when no plane separates the polygons along the axis of their
centers, or when cddlib fails.*/
bool computeCddlibHull(const CddlibPolygon& aSource, const CddlibPolygon& aReceiver, CddlibHull& aHull, std::string& anError);

/** @brief Six coefficients: a line (its direction, then its moment), or a linear form on lines*/
typedef std::array<mpq_class, 6> CddlibVector;

/** @brief The chart where direction . n = 1, n the axis between the centers of two polygons*/
struct CddlibChart
{
    std::array<mpq_class, 3> mAxis;            /**< @brief n*/
    size_t mReplaced = 0;                      /**< @brief The coordinate of the direction that direction . n takes the place of*/
};

/** @brief A cell given by its hyperplanes only: the lines (d, m) of the chart where every form of mHalfSpaces is positive or
zero, and every form of mEqualities zero*/
struct CddlibHalfSpaces
{
    CddlibChart mChart;
    std::vector<CddlibVector> mHalfSpaces;
    std::vector<CddlibVector> mEqualities;     /**< @brief None for two polygons; a point or a segment gives a cell of lower dimension*/
};

/** @brief A cell given by its skeleton*/
struct CddlibCell
{
    std::vector<CddlibVector> mVertices;       /**< @brief In the chart*/
    std::vector<std::pair<size_t, size_t>> mEdges; /**< @brief Pairs of vertices, smallest first, sorted*/
};

/** @brief The half-spaces of the hull of the lines from aSource to aReceiver: the initial cell of a query*/
bool computeCddlibHalfSpaces(const CddlibPolygon& aSource, const CddlibPolygon& aReceiver, CddlibHalfSpaces& aCell, std::string& anError);

/** @brief The vertices and the edges of a cell. False when it is empty or not bounded, or when cddlib fails.*/
bool computeCddlibCell(const CddlibHalfSpaces& someHalfSpaces, CddlibCell& aCell, std::string& anError);

/** @brief The value of a form on a line*/
mpq_class evaluateCddlibForm(const CddlibVector& aForm, const CddlibVector& aLine);

/** @brief The line brought to the chart (a factor of the coordinates). False when direction . n is not positive.*/
bool toCddlibChart(const CddlibChart& aChart, CddlibVector& aLine);

/** @brief The rank of some vectors*/
size_t getCddlibRank(std::vector<CddlibVector> someVectors);

/** @brief The largest t such that a combination x of the columns (positive numbers, of sum one) has every row of it at t or more:
strictly positive when the half-spaces of the rows share a line strictly inside. The numbers are taken as they are, exactly.
False when cddlib fails.*/
bool computeCddlibLargestMinimum(const std::vector<std::vector<double>>& someRows, mpq_class& aValue);
