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
