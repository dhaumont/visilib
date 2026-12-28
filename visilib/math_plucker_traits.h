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

#include <cstddef>

#include "math_vector_3.h"

namespace visilib
{
    /** @brief Compile time description of the cell dimension the Plucker point type lives in.

    The six dimensional space encodes cells of five dimensions, the convex hulls of their
    vertices: a vertex of a cell lies at five facets, and an edge joins two vertices sharing
    four of them. A line family
    whose members all satisfy the quadric, like MathPluckerParallel6, encodes its cells
    on the two dimensional screen of the family: a vertex of a cell lies at two boundary
    lines, and an edge joins two vertices sharing one. The polytopes read the difference
    here rather than carry the general numbers everywhere.

    cFacetsForEvent is the number of edges the lines of a visibility event all meet, a family
    of one parameter among the real lines: three in the space of all lines (the quadric takes
    one dimension away from the cells), one in a line family.

    cAllLinesReal tells whether every value of the class is a real line, which is what
    makes the quadric corrections of the general space nullities on such a family.

    cPerspectiveScreen tells which screen the family draws its cells on: the parallel family
    (a directional light) projects the sources along its direction, and its initial cell is
    the shadow of one source clipped by the half planes of the other; the pencil of a point
    light (MathPluckerPerspective6) screens the receiver by the directions from the point, and
    its cell is the shadow of the receiver alone. */

    template<class P>
    struct MathPluckerCellTraits
    {
        static constexpr size_t cCommonFacetsForEdge = 4;
        static constexpr size_t cFacetsForEvent = 3;
        static constexpr bool cAllLinesReal = false;
        static constexpr bool cPerspectiveScreen = false;
    };

    /** @brief Carry a 3D edge, given by its two endpoints, as a plane of the space of P

    The general point stores the edge itself, its two endpoints being two points of it.
    A line family cannot store a line whose direction is not that of the family as one
    of its rays, and stores the edge as the carrier it imposes on them instead. The
    specialization lives with the family class it knows about. */

    template<class P>
    struct PluckerEdgeCarrier
    {
        static P fromPoints(const MathVector3d& a, const MathVector3d& b)
        {
            return P(a, b);
        }
    };
}
