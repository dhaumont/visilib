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

#include <cstdint>

namespace visilib
{
    /** @brief The verdict on a cell of lines: on a polytope of the cell complex during the query (PluckerPolytope, which
    takes UNSET, VISIBLE or UNDECIDED only) and on a node of the split tree (VisibilitySplitTree, written in its binary
    form).*/
    enum class VisibilityCellStatus : uint8_t
    {
        UNSET,      /**< @brief No verdict yet: a cell the query still searches, or a leaf no verdict was given to*/
        INTERNAL,   /**< @brief A split cell (split tree only)*/
        VISIBLE,    /**< @brief Lines no occluder blocks*/
        HIDDEN,     /**< @brief Blocked lines (dropped)*/
        UNDECIDED   /**< @brief No line of it certified (dropped)*/
    };
}
