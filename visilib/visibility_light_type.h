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
    /** @brief The light of a query (its polygon 0): which lines of it the query is about. Shared by the configuration
    (VisibilityExactQueryConfiguration::lightType), the light geometry, the line measure and the split tree.
    The order is that of the demo configurations ("lightKind" in their JSON).*/
    enum class VisibilityLightType : uint8_t
    {
        AREA,         /**< @brief Every line through the light polygon (or segment, or point): the general space. The line measure is the form factor, a quadrature on one of the polygons*/
        POINT,        /**< @brief The rays from one point: the single vertex of the light, or its center (MathPluckerPerspective6). The line measure is the solid angle of the receiver*/
        DIRECTIONAL,  /**< @brief The rays from the center of the light toward the origin, all parallel (MathPluckerParallel6); the light polygon is the receiver projected along them onto the plane through the center across them: only its center counts (see VisibilityLightGeometry). The line measure is the area of the receiver*/
        COUNT,        /**< @brief The number of lights a query can be asked for*/
        NONE          /**< @brief No light: a segment light, or no polygon (no line measure, no split tree). Never in a configuration*/
    };
}
