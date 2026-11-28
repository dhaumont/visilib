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

#include "math_plucker_6.h"
#include "math_vector_3.h"
#include "visibility_event.h"

namespace visilib
{
    /** @brief The containment function of Teller (Computing the Antipenumbra of an Area Light Source, section 5): whether a
    visibility event bounds the umbra, or lies inside the penumbra.

    A line L of the event meets its three edges. At each edge, the free lines near L lie on one side of the edge: moving
    L across the edge, on the other side, makes it pass through the occluder (or outside the light). The direction that
    moves L to the free side, perpendicular to L and to the edge, is the vector N of the edge; the three N are coplanar,
    all perpendicular to L. When a direction makes a positive angle with the three of them (the N can be contained), L
    can be moved off the event to both of its sides and stay free: the event lies inside the penumbra (INTERNAL).
    Otherwise every free line near L lies on one side of the event, and the other side sees none of the light: the event
    bounds the umbra (UMBRA_BOUNDARY). The answer is the same along the whole event; it is undefined when two of the
    vectors are antiparallel or one vanishes (two of the edges coplanar, or an edge parallel to L): INDETERMINATE.

    The vertex-edge events take the same test: two of the edges meet at the vertex, and their vectors are taken there.

    The free side of an edge is the side of its hyperplane the visible cell lies on. Translating L by d changes its
    moment (a point times the direction, see MathPlucker6) by d x u, u the direction of L, and its side relation with
    the hyperplane H of direction part D by d . (u x D): the direction of N is u x D, its sign the one that takes L to
    the side of the cell.*/
    struct ShadowContainment
    {
        /** @brief The direction moving the line of direction u to the side of aPlane where the cell lies: aSign is 1 when
        the cell lies where the plane is negative, -1 where it is positive (see PluckerPolytope::CellFacet).*/
        static MathVector3d getFreeDirection(const MathVector3d& u, const MathPlucker6d& aPlane, double aSign)
        {
            return MathVector3d::cross(u, aPlane.getDirection()) * (-aSign);
        }

        /** @brief Classify the event of the three hyperplanes somePlanes (the cell on the sides someSigns), from its line aLine.*/
        static ShadowDiscontinuityArc::Containment classify(const MathPlucker6d& aLine, const MathPlucker6d somePlanes[3], const double someSigns[3])
        {
            MathVector3d u = aLine.getDirection();
            const double length = u.getNorm();
            if (!(length > 0.0))
            {
                return ShadowDiscontinuityArc::INDETERMINATE;
            }
            u *= 1.0 / length;

            // a basis of the plane perpendicular to L
            MathVector3d axis = std::fabs(u.x) < 0.6 ? MathVector3d(1, 0, 0) : (std::fabs(u.y) < 0.6 ? MathVector3d(0, 1, 0) : MathVector3d(0, 0, 1));
            MathVector3d e1 = MathVector3d::cross(u, axis);
            e1.normalize();
            const MathVector3d e2 = MathVector3d::cross(u, e1);

            double angles[3];
            for (int i = 0; i < 3; i++)
            {
                if (someSigns[i] == 0.0)
                {
                    return ShadowDiscontinuityArc::INDETERMINATE; // the cell lies in the plane: no side
                }
                const MathVector3d n = getFreeDirection(u, somePlanes[i], someSigns[i]);
                const double edge = somePlanes[i].getDirection().getNorm();
                if (!(n.getNorm() > cDegenerate * edge))
                {
                    return ShadowDiscontinuityArc::INDETERMINATE; // the edge is parallel to L
                }
                angles[i] = std::atan2(n.dot(e2), n.dot(e1));
            }

            // the three vectors lie in an open half plane (can be contained) when the largest gap between them is above pi
            std::sort(angles, angles + 3);
            const double twoPi = 2.0 * M_PI;
            const double gap = std::max(std::max(angles[1] - angles[0], angles[2] - angles[1]), twoPi - (angles[2] - angles[0]));
            if (gap > M_PI + cAngularTolerance)
            {
                return ShadowDiscontinuityArc::INTERNAL;
            }
            if (gap < M_PI - cAngularTolerance)
            {
                return ShadowDiscontinuityArc::UMBRA_BOUNDARY;
            }
            return ShadowDiscontinuityArc::INDETERMINATE; // two vectors antiparallel: two of the edges coplanar
        }

        static constexpr double cDegenerate = 1e-9;
        static constexpr double cAngularTolerance = 1e-9;
    };
}
