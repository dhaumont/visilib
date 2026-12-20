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
#include <vector>
#include "math_vector_3.h"
#include "math_plane_3.h"

namespace visilib
{
    /** @brief Store a convex hull  under the form of a list of 3D plane equations (inside: a plane's dot >= 0), such
    as the shaft of a query (GeometryConvexHullBuilder) or the view frustum of the demo. Depends on the planes and
    vectors only, so that the face hierarchy can use it.*/

    class GeometryConvexHull
    {
    public:

        void addFace(const MathPlane3d& aFace)
        {
            mFaces.push_back(aFace);
        }
        const std::vector<MathPlane3d>& getFaces() const
        {
            return mFaces;
        }

        /** @brief Test if a box may hold a point inside the hull of somePlanes, the box grown by aRadius: false when, for
        some plane, the whole box lies farther behind it than aRadius. The test is conservative by a relative epsilon.
        Used by the shaft culling of the face hierarchy (GeometryFaceBvh::collectInShaft, aRadius the largest half-length
        of an edge in the box) and by the view frustum culling of the demo (DemoCamera::isInFrustum, aRadius 0). */
        static bool isBoxPotentiallyInside(const std::vector<MathPlane3d>& somePlanes, const MathVector3f& aLower, const MathVector3f& aUpper, float aRadius)
        {
            for (const MathPlane3d& plane : somePlanes)
            {
                // the largest distance to the plane of a point of the box
                double farthest = plane.d;
                double scale = std::fabs(plane.d);
                for (int c = 0; c < 3; c++)
                {
                    const double n = plane.getNormal()[c];
                    farthest += n * (n > 0 ? aUpper[c] : aLower[c]);
                    scale += std::fabs(n) * std::max(std::fabs(double(aLower[c])), std::fabs(double(aUpper[c])));
                }
                if (farthest + aRadius * (1.0 + 1e-6) + 1e-6 * (scale + 1.0) < 0.0)
                {
                    return false;
                }
            }
            return true;
        }

        /** @brief Test if a box may hold a point inside this hull, the box grown by aRadius (see the static version).*/
        bool isBoxPotentiallyInside(const MathVector3f& aLower, const MathVector3f& aUpper, float aRadius) const
        {
            return isBoxPotentiallyInside(mFaces, aLower, aUpper, aRadius);
        }

    private:
        std::vector<MathPlane3d> mFaces;
    };
}
