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
#include <limits>
#include <vector>
#include "math_vector_2.h"
#include "math_vector_3.h"
#include "math_plane_3.h"

namespace visilib
{
    /** @brief Store an convex polygon in 3D space*/

    class GeometryConvexPolygon
    {
    public:
        GeometryConvexPolygon(const MathVector3f& v0, const MathVector3f& v1, const MathVector3f& v2);
        GeometryConvexPolygon(const std::vector<MathVector3d>& aList);
        GeometryConvexPolygon(const std::vector<MathVector3f>& aList);
        GeometryConvexPolygon(const GeometryConvexPolygon& aPoly);
        GeometryConvexPolygon(MathVector3d* anArray, size_t aNumber);
        GeometryConvexPolygon(const float* anArray, size_t numVertices);

        MathVector2i getEdge(size_t i) const
        {
            return MathVector2i(i, (i + 1) % getVertexCount());
        }

        MathVector2i getEdgesOfVertex(size_t aVertexNumber) const
        {
            if (aVertexNumber != 0)
            {
                return MathVector2i(aVertexNumber, aVertexNumber - 1);
            }
            else
            {
                return MathVector2i(getVertexCount() - 1, 0);
            }
        }

        const std::vector<MathVector3d>& getVertices() const
        {
            return mVertices;
        }

        const MathVector3d& getVertex(size_t i)const;

        const MathPlane3d& getPlane() const
        {
            return mPlane;
        }

        void setPlane(const MathPlane3d & aPlane)
        {
            mPlane = aPlane;
        }

        size_t getVertexCount() const
        {
            return mVertices.size();
        }

        void clear()
        {
            mVertices.clear();
            mPlane = MathPlane3d::Zero();
        }

        bool isValid()const;

        /** @brief Remove the vertices at the place of the next one (within 1e-9 of the longest edge), and return whether there
        were any. A polygon with fewer than three places is left as it is. The plane is not computed again.

        A repeated vertex makes an edge of length zero, which has no hyperplane, and doubles every line through it.*/
        bool removeRepeatedVertices();

        /** @brief Remove the vertices in the middle of a side, and return whether there were any: those that the line joining
        their neighbours leaves inside the polygon, or outside by no more than the rounding of the coordinates to floats. A
        polygon keeps three vertices. The plane is not computed again.

        Rounded to floats, such a vertex may be a little inside of the side: the polygon is then not convex, and the lines
        through its vertices are not the corners of a cell.*/
        bool removeFlatVertices();

    private:
        void computePlane();

        std::vector<MathVector3d> mVertices;
        MathPlane3d mPlane;
    };

    inline GeometryConvexPolygon::GeometryConvexPolygon(const MathVector3f & v0, const MathVector3f & v1, const MathVector3f & v2)
    {
        mVertices.push_back(convert<MathVector3d>(v0));
        mVertices.push_back(convert<MathVector3d>(v1));
        mVertices.push_back(convert<MathVector3d>(v2));
        computePlane();
    }

    inline GeometryConvexPolygon::GeometryConvexPolygon(const GeometryConvexPolygon & other)
    {
        mVertices = other.mVertices;
        mPlane = other.mPlane;
    }

    inline GeometryConvexPolygon::GeometryConvexPolygon(const std::vector<MathVector3d> & aList)
    {
        mVertices = aList;
        computePlane();
    }

    inline GeometryConvexPolygon::GeometryConvexPolygon(const std::vector<MathVector3f> & aList)
    {
        for (size_t i = 0; i < aList.size(); i++)
        {
            mVertices.push_back(convert<MathVector3d>(aList[i]));
        }

        computePlane();
    }

    inline GeometryConvexPolygon::GeometryConvexPolygon(const float* anArray, size_t numVertices)
    {
        for (size_t i = 0; i < numVertices; i++)
        {
            mVertices.push_back(MathVector3d(anArray[i * 3 + 0], anArray[i * 3 + 1], anArray[i * 3 + 2]));
        }

        computePlane();
    }

    inline const MathVector3d& GeometryConvexPolygon::getVertex(size_t i)const
    {
        return mVertices[i];
    }

    inline bool GeometryConvexPolygon::removeRepeatedVertices()
    {
        const double cRelativeTolerance = 1e-9;
        const size_t count = mVertices.size();
        double longest = 0.0;
        for (size_t i = 0; i < count; i++)
        {
            longest = std::max(longest, (mVertices[(i + 1) % count] - mVertices[i]).getNorm());
        }

        std::vector<MathVector3d> kept;
        for (size_t i = 0; i < count; i++)
        {
            if ((mVertices[(i + 1) % count] - mVertices[i]).getNorm() > cRelativeTolerance * longest)
            {
                kept.push_back(mVertices[i]);
            }
        }
        if (kept.size() == count || kept.size() < 3)
        {
            return false;
        }
        mVertices.swap(kept);
        return true;
    }

    inline bool GeometryConvexPolygon::removeFlatVertices()
    {
        if (mVertices.size() < 4)
        {
            return false;
        }
        double extent = 0.0;
        MathVector3d normal(0.0, 0.0, 0.0);
        for (size_t i = 0; i < mVertices.size(); i++)
        {
            extent = std::max(extent, std::max(std::fabs(mVertices[i].x), std::max(std::fabs(mVertices[i].y), std::fabs(mVertices[i].z))));
            normal += MathVector3d::cross(mVertices[i] - mVertices[0], mVertices[(i + 1) % mVertices.size()] - mVertices[0]);
        }
        const double length = normal.getNorm();
        if (!(length > 0.0))
        {
            return false;
        }
        normal *= 1.0 / length;
        const double tolerance = 4.0 * std::numeric_limits<float>::epsilon() * extent;
        const double cStraight = 1e-3;
        bool removed = false;
        for (size_t i = 0; i < mVertices.size() && mVertices.size() > 3;)
        {
            const size_t count = mVertices.size();
            const MathVector3d& before = mVertices[(i + count - 1) % count];
            const MathVector3d& after = mVertices[(i + 1) % count];
            const MathVector3d side = after - before;
            // the distance of the vertex out of the side joining its neighbours, times the length of the side
            const double outside = MathVector3d::cross(mVertices[i] - before, side).dot(normal);
            // the corner of a sliver, or of a tiny polygon, is as near: its angle tells it from the middle of a side
            const double nearest = std::min((mVertices[i] - before).getNorm(), (after - mVertices[i]).getNorm());
            if (outside <= std::min(tolerance, cStraight * nearest) * side.getNorm())
            {
                mVertices.erase(mVertices.begin() + long(i));
                removed = true;
                i = i > 0 ? i - 1 : 0;   // its neighbours have changed
            }
            else
            {
                i++;
            }
        }
        return removed;
    }

    inline bool GeometryConvexPolygon::isValid()const
    {
        return getVertexCount() > 0;
    }
}