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
#include <limits>
#include "math_vector_3.h"

namespace visilib
{
    template<class S>
    class GeometryAABB_;

    typedef GeometryAABB_<float> GeometryAABBf;
    typedef GeometryAABB_<double> GeometryAABBd;

    /** @brief An axis-aligned bounding box in 3D space.
       @param S the coordinates representation (float, double)
       The default box is empty (its minimum above its maximum): growing it by a point gives the box of that point.
    */
    template<class S>
    class GeometryAABB_
    {
    public:
        /** @brief An empty box.*/
        GeometryAABB_()
            : mMin(std::numeric_limits<S>::max(), std::numeric_limits<S>::max(), std::numeric_limits<S>::max()),
            mMax(-std::numeric_limits<S>::max(), -std::numeric_limits<S>::max(), -std::numeric_limits<S>::max())
        {
        }

        /** @brief The box of a single point.*/
        explicit GeometryAABB_(const MathVector3_<S>& aPoint)
            : mMin(aPoint),
            mMax(aPoint)
        {
        }

        GeometryAABB_(const MathVector3_<S>& aMin, const MathVector3_<S>& aMax)
            : mMin(aMin),
            mMax(aMax)
        {
        }

        const MathVector3_<S>& getMin() const
        {
            return mMin;
        }

        const MathVector3_<S>& getMax() const
        {
            return mMax;
        }

        void init(const MathVector3_<S>& aMin, const MathVector3_<S>& aMax)
        {
            mMin = aMin;
            mMax = aMax;
        }

        /** @brief Whether the box holds no point (its minimum above its maximum).*/
        bool isEmpty() const
        {
            return mMin.x > mMax.x;
        }

        /** @brief Grow the box to hold aPoint.*/
        void grow(const MathVector3_<S>& aPoint)
        {
            mMin = MathVector3_<S>(std::min(mMin.x, aPoint.x), std::min(mMin.y, aPoint.y), std::min(mMin.z, aPoint.z));
            mMax = MathVector3_<S>(std::max(mMax.x, aPoint.x), std::max(mMax.y, aPoint.y), std::max(mMax.z, aPoint.z));
        }

        /** @brief Grow the box to hold aBox (an empty aBox changes nothing).*/
        void grow(const GeometryAABB_& aBox)
        {
            if (aBox.isEmpty())
            {
                return;
            }
            mMin = MathVector3_<S>(std::min(mMin.x, aBox.mMin.x), std::min(mMin.y, aBox.mMin.y), std::min(mMin.z, aBox.mMin.z));
            mMax = MathVector3_<S>(std::max(mMax.x, aBox.mMax.x), std::max(mMax.y, aBox.mMax.y), std::max(mMax.z, aBox.mMax.z));
        }

        /** @brief The center of the box, (min + max) / 2.*/
        MathVector3_<S> getCenter() const
        {
            return (mMin + mMax) * S(0.5);
        }

        /** @brief The size of the box along each axis, max - min.*/
        MathVector3_<S> getExtent() const
        {
            return mMax - mMin;
        }

        /** @brief The length of the diagonal of the box.*/
        S getDiagonal() const
        {
            return getExtent().getNorm();
        }

    private:
        MathVector3_<S> mMin;   /**< @brief The minimum corner*/
        MathVector3_<S> mMax;   /**< @brief The maximum corner*/
    };
}
