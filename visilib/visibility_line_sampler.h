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

#include <cmath>
#include <functional>
#include <vector>

#include "geometry_convex_polygon.h"
#include "math_arithmetic.h"
#include "math_geometry.h"
#include "math_matrix_4.h"
#include "visilib.h"

namespace visilib
{
    /** @brief A source of random numbers in [0, 1]: a function of the caller, or rand() through MathArithmetic when empty
    (what Monte Carlo has always drawn from).*/
    struct VisibilityRandomSource
    {
        std::function<double()> random;

        double getDouble() const
        {
            return random ? random() : MathArithmetic<double>::getRandom();
        }

        float getFloat() const
        {
            return random ? (float)random() : MathArithmetic<float>::getRandom();
        }
    };

    /** @brief Points and cosine distributed directions on a convex polygon.*/
    class GeometryConvexPolygonRandomSampler
    {
        public:
             GeometryConvexPolygonRandomSampler(const GeometryConvexPolygon& aPolygon,  size_t aCumulativeProbabilityTableSize = 2048,
                                                const VisibilityRandomSource& aRandom = VisibilityRandomSource())
                 : mRandom(aRandom)
             {
                initialize(aPolygon, aCumulativeProbabilityTableSize);
             }

             MathVector3d getSpatialSample()
             {
                int triangle  = 0;
                int vertexCount = mPolygon->getVertexCount();
                if (vertexCount > 2)
                {
                    int randomTriangleChoice = (int)(mRandom.getFloat() * (mCumulativeProbabilityTableSize-1));
                    triangle = mCumulativeProbabilityTable[randomTriangleChoice];
                }
                const std::vector<MathVector3d>& v = mPolygon->getVertices();
                MathVector2d u(getRandom(),getRandom());
                MathVector3d b = MathGeometry::uniformSampleTriangle(u);

                MathVector3d myResult(b.x * v[0          ].x , b.x * v[0          ].y, b.x * v[0         ].z );
                if (vertexCount > 0)
                {
                    myResult += MathVector3d(b.y * v[triangle+1].x , b.y * v[triangle+1].y, b.y * v[triangle+1].z );
                    if (vertexCount > 1)
                    {
                        myResult += MathVector3d(b.z * v[triangle+2].x , b.z * v[triangle+2].y, b.z * v[triangle+2].z );
                    }
                }
                return myResult;
             }


            MathVector3d getDirectionSample()
            {
                MathVector2d u(getRandom(),getRandom());
                MathVector3d d = MathGeometry::cosineSampleHemisphere(u);
                d = mLocalToWorldMatrix.multiply(d);
                return d;
            }
            const double getPolygonArea() const
            {
                return mPolygonArea;
            }

            /* The number of lines to cast so that an aperture of this normalised size is hit with the probability
            confidenceValue. Without an aperture size no count would do: there is no sample to cast. */
            static size_t getSampleCount(double aNormalizedApertureSize, double confidenceValue)
            {
                V_TRACE("APERTURE SIZE:" << aNormalizedApertureSize);
                if (!(aNormalizedApertureSize > 0.0) || !(confidenceValue > 0.0) || !(confidenceValue < 1.0))
                    return 0;
                if (aNormalizedApertureSize >= 1.0)
                    return 1;
                double p = 1.0 - aNormalizedApertureSize;
                double s = (1.0 - confidenceValue);
                return size_t(log(s) / log(p));
            }
        private:

             double getRandom()
             {
                return mRandom.getDouble();
             }
            void initialize(const GeometryConvexPolygon& aPolygon, size_t aCumulativeProbabilityTableSize)
            {
                mCumulativeProbabilityTableSize = (float)aCumulativeProbabilityTableSize;
                mPolygon = &aPolygon;
                mPolygonArea = 0.0;
                if (aPolygon.getVertexCount() < 3)
                {
                    // a point or a segment has no area to sample: the solver draws its points itself
                    return;
                }
                std::vector<double> myTriangleFanArea;
                mPolygonArea = MathGeometry::getTriangleFanAreas(aPolygon, myTriangleFanArea);
                MathGeometry::computeCumulativeProbabilityLookupTable(aCumulativeProbabilityTableSize, myTriangleFanArea, mCumulativeProbabilityTable);
                V_ASSERT(mCumulativeProbabilityTable.size() == aCumulativeProbabilityTableSize);

                MathPlane3d myPlane = aPolygon.getPlane();
                MathVector3d myNormal = myPlane.getNormal();
                myNormal.normalize();
                MathVector3d u,v;
                MathGeometry::getTangentBasis(myNormal, u, v);
                mLocalToWorldMatrix.setOrthogonalBasisInverseTranspose(u, v, myNormal);
                V_TRACE(mLocalToWorldMatrix);
            }
            VisibilityRandomSource mRandom;
            std::vector<int> mCumulativeProbabilityTable;
            const GeometryConvexPolygon* mPolygon;
            float mCumulativeProbabilityTableSize;
            MathMatrixd mLocalToWorldMatrix;
            double mPolygonArea;
    };

    /** @brief Lines between the two query polygons, drawn as Monte Carlo draws them.

    Two polygons: a point and a direction from one of them, cosine distributed, kept when it meets the other, which samples
    the lines between them uniformly. A point or a segment at one end (a point light, or a degenerate polygon) has no
    area for a direction to meet: a point is drawn on each end and joined. A directional light: a point of the receiver,
    and the line through it parallel to the rays of the light (aDirection), back to the plane of the light.

    sample() draws one candidate and says whether it is a line of the query: the caller counts the valid ones.*/
    class VisibilityLineSampler
    {
    public:
        /** @brief The sampler of the lines from q0 to q1; a directional light (aDirection not zero) runs along aDirection.*/
        VisibilityLineSampler(const GeometryConvexPolygon& q0, const GeometryConvexPolygon& q1, const MathVector3d& aDirection,
                              const VisibilityRandomSource& aRandom = VisibilityRandomSource())
            : mQ0(q0), mQ1(q1), mRandom(aRandom), mSampler0(q0, 2048, aRandom), mSampler1(q1, 2048, aRandom), mIsDirectional(!aDirection.isZero(0.0))
        {
            mIsDegenerate = q0.getVertexCount() < 3 || q1.getVertexCount() < 3;
            mAxis = aDirection;
            if (mIsDirectional)
            {
                mAxis.normalize();
            }
            const double totalArea = mSampler0.getPolygonArea() + mSampler1.getPolygonArea();
            mPolygonAreaRatio = totalArea > 0.0 ? mSampler0.getPolygonArea() / totalArea : 0.5;
        }

        /** @brief Draw a line: false when the candidate is no line of the query (to be drawn again).*/
        bool sample(MathVector3d& aBegin, MathVector3d& anEnd)
        {
            if (mIsDirectional)
            {
                anEnd = samplePoint(mQ1, mSampler1);
                return intersectPlane(mQ0.getPlane(), anEnd, mAxis, aBegin);
            }
            if (mIsDegenerate)
            {
                aBegin = samplePoint(mQ0, mSampler0);
                anEnd = samplePoint(mQ1, mSampler1);
                return true;
            }

            const bool isPolygon0Sampled = mRandom.getFloat() < mPolygonAreaRatio;
            GeometryConvexPolygonRandomSampler& sampler = isPolygon0Sampled ? mSampler0 : mSampler1;
            const GeometryConvexPolygon& opposite = isPolygon0Sampled ? mQ1 : mQ0;

            aBegin = sampler.getSpatialSample();
            const MathVector3d direction = sampler.getDirectionSample();
            return intersectPlane(opposite.getPlane(), aBegin, direction, anEnd)
                && MathGeometry::isPointInsidePolygon(opposite, anEnd, MathArithmetic<double>::Tolerance());
        }

    private:
        // a point of a polygon of any vertex count: the point itself, a point of the segment, or of the area
        MathVector3d samplePoint(const GeometryConvexPolygon& aPolygon, GeometryConvexPolygonRandomSampler& aSampler)
        {
            const std::vector<MathVector3d>& v = aPolygon.getVertices();
            if (v.size() == 1)
                return v[0];
            if (v.size() == 2)
            {
                const double t = mRandom.getDouble();
                return v[0] * (1.0 - t) + v[1] * t;
            }
            return aSampler.getSpatialSample();
        }

        /* Where the line from aBegin along aDirection meets aPlane. MathGeometry::getPlaneIntersection asserts the
        point lies on the plane to the tolerance, which the rounding of a long line does not keep: the sampler only
        needs the point, and a line parallel to the plane is no sample. */
        static bool intersectPlane(const MathPlane3d& aPlane, const MathVector3d& aBegin, const MathVector3d& aDirection, MathVector3d& anIntersection)
        {
            const double div = aPlane.mNormal.dot(aDirection);
            if (!(MathArithmetic<double>::getAbs(div) > MathArithmetic<double>::Tolerance()))
                return false;
            anIntersection = aBegin + aDirection * (-aPlane.dot(aBegin) / div);
            return true;
        }

        const GeometryConvexPolygon& mQ0;
        const GeometryConvexPolygon& mQ1;
        VisibilityRandomSource mRandom;
        GeometryConvexPolygonRandomSampler mSampler0;
        GeometryConvexPolygonRandomSampler mSampler1;
        bool mIsDirectional;
        bool mIsDegenerate;
        MathVector3d mAxis;
        double mPolygonAreaRatio;
    };
}
