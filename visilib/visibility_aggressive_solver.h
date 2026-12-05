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

#include "visibility_solver.h"
#include "visibility_exact_query.h"
#include "math_matrix_4.h"

namespace visilib
{
    /** @brief TODO */

    template<class P, class S>
    class VisibilityAggressiveSolver : public VisibilitySolver<P, S>
    {
    public:
        VisibilityAggressiveSolver(VisibilityExactQuery_<P, S>* aSolver,
            S tolerance,
            bool detectApertureOnly,
            double minimumNormalizedApertureSize,
            double confidenceValue);

        VisibilityResult resolve();
    private:
        void extractStabbingLines(PluckerPolyhedron<P>* myPolyhedron, PluckerPolytope<P>* aPolytope);

        bool mDetectApertureOnly;
        S mTolerance;
        double mMinimumNormalizedApertureSize;
        double mConfidenceValue;        
        
    };

    template<class P, class S>
    VisibilityAggressiveSolver<P, S>::VisibilityAggressiveSolver(VisibilityExactQuery_<P, S>* mQuery,
                                                                 S tolerance,
                                                                 bool detectApertureOnly,
                                                                 double minimumNormalizedApertureSize,
                                                                 double confidenceValue
                                                                )
        : VisibilitySolver<P, S>(mQuery),
        mTolerance(tolerance),
        mDetectApertureOnly(detectApertureOnly),
        mMinimumNormalizedApertureSize(minimumNormalizedApertureSize),
        mConfidenceValue(confidenceValue)
    {
    }

    class GeometryConvexPolygonRandomSampler
    {
        public:
             GeometryConvexPolygonRandomSampler(const GeometryConvexPolygon& aPolygon,  size_t aCumulativeProbabilityTableSize = 2048)
             {
                initialize(aPolygon, aCumulativeProbabilityTableSize);
             }
             
             MathVector3d getSpatialSample()
             {
                int triangle  = 0;
                int vertexCount = mPolygon->getVertexCount();
                if (vertexCount > 2)
                {
                    int randomTriangleChoice = (int)(MathArithmetic<float>::getRandom() * (mCumulativeProbabilityTableSize-1));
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
                return MathArithmetic<double>::getRandom();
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

                
                MathVector3d myZ(0,0,1);
                myZ = mLocalToWorldMatrix.multiply(myZ);                
            }
            std::vector<int> mCumulativeProbabilityTable;
            const GeometryConvexPolygon* mPolygon;
            float mCumulativeProbabilityTableSize;
            MathMatrixd mLocalToWorldMatrix;
            double mPolygonArea;
    };


    template <class P, class S>
    VisibilityResult VisibilityAggressiveSolver<P, S>::resolve()
    {
        VisibilityResult myGlobalResult = HIDDEN;
        const GeometryConvexPolygon& q0 = *VisibilitySolver<P, S>::mQuery->getQueryPolygon(0);
        const GeometryConvexPolygon& q1 = *VisibilitySolver<P, S>::mQuery->getQueryPolygon(1);
  
        HelperVisualDebugger* myDebugger = VisibilitySolver<P, S>::mDebugger;

        /* How the lines are drawn. Two polygons: a point and a direction from one of them, cosine distributed, kept
        when it meets the other, which samples the lines between them uniformly. A point or a segment at one end
        (a point light, or a degenerate polygon) has no area for a direction to meet: a point is drawn on each end
        and joined. A directional light: a point of the receiver, and the line through it parallel to the axis of
        the query, back to the plane of the light. */
        const bool isDirectional = VisibilitySolver<P, S>::mQuery->getConfiguration().lightType == VisibilityExactQueryConfiguration::DIRECTIONAL_LIGHT;
        const bool isDegenerate = q0.getVertexCount() < 3 || q1.getVertexCount() < 3;
        MathVector3d myAxis = MathGeometry::getGravityCenter(q1) - MathGeometry::getGravityCenter(q0);
        myAxis.normalize();

        GeometryConvexPolygonRandomSampler sampler0(q0, 2048);
        GeometryConvexPolygonRandomSampler sampler1(q1, 2048);

        // a point of a polygon of any vertex count: the point itself, a point of the segment, or of the area
        auto samplePoint = [](const GeometryConvexPolygon& aPolygon, GeometryConvexPolygonRandomSampler& aSampler)
        {
            const std::vector<MathVector3d>& v = aPolygon.getVertices();
            if (v.size() == 1)
                return v[0];
            if (v.size() == 2)
            {
                const double t = MathArithmetic<double>::getRandom();
                return v[0] * (1.0 - t) + v[1] * t;
            }
            return aSampler.getSpatialSample();
        };

        /* Where the line from aBegin along aDirection meets aPlane. MathGeometry::getPlaneIntersection asserts the
        point lies on the plane to the tolerance, which the rounding of a long line does not keep: the solver only
        needs the point, and a line parallel to the plane is no sample. */
        auto intersectPlane = [](const MathPlane3d& aPlane, const MathVector3d& aBegin, const MathVector3d& aDirection, MathVector3d& anIntersection)
        {
            const double div = aPlane.mNormal.dot(aDirection);
            if (!(MathArithmetic<double>::getAbs(div) > MathArithmetic<double>::Tolerance()))
                return false;
            anIntersection = aBegin + aDirection * (-aPlane.dot(aBegin) / div);
            return true;
        };

        double totalArea = sampler0.getPolygonArea() + sampler1.getPolygonArea();
        double polygonAreaRatio = sampler0.getPolygonArea() / (totalArea);
        size_t sampleCount = GeometryConvexPolygonRandomSampler::getSampleCount(mMinimumNormalizedApertureSize, mConfidenceValue);
        V_TRACE("SAMPLES COUNT:" << sampleCount);
        if (myDebugger != nullptr)
        {
            myDebugger->setProgress(0.0);
        }
        for (size_t i = 0; i < sampleCount;)
        {
            if (VisibilitySolver<P, S>::isTimedOut())
            {
                  return FAILURE;
            }

            MathVector3d myBegin;
            MathVector3d myEnd;
            bool isSampleValid = false;

            if (isDirectional)
            {
                myEnd = samplePoint(q1, sampler1);
                isSampleValid = intersectPlane(q0.getPlane(), myEnd, myAxis, myBegin);
            }
            else if (isDegenerate)
            {
                myBegin = samplePoint(q0, sampler0);
                myEnd = samplePoint(q1, sampler1);
                isSampleValid = true;
            }
            else
            {
                bool isTriangle0WhichIsSampled = MathArithmetic<float>::getRandom() < polygonAreaRatio;

                GeometryConvexPolygonRandomSampler& sampler = isTriangle0WhichIsSampled ? sampler0 : sampler1;
                const GeometryConvexPolygon& myOppositePolyhon = isTriangle0WhichIsSampled ? q1 : q0;

                myBegin  = sampler.getSpatialSample();
                MathVector3d myDirection = sampler.getDirectionSample();

                if (intersectPlane(myOppositePolyhon.getPlane(), myBegin, myDirection, myEnd))
                {
                    if (MathGeometry::isPointInsidePolygon(myOppositePolyhon,myEnd, MathArithmetic<double>::Tolerance()))
                    {
                        isSampleValid = true;
                    }
                }
            }

            if (isSampleValid)
            {
                i+=1;
                if (myDebugger != nullptr)
                {
                    // every line cast is a sampling line; those the occluders leave free are also stabbing lines
                    myDebugger->addSamplingLine(convert<MathVector3f>(myBegin), convert<MathVector3f>(myEnd));
                    myDebugger->setProgress(double(i) / double(sampleCount));
                }
                bool hasIntersection = VisibilitySolver<P, S>::mQuery->hasSceneIntersection(myBegin,myEnd);
                
                if (!hasIntersection)
                {                

                    if (VisibilitySolver<P, S>::mDebugger != nullptr)
                    {
                        VisibilitySolver<P, S>::mDebugger->addStabbingLine(convert<MathVector3f>(myBegin), convert<MathVector3f>(myEnd));
                    }

                    if (mDetectApertureOnly) 
                        return VISIBLE;
                    else
                        myGlobalResult = VISIBLE;   
                }
            }
        }

        return VisibilitySolver<P, S>::conclude(myGlobalResult);

    }



}
