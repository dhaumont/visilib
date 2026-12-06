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
#include "visibility_line_sampler.h"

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

    template <class P, class S>
    VisibilityResult VisibilityAggressiveSolver<P, S>::resolve()
    {
        VisibilityResult myGlobalResult = HIDDEN;
        const GeometryConvexPolygon& q0 = *VisibilitySolver<P, S>::mQuery->getQueryPolygon(0);
        const GeometryConvexPolygon& q1 = *VisibilitySolver<P, S>::mQuery->getQueryPolygon(1);
  
        HelperVisualDebugger* myDebugger = VisibilitySolver<P, S>::mDebugger;

        /* How the lines are drawn: see VisibilityLineSampler. */
        const bool isDirectional = VisibilitySolver<P, S>::mQuery->getConfiguration().lightType == VisibilityExactQueryConfiguration::DIRECTIONAL_LIGHT;
        VisibilityLineSampler lineSampler(q0, q1, isDirectional);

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
            const bool isSampleValid = lineSampler.sample(myBegin, myEnd);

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
