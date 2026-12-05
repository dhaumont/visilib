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

#include "math_vector_3.h"
#include "silhouette_mesh_face.h"

namespace visilib
{
    class HelperVisualDebugger;

    template<class P, class S>
    class VisibilityExactQuery_;



    /** @brief Interface class for an algorithm performing exact visibility determination in Plucker space  �*/

    template<class P, class S>
    class VisibilitySolver
    {
    public:
        VisibilitySolver(VisibilityExactQuery_<P, S>* aSolver)
            :mDebugger(nullptr),
            mQuery(aSolver)
        {
        }

        virtual ~VisibilitySolver() = default;

        virtual VisibilityResult resolve() = 0;
        void extractStabbingLines(PluckerPolyhedron<P>* myPolyhedron, PluckerPolytope<P>* aPolytope, S tolerance);

        void attachVisualisationDebugger(HelperVisualDebugger* aDebugger) { mDebugger = aDebugger; }

        bool isTimedOut() const
        {
            return mDebugger != nullptr && mDebugger->getTimeout().isOver();
        }

        VisibilityResult conclude(VisibilityResult aResult) const
        {
            return isTimedOut() ? FAILURE : aResult;
        }

    protected:
        /** @brief Whether the edge anEdgeIndex of aFace joins it to a coplanar neighbour: an edge inside a flat region is a
        silhouette for no viewpoint. The faces of a mesh are stored in one array, indexed by their face index, which is
        where the neighbour is found from the face.*/
        static bool isFlatEdge(const SilhouetteMeshFace* aFace, size_t anEdgeIndex)
        {
            const int neighbour = aFace->getNeighbours(anEdgeIndex);
            if (neighbour < 0)
            {
                return false;
            }
            const SilhouetteMeshFace* other = aFace - aFace->getFaceIndex() + neighbour;
            auto normal = [](const SilhouetteMeshFace* f)
            {
                const MathVector3d v0 = convert<MathVector3d>(f->getVertex(0));
                return MathVector3d::cross(convert<MathVector3d>(f->getVertex(1)) - v0, convert<MathVector3d>(f->getVertex(2)) - v0);
            };
            const MathVector3d n0 = normal(aFace);
            const MathVector3d n1 = normal(other);
            return MathVector3d::cross(n0, n1).getNorm() <= 1e-6 * n0.getNorm() * n1.getNorm();
        }

        VisibilityExactQuery_<P, S>* mQuery;
        HelperVisualDebugger* mDebugger;
    };


    template<class P, class S>
    void VisibilitySolver<P, S>::extractStabbingLines(PluckerPolyhedron<P>* myPolyhedron, PluckerPolytope<P>* aPolytope, S tolerance)
    {
        HelperScopedTimer timer(VisibilitySolver<P, S>::mQuery->getStatistic(), STABBING_LINE_EXTRACTION);

        MathPlane3d aPlane0 = VisibilitySolver<P, S>::mQuery->getQueryPolygon(0)->getPlane();
        MathPlane3d aPlane1 = VisibilitySolver<P, S>::mQuery->getQueryPolygon(1)->getPlane();

        if (aPolytope->getExtremalStabbingLinesCount() == 0)
        {
            aPolytope->computeExtremalStabbingLines(myPolyhedron, tolerance);
        }

        if (VisibilitySolver<P, S>::mDebugger != nullptr)
        {
            std::vector<std::pair<MathVector3d, MathVector3d>> lines;
            aPolytope->getExtremalStabbingLinesBackTo3D(lines, aPlane0, aPlane1);
            for (auto line : lines)
            {
                VisibilitySolver<P, S>::mDebugger->addExtremalStabbingLine(convert<MathVector3f>(line.first), convert<MathVector3f>(line.second));
            }
        }

    }
}
