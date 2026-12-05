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

#include <mutex>
#include <vector>

#include "visibility_event.h"

namespace visilib
{
    /** @brief A view of the shadow discontinuities of a query, readable from any thread at any time.

    The caller creates it, sets it in VisibilityExactQueryConfiguration::shadowMonitor, and keeps it alive during the query.
    While the query runs, getTraces gives the traces of the discontinuities of the visible cells found so far: each cell
    traces the ranges it adds once, keeps them (see PluckerPolytope::getShadowTraces) and hands them here, so that reading
    the view computes nothing. The aperture finder adds its cells one by one as it certifies them, the sequential solver
    all at once at its end, when the cells it keeps are known to be free. Once the query is over, getArcs gives its final
    arcs, the same as computeShadowDiscontinuities returns, and getTraces their traces, until the next query that uses the
    monitor starts.*/
    class ShadowDiscontinuityMonitor
    {
    public:
        /** @brief Replace someTraces by the traces known now: those of the cells found so far while a query runs, those of
        the final arcs after it. Copies them: nothing is traced.*/
        void getTraces(std::vector<ShadowDiscontinuityTrace>& someTraces) const
        {
            std::lock_guard<std::mutex> lock(mMutex);
            someTraces = mTraces;
        }

        /** @brief Replace someArcs by the final arcs of the last query (empty while a query runs).*/
        void getArcs(std::vector<ShadowDiscontinuityArc>& someArcs) const
        {
            std::lock_guard<std::mutex> lock(mMutex);
            someArcs = mArcs;
        }

        /** @brief Whether a query is gathering its discontinuities now.*/
        bool isGathering() const
        {
            std::lock_guard<std::mutex> lock(mMutex);
            return mGathering;
        }

        /** @brief For the query: forget the previous query, and nothing is gathered (the query traces no discontinuity).*/
        void clear()
        {
            std::lock_guard<std::mutex> lock(mMutex);
            mGathering = false;
            mTraces.clear();
            mArcs.clear();
        }

        /** @brief For the query: forget the previous query, and gather the traces of this one from now on.*/
        void start()
        {
            std::lock_guard<std::mutex> lock(mMutex);
            mGathering = true;
            mTraces.clear();
            mArcs.clear();
        }

        /** @brief For the query: append the traces of a visible cell, computed once for it.*/
        void addTraces(const std::vector<ShadowDiscontinuityTrace>& someTraces)
        {
            std::lock_guard<std::mutex> lock(mMutex);
            mTraces.insert(mTraces.end(), someTraces.begin(), someTraces.end());
        }

        /** @brief For the query: the gathering is over, someArcs are its final arcs. The traces of the cells give way to
        those of the final arcs, joined over the cells and classified over all of them.*/
        void finish(const std::vector<ShadowDiscontinuityArc>& someArcs)
        {
            std::vector<ShadowDiscontinuityTrace> traces;
            traces.reserve(someArcs.size());
            for (const ShadowDiscontinuityArc& arc : someArcs)
            {
                traces.push_back(ShadowDiscontinuityTrace(arc));
            }
            std::lock_guard<std::mutex> lock(mMutex);
            mGathering = false;
            mArcs = someArcs;
            mTraces.swap(traces);
        }

    private:
        mutable std::mutex mMutex;                          /**< @brief Guards everything below*/
        bool mGathering = false;                            /**< @brief Whether a query is gathering its traces*/
        std::vector<ShadowDiscontinuityTrace> mTraces;      /**< @brief The traces of the cells so far, or of the final arcs*/
        std::vector<ShadowDiscontinuityArc> mArcs;          /**< @brief The final arcs of the last query, once it is over*/
    };
}
