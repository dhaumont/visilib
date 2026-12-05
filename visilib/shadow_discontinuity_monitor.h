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
    /** @brief What gathers the shadow discontinuities during a query: it traces, on request, the arcs of the events gathered
    so far. traceArcs may be called from any thread while the query adds to it (see ShadowDiscontinuityExtractor).*/
    class ShadowDiscontinuitySource
    {
    public:
        virtual ~ShadowDiscontinuitySource() = default;

        /** @brief Replace someArcs by the arcs of the events gathered so far.*/
        virtual void traceArcs(std::vector<ShadowDiscontinuityArc>& someArcs) const = 0;
    };

    /** @brief A view of the shadow discontinuities of a query, readable from any thread at any time.

    The caller creates it, sets it in VisibilityExactQueryConfiguration::shadowMonitor, and keeps it alive during the query.
    While the query runs, getArcs traces the arcs of the visible cells found so far: the aperture finder adds its cells one
    by one as it certifies them, the sequential solver all at once at its end, when the cells it keeps are known to be free.
    Once the query is over, getArcs gives its final arcs, the same as computeShadowDiscontinuities returns, until the
    next query that uses the monitor starts.*/
    class ShadowDiscontinuityMonitor
    {
    public:
        /** @brief Replace someArcs by the arcs known now: those gathered so far while a query runs, the final ones after it.*/
        void getArcs(std::vector<ShadowDiscontinuityArc>& someArcs) const
        {
            std::lock_guard<std::mutex> lock(mMutex);
            if (mSource != nullptr)
            {
                mSource->traceArcs(someArcs);
            }
            else
            {
                someArcs = mArcs;
            }
        }

        /** @brief Whether a query is gathering its arcs now.*/
        bool isGathering() const
        {
            std::lock_guard<std::mutex> lock(mMutex);
            return mSource != nullptr;
        }

        /** @brief For the query: aSource gathers the arcs from now on (nullptr: the query traces none). The arcs of the
        previous query are dropped.*/
        void attach(const ShadowDiscontinuitySource* aSource)
        {
            std::lock_guard<std::mutex> lock(mMutex);
            mSource = aSource;
            mArcs.clear();
        }

        /** @brief For the query: the gathering is over, someArcs are its final arcs. Waits for a getArcs in progress, after
        which the source may be destroyed.*/
        void detach(const std::vector<ShadowDiscontinuityArc>& someArcs)
        {
            std::lock_guard<std::mutex> lock(mMutex);
            mSource = nullptr;
            mArcs = someArcs;
        }

    private:
        mutable std::mutex mMutex;                          /**< @brief Guards the source and the arcs*/
        const ShadowDiscontinuitySource* mSource = nullptr; /**< @brief The gathering of the query in progress, if any*/
        std::vector<ShadowDiscontinuityArc> mArcs;          /**< @brief The arcs of the last query, once it is over*/
    };
}
