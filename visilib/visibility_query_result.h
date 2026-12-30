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

#include <memory>
#include <string>

#include "helper_statistic_collector.h"
#include "helper_timeout.h"
#include "helper_visual_debugger.h"
#include "visibility_event.h"
#include "visibility_light_geometry.h"
#include "visibility_split_tree.h"
#include "visilib.h"
#include "helper_trace_log.h"

namespace visilib
{
    /** @brief The cells of a query in its own arithmetic: the complex of Plucker polytopes (the polyhedron and the cells)
    and what is needed to read them (see VisibilityCellComplex_). The query creates it in the result when it starts, since
    the arithmetic and the family of lines are only known then; the post-processings read it through its virtuals.*/
    class VisibilityCellComplex
    {
    public:
        virtual ~VisibilityCellComplex() {}

        /** @brief The cells the complex holds.*/
        virtual size_t getCellCount() const = 0;

        /** @brief The cells kept as visible, and as undecided (none unless a post-processing asked for them).*/
        virtual size_t getVisibleCellCount() const = 0;
        virtual size_t getUndecidedCellCount() const = 0;

        /** @brief The visibility measure of the kept cells: the share of the lines through both polygons the visible
        cells hold, and the undecided ones, in percent (see VisibilityLineMeasure). False when the measure was not
        prepared (VisibilityExactQueryConfiguration::computeVisibilityMeasure).*/
        virtual bool computeFormFactor(double& aVisiblePercentage, double& anUndecidedPercentage) = 0;

        /** @brief The shadow discontinuities of the visible cells (see ShadowDiscontinuityExtractor). False when they were not
        asked for (VisibilityExactQueryConfiguration::computeShadowDiscontinuities).*/
        virtual bool computeShadowDiscontinuities(std::vector<ShadowDiscontinuityArc>& someArcs) = 0;
    };

    /** @brief What an exact query computes, and the means to follow and control it while it runs.

    Phase 1 (computeVisibility) fills it: the verdict, the cells of the query (VisibilityCellComplex), the light and the
    receiver the query really used, and the history of its splits when a post-processing needs it. Phase 2 reads it, as
    many times as needed. A query cannot run without one: the cells it works on are those of its result.

    The result also carries the debugging information of its query (an optional HelperVisualDebugger, which another
    thread may read while the query runs) and the timeout that stops it. Running a new query on a result drops all that
    the previous one left.*/
    class VisibilityQueryResult
    {
    public:
        VisibilityQueryResult() {}
        VisibilityQueryResult(const VisibilityQueryResult&) = delete;
        VisibilityQueryResult& operator=(const VisibilityQueryResult&) = delete;

        /** @brief Drop what the last query left: the verdict, the cells, the light and the split tree. The debugger is
        cleared by the next query (which may be followed live), the timeout is kept.*/
        void clear()
        {
            mVisibility = UNKNOWN;
            mComplete = false;
            mLight = VisibilityLightGeometry();
            mSplitTree.reset();
            mCellComplex.reset();
            mMonsterCasePath.clear();
            mStatistics = HelperQueryStatistics();
        }

        /** @brief The verdict of the query.*/
        VisibilityResult getVisibility() const { return mVisibility; }

        /** @brief Whether the query searched every line (no early stop, no Monte Carlo, no timeout, no failure): the
        post-processings need it.*/
        bool isComplete() const { return mComplete; }

        /** @brief The light and the receiver the query used (the polygons clipped against each other, the enlarged receiver,
        the center of a point light, the axis of a directional light).*/
        const VisibilityLightGeometry& getLight() const { return mLight; }

        /** @brief The counters and the timers of the query, also after a timeout or a failure (all zero when it did not
        start).*/
        const HelperQueryStatistics& getStatistics() const { return mStatistics; }

        /** @brief The JSON of the monster case the query wrote before it stopped, empty when it wrote none (see
        VisibilityExactQueryConfiguration::monsterCaseFolder). A query that wrote one is not complete.*/
        const std::string& getMonsterCasePath() const { return mMonsterCasePath; }

        /** @brief The history of the splits of the query, when it was recorded (null otherwise).*/
        std::shared_ptr<const VisibilitySplitTree> getSplitTree() const { return mSplitTree; }

        /** @brief The cells of the query (null before a query ran).*/
        VisibilityCellComplex* getCellComplex() const { return mCellComplex.get(); }

        /** @brief The visible and the undecided cells the query kept (see VisibilityCellComplex).*/
        size_t getVisibleCellCount() const { return mCellComplex != nullptr ? mCellComplex->getVisibleCellCount() : 0; }
        size_t getUndecidedCellCount() const { return mCellComplex != nullptr ? mCellComplex->getUndecidedCellCount() : 0; }

        /** @brief Phase 2: the analytical form factor, as the share of the lines through both polygons left visible
        (for an area light the form factor itself, for a point light the solid angle, for a directional light the area
        of the receiver), and the share of the undecided cells, in percent. The query must have been complete and asked
        for the measure (VisibilityExactQueryConfiguration::computeVisibilityMeasure); false otherwise. Can be called
        again: it is computed from the cells each time.*/
        bool computeFormFactor(double& aVisiblePercentage, double& anUndecidedPercentage) const
        {
            aVisiblePercentage = 0.0;
            anUndecidedPercentage = 0.0;
            const bool ok = mComplete && mCellComplex != nullptr && mCellComplex->computeFormFactor(aVisiblePercentage, anUndecidedPercentage);
            if (mTraceId != 0)
            {
                HelperTraceLog::writePhase2(mTraceFile, mTraceId, "VisibilityQueryResult::computeFormFactor", ok,
                    ",\"visible\":" + HelperTraceLog::writeDouble(aVisiblePercentage) + ",\"undecided\":" + HelperTraceLog::writeDouble(anUndecidedPercentage));
            }
            return ok;
        }

        /** @brief Phase 2: the shadow discontinuities on the receiver, one arc per maximal free range of each event of the
        visible cells. The query must have asked for them (VisibilityExactQueryConfiguration::computeShadowDiscontinuities).
        Returns whether they are complete: after a timeout, the arcs are those of the cells found visible so far. Can be
        called again: they are traced from the cells each time.*/
        bool computeShadowDiscontinuities(std::vector<ShadowDiscontinuityArc>& someArcs) const
        {
            someArcs.clear();
            const bool ok = mCellComplex != nullptr && mCellComplex->computeShadowDiscontinuities(someArcs) && mComplete;
            if (mTraceId != 0)
            {
                HelperTraceLog::writePhase2(mTraceFile, mTraceId, "VisibilityQueryResult::computeShadowDiscontinuities", ok,
                    ",\"arcs\":" + std::to_string(someArcs.size()));
            }
            return ok;
        }

        /** @brief Draw the arcs in the debugger, as polylines sampled along their family, the arcs that bound the umbra
        apart (see HelperVisualDebugger::addUmbraBoundary). They are lifted off the receiver plane by a hair towards the
        light, so that they are drawn over the receiver rather than in it. Nothing without a debugger.*/
        void addToDebugger(const std::vector<ShadowDiscontinuityArc>& someArcs) const
        {
            const std::vector<MathVector3d>& receiver = mLight.getReceiver();
            if (mDebugger == nullptr || receiver.empty())
            {
                return;
            }
            const MathVector3d sourceCenter = VisibilityLightGeometry::getCenter(mLight.getSource());
            const double lift = 1e-3 * (receiver[0] - VisibilityLightGeometry::getCenter(receiver)).getNorm();
            for (const ShadowDiscontinuityArc& arc : someArcs)
            {
                MathVector3d offset = arc.mFrame.getNormal() * lift;
                if (arc.mFrame.getSignedDistance(sourceCenter) < 0.0)
                {
                    offset *= -1.0;
                }
                const std::vector<MathVector2d> polyline = arc.toPolyline(arc.mType == ShadowDiscontinuityArc::CONIC ? 32 : 2);
                for (size_t i = 1; i < polyline.size(); i++)
                {
                    const MathVector3f a = convert<MathVector3f>(arc.toPoint3D(polyline[i - 1]) + offset);
                    const MathVector3f b = convert<MathVector3f>(arc.toPoint3D(polyline[i]) + offset);
                    if (arc.mContainment == ShadowDiscontinuityArc::UMBRA_BOUNDARY)
                    {
                        mDebugger->addUmbraBoundary(a, b);
                    }
                    else
                    {
                        mDebugger->addShadowDiscontinuity(a, b);
                    }
                }
            }
        }

        /** @brief Give the result a debugger of its own (kept until the result dies), and return it.*/
        HelperVisualDebugger* enableDebugger()
        {
            if (mOwnedDebugger == nullptr)
            {
                mOwnedDebugger.reset(new HelperVisualDebugger());
            }
            mDebugger = mOwnedDebugger.get();
            return mDebugger;
        }

        /** @brief Use a debugger of the caller instead (it must outlive the queries run on the result); null goes back to
        the result's own debugger, if any.*/
        void attachDebugger(HelperVisualDebugger* aDebugger)
        {
            mDebugger = aDebugger != nullptr ? aDebugger : mOwnedDebugger.get();
        }

        /** @brief The debugger the query writes to (null when none).*/
        HelperVisualDebugger* getDebugger() const { return mDebugger; }

        /** @brief The wall clock budget and the stop request of the query: those of the debugger when there is one (the
        callers that set them there are still read), else the result's own.*/
        HelperTimeout& getTimeout() { return mDebugger != nullptr ? mDebugger->getTimeout() : mTimeout; }
        const HelperTimeout& getTimeout() const { return mDebugger != nullptr ? mDebugger->getTimeout() : mTimeout; }

        /** @name Written by the query*/
        /** @{ */
        void setVisibility(VisibilityResult aVisibility, bool aComplete)
        {
            mVisibility = aVisibility;
            mComplete = aComplete;
        }
        void setLight(const VisibilityLightGeometry& aLight) { mLight = aLight; }
        void setStatistics(const HelperQueryStatistics& someStatistics) { mStatistics = someStatistics; }
        void setMonsterCasePath(const std::string& aPath) { mMonsterCasePath = aPath; }
        void setCellComplex(VisibilityCellComplex* aCellComplex) { mCellComplex.reset(aCellComplex); }
        /** @brief The trace the Phase 2 calls are logged to, with the id of the call of the query (0: none; see
        VisibilityExactQueryConfiguration::trace).*/
        void setTrace(const std::string& aFile, uint64_t anId)
        {
            mTraceFile = aFile;
            mTraceId = anId;
        }
        /** @brief Start a split tree, owned by the result (see getSplitTree).*/
        VisibilitySplitTree* createSplitTree()
        {
            mSplitTree = std::make_shared<VisibilitySplitTree>();
            return mSplitTree.get();
        }
        /** @} */

    private:
        VisibilityResult mVisibility = UNKNOWN;
        bool mComplete = false;
        VisibilityLightGeometry mLight;
        std::shared_ptr<VisibilitySplitTree> mSplitTree;
        std::unique_ptr<VisibilityCellComplex> mCellComplex;
        std::unique_ptr<HelperVisualDebugger> mOwnedDebugger;
        HelperVisualDebugger* mDebugger = nullptr;
        HelperTimeout mTimeout;
        std::string mTraceFile;
        uint64_t mTraceId = 0;
        std::string mMonsterCasePath;
        HelperQueryStatistics mStatistics;
    };
}
