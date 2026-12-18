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
#include <vector>
#include <map>
#include <mutex>
#include <atomic>
#include "math_vector_3.h"
#include "visilib.h"
#include "helper_timeout.h"
#include <fstream>

namespace visilib
{
    /** @brief Container for debugging information collected during visibility determination operations

    The container allows to store the stabbing lines, the edges processed and the occluder triangle processed.
    The usage of this container is optional.
    An helperDebugVisualization instance must be attached to the different classes such that they can store debugging information
    */
    class HelperVisualDebugger
    {
    public:
        HelperVisualDebugger();

        ~HelperVisualDebugger();

        /** @brief Clear the container */
        void clear();

        /** @brief Copy the stored lines and triangles, and the removed edges with their ids and touch counts, into
        aCopy, under the lock of both. A client that draws the debug data of a query running in another thread draws
        from such a copy, taken now and then: holding the lock for as long as it draws would make the solver wait at
        every line it records. The counters, timings, measures and progress are not copied. */
        void copyTo(HelperVisualDebugger& aCopy) const;

        /** @brief Record that the solver touched the occluder edge [aBegin, anEnd] (split the cells with it). anEdgeId is the
        unique id of the edge given by the caller, the index of its hyperplane in the polyhedron of the query. The first
        time an id is given, the edge is added to getRemovedEdges with a count of 1; each further time, its count (see
        getRemovedEdgeTouchCounts) is incremented. */
        void addRemovedEdge(size_t anEdgeId, const MathVector3f& aBegin, const MathVector3f& anEnd);

        /** @brief Add a stabbing line in 3D space */
        void addStabbingLine(const MathVector3f& aBegin, const MathVector3f& anEnd);

        /** @brief Add a sampling line, used to collect occluders, in 3D space: to the blocked ones when it hits an
        occluder (aIsBlocked), to the free ones otherwise */
        void addSamplingLine(const MathVector3f& aBegin, const MathVector3f& anEnd, bool aIsBlocked);

        /** @brief Add extreaml stabbing line of a polytope, in 3D space */
        void addExtremalStabbingLine(const MathVector3f& aBegin, const MathVector3f& anEnd);

        /** @brief Add a piece of a shadow discontinuity traced on the receiver, in 3D space */
        void addShadowDiscontinuity(const MathVector3f& aBegin, const MathVector3f& anEnd);

        /** @brief Add a piece of a shadow discontinuity that bounds the umbra (see ShadowContainment): kept apart from the
        other discontinuities, so that it can be drawn in its own colour.*/
        void addUmbraBoundary(const MathVector3f& aBegin, const MathVector3f& anEnd);

        /** @brief Add an occluder triangle that has been processed*/
        void addRemovedTriangle(const MathVector3f& a1, const MathVector3f& a2, const MathVector3f& a3);

        /** @brief Return a mesh containing the removed triangles for visualization purposes*/
        const GeometryTriangleMeshDescription& getRemovedTriangles() const;

        /** @brief Return a mesh containing the stabbing lines for visualization purposes*/
        const GeometryTriangleMeshDescription& getStabbingLines() const;

        /** @brief Return a mesh containing the extremal stabbing lines for visualization purposes*/
        const GeometryTriangleMeshDescription& getExtremalStabbingLines() const;

        /** @brief Return a mesh containing the free sampling lines (no occluder hit) for visualization purposes*/
        const GeometryTriangleMeshDescription& getSamplingLines() const;

        /** @brief Return a mesh containing the blocked sampling lines (an occluder hit) for visualization purposes*/
        const GeometryTriangleMeshDescription& getBlockedSamplingLines() const;

        /** @brief Return a mesh containing the pieces of the shadow discontinuities for visualization purposes*/
        const GeometryTriangleMeshDescription& getShadowDiscontinuities() const;

        const GeometryTriangleMeshDescription& getUmbraBoundaries() const;

        /** @brief Return a mesh containing the removed edges for visualization purposes: each edge once, in the order they
        were first touched, the k-th edge being the vertices 2 k and 2 k + 1*/
        const GeometryTriangleMeshDescription& getRemovedEdges() const;

        /** @brief Return the id of each removed edge (see addRemovedEdge), in the order of getRemovedEdges*/
        const std::vector<size_t>& getRemovedEdgeIds() const;

        /** @brief Return how many times the solver touched each removed edge, in the order of getRemovedEdges*/
        const std::vector<size_t>& getRemovedEdgeTouchCounts() const;

        /** @brief Return the largest of getRemovedEdgeTouchCounts (0 when no edge was touched)*/
        size_t getRemovedEdgeMaximumTouchCount() const;

        /** @brief Return the counters for the different types of information stored in the debugger*/
        std::map<std::string, int>& getCounters();

        /** @brief Return the timings for the different types of information stored in the debugger*/
        std::map<std::string, double>& getTimings();

        /** @brief Return the measurements of the query, the values that are neither tallies nor times*/
        std::map<std::string, double>& getMeasures();

        /** @brief Return the wall clock budget the solvers interrupt the query with.

        The timeout is part of the debugger because the debugger is what a client attaches to
        be told more about a query, and a query without a debugger has no time limit: only the
        client who sets a budget can be told the answer is missing. */
        /* The share of its work a solver that knows it has done, from 0 to 1, for a client that watches the query
        from another thread; negative when the solver does not tell (the exact solvers). Reset by clear(). */
        void setProgress(double aProgress) { mProgress = aProgress; }
        double getProgress() const { return mProgress; }

        /* The share of the lines from the source to the receiver still taken for visible, and that of the cells left
        undecided, in percent (see VisibilityExactQueryConfiguration::computeVisibilityMeasure): updated as the query runs,
        the first one decreasing to its final value. Negative when not measured. Reset by clear(). */
        void setVisibilityMeasure(double aVisible, double anUndecided) { mVisibleMeasure = aVisible; mUndecidedMeasure = anUndecided; }
        double getVisibleMeasure() const { return mVisibleMeasure; }
        double getUndecidedMeasure() const { return mUndecidedMeasure; }

        /* Set when the query has found a line from the source to the receiver no occluder blocks: the two are visible,
        whatever the rest of the query finds. Read from another thread. Reset by clear(). */
        void setVisibilityProven() { mVisibilityProven = true; }
        bool isVisibilityProven() const { return mVisibilityProven; }

        HelperTimeout& getTimeout();

        /** @brief Return the wall clock budget the solvers interrupt the query with*/
        const HelperTimeout& getTimeout() const;

        /** @brief The lock of the stored lines and triangles. Every add and clear takes it: a client that reads them
        while a query runs in another thread holds it for as long as it reads (the arrays move as they grow). The
        counters, timings and measures are not under it: read them once the query is over.*/
        std::mutex& getMutex() const { return mMutex; }

        /** @brief Set whether the statistics of a query are displayed when it ends*/
        void setDisplayStatistics(bool aFlag);

        /** @brief Return whether the statistics of a query are displayed when it ends*/
        bool getDisplayStatistics() const;

#ifdef OUTPUT_DEBUG_FILE
        std::ofstream& getDebugOutput() { return mDebugOutput; };
#endif
    private:
        /** @brief Point each mesh description at its array (see copyTo); the lock is held by the caller*/
        void pointDescriptions();

        std::vector<MathVector3f> mSplittingEdgeArray;   /** <@brief The array of edges that have been processed, each once*/
        std::map<size_t, size_t> mSplittingEdgeSlots;    /** <@brief The place of each processed edge in the arrays, by its id*/
        std::vector<size_t> mSplittingEdgeIds;           /** <@brief The id of each processed edge, in the order of the array*/
        std::vector<size_t> mSplittingEdgeTouchCounts;   /** <@brief How many times each processed edge was touched, in the order of the array*/
        size_t mSplittingEdgeMaximumTouchCount = 0;      /** <@brief The largest of mSplittingEdgeTouchCounts*/
        std::vector<MathVector3f> mRemovedTriangleArray; /** <@brief The array of triangles that have been processed*/
        std::vector<MathVector3f> mStabbingLineArray;    /** <@brief The array of stabbing lines that have been processed*/
        std::vector<MathVector3f> mSamplingLineArray;   /** <@brief The array of the free sampling lines that have been processed*/
        std::vector<MathVector3f> mBlockedSamplingLineArray;   /** <@brief The array of the blocked sampling lines that have been processed*/
        std::vector<MathVector3f> mShadowDiscontinuityArray;     /** <@brief The array of the pieces of the shadow discontinuities*/
        std::vector<MathVector3f> mUmbraBoundaryArray;           /** <@brief The array of the pieces of the shadow discontinuities that bound the umbra*/
        std::vector<MathVector3f> mExtremalStabbingLineArray;   /** <@brief The array of extremal stabbbing lines that have been processed*/

        GeometryTriangleMeshDescription mSplittingEdgeInformation;     /** <@brief The mesh containing the removed edges for visualization purposes*/
        GeometryTriangleMeshDescription mRemovedTriangleInformation;   /** <@brief The mesh containing the removed triangles for visualization purposes*/
        GeometryTriangleMeshDescription mStabbingLineInformation;      /** <@brief The mesh containing the removed stabbing lines for visualization purposes*/
        GeometryTriangleMeshDescription mSamplingLineInformation;      /** <@brief The mesh containing the free sampling lines for visualization purposes*/
        GeometryTriangleMeshDescription mBlockedSamplingLineInformation;   /** <@brief The mesh containing the blocked sampling lines for visualization purposes*/
        GeometryTriangleMeshDescription mShadowDiscontinuityInformation;    /** <@brief The mesh containing the shadow discontinuities for visualization purposes*/
        GeometryTriangleMeshDescription mUmbraBoundaryInformation;          /** <@brief The mesh containing the umbra boundaries for visualization purposes*/
        GeometryTriangleMeshDescription mExtremalStabbingLineInformation;   /** <@brief The mesh containing the extremal stabbing lines for visualization purposes*/

        std::map<std::string, int>    mCounters; /** <@brief The counters for the different types of information stored in the debugger*/
        std::map<std::string, double> mTimings; /** <@brief The timings for the different types of information stored in the debugger*/
        std::map<std::string, double> mMeasures; /** <@brief The measurements of the query, kept beside the tallies and the times*/

        HelperTimeout mTimeout; /** <@brief The wall clock budget the solvers interrupt the query with*/
        mutable std::mutex mMutex; /** <@brief See getMutex*/
        std::atomic<double> mProgress{ -1.0 }; /** <@brief See getProgress*/
        std::atomic<bool> mVisibilityProven{ false };  /** <@brief See isVisibilityProven*/
        std::atomic<double> mVisibleMeasure{ -1.0 };   /** <@brief See getVisibleMeasure*/
        std::atomic<double> mUndecidedMeasure{ -1.0 }; /** <@brief See getUndecidedMeasure*/

        bool mDisplayStatistics; /** <@brief Whether the statistics of a query are displayed when it ends*/
#ifdef OUTPUT_DEBUG_FILE
        std::ofstream mDebugOutput;
#endif
    };

    inline HelperVisualDebugger::HelperVisualDebugger()
        : mDisplayStatistics(true)
    {

#ifdef OUTPUT_DEBUG_FILE
        mDebugOutput.open("debug.txt");
#endif
        clear();
    }

    inline HelperVisualDebugger::~HelperVisualDebugger()
    {
#ifdef OUTPUT_DEBUG_FILE
        mDebugOutput.close();
#endif
    }

    inline void HelperVisualDebugger::addRemovedEdge(size_t anEdgeId, const MathVector3f& aBegin, const MathVector3f& anEnd)
    {
        std::lock_guard<std::mutex> myLock(mMutex);
        auto found = mSplittingEdgeSlots.find(anEdgeId);
        if (found != mSplittingEdgeSlots.end())
        {
            const size_t count = ++mSplittingEdgeTouchCounts[found->second];
            mSplittingEdgeMaximumTouchCount = std::max(mSplittingEdgeMaximumTouchCount, count);
            return;
        }

        mSplittingEdgeSlots[anEdgeId] = mSplittingEdgeIds.size();
        mSplittingEdgeIds.push_back(anEdgeId);
        mSplittingEdgeTouchCounts.push_back(1);
        mSplittingEdgeMaximumTouchCount = std::max<size_t>(mSplittingEdgeMaximumTouchCount, 1);
        mSplittingEdgeArray.push_back(aBegin);
        mSplittingEdgeArray.push_back(anEnd);

        mSplittingEdgeInformation.vertexCount = mSplittingEdgeArray.size();
        mSplittingEdgeInformation.vertexArray = &mSplittingEdgeArray[0];
    }

    inline void HelperVisualDebugger::addStabbingLine(const MathVector3f& aBegin, const MathVector3f& anEnd)
    {
        std::lock_guard<std::mutex> myLock(mMutex);
        mStabbingLineArray.push_back(aBegin);
        mStabbingLineArray.push_back(anEnd);

        mStabbingLineInformation.vertexCount = mStabbingLineArray.size();
        mStabbingLineInformation.vertexArray = &mStabbingLineArray[0];
    }

    inline void HelperVisualDebugger::addSamplingLine(const MathVector3f& aBegin, const MathVector3f& anEnd, bool aIsBlocked)
    {
        std::lock_guard<std::mutex> myLock(mMutex);
        std::vector<MathVector3f>& lines = aIsBlocked ? mBlockedSamplingLineArray : mSamplingLineArray;
        GeometryTriangleMeshDescription& information = aIsBlocked ? mBlockedSamplingLineInformation : mSamplingLineInformation;
        lines.push_back(aBegin);
        lines.push_back(anEnd);

        information.vertexCount = lines.size();
        information.vertexArray = &lines[0];
    }

    inline void HelperVisualDebugger::addShadowDiscontinuity(const MathVector3f& aBegin, const MathVector3f& anEnd)
    {
        std::lock_guard<std::mutex> myLock(mMutex);
        mShadowDiscontinuityArray.push_back(aBegin);
        mShadowDiscontinuityArray.push_back(anEnd);

        mShadowDiscontinuityInformation.vertexCount = mShadowDiscontinuityArray.size();
        mShadowDiscontinuityInformation.vertexArray = &mShadowDiscontinuityArray[0];
    }

    inline const GeometryTriangleMeshDescription& HelperVisualDebugger::getShadowDiscontinuities() const
    {
        return mShadowDiscontinuityInformation;
    }

    inline void HelperVisualDebugger::addUmbraBoundary(const MathVector3f& aBegin, const MathVector3f& anEnd)
    {
        std::lock_guard<std::mutex> myLock(mMutex);
        mUmbraBoundaryArray.push_back(aBegin);
        mUmbraBoundaryArray.push_back(anEnd);

        mUmbraBoundaryInformation.vertexCount = mUmbraBoundaryArray.size();
        mUmbraBoundaryInformation.vertexArray = &mUmbraBoundaryArray[0];
    }

    inline const GeometryTriangleMeshDescription& HelperVisualDebugger::getUmbraBoundaries() const
    {
        return mUmbraBoundaryInformation;
    }

    inline void HelperVisualDebugger::addExtremalStabbingLine(const MathVector3f& aBegin, const MathVector3f& anEnd)
    {
        std::lock_guard<std::mutex> myLock(mMutex);
        mExtremalStabbingLineArray.push_back(aBegin);
        mExtremalStabbingLineArray.push_back(anEnd);

        mExtremalStabbingLineInformation.vertexCount = mExtremalStabbingLineArray.size();
        mExtremalStabbingLineInformation.vertexArray = &mExtremalStabbingLineArray[0];
    }
    inline void  HelperVisualDebugger::addRemovedTriangle(const MathVector3f& a1, const MathVector3f& a2, const MathVector3f& a3)
    {
        std::lock_guard<std::mutex> myLock(mMutex);
        mRemovedTriangleArray.push_back(a1);
        mRemovedTriangleArray.push_back(a2);
        mRemovedTriangleArray.push_back(a3);

        mRemovedTriangleInformation.vertexCount = mRemovedTriangleArray.size();
        mRemovedTriangleInformation.vertexArray = &mRemovedTriangleArray[0];
    }

    inline void HelperVisualDebugger::clear()
    {
        std::lock_guard<std::mutex> myLock(mMutex);

#ifdef OUTPUT_DEBUG_FILE
        mDebugOutput.close();
        mDebugOutput.open("debug.txt");
        mDebugOutput.clear();
#endif
        mSplittingEdgeArray.clear();
        mSplittingEdgeSlots.clear();
        mSplittingEdgeIds.clear();
        mSplittingEdgeTouchCounts.clear();
        mSplittingEdgeMaximumTouchCount = 0;
        mRemovedTriangleArray.clear();
        mStabbingLineArray.clear();
        mSamplingLineArray.clear();
        mBlockedSamplingLineArray.clear();
        mExtremalStabbingLineArray.clear();
        mShadowDiscontinuityArray.clear();
        mUmbraBoundaryArray.clear();

        mSplittingEdgeInformation.vertexCount = 0;
        mSplittingEdgeInformation.vertexArray = nullptr;

        mSamplingLineInformation.vertexCount = 0;
        mSamplingLineInformation.vertexArray = nullptr;
        mBlockedSamplingLineInformation.vertexCount = 0;
        mBlockedSamplingLineInformation.vertexArray = nullptr;

        mStabbingLineInformation.vertexCount = 0;
        mStabbingLineInformation.vertexArray = nullptr;

        mRemovedTriangleInformation.vertexCount = 0;
        mRemovedTriangleInformation.vertexArray = nullptr;

        mExtremalStabbingLineInformation.vertexCount = 0;
        mExtremalStabbingLineInformation.vertexArray = nullptr;
        mShadowDiscontinuityInformation.vertexCount = 0;
        mShadowDiscontinuityInformation.vertexArray = nullptr;
        mUmbraBoundaryInformation.vertexCount = 0;
        mUmbraBoundaryInformation.vertexArray = nullptr;

        /* The tallies, the times and the measures are of the query that ran, not of the
        debugger that outlived it. The query merges its own statistics into these maps at its
        end, and a map it chooses not to write — a statistic that records work which did not
        happen is left out — would otherwise keep showing what some earlier query did: the
        client that reuses one debugger would be told the fat rays of its last run were
        traced in this one. */
        mCounters.clear();
        mTimings.clear();
        mMeasures.clear();

        /* A query clears the debugger before it starts, and the budget is a query long one,
        so the clock is set back here rather than left running from whenever the debugger was
        built. */
        mTimeout.restart();
        mProgress = -1.0;
        mVisibleMeasure = -1.0;
        mVisibilityProven = false;
        mUndecidedMeasure = -1.0;
    }

    inline void HelperVisualDebugger::copyTo(HelperVisualDebugger& aCopy) const
    {
        if (&aCopy == this)
            return;
        std::scoped_lock myLock(mMutex, aCopy.mMutex);
        aCopy.mSplittingEdgeArray = mSplittingEdgeArray;
        aCopy.mSplittingEdgeSlots = mSplittingEdgeSlots;
        aCopy.mSplittingEdgeIds = mSplittingEdgeIds;
        aCopy.mSplittingEdgeTouchCounts = mSplittingEdgeTouchCounts;
        aCopy.mSplittingEdgeMaximumTouchCount = mSplittingEdgeMaximumTouchCount;
        aCopy.mRemovedTriangleArray = mRemovedTriangleArray;
        aCopy.mStabbingLineArray = mStabbingLineArray;
        aCopy.mSamplingLineArray = mSamplingLineArray;
        aCopy.mBlockedSamplingLineArray = mBlockedSamplingLineArray;
        aCopy.mShadowDiscontinuityArray = mShadowDiscontinuityArray;
        aCopy.mUmbraBoundaryArray = mUmbraBoundaryArray;
        aCopy.mExtremalStabbingLineArray = mExtremalStabbingLineArray;
        aCopy.pointDescriptions();
    }

    inline void HelperVisualDebugger::pointDescriptions()
    {
        auto point = [](GeometryTriangleMeshDescription& aDescription, std::vector<MathVector3f>& anArray)
        {
            aDescription.vertexCount = anArray.size();
            aDescription.vertexArray = anArray.empty() ? nullptr : &anArray[0];
        };
        point(mSplittingEdgeInformation, mSplittingEdgeArray);
        point(mRemovedTriangleInformation, mRemovedTriangleArray);
        point(mStabbingLineInformation, mStabbingLineArray);
        point(mSamplingLineInformation, mSamplingLineArray);
        point(mBlockedSamplingLineInformation, mBlockedSamplingLineArray);
        point(mShadowDiscontinuityInformation, mShadowDiscontinuityArray);
        point(mUmbraBoundaryInformation, mUmbraBoundaryArray);
        point(mExtremalStabbingLineInformation, mExtremalStabbingLineArray);
    }

    inline const GeometryTriangleMeshDescription& HelperVisualDebugger::getRemovedTriangles() const
    {
        return mRemovedTriangleInformation;
    }

    inline const GeometryTriangleMeshDescription& HelperVisualDebugger::getStabbingLines() const
    {
        return mStabbingLineInformation;
    }

    inline const GeometryTriangleMeshDescription& HelperVisualDebugger::getExtremalStabbingLines() const
    {
        return mExtremalStabbingLineInformation;
    }

    inline const GeometryTriangleMeshDescription& HelperVisualDebugger::getSamplingLines() const
    {
        return mSamplingLineInformation;
    }

    inline const GeometryTriangleMeshDescription& HelperVisualDebugger::getBlockedSamplingLines() const
    {
        return mBlockedSamplingLineInformation;
    }

    inline const GeometryTriangleMeshDescription& HelperVisualDebugger::getRemovedEdges() const
    {
        return mSplittingEdgeInformation;
    }

    inline const std::vector<size_t>& HelperVisualDebugger::getRemovedEdgeIds() const
    {
        return mSplittingEdgeIds;
    }

    inline const std::vector<size_t>& HelperVisualDebugger::getRemovedEdgeTouchCounts() const
    {
        return mSplittingEdgeTouchCounts;
    }

    inline size_t HelperVisualDebugger::getRemovedEdgeMaximumTouchCount() const
    {
        return mSplittingEdgeMaximumTouchCount;
    }

    inline std::map<std::string, int>& HelperVisualDebugger::getCounters()
    {
        return mCounters;
    }

    inline std::map<std::string, double>& HelperVisualDebugger::getTimings()
    {
        return mTimings;
    }

    inline std::map<std::string, double>& HelperVisualDebugger::getMeasures()
    {
        return mMeasures;
    }

    inline HelperTimeout& HelperVisualDebugger::getTimeout()
    {
        return mTimeout;
    }

    inline const HelperTimeout& HelperVisualDebugger::getTimeout() const
    {
        return mTimeout;
    }

    inline void HelperVisualDebugger::setDisplayStatistics(bool aFlag)
    {
        mDisplayStatistics = aFlag;
    }

    inline bool HelperVisualDebugger::getDisplayStatistics() const
    {
        return mDisplayStatistics;
    }
}
