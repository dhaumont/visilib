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

#include <deque>
#include <cstdint>
#include <vector>
#include "helper_index_table.h"
#include "math_vector_3.h"

namespace visilib
{
    /** @brief The chains of nearly collinear silhouette edges: the segments that follow each other through a shared
    vertex and stay within a distance aDelta of one line, merged in 3D before the line table (see SilhouetteLineTable).

    A rounded input (the vertices of an occluder are floats) breaks a straight edge subdivided into pieces: each piece
    is on its own line, apart from the others by the rounding, and the exact test of the line table keeps them apart.
    A chain takes them back as one line, that through its two end vertices: its other vertices are within aDelta of it.

    The chain is grown at both ends, one segment at a time, through the vertex it shares with the next one (named by
    its address, that of the mesh). A segment joins when every vertex of the chain, and its far end, are within aDelta
    of the line through the new ends (not of the last segment: a fine tessellation of a curve does not drift into one
    line), when the chain does not fold back there and does not close on itself. Where two segments could join, the
    chain stops: a silhouette branching at that vertex.*/
    class SilhouetteEdgeChains
    {
    public:
        /** @brief A segment: its ends, named by the addresses of their vertices, and their coordinates*/
        struct Segment
        {
            const void* mStartKey;
            const void* mEndKey;
            MathVector3d mStart;
            MathVector3d mEnd;
        };

        /** @brief A chain: its ends (its line goes from mStart to mEnd), and its segments with their orientation along
        it (1 from mStart to mEnd, -1 the other way)*/
        struct Chain
        {
            MathVector3d mStart;
            MathVector3d mEnd;
            std::vector<size_t> mSegments;
            std::vector<int> mOrientations;
        };

        /** @brief The chains of someSegments, each segment in one chain; with aDelta <= 0, one chain per segment*/
        static void build(const std::vector<Segment>& someSegments, double aDelta, std::vector<Chain>& someChains)
        {
            someChains.clear();
            someChains.reserve(someSegments.size());
            /* The ends at each vertex: the end 2 i is the start of the segment i, 2 i + 1 its other end; the table has the
            last end at the vertex, and nextEnd the one before it.*/
            HelperIndexTable endsAt;
            std::vector<uint32_t> nextEnd;
            if (aDelta > 0.0)
            {
                endsAt.reserve(2 * someSegments.size());
                nextEnd.assign(2 * someSegments.size(), HelperIndexTable::cNone);
                for (size_t i = 0; i < someSegments.size(); i++)
                {
                    for (size_t end = 0; end < (someSegments[i].mEndKey != someSegments[i].mStartKey ? 2 : 1); end++)
                    {
                        const uint32_t added = uint32_t(2 * i + end);
                        uint32_t& last = endsAt.insert(getKey(end == 0 ? someSegments[i].mStartKey : someSegments[i].mEndKey), added);
                        nextEnd[added] = last == added ? HelperIndexTable::cNone : last;
                        last = added;
                    }
                }
            }
            // the vertices of the chain, in order, and the segments between them
            std::deque<const void*> keys;
            std::deque<MathVector3d> points;
            std::deque<size_t> segments;
            std::deque<int> orientations;
            std::vector<bool> assigned(someSegments.size(), false);
            for (size_t first = 0; first < someSegments.size(); first++)
            {
                if (assigned[first])
                {
                    continue;
                }
                assigned[first] = true;
                const Segment& segment = someSegments[first];
                keys.assign({ segment.mStartKey, segment.mEndKey });
                points.assign({ segment.mStart, segment.mEnd });
                segments.assign(1, first);
                orientations.assign(1, 1);
                if (aDelta > 0.0 && segment.mStartKey != segment.mEndKey)
                {
                    for (int side = 0; side < 2; side++)
                    {
                        const bool atEnd = side == 0;
                        for (;;)
                        {
                            const void* joint = atEnd ? keys.back() : keys.front();
                            const MathVector3d& jointPoint = atEnd ? points.back() : points.front();
                            const MathVector3d& farPoint = atEnd ? points.front() : points.back();
                            size_t found = someSegments.size();
                            int foundCount = 0;
                            // the chain grows only where a single segment can join: their order does not count
                            for (uint32_t end = endsAt.find(getKey(joint)); end != HelperIndexTable::cNone; end = nextEnd[end])
                            {
                                const size_t candidate = end / 2;
                                if (assigned[candidate])
                                {
                                    continue;
                                }
                                const Segment& next = someSegments[candidate];
                                if (next.mStartKey == next.mEndKey)
                                {
                                    continue;
                                }
                                const bool fromJoint = next.mStartKey == joint;
                                const void* otherKey = fromJoint ? next.mEndKey : next.mStartKey;
                                const MathVector3d& other = fromJoint ? next.mEnd : next.mStart;
                                if (isAccepted(keys, points, farPoint, jointPoint, otherKey, other, aDelta))
                                {
                                    found = candidate;
                                    foundCount++;
                                }
                            }
                            if (foundCount != 1)
                            {
                                break;
                            }
                            const Segment& next = someSegments[found];
                            const bool fromJoint = next.mStartKey == joint;
                            assigned[found] = true;
                            if (atEnd)
                            {
                                // along the chain when it leaves the joint
                                keys.push_back(fromJoint ? next.mEndKey : next.mStartKey);
                                points.push_back(fromJoint ? next.mEnd : next.mStart);
                                segments.push_back(found);
                                orientations.push_back(fromJoint ? 1 : -1);
                            }
                            else
                            {
                                // along the chain when it arrives at the joint
                                keys.push_front(fromJoint ? next.mEndKey : next.mStartKey);
                                points.push_front(fromJoint ? next.mEnd : next.mStart);
                                segments.push_front(found);
                                orientations.push_front(fromJoint ? -1 : 1);
                            }
                        }
                    }
                }
                someChains.push_back(Chain());
                Chain& chain = someChains.back();
                chain.mStart = points.front();
                chain.mEnd = points.back();
                chain.mSegments.assign(segments.begin(), segments.end());
                chain.mOrientations.assign(orientations.begin(), orientations.end());
            }
        }

    private:
        /** @brief The key of a vertex in a table: its address*/
        static uint64_t getKey(const void* aVertex)
        {
            return uint64_t(reinterpret_cast<uintptr_t>(aVertex));
        }

        /** @brief Whether the chain of vertices somePoints (named someKeys), of far end aFar and joint aJoint, can be
        extended at aJoint to anOther (named anOtherKey)*/
        static bool isAccepted(const std::deque<const void*>& someKeys, const std::deque<MathVector3d>& somePoints, const MathVector3d& aFar,
                               const MathVector3d& aJoint, const void* anOtherKey, const MathVector3d& anOther, double aDelta)
        {
            for (const void* key : someKeys)
            {
                if (key == anOtherKey)
                {
                    return false;   // the chain would close on itself
                }
            }
            // no fold back at the joint
            if ((aJoint - aFar).dot(anOther - aJoint) <= 0.0)
            {
                return false;
            }
            const MathVector3d axis = anOther - aFar;
            const double length = axis.getNorm();
            if (!(length > 0.0))
            {
                return false;
            }
            for (const MathVector3d& p : somePoints)
            {
                if (MathVector3d::cross(p - aFar, axis).getNorm() > aDelta * length)
                {
                    return false;
                }
            }
            return true;
        }
    };
}
