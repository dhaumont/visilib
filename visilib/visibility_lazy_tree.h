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
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include "math_vector_3.h"
#include "math_line_halfspace.h"

namespace visilib
{
    /** @brief A tree of the lines from a polygon (the anchor), grown by the points that ask what they see: Mora et al.,
    "Lazy visibility evaluation for exact soft shadows" (2012), and its first-hit version for the ambient occlusion,
    "Analytic Ambient Occlusion using Exact from-Polygon Visibility".

    An inner node holds the hyperplane of the line of an occluder edge, its children the lines on either side of it. A
    leaf holds the occluders its lines may still meet. The tree starts as one leaf with every occluder. A query pushes
    down the lines through one point, as convex fragments of a polygon they cross, cut at the nodes; a fragment reaching
    a leaf with occluders left takes one of them (from a random start), replaces the leaf by the cells of its edges, and sends the
    others to the new leaves (see grow). Only the parts of the tree some point asks for are ever made. Nothing is computed
    in the space of the lines but signs: an occluder goes to the side of a hyperplane that holds all the lines from a
    vertex of the anchor to one of its own, to both sides when they are not all on one (Theorem 1 of the paper).

    Many occluders of a leaf miss the fragment that reaches it. They are tested against it first: the tree grows from one
    that meets it, and not at all when none does, until the leaf has been asked often enough to be worth settling for all
    its lines. The papers always grow, which makes most of the nodes for one fragment each.

    The anchor is the light for the soft shadows, the lit surface for the ambient occlusion. Every line is oriented from
    the anchor, and the occluders must lie in front of it, and before the far end of the lines: the tree decides on
    lines, not on segments (see VisibilityLazyOccluders, which clips them).

    An occluder is opaque when crossing it settles the question: the leaf of the lines crossing it is BLOCKED. Otherwise
    (an occluder that may lie beyond the radius of the ambient occlusion) that leaf keeps it as a hit, with the occluders
    that may lie in front of it.

    An occluder whose plane cuts the anchor is crossed by lines of both directions: there are two cells of lines
    crossing it, the edges all on their positive side or all on their negative side. The papers make one of them only,
    which loses the shadow of the other.*/
    class VisibilityLazyTree
    {
    public:
        struct Statistics
        {
            size_t occluders = 0;   /**< @brief The occluders of the tree*/
            size_t nodes = 0;       /**< @brief The nodes made, those of the trees dropped by a restart included*/
            size_t growths = 0;     /**< @brief The leaves replaced by the cells of an occluder*/
            size_t restarts = 0;    /**< @brief The times the tree went over its budget and started again*/
            size_t visited = 0;     /**< @brief The nodes the queries went through*/
            size_t queries = 0;
        };

        /** @brief What a fragment has reached.*/
        struct Leaf
        {
            bool blocked = false;             /**< @brief Every line of the fragment crosses an opaque occluder*/
            const std::vector<int>* hits = nullptr;   /**< @brief The other occluders every line of it crosses (null: none)*/
        };

        /** @brief Start a tree without occluders for the lines from anAnchor (a convex polygon, a segment or a point).
        aSeed picks the occluders at random; the answers do not depend on it.*/
        void reset(const std::vector<MathVector3d>& anAnchor, uint32_t aSeed = 1)
        {
            mAnchor = anAnchor;
            mSeed = aSeed;
            mOccluders.clear();
            mPoints.clear();
            mEdges.clear();
            mNodes.clear();
            mLists.clear();
            mFreeLists.clear();
            mListEntries = 0;
            mStatistics = Statistics();
            mScale = 1e-30;
            for (const MathVector3d& p : mAnchor)
            {
                growScale(p);
            }
        }

        /** @brief Add an occluder: a convex polygon, someLines[i] the two points giving the line of its edge from vertex i to
        the next one (the edge of the face the polygon was clipped from: longer, and the same for its neighbour). Before
        the first query. False when it is degenerate, or in the plane of the anchor: it then blocks nothing.*/
        bool addOccluder(const std::vector<MathVector3d>& aPolygon, const std::vector<std::pair<MathVector3d, MathVector3d>>& someLines, bool anOpaque)
        {
            Occluder occluder;
            MathVector3d normal(0, 0, 0);
            for (size_t i = 1; i + 1 < aPolygon.size(); i++)
            {
                normal += MathVector3d::cross(aPolygon[i] - aPolygon[0], aPolygon[i + 1] - aPolygon[0]);
            }
            const double length = normal.getNorm();
            if (!(length > 0.0))
            {
                return false;
            }
            occluder.normal = normal * (1.0 / length);
            occluder.offset = occluder.normal.dot(aPolygon[0]);
            occluder.opaque = anOpaque;
            for (const MathVector3d& p : aPolygon)
            {
                growScale(p);
            }
            const double tolerance = cPlaneTolerance * mScale;
            for (const MathVector3d& p : mAnchor)
            {
                const double distance = occluder.normal.dot(p) - occluder.offset;
                occluder.front = occluder.front || distance > tolerance;
                occluder.back = occluder.back || distance < -tolerance;
            }
            if (!occluder.front && !occluder.back)
            {
                return false;
            }
            occluder.firstPoint = int(mPoints.size());
            occluder.pointCount = int(aPolygon.size());
            mPoints.insert(mPoints.end(), aPolygon.begin(), aPolygon.end());
            occluder.firstEdge = int(mEdges.size());
            for (const std::pair<MathVector3d, MathVector3d>& line : someLines)
            {
                Edge edge;
                if (makeEdge(line.first, line.second, edge))
                {
                    mEdges.push_back(edge);
                }
            }
            occluder.edgeCount = int(mEdges.size()) - occluder.firstEdge;
            if (occluder.edgeCount == 0)
            {
                mPoints.resize(size_t(occluder.firstPoint));
                return false;
            }
            mOccluders.push_back(occluder);
            mStatistics.occluders = mOccluders.size();
            return true;
        }

        size_t getOccluderCount() const { return mOccluders.size(); }

        /** @brief The plane of an occluder, of unit normal: normal.x = offset.*/
        const MathVector3d& getNormal(int anOccluder) const { return mOccluders[size_t(anOccluder)].normal; }
        double getOffset(int anOccluder) const { return mOccluders[size_t(anOccluder)].offset; }

        /** @brief The size of the coordinates of the anchor and of the occluders.*/
        double getScale() const { return mScale; }

        /** @brief The largest number of nodes kept (and four times that of occluders in the leaves): a tree over it starts
        again before the next query.*/
        void setNodeBudget(size_t aCount) { mNodeBudget = std::max<size_t>(1, aCount); }

        const Statistics& getStatistics() const { return mStatistics; }

        /** @brief Push the lines crossing the convex polygon aPolygon (or segment) down the tree, growing it where needed.

        @param anEpsilon: the forms smaller than it are zero
        @param aPoint: the question of the point the lines go through (see ShadowPoint in VisibilityLazyShadow):
        - getHalfSpace(D, L): the form of the hyperplane (D, L), D of unit length, on the line through a point of aPolygon,
          affine in that point (see MathLineForms)
        - isSettled(hits, fragment): whether the occluders the fragment crosses already, possibly none, settle it whatever
          the others are: it is then given as blocked. Called before matters
        - getPriority(occluder, fragment): positive, the tree grows from the highest first (cUsesPriority; else from any)
        - matters(occluder, fragment): false when crossing the occluder changes nothing for the fragment
        - visit(leaf, fragment): gets each fragment of aPolygon with what its lines cross*/
        template <class Point>
        void query(const std::vector<MathVector3d>& aPolygon, double anEpsilon, Point& aPoint)
        {
            if (mNodes.empty() || mNodes.size() > mNodeBudget || mListEntries > 4 * mNodeBudget + mOccluders.size())
            {
                restart();
            }
            mStatistics.queries++;
            size_t top = 0;
            push(top, 0).assign(aPolygon.begin(), aPolygon.end());
            while (top > 0)
            {
                top--;
                int n = mStack[top].node;
                mPolygon.swap(mStack[top].polygon);
                bool alive = true;
                while (alive)
                {
                    mStatistics.visited++;
                    if (mNodes[size_t(n)].left < 0)
                    {
                        if (mNodes[size_t(n)].list >= 0)
                        {
                            const std::vector<int>& list = mLists[size_t(mNodes[size_t(n)].list)];
                            const int hits = mNodes[size_t(n)].hits;
                            if (aPoint.isSettled(hits >= 0 ? &mLists[size_t(hits)] : nullptr, mPolygon))
                            {
                                Leaf leaf;
                                leaf.blocked = true;
                                aPoint.visit(leaf, mPolygon);
                                break;
                            }
                            const size_t start = size_t(nextRandom()) % list.size();
                            size_t chosen = start;
                            double highest = -1.0;
                            for (size_t i = 0; i < list.size(); i++)
                            {
                                const size_t pick = (start + i) % list.size();
                                const double priority = aPoint.getPriority(list[pick], mPolygon);
                                if (priority > highest && isMet(list[pick], aPoint, anEpsilon))
                                {
                                    chosen = pick;
                                    highest = priority;
                                    if (!Point::cUsesPriority)
                                    {
                                        break;
                                    }
                                }
                            }
                            if (highest >= 0.0 || size_t(mNodes[size_t(n)].missed++) > cMissedShare * list.size())
                            {
                                grow(n, chosen);
                                continue;
                            }
                        }
                        const Node& node = mNodes[size_t(n)];
                        Leaf leaf;
                        leaf.blocked = node.blocked;
                        leaf.hits = node.hits >= 0 ? &mLists[size_t(node.hits)] : nullptr;
                        aPoint.visit(leaf, mPolygon);
                        break;
                    }
                    const Node& node = mNodes[size_t(n)];
                    const Edge& edge = mEdges[size_t(node.edge)];
                    const MathLineHalfSpace h = aPoint.getHalfSpace(edge.direction, edge.location);
                    bool negative = false, positive = false;
                    mValues.resize(mPolygon.size());
                    for (size_t i = 0; i < mPolygon.size(); i++)
                    {
                        double f = h.evaluate(mPolygon[i]);
                        if (std::fabs(f) <= anEpsilon)
                        {
                            f = 0.0;
                        }
                        mValues[i] = f;
                        negative = negative || f < 0.0;
                        positive = positive || f > 0.0;
                    }
                    if (!positive)
                    {
                        n = node.left;
                    }
                    else if (!negative)
                    {
                        n = node.right;
                    }
                    else
                    {
                        const int left = node.left, right = node.right;
                        std::vector<MathVector3d>& other = push(top, right);
                        cut(mPolygon, mValues, mNegative, other);
                        const size_t least = mPolygon.size() == 2 ? 2 : 3;
                        if (other.size() < least)
                        {
                            top--;
                        }
                        alive = mNegative.size() >= least;
                        mPolygon.swap(mNegative);
                        n = left;
                    }
                }
            }
        }

    private:
        /** @brief The line of an edge, as a hyperplane: its direction, of unit length, and its moment.*/
        struct Edge
        {
            MathVector3d direction;
            MathVector3d location;
        };

        struct Occluder
        {
            MathVector3d normal = MathVector3d(0, 0, 0);
            double offset = 0.0;
            int firstPoint = 0, pointCount = 0;
            int firstEdge = 0, edgeCount = 0;
            bool front = false;     /**< @brief Some of the anchor is in front of its plane: lines cross it with every edge on its negative side*/
            bool back = false;      /**< @brief Some is behind it: with every edge on its positive side*/
            bool opaque = true;
        };

        struct Node
        {
            int left = -1;          /**< @brief The lines on the negative side of the edge (-1: a leaf)*/
            int right = -1;
            int edge = -1;
            int list = -1;          /**< @brief A leaf: the list of its occluders still to insert (-1: none)*/
            int hits = -1;          /**< @brief A leaf: the list of the occluders its lines cross (-1: none)*/
            int missed = 0;         /**< @brief A leaf: the fragments its occluders still to insert all missed*/
            bool blocked = false;   /**< @brief A leaf: its lines cross an opaque occluder*/
        };

        struct Fragment
        {
            int node = 0;
            std::vector<MathVector3d> polygon;
        };

        static constexpr double cPlaneTolerance = 1e-10;   /**< @brief Of the scale: a point on a plane*/
        static constexpr size_t cMissedShare = 4;          /**< @brief A leaf with n occluders grows for good after this times n fragments met none*/
        static constexpr double cFormTolerance = 1e-13;    /**< @brief Of the squared scale: a line meeting an edge*/

        void growScale(const MathVector3d& p)
        {
            mScale = std::max(mScale, std::max(std::fabs(p.x), std::max(std::fabs(p.y), std::fabs(p.z))));
        }

        /** @brief The hyperplane of the line from a to b, computed from the two points in one order, so that the two faces
        of an edge get opposite ones, exactly. False when they are the same point.*/
        static bool makeEdge(const MathVector3d& a, const MathVector3d& b, Edge& anEdge)
        {
            const bool swapped = b.x < a.x || (b.x == a.x && (b.y < a.y || (b.y == a.y && b.z < a.z)));
            const MathVector3d& p = swapped ? b : a;
            const MathVector3d& q = swapped ? a : b;
            const MathVector3d d = q - p;
            const double length = d.getNorm();
            if (!(length > 0.0))
            {
                return false;
            }
            const double scale = (swapped ? -1.0 : 1.0) / length;
            anEdge.direction = d * scale;
            anEdge.location = MathVector3d::cross(p, d) * scale;
            return true;
        }

        /** @brief Whether some line of the fragment mPolygon may cross an occluder that matters to aPoint: none does when
        one edge has them all on its outer side.*/
        template <class Point>
        bool isMet(int anOccluder, const Point& aPoint, double anEpsilon) const
        {
            if (!aPoint.matters(anOccluder, mPolygon))
            {
                return false;
            }
            const Occluder& occluder = mOccluders[size_t(anOccluder)];
            bool front = occluder.front, back = occluder.back;
            for (int e = 0; e < occluder.edgeCount && (front || back); e++)
            {
                const Edge& edge = mEdges[size_t(occluder.firstEdge + e)];
                const MathLineHalfSpace h = aPoint.getHalfSpace(edge.direction, edge.location);
                bool negative = false, positive = false;
                for (const MathVector3d& x : mPolygon)
                {
                    const double f = h.evaluate(x);
                    negative = negative || f < -anEpsilon;
                    positive = positive || f > anEpsilon;
                }
                front = front && negative;
                back = back && positive;
            }
            return front || back;
        }

        std::vector<MathVector3d>& push(size_t& aTop, int aNode)
        {
            if (aTop == mStack.size())
            {
                mStack.emplace_back();
            }
            Fragment& fragment = mStack[aTop++];
            fragment.node = aNode;
            fragment.polygon.clear();
            return fragment.polygon;
        }

        /** @brief Cut a convex polygon, or a segment, where its values change sign.*/
        static void cut(const std::vector<MathVector3d>& aPolygon, const std::vector<double>& someValues, std::vector<MathVector3d>& aNegative, std::vector<MathVector3d>& aPositive)
        {
            aNegative.clear();
            aPositive.clear();
            const size_t count = aPolygon.size();
            for (size_t i = 0; i < count; i++)
            {
                const double fa = someValues[i];
                if (fa <= 0.0)
                {
                    aNegative.push_back(aPolygon[i]);
                }
                if (fa >= 0.0)
                {
                    aPositive.push_back(aPolygon[i]);
                }
                if (count == 2 && i == 1)
                {
                    break;   // a segment has one edge
                }
                const size_t j = i + 1 == count ? 0 : i + 1;
                const double fb = someValues[j];
                if ((fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0))
                {
                    const MathVector3d x = aPolygon[i] + (aPolygon[j] - aPolygon[i]) * (fa / (fa - fb));
                    aNegative.push_back(x);
                    aPositive.push_back(x);
                }
            }
        }

        int newList()
        {
            if (!mFreeLists.empty())
            {
                const int list = mFreeLists.back();
                mFreeLists.pop_back();
                return list;
            }
            mLists.emplace_back();
            return int(mLists.size()) - 1;
        }

        int storeList(const std::vector<int>& someOccluders)
        {
            if (someOccluders.empty())
            {
                return -1;
            }
            const int list = newList();
            mLists[size_t(list)] = someOccluders;
            mListEntries += someOccluders.size();
            return list;
        }

        /** @brief Take the content of a list, and free it.*/
        void takeList(int aList, std::vector<int>& someOccluders)
        {
            someOccluders.clear();
            if (aList >= 0)
            {
                mListEntries -= mLists[size_t(aList)].size();
                someOccluders.swap(mLists[size_t(aList)]);
                mFreeLists.push_back(aList);
            }
        }

        /** @brief Back to a single leaf holding every occluder.*/
        void restart()
        {
            if (!mNodes.empty())
            {
                mStatistics.restarts++;
            }
            mNodes.clear();
            mLists.clear();
            mFreeLists.clear();
            mListEntries = 0;
            mRandom = mSeed * 2654435761u + 1u;
            std::vector<int> all(mOccluders.size());
            for (size_t i = 0; i < all.size(); i++)
            {
                all[i] = int(i);
            }
            Node root;
            root.list = storeList(all);
            mNodes.push_back(root);
            mStatistics.nodes++;
        }

        uint32_t nextRandom()
        {
            // xorshift: enough to pick an occluder
            mRandom ^= mRandom << 13;
            mRandom ^= mRandom >> 17;
            mRandom ^= mRandom << 5;
            if (mRandom == 0)
            {
                mRandom = 1;
            }
            return mRandom;
        }

        /** @brief Whether every line from the anchor crossing both occluders crosses aFront first: the anchor is on one side
        of the plane of aFront, and aBack on the other.*/
        bool isBehind(int aBack, int aFront) const
        {
            const Occluder& front = mOccluders[size_t(aFront)];
            if (front.front && front.back)
            {
                return false;
            }
            const Occluder& back = mOccluders[size_t(aBack)];
            const double sign = front.front ? 1.0 : -1.0;
            const double tolerance = cPlaneTolerance * mScale;
            for (int i = 0; i < back.pointCount; i++)
            {
                if (sign * (front.normal.dot(mPoints[size_t(back.firstPoint + i)]) - front.offset) > tolerance)
                {
                    return false;
                }
            }
            return true;
        }

        /** @brief Send the occluders to the sides of the edge the lines from the anchor to them are on (Theorem 1): to both
        when they are on both, or all meet the edge.*/
        void distribute(int anEdge, const std::vector<int>& someOccluders, std::vector<int>& aNegative, std::vector<int>& aPositive)
        {
            aNegative.clear();
            aPositive.clear();
            const Edge& edge = mEdges[size_t(anEdge)];
            mForms.clear();
            for (const MathVector3d& p : mAnchor)
            {
                mForms.push_back(MathLineForms::throughSourcePoint(edge.direction, edge.location, 1.0, p));
            }
            const double epsilon = cFormTolerance * mScale * mScale;
            for (int o : someOccluders)
            {
                const Occluder& occluder = mOccluders[size_t(o)];
                bool negative = false, positive = false;
                for (int i = 0; i < occluder.pointCount && !(negative && positive); i++)
                {
                    const MathVector3d& x = mPoints[size_t(occluder.firstPoint + i)];
                    for (const MathLineHalfSpace& h : mForms)
                    {
                        const double f = h.evaluate(x);
                        negative = negative || f < -epsilon;
                        positive = positive || f > epsilon;
                    }
                }
                if (negative || !positive)
                {
                    aNegative.push_back(o);
                }
                if (positive || !negative)
                {
                    aPositive.push_back(o);
                }
            }
        }

        void makeLeaf(int aNode, const std::vector<int>& someOccluders, const std::vector<int>& someHits)
        {
            const int list = storeList(someOccluders);
            const int hits = storeList(someHits);
            Node& node = mNodes[size_t(aNode)];
            node.list = list;
            node.hits = hits;
        }

        /** @brief The cells of the lines crossing anOccluder with every edge from aFirst on on one side (the negative one
        when aNegative), under the leaf aNode: each edge sends the lines out of it to a leaf, with those of someOccluders
        they may meet.*/
        void growChain(int aNode, int anOccluder, int aFirst, bool aNegative, std::vector<int>& someOccluders, const std::vector<int>& someHits)
        {
            const Occluder& occluder = mOccluders[size_t(anOccluder)];
            std::vector<int> negative, positive;
            for (int e = aFirst; e < occluder.edgeCount; e++)
            {
                const int edge = occluder.firstEdge + e;
                distribute(edge, someOccluders, negative, positive);
                const int left = splitNode(aNode, edge);
                makeLeaf(aNegative ? left + 1 : left, aNegative ? positive : negative, someHits);
                someOccluders.swap(aNegative ? negative : positive);
                aNode = aNegative ? left : left + 1;
            }
            if (occluder.opaque)
            {
                mNodes[size_t(aNode)].blocked = true;
                return;
            }
            // a hit: what is behind it is hidden, the former hits included
            std::vector<int> hits;
            for (int h : someHits)
            {
                if (!isBehind(h, anOccluder))
                {
                    hits.push_back(h);
                }
            }
            hits.push_back(anOccluder);
            someOccluders.erase(std::remove_if(someOccluders.begin(), someOccluders.end(), [this, anOccluder](int o) { return isBehind(o, anOccluder); }), someOccluders.end());
            makeLeaf(aNode, someOccluders, hits);
        }

        /** @brief Make aNode an inner node of anEdge; its children are left (returned) and left + 1.*/
        int splitNode(int aNode, int anEdge)
        {
            const int left = int(mNodes.size());
            mNodes.emplace_back();
            mNodes.emplace_back();
            mStatistics.nodes += 2;
            Node& node = mNodes[size_t(aNode)];
            node.left = left;
            node.right = left + 1;
            node.edge = anEdge;
            return left;
        }

        /** @brief Replace the leaf aNode by the cells of one of its occluders, the one at aPick in its list.*/
        void grow(int aNode, size_t aPick)
        {
            mStatistics.growths++;
            std::vector<int> occluders, hits;
            takeList(mNodes[size_t(aNode)].list, occluders);
            takeList(mNodes[size_t(aNode)].hits, hits);
            mNodes[size_t(aNode)].list = -1;
            mNodes[size_t(aNode)].hits = -1;
            const int chosen = occluders[aPick];
            occluders[aPick] = occluders.back();
            occluders.pop_back();
            const Occluder& occluder = mOccluders[size_t(chosen)];
            if (occluder.front && occluder.back)
            {
                // crossed in both directions: a cell on either side of the first edge
                std::vector<int> negative, positive;
                distribute(occluder.firstEdge, occluders, negative, positive);
                const int left = splitNode(aNode, occluder.firstEdge);
                growChain(left, chosen, 1, true, negative, hits);
                growChain(left + 1, chosen, 1, false, positive, hits);
            }
            else
            {
                growChain(aNode, chosen, 0, occluder.front, occluders, hits);
            }
        }

        std::vector<MathVector3d> mAnchor;
        std::vector<Occluder> mOccluders;
        std::vector<MathVector3d> mPoints;       /**< @brief The vertices of the occluders*/
        std::vector<Edge> mEdges;                /**< @brief Their edges*/
        std::vector<Node> mNodes;                /**< @brief The root first; empty before the first query*/
        std::vector<std::vector<int>> mLists;    /**< @brief The lists of occluders of the leaves*/
        std::vector<int> mFreeLists;
        size_t mListEntries = 0;
        size_t mNodeBudget = 2000000;
        double mScale = 1.0;
        uint32_t mSeed = 1;
        uint32_t mRandom = 1;
        Statistics mStatistics;

        /* the work of a query, kept from one to the next */
        std::vector<Fragment> mStack;
        std::vector<MathVector3d> mPolygon, mNegative;
        std::vector<double> mValues;
        std::vector<MathLineHalfSpace> mForms;
    };
}
