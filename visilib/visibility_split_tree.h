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
#include <utility>
#include <vector>

#include "math_vector_3.h"
#include "math_line_halfspace.h"

namespace visilib
{
    /** @brief The history of the splits of an exact query, and the visibility of the light from a point it gives.

    The exact solvers cut the initial cell (every line from the source to the receiver) with the hyperplanes of occluder
    edges, and drop the cells found hidden. Kept as a binary tree, each split a node holding its hyperplane and its edge,
    each leaf a cell with its verdict (VISIBLE, HIDDEN or UNDECIDED), the history answers the question of Mora et al.,
    "Lazy visibility evaluation for exact soft shadows" (2012), Algorithm 1, for any point x of the receiver: the lines
    from the source to x are pushed down the tree. At a node, the lines through x of either side of its hyperplane
    cross the source in a convex part of it, cut by the plane through x and the edge (MathLineForms::throughReceiverPoint),
    the left child taking the negative side. The fragments of the source reaching the visible leaves are the parts of
    the light x sees; their form factor lights x exactly.

    A point light has a single line to x, and a directional light the line along its axis: the tree tells whether it
    is visible.

    The tree is written by the query that records it (VisibilityExactQueryConfiguration::splitTree) and read once it
    has ended. It holds doubles only: the hyperplanes are those of the polyhedron, converted and normalized as
    PluckerPolytope::getCellFacets does.*/
    class VisibilitySplitTree
    {
    public:
        enum Kind
        {
            NONE,         /**< @brief No tree*/
            AREA,         /**< @brief A polygon light*/
            POINT,        /**< @brief A point light, at the center of the source*/
            DIRECTIONAL   /**< @brief A directional light, along the axis*/
        };

        enum Status
        {
            UNSET,      /**< @brief A leaf no verdict was given to yet*/
            INTERNAL,   /**< @brief A split cell*/
            VISIBLE,    /**< @brief A leaf of lines no occluder blocks*/
            HIDDEN,     /**< @brief A leaf of blocked lines (dropped)*/
            UNDECIDED   /**< @brief A leaf no line of it certified (dropped)*/
        };

        struct Node
        {
            int parent = -1;
            int left = -1;                      /**< @brief The negative side of the hyperplane*/
            int right = -1;                     /**< @brief The positive side*/
            MathVector3d direction = MathVector3d(0, 0, 0);   /**< @brief The hyperplane of the split, of unit norm*/
            MathVector3d location = MathVector3d(0, 0, 0);
            MathVector3d edgeBegin = MathVector3d(0, 0, 0);   /**< @brief The occluder edge of the split*/
            MathVector3d edgeEnd = MathVector3d(0, 0, 0);
            size_t hyperplane = 0;              /**< @brief Its index in the polyhedron of the query*/
            Status status = UNSET;
            int depth = 0;
            bool removed = false;               /**< @brief Taken away with a reverted split (see prune)*/
        };

        struct Statistics
        {
            size_t nodes = 0;
            size_t internals = 0;
            size_t visible = 0;
            size_t hidden = 0;
            size_t undecided = 0;
            int depth = 0;
        };

        /** @brief The fragments of the source seen from a point, by the leaf they reached.*/
        struct Fragments
        {
            std::vector<std::vector<MathVector3d>> visible;
            std::vector<std::vector<MathVector3d>> hidden;
            std::vector<std::vector<MathVector3d>> undecided;
            size_t visited = 0;   /**< @brief The nodes the query went through*/
        };

        /** @brief The light received at a point: the form factor of the visible light, of the undecided part, and of the
        whole light (for a point light, cos / r^2; for a directional one, the cosine).*/
        struct Lighting
        {
            double visible = 0.0;
            double undecided = 0.0;
            double unoccluded = 0.0;
            size_t visited = 0;
        };

        /** @brief Start a tree for the lines from aSource to aReceiver: its root is the initial cell. A point light is
        the center of aSource, a directional one runs along anAxis.*/
        int reset(Kind aKind, const std::vector<MathVector3d>& aSource, const std::vector<MathVector3d>& aReceiver, const MathVector3d& anAxis)
        {
            mNodes.clear();
            mNodes.push_back(Node());
            mKind = aKind;
            mValid = false;
            mSource = aSource;
            mReceiver = aReceiver;
            mAxis = anAxis;
            mPoint = MathVector3d(0, 0, 0);
            for (const MathVector3d& v : mSource)
            {
                mPoint += v;
            }
            if (!mSource.empty())
            {
                mPoint *= 1.0 / double(mSource.size());
            }
            mSourceNormal = getNormal(mSource);
            mReceiverNormal = getNormal(mReceiver);
            return 0;
        }

        /** @brief Empty the tree.*/
        void clear()
        {
            mNodes.clear();
            mKind = NONE;
            mValid = false;
        }

        /** @brief The node aNode split by the hyperplane (aDirection, aLocation), of unit norm, of the occluder edge from
        aBegin to anEnd: its two children, the negative side first.*/
        std::pair<int, int> split(int aNode, const MathVector3d& aDirection, const MathVector3d& aLocation, const MathVector3d& aBegin, const MathVector3d& anEnd, size_t aHyperplane)
        {
            if (aNode < 0 || aNode >= int(mNodes.size()))
            {
                return std::make_pair(-1, -1);
            }
            const int left = int(mNodes.size());
            const int right = left + 1;
            Node child;
            child.parent = aNode;
            child.depth = mNodes[aNode].depth + 1;
            mNodes.push_back(child);
            mNodes.push_back(child);
            Node& node = mNodes[aNode];
            node.left = left;
            node.right = right;
            node.direction = aDirection;
            node.location = aLocation;
            node.edgeBegin = aBegin;
            node.edgeEnd = anEnd;
            node.hyperplane = aHyperplane;
            node.status = INTERNAL;
            return std::make_pair(left, right);
        }

        /** @brief The verdict on a leaf.*/
        void setStatus(int aNode, Status aStatus)
        {
            if (aNode >= 0 && aNode < int(mNodes.size()) && mNodes[aNode].status != INTERNAL)
            {
                mNodes[aNode].status = aStatus;
            }
        }

        /** @brief Undo the splits under aNode: its descendants are taken away, and it is a leaf again.*/
        void prune(int aNode)
        {
            if (aNode < 0 || aNode >= int(mNodes.size()) || mNodes[aNode].left < 0)
            {
                return;
            }
            std::vector<int> stack{ mNodes[aNode].left, mNodes[aNode].right };
            while (!stack.empty())
            {
                const int n = stack.back();
                stack.pop_back();
                if (n < 0)
                {
                    continue;
                }
                mNodes[n].removed = true;
                stack.push_back(mNodes[n].left);
                stack.push_back(mNodes[n].right);
            }
            mNodes[aNode].left = -1;
            mNodes[aNode].right = -1;
            mNodes[aNode].status = UNSET;
        }

        /** @brief The query has ended: the leaves left without a verdict were dropped (cells without real lines) and are
        hidden. aValid is false when the query did not end its search (timeout, failure): no point can then be lit.*/
        void finish(bool aValid)
        {
            for (Node& node : mNodes)
            {
                if (!node.removed && node.left < 0 && node.status == UNSET)
                {
                    node.status = HIDDEN;
                }
            }
            mValid = aValid && !mNodes.empty() && mKind != NONE;
        }

        bool isValid() const { return mValid; }
        Kind getKind() const { return mKind; }
        const std::vector<Node>& getNodes() const { return mNodes; }
        const std::vector<MathVector3d>& getSource() const { return mSource; }
        const std::vector<MathVector3d>& getReceiver() const { return mReceiver; }
        const MathVector3d& getReceiverNormal() const { return mReceiverNormal; }

        Statistics getStatistics() const
        {
            Statistics statistics;
            for (const Node& node : mNodes)
            {
                if (node.removed)
                {
                    continue;
                }
                statistics.nodes++;
                statistics.depth = std::max(statistics.depth, node.depth);
                switch (node.status)
                {
                case INTERNAL: statistics.internals++; break;
                case VISIBLE: statistics.visible++; break;
                case UNDECIDED: statistics.undecided++; break;
                default: statistics.hidden++; break;
                }
            }
            return statistics;
        }

        /** @brief The fragments of the source seen from the point x, by the verdict of the leaf they reach (for a point
        or a directional light, the single line, as a fragment of one vertex: the light point, or x). The hidden and
        undecided fragments are kept when someFragments asks for all of them (aAll).*/
        void queryFromPoint(const MathVector3d& x, Fragments& someFragments, bool aAll = false) const
        {
            someFragments.visible.clear();
            someFragments.hidden.clear();
            someFragments.undecided.clear();
            someFragments.visited = 0;
            if (mNodes.empty() || mKind == NONE)
            {
                return;
            }
            if (mKind == DIRECTIONAL && !isInBeam(x))
            {
                return; // the ray through x misses the light: no line of the tree
            }
            if (mKind != AREA)
            {
                // the single line: down one path
                int n = 0;
                while (mNodes[n].left >= 0)
                {
                    someFragments.visited++;
                    const Node& node = mNodes[n];
                    const double form = mKind == POINT
                        ? MathLineForms::throughReceiverPoint(node.direction, node.location, 1.0, x).evaluate(mPoint)
                        : MathLineForms::alongDirection(node.direction, node.location, 1.0, mAxis).evaluate(x);
                    n = form <= 0.0 ? node.left : node.right;
                }
                someFragments.visited++;
                const std::vector<MathVector3d> line{ mKind == POINT ? mPoint : x };
                addFragment(mNodes[n].status, line, someFragments, aAll);
                return;
            }

            std::vector<std::pair<int, std::vector<MathVector3d>>> stack;
            stack.emplace_back(0, mSource);
            std::vector<MathVector3d> negative, positive;
            while (!stack.empty())
            {
                const int n = stack.back().first;
                std::vector<MathVector3d> polygon = std::move(stack.back().second);
                stack.pop_back();
                someFragments.visited++;
                const Node& node = mNodes[n];
                if (node.left < 0)
                {
                    addFragment(node.status, polygon, someFragments, aAll);
                    continue;
                }
                // the plane through x and the edge of the node, read on the source
                const MathLineHalfSpace h = MathLineForms::throughReceiverPoint(node.direction, node.location, 1.0, x);
                double lowest = 0.0, highest = 0.0, scale = 0.0;
                for (size_t i = 0; i < polygon.size(); i++)
                {
                    const double f = h.evaluate(polygon[i]);
                    lowest = i == 0 ? f : std::min(lowest, f);
                    highest = i == 0 ? f : std::max(highest, f);
                    scale = std::max(scale, std::fabs(f));
                }
                // a vertex on the plane goes with the others; a fragment in the plane goes left
                const double epsilon = 1e-12 * std::max(1.0, scale);
                if (highest <= epsilon)
                {
                    stack.emplace_back(node.left, std::move(polygon));
                }
                else if (lowest >= -epsilon)
                {
                    stack.emplace_back(node.right, std::move(polygon));
                }
                else
                {
                    MathLineForms::split(polygon, h, negative, positive);
                    if (!negative.empty())
                    {
                        stack.emplace_back(node.left, negative);
                    }
                    if (!positive.empty())
                    {
                        stack.emplace_back(node.right, positive);
                    }
                }
            }
        }

        /** @brief The light received at the point x of normal n (see Lighting).*/
        Lighting light(const MathVector3d& x, const MathVector3d& n) const
        {
            Lighting lighting;
            Fragments fragments;
            queryFromPoint(x, fragments);
            lighting.visited = fragments.visited;
            switch (mKind)
            {
            case AREA:
            {
                lighting.unoccluded = MathLineForms::getFormFactor(x, n, mSource);
                for (const std::vector<MathVector3d>& fragment : fragments.visible)
                {
                    lighting.visible += MathLineForms::getFormFactor(x, n, fragment);
                }
                for (const std::vector<MathVector3d>& fragment : fragments.undecided)
                {
                    lighting.undecided += MathLineForms::getFormFactor(x, n, fragment);
                }
                break;
            }
            case POINT:
            {
                const MathVector3d d = mPoint - x;
                const double r = d.getNorm();
                lighting.unoccluded = r > 0.0 ? std::fabs(n.dot(d)) / (r * r * r) : 0.0;
                lighting.visible = fragments.visible.empty() ? 0.0 : lighting.unoccluded;
                break;
            }
            case DIRECTIONAL:
            {
                const double length = mAxis.getNorm();
                lighting.unoccluded = length > 0.0 && isInBeam(x) ? std::fabs(n.dot(mAxis)) / length : 0.0;
                lighting.visible = fragments.visible.empty() ? 0.0 : lighting.unoccluded;
                break;
            }
            default:
                break;
            }
            return lighting;
        }

        /** @brief Whether the point x lies in the receiver the tree was built for (in its plane, within aTolerance).*/
        bool isOnReceiver(const MathVector3d& x, double aTolerance = 1e-6) const
        {
            if (mReceiver.size() < 3 || std::fabs(mReceiverNormal.dot(x - mReceiver[0])) > aTolerance)
            {
                return false;
            }
            return isInPolygon(mReceiver, mReceiverNormal, x, aTolerance);
        }

        /** @brief Directional light: whether the ray through x crosses the light polygon (the lines of the tree).*/
        bool isInBeam(const MathVector3d& x) const
        {
            const double along = mAxis.dot(mSourceNormal);
            if (mSource.size() < 3 || along == 0.0)
            {
                return false;
            }
            const MathVector3d s = x + mAxis * ((mSource[0] - x).dot(mSourceNormal) / along);
            return isInPolygon(mSource, mSourceNormal, s, 0.0);
        }

    private:
        static bool isInPolygon(const std::vector<MathVector3d>& aPolygon, const MathVector3d& aNormal, const MathVector3d& x, double aTolerance)
        {
            int side = 0;
            for (size_t i = 0; i < aPolygon.size(); i++)
            {
                const double e = MathVector3d::cross(aPolygon[(i + 1) % aPolygon.size()] - aPolygon[i], x - aPolygon[i]).dot(aNormal);
                const int s = e > aTolerance ? 1 : (e < -aTolerance ? -1 : 0);
                if (s != 0)
                {
                    if (side != 0 && s != side)
                    {
                        return false;
                    }
                    side = s;
                }
            }
            return true;
        }

        void addFragment(Status aStatus, const std::vector<MathVector3d>& aFragment, Fragments& someFragments, bool aAll) const
        {
            if (aStatus == VISIBLE)
            {
                someFragments.visible.push_back(aFragment);
            }
            else if (aAll)
            {
                (aStatus == UNDECIDED ? someFragments.undecided : someFragments.hidden).push_back(aFragment);
            }
        }

        static MathVector3d getNormal(const std::vector<MathVector3d>& aPolygon)
        {
            MathVector3d n(0, 0, 0);
            for (size_t i = 1; i + 1 < aPolygon.size(); i++)
            {
                n += MathVector3d::cross(aPolygon[i] - aPolygon[0], aPolygon[i + 1] - aPolygon[0]);
            }
            const double length = n.getNorm();
            return length > 0.0 ? n * (1.0 / length) : n;
        }

        std::vector<Node> mNodes;
        Kind mKind = NONE;
        bool mValid = false;
        std::vector<MathVector3d> mSource;
        std::vector<MathVector3d> mReceiver;
        MathVector3d mSourceNormal = MathVector3d(0, 0, 0);
        MathVector3d mReceiverNormal = MathVector3d(0, 0, 0);
        MathVector3d mPoint = MathVector3d(0, 0, 0);   /**< @brief The point light*/
        MathVector3d mAxis = MathVector3d(0, 0, 0);    /**< @brief The rays of the directional light*/
    };
}
