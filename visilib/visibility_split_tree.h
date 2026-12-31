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
#include "visibility_cell_status.h"
#include "visibility_light_geometry.h"
#include "helper_binary_stream.h"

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

    A segment light (a source of two vertices) is cut the same way, its fragments being segments. No query records its
    tree: it is grafted from the trees of polygons that hold the segment (see graft).

    A point light has a single line to x, and a directional light the line along its axis: the tree tells whether it
    is visible.

    The tree is written by the query that records it (VisibilityExactQueryConfiguration::splitTree) and read once it
    has ended. It holds doubles only: the hyperplanes are those of the polyhedron, converted and normalized as
    PluckerPolytope::getCellFacets does.*/
    class VisibilitySplitTree
    {
    public:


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
            VisibilityCellStatus status = VisibilityCellStatus::UNSET;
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
        int reset(VisibilityLightType aKind, const std::vector<MathVector3d>& aSource, const std::vector<MathVector3d>& aReceiver, const MathVector3d& anAxis)
        {
            mNodes.clear();
            mNodes.push_back(Node());
            mValid = false;
            mLight.reset(aKind, aSource, aReceiver, anAxis);
            return 0;
        }

        /** @brief Empty the tree.*/
        void clear()
        {
            mNodes.clear();
            mLight = VisibilityLightGeometry();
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
            node.status = VisibilityCellStatus::INTERNAL;
            return std::make_pair(left, right);
        }

        /** @brief The verdict on a leaf.*/
        void setStatus(int aNode, VisibilityCellStatus aStatus)
        {
            if (aNode >= 0 && aNode < int(mNodes.size()) && mNodes[aNode].status != VisibilityCellStatus::INTERNAL)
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
            mNodes[aNode].status = VisibilityCellStatus::UNSET;
        }

        /** @brief Put a tree in place of the leaf aNode: its lines are then decided by aTree (its light and its receiver are
        not read: those of this tree must lie within them). Nothing when aNode is not a leaf, or aTree is empty.*/
        void graft(int aNode, const VisibilitySplitTree& aTree)
        {
            if (aNode < 0 || aNode >= int(mNodes.size()) || mNodes[aNode].left >= 0 || aTree.mNodes.empty() || &aTree == this)
            {
                return;
            }
            // the root of aTree takes the place of aNode, its other nodes come after the last
            const int first = int(mNodes.size()) - 1;
            const int depth = mNodes[aNode].depth;
            auto getIndex = [aNode, first](int anIndex) { return anIndex <= 0 ? (anIndex == 0 ? aNode : -1) : first + anIndex; };
            const int parent = mNodes[aNode].parent;
            for (size_t i = 0; i < aTree.mNodes.size(); i++)
            {
                Node node = aTree.mNodes[i];
                node.parent = i == 0 ? parent : getIndex(node.parent);
                node.left = getIndex(node.left);
                node.right = getIndex(node.right);
                node.depth += depth;
                if (i == 0)
                {
                    mNodes[aNode] = node;
                }
                else
                {
                    mNodes.push_back(node);
                }
            }
        }

        /** @brief The query has ended: the leaves left without a verdict were dropped (cells without real lines) and are
        hidden. aValid is false when the query did not end its search (timeout, failure): no point can then be lit.*/
        void finish(bool aValid)
        {
            for (Node& node : mNodes)
            {
                if (!node.removed && node.left < 0 && node.status == VisibilityCellStatus::UNSET)
                {
                    node.status = VisibilityCellStatus::HIDDEN;
                }
            }
            mValid = aValid && !mNodes.empty() && getKind() != VisibilityLightType::NONE;
        }

        /** @brief The version of the binary layout of write.*/
        static constexpr uint32_t cFileVersion = 2;   // 2: the light byte as a VisibilityLightType (renumbered)

        /** @brief Write the tree in binary (see read): the version, the light, the valid flag and the nodes, removed ones
        included (the indices of the nodes stay).*/
        void write(std::ostream& aStream) const
        {
            HelperBinaryStream::write(aStream, cFileVersion);
            mLight.write(aStream);
            HelperBinaryStream::write(aStream, uint8_t(mValid ? 1 : 0));
            HelperBinaryStream::write(aStream, uint64_t(mNodes.size()));
            for (const Node& node : mNodes)
            {
                HelperBinaryStream::write(aStream, int32_t(node.parent));
                HelperBinaryStream::write(aStream, int32_t(node.left));
                HelperBinaryStream::write(aStream, int32_t(node.right));
                HelperBinaryStream::write(aStream, node.direction);
                HelperBinaryStream::write(aStream, node.location);
                HelperBinaryStream::write(aStream, node.edgeBegin);
                HelperBinaryStream::write(aStream, node.edgeEnd);
                HelperBinaryStream::write(aStream, uint64_t(node.hyperplane));
                HelperBinaryStream::write(aStream, uint8_t(node.status));
                HelperBinaryStream::write(aStream, int32_t(node.depth));
                HelperBinaryStream::write(aStream, uint8_t(node.removed ? 1 : 0));
            }
        }

        /** @brief Read a tree written by write. False for another version or a damaged stream (the children of a node out
        of the tree, a truncated stream): the tree is then cleared.*/
        bool read(std::istream& aStream)
        {
            clear();
            uint32_t version = 0;
            uint8_t valid = 0;
            uint64_t count = 0;
            if (!HelperBinaryStream::read(aStream, version) || version != cFileVersion || !mLight.read(aStream)
                || !HelperBinaryStream::read(aStream, valid) || !HelperBinaryStream::read(aStream, count) || count > (uint64_t(1) << 31))
            {
                clear();
                return false;
            }
            mNodes.resize(size_t(count));
            for (Node& node : mNodes)
            {
                int32_t parent = 0, left = 0, right = 0, depth = 0;
                uint64_t hyperplane = 0;
                uint8_t status = 0, removed = 0;
                if (!HelperBinaryStream::read(aStream, parent) || !HelperBinaryStream::read(aStream, left) || !HelperBinaryStream::read(aStream, right)
                    || !HelperBinaryStream::read(aStream, node.direction) || !HelperBinaryStream::read(aStream, node.location)
                    || !HelperBinaryStream::read(aStream, node.edgeBegin) || !HelperBinaryStream::read(aStream, node.edgeEnd)
                    || !HelperBinaryStream::read(aStream, hyperplane) || !HelperBinaryStream::read(aStream, status)
                    || !HelperBinaryStream::read(aStream, depth) || !HelperBinaryStream::read(aStream, removed)
                    || status > uint8_t(VisibilityCellStatus::UNDECIDED) || parent >= int32_t(count) || left >= int32_t(count) || right >= int32_t(count))
                {
                    clear();
                    return false;
                }
                node.parent = parent;
                node.left = left;
                node.right = right;
                node.hyperplane = size_t(hyperplane);
                node.status = VisibilityCellStatus(status);
                node.depth = depth;
                node.removed = removed != 0;
            }
            mValid = valid != 0;
            return true;
        }

        bool isValid() const { return mValid; }
        VisibilityLightType getKind() const { return mLight.getKind(); }
        const std::vector<Node>& getNodes() const { return mNodes; }
        /** @brief The light and the receiver of the tree.*/
        const VisibilityLightGeometry& getLight() const { return mLight; }
        const std::vector<MathVector3d>& getSource() const { return mLight.getSource(); }
        const std::vector<MathVector3d>& getReceiver() const { return mLight.getReceiver(); }
        const MathVector3d& getReceiverNormal() const { return mLight.getReceiverNormal(); }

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
                case VisibilityCellStatus::INTERNAL: statistics.internals++; break;
                case VisibilityCellStatus::VISIBLE: statistics.visible++; break;
                case VisibilityCellStatus::UNDECIDED: statistics.undecided++; break;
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
            const VisibilityLightType kind = getKind();
            if (mNodes.empty() || kind == VisibilityLightType::NONE)
            {
                return;
            }
            if (kind == VisibilityLightType::DIRECTIONAL && !isInBeam(x))
            {
                return; // the ray through x misses the light: no line of the tree
            }
            if (kind != VisibilityLightType::AREA)
            {
                // the single line: down one path
                int n = 0;
                while (mNodes[n].left >= 0)
                {
                    someFragments.visited++;
                    const Node& node = mNodes[n];
                    const double form = kind == VisibilityLightType::POINT
                        ? MathLineForms::throughReceiverPoint(node.direction, node.location, 1.0, x).evaluate(mLight.getPoint())
                        : MathLineForms::alongDirection(node.direction, node.location, 1.0, mLight.getAxis()).evaluate(x);
                    n = form <= 0.0 ? node.left : node.right;
                }
                someFragments.visited++;
                const std::vector<MathVector3d> line{ kind == VisibilityLightType::POINT ? mLight.getPoint() : x };
                addFragment(mNodes[n].status, line, someFragments, aAll);
                return;
            }

            std::vector<std::pair<int, std::vector<MathVector3d>>> stack;
            stack.emplace_back(0, mLight.getSource());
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
            queryFromPoint(x, fragments, true); // all of them: the undecided ones count
            lighting.visited = fragments.visited;
            lighting.unoccluded = mLight.getUnoccluded(x, n);
            if (getKind() == VisibilityLightType::AREA)
            {
                for (const std::vector<MathVector3d>& fragment : fragments.visible)
                {
                    lighting.visible += MathLineForms::getIrradiance(x, n, fragment);
                }
                for (const std::vector<MathVector3d>& fragment : fragments.undecided)
                {
                    lighting.undecided += MathLineForms::getIrradiance(x, n, fragment);
                }
            }
            else
            {
                // the single line: all or nothing
                lighting.visible = fragments.visible.empty() ? 0.0 : lighting.unoccluded;
                lighting.undecided = fragments.undecided.empty() ? 0.0 : lighting.unoccluded;
            }
            return lighting;
        }

        /** @brief Whether the point x lies in the receiver the tree was built for (in its plane, within aTolerance).*/
        bool isOnReceiver(const MathVector3d& x, double aTolerance = 1e-6) const { return mLight.isOnReceiver(x, aTolerance); }

        /** @brief Directional light: whether the ray through x crosses the light polygon (the lines of the tree).*/
        bool isInBeam(const MathVector3d& x) const { return mLight.isInBeam(x); }

    private:
        void addFragment(VisibilityCellStatus aStatus, const std::vector<MathVector3d>& aFragment, Fragments& someFragments, bool aAll) const
        {
            if (aStatus == VisibilityCellStatus::VISIBLE)
            {
                someFragments.visible.push_back(aFragment);
            }
            else if (aAll)
            {
                (aStatus == VisibilityCellStatus::UNDECIDED ? someFragments.undecided : someFragments.hidden).push_back(aFragment);
            }
        }

        std::vector<Node> mNodes;
        bool mValid = false;
        VisibilityLightGeometry mLight;   /**< @brief The light and the receiver*/
    };
}
