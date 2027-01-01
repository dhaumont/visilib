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
#include "math_linear_program.h"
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
            bool empty = false;                 /**< @brief A hidden leaf without real lines: no point reaches it (see setEmpty)*/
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
            std::vector<std::vector<MathVector3d>> empty;   /**< @brief Those of hidden that reached an empty leaf (few are expected: the real lines of thin cells the solvers missed)*/
            size_t visited = 0;   /**< @brief The nodes the query went through*/
        };

        /** @brief What simplify did.*/
        struct Simplification
        {
            size_t nodesBefore = 0;
            size_t nodesAfter = 0;
            size_t emptySplits = 0;       /**< @brief The splits removed because one side holds no real line*/
            size_t sameSplits = 0;        /**< @brief Both sides are leaves of one verdict*/
            size_t redundantSplits = 0;   /**< @brief The leaves of another verdict than a side do not need the split*/
            size_t programs = 0;          /**< @brief The linear programs solved*/
            size_t failures = 0;          /**< @brief Those that did not end, or past the limit per split: the split is kept*/

            void add(const Simplification& anOther)
            {
                nodesBefore += anOther.nodesBefore;
                nodesAfter += anOther.nodesAfter;
                emptySplits += anOther.emptySplits;
                sameSplits += anOther.sameSplits;
                redundantSplits += anOther.redundantSplits;
                programs += anOther.programs;
                failures += anOther.failures;
            }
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

        /** @brief The leaf aNode holds no real line: hidden, and its split useless (see simplify).*/
        void setEmpty(int aNode)
        {
            if (aNode >= 0 && aNode < int(mNodes.size()) && mNodes[aNode].status != VisibilityCellStatus::INTERNAL)
            {
                mNodes[aNode].status = VisibilityCellStatus::HIDDEN;
                mNodes[aNode].empty = true;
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
            mNodes[aNode].empty = false;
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

        /** @brief Take away the splits the verdicts do not depend on: a smaller tree that gives the same light. For a finished,
        valid tree; nothing is done to another.

        From the leaves to the root, a node with the hyperplane H is replaced:
        - by its other child, when one holds no real line (an empty leaf), with removesEmptyLeaves only: the solvers now and
          then call empty a thin cell that holds real lines, which would change verdict. Else an empty leaf is a hidden one;
        - by a leaf, when both children are leaves of one verdict;
        - by its child T, when the other one is a leaf of verdict v and no line of its side would reach a leaf of T of
          another verdict: H is redundant among the half spaces of those leaves, and T alone answers v there.
        UNDECIDED is a verdict like the others. Each rule keeps the verdict of every line (the first one, of every real line), so they follow one another.

        The lines of a cell are taken among all the combinations of the lines joining the vertices of the source and of the
        receiver, more than the real ones: a useless split may stay, a needed one does not go, up to aTolerance (the values of
        each hyperplane on those lines being scaled to a largest one of 1).
        The nodes are then numbered again, each before its children, without those removed by prune.*/
        Simplification simplify(bool removesEmptyLeaves = false, double aTolerance = 1e-9);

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
                HelperBinaryStream::write(aStream, uint8_t((node.removed ? 1 : 0) | (node.empty ? 2 : 0)));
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
                node.removed = (removed & 1) != 0;
                node.empty = (removed & 2) != 0;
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
            someFragments.empty.clear();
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
                addFragment(mNodes[n], line, someFragments, aAll);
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
                    addFragment(node, polygon, someFragments, aAll);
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
        /** @brief The redundancy test of simplify.*/
        class Simplifier;

        void addFragment(const Node& aLeaf, const std::vector<MathVector3d>& aFragment, Fragments& someFragments, bool aAll) const
        {
            if (aLeaf.status == VisibilityCellStatus::VISIBLE)
            {
                someFragments.visible.push_back(aFragment);
            }
            else if (aAll)
            {
                (aLeaf.status == VisibilityCellStatus::UNDECIDED ? someFragments.undecided : someFragments.hidden).push_back(aFragment);
                if (aLeaf.empty)
                {
                    someFragments.empty.push_back(aFragment);
                }
            }
        }

        std::vector<Node> mNodes;
        bool mValid = false;
        VisibilityLightGeometry mLight;   /**< @brief The light and the receiver*/
    };

    class VisibilitySplitTree::Simplifier
    {
    public:
        Simplifier(const VisibilitySplitTree& aTree, bool removesEmptyLeaves, double aTolerance)
            : mRemovesEmptyLeaves(removesEmptyLeaves), mTolerance(aTolerance), mNodes(aTree.mNodes)
        {
            const size_t count = mNodes.size();
            // the lines that span the initial cell, as the two points (or the point and the axis) the forms are read on
            const VisibilityLightGeometry& light = aTree.mLight;
            const std::vector<MathVector3d> sources = light.getKind() == VisibilityLightType::POINT ? std::vector<MathVector3d>{ light.getPoint() } : light.getSource();
            const bool directional = light.getKind() == VisibilityLightType::DIRECTIONAL;
            mLineCount = light.getReceiver().size() * (directional ? 1 : sources.size());
            mValues.resize(count * mLineCount);
            mScaled.resize(count, 0);
            for (size_t n = 0; n < count; n++)
            {
                const Node& node = mNodes[n];
                if (node.removed || node.left < 0)
                {
                    continue;
                }
                double* const values = &mValues[n * mLineCount];
                size_t k = 0;
                double largest = 0.0;
                for (const MathVector3d& r : light.getReceiver())
                {
                    if (directional)
                    {
                        const MathVector3d moment = MathVector3d::cross(r, light.getAxis());
                        values[k++] = MathLineForms::alongDirection(node.direction, node.location, 1.0, light.getAxis()).evaluate(r)
                            / std::sqrt(light.getAxis().dot(light.getAxis()) + moment.dot(moment));
                        continue;
                    }
                    const MathLineHalfSpace form = MathLineForms::throughReceiverPoint(node.direction, node.location, 1.0, r);
                    for (const MathVector3d& s : sources)
                    {
                        const MathVector3d direction = r - s;
                        const MathVector3d moment = MathVector3d::cross(s, r);
                        values[k++] = form.evaluate(s) / std::sqrt(direction.dot(direction) + moment.dot(moment));
                    }
                }
                for (k = 0; k < mLineCount; k++)
                {
                    largest = std::max(largest, std::fabs(values[k]));
                }
                // a hyperplane that holds every line, to the rounding: its sides mean nothing, the split stays
                mScaled[n] = largest > 1e-12 && std::isfinite(largest) ? 1 : 0;
                for (k = 0; k < mLineCount && mScaled[n] != 0; k++)
                {
                    values[k] /= largest;
                }
            }
        }

        bool run(std::vector<Node>& aResult, Simplification& aCount)
        {
            // the nodes of the tree, each before its children
            const size_t count = mNodes.size();
            std::vector<int> order{ 0 };
            std::vector<int> parents(count, -1);
            mLeft.assign(count, -1);
            mRight.assign(count, -1);
            for (size_t i = 0; i < order.size(); i++)
            {
                const int n = order[i];
                for (int child : { mNodes[n].left, mNodes[n].right })
                {
                    if (mNodes[n].left < 0)
                    {
                        break;
                    }
                    if (child <= 0 || parents[child] >= 0 || order.size() >= count)
                    {
                        return false;   // not a tree (a damaged file)
                    }
                    parents[child] = n;
                    order.push_back(child);
                }
            }
            aCount.nodesBefore = order.size();

            /* From the last to the first. mAlias[n] is the node that stands for n, mVerdicts its verdicts as bits: none for an
            empty leaf. The ancestors of the node treated are all there yet, as the cells of its lines.*/
            mAlias.resize(count);
            mVerdicts.assign(count, 0);
            for (size_t i = order.size(); i-- > 0;)
            {
                const int n = order[i];
                mAlias[n] = n;
                if (mNodes[n].left < 0)
                {
                    mVerdicts[n] = mRemovesEmptyLeaves && mNodes[n].empty ? 0 : uint8_t(1 << int(mNodes[n].status));
                    continue;
                }
                const int left = mAlias[mNodes[n].left], right = mAlias[mNodes[n].right];
                mLeft[n] = left;
                mRight[n] = right;
                mVerdicts[n] = uint8_t(mVerdicts[left] | mVerdicts[right]);
                if (mVerdicts[left] == 0 || mVerdicts[right] == 0)
                {
                    mAlias[n] = mVerdicts[left] == 0 ? right : left;
                    aCount.emptySplits++;
                    continue;
                }
                const bool isLeftLeaf = mLeft[left] < 0, isRightLeaf = mLeft[right] < 0;
                if (isLeftLeaf && isRightLeaf && mVerdicts[left] == mVerdicts[right])
                {
                    mAlias[n] = left;
                    aCount.sameSplits++;
                    continue;
                }
                if (!isLeftLeaf && !isRightLeaf)
                {
                    continue;
                }
                // the cell of the node, then the side of the leaf; with two leaves of other verdicts the split is needed
                if (isLeftLeaf && isRightLeaf)
                {
                    continue;
                }
                mRows.clear();
                bool isScaled = mScaled[n] != 0;
                for (int child = n, p = parents[n]; p >= 0; child = p, p = parents[p])
                {
                    // the ancestors whose sides mean nothing bound nothing: a larger cell, the test stays safe
                    if (mScaled[p] != 0)
                    {
                        pushRow(p, mNodes[p].left == child);
                    }
                }
                pushRow(n, isLeftLeaf);
                if (isScaled && isRedundant(isLeftLeaf ? right : left, mVerdicts[isLeftLeaf ? left : right], aCount))
                {
                    mAlias[n] = isLeftLeaf ? right : left;
                    aCount.redundantSplits++;
                }
            }

            // what is left, each node before its children
            aResult.clear();
            std::vector<std::pair<int, int>> stack{ std::make_pair(mAlias[0], -1) };   // the node, its new parent
            while (!stack.empty())
            {
                const int n = stack.back().first, parent = stack.back().second;
                stack.pop_back();
                const int index = int(aResult.size());
                aResult.push_back(mNodes[n]);
                // an empty leaf may now stand for others that are not
                aResult.back().empty = false;
                Node& node = aResult.back();
                node.parent = parent;
                node.depth = parent < 0 ? 0 : aResult[parent].depth + 1;
                node.left = -1;
                node.right = -1;
                if (parent >= 0)
                {
                    (aResult[parent].left < 0 ? aResult[parent].left : aResult[parent].right) = index;
                }
                if (mLeft[n] >= 0)
                {
                    stack.emplace_back(mRight[n], index);
                    stack.emplace_back(mLeft[n], index);
                }
            }
            aCount.nodesAfter = aResult.size();
            return true;
        }

    private:
        /** @brief Add the side of a node to the half spaces of the cell: its values, positive on the lines of the side.*/
        void pushRow(int aNode, bool isLeft)
        {
            const double* const values = &mValues[size_t(aNode) * mLineCount];
            for (size_t k = 0; k < mLineCount; k++)
            {
                mRows.push_back(isLeft ? -values[k] : values[k]);
            }
        }

        /** @brief Whether the cell mRows holds a line strictly inside, by more than the tolerance: 1 with its combination in
        mWitness, 0 for none, -1 when it is not known.*/
        int findLine(Simplification& aCount)
        {
            const size_t rowCount = mRows.size() / mLineCount;
            // a half space that holds none of the lines
            for (size_t r = 0; r < rowCount; r++)
            {
                const double* const row = &mRows[r * mLineCount];
                if (*std::max_element(row, row + mLineCount) <= mTolerance)
                {
                    return 0;
                }
            }
            double value = 0.0;
            aCount.programs++;
            if (!MathLinearProgram::maximizeMinimum(mRows, mLineCount, mTolerance, mWitness, value))
            {
                aCount.failures++;
                return -1;
            }
            return value > mTolerance ? 1 : 0;
        }

        /** @brief The value of the last half space of mRows on a combination of the lines.*/
        double evaluateLast(const std::vector<double>& aWitness) const
        {
            const double* const row = &mRows[mRows.size() - mLineCount];
            double value = 0.0;
            for (size_t k = 0; k < mLineCount; k++)
            {
                value += row[k] * aWitness[k];
            }
            return value;
        }

        /** @brief Whether every line of the cell mRows gets the verdict aVerdict from the subtree aTree.

        A line found in a cell goes on in one of the two halves, which then needs no search: the first one usually tells that
        the split is needed.*/
        bool isRedundant(int aTree, uint8_t aVerdict, Simplification& aCount)
        {
            struct Step
            {
                int node;
                size_t rows;        // the size of mRows above the node
                int parent;         // the node whose side is added, -1 for none
                bool isLeft;
                std::vector<double> witness;   // empty: not known
            };
            const size_t first = aCount.programs;
            std::vector<Step> stack;
            stack.push_back(Step{ aTree, mRows.size(), -1, false, std::vector<double>() });
            while (!stack.empty())
            {
                Step step = std::move(stack.back());
                stack.pop_back();
                if (mVerdicts[step.node] == aVerdict || mVerdicts[step.node] == 0)
                {
                    continue;
                }
                mRows.resize(step.rows);
                if (step.parent >= 0 && mScaled[step.parent] != 0)
                {
                    pushRow(step.parent, step.isLeft);
                }
                if (step.witness.empty())
                {
                    if (aCount.programs - first >= cMaximumPrograms)
                    {
                        aCount.failures++;
                        return false;
                    }
                    const int found = findLine(aCount);
                    if (found == 0)
                    {
                        continue;
                    }
                    if (found < 0)
                    {
                        return false;
                    }
                    step.witness = mWitness;
                }
                const int left = mLeft[step.node];
                if (left < 0)
                {
                    return false;   // a line of the side reaches a leaf of another verdict
                }
                const size_t rows = mRows.size();
                double value = 0.0;
                if (mScaled[step.node] != 0)
                {
                    pushRow(step.node, false);
                    value = evaluateLast(step.witness);
                    mRows.resize(rows);
                }
                // the half the line is in comes first: the last of the stack
                const bool isLeftFirst = value < 0.0;
                for (bool isLeft : { !isLeftFirst, isLeftFirst })
                {
                    const bool holds = (isLeft ? -value : value) > mTolerance;
                    stack.push_back(Step{ isLeft ? left : mRight[step.node], rows, step.node, isLeft, holds ? step.witness : std::vector<double>() });
                }
            }
            return true;
        }

        static constexpr size_t cMaximumPrograms = 64;   /**< @brief The linear programs of a split: past them it is kept*/

        bool mRemovesEmptyLeaves;
        double mTolerance;
        const std::vector<Node>& mNodes;
        size_t mLineCount = 0;
        std::vector<double> mValues;     /**< @brief The hyperplane of each node on the lines*/
        std::vector<char> mScaled;       /**< @brief Whether its values are not all zero to the rounding*/
        std::vector<int> mLeft, mRight, mAlias;
        std::vector<uint8_t> mVerdicts;
        std::vector<double> mRows;       /**< @brief The half spaces of the cell tested, one after the other*/
        std::vector<double> mWitness;
    };

    inline VisibilitySplitTree::Simplification VisibilitySplitTree::simplify(bool removesEmptyLeaves, double aTolerance)
    {
        Simplification simplification;
        if (!mValid || mNodes.empty() || mLight.getReceiver().empty() || mLight.getSource().empty())
        {
            simplification.nodesBefore = simplification.nodesAfter = mNodes.size();
            return simplification;
        }
        std::vector<Node> nodes;
        Simplifier simplifier(*this, removesEmptyLeaves, aTolerance);
        if (simplifier.run(nodes, simplification))
        {
            mNodes.swap(nodes);
            mNodes.shrink_to_fit();
        }
        return simplification;
    }
}
