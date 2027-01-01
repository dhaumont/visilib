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
#include <limits>
#include <system_error>
#include <thread>
#include <vector>
#include "geometry_aabbox.h"
#include "geometry_convex_hull.h"
#include "math_plane_3.h"
#include "math_vector_3.h"
#include "silhouette_mesh_face.h"

namespace visilib
{
    /** @brief A bounding volume hierarchy over the faces of the occluders, built once (GeometryOccluderSet::prepare) and
    then only read: the queries running in several threads share it.

    It finds the faces whose box may meet a box (the faces that may lie in the shaft of a query), a segment (a ray cast)
    or a beam capsule (a segment swept by a disk of growing radius). It answers candidates only: the exact test against
    the face is the caller's. A face is named by its occluder (geometry id) and its index in the occluder.*/
    class GeometryFaceBvh
    {
    public:
        /** @brief A face: its occluder and its index in it*/
        struct Face
        {
            uint32_t geometryId;
            uint32_t face;
        };

        static constexpr size_t cDefaultLeafSize = 64;   /**< @brief The largest number of faces of a leaf, by default*/
        static constexpr size_t cParallelFaceCount = size_t(1) << 17;   /**< @brief The number of faces from which two halves are built at once, by default*/

        /** @brief Build the hierarchy over the faces of the occluders, someOccluders[g] the faces of the occluder g, with at
        most aLeafSize faces per leaf (at least 1)

        The two halves of aParallelCount faces or more are built at once, by up to 8 threads that end with the build: the
        hierarchy is the same.*/
        void build(const std::vector<const std::vector<SilhouetteMeshFace>*>& someOccluders, size_t aLeafSize = cDefaultLeafSize,
                   size_t aParallelCount = cParallelFaceCount)
        {
            mLeafSize = std::max<size_t>(1, aLeafSize);
            mFaces.clear();
            mNodes.clear();
            std::vector<Box> boxes;
            for (size_t g = 0; g < someOccluders.size(); g++)
            {
                const std::vector<SilhouetteMeshFace>& faces = *someOccluders[g];
                for (size_t f = 0; f < faces.size(); f++)
                {
                    Box box;
                    const size_t n = faces[f].getVertexCount();
                    for (size_t i = 0; i < n; i++)
                    {
                        const MathVector3f& a = faces[f].getVertex(i);
                        const MathVector3f& b = faces[f].getVertex((i + 1) % n);
                        box.grow(a);
                        MathVector3f edge = b;
                        edge -= a;
                        box.radius = std::max(box.radius, float(edge.getNorm() * 0.5));
                    }
                    mFaces.push_back(Face{ uint32_t(g), uint32_t(f) });
                    boxes.push_back(box);
                }
            }
            if (mFaces.empty())
            {
                return;
            }
            std::vector<uint32_t> order(mFaces.size());
            for (size_t i = 0; i < order.size(); i++)
            {
                order[i] = uint32_t(i);
            }
            mNodes.assign(countNodes(order.size()), Node());
            buildNode(order, boxes, 0, order.size(), 0, aParallelCount, 3);
            // the faces in the order of the leaves, and their boxes
            std::vector<Face> faces(order.size());
            mBoxes.resize(order.size());
            for (size_t i = 0; i < order.size(); i++)
            {
                faces[i] = mFaces[order[i]];
                mBoxes[i] = boxes[order[i]];
            }
            mFaces.swap(faces);
        }

        /** @brief The number of faces*/
        size_t size() const
        {
            return mFaces.size();
        }

        /** @brief The number of leaves*/
        size_t getLeafCount() const
        {
            size_t count = 0;
            for (const Node& node : mNodes)
            {
                count += node.count > 0 ? 1 : 0;
            }
            return count;
        }

        /** @brief Visit the leaves, in the order of the nodes: aVisitor(someFaces, aCount) with the faces of the leaf*/
        template <class Visitor>
        void forEachLeaf(Visitor&& aVisitor) const
        {
            for (const Node& node : mNodes)
            {
                if (node.count > 0)
                {
                    aVisitor(&mFaces[node.first], size_t(node.count));
                }
            }
        }

        /** @brief Visit the faces whose box meets the box [aMin, aMax] (closed)*/
        template <class Visitor>
        void collect(const MathVector3f& aMin, const MathVector3f& aMax, Visitor&& aVisitor) const
        {
            Box query;
            query.bounds = GeometryAABBf(aMin, aMax);
            traverse([&query](const Box& aBox) { return aBox.meets(query); }, aVisitor);
        }

        /** @brief Visit the faces of which an edge may pass MathGeometry::isEdgePotentiallyInsideShaft: all of them but
        those whose box lies, for some plane of someShaftPlanes, farther behind it than the largest half-length of their
        edges. The bounding sphere of an edge has its center in the box of its face and its radius at most that
        half-length: such a face has no edge that passes. The test is conservative by a relative epsilon.*/
        template <class Visitor>
        void collectInShaft(const std::vector<MathPlane3d>& someShaftPlanes, Visitor&& aVisitor) const
        {
            traverse([&someShaftPlanes](const Box& aBox) { return aBox.mayMeetShaft(someShaftPlanes); }, aVisitor);
        }

        /** @brief Visit the faces whose box the segment from anOrigin to anOrigin + aDirection * aLength may meet, the box
        grown by aMargin (0 for a ray, the larger radius for a beam capsule)*/
        template <class Visitor>
        void collectAlong(const MathVector3f& anOrigin, const MathVector3f& aDirection, float aLength, float aMargin, Visitor&& aVisitor) const
        {
            float inverse[3];
            for (int c = 0; c < 3; c++)
            {
                inverse[c] = aDirection[c] != 0.0f ? 1.0f / aDirection[c] : std::numeric_limits<float>::infinity();
            }
            traverse([&](const Box& aBox) { return aBox.meetsSegment(anOrigin, aDirection, inverse, aLength, aMargin); }, aVisitor);
        }

        /** @brief An axis-aligned box of float coordinates, with the largest half-length of an edge of the faces in it*/
        struct Box
        {
            GeometryAABBf bounds;   /**< @brief The box, empty by default*/
            float radius = 0.0f;    /**< @brief The largest half-length of an edge of the faces in the box*/

            void grow(const MathVector3f& p)
            {
                bounds.grow(p);
            }
            void grow(const Box& b)
            {
                bounds.grow(b.bounds);
                radius = std::max(radius, b.radius);
            }
            bool mayMeetShaft(const std::vector<MathPlane3d>& somePlanes) const
            {
                return GeometryConvexHull::isBoxPotentiallyInside(somePlanes, bounds.getMin(), bounds.getMax(), radius);
            }
            bool meets(const Box& b) const
            {
                const MathVector3f& lower = bounds.getMin();
                const MathVector3f& upper = bounds.getMax();
                for (int c = 0; c < 3; c++)
                {
                    if (b.bounds.getMax()[c] < lower[c] || upper[c] < b.bounds.getMin()[c])
                    {
                        return false;
                    }
                }
                return true;
            }
            /* The slab test, conservative: the box grown by aMargin and by a relative epsilon, so that the float rounding
            of the test never drops a box the exact segment meets.*/
            bool meetsSegment(const MathVector3f& o, const MathVector3f& d, const float* inverse, float aLength, float aMargin) const
            {
                const MathVector3f& lower = bounds.getMin();
                const MathVector3f& upper = bounds.getMax();
                float t0 = 0.0f, t1 = aLength;
                for (int c = 0; c < 3; c++)
                {
                    const float slack = aMargin + 1e-5f * (std::fabs(lower[c]) + std::fabs(upper[c]) + 1.0f);
                    const float lo = lower[c] - slack, hi = upper[c] + slack;
                    if (d[c] == 0.0f)
                    {
                        if (o[c] < lo || o[c] > hi)
                        {
                            return false;
                        }
                        continue;
                    }
                    float a = (lo - o[c]) * inverse[c];
                    float b = (hi - o[c]) * inverse[c];
                    if (a > b)
                    {
                        std::swap(a, b);
                    }
                    t0 = std::max(t0, a);
                    t1 = std::min(t1, b);
                    if (t0 > t1)
                    {
                        return false;
                    }
                }
                return true;
            }
        };

    private:
        struct Node
        {
            Box box;
            uint32_t first = 0;   /**< @brief A leaf: its first face; an inner node: its left child (the right one follows its subtree)*/
            uint32_t count = 0;   /**< @brief A leaf: its face count; 0 for an inner node*/
            uint32_t right = 0;   /**< @brief An inner node: its right child*/
        };


        /** @brief The number of nodes of the hierarchy of aCount faces*/
        size_t countNodes(size_t aCount) const
        {
            return aCount <= mLeafSize ? 1 : 1 + countNodes(aCount / 2) + countNodes(aCount - aCount / 2);
        }

        /** @brief Build the node index over the faces [begin, end) of order, and its subtree in the nodes that follow

        The halves of aParallelCount faces or more are built by two threads, down to aParallelDepth levels: they write other
        nodes and another part of order.
        @return one past the last node of the subtree*/
        uint32_t buildNode(std::vector<uint32_t>& order, const std::vector<Box>& boxes, size_t begin, size_t end, uint32_t index,
                           size_t aParallelCount, int aParallelDepth)
        {
            Box box, centers;
            for (size_t i = begin; i < end; i++)
            {
                box.grow(boxes[order[i]]);
                const Box& b = boxes[order[i]];
                centers.grow(b.bounds.getCenter());
            }
            mNodes[index].box = box;
            if (end - begin <= mLeafSize)
            {
                mNodes[index].first = uint32_t(begin);
                mNodes[index].count = uint32_t(end - begin);
                return index + 1;
            }
            int axis = 0;
            for (int c = 1; c < 3; c++)
            {
                if (centers.bounds.getExtent()[c] > centers.bounds.getExtent()[axis])
                {
                    axis = c;
                }
            }
            const size_t middle = (begin + end) / 2;
            std::nth_element(order.begin() + begin, order.begin() + middle, order.begin() + end, [&](uint32_t a, uint32_t b)
            {
                return boxes[a].bounds.getMin()[axis] + boxes[a].bounds.getMax()[axis] < boxes[b].bounds.getMin()[axis] + boxes[b].bounds.getMax()[axis];
            });
            const uint32_t left = index + 1;
            mNodes[index].first = left;
            std::thread thread;
            if (aParallelDepth > 0 && end - begin >= aParallelCount)
            {
                try
                {
                    thread = std::thread([&, left]() { buildNode(order, boxes, begin, middle, left, aParallelCount, aParallelDepth - 1); });
                }
                catch (const std::system_error&)
                {
                    // no thread to be had: one half after the other
                }
            }
            const uint32_t right = thread.joinable() ? uint32_t(left + countNodes(middle - begin))
                                                     : buildNode(order, boxes, begin, middle, left, aParallelCount, aParallelDepth - 1);
            mNodes[index].right = right;
            const uint32_t last = buildNode(order, boxes, middle, end, right, aParallelCount, aParallelDepth - 1);
            if (thread.joinable())
            {
                thread.join();
            }
            return last;
        }

        template <class Test, class Visitor>
        void traverse(Test&& aTest, Visitor& aVisitor) const
        {
            if (mNodes.empty())
            {
                return;
            }
            uint32_t stack[128];
            size_t top = 0;
            stack[top++] = 0;
            while (top > 0)
            {
                const Node& node = mNodes[stack[--top]];
                if (!aTest(node.box))
                {
                    continue;
                }
                if (node.count > 0)
                {
                    for (uint32_t i = node.first; i < node.first + node.count; i++)
                    {
                        if (aTest(mBoxes[i]))
                        {
                            aVisitor(mFaces[i]);
                        }
                    }
                }
                else
                {
                    stack[top++] = node.right;
                    stack[top++] = node.first;
                }
            }
        }

        std::vector<Node> mNodes;
        size_t mLeafSize = cDefaultLeafSize;   /**< @brief The largest number of faces of a leaf*/
        std::vector<Face> mFaces;   /**< @brief The faces, in the order of the leaves*/
        std::vector<Box> mBoxes;    /**< @brief Their boxes*/
    };
}
