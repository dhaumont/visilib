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
#include <vector>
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

        /** @brief Build the hierarchy over the faces of the occluders, someOccluders[g] the faces of the occluder g*/
        void build(const std::vector<const std::vector<SilhouetteMeshFace>*>& someOccluders)
        {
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
            mNodes.reserve(2 * mFaces.size());
            buildNode(order, boxes, 0, order.size());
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

        /** @brief Visit the faces whose box meets the box [aMin, aMax] (closed)*/
        template <class Visitor>
        void collect(const MathVector3f& aMin, const MathVector3f& aMax, Visitor&& aVisitor) const
        {
            Box query;
            query.lower = aMin;
            query.upper = aMax;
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
            MathVector3f lower = MathVector3f(std::numeric_limits<float>::max(), std::numeric_limits<float>::max(), std::numeric_limits<float>::max());
            MathVector3f upper = MathVector3f(-std::numeric_limits<float>::max(), -std::numeric_limits<float>::max(), -std::numeric_limits<float>::max());

            static float& at(MathVector3f& v, int c)
            {
                return c == 0 ? v.x : (c == 1 ? v.y : v.z);
            }
            void grow(const MathVector3f& p)
            {
                for (int c = 0; c < 3; c++)
                {
                    at(lower, c) = std::min(lower[c], p[c]);
                    at(upper, c) = std::max(upper[c], p[c]);
                }
            }
            float radius = 0.0f;   /**< @brief The largest half-length of an edge of the faces in the box*/

            void grow(const Box& b)
            {
                grow(b.lower);
                grow(b.upper);
                radius = std::max(radius, b.radius);
            }
            bool mayMeetShaft(const std::vector<MathPlane3d>& somePlanes) const
            {
                for (const MathPlane3d& plane : somePlanes)
                {
                    // the largest distance to the plane of a point of the box
                    double farthest = plane.d;
                    double scale = std::fabs(plane.d);
                    for (int c = 0; c < 3; c++)
                    {
                        const double n = plane.getNormal()[c];
                        farthest += n * (n > 0 ? upper[c] : lower[c]);
                        scale += std::fabs(n) * std::max(std::fabs(double(lower[c])), std::fabs(double(upper[c])));
                    }
                    if (farthest + radius * (1.0 + 1e-6) + 1e-6 * (scale + 1.0) < 0.0)
                    {
                        return false;
                    }
                }
                return true;
            }
            bool meets(const Box& b) const
            {
                for (int c = 0; c < 3; c++)
                {
                    if (b.upper[c] < lower[c] || upper[c] < b.lower[c])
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

        static constexpr size_t cLeafSize = 4;

        uint32_t buildNode(std::vector<uint32_t>& order, const std::vector<Box>& boxes, size_t begin, size_t end)
        {
            const uint32_t index = uint32_t(mNodes.size());
            mNodes.push_back(Node());
            Box box, centers;
            for (size_t i = begin; i < end; i++)
            {
                box.grow(boxes[order[i]]);
                const Box& b = boxes[order[i]];
                centers.grow(MathVector3f((b.lower.x + b.upper.x) * 0.5f, (b.lower.y + b.upper.y) * 0.5f, (b.lower.z + b.upper.z) * 0.5f));
            }
            mNodes[index].box = box;
            if (end - begin <= cLeafSize)
            {
                mNodes[index].first = uint32_t(begin);
                mNodes[index].count = uint32_t(end - begin);
                return index;
            }
            int axis = 0;
            for (int c = 1; c < 3; c++)
            {
                if (centers.upper[c] - centers.lower[c] > centers.upper[axis] - centers.lower[axis])
                {
                    axis = c;
                }
            }
            const size_t middle = (begin + end) / 2;
            std::nth_element(order.begin() + begin, order.begin() + middle, order.begin() + end, [&](uint32_t a, uint32_t b)
            {
                return boxes[a].lower[axis] + boxes[a].upper[axis] < boxes[b].lower[axis] + boxes[b].upper[axis];
            });
            const uint32_t left = buildNode(order, boxes, begin, middle);
            const uint32_t right = buildNode(order, boxes, middle, end);
            mNodes[index].first = left;
            mNodes[index].right = right;
            return index;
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
        std::vector<Face> mFaces;   /**< @brief The faces, in the order of the leaves*/
        std::vector<Box> mBoxes;    /**< @brief Their boxes*/
    };
}
