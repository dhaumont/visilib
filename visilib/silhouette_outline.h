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
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "math_vector_3.h"
#include "silhouette_face_table.h"

namespace visilib
{
    /** @brief The outline of a patch of faces: the closed loops of edges that bound it, walked as its faces are.

    The number of times the outline winds around a line is the number of faces the line crosses, counted with the way it
    crosses each of them. Not zero, the line meets the patch, whatever the faces inside: the outline alone proves it.

    It is built from the faces: the edges of a silhouette leave out those outside of the shaft, and may not close. An
    edge walked both ways by faces of the patch is inside it, and is not of the outline.*/
    class SilhouetteOutline
    {
    public:
        /** @brief Forget the loops.*/
        void clear()
        {
            mVertices.clear();
            mLoops.clear();
        }

        /** @brief Compute the loops of the faces of someFaceIndices, but those of someSkippedFaces.

        The vertices within aTolerance (a part of the size of the loop) of the edge that replaces them are left out: the
        sides of a subdivided polygon come down to one edge each. With a zero tolerance, only those exactly on it.*/
        void build(const SilhouetteFaceTable& someFaces, const std::vector<size_t>& someFaceIndices,
                   const std::unordered_set<const SilhouetteMeshFace*>& someSkippedFaces, double aTolerance)
        {
            clear();

            // the edges the faces walk, less those walked back
            std::map<std::pair<Key, Key>, int> edges;
            for (size_t faceIndex : someFaceIndices)
            {
                const SilhouetteMeshFace& face = someFaces[faceIndex];
                if (someSkippedFaces.find(&face) != someSkippedFaces.end())
                {
                    continue;
                }
                for (size_t i = 0; i < face.getVertexCount(); i++)
                {
                    const MathVector2i edge = face.getEdge(i);
                    const Key a = getKey(face.getVertex(edge.x));
                    const Key b = getKey(face.getVertex(edge.y));
                    if (a == b)
                    {
                        continue;
                    }
                    const auto back = edges.find(std::make_pair(b, a));
                    if (back == edges.end())
                    {
                        edges[std::make_pair(a, b)]++;
                    }
                    else if (--back->second == 0)
                    {
                        edges.erase(back);
                    }
                }
            }

            // each face is a loop, and so is what is left of their sum: every vertex reached can be left
            std::map<Key, int> ids;
            while (!edges.empty())
            {
                std::vector<int> loop;
                const Key start = edges.begin()->first.first;
                Key current = start;
                do
                {
                    const float lowest = -std::numeric_limits<float>::infinity();
                    const auto next = edges.lower_bound(std::make_pair(current, Key{ lowest, lowest, lowest }));
                    V_ASSERT(next != edges.end() && next->first.first == current);
                    if (next == edges.end() || next->first.first != current)
                    {
                        clear(); // not a number among the coordinates: no outline, nothing is proved by it
                        return;
                    }
                    const auto id = ids.insert(std::make_pair(current, int(mVertices.size())));
                    if (id.second)
                    {
                        mVertices.push_back(MathVector3d(current[0], current[1], current[2]));
                    }
                    loop.push_back(id.first->second);
                    current = next->first.second;
                    if (--next->second == 0)
                    {
                        edges.erase(next);
                    }
                } while (current != start);

                removeAlignedVertices(loop, aTolerance);
                if (loop.size() >= 3)
                {
                    mLoops.push_back(loop);
                }
            }
        }

        /** @brief The loops, by the indices of their vertices.*/
        const std::vector<std::vector<int>>& getLoops() const { return mLoops; }

        const MathVector3d& getVertex(int anIndex) const { return mVertices[anIndex]; }

    private:
        typedef std::array<float, 3> Key;   // the position of a vertex: the faces of a mesh may not share their vertices

        static Key getKey(const MathVector3f& aVertex)
        {
            // a negative zero is a zero
            return Key{ aVertex.x + 0.0f, aVertex.y + 0.0f, aVertex.z + 0.0f };
        }

        /** @brief Take out of a loop the vertices that lie on its sides (see build).*/
        void removeAlignedVertices(std::vector<int>& aLoop, double aTolerance) const
        {
            MathVector3d low = mVertices[aLoop[0]];
            MathVector3d high = low;
            for (int id : aLoop)
            {
                const MathVector3d& v = mVertices[id];
                low = MathVector3d(std::min(low.x, v.x), std::min(low.y, v.y), std::min(low.z, v.z));
                high = MathVector3d(std::max(high.x, v.x), std::max(high.y, v.y), std::max(high.z, v.z));
            }
            const double tolerance = aTolerance * (high - low).getNorm();

            // the vertices taken out after each one kept: the edge that replaces them must pass by all of them, in order
            std::vector<std::vector<int>> removed(aLoop.size());
            for (size_t i = 0; aLoop.size() > 3 && i < aLoop.size();)
            {
                const size_t count = aLoop.size();
                const size_t before = (i + count - 1) % count;
                const MathVector3d a = mVertices[aLoop[before]];
                const MathVector3d side = mVertices[aLoop[(i + 1) % count]] - a;
                const double length = side.getNorm();

                std::vector<int> candidates = removed[before];
                candidates.push_back(aLoop[i]);
                candidates.insert(candidates.end(), removed[i].begin(), removed[i].end());

                bool aligned = length > 0.0;
                double last = 0.0;
                for (size_t k = 0; aligned && k < candidates.size(); k++)
                {
                    const MathVector3d d = mVertices[candidates[k]] - a;
                    const double along = d.dot(side) / length;
                    aligned = along >= last && along <= length && MathVector3d::cross(d, side).getNorm() <= tolerance * length;
                    last = along;
                }
                if (aligned)
                {
                    removed[before] = candidates;
                    aLoop.erase(aLoop.begin() + i);
                    removed.erase(removed.begin() + i);
                }
                else
                {
                    i++;
                }
            }
        }

        std::vector<MathVector3d> mVertices;
        std::vector<std::vector<int>> mLoops;
    };
}
