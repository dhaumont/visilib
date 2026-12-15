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
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include "silhouette_mesh_face.h"

namespace visilib
{
    /** @brief The faces of one occluder as a query sees them: the faces of the occluder set, shared by every query and
    never written by one, with the faces the query clipped in their place.

    A face cut by the plane of a query polygon (see VisibilityExactQueryConfiguration::clipOccludersToSources) is
    replaced by the fan of triangles of its part between the planes: the first triangle takes the index of the face, the
    others get indices after the last face of the occluder. The triangles keep the neighbours of the edges they keep
    (the edges of a neighbour still point to the index of the face, that is to the first triangle, in the same plane),
    are linked to each other along the fan, and get no neighbour (-1) along a cut. They live in the table, at stable
    addresses, as long as the query.

    A face behind a plane, or on it, is left out (skip): it is no occluder of the query, and a link to it reads as none.

    Without clipped faces, the table reads the shared faces and nothing else.*/
    class SilhouetteFaceTable
    {
    public:
        /** @brief Read the faces aFaces, with no face clipped*/
        void reset(const std::vector<SilhouetteMeshFace>* aFaces)
        {
            mShared = aFaces;
            mReplaced.clear();
            mSkipped.clear();
            mExtras.clear();
            mOrigins.clear();
            mOwned.clear();
            mVertices.clear();
        }

        /** @brief The faces of the occluder set, without the clipped ones*/
        const std::vector<SilhouetteMeshFace>& getSharedFaces() const
        {
            return *mShared;
        }

        /** @brief The number of faces: those of the occluder, and the extra triangles of the clipped faces*/
        size_t size() const
        {
            return mShared->size() + mExtras.size();
        }

        /** @brief The face of index i (see the class)*/
        const SilhouetteMeshFace& operator[](size_t i) const
        {
            const size_t shared = mShared->size();
            if (i >= shared)
            {
                return mOwned[mExtras[i - shared]];
            }
            if (!mReplaced.empty())
            {
                const auto replaced = mReplaced.find(i);
                if (replaced != mReplaced.end())
                {
                    return mOwned[replaced->second];
                }
            }
            return (*mShared)[i];
        }

        /** @brief Whether the face i of the occluder is replaced by its clipped part (or is one of its extra triangles)*/
        bool isClipped(size_t i) const
        {
            return i >= mShared->size() || mReplaced.find(i) != mReplaced.end();
        }

        /** @brief Leave the face aFace out: it lies behind the plane of a query polygon, or on it. A link of a neighbour
        to it reads as no neighbour (see isSkipped).*/
        void skip(size_t aFace)
        {
            mSkipped.insert(aFace);
        }

        /** @brief Whether the face i is left out (see skip)*/
        bool isSkipped(size_t i) const
        {
            return !mSkipped.empty() && mSkipped.find(i) != mSkipped.end();
        }

        /** @brief The neighbour of the face i along its edge anEdge, -1 if it has none or if it is left out*/
        int getNeighbour(size_t i, size_t anEdge) const
        {
            const int neighbour = (*this)[i].getNeighbours(anEdge);
            return neighbour >= 0 && isSkipped(size_t(neighbour)) ? -1 : neighbour;
        }

        /** @brief The face of the occluder set the face i is, or was clipped from*/
        size_t getOrigin(size_t i) const
        {
            const size_t shared = mShared->size();
            return i < shared ? i : mOrigins[i - shared];
        }

        /** @brief Replace the face aFace by the triangles of the convex polygon somePolygon, its part between the planes.
        someNeighbours gives, per edge of the polygon (from vertex k to k + 1), the neighbour of the face along it, or -1
        along a cut. The polygon has at least 3 vertices, in the order of the face.*/
        void replace(size_t aFace, const std::vector<MathVector3f>& somePolygon, const std::vector<int>& someNeighbours)
        {
            V_ASSERT(somePolygon.size() >= 3 && somePolygon.size() == someNeighbours.size() && aFace < mShared->size());
            const size_t first = mVertices.size();
            for (const MathVector3f& v : somePolygon)
            {
                mVertices.push_back(v);
            }
            // the fan from the vertex 0: triangle t is (0, t + 1, t + 2); its index is the face's for t = 0
            const size_t count = somePolygon.size() - 2;
            std::vector<size_t> indices(count);
            for (size_t t = 0; t < count; t++)
            {
                indices[t] = t == 0 ? aFace : mShared->size() + mExtras.size() + t - 1;
            }
            for (size_t t = 0; t < count; t++)
            {
                SilhouetteMeshFace triangle(3);
                triangle.setVertex(0, std::addressof(mVertices[first]));
                triangle.setVertex(1, std::addressof(mVertices[first + t + 1]));
                triangle.setVertex(2, std::addressof(mVertices[first + t + 2]));
                triangle.setFaceIndex(indices[t]);
                // edge 0: from the vertex 0 to t + 1, the polygon edge 0 for the first triangle, else the previous diagonal
                triangle.setNeighbour(0, t == 0 ? someNeighbours[0] : int(indices[t - 1]));
                // edge 1: the polygon edge t + 1
                triangle.setNeighbour(1, someNeighbours[t + 1]);
                // edge 2: from t + 2 back to 0, the last polygon edge for the last triangle, else the next diagonal
                triangle.setNeighbour(2, t + 1 == count ? someNeighbours[somePolygon.size() - 1] : int(indices[t + 1]));
                mOwned.push_back(triangle);
                if (t == 0)
                {
                    mReplaced[aFace] = mOwned.size() - 1;
                }
                else
                {
                    mExtras.push_back(mOwned.size() - 1);
                    mOrigins.push_back(aFace);
                }
            }
        }

    private:
        const std::vector<SilhouetteMeshFace>* mShared = nullptr;   /**< @brief The faces of the occluder set*/
        std::unordered_set<size_t> mSkipped;                        /**< @brief The faces left out*/
        std::unordered_map<size_t, size_t> mReplaced;               /**< @brief A clipped face: its index, its first triangle in mOwned*/
        std::vector<size_t> mExtras;                                /**< @brief The extra triangles, by index after the shared faces, in mOwned*/
        std::vector<size_t> mOrigins;                               /**< @brief The extra triangles, by index after the shared faces: the face they were clipped from*/
        std::deque<SilhouetteMeshFace> mOwned;                      /**< @brief The triangles of the clipped faces*/
        std::deque<MathVector3f> mVertices;                         /**< @brief Their vertices*/
    };
}
