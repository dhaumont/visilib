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

#include <map>
#include <unordered_set>
#include <vector>
#include <fstream>
#include "geometry_position_type.h"
#include "math_plucker_6.h"
#include "silhouette_face_table.h"

namespace visilib
{
    class HelperStatisticCollector;
    template <class P, class S>
    class VisibilityExactQuery_;

    class GeometryConvexPolygon;
    template <class S>
    class PluckerPolytope;
    class SilhouetteMeshFace;

    /** @brief The side of a silhouette edge, read from a side of its hyperplane: a hyperplane carried the other way
    (aSign < 0) swaps the two strict sides.*/
    inline GeometryPositionType getSignedSide(int aSign, GeometryPositionType aHyperplaneSide)
    {
        if (aSign > 0 || aHyperplaneSide == ON_BOUNDARY || aHyperplaneSide == ON_BOTH_SIDES)
        {
            return aHyperplaneSide;
        }
        return aHyperplaneSide == ON_NEGATIVE_SIDE ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE;
    }

    /** @brief A piece of a silhouette edge: one edge of one face of the occluder mesh. The pieces carry what is known
    of the mesh (the face, its neighbours); the silhouette edge they belong to is the candidate of the CSG.*/
    struct SilhouetteMeshEdge
    {
        SilhouetteMeshEdge(SilhouetteMeshFace* aFace, size_t anEdgeIndex, const SilhouetteFaceTable* someFaces, size_t anEdge)
            : mHyperPlaneIndex(0),
            mHyperPlaneSign(1),
            mFace(aFace),
            mFaces(someFaces),
            mEdgeIndex(anEdgeIndex),
            mEdge(anEdge),
            mLine(0),
            mLineSign(1)
        {
        }

        size_t mHyperPlaneIndex;            /**< @brief The hyperplane of the line of the piece, 0 until it is created*/
        int mHyperPlaneSign;                /**< @brief The orientation of the piece relative to its hyperplane*/
        SilhouetteMeshFace* mFace;          /**< @brief The face of the mesh the piece is an edge of*/
        const SilhouetteFaceTable* mFaces;  /**< @brief The faces of the occluder of mFace, as the query sees them: where its neighbours are*/
        size_t mEdgeIndex;                  /**< @brief The index of the piece among the edges of mFace*/
        size_t mEdge;                       /**< @brief The index of the silhouette edge the piece belongs to, in its silhouette*/
        size_t mLine;                       /**< @brief The line of the piece in the line table of the query (see SilhouetteLineTable)*/
        int mLineSign;                      /**< @brief The orientation of the piece relative to its line*/

        /** @brief The side of the piece, read from a side of its hyperplane*/
        GeometryPositionType getEdgeSide(GeometryPositionType aHyperplaneSide) const
        {
            return getSignedSide(mHyperPlaneSign, aHyperplaneSide);
        }
    };

    /** @brief A silhouette edge: the candidate splitting hyperplane of the CSG. It is made of pieces (see
    SilhouetteMeshEdge), the edges of the mesh lying on the same line with the same orientation.*/
    struct SilhouetteEdge
    {
        SilhouetteEdge()
            : mHyperPlaneIndex(0),
            mHyperPlaneSign(1),
            mScore(-1.0),
            mIsActive(true)
        {
        }

        size_t mHyperPlaneIndex;
        /** @brief The orientation of the edge relative to its hyperplane: -1 when the hyperplane was created for the
        same line the other way. A side of the edge is the side of the hyperplane times this sign.*/
        int mHyperPlaneSign;
        std::vector<size_t> mPieces;        /**< @brief The pieces of the edge, as indices in the mesh edges of its silhouette*/
        double mScore;
        bool mIsActive;

        /** @brief The side of the edge, read from a side of its hyperplane*/
        GeometryPositionType getEdgeSide(GeometryPositionType aHyperplaneSide) const
        {
            return getSignedSide(mHyperPlaneSign, aHyperplaneSide);
        }
    };


    /** @brief Store a silhouette, representing an occluder as seen from the sources. The silhouettes are stored under the form of a list of silhouette edges. A s
    They are extracted by the silhouette processor class. Each face of the occluder mesh belongs to a single silhouette at any time.
    In turn, each face of the occluder mesh stores a reference to the silhouette it belongs to.
    */

    class Silhouette
    {
        /**@brief A hash associated to a silhouette edge for storage in the silhouette */
        struct Hash
        {
        public:

            /**@brief Compute the haskey of a given silhouette edge*/
            std::size_t operator()(std::pair<SilhouetteMeshFace*, size_t> pair) const
            {
                size_t edgeHash = std::hash<size_t>()((size_t)(pair.first));
                size_t faceHash = std::hash<size_t>()(pair.second);

                return faceHash ^ edgeHash;
            }
        };

    public:

        Silhouette(const SilhouetteFaceTable& aFaces, const size_t aGeometryId)
            : mMeshFaces(aFaces),
            mGeometryId(aGeometryId),
            mAvailableEdgeCount(0)
        {

        }

        ~Silhouette()
        {
        }

        /**@brief Return the number of edges of the silhouette*/
        int getAvailableEdgeCount() const
        {
            return mAvailableEdgeCount;
        }

        /**@brief Return if the given edge of a given faces belongs to the silhouette*/
   //     bool hasEdge(ConnectedMeshElement* face, size_t edgeIndex) const;

        /**@brief Get the edges of the silhouette, the candidates of the CSG*/
        const std::vector<SilhouetteEdge>& getEdges() const { return mEdges; }

        std::vector<SilhouetteEdge>& getEdges() { return mEdges; }

        /**@brief Get the pieces of the edges: the edges of the mesh faces*/
        const std::vector<SilhouetteMeshEdge>& getMeshEdges() const { return mMeshEdges; }

        std::vector<SilhouetteMeshEdge>& getMeshEdges() { return mMeshEdges; }

        /**@brief The piece anIndex of the edge anEdge*/
        const SilhouetteMeshEdge& getPiece(const SilhouetteEdge& anEdge, size_t anIndex) const { return mMeshEdges[anEdge.mPieces[anIndex]]; }

        SilhouetteMeshEdge& getPiece(const SilhouetteEdge& anEdge, size_t anIndex) { return mMeshEdges[anEdge.mPieces[anIndex]]; }

        /**@brief Add an edge of a mesh face to the silhouette, as an edge of its own*/
        void addEdge(SilhouetteMeshFace* aFace, size_t anEdgeIndex);

        /**@brief Make the pieces on the same line (SilhouetteMeshEdge::mLine) with the same orientation one edge: the
        edges are rebuilt from the pieces, in the order of their first piece, all active. Pieces on the same line the
        other way make another edge: an edge is one side of one hyperplane.*/
        void mergeCollinearEdges();

        void addFace(const SilhouetteMeshFace& face)
        {
            mSilhouetteFaces.push_back(face.getFaceIndex());
        }

        SilhouetteEdge& getEdge(size_t edgeIndex)
        {
            return mEdges[edgeIndex];
        }

        const std::vector<size_t>& getEdgesProcessed() { return mEdgesProcessed; }

        void setEdgeActive(size_t edgeIndex, bool isActive)
        {
            SilhouetteEdge& edge = getEdge(edgeIndex);
            V_ASSERT(edge.mIsActive != isActive);

            edge.mIsActive = isActive;
            if (isActive)
                mAvailableEdgeCount++;
            else
                mAvailableEdgeCount--;
            V_ASSERT(mAvailableEdgeCount >= 0 && mAvailableEdgeCount <= mEdges.size());
        }
        void pushEdgeProcessed(size_t edgeIndex)
        {
            mEdgesProcessed.push_back(edgeIndex);
        }

        void popEdgeProcessed(size_t edgeIndex)
        {
            V_ASSERT(mEdgesProcessed.back() == edgeIndex);
            mEdgesProcessed.pop_back();
        }

        const std::vector<size_t>& getSilhouetteFaces() const
        {
            return mSilhouetteFaces;
        }

        /**@brief The faces of the occluder, as the query sees them (clipped ones included, see SilhouetteFaceTable)*/
        const SilhouetteFaceTable& getMeshFaces() const
        {
            return mMeshFaces;
        }

        size_t getGeometryId() const
        {
            return mGeometryId;
        }
    private:
        std::vector<SilhouetteEdge> mEdges;   /**<@brief The edges of the silhouette, each made of pieces of mMeshEdges*/
        std::vector<SilhouetteMeshEdge> mMeshEdges;   /**<@brief The pieces of the edges: a face and an edge index in the face*/
        std::vector<size_t> mEdgesProcessed;
        std::vector<size_t> mSilhouetteFaces;
        const SilhouetteFaceTable& mMeshFaces;
        const size_t mGeometryId;
        int mAvailableEdgeCount;
    };


    inline void Silhouette::addEdge(SilhouetteMeshFace* aFace, size_t anEdgeIndex)
    {
        mMeshEdges.push_back(SilhouetteMeshEdge(aFace, anEdgeIndex, &mMeshFaces, mEdges.size()));
        mEdges.push_back(SilhouetteEdge());
        mEdges.back().mPieces.push_back(mMeshEdges.size() - 1);
        mAvailableEdgeCount++;
    }

    inline void Silhouette::mergeCollinearEdges()
    {
        V_ASSERT(mEdgesProcessed.empty());
        std::map<std::pair<size_t, int>, size_t> edgeOfLine;
        mEdges.clear();
        for (size_t piece = 0; piece < mMeshEdges.size(); piece++)
        {
            SilhouetteMeshEdge& meshEdge = mMeshEdges[piece];
            auto known = edgeOfLine.insert(std::make_pair(std::make_pair(meshEdge.mLine, meshEdge.mLineSign), mEdges.size()));
            if (known.second)
            {
                mEdges.push_back(SilhouetteEdge());
            }
            meshEdge.mEdge = known.first->second;
            mEdges[meshEdge.mEdge].mPieces.push_back(piece);
        }
        mAvailableEdgeCount = int(mEdges.size());
    }

}

