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
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <stack>
#include <queue>
#include "silhouette_mesh_face.h"
#include "geometry_face_bvh.h"
#include "geometry_face_embree.h"
#include "geometry_ray.h"
#include "math_geometry.h"
#include "math_integer_predicates.h"

namespace visilib
{
    struct GeometryDiscreteMeshDescription;
    class SilhouetteMeshFace;

    /** @brief Stores the occluders against which visibility is tested. The occluders are stored under the form of a connected set of faces, that are used for efficient silhouette detection.

    prepare() computes once what every query reads: the connected faces of each occluder, its bounding boxes, the
    largest coordinate, a BVH over all the faces (getFaceBvh), and with EMBREE an Embree scene of them (getFaceEmbree). After it, a query only reads the set, and queries may
    run on one set in several threads at once (the scene bake does), as long as none changes it meanwhile: the integer
    predicates snap it per query (setGrid), and setExcludedFaces changes its links.*/

    class GeometryOccluderSet
    {
    public:
        void addOccluder(GeometryDiscreteMeshDescription* info);

        /** @brief Prepare the scene before the queries: the connected faces, the boxes, the extent and the face BVH*/
        void prepare();

        /** @brief The largest number of faces of a leaf of the face BVH, read by prepare (GeometryFaceBvh::cDefaultLeafSize by default)*/
        void setFaceBvhLeafSize(size_t aLeafSize)
        {
            mFaceBvhLeafSize = aLeafSize;
        }

        /** @brief The BVH over the faces of the occluders (empty before prepare)*/
        const GeometryFaceBvh& getFaceBvh() const
        {
            return mFaceBvh;
        }

        /** @brief The Embree scene of the faces of the occluders (not available before prepare, or without EMBREE)*/
        const GeometryFaceEmbree& getFaceEmbree() const
        {
            return mFaceEmbree;
        }

        size_t getOccluderCount()const
        {
            return mOccluders.size();
        }

        /** @brief The mesh of an occluder, as the caller gave it*/
        const GeometryDiscreteMeshDescription* getOccluder(size_t geometryId) const
        {
            return mOccluders[geometryId];
        }

        /** @brief Return the list of connected faces of a mesh

        @param scene: the scene containing the triangle mesh
        @param geometryId: the index of the triangle mesh
        @return : the list of faces of the mesh, each facces contains a links to its neighbour faces
        */

        std::vector<SilhouetteMeshFace>* getOccluderConnectedFaces(size_t geometryId);

        /** @brief Restore the faces of the scene to their initial state, discarding any clipping if it has been performed*/

        void restoreOccluderConnectedFaces();

        /** @brief Store the list of faces of a mesh

        @param mesh: the triangle mesh
        @param: the list of faces
        */
        void setOccluderConnectedFaces(GeometryDiscreteMeshDescription* mesh, std::vector<SilhouetteMeshFace>& aFaces);

        /** @brief Snap the vertices of the occluders to aGrid, or restore them when the grid is not valid.

        The meshes of the caller are left untouched: the occluder set keeps snapped copies of their vertices, and its
        faces read their vertices there. The copies are made again only when the grid changes.*/
        void setGrid(const MathIntegerGrid& aGrid);

        /** @brief The grid the vertices are snapped to (not valid when they are not)*/
        const MathIntegerGrid& getGrid() const
        {
            return mGrid;
        }

        /** @brief The largest absolute value of the coordinates of the occluders, as given by the caller*/
        double getExtent();

        /** @brief Leave faces out of the occluders, until clearExcludedFaces (or the next call): the faces of a receiver,
        which would block the lines that end on it.

        An excluded face is absent for every reader of the faces: the silhouette extraction skips it, and its neighbours
        see a border edge where they share an edge with it (their links to it are cut, and restored by
        clearExcludedFaces). Its vertices stay in the bounding boxes of the occluders.

        @param someFaces: the faces, as (geometry id, face index) pairs
        */
        void setExcludedFaces(const std::vector<std::pair<size_t, size_t>>& someFaces);

        /** @brief Put back the faces left out by setExcludedFaces*/
        void clearExcludedFaces();

        /** @brief The faces left out, as (geometry id, face index) pairs*/
        const std::vector<std::pair<size_t, size_t>>& getExcludedFaces() const
        {
            return mExcludedFaces;
        }

        ~GeometryOccluderSet()
        {
            for (auto iter : mConnectedFacesCache)
            {
                delete iter;
            }

            for (auto iter : mOccluders)
            {
                delete iter;
            }

        }
    private:

        /** @brief Provides a unique key for each edge of the triangle mesh. The edge is ordered*/

        size_t getKey(size_t v0, size_t v1, size_t myFaceNumber)
        {
            return v0 < v1 ? v0 * myFaceNumber + v1 : v1 * myFaceNumber + v0;
        }

        /** @brief Compute the list of faces of a triangle mesh, containing the adjacency information

        The adjacency is computed in a single pass over the triangle mesh, by constructing on the fly the edge connectivity information

        @param mesh: the triangle mesh
        @param: the list of faces
        */
        void extractConnectedMeshFaces(GeometryDiscreteMeshDescription* mesh, std::vector<SilhouetteMeshFace>& aFaces);


        /**@brief The list of faces of the triangle meshes.

        The faces are stored in a map indexed by the id of the mesh
        */
        std::vector<std::vector<SilhouetteMeshFace>*> mConnectedFacesCache;
        std::unordered_map<size_t, size_t> mLastHit;
        std::vector<GeometryDiscreteMeshDescription*> mOccluders;
        std::vector<GeometryAABBf> mBoundingBoxes;

        /** @brief The vertex array the faces of an occluder read: the snapped copy when there is a grid*/
        const float* getVertexArray(size_t geometryId) const
        {
            return mGrid.isValid() ? &mSnappedVertices[geometryId][0] : mOccluders[geometryId]->vertexArray;
        }

        /** @brief Point the cached faces of an occluder to the vertex array they have to read*/
        void pointFaces(size_t geometryId)
        {
            if (mConnectedFacesCache[geometryId] == nullptr)
            {
                return;
            }
            GeometryDiscreteMeshDescription* mesh = mOccluders[geometryId];
            std::vector<SilhouetteMeshFace>& faces = *mConnectedFacesCache[geometryId];
            for (size_t i = 0; i < mesh->faceCount; i++)
            {
                faces[i].setGeometry(mesh, i, getVertexArray(geometryId));
            }
        }

        MathIntegerGrid mGrid;                               /**< @brief The grid the vertices are snapped to*/
        std::vector<std::vector<float>> mSnappedVertices;    /**< @brief The snapped copies of the vertices, by occluder*/
        double mExtent = -1.0;                               /**< @brief The largest absolute coordinate, computed once*/
        GeometryFaceBvh mFaceBvh;                            /**< @brief The BVH over the faces, built by prepare*/
        size_t mFaceBvhLeafSize = GeometryFaceBvh::cDefaultLeafSize; /**< @brief The largest number of faces of its leaves*/
        GeometryFaceEmbree mFaceEmbree;                      /**< @brief The Embree scene of the faces, built by prepare*/

        /** @brief A link of a face to an excluded neighbour, cut by setExcludedFaces*/
        struct CutLink
        {
            size_t geometryId;  /**< @brief The mesh*/
            size_t face;        /**< @brief The face whose link is cut*/
            size_t edge;        /**< @brief Its edge shared with the excluded face*/
            int neighbour;      /**< @brief The excluded face*/
        };
        std::vector<std::pair<size_t, size_t>> mExcludedFaces; /**< @brief The faces left out (see setExcludedFaces)*/
        std::vector<CutLink> mCutLinks;                      /**< @brief The links cut, to restore*/
    };

    inline void GeometryOccluderSet::setExcludedFaces(const std::vector<std::pair<size_t, size_t>>& someFaces)
    {
        clearExcludedFaces();
        for (const auto& excluded : someFaces)
        {
            V_ASSERT(excluded.first < mOccluders.size() && excluded.second < mOccluders[excluded.first]->faceCount);
            (*getOccluderConnectedFaces(excluded.first))[excluded.second].setExcluded(true);
        }
        mExcludedFaces = someFaces;
        for (const auto& excluded : someFaces)
        {
            std::vector<SilhouetteMeshFace>& faces = *mConnectedFacesCache[excluded.first];
            const SilhouetteMeshFace& face = faces[excluded.second];
            for (size_t e = 0; e < face.getVertexCount(); e++)
            {
                const int n = face.getNeighbours(e);
                if (n < 0 || faces[n].isExcluded())
                {
                    continue;
                }
                for (size_t k = 0; k < faces[n].getVertexCount(); k++)
                {
                    if (faces[n].getNeighbours(k) == int(excluded.second))
                    {
                        mCutLinks.push_back(CutLink{ excluded.first, size_t(n), k, int(excluded.second) });
                        faces[n].setNeighbour(k, -1);
                    }
                }
            }
        }
    }

    inline void GeometryOccluderSet::clearExcludedFaces()
    {
        for (auto link = mCutLinks.rbegin(); link != mCutLinks.rend(); ++link)
        {
            (*mConnectedFacesCache[link->geometryId])[link->face].setNeighbour(link->edge, link->neighbour);
        }
        for (const auto& excluded : mExcludedFaces)
        {
            (*mConnectedFacesCache[excluded.first])[excluded.second].setExcluded(false);
        }
        mCutLinks.clear();
        mExcludedFaces.clear();
    }

    inline std::vector<SilhouetteMeshFace>* GeometryOccluderSet::getOccluderConnectedFaces(size_t geometryId)
    {
        std::vector<SilhouetteMeshFace>* myFaces;

        if (mConnectedFacesCache[geometryId] == nullptr)
        {
            GeometryDiscreteMeshDescription* mesh = mOccluders[geometryId];

            myFaces = new std::vector<SilhouetteMeshFace>();
            extractConnectedMeshFaces(mesh, *myFaces);
            mConnectedFacesCache[geometryId] = myFaces;
            if (mGrid.isValid())
            {
                pointFaces(geometryId);
            }
        }
        return mConnectedFacesCache[geometryId];
    }

    inline void GeometryOccluderSet::restoreOccluderConnectedFaces()
    {
        //remove the clipping performed if any
        for (size_t geometryId = 0; geometryId < mConnectedFacesCache.size(); geometryId++)
        {
            pointFaces(geometryId);
        }
    }

    inline void GeometryOccluderSet::extractConnectedMeshFaces(GeometryDiscreteMeshDescription* mesh, std::vector<SilhouetteMeshFace>& aFaces)
    {
        size_t myFaceNumber = mesh->faceCount;

        aFaces.clear();
        aFaces.resize(myFaceNumber);

        for (size_t i = 0; i < myFaceNumber; i++)
        {
            aFaces[i].setGeometry(mesh, i);
        }
        std::unordered_map<size_t, MathVector2i> myEdgesMap;

        for (size_t myTriangle = 0; myTriangle < myFaceNumber; myTriangle++)
        {
            const std::vector<int> myIndices = mesh->getIndices(myTriangle);

            for (size_t myEdge = 0; myEdge < 3; myEdge++)
            {
                size_t myBegin = myIndices[myEdge];
                size_t myEnd = myIndices[(myEdge + 1) % myIndices.size()];

                const size_t key = getKey(myBegin, myEnd, mesh->faceCount*3);
                auto iter = myEdgesMap.find(key);
                if (iter == myEdgesMap.end())
                {
                    aFaces[myTriangle].setNeighbour(myEdge, -1);
                    myEdgesMap.insert(std::pair<size_t, MathVector2i>(key, MathVector2i(myTriangle, myEdge)));
                }
                else
                {
                    size_t myNeighborTriangle = iter->second.x;
                    size_t myNeighborEdge = iter->second.y;

                    myEdgesMap.erase(iter);

                    aFaces[myTriangle].setNeighbour(myEdge, (int)myNeighborTriangle);
                    aFaces[myNeighborTriangle].setNeighbour(myNeighborEdge, (int)myTriangle);
                }
            }
        }
    }

    inline void GeometryOccluderSet::setOccluderConnectedFaces(GeometryDiscreteMeshDescription* mesh, std::vector<SilhouetteMeshFace> & aFaces)
    {
        size_t myFaceNumber = mesh->faceCount;

        for (size_t i = 0; i < myFaceNumber; i++)
        {
            aFaces[i].setGeometry(mesh, i);
        }
    }

    inline void GeometryOccluderSet::addOccluder(GeometryDiscreteMeshDescription* info)
    {
        mOccluders.push_back(info);
        mConnectedFacesCache.push_back(nullptr);
    }

    /** @brief Prepare the scene before ray tracing */
    inline void GeometryOccluderSet::prepare()
    {
        for (size_t i = 0; i < mOccluders.size(); i++)
        {
            GeometryDiscreteMeshDescription* myTriangleMesh = mOccluders[i];
            MathVector3f myMin, myMax;
            MathArithmetic<float>::getMinMax(myTriangleMesh->vertexArray, myTriangleMesh->vertexCount, myMin, myMax);
            mBoundingBoxes.push_back(GeometryAABBf(myMin, myMax));
        }
        // what the queries read, computed here once: they then never write the set
        std::vector<const std::vector<SilhouetteMeshFace>*> faces;
        for (size_t i = 0; i < mOccluders.size(); i++)
        {
            faces.push_back(getOccluderConnectedFaces(i));
        }
        getExtent();
        mFaceBvh.build(faces, mFaceBvhLeafSize);
        mFaceEmbree.build(faces);
    }
    inline double GeometryOccluderSet::getExtent()
    {
        if (mExtent < 0.0)
        {
            mExtent = 0.0;
            for (GeometryDiscreteMeshDescription* mesh : mOccluders)
            {
                for (size_t i = 0; i < 3 * mesh->vertexCount; i++)
                {
                    mExtent = std::max(mExtent, std::fabs(double(mesh->vertexArray[i])));
                }
            }
        }
        return mExtent;
    }

    inline void GeometryOccluderSet::setGrid(const MathIntegerGrid& aGrid)
    {
        if (aGrid.isValid() == mGrid.isValid() && aGrid.getStep() == mGrid.getStep())
        {
            return;
        }
        mGrid = aGrid;
        mSnappedVertices.clear();
        if (mGrid.isValid())
        {
            mSnappedVertices.resize(mOccluders.size());
            for (size_t id = 0; id < mOccluders.size(); id++)
            {
                const GeometryDiscreteMeshDescription* mesh = mOccluders[id];
                mSnappedVertices[id].resize(3 * mesh->vertexCount);
                for (size_t i = 0; i < 3 * mesh->vertexCount; i++)
                {
                    mSnappedVertices[id][i] = mGrid.snap(mesh->vertexArray[i]);
                }
            }
        }
        for (size_t id = 0; id < mOccluders.size(); id++)
        {
            pointFaces(id);
        }
    }
}
