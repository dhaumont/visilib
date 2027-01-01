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
#include <cstdint>
#include <vector>
#include <math.h>
#include <stack>

#include "math_vector_2.h"
#include "math_vector_3.h"
#include "math_plane_3.h"
#include "math_arithmetic.h"
#include "math_geometry.h"
#include "math_predicates.h"
#include "geometry_convex_polygon.h"
#include "silhouette_mesh_face.h"
#include "geometry_convex_hull_builder.h"
#include "helper_index_table.h"
#include "helper_statistic_collector.h"
#include "silhouette.h"
#include "visilib_core.h"

namespace visilib
{

    /** @brief Provides the implemention of the silhouette optimization heuristics

    Instead of splitting the polytopes by all the edges of the occluders, the silhouette optimization heuristic detects and discards all the internal edges,
    that do not participate to the visibility between the source polygons. This is performed by extracting the silhouette edges of a triangle mesh occluder with respect to the
    source polygons. The silhouette detection starts from a face of the mesh. All the faces of the triangle mesh are visited successively by using the adjacency information between the faces.
    During the visit, the potential silhouette edges are detected and added to the silhouette. The resulting silhouette is attached to all the visited faces for later use.
    */

    class SilhouetteProcessor
    {
    public:
        SilhouetteProcessor(HelperStatisticCollector* aStatisticCollector);

        /** @brief Attach a debbuger to store debugging information of the silhouette computations */
        void attachVisualisationDebugger(HelperVisualDebugger* aDebugger) { mDebugger = aDebugger; }

        /** @brief Initialize the silhouette processor for the two source polygons */
        void init(const GeometryConvexPolygon& aSource1, const GeometryConvexPolygon& aSource2);

        /** @brief Extract all the silhouettes with respect to the two source polygons

        The computed silhouette are attached to all the visited faces during silhouette extraction.
        */
        void extractSilhouette(size_t geometryId, const SilhouetteFaceTable& faces, bool silhouetteOptimization, std::vector< Silhouette*>& silhouettes, const std::vector<uint32_t>* someCandidates = nullptr);

        /** @brief The planes of the shaft between the two source polygons (the faces of their convex hull), nullptr before init*/
        const std::vector<MathPlane3d>* getShaftPlanes() const
        {
            return mConvexHull != nullptr ? &mConvexHull->getFaces() : nullptr;
        }

        /** @brief Find the silhouette associated to a given face
        @param face: the index of the face we are looking for a silhouette
        @return: the silhouette if it exists, nullptr otherwise
        */
        Silhouette* findSilhouette(SilhouetteMeshFace* face)
        {
            const uint32_t record = mFaceTable.find(getKey(face));

            return record == HelperIndexTable::cNone ? nullptr : mFaces[record].mSilhouette;
        }

    private:

        /** @brief Test if the edge joining two faces is potentially a silhouette edge with respect to the two source polygons */
        bool isPotentialSilhouetteEdge(SilhouetteMeshFace* face0, SilhouetteMeshFace* face1);

        /** @brief  Actual implementation of the Test if the edge joining two faces is potentially a silhouette edge with respect to the two source polygons */
        bool isPotentialSilhouetteEdgeInternal(SilhouetteMeshFace* face0, SilhouetteMeshFace* face1);

        /** @brief The key of the edge between two faces, given by their positions in mFaces*/
        static uint64_t getEdgeKey(uint32_t aRecord0, uint32_t aRecord1);

        /** @brief Test if the provided face lies between the two source polygons */
        bool isPolygonBetweenSourcePlanes(SilhouetteMeshFace* face);

        /** @brief Compute the convex hull between the two souce polygons.   */
        void initConvexHull();

        /** @brief Add a silhouette to a face*/
        void addSilhouette(SilhouetteMeshFace* face, Silhouette* silhouette)
        {
            mFaces[getFaceRecord(face)].mSilhouette = silhouette;
        }

        /** @brief What is known of a face of an occluder met by the extraction*/
        struct FaceRecord
        {
            Silhouette* mSilhouette = nullptr;   /**< @brief The silhouette the face belongs to, null when none*/
            bool mIsTested = false;              /**< @brief Whether mIsBetweenSources is known*/
            bool mIsBetweenSources = false;      /**< @brief Whether the face is between the source polygons (see isPolygonBetweenSourcePlanes)*/
        };

        static uint64_t getKey(const SilhouetteMeshFace* aFace)
        {
            return uint64_t(reinterpret_cast<uintptr_t>(aFace));
        }

        /** @brief The record of a face in mFaces, made when it has none*/
        uint32_t getFaceRecord(const SilhouetteMeshFace* aFace)
        {
            const uint32_t record = mFaceTable.insert(getKey(aFace), uint32_t(mFaces.size()));
            if (record == mFaces.size())
            {
                mFaces.push_back(FaceRecord());
            }
            return record;
        }

        const GeometryConvexPolygon* mSource[2];                                       /**< @brief The two source polygons*/
        std::vector<FaceRecord> mFaces;                                                /**< @brief What is known of the faces met*/
        HelperIndexTable mFaceTable;                                                   /**< @brief The position in mFaces, by the address of the face*/
        HelperIndexTable mPotentialSilhouetteEdgeCache;                                /**< @brief Whether an edge is a potential silhouette edge (1, else 0), by the positions in mFaces of its two faces*/

        GeometryConvexHull* mConvexHull;                                               /**< @brief The convex hull of the source polygons*/
        HelperVisualDebugger* mDebugger;                                                     /**< @brief A debugger collecting debugging information during silhouette extraction*/
        HelperStatisticCollector* mHelperStatisticCollector;                           /**< @brief A statistic collector collecting statistics during silhouette extraction */
    };

    inline SilhouetteProcessor::SilhouetteProcessor(HelperStatisticCollector* aHelperStatisticCollector)
        : mDebugger(nullptr),
        mConvexHull(nullptr),
        mHelperStatisticCollector(aHelperStatisticCollector)
    {
        mSource[0] = nullptr;
        mSource[1] = nullptr;
    }

    inline void SilhouetteProcessor::init(const GeometryConvexPolygon& aSource1, const GeometryConvexPolygon& aSource2)
    {
        mSource[0] = &aSource1;
        mSource[1] = &aSource2;
        initConvexHull();
    }

    inline void SilhouetteProcessor::initConvexHull()
    {
        mConvexHull = GeometryConvexHullBuilder::build(mSource[0]->getVertices(), mSource[1]->getVertices());

        V_ASSERT(mConvexHull != nullptr);
    }

    //--------------------------------------------------------------------------------------
    // All silhouette optimization code from Otso Makinen
    // Hybrid Software and Umbra Software
    //--------------------------------------------------------------------------------------

    inline bool SilhouetteProcessor::isPolygonBetweenSourcePlanes(SilhouetteMeshFace * face)
    {
        FaceRecord& record = mFaces[getFaceRecord(face)];
        if (record.mIsTested)
            return record.mIsBetweenSources;

        bool inside = true;

        for (int i = 0; i < 2; i++)
        {
            bool vertexOnFrontSide = MathGeometry::hasVertexOnFrontSide(mSource[i]->getPlane(), face);

            if (!vertexOnFrontSide)
            {
                inside = false;
            }
        }
        record.mIsTested = true;
        record.mIsBetweenSources = inside;
        return inside;
    }

    /* The edge, by the positions in mFaces of its two faces, in a fixed order. (The sum of their addresses was used: faces stored in one array, at the
    indices i and j, then share their key with every other pair of the same sum i + j, and an edge read the answer of
    another one.)*/
    inline uint64_t SilhouetteProcessor::getEdgeKey(uint32_t aRecord0, uint32_t aRecord1)
    {
        return (uint64_t(std::min(aRecord0, aRecord1)) << 32) | uint64_t(std::max(aRecord0, aRecord1));
    }

    inline bool SilhouetteProcessor::isPotentialSilhouetteEdge(SilhouetteMeshFace * face0, SilhouetteMeshFace * face1)
    {
        const uint32_t record0 = getFaceRecord(face0);
        const uint64_t key = getEdgeKey(record0, getFaceRecord(face1));
        const uint32_t known = mPotentialSilhouetteEdgeCache.find(key);
        if (known != HelperIndexTable::cNone)
            return known != 0;

        bool result = isPotentialSilhouetteEdgeInternal(face0, face1);
        mPotentialSilhouetteEdgeCache.insert(key, result ? 1 : 0);
        return result;
    }

    inline static bool intersect(const GeometryConvexPolygon & polygon, const MathPlane3d & aPlane)
    {
        return MathPredicates::getRelativePosition(polygon.getVertices(), aPlane) == ON_BOUNDARY;
    }

    inline bool SilhouetteProcessor::isPotentialSilhouetteEdgeInternal(SilhouetteMeshFace * face0, SilhouetteMeshFace * face1)
    {
        if (!isPolygonBetweenSourcePlanes(face0) || !isPolygonBetweenSourcePlanes(face1))
        {
            return false;
        }

        MathPlane3d plane0 = convert<MathPlane3d>(MathGeometry::computePlane(face0->getVertex(0), face0->getVertex(1), face0->getVertex(2)));
        MathPlane3d plane1 = convert<MathPlane3d>(MathGeometry::computePlane(face1->getVertex(0), face1->getVertex(1), face1->getVertex(2)));

        for (int s = 0; s < 2; s++)
        {
            if (intersect(*mSource[s], plane0) || intersect(*mSource[s], plane1))
            {
                continue;
            }
            const MathVector3d& myVertex = mSource[s]->getVertex(0);
            double dot0 = plane0.dot(myVertex);
            double dot1 = plane1.dot(myVertex);
            if (MathArithmetic<double>::isSameSign(dot0, dot1))
            {
                return false;
            }
        }

        if (!MathArithmetic<double>::isSameSign(plane0.d, plane1.d))
        {
            return true;
        }

        if (MathGeometry::hasVertexOutsidePlane(plane1, face0))
        {
            return true;
        }

        return false;
    }

    inline void SilhouetteProcessor::extractSilhouette(size_t geometryId, const SilhouetteFaceTable & meshFaces, bool silhouetteOptimization, std::vector<Silhouette*> & silhouettes, const std::vector<uint32_t>* someCandidates)
    {
        const size_t seedCount = someCandidates != nullptr ? someCandidates->size() : meshFaces.size();
        if (seedCount == 0)
        {
            return;
        }
        std::vector<bool> processed;
        processed.resize(meshFaces.size());
        for (size_t seed = 0; seed < seedCount; seed++)
        {
            const size_t faceIndex = someCandidates != nullptr ? (*someCandidates)[seed] : seed;
            if (processed[faceIndex])
                continue;
            if (meshFaces[faceIndex].isExcluded() || meshFaces.isSkipped(faceIndex))
            {
                // left out of the occluders: a receiver face (its neighbours' links to it are cut), or a face the clip left out
                processed[faceIndex] = true;
                continue;
            }

            std::stack<int> stack;
            stack.push((int)faceIndex);

            Silhouette* s = nullptr; // made with the first face inside the shaft: a seed outside it gives none

            while (!stack.empty())
            {
                int myIndex = stack.top();
                stack.pop();
                if (processed[myIndex])
                    continue;

                V_ASSERT(!processed[myIndex]);
                processed[myIndex] = true;
                SilhouetteMeshFace* face = const_cast<SilhouetteMeshFace*>(&meshFaces[myIndex]);
                V_ASSERT(findSilhouette(face) == nullptr);

                if (mConvexHull != nullptr)
                {
                    std::vector<bool> hasNeighbours(face->getVertexCount(), true);

                    bool faceIsInsideHull = false;
                    for (int edgeIndex = 0; edgeIndex < face->getVertexCount(); edgeIndex++)
                    {
                        MathVector2i edge = face->getEdge(edgeIndex);

                        if (MathGeometry::isEdgePotentiallyInsideShaft(mConvexHull->getFaces(), face->getVertex(edge.x), face->getVertex(edge.y), false))
                        {
                            const int neighbour = meshFaces.getNeighbour(size_t(myIndex), size_t(edgeIndex));
                            faceIsInsideHull = true;
                            if (s == nullptr)
                            {
                                s = new Silhouette(meshFaces, geometryId);
                                silhouettes.push_back(s);
                            }

                            if (!silhouetteOptimization
                                || neighbour == -1 || isPotentialSilhouetteEdge(face, const_cast<SilhouetteMeshFace*>(&meshFaces[neighbour])))
                            {
                                s->addEdge(face, edgeIndex);
                                hasNeighbours[edgeIndex] = false;
                            }
                        }
                        else
                        {
                            hasNeighbours[edgeIndex] = false;
                        }
                    }

                    if (faceIsInsideHull)
                    {
                        addSilhouette(face, s);

                        if (mDebugger != nullptr)
                        {
                            mDebugger->addRemovedTriangle(face->getVertex(0), face->getVertex(1), face->getVertex(2));
                        }

                        s->addFace(*face);

                        mHelperStatisticCollector->inc(OCCLUDER_TRIANGLE_COUNT);

                        if (silhouetteOptimization)
                        {
                            for (int i = 0; i < face->getVertexCount(); i++)
                            {
                                if (hasNeighbours[i]&&!processed[face->getNeighbours(i)])
                                {
                                    stack.push(face->getNeighbours(i));
                                }
                            }
                        }

                    }
                }
            }
         }
    }
}
