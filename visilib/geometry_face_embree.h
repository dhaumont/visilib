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

#include <cstdint>
#include <vector>
#include "geometry_face_bvh.h"
#include "silhouette_mesh_face.h"

#ifdef EMBREE
#include "embree4/rtcore.h"
#include "embree4/rtcore_ray.h"
#endif

namespace visilib
{
    /** @brief The faces of the occluders in one Embree scene (Embree 4), built once (GeometryOccluderSet::prepare) and
    then only read: the queries running in several threads cast their thin rays in it at once.

    One Embree geometry per occluder, its geometry id that of the occluder; a face of more than three vertices is a fan
    of triangles, each primitive mapped back to its face. A cast reports every face the ray meets (each primitive hit
    is rejected in the filter, so that the traversal goes on), as candidates: the caller keeps those it wants. Without
    EMBREE, the class is empty and isAvailable is false.*/
    class GeometryFaceEmbree
    {
    public:
        GeometryFaceEmbree() = default;
        GeometryFaceEmbree(const GeometryFaceEmbree&) = delete;
        GeometryFaceEmbree& operator=(const GeometryFaceEmbree&) = delete;

#ifdef EMBREE
        ~GeometryFaceEmbree()
        {
            clear();
        }

        /** @brief Commit the faces of the occluders, someOccluders[g] the faces of the occluder g*/
        void build(const std::vector<const std::vector<SilhouetteMeshFace>*>& someOccluders)
        {
            clear();
            mScene = rtcNewScene(getDevice());
            // robust traversal: no hit lost between adjacent triangles
            rtcSetSceneFlags(mScene, RTC_SCENE_FLAG_ROBUST);
            mPrimitiveFaces.resize(someOccluders.size());
            for (size_t g = 0; g < someOccluders.size(); g++)
            {
                const std::vector<SilhouetteMeshFace>& faces = *someOccluders[g];
                std::vector<uint32_t>& primitiveFaces = mPrimitiveFaces[g];
                size_t vertexCount = 0;
                for (const SilhouetteMeshFace& face : faces)
                {
                    vertexCount += face.getVertexCount();
                    for (size_t t = 2; t < face.getVertexCount(); t++)
                    {
                        primitiveFaces.push_back(uint32_t(&face - faces.data()));
                    }
                }
                RTCGeometry mesh = rtcNewGeometry(getDevice(), RTC_GEOMETRY_TYPE_TRIANGLE);
                float* vertices = (float*)rtcSetNewGeometryBuffer(mesh, RTC_BUFFER_TYPE_VERTEX, 0, RTC_FORMAT_FLOAT3, 3 * sizeof(float), vertexCount);
                unsigned int* triangles = (unsigned int*)rtcSetNewGeometryBuffer(mesh, RTC_BUFFER_TYPE_INDEX, 0, RTC_FORMAT_UINT3, 3 * sizeof(unsigned int), primitiveFaces.size());
                size_t vertex = 0, triangle = 0;
                for (const SilhouetteMeshFace& face : faces)
                {
                    const size_t first = vertex;
                    for (size_t i = 0; i < face.getVertexCount(); i++, vertex++)
                    {
                        const MathVector3f& v = face.getVertex(i);
                        vertices[3 * vertex] = v.x;
                        vertices[3 * vertex + 1] = v.y;
                        vertices[3 * vertex + 2] = v.z;
                    }
                    for (size_t t = 2; t < face.getVertexCount(); t++, triangle++)
                    {
                        triangles[3 * triangle] = (unsigned int)first;
                        triangles[3 * triangle + 1] = (unsigned int)(first + t - 1);
                        triangles[3 * triangle + 2] = (unsigned int)(first + t);
                    }
                }
                rtcSetGeometryIntersectFilterFunction(mesh, collectFilter);
                rtcCommitGeometry(mesh);
                rtcAttachGeometryByID(mScene, mesh, (unsigned int)g);
                rtcReleaseGeometry(mesh);
            }
            rtcCommitScene(mScene);
        }

        /** @brief True once built*/
        bool isAvailable() const
        {
            return mScene != nullptr;
        }

        /** @brief Visit every face the ray from anOrigin along aDirection meets between aNear and aFar (a face may be
        visited more than once)*/
        template <class Visitor>
        void intersect(const MathVector3f& anOrigin, const MathVector3f& aDirection, float aNear, float aFar, Visitor&& aVisitor) const
        {
            Context context;
            rtcInitRayQueryContext(&context.context);
            context.owner = this;
            RTCIntersectArguments arguments;
            rtcInitIntersectArguments(&arguments);
            arguments.context = &context.context; // the filter of each geometry reads it (see build)

            RTCRayHit rayHit;
            rayHit.ray.org_x = anOrigin.x; rayHit.ray.org_y = anOrigin.y; rayHit.ray.org_z = anOrigin.z;
            rayHit.ray.dir_x = aDirection.x; rayHit.ray.dir_y = aDirection.y; rayHit.ray.dir_z = aDirection.z;
            rayHit.ray.tnear = aNear;
            rayHit.ray.tfar = aFar;
            rayHit.ray.mask = (unsigned int)-1;
            rayHit.ray.time = 0;
            rayHit.ray.id = 0;
            rayHit.ray.flags = 0;
            rayHit.hit.geomID = RTC_INVALID_GEOMETRY_ID;
            rayHit.hit.instID[0] = RTC_INVALID_GEOMETRY_ID;
            rtcIntersect1(mScene, &rayHit, &arguments);
            for (const GeometryFaceBvh::Face& face : context.hits)
            {
                aVisitor(face);
            }
        }

    private:
        /** @brief The ray query context of a cast, followed by its hits: the filter reaches them through it (the
        context is the first member, as Embree hands it to the filter).*/
        struct Context
        {
            RTCRayQueryContext context;
            const GeometryFaceEmbree* owner;
            std::vector<GeometryFaceBvh::Face> hits;
        };

        /* Records the face of the primitive hit, and rejects the hit: the traversal goes on to the next one.*/
        static void collectFilter(const RTCFilterFunctionNArguments* args)
        {
            if (args->context == nullptr || args->valid[0] != -1)
            {
                return;
            }
            Context* context = (Context*)args->context;
            const RTCHit* hit = (const RTCHit*)args->hit;
            context->hits.push_back(GeometryFaceBvh::Face{ hit->geomID, context->owner->mPrimitiveFaces[hit->geomID][hit->primID] });
            args->valid[0] = 0;
        }

        /** @brief The Embree device of the process, created at the first call (thread safe).*/
        static RTCDevice getDevice()
        {
            static RTCDevice device = rtcNewDevice(nullptr);
            return device;
        }

        void clear()
        {
            if (mScene != nullptr)
            {
                rtcReleaseScene(mScene);
                mScene = nullptr;
            }
            mPrimitiveFaces.clear();
        }

        RTCScene mScene = nullptr;                          /**< @brief The Embree scene, nullptr before build*/
        std::vector<std::vector<uint32_t>> mPrimitiveFaces; /**< @brief Per occluder, the face of each primitive*/
#else
        void build(const std::vector<const std::vector<SilhouetteMeshFace>*>&)
        {
        }
        bool isAvailable() const
        {
            return false;
        }
        template <class Visitor>
        void intersect(const MathVector3f&, const MathVector3f&, float, float, Visitor&&) const
        {
        }
#endif
    };
}
