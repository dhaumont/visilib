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
#include <memory>
#include <random>
#include <set>
#include <utility>
#include <vector>

#include "geometry_convex_polygon.h"
#include "math_vector_3.h"
#include "silhouette.h"
#include "silhouette_mesh_face.h"
#include "visilib.h"

namespace visilib
{
    /** @brief An occluder as the sequential solver sees it before subtracting it: its silhouette patches, and the bounding
    sphere of the vertices of their faces (in double precision, whatever the arithmetic of the query).*/
    struct VisibilityOccluderCandidate
    {
        size_t geometryId;
        const std::vector<Silhouette*>* patches;
        MathVector3d center;
        double radius;
        /** @brief Silhouette edges (a face and an edge index) the solver leaves out: an ordering marks the edges it has
        proved useless, for instance hidden behind an occluder it takes first (see VisibilityLargeOccluderOrdering).*/
        std::set<std::pair<const SilhouetteMeshFace*, size_t>> skippedEdges;
        /** @brief An occluder an ordering added (see VisibilityOccluderOrdering::selectOccluders), not one of the scene.*/
        bool added = false;
    };

    /** @brief What the occluders an ordering adds are made of: their vertices, faces and silhouettes, kept by the solver for
    the time of the query (an ordering is const, and may serve several queries).*/
    struct VisibilityOrderingStorage
    {
        std::vector<std::unique_ptr<std::vector<MathVector3f>>> vertices;
        std::vector<std::unique_ptr<std::vector<SilhouetteMeshFace>>> faces;
        std::vector<std::unique_ptr<Silhouette>> silhouettes;
        std::vector<std::unique_ptr<std::vector<Silhouette*>>> patches;
    };

    /** @brief What an ordering may read of the query: the two polygons, and the centers the beam axis runs between.*/
    struct VisibilityOrderingContext
    {
        const GeometryConvexPolygon* light;
        const GeometryConvexPolygon* receiver;
        MathVector3d lightCenter;
        MathVector3d receiverCenter;
        VisibilityOrderingStorage* storage = nullptr; /**< @brief Where an ordering puts the occluders it adds, owned by the solver*/

        /** @brief The distance from a point to the segment from the light center to the receiver center.*/
        double getDistanceToAxis(const MathVector3d& aPoint) const
        {
            const MathVector3d axis = receiverCenter - lightCenter;
            const double length = axis.getSquaredNorm();
            const double t = length > 0.0 ? std::max(0.0, std::min(1.0, (aPoint - lightCenter).dot(axis) / length)) : 0.0;
            return (aPoint - (lightCenter + axis * t)).getNorm();
        }

        /** @brief The distance from a point to the plane of the light.*/
        double getDistanceToLight(const MathVector3d& aPoint) const
        {
            if (light == nullptr || light->getVertexCount() < 3)
            {
                return (aPoint - lightCenter).getNorm();
            }
            const MathPlane3d& plane = light->getPlane();
            return std::fabs(plane.mNormal.dot(aPoint) + plane.d);
        }
    };

    /** @brief The order in which the sequential solver subtracts the occluders, and the faces of each occluder (see
    VisibilitySequentialSolver::resolve). The answer of the query does not depend on it; the number of cells cut does:
    an occluder that blocks much of the beam, taken early, prunes the arrangement before the others are cut into it.

    The edges of a face stay together (its planes in a row, so that a cell that lies behind the face dies at the last of
    them): an ordering orders faces, not edges. The default keeps the order the solver had before: the occluders by
    geometry id (the order they come in), the faces by their first appearance among the silhouette edges.

    A caller can implement its own (VisibilityExactQueryConfiguration::customOccluderOrdering); the built-in ones are
    made by makeOccluderOrdering.*/
    class VisibilityOccluderOrdering
    {
    public:
        virtual ~VisibilityOccluderOrdering()
        {
        }

        /** @brief Choose the occluders before they are ordered: add some (with VisibilityOccluderCandidate::added, made in
        aContext.storage), and mark the edges of others the solver can leave out (skippedEdges). Nothing by default.*/
        virtual void selectOccluders(std::vector<VisibilityOccluderCandidate>& /*occluders*/, const VisibilityOrderingContext& /*aContext*/) const
        {
        }

        /** @brief Reorder the occluders, in place.*/
        virtual void orderOccluders(std::vector<VisibilityOccluderCandidate>& /*occluders*/, const VisibilityOrderingContext& /*aContext*/) const
        {
        }

        /** @brief Reorder the faces of one occluder, in place: its edges are subtracted face by face, in this order.*/
        virtual void orderFaces(std::vector<const SilhouetteMeshFace*>& /*faces*/, const VisibilityOrderingContext& /*aContext*/) const
        {
        }

        /** @brief The name of the ordering, for the statistics.*/
        virtual const char* getName() const
        {
            return "geometry id";
        }

        /** @brief The center of a face: the mean of its vertices.*/
        static MathVector3d getFaceCenter(const SilhouetteMeshFace& aFace)
        {
            MathVector3d center = MathVector3d::Zero();
            for (size_t i = 0; i < aFace.getVertexCount(); i++)
            {
                const MathVector3f& v = aFace.getVertex(i);
                center += MathVector3d(v.x, v.y, v.z);
            }
            return aFace.getVertexCount() > 0 ? center * (1.0 / double(aFace.getVertexCount())) : center;
        }

        /** @brief The area of a (convex) face: a fan of triangles from its first vertex.*/
        static double getFaceArea(const SilhouetteMeshFace& aFace)
        {
            MathVector3d sum = MathVector3d::Zero();
            for (size_t i = 1; i + 1 < aFace.getVertexCount(); i++)
            {
                const MathVector3f& a = aFace.getVertex(0);
                const MathVector3f& b = aFace.getVertex(i);
                const MathVector3f& c = aFace.getVertex(i + 1);
                sum += MathVector3d::cross(MathVector3d(b.x - a.x, b.y - a.y, b.z - a.z), MathVector3d(c.x - a.x, c.y - a.y, c.z - a.z));
            }
            return 0.5 * sum.getNorm();
        }
    };

    /** @brief An ordering by a key, the smallest first; ties keep the order they came in.*/
    class VisibilityKeyOrdering : public VisibilityOccluderOrdering
    {
    public:
        void orderOccluders(std::vector<VisibilityOccluderCandidate>& occluders, const VisibilityOrderingContext& aContext) const override
        {
            std::stable_sort(occluders.begin(), occluders.end(), [&](const VisibilityOccluderCandidate& a, const VisibilityOccluderCandidate& b)
                             { return getKey(a, aContext) < getKey(b, aContext); });
        }

        void orderFaces(std::vector<const SilhouetteMeshFace*>& faces, const VisibilityOrderingContext& aContext) const override
        {
            std::stable_sort(faces.begin(), faces.end(), [&](const SilhouetteMeshFace* a, const SilhouetteMeshFace* b)
                             { return getKey(*a, aContext) < getKey(*b, aContext); });
        }

    protected:
        virtual double getKey(const VisibilityOccluderCandidate& anOccluder, const VisibilityOrderingContext& aContext) const = 0;
        virtual double getKey(const SilhouetteMeshFace& aFace, const VisibilityOrderingContext& aContext) const = 0;
    };

    /** @brief The occluders (and faces) closest to the plane of the light first.*/
    class VisibilityLightDistanceOrdering : public VisibilityKeyOrdering
    {
    public:
        const char* getName() const override { return "closest to the light"; }

    protected:
        double getKey(const VisibilityOccluderCandidate& o, const VisibilityOrderingContext& c) const override
        {
            return std::max(0.0, c.getDistanceToLight(o.center) - o.radius);
        }
        double getKey(const SilhouetteMeshFace& f, const VisibilityOrderingContext& c) const override
        {
            return c.getDistanceToLight(getFaceCenter(f));
        }
    };

    /** @brief The occluders (and faces) closest to the axis of the beam first: the ones most likely to block the bulk of it.*/
    class VisibilityBeamAxisOrdering : public VisibilityKeyOrdering
    {
    public:
        const char* getName() const override { return "closest to the beam axis"; }

    protected:
        double getKey(const VisibilityOccluderCandidate& o, const VisibilityOrderingContext& c) const override
        {
            return std::max(0.0, c.getDistanceToAxis(o.center) - o.radius);
        }
        double getKey(const SilhouetteMeshFace& f, const VisibilityOrderingContext& c) const override
        {
            return c.getDistanceToAxis(getFaceCenter(f));
        }
    };

    /** @brief The occluders (and faces) of the largest apparent size first, seen from the axis of the beam: the radius of
    the bounding sphere over its distance to the axis (the area of a face over its squared distance).*/
    class VisibilityApparentSizeOrdering : public VisibilityKeyOrdering
    {
    public:
        const char* getName() const override { return "largest apparent size"; }

    protected:
        double getKey(const VisibilityOccluderCandidate& o, const VisibilityOrderingContext& c) const override
        {
            return -o.radius / std::max(c.getDistanceToAxis(o.center), 1e-9 * (1.0 + o.radius));
        }
        double getKey(const SilhouetteMeshFace& f, const VisibilityOrderingContext& c) const override
        {
            const double area = getFaceArea(f);
            const double distance = std::max(c.getDistanceToAxis(getFaceCenter(f)), 1e-9);
            return -area / (distance * distance);
        }
    };

    /** @brief A shuffle, reproducible from its seed: to compare the heuristics, and to test that the answer does not depend
    on the order.*/
    class VisibilityRandomOrdering : public VisibilityOccluderOrdering
    {
    public:
        explicit VisibilityRandomOrdering(unsigned int aSeed) : mSeed(aSeed)
        {
        }

        void orderOccluders(std::vector<VisibilityOccluderCandidate>& occluders, const VisibilityOrderingContext&) const override
        {
            std::mt19937 generator(mSeed);
            std::shuffle(occluders.begin(), occluders.end(), generator);
        }

        void orderFaces(std::vector<const SilhouetteMeshFace*>& faces, const VisibilityOrderingContext&) const override
        {
            // a stream of its own for each occluder, from the seed and the faces it holds
            std::mt19937 generator(mSeed + unsigned(faces.size()) * 2654435761u);
            std::shuffle(faces.begin(), faces.end(), generator);
        }

        const char* getName() const override { return "random"; }

    private:
        unsigned int mSeed;
    };

    /** @brief The built-in ordering of aType.*/
    inline std::unique_ptr<VisibilityOccluderOrdering> makeOccluderOrdering(VisibilityExactQueryConfiguration::OccluderOrderingType aType, unsigned int aSeed)
    {
        switch (aType)
        {
        case VisibilityExactQueryConfiguration::LIGHT_DISTANCE_ORDERING: return std::unique_ptr<VisibilityOccluderOrdering>(new VisibilityLightDistanceOrdering());
        case VisibilityExactQueryConfiguration::BEAM_AXIS_ORDERING: return std::unique_ptr<VisibilityOccluderOrdering>(new VisibilityBeamAxisOrdering());
        case VisibilityExactQueryConfiguration::APPARENT_SIZE_ORDERING: return std::unique_ptr<VisibilityOccluderOrdering>(new VisibilityApparentSizeOrdering());
        case VisibilityExactQueryConfiguration::RANDOM_ORDERING: return std::unique_ptr<VisibilityOccluderOrdering>(new VisibilityRandomOrdering(aSeed));
        default: return std::unique_ptr<VisibilityOccluderOrdering>(new VisibilityOccluderOrdering());
        }
    }
}
