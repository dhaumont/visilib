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

#include <vector>

#include "math_line_halfspace.h"
#include "visibility_lazy_occluders.h"
#include "visibility_lazy_tree.h"
#include "visibility_split_tree.h"

namespace visilib
{
    /** @brief The soft shadows of an area light, or a segment one, on a planar surface: exactly, without a query, each
    point growing the tree of the lines from the light where it needs it (see VisibilityLazyTree; Mora et al. 2012).

    One object serves one thread. The scene is only read.*/
    class VisibilityLazyShadow
    {
    public:
        /** @brief Start the tree of the lines from aLight (a convex polygon, or a segment) to aSurface, a convex polygon
        holding the points to light, lit on the side of its unit normal aNormal. The surface must be on one side of the
        plane of the light: either one, the light has two faces.*/
        void reset(GeometryOccluderSet& aScene, const std::vector<MathVector3d>& aLight, const std::vector<MathVector3d>& aSurface, const MathVector3d& aNormal, uint32_t aSeed = 1)
        {
            mLight.clear();
            mTree.reset(mLight, aSeed);
            if (aSurface.empty() || aLight.size() < 2)
            {
                return;
            }
            // the part of the light in front of the surface: the same for all its points
            const MathPlane3d surface(aNormal, -aNormal.dot(aSurface[0]));
            clipLight(aLight, surface);
            if (mLight.empty())
            {
                return;
            }
            mTree.reset(mLight, aSeed);

            std::vector<MathPlane3d> cuts{ surface };
            if (aLight.size() > 2)
            {
                MathVector3d normal(0, 0, 0), center(0, 0, 0);
                for (size_t i = 1; i + 1 < aLight.size(); i++)
                {
                    normal += MathVector3d::cross(aLight[i] - aLight[0], aLight[i + 1] - aLight[0]);
                }
                for (const MathVector3d& p : aSurface)
                {
                    center += p * (1.0 / double(aSurface.size()));
                }
                const double length = normal.getNorm();
                if (length > 0.0)
                {
                    normal = normal * ((normal.dot(center - aLight[0]) < 0.0 ? -1.0 : 1.0) / length);
                    cuts.push_back(MathPlane3d(normal, -normal.dot(aLight[0])));
                }
            }
            VisibilityLazyOccluders::collectInShaft(aScene, VisibilityLazyOccluders::getShaftPlanes(mLight, aSurface), cuts, [this](const VisibilityLazyOccluders::Polygon& aPolygon)
            {
                mTree.addOccluder(aPolygon.vertices, aPolygon.lines, true);
            });
        }

        /** @brief The light received at the point x of the surface, n its normal: the form factor of the part of the light it
        sees (the irradiance of a segment light), and of the whole light in front of it.*/
        VisibilitySplitTree::Lighting light(const MathVector3d& x, const MathVector3d& n)
        {
            VisibilitySplitTree::Lighting lighting;
            if (mLight.empty())
            {
                return lighting;
            }
            lighting.unoccluded = MathLineForms::getIrradiance(x, n, mLight);
            if (mTree.getOccluderCount() == 0)
            {
                lighting.visible = lighting.unoccluded;
                return lighting;
            }
            const size_t visited = mTree.getStatistics().visited;
            query(x, [&](const std::vector<MathVector3d>& aFragment)
            {
                lighting.visible += MathLineForms::getIrradiance(x, n, aFragment);
            });
            lighting.visited = mTree.getStatistics().visited - visited;
            return lighting;
        }

        /** @brief Give aVisitor(fragment) the parts of the light the point x sees.*/
        template <class Visitor>
        void query(const MathVector3d& x, Visitor&& aVisitor)
        {
            if (mLight.empty())
            {
                return;
            }
            ShadowPoint<Visitor> point{ x, aVisitor };
            mTree.query(mLight, 1e-14 * mTree.getScale() * mTree.getScale(), point);
        }

        /** @brief The part of the light in front of the surface (empty: it is unlit).*/
        const std::vector<MathVector3d>& getLight() const { return mLight; }

        VisibilityLazyTree& getTree() { return mTree; }

    private:
        /** @brief The question of a point to the tree (see VisibilityLazyTree::query): the lines to the points of the light.*/
        template <class Visitor>
        struct ShadowPoint
        {
            const MathVector3d& x;
            Visitor& visitor;

            MathLineHalfSpace getHalfSpace(const MathVector3d& D, const MathVector3d& L) const { return MathLineForms::throughReceiverPoint(D, L, 1.0, x); }
            bool isSettled(const std::vector<int>*, const std::vector<MathVector3d>&) const { return false; }
            static const bool cUsesPriority = false;
            double getPriority(int, const std::vector<MathVector3d>&) const { return 0.0; }
            bool matters(int, const std::vector<MathVector3d>&) const { return true; }
            void visit(const VisibilityLazyTree::Leaf& aLeaf, const std::vector<MathVector3d>& aFragment)
            {
                if (!aLeaf.blocked)
                {
                    visitor(aFragment);
                }
            }
        };

        void clipLight(const std::vector<MathVector3d>& aLight, const MathPlane3d& aSurface)
        {
            const size_t count = aLight.size();
            for (size_t i = 0; i < count; i++)
            {
                const double da = aSurface.dot(aLight[i]);
                if (da >= 0.0)
                {
                    mLight.push_back(aLight[i]);
                }
                if (count == 2 && i == 1)
                {
                    break;
                }
                const MathVector3d& b = aLight[(i + 1) % count];
                const double db = aSurface.dot(b);
                if ((da > 0.0 && db < 0.0) || (da < 0.0 && db > 0.0))
                {
                    mLight.push_back(aLight[i] + (b - aLight[i]) * (da / (da - db)));
                }
            }
            if (mLight.size() < std::min<size_t>(count, 3))
            {
                mLight.clear();
            }
        }

        std::vector<MathVector3d> mLight;
        VisibilityLazyTree mTree;
    };
}
