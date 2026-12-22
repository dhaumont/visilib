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
#include <vector>

#include "math_line_halfspace.h"
#include "visibility_lazy_occluders.h"
#include "visibility_lazy_tree.h"

namespace visilib
{
    /** @brief The ambient occlusion of the points of a planar surface: the cosine weighted share of their hemisphere where
    an occluder lies within a radius, exactly, each point growing the tree of the lines from the surface where it needs
    it (see VisibilityLazyTree, and "Analytic Ambient Occlusion using Exact from-Polygon Visibility").

    The hemisphere of a point is the five faces of a half cube, which only carry directions. A fragment of them ends on
    an occluder, the nearest along all its directions; the part of it within the radius is bounded by straight edges and
    by arcs of the circle where the sphere cuts the plane of the occluder, and its form factor has a closed form (the
    paper cuts a tessellated sphere instead).

    With the falloff, an occluder at the distance t weighs 1 - sqrt(t / radius) instead of 1 (the paper's equation 4,
    read as what stays open). It is the mean, over s in [0, 1], of the occlusion within the radius s^2 radius: integrated
    so, it does not depend on how the tree cut the fragments, where the paper gives one distance to each fragment.

    One object serves one thread. The scene is only read.*/
    class VisibilityLazyAmbientOcclusion
    {
    public:
        /** @brief Start the tree of the lines from aSurface, a convex polygon holding the points, on the side of its unit
        normal aNormal.*/
        void reset(GeometryOccluderSet& aScene, const std::vector<MathVector3d>& aSurface, const MathVector3d& aNormal, double aRadius, bool aFalloff, uint32_t aSeed = 1)
        {
            start(aSurface, aNormal, aRadius, aFalloff, aSeed);
            if (aSurface.empty())
            {
                return;
            }
            const std::vector<MathPlane3d> cuts{ MathPlane3d(aNormal, -aNormal.dot(aSurface[0])) };
            VisibilityLazyOccluders::collectAround(aScene, aSurface, aRadius, cuts, [&](const VisibilityLazyOccluders::Polygon& aPolygon)
            {
                // within the radius of every point of the surface: whatever is in front of it changes nothing, but the falloff
                double farthest = 0.0;
                for (const MathVector3d& v : aPolygon.vertices)
                {
                    for (const MathVector3d& p : aSurface)
                    {
                        farthest = std::max(farthest, (v - p).getNorm());
                    }
                }
                mTree.addOccluder(aPolygon.vertices, aPolygon.lines, !aFalloff && farthest <= aRadius);
            });
        }

        /** @brief The same, every occluder in the convex region someCuts (planes of unit normal, dot >= 0 inside, that of the
        surface included) counting, at any distance, and none out of it: the ambient occlusion of the split trees of a bake.*/
        void resetInRegion(GeometryOccluderSet& aScene, const std::vector<MathVector3d>& aSurface, const MathVector3d& aNormal, const std::vector<MathPlane3d>& someCuts, uint32_t aSeed = 1)
        {
            start(aSurface, aNormal, 0.0, false, aSeed);
            VisibilityLazyOccluders::collectInShaft(aScene, std::vector<MathPlane3d>(), someCuts, [&](const VisibilityLazyOccluders::Polygon& aPolygon)
            {
                mTree.addOccluder(aPolygon.vertices, aPolygon.lines, true);
            });
        }

        /** @brief The occlusion of the point x of the surface: 0 for an open hemisphere, 1 for a closed one.*/
        double getOcclusion(const MathVector3d& x)
        {
            if (mTree.getOccluderCount() == 0)
            {
                return 0.0;
            }
            AmbientPoint point{ *this, x };
            for (const std::vector<MathVector3d>& face : mFaces)
            {
                mTree.query(face, 1e-14 * mTree.getScale(), point);
            }
            return std::min(1.0, point.occlusion);
        }

        VisibilityLazyTree& getTree() { return mTree; }

    private:
        /** @brief The question of a point to the tree (see VisibilityLazyTree::query): the lines along the directions of the
        half cube. An occluder n.y = o is met by x + t d at 1 / t = u.d, u = n / (o - n.x): which of two comes first along
        the directions of a fragment is seen at its vertices.*/
        struct AmbientPoint
        {
            VisibilityLazyAmbientOcclusion& owner;
            const MathVector3d& x;
            double occlusion = 0.0;

            /** @brief The lines from x along d: (x + d - x).L + (x x (x + d)).D, linear in d.*/
            MathLineHalfSpace getHalfSpace(const MathVector3d& D, const MathVector3d& L) const
            {
                MathLineHalfSpace h;
                h.gradient = L + MathVector3d::cross(D, x);
                return h;
            }

            /** @brief A hit within the radius along the whole fragment: what else it meets changes nothing, but the falloff.*/
            bool isSettled(const std::vector<int>* someHits, const std::vector<MathVector3d>& aFragment)
            {
                owner.setInverses(x, someHits);
                if (owner.mFalloff)
                {
                    return false;
                }
                for (const MathVector3d& u : owner.mInverses)
                {
                    bool within = true;
                    for (size_t i = 0; i < aFragment.size() && within; i++)
                    {
                        const double inverse = u.dot(aFragment[i]) * owner.mRadius;
                        within = inverse > 0.0 && aFragment[i].dot(aFragment[i]) <= inverse * inverse;
                    }
                    if (within)
                    {
                        return true;
                    }
                }
                return false;
            }

            /** @brief The nearest first, in the middle of the fragment: it hides others.*/
            static const bool cUsesPriority = true;
            double getPriority(int anOccluder, const std::vector<MathVector3d>& aFragment) const
            {
                const MathVector3d& n = owner.mTree.getNormal(anOccluder);
                const double distance = owner.mTree.getOffset(anOccluder) - n.dot(x);
                double sum = 0.0;
                for (const MathVector3d& d : aFragment)
                {
                    sum += n.dot(d);
                }
                return std::fabs(distance) > cEdgeOn * owner.mTree.getScale() ? std::max(0.0, sum / distance) : 0.0;
            }

            /** @brief Not when its plane is beyond the radius, or seen edge on, or when it is behind a hit, or beyond the
            radius, along the whole fragment.*/
            bool matters(int anOccluder, const std::vector<MathVector3d>& aFragment) const
            {
                const double distance = owner.mTree.getOffset(anOccluder) - owner.mTree.getNormal(anOccluder).dot(x);
                if ((owner.mRadius > 0.0 && std::fabs(distance) >= owner.mRadius) || std::fabs(distance) <= cEdgeOn * owner.mTree.getScale())
                {
                    return false;
                }
                const MathVector3d inverse = owner.mTree.getNormal(anOccluder) * (1.0 / distance);
                for (const MathVector3d& u : owner.mInverses)
                {
                    bool behind = true;
                    for (size_t i = 0; i < aFragment.size() && behind; i++)
                    {
                        behind = inverse.dot(aFragment[i]) <= u.dot(aFragment[i]);
                    }
                    if (behind)
                    {
                        return false;
                    }
                }
                return true;
            }

            void visit(const VisibilityLazyTree::Leaf& aLeaf, const std::vector<MathVector3d>& aFragment)
            {
                if (aLeaf.blocked)
                {
                    occlusion += MathLineForms::getFormFactor(MathVector3d(0, 0, 0), owner.mNormal, aFragment);
                }
                else if (aLeaf.hits != nullptr)
                {
                    owner.setInverses(x, aLeaf.hits);
                    occlusion += owner.getHitOcclusion(aFragment);
                }
            }
        };

        static constexpr double cEdgeOn = 1e-12;   /**< @brief Of the scale: a point on the plane of an occluder, which covers nothing from it*/

        void start(const std::vector<MathVector3d>& aSurface, const MathVector3d& aNormal, double aRadius, bool aFalloff, uint32_t aSeed)
        {
            mTree.reset(aSurface, aSeed);
            mNormal = aNormal;
            mRadius = aRadius;
            mFalloff = aFalloff;
            MathVector3d u = MathVector3d::cross(aNormal, std::fabs(aNormal.x) < 0.7 ? MathVector3d(1, 0, 0) : MathVector3d(0, 1, 0));
            u = u * (1.0 / u.getNorm());
            const MathVector3d v = MathVector3d::cross(aNormal, u);
            mFaces.clear();
            mFaces.push_back({ aNormal - u - v, aNormal + u - v, aNormal + u + v, aNormal - u + v });
            const MathVector3d corners[4] = { u * -1.0 - v, u - v, u + v, v - u };
            for (int i = 0; i < 4; i++)
            {
                const MathVector3d& a = corners[i];
                const MathVector3d& b = corners[(i + 1) % 4];
                mFaces.push_back({ a, b, b + aNormal, a + aNormal });
            }
        }

        /** @brief The planes of the occluders someHits from x, as 1 / t = u.d along d (see AmbientPoint).*/
        void setInverses(const MathVector3d& x, const std::vector<int>* someHits)
        {
            mInverses.clear();
            for (size_t i = 0; someHits != nullptr && i < someHits->size(); i++)
            {
                const int h = (*someHits)[i];
                const double distance = mTree.getOffset(h) - mTree.getNormal(h).dot(x);
                if (std::fabs(distance) > cEdgeOn * mTree.getScale())
                {
                    mInverses.push_back(mTree.getNormal(h) * (1.0 / distance));
                }
            }
        }

        /** @brief The occlusion of the directions aFragment, all crossing the occluders of mInverses: cut into the parts where
        each is the nearest.*/
        double getHitOcclusion(const std::vector<MathVector3d>& aFragment)
        {
            if (mInverses.size() == 1)
            {
                return getPlaneOcclusion(mInverses[0], aFragment);
            }
            double occlusion = 0.0;
            for (size_t i = 0; i < mInverses.size(); i++)
            {
                mHalfSpaces.clear();
                for (size_t j = 0; j < mInverses.size(); j++)
                {
                    if (j != i)
                    {
                        MathLineHalfSpace h;
                        h.gradient = mInverses[j] - mInverses[i];
                        mHalfSpaces.push_back(h);
                    }
                }
                if (MathLineForms::clip(aFragment, mHalfSpaces, mClipped))
                {
                    occlusion += getPlaneOcclusion(mInverses[i], mClipped);
                }
            }
            return occlusion;
        }

        /** @brief The occlusion of the directions aFragment ending on the plane w.p = 1 (p from the point).*/
        double getPlaneOcclusion(const MathVector3d& w, const std::vector<MathVector3d>& aFragment)
        {
            mHits.clear();
            double farthest = 0.0;
            for (const MathVector3d& d : aFragment)
            {
                // a direction along the plane (to the rounding) ends far away
                const double inverse = std::max(w.dot(d), 1e-9 * w.getNorm() * d.getNorm());
                mHits.push_back(d * (1.0 / inverse));
                farthest = std::max(farthest, mHits.back().getNorm());
            }
            const MathVector3d origin(0, 0, 0);
            if (!mFalloff)
            {
                return farthest <= mRadius ? MathLineForms::getFormFactor(origin, mNormal, mHits) : MathLineForms::getFormFactorInSphere(mNormal, w, mRadius, mHits);
            }
            // nothing within the nearest point, the whole fragment within the farthest one: the integral is between them
            const double nearest = VisibilityLazyOccluders::getDistance(mHits, origin);
            const double s0 = std::sqrt(nearest / mRadius);
            const double s1 = std::sqrt(farthest / mRadius);
            if (s0 >= 1.0)
            {
                return 0.0;
            }
            const double end = std::min(1.0, s1);
            double occlusion = s1 < 1.0 ? (1.0 - s1) * MathLineForms::getFormFactor(origin, mNormal, mHits) : 0.0;
            // Gauss and Legendre: few points for a fragment whose depths are close, as most are (the range weighs its error)
            struct Rule
            {
                int pairs;
                double nodes[4], weights[4];
            };
            static const Rule rules[3] = {
                { 1, { 0.5773502691896257 }, { 1.0 } },
                { 2, { 0.3399810435848563, 0.8611363115940526 }, { 0.6521451548625461, 0.3478548451374538 } },
                { 4, { 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363 }, { 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763 } } };
            const double middle = 0.5 * (s0 + end), half = 0.5 * (end - s0);
            const Rule& rule = rules[half < 0.025 ? 0 : (half < 0.1 ? 1 : 2)];
            for (int i = 0; i < rule.pairs; i++)
            {
                for (double sign : { -1.0, 1.0 })
                {
                    const double s = middle + sign * rule.nodes[i] * half;
                    occlusion += half * rule.weights[i] * MathLineForms::getFormFactorInSphere(mNormal, w, s * s * mRadius, mHits);
                }
            }
            return occlusion;
        }

        VisibilityLazyTree mTree;
        MathVector3d mNormal = MathVector3d(0, 0, 1);
        double mRadius = 0.0;
        bool mFalloff = false;
        std::vector<std::vector<MathVector3d>> mFaces;   /**< @brief The half cube, as directions*/

        /* the work of a point, kept from one to the next */
        std::vector<MathVector3d> mInverses, mClipped, mHits;
        std::vector<MathLineHalfSpace> mHalfSpaces;
    };
}
