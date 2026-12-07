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

#include "math_vector_3.h"
#include "geometry_convex_polygon.h"

namespace visilib
{
    /** @brief The measure of a set of lines from the source to the receiver, and the share of it a query leaves visible.

    The volume of a set of lines is their measure invariant by the rigid motions, dG = cos t0 cos t1 / r^2 dA0 dA1 for
    the lines through two polygons: the kernel of the form factor. The measure of every line through both polygons is
    the form factor without occlusion, that of the visible ones the form factor with it, and their ratio is the share of
    the light the receiver sees (the ratio Monte Carlo estimates, its sampler drawing the lines with that measure).

    A cell is a set of lines bounded by hyperplanes (D, L), each with a side: the line from x0 (on the source) to x1 (on
    the receiver), (x1 - x0, x0 x x1) in every family, lies inside when sign ((x1 - x0).L + (x0 x x1).D) < 0. With one of
    the two points fixed at q, that form is affine in the other one: the lines of the cell through q are the other
    polygon clipped by one half plane per facet, a convex polygon C(q), whose form factor from q is exact (the contour
    formula of Lambert). The measure of the cell is the sum of these over a fixed quadrature of the polygon q runs on.
    The quadrature is the same for every cell: at each of its points the slices of the cells partition the other polygon,
    so that the measure of all the lines less that of the cells taken away is exact point by point, and the only error
    is the quadrature of a continuous function.

    A point light has its lines parametrised by the receiver point alone: the measure of a cell is the solid angle of
    the clipped receiver seen from the light, exact. A directional light has the area of the clipped receiver. A segment
    light has no measure here (isValid is false).*/
    class VisibilityLineMeasure
    {
    public:
        enum Kind
        {
            NONE,         /**< @brief No measure: a segment light, or a receiver that is no polygon*/
            AREA,         /**< @brief Two polygons: the form factor, a quadrature on one of them*/
            POINT,        /**< @brief A point light: the solid angle of the receiver*/
            DIRECTIONAL   /**< @brief A directional light: the area of the receiver*/
        };

        /** @brief A facet of a cell: the hyperplane (direction, location) and the side of the cell (1 where the form is
        negative, -1 where it is positive), as PluckerPolytope::CellFacet gives them.*/
        struct Facet
        {
            MathVector3d direction;
            MathVector3d location;
            double sign;
        };

        /** @brief Prepare the measure of the lines from aSource to aReceiver. aKind says how the lines are drawn; for a
        point light the point is the center of aSource, for a directional one the rays run along anAxis. With AREA,
        aSamples points (about) of a quadrature are laid on the polygon of the smaller area.*/
        void init(Kind aKind, const GeometryConvexPolygon& aSource, const GeometryConvexPolygon& aReceiver, const MathVector3d& anAxis, size_t aSamples)
        {
            mKind = aKind;
            mSamples.clear();
            mTotal = 0.0;
            mHidden = 0.0;
            mUndecided = 0.0;
            mPolygons[0] = toVector(aSource);
            mPolygons[1] = toVector(aReceiver);
            mNormals[0] = aSource.getPlane().mNormal;
            mNormals[1] = aReceiver.getPlane().mNormal;
            if (mPolygons[1].size() < 3)
            {
                mKind = NONE;
            }
            if (mKind == AREA && mPolygons[0].size() < 3)
            {
                mKind = NONE; // a segment light, or a point one given as such
            }
            switch (mKind)
            {
            case AREA:
            {
                // the quadrature on the smaller polygon, the exact integral on the other one
                mQuadrature = getArea(mPolygons[0]) <= getArea(mPolygons[1]) ? 0 : 1;
                layQuadrature(mPolygons[mQuadrature], aSamples);
                break;
            }
            case POINT:
                mPoint = MathVector3d(0, 0, 0);
                for (const MathVector3d& v : mPolygons[0])
                {
                    mPoint += v;
                }
                mPoint *= 1.0 / double(mPolygons[0].size());
                break;
            case DIRECTIONAL:
                mAxis = anAxis;
                break;
            default:
                break;
            }
            if (mKind != NONE)
            {
                mTotal = measure(std::vector<Facet>());
            }
        }

        bool isValid() const
        {
            return mKind != NONE && mTotal > 0.0;
        }

        /** @brief The measure of the lines of a cell, from the facets that bound it (every line through both polygons
        with none).

        A facet of sign 0 is a hyperplane the whole cell lies in. When the hyperplane holds every measured line (the
        plane of an occluder edge parallel to a directional light holds all its rays) it bounds nothing and is passed
        over; otherwise the cell is flat in the measured lines, and has no measure.*/
        double measure(const std::vector<Facet>& someFacets) const
        {
            switch (mKind)
            {
            case AREA:
            {
                // the polygon the lines through a quadrature point are clipped on
                const size_t other = 1 - mQuadrature;
                double sum = 0.0;
                std::vector<MathVector3d> slice;
                std::vector<HalfSpace> halfSpaces(someFacets.size());
                for (const Sample& sample : mSamples)
                {
                    halfSpaces.clear();
                    bool flat = false;
                    for (const Facet& facet : someFacets)
                    {
                        const Facet signed_ = withSign(facet);
                        const HalfSpace h = mQuadrature == 1 ? throughReceiverPoint(signed_, sample.point) : throughSourcePoint(signed_, sample.point);
                        flat |= !addHalfSpace(facet.sign, h, mPolygons[other], halfSpaces);
                    }
                    if (flat || !clip(mPolygons[other], halfSpaces, slice))
                    {
                        continue;
                    }
                    sum += sample.weight * getFormFactor(sample.point, mNormals[mQuadrature], slice);
                }
                return sum;
            }
            case POINT:
            {
                std::vector<HalfSpace> halfSpaces;
                for (const Facet& facet : someFacets)
                {
                    if (!addHalfSpace(facet.sign, throughSourcePoint(withSign(facet), mPoint), mPolygons[1], halfSpaces))
                    {
                        return 0.0;
                    }
                }
                std::vector<MathVector3d> slice;
                return clip(mPolygons[1], halfSpaces, slice) ? getSolidAngle(mPoint, slice) : 0.0;
            }
            case DIRECTIONAL:
            {
                // the line along the axis through x1: (axis, x1 x axis), whose form is axis.L + x1.(axis x D)
                std::vector<HalfSpace> halfSpaces;
                for (const Facet& facet : someFacets)
                {
                    const double sign = facet.sign != 0.0 ? facet.sign : 1.0;
                    HalfSpace h;
                    h.constant = sign * mAxis.dot(facet.location);
                    h.gradient = MathVector3d::cross(mAxis, facet.direction) * sign;
                    if (!addHalfSpace(facet.sign, h, mPolygons[1], halfSpaces))
                    {
                        return 0.0;
                    }
                }
                std::vector<MathVector3d> slice;
                return clip(mPolygons[1], halfSpaces, slice) ? getArea(slice) : 0.0;
            }
            default:
                return 0.0;
            }
        }

        /** @brief A cell found hidden: its lines leave the visible ones.*/
        void subtractHidden(double aMeasure) { mHidden += aMeasure; }

        /** @brief A cell left undecided: its lines leave the visible ones, and are counted apart.*/
        void subtractUndecided(double aMeasure) { mUndecided += aMeasure; }

        /** @brief The share of the lines still taken for visible, in percent: all of them less the cells taken away.*/
        double getVisiblePercentage() const
        {
            return isValid() ? std::max(0.0, 100.0 * (mTotal - mHidden - mUndecided) / mTotal) : -1.0;
        }

        /** @brief The share of the lines of the undecided cells, in percent.*/
        double getUndecidedPercentage() const
        {
            return isValid() ? 100.0 * mUndecided / mTotal : -1.0;
        }

        double getTotal() const { return mTotal; }

        /** @brief Start from the measure of the initial cell rather than from that of the polygons (see init).*/
        void setTotal(double aTotal) { mTotal = aTotal; }
        size_t getSampleCount() const { return mSamples.size(); }

        /** @brief The form factor from a point q of normal n to a polygon: the share of the cosine weighted hemisphere
        of q it covers (Lambert's contour formula).*/
        static double getFormFactor(const MathVector3d& q, const MathVector3d& n, const std::vector<MathVector3d>& aPolygon)
        {
            double sum = 0.0;
            for (size_t i = 0; i < aPolygon.size(); i++)
            {
                const MathVector3d a = aPolygon[i] - q;
                const MathVector3d b = aPolygon[(i + 1) % aPolygon.size()] - q;
                const MathVector3d c = MathVector3d::cross(a, b);
                const double length = c.getNorm();
                if (!(length > 0.0))
                {
                    continue;
                }
                const double angle = std::atan2(length, a.dot(b));
                sum += angle * n.dot(c) / length;
            }
            return std::fabs(sum) / (2.0 * M_PI);
        }

        /** @brief The solid angle of a polygon seen from a point (Van Oosterom and Strackee, over a fan of triangles).*/
        static double getSolidAngle(const MathVector3d& o, const std::vector<MathVector3d>& aPolygon)
        {
            double sum = 0.0;
            for (size_t i = 1; i + 1 < aPolygon.size(); i++)
            {
                const MathVector3d a = aPolygon[0] - o;
                const MathVector3d b = aPolygon[i] - o;
                const MathVector3d c = aPolygon[i + 1] - o;
                const double la = a.getNorm(), lb = b.getNorm(), lc = c.getNorm();
                const double numerator = a.dot(MathVector3d::cross(b, c));
                const double denominator = la * lb * lc + a.dot(b) * lc + a.dot(c) * lb + b.dot(c) * la;
                sum += 2.0 * std::atan2(numerator, denominator);
            }
            return std::fabs(sum);
        }

        /** @brief The area of a planar polygon.*/
        static double getArea(const std::vector<MathVector3d>& aPolygon)
        {
            MathVector3d sum(0, 0, 0);
            for (size_t i = 0; i < aPolygon.size(); i++)
            {
                sum += MathVector3d::cross(aPolygon[i], aPolygon[(i + 1) % aPolygon.size()]);
            }
            return 0.5 * sum.getNorm();
        }

    private:
        /* The points x where constant + gradient.x <= 0 */
        struct HalfSpace
        {
            double constant = 0.0;
            MathVector3d gradient = MathVector3d(0, 0, 0);
        };

        struct Sample
        {
            MathVector3d point;
            double weight;
        };

        /* A facet of sign 0 read with the sign 1: its form, without a side.*/
        static Facet withSign(const Facet& aFacet)
        {
            Facet facet = aFacet;
            if (facet.sign == 0.0)
            {
                facet.sign = 1.0;
            }
            return facet;
        }

        /* Add the half space of a facet of sign aSign to someHalfSpaces, aHalfSpace being its form on the polygon (see
        withSign). A facet of sign 0 adds none: false when its form does not vanish on the whole polygon, where the
        cell is flat; true when it does, a hyperplane holding every measured line.*/
        static bool addHalfSpace(double aSign, const HalfSpace& aHalfSpace, const std::vector<MathVector3d>& aPolygon, std::vector<HalfSpace>& someHalfSpaces)
        {
            if (aSign != 0.0)
            {
                someHalfSpaces.push_back(aHalfSpace);
                return true;
            }
            // the facets are of unit norm, and the polygons of the size of the scene
            const double cVanishing = 1e-9;
            for (const MathVector3d& v : aPolygon)
            {
                if (std::fabs(aHalfSpace.constant + aHalfSpace.gradient.dot(v)) > cVanishing)
                {
                    return false;
                }
            }
            return true;
        }

        /* The facet for the lines from the source point p to x1: (x1 - p).L + (p x x1).D = -p.L + x1.(L + D x p).*/
        static HalfSpace throughSourcePoint(const Facet& aFacet, const MathVector3d& p)
        {
            HalfSpace h;
            h.constant = -aFacet.sign * p.dot(aFacet.location);
            h.gradient = (aFacet.location + MathVector3d::cross(aFacet.direction, p)) * aFacet.sign;
            return h;
        }

        /* The facet for the lines from x0 to the receiver point q: (q - x0).L + (x0 x q).D = q.L + x0.(q x D - L).*/
        static HalfSpace throughReceiverPoint(const Facet& aFacet, const MathVector3d& q)
        {
            HalfSpace h;
            h.constant = aFacet.sign * q.dot(aFacet.location);
            h.gradient = (MathVector3d::cross(q, aFacet.direction) - aFacet.location) * aFacet.sign;
            return h;
        }

        /* Clip a convex polygon by half spaces (Sutherland and Hodgman): false when nothing is left.*/
        static bool clip(const std::vector<MathVector3d>& aPolygon, const std::vector<HalfSpace>& someHalfSpaces, std::vector<MathVector3d>& aResult)
        {
            aResult = aPolygon;
            std::vector<MathVector3d> next;
            for (const HalfSpace& h : someHalfSpaces)
            {
                next.clear();
                const size_t count = aResult.size();
                for (size_t i = 0; i < count; i++)
                {
                    const MathVector3d& a = aResult[i];
                    const MathVector3d& b = aResult[(i + 1) % count];
                    const double fa = h.constant + h.gradient.dot(a);
                    const double fb = h.constant + h.gradient.dot(b);
                    if (fa <= 0.0)
                    {
                        next.push_back(a);
                    }
                    if ((fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0))
                    {
                        next.push_back(a + (b - a) * (fa / (fa - fb)));
                    }
                }
                aResult.swap(next);
                if (aResult.size() < 3)
                {
                    return false;
                }
            }
            return true;
        }

        /* A quadrature of a convex polygon: each triangle of its fan cut in k^2 equal triangles, a point at the center of
        each one weighted by its area.*/
        void layQuadrature(const std::vector<MathVector3d>& aPolygon, size_t aSamples)
        {
            const size_t triangles = aPolygon.size() - 2;
            const size_t k = std::max<size_t>(1, size_t(std::lround(std::sqrt(double(std::max<size_t>(aSamples, 1)) / double(triangles)))));
            for (size_t t = 1; t + 1 < aPolygon.size(); t++)
            {
                const MathVector3d& a = aPolygon[0];
                const MathVector3d u = (aPolygon[t] - a) * (1.0 / double(k));
                const MathVector3d v = (aPolygon[t + 1] - a) * (1.0 / double(k));
                const double weight = getArea({ a, aPolygon[t], aPolygon[t + 1] }) / double(k * k);
                for (size_t i = 0; i < k; i++)
                {
                    for (size_t j = 0; i + j < k; j++)
                    {
                        const MathVector3d p = a + u * double(i) + v * double(j);
                        mSamples.push_back({ p + (u + v) * (1.0 / 3.0), weight });
                        if (i + j + 1 < k)
                        {
                            mSamples.push_back({ p + (u + v) * (2.0 / 3.0), weight });
                        }
                    }
                }
            }
        }

        static std::vector<MathVector3d> toVector(const GeometryConvexPolygon& aPolygon)
        {
            std::vector<MathVector3d> result;
            for (size_t i = 0; i < aPolygon.getVertexCount(); i++)
            {
                result.push_back(aPolygon.getVertex(i));
            }
            return result;
        }

        Kind mKind = NONE;
        std::vector<MathVector3d> mPolygons[2];   /**< @brief The source and the receiver*/
        MathVector3d mNormals[2];                 /**< @brief Their normals*/
        size_t mQuadrature = 0;                   /**< @brief The polygon the quadrature lies on (AREA)*/
        std::vector<Sample> mSamples;             /**< @brief The quadrature (AREA)*/
        MathVector3d mPoint = MathVector3d(0, 0, 0);  /**< @brief The point light*/
        MathVector3d mAxis = MathVector3d(0, 0, 0);   /**< @brief The rays of the directional light*/
        double mTotal = 0.0;                      /**< @brief The measure of every line through both polygons*/
        double mHidden = 0.0;                     /**< @brief The measure of the cells found hidden*/
        double mUndecided = 0.0;                  /**< @brief The measure of the cells left undecided*/
    };
}
