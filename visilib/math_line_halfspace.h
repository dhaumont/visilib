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

#include <cmath>
#include <vector>

#include "math_vector_3.h"

namespace visilib
{
    /** @brief The points x of a plane where constant + gradient.x <= 0.*/
    struct MathLineHalfSpace
    {
        double constant = 0.0;
        MathVector3d gradient = MathVector3d(0, 0, 0);

        double evaluate(const MathVector3d& x) const
        {
            return constant + gradient.dot(x);
        }
    };

    /** @brief A hyperplane of the lines (D, L), read on the lines through a fixed point, and the polygons they cut.

    The line from x0 to x1 is (x1 - x0, x0 x x1), and its Klein form with the hyperplane (D, L) is
    (x1 - x0).L + (x0 x x1).D. With one of the two points fixed, the form is affine in the other one: the lines of a side
    of the hyperplane through a fixed point cross a polygon in a convex part of it, cut by a half plane. This is what the
    visibility measure (VisibilityLineMeasure) integrates, and what the split tree (VisibilitySplitTree) pushes the light
    through.*/
    class MathLineForms
    {
    public:
        /** @brief The form sign ((x1 - p).L + (p x x1).D) of the lines from the point p to x1, affine in x1:
        -p.L + x1.(L + D x p).*/
        static MathLineHalfSpace throughSourcePoint(const MathVector3d& aDirection, const MathVector3d& aLocation, double aSign, const MathVector3d& p)
        {
            MathLineHalfSpace h;
            h.constant = -aSign * p.dot(aLocation);
            h.gradient = (aLocation + MathVector3d::cross(aDirection, p)) * aSign;
            return h;
        }

        /** @brief The form sign ((q - x0).L + (x0 x q).D) of the lines from x0 to the point q, affine in x0:
        q.L + x0.(q x D - L).*/
        static MathLineHalfSpace throughReceiverPoint(const MathVector3d& aDirection, const MathVector3d& aLocation, double aSign, const MathVector3d& q)
        {
            MathLineHalfSpace h;
            h.constant = aSign * q.dot(aLocation);
            h.gradient = (MathVector3d::cross(q, aDirection) - aLocation) * aSign;
            return h;
        }

        /** @brief The form sign (a.L + (x a).D) of the lines along the direction a through x, affine in x:
        a.L + x.(a x D).*/
        static MathLineHalfSpace alongDirection(const MathVector3d& aDirection, const MathVector3d& aLocation, double aSign, const MathVector3d& anAxis)
        {
            MathLineHalfSpace h;
            h.constant = aSign * anAxis.dot(aLocation);
            h.gradient = MathVector3d::cross(anAxis, aDirection) * aSign;
            return h;
        }

        /** @brief Clip a convex polygon by half spaces (Sutherland and Hodgman): false when nothing is left.*/
        static bool clip(const std::vector<MathVector3d>& aPolygon, const std::vector<MathLineHalfSpace>& someHalfSpaces, std::vector<MathVector3d>& aResult)
        {
            aResult = aPolygon;
            std::vector<MathVector3d> next;
            for (const MathLineHalfSpace& h : someHalfSpaces)
            {
                next.clear();
                const size_t count = aResult.size();
                for (size_t i = 0; i < count; i++)
                {
                    const MathVector3d& a = aResult[i];
                    const MathVector3d& b = aResult[(i + 1) % count];
                    const double fa = h.evaluate(a);
                    const double fb = h.evaluate(b);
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

        /** @brief Cut a convex polygon by the line where the half space vanishes: its part where the form is negative,
        and that where it is positive (either may be empty, fewer than three vertices). A segment (two vertices) is cut
        into two segments.*/
        static void split(const std::vector<MathVector3d>& aPolygon, const MathLineHalfSpace& h, std::vector<MathVector3d>& aNegative, std::vector<MathVector3d>& aPositive)
        {
            aNegative.clear();
            aPositive.clear();
            const size_t count = aPolygon.size();
            if (count == 2)
            {
                const double fa = h.evaluate(aPolygon[0]);
                const double fb = h.evaluate(aPolygon[1]);
                if ((fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0))
                {
                    const MathVector3d x = aPolygon[0] + (aPolygon[1] - aPolygon[0]) * (fa / (fa - fb));
                    std::vector<MathVector3d>& first = fa < 0.0 ? aNegative : aPositive;
                    std::vector<MathVector3d>& second = fa < 0.0 ? aPositive : aNegative;
                    first = { aPolygon[0], x };
                    second = { x, aPolygon[1] };
                }
                else
                {
                    (fa <= 0.0 && fb <= 0.0 ? aNegative : aPositive) = aPolygon;
                }
                return;
            }
            for (size_t i = 0; i < count; i++)
            {
                const MathVector3d& a = aPolygon[i];
                const MathVector3d& b = aPolygon[(i + 1) % count];
                const double fa = h.evaluate(a);
                const double fb = h.evaluate(b);
                if (fa <= 0.0)
                {
                    aNegative.push_back(a);
                }
                if (fa >= 0.0)
                {
                    aPositive.push_back(a);
                }
                if ((fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0))
                {
                    const MathVector3d x = a + (b - a) * (fa / (fa - fb));
                    aNegative.push_back(x);
                    aPositive.push_back(x);
                }
            }
            if (aNegative.size() < 3)
            {
                aNegative.clear();
            }
            if (aPositive.size() < 3)
            {
                aPositive.clear();
            }
        }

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

        /** @brief The form factor from the origin, of normal n, to the part of a convex polygon within the distance aRadius:
        the polygon lies in the plane w.p = 1. Its boundary is made of pieces of its edges, whose terms are Lambert's, and
        of arcs of the circle where the sphere cuts the plane: with c the center of the circle, m its unit axis and v the
        vectors from c, the integral of p x dp along an arc is c x (v1 - v0) + |v|^2 angle m, over the squared radius.*/
        static double getFormFactorInSphere(const MathVector3d& n, const MathVector3d& w, double aRadius, const std::vector<MathVector3d>& aPolygon)
        {
            const double squared = w.dot(w);
            const double rho2 = squared > 0.0 ? aRadius * aRadius - 1.0 / squared : 0.0;
            if (!(rho2 > 0.0))
            {
                return 0.0;   // the plane is beyond the sphere
            }
            const MathVector3d c = w * (1.0 / squared);
            const MathVector3d m = w * (1.0 / std::sqrt(squared));
            const double rho = std::sqrt(rho2);
            const double inverse = 1.0 / (aRadius * aRadius);
            double sum = 0.0;
            // the arc facing the piece from c + va to c + vb, out of the circle
            auto addArc = [&](const MathVector3d& va, const MathVector3d& vb)
            {
                const double la = va.getNorm(), lb = vb.getNorm();
                if (!(la > 0.0) || !(lb > 0.0))
                {
                    return;
                }
                const double angle = std::atan2(m.dot(MathVector3d::cross(va, vb)), va.dot(vb));
                sum += inverse * (n.dot(MathVector3d::cross(c, vb * (rho / lb) - va * (rho / la))) + rho2 * angle * n.dot(m));
            };
            for (size_t i = 0; i < aPolygon.size(); i++)
            {
                const MathVector3d va = aPolygon[i] - c;
                const MathVector3d vb = aPolygon[(i + 1) % aPolygon.size()] - c;
                const MathVector3d e = vb - va;
                // the part [s0, s1] of the edge in the circle
                const double ee = e.dot(e);
                if (!(ee > 0.0))
                {
                    continue;
                }
                const double half = va.dot(e) / ee;
                const double discriminant = half * half - (va.dot(va) - rho2) / ee;
                double s0 = 1.0, s1 = 0.0;
                if (discriminant > 0.0)
                {
                    const double root = std::sqrt(discriminant);
                    s0 = std::max(0.0, -half - root);
                    s1 = std::min(1.0, -half + root);
                }
                if (!(s0 < s1))
                {
                    addArc(va, vb);
                    continue;
                }
                const MathVector3d v0 = va + e * s0, v1 = va + e * s1;
                if (s0 > 0.0)
                {
                    addArc(va, v0);
                }
                const MathVector3d a = c + v0, b = c + v1;
                const MathVector3d x = MathVector3d::cross(a, b);
                const double length = x.getNorm();
                if (length > 0.0)
                {
                    sum += std::atan2(length, a.dot(b)) * n.dot(x) / length;
                }
                if (s1 < 1.0)
                {
                    addArc(v1, vb);
                }
            }
            return std::fabs(sum) / (2.0 * M_PI);
        }

        /** @brief What a point q of normal n receives from the segment light from a to b: the integral of cos / r^2 along
        it, a point light (see VisibilityLightGeometry::getUnoccluded) spread over the segment. With p the foot of q's
        perpendicular to the line, u its direction and s the abscissa from p, the integral of n.(p + s u) / |p + s u|^3.*/
        static double getSegmentIrradiance(const MathVector3d& q, const MathVector3d& n, const MathVector3d& a, const MathVector3d& b)
        {
            const double length = (b - a).getNorm();
            if (!(length > 0.0))
            {
                return 0.0;
            }
            const MathVector3d u = (b - a) * (1.0 / length);
            const double sa = (a - q).dot(u);
            const double sb = sa + length;
            const MathVector3d p = (a - q) - u * sa;
            const double h2 = p.dot(p);
            const double ra = std::sqrt(h2 + sa * sa);
            const double rb = std::sqrt(h2 + sb * sb);
            if (!(ra > 0.0) || !(rb > 0.0))
            {
                return 0.0;
            }
            double sum = n.dot(u) * (1.0 / ra - 1.0 / rb);
            // q on the line of the segment: p vanishes, and its term with it
            if (h2 > 1e-24 * std::max(ra * ra, rb * rb))
            {
                sum += n.dot(p) * (sb / rb - sa / ra) / h2;
            }
            return std::fabs(sum);
        }

        /** @brief What a point q of normal n receives from a light, or a fragment of one: the form factor of a polygon,
        the irradiance of a segment (two vertices).*/
        static double getIrradiance(const MathVector3d& q, const MathVector3d& n, const std::vector<MathVector3d>& aLight)
        {
            return aLight.size() == 2 ? getSegmentIrradiance(q, n, aLight[0], aLight[1]) : getFormFactor(q, n, aLight);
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
    };
}
