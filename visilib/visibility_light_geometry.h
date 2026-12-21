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
#include "visibility_light_type.h"
#include "math_line_halfspace.h"
#include "helper_binary_stream.h"

namespace visilib
{
    /** @brief The light of a shadow query and the receiver it lights, in doubles: the source polygon (an area light),
    its center (a point light) or the axis of its rays (a directional light), and what a point of the receiver gets from
    it without occluders.

    A directional light is given by its center c alone: its rays run along -c / |c|, from the light toward the origin
    (getDirectionalAxis), and its polygon is the receiver projected along them onto the light plane, the plane through
    c across the rays (projectOnLightPlane): source and receiver have the same size, and every point of the receiver is
    lit by one ray, whatever the light polygon given.

    Shared by the split tree (VisibilitySplitTree), which tells which part of this light a point sees, and by the
    renderers that sample it.*/
    class VisibilityLightGeometry
    {
    public:
        /** @brief The light aSource of kind aKind over aReceiver; a directional light runs along anAxis, aSource on its
        light plane (see makeDirectional).*/
        void reset(VisibilityLightType aKind, const std::vector<MathVector3d>& aSource, const std::vector<MathVector3d>& aReceiver, const MathVector3d& anAxis)
        {
            mKind = aKind;
            mSource = aSource;
            mReceiver = aReceiver;
            mAxis = anAxis;
            mPoint = getCenter(mSource);
            mSourceNormal = getNormal(mSource);
            mReceiverNormal = getNormal(mReceiver);
        }

        /** @brief Write the light in binary (see read): its kind, source, receiver and axis.*/
        void write(std::ostream& aStream) const
        {
            HelperBinaryStream::write(aStream, uint8_t(mKind));
            HelperBinaryStream::write(aStream, mSource);
            HelperBinaryStream::write(aStream, mReceiver);
            HelperBinaryStream::write(aStream, mAxis);
        }

        /** @brief Read a light written by write; the rest is computed again, as reset does. False for a damaged stream.*/
        bool read(std::istream& aStream)
        {
            uint8_t kind = 0;
            std::vector<MathVector3d> source;
            std::vector<MathVector3d> receiver;
            MathVector3d axis;
            if (!HelperBinaryStream::read(aStream, kind) || (kind >= uint8_t(VisibilityLightType::COUNT) && kind != uint8_t(VisibilityLightType::NONE)) || !HelperBinaryStream::read(aStream, source)
                || !HelperBinaryStream::read(aStream, receiver) || !HelperBinaryStream::read(aStream, axis))
            {
                return false;
            }
            reset(VisibilityLightType(kind), source, receiver, axis);
            return true;
        }

        /** @brief Directional light: the direction of the rays of a light of center aCenter, -aCenter / |aCenter| (from
        the light toward the origin); zero for a light at the origin.*/
        static MathVector3d getDirectionalAxis(const MathVector3d& aCenter)
        {
            const double length = aCenter.getNorm();
            return length > 0.0 ? aCenter * (-1.0 / length) : MathVector3d(0, 0, 0);
        }

        /** @brief Directional light: the polygon aReceiver projected along aDirection onto the plane through aCenter
        across aDirection (the light plane), its vertices in the same order. Empty when aDirection is zero.*/
        static std::vector<MathVector3d> projectOnLightPlane(const std::vector<MathVector3d>& aReceiver, const MathVector3d& aCenter, const MathVector3d& aDirection)
        {
            std::vector<MathVector3d> projected;
            const double norm2 = aDirection.dot(aDirection);
            if (!(norm2 > 0.0))
            {
                return projected;
            }
            for (const MathVector3d& r : aReceiver)
            {
                projected.push_back(r + aDirection * ((aCenter - r).dot(aDirection) / norm2));
            }
            return projected;
        }

        /** @brief A directional light of center aCenter over aReceiver (see the class): its rays and its polygon derived.*/
        static VisibilityLightGeometry makeDirectional(const MathVector3d& aCenter, const std::vector<MathVector3d>& aReceiver)
        {
            VisibilityLightGeometry light;
            const MathVector3d axis = getDirectionalAxis(aCenter);
            light.reset(VisibilityLightType::DIRECTIONAL, projectOnLightPlane(aReceiver, aCenter, axis), aReceiver, axis);
            return light;
        }

        VisibilityLightType getKind() const { return mKind; }
        const std::vector<MathVector3d>& getSource() const { return mSource; }
        const std::vector<MathVector3d>& getReceiver() const { return mReceiver; }
        const MathVector3d& getSourceNormal() const { return mSourceNormal; }
        const MathVector3d& getReceiverNormal() const { return mReceiverNormal; }
        const MathVector3d& getPoint() const { return mPoint; }
        const MathVector3d& getAxis() const { return mAxis; }

        /** @brief What the point x of normal n receives without occluders: the form factor of the source (area light; the
        integral of cos / r^2 along a source of two vertices, a segment light), cos / r^2 (point light), the cosine inside the beam (directional light).*/
        double getUnoccluded(const MathVector3d& x, const MathVector3d& n) const
        {
            switch (mKind)
            {
            case VisibilityLightType::AREA:
                return MathLineForms::getIrradiance(x, n, mSource);
            case VisibilityLightType::POINT:
            {
                const MathVector3d d = mPoint - x;
                const double r = d.getNorm();
                return r > 0.0 ? std::fabs(n.dot(d)) / (r * r * r) : 0.0;
            }
            case VisibilityLightType::DIRECTIONAL:
            {
                const double length = mAxis.getNorm();
                return length > 0.0 && isInBeam(x) ? std::fabs(n.dot(mAxis)) / length : 0.0;
            }
            default:
                return 0.0;
            }
        }

        /** @brief Whether the point x lies in the receiver (in its plane, within aTolerance).*/
        bool isOnReceiver(const MathVector3d& x, double aTolerance = 1e-6) const
        {
            if (mReceiver.size() < 3 || std::fabs(mReceiverNormal.dot(x - mReceiver[0])) > aTolerance)
            {
                return false;
            }
            return isInPolygon(mReceiver, mReceiverNormal, x, aTolerance);
        }

        /** @brief Directional light: whether x lies past the light plane, along the rays. The light polygon is the
        receiver projected (see the class): the beam is the whole half space, every point of it having its ray.*/
        bool isInBeam(const MathVector3d& x) const
        {
            if (mSource.empty())
            {
                return false;
            }
            return (x - mSource[0]).dot(mAxis) > 0.0;
        }

        /** @brief Directional light: the ray from x back to the light plane (x + the result is on it), zero when the light
        has no plane.*/
        MathVector3d getRayToLightPlane(const MathVector3d& x) const
        {
            const double norm2 = mAxis.dot(mAxis);
            if (mSource.empty() || !(norm2 > 0.0))
            {
                return MathVector3d(0, 0, 0);
            }
            return mAxis * ((mSource[0] - x).dot(mAxis) / norm2);
        }

        static MathVector3d getCenter(const std::vector<MathVector3d>& aPolygon)
        {
            MathVector3d c(0, 0, 0);
            for (const MathVector3d& v : aPolygon)
            {
                c += v;
            }
            return aPolygon.empty() ? c : c * (1.0 / double(aPolygon.size()));
        }

        static MathVector3d getNormal(const std::vector<MathVector3d>& aPolygon)
        {
            MathVector3d n(0, 0, 0);
            for (size_t i = 1; i + 1 < aPolygon.size(); i++)
            {
                n += MathVector3d::cross(aPolygon[i] - aPolygon[0], aPolygon[i + 1] - aPolygon[0]);
            }
            const double length = n.getNorm();
            return length > 0.0 ? n * (1.0 / length) : n;
        }

    private:
        static bool isInPolygon(const std::vector<MathVector3d>& aPolygon, const MathVector3d& aNormal, const MathVector3d& x, double aTolerance)
        {
            int side = 0;
            for (size_t i = 0; i < aPolygon.size(); i++)
            {
                const double e = MathVector3d::cross(aPolygon[(i + 1) % aPolygon.size()] - aPolygon[i], x - aPolygon[i]).dot(aNormal);
                const int s = e > aTolerance ? 1 : (e < -aTolerance ? -1 : 0);
                if (s != 0)
                {
                    if (side != 0 && s != side)
                    {
                        return false;
                    }
                    side = s;
                }
            }
            return true;
        }

        VisibilityLightType mKind = VisibilityLightType::NONE;
        std::vector<MathVector3d> mSource;
        std::vector<MathVector3d> mReceiver;
        MathVector3d mSourceNormal = MathVector3d(0, 0, 0);
        MathVector3d mReceiverNormal = MathVector3d(0, 0, 0);
        MathVector3d mPoint = MathVector3d(0, 0, 0);   /**< @brief The point light*/
        MathVector3d mAxis = MathVector3d(0, 0, 0);    /**< @brief The rays of the directional light*/
    };
}
