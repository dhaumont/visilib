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

#include "visilib_core.h"
#include "math_arithmetic.h"
#include "math_vector_3.h"
#include "math_plucker_traits.h"

namespace visilib
{

    /** @brief Represents a line going through a fixed point, in Plucker space.

    The class models a set of concurrent lines at large, the rays of a spot
    light: an instance is one of these rays, built from the point of the light
    and one of its own points, while the direction is free to turn around that
    point. The stored pair (d, b) is held to the equation d . b = 0, which is
    the Plucker quadric restricted to the family, and it holds it by
    construction: the projection of the moment orthogonal to the direction,
    applied by each operation that could break it, is the quadric correction of
    the generic space reduced to what the family needs. Every value of the
    class is therefore a real line, and nothing can be imaginary here.

    The rays of the family are the lines through the light, and they sit in the
    quadric by a wider right than the parallel family does: a ray through O is
    the pair (d, O x d), and the map from the direction to that pair is linear,
    so the pencil of the light is a plane of the six dimensional space drawn
    whole within the quadric. Sums and scalings of rays are rays exactly, the
    way of the moment following the one of the direction by bilinearity of the
    cross product, and it is only the commerce of a ray with a line that is not
    one that leaves the quadric, which the projection then repairs.

    A silhouette edge is carried by the same class, the edge being a line with
    a direction of its own and a moment that is its true one: the Klein form
    taken between the edge and a ray of the pencil is the incidence of the
    two, the very linear half space test the ray is subject to, and the
    polyhedra and their predicates need no other operation on the class.

    @param S: the coordinates representation (float, double, exact)
    */
    template<class S>
    class MathPluckerPerspective6
    {
    public:

        MathPluckerPerspective6()
        {
        }

        /**@brief Construct the ray going through the light and a 3D point

        The two arguments are points: the origin of the family and a point of
        the ray, which makes the constructor of the pencil the same reading of
        two points as the general space. The moment p x d with d = p - o is
        o x d as well, so the ray carries its own origin: p x (p - o) = o x
        (p - o) for the cross product of a point with itself, and every value
        built that way is a line through o whatever the point.*/
        MathPluckerPerspective6(const MathVector3_<S>& aOrigin, const MathVector3_<S>& aPoint)
            :mDirection(aPoint - aOrigin),
            mLocation(MathVector3_<S>::cross(aOrigin, mDirection))
        {
            V_ASSERT(MathArithmetic<S>::isFinite(getDirection()));
            V_ASSERT(MathArithmetic<S>::isFinite(getLocation()));
        }

        /**@brief Construct a ray of the family from another one*/
        MathPluckerPerspective6(const MathPluckerPerspective6<S>& v)
        {
            mDirection = v.mDirection;
            mLocation = v.mLocation;

            V_ASSERT(MathArithmetic<S>::isFinite(getDirection()));
            V_ASSERT(MathArithmetic<S>::isFinite(getLocation()));
        }

        /** @brief Carry a 3D edge, given by its two endpoints, as a plane of the family arithmetic

        The result holds the direction and the moment of the edge itself, the
        line going through its two endpoints being the edge: an edge of a
        receiver seen from the light does not pass through the light, and the
        carrier is no ray of the pencil but the true line of the edge, which
        the constructor of two points gives as it is. Taken against a ray with
        the Klein form, it gives the incidence of the ray with the edge, which
        is the half space a silhouette imposes on the rays.*/
        static MathPluckerPerspective6<S> throughEdge(const MathVector3_<S>& aBegin, const MathVector3_<S>& anEnd)
        {
            return MathPluckerPerspective6<S>(aBegin, anEnd);
        }

        /** @brief The line of the two parts given as they are: a direction and a moment (no ray is walked through).*/
        static MathPluckerPerspective6<S> fromParts(const MathVector3_<S>& aDirection, const MathVector3_<S>& aMoment)
        {
            return MathPluckerPerspective6<S>(aDirection, aMoment, RawPair());
        }

        /**@brief Add another line of the family in Plucker space

        The directions add up and the sum of two moments of rays through the
        origin is the moment of the summed ray, the pencil being a plane of the
        six dimensional space: the projection that follows keeps the result a
        line when an operand came from outside the pencil, and does nothing to
        a sum of rays, which is one already.*/
        MathPluckerPerspective6<S>& operator -= (const MathPluckerPerspective6<S>& v)
        {
            mDirection -= v.mDirection;
            mLocation -= v.mLocation;
            projectMoment();

            return *this;
        }

        /**@brief Add another line of the family in Plucker space*/
        MathPluckerPerspective6<S>& operator += (const MathPluckerPerspective6<S>& v)
        {
            mDirection += v.mDirection;
            mLocation += v.mLocation;
            projectMoment();

            return *this;
        }

        /**@brief Multiply all the coordinates by a provided number in Plucker space

        The line is unchanged, both parts scaling together: it is how a value
        of the family is renormalized without moving the ray.*/
        MathPluckerPerspective6<S>& operator *= (S aNumber)
        {
            mLocation *= aNumber;
            mDirection *= aNumber;

            return *this;
        }

        /**@brief Return the addition of two lines of the family in Plucker space*/
        MathPluckerPerspective6<S>  operator +(const MathPluckerPerspective6<S>& v) const
        {
            MathPluckerPerspective6<S>  result(*this);
            result += v;

            return result;
        }

        /**@brief Return the subtraction of two lines of the family in Plucker space*/
        MathPluckerPerspective6<S>  operator -(const MathPluckerPerspective6<S>& v) const
        {
            MathPluckerPerspective6<S>  result(*this);
            result -= v;

            return result;
        }

        /**@brief Return a line with its coordinates divided by the given number in Plucker space*/
        MathPluckerPerspective6<S>  operator / (S aNumber) const
        {
            MathPluckerPerspective6<S>  result(*this);
            result.mLocation /= aNumber;
            result.mDirection /= aNumber;

            return result;
        }

        /**@brief Return a line with its coordinates multiplied by the given number in Plucker space*/
        MathPluckerPerspective6<S>  operator * (S aNumber) const
        {
            MathPluckerPerspective6<S>  result(*this);
            result.mLocation *= aNumber;
            result.mDirection *= aNumber;

            return result;
        }

        /**@brief Return the directional part of the Plucker point

        It is the direction the ray runs along: on the screen of the family,
        which is the plane of directions seen from the light, it is the
        homogeneous coordinate of the screen point itself.*/
        const MathVector3_<S>& getDirection()const
        {
            return mDirection;
        }


        /**@brief Return the location part of the Plucker point

        It is the moment of the line, the cross product of the light with the
        direction for a ray of the pencil, and the true moment of the edge for
        a carrier.*/
        const MathVector3_<S>& getLocation()const
        {
            return mLocation;
        }

        /** @brief Compute the Plucker dot product of the line with another line of the space

        The sign of the result provides the relative orientation of the two
        lines (0: intersect, <0: skew ccw, >0: skew cw). Against an edge
        carried by throughEdge, it is the incidence of the ray with the edge,
        which is what decides on which side of a silhouette plane a line of
        the cell lies. Two rays of the pencil meet at the light and pair to
        nought: the pencil lies within the quadric.
        */
        S dot(const MathPluckerPerspective6<S>& p2) const
        {
            return mDirection.dot(p2.mLocation) + mLocation.dot(p2.mDirection);
        }

        /** @brief Compute the ordinary scalar product of the two lines in the six dimensional Plucker space

        Not the Klein form that dot gives, which vanishes for a line with
        itself: taken with itself it is the squared six dimensional norm, the
        scale that renormalization divides by.*/
        S scalarDot(const MathPluckerPerspective6<S>& p2) const
        {
            return mDirection.dot(p2.mDirection) + mLocation.dot(p2.mLocation);
        }

        /** @brief Return the value of the Plucker quadric at this line, which is nought

        The family lies in the quadric: d . b = 0 is the equation of the
        quadric restricted to the pencil of the light, and the class holds its
        moments to it. The method exists so that a generic predicate of the
        six dimensional space can be asked here, and answers that there is
        nothing to correct.*/
        S getQuadric() const
        {
            return mDirection.dot(mLocation);
        }

        /** @brief Compute the gradient of the equation of the Plucker quadric at this line

        The quadric is the zero set of Q(a, b) = a . b, whose gradient at (a, b)
        is (b, a). The two parts swap, and a moment orthogonal to its direction
        is a direction orthogonal to its moment: the gradient of a line of a
        family is a line of the family orthogonal to it, and satisfies the
        invariant. It is the polar line of the ray, which turns around the
        light along the screen line the ray itself marks, rather than staying
        a ray of the pencil.
        */
        MathPluckerPerspective6<S> quadricGradient() const
        {
            return MathPluckerPerspective6<S>(mLocation, mDirection, RawPair());
        }

        /** @brief Return a normalized line by projection on the unit hypersphere

        Both parts scale together, the line is unchanged and so is its screen
        point: this is a renormalization of the coordinates, not a move.*/
        MathPluckerPerspective6<S> getNormalized() const
        {
            V_ASSERT(MathArithmetic<S>::isFinite(getDirection()));
            V_ASSERT(MathArithmetic<S>::isFinite(getLocation()));

            MathPluckerPerspective6<S>  result(*this);

            S myDiv = MathArithmetic<S>::getSqrt(mDirection.getSquaredNorm() + mLocation.getSquaredNorm());
            V_ASSERT(MathArithmetic<S>::getAbs(myDiv) > MathArithmetic<S>::Tolerance());

            result.mDirection /= myDiv;
            result.mLocation /= myDiv;

            V_ASSERT(MathArithmetic<S>::isFinite(result.getDirection()));
            V_ASSERT(MathArithmetic<S>::isFinite(result.getLocation()));

            return result;
        }

        /** @brief Return the screen point of the line: its direction, in homogeneous coordinates

        The screen of the family is not a plane of the world but the plane of
        directions seen from the light, where a ray is the point its direction
        stands for: two multiples of one direction are one screen point, and
        the method returns the representative the class carries.*/
        MathVector3_<S> getScreenPoint() const
        {
            return mDirection;
        }

        /** @brief Return the distance between two lines of the same family

        Two rays of the pencil meet at the light, and the generic skew formula
        of the six dimensional space answers nought for them: the Klein form
        of two concurrent lines is one. Between lines of equal direction, the
        offset of their own closest points to the origin, the two rays of the
        pencil standing for one line there, as they should.*/
        S getDistance(const MathPluckerPerspective6<S>& other) const
        {
            S myDiv = MathVector3_<S>::cross(getDirection(), other.getDirection()).getNorm();

            if (MathArithmetic<S>::getAbs(myDiv) > MathArithmetic<S>::Tolerance())
            {
                return MathArithmetic<S>::getAbs(dot(other)) / myDiv;
            }
            else
            {
                return (getClosestPoint() - other.getClosestPoint()).getNorm();
            }
        }

        /**@brief The line through the origin of the family, which is also the null object

        The ray through a point with no direction is none, but the arithmetic
        needs a zero to start a sum from, and adding to it yields the other
        operand.*/
        static MathPluckerPerspective6<S>  Zero()
        {
            return MathPluckerPerspective6<S>();
        }

        bool isZero(S anEps)const
        {
            if (!getLocation().isZero(anEps))
                return false;
            if (!getDirection().isZero(anEps))
                return false;
            return true;
        }

        friend std::ostream& operator<<(std::ostream& os, const MathPluckerPerspective6& v)
        {
            os << v.mDirection << v.mLocation;
            return os;
        }

        MathPluckerPerspective6<S>& operator = (const MathPluckerPerspective6<S>& v)
        {
            mDirection = v.mDirection;
            mLocation = v.mLocation;

            return *this;
        }

    private:

        /* The two parts of a line, adopted as they are rather than rebuilt from a
        point: the gradient of the quadric swaps them, and a swapped pair is a
        direction and a moment no ray is walked through.*/
        struct RawPair {};

        MathPluckerPerspective6(const MathVector3_<S>& aDirection, const MathVector3_<S>& aMoment, RawPair)
            : mDirection(aDirection),
            mLocation(aMoment)
        {
            V_ASSERT(MathArithmetic<S>::isFinite(getDirection()));
            V_ASSERT(MathArithmetic<S>::isFinite(getLocation()));
        }

        /* Bring the moment back orthogonal to the direction: what a six
        dimensional sum leaves stretched along the direction is not a line any
        more, and this is the whole of the quadric correction the family knows,
        a projection and no square root. A sum of rays never needs it, the
        pencil being a plane of the six dimensional space.*/
        void projectMoment()
        {
            const S d2 = mDirection.getSquaredNorm();
            if (d2 <= MathArithmetic<S>::Tolerance())
                return;

            mLocation -= mDirection * (mDirection.dot(mLocation) / d2);
        }

        /* The point of the line nearest the origin of the world, (d x b) / (d . d):
        a canonical point to measure an offset between two lines of equal
        direction, the whole pencil sharing one such point per direction.*/
        MathVector3_<S> getClosestPoint() const
        {
            S d2 = mDirection.getSquaredNorm();
            V_ASSERT(d2 > MathArithmetic<S>::Tolerance());

            MathVector3_<S> result = MathVector3_<S>::cross(mDirection, mLocation);
            result /= d2;

            return result;
        }

        MathVector3_<S> mDirection;   /**< @brief Direction part of the Plucker point, the screen coordinate of the ray*/
        MathVector3_<S> mLocation;    /**< @brief Moment of the line, the cross product of the light with the direction for a ray*/

    };

    typedef MathPluckerPerspective6<float> MathPluckerPerspective6f;
    typedef MathPluckerPerspective6<double> MathPluckerPerspective6d;

    /* The two parts of a line of the pencil, read as a line of the general space and back: the extraction of the shadows
    and the ray casting read the rays in double. A line converted to the pencil keeps both parts as they are (an edge
    carried by the class is a true line too), adopted as a raw pair. */
    template<class S>
    inline MathPlucker6d convertPencilToPlucker6d(const MathPluckerPerspective6<S>& aLine)
    {
        const MathVector3d d = convert<MathVector3d>(aLine.getDirection());
        const MathVector3d m = convert<MathVector3d>(aLine.getLocation());
        return MathPlucker6d(d.x, d.y, d.z, m.x, m.y, m.z);
    }

    /* The family is the case the traits header describes: every one of its
    lines is real, its cells are polygons on the screen of directions, vertices
    at two lines, edges joining vertices that share one, and its initialization
    reads the receiver's shadow only, the point source being the pencil itself. */

    template<class S>
    struct MathPluckerCellTraits<MathPluckerPerspective6<S>>
    {
        static constexpr size_t cCommonFacetsForEdge = 1;
        static constexpr size_t cFacetsForEvent = 1;
        static constexpr bool cAllLinesReal = true;
        static constexpr bool cPerspectiveScreen = true;
    };

    /* A 3D edge is not a ray of the pencil, its direction is its own, but the
    carrier here is the reading the class already gives to two points: the line
    going through them, the true edge line that the Klein form of a ray is
    taken against. The specialization only carries the endpoints across the
    arithmetics, as the other families' carrier does with theirs. */

    template<class S>
    struct PluckerEdgeCarrier<MathPluckerPerspective6<S>>
    {
        static MathPluckerPerspective6<S> fromPoints(const MathVector3d& a, const MathVector3d& b)
        {
            return MathPluckerPerspective6<S>::throughEdge(convert<MathVector3_<S>>(a), convert<MathVector3_<S>>(b));
        }
    };
}
