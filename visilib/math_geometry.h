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

#include <array>
#include "math_linear_program.h"
#include "math_plucker_2.h"
#include "math_plucker_6.h"
#include "math_plucker_parallel_6.h"
#include "math_plucker_perspective_6.h"
#include "math_predicates.h"
#include "silhouette_mesh_face.h"
#include "geometry_position_type.h"
#include "geometry_convex_polygon.h"
#include "geometry_aabbox.h"
#include "geometry_ray.h"
#include "helper_statistic_collector.h"
#include <set>

namespace visilib
{
    class GeometryRay;
    template<class S>
    class GeometryAABB_;
    typedef GeometryAABB_<float> GeometryAABBf;
    template<class S>
    class PluckerPolytope;
    template<class S>
    class PluckerPolyhedron;

    /** @brief A line given as representative of a polytope, together with what has been checked about it

    A line is representative of a polytope when it is a real line, that is a point of the Plucker quadric,
    and when it lies inside the polytope. Neither of them is granted by the way the line is found, so both
    are checked, and the smallest distance to a facet of the polytope is reported as the margin: a line
    well inside the polytope stays inside it when it is turned into 3D and cast against the scene in a
    coarser arithmetic, a line of no margin does not.*/
    template<class P>
    struct RepresentativeLine
    {
        P line;                 /**< @brief The line, in Plucker coordinates. Meaningful when the line exists*/
        double margin;          /**< @brief The distance to the nearest facet of the polytope, negative outside*/
        bool onQuadric;         /**< @brief The line is a real line, within the tolerance of the query*/
        bool insideCell;        /**< @brief The line lies inside every facet of the polytope, with the margin the tolerance asks for*/
        bool boundary;          /**< @brief The line lies on the boundary of the polytope, a candidate rather than an interior point*/
        bool direct;            /**< @brief The gravity center of the polytope already lay inside it, which is to say that the two procedures answer the same thing here*/
        bool constructed;       /**< @brief The line was built when the search failed: it may be of a small family of the lines of the cell (see findLineTowardsFarSide)*/

        RepresentativeLine():
            line(P::Zero()),
            margin(-1.0),
            onQuadric(false),
            insideCell(false),
            boundary(false),
            direct(false),
            constructed(false)
        {
        }
    };

    /** @brief Provides geometrical functions.*/

    class MathGeometry
    {
    public:

        /** @brief The margin of a representative line (see RepresentativeLine) under which its cast, in floats, may hit a face
        its cell only touches*/
        static constexpr double cGrazingMargin = 1e-6;

        /** @brief  Compute if a point is inside a convex polygon */
        static bool isPointInsidePolygon(const GeometryConvexPolygon& aPolygon, const MathVector3d& aPoint, double tolerance);

        static MathVector3d uniformSampleTriangle(const MathVector2d& u);
        static MathVector3d cosineSampleHemisphere(const MathVector2d& u);
        static double getZValueForConfidenceLevel(double confidenceLevel, double precision);
        static void getTangentBasis(const MathVector3d& aUnitVector, MathVector3d& u, MathVector3d& v );
        /** @brief  Compute if a ray has an intersection with a triangle

        The ray triangle intersection is computed using code from "Watertight ray/triangle intersection" in Journal of Graphics Tools
        http://jcgt.org/published/0002/01/05/paper.pdf
        */
        template <class S> static bool hitsTriangle(const GeometryRay& ray, const MathVector3_<S>& v0, const MathVector3_<S>& v1, const MathVector3_<S>& v2);

        /** @brief Compute whether a triangle touches a beam capsule

        A beam capsule is the convex hull of two spheres, one centred at each axis end with the
        radius of that end: the union of the balls whose centers run along the axis and whose
        radii vary linearly. Every segment joining a point of the first disk to a point of the
        second lies inside it — which is what makes the beam the right body to cast when no
        occluder of a cell may be missed: the lines of a cell join their two piercing regions.

        A triangle touches the body exactly when some ball reaches it, that is, when the
        distance from the axis point to the triangle minus the ball radius takes a
        non-positive value somewhere along the axis. The distance is convex along the axis,
        the radius is linear, so the least of that difference is global wherever the search
        finds it, and a ternary descent on the interval computes it. Unlike a test that
        pierces the triangle's plane with the axis, this one answers the grazing and the
        parallel cases like every other: a sphere touching a face edge-on is a disc of
        contact, and the disc reaches the triangle exactly when the sphere does.
        */
        template <class S> static bool hitsBeamCapsule(const MathVector3_<S>& axisStart, const MathVector3_<S>& axisEnd, const S& radiusAtStart, const S& radiusAtEnd, const MathVector3_<S>& v0, const MathVector3_<S>& v1, const MathVector3_<S>& v2);

        /** @brief Compute the nearest point of a triangle to a point, degenerate triangles included */
        template <class S> static MathVector3_<S> closestPointOnTriangle(const MathVector3_<S>& aPoint, const MathVector3_<S>& v0, const MathVector3_<S>& v1, const MathVector3_<S>& v2);

        /** @brief  Compute if a ray has an intersection with a bounding box

        Plane/axis aligned box intersection code from David Eberly
        http://www.geometrictools.com/LibMathematics/Intersection/Intersection.html
        */
        static bool hitsBoundingBox(const GeometryRay& aRay, const GeometryAABBf& boundingBox);

        /** @brief Compute the ray parameters for watertight ray-triangle intersection */
        static void computeRayParameters(const GeometryRay& aRay, double& Sx, double& Sy, double& Sz, int& kx, int& ky, int& kz);

        /** @brief  Test if an edge is potentially inside the shaft */
        static bool isEdgePotentiallyInsideShaft(const std::vector<MathPlane3d>& aShaftPlanes, const MathVector3f& a, const MathVector3f& b, bool exclude);

        /** @brief  Interpolate two vertices given two weights parameters

        The method implement the method described in "Splitting aComplex of Convex Polytopes In Any Dimension" by Bajaj and Patucci
        http://www.cs.utexas.edu/~bajaj/cvc/papers/1996/conference/p88-bajaj.pdf

        @param anOffset1: the weight of the first vertex
        @param anOffset2: the weight of the second vertex
        @param aVertice1: the first vertex
        @param aVertice2: the second vertex
        @result aResult: the interpolated vertex computed by aResult = alpha * Vertice1 + beta * aVertice2
        */
        template<class P, class S> static P interpolate(S anOffset1, S anOffset2, const P& aVertice1, const P& aVertice2, const S & tolerance);

        /** @brief Carry a 3D edge, given by its two endpoints, as a plane of the space of P

        The six dimensional space stores the edge itself, the two points being two of
        its lines; a line family stores the carrier the edge imposes on its rays. The
        builders and the solvers ask for the edge through this factory, so that they
        never take of a family the pair constructor of the general point. */
        template<class P> static P createEdgeFromPoints(const MathVector3d& a, const MathVector3d& b);

        /** @brief A line of the arithmetic close to a line in double, and real: exactly on the Plucker quadric.

        In an exact arithmetic, a line converted from double coordinates is on the quadric only to the rounding of
        the double, and nothing is taken for zero there (the tolerance is 0): the line is built again from two points
        of it, its point closest to the origin and that point moved by its direction, whose Plucker coordinates are
        exactly a real line, with the orientation of aLine. Otherwise the line is converted as it is.*/
        template<class P, class S> static P toRealLine(const MathPlucker6d& aLine);

        /** @brief toRealLine, for a flat cell: a line that also lies exactly in the planes the whole cell lies in.

        Such a plane (a facet of sign 0) is the hyperplane of a real line l, an edge of a source of fewer than three
        vertices say (the cell of a segment receiver holds only lines meeting the segment): a line lies in it when it
        meets l. With one or two of them, the line is built through exact points of l1 (and l2), the points closest to
        aLine, and through a point of aLine otherwise: it meets them exactly, and it is exactly real. Without, or with
        more (the lines through a point, which the exact sum of the vertices already gives), it is toRealLine.*/
        template<class P, class S> static P toRealLineIn(const MathPlucker6d& aLine, PluckerPolyhedron<P>* aPolyhedron,
                                                       const std::vector<typename PluckerPolytope<P>::CellFacet>& someFacets);

        /** @brief  Get the 3D anchor point of a Plucker point

         p105 Jiry Bittner's PHD Thesis
         A (ax, ay, az) = Dl x Ll / ||Dl||^2 where Dl is the directional part and Ll the locational part
        */
        template<class P> static MathVector3d getAnchorPoint(const P& line);

        /** @brief Compute the intersections of an edge in Plucker space with the Plucker Quadric
        @param v1: first vertex of the edge
        @param v2: first vertex of the edge
        @param p1: position of v1 with respect to the Plucker Quadric (ie the sign of v1.dot(v1))
        @param p2: position of v2 with respect to the Plucker Quadric (ie the sign of v2.dot(v2))
        @param result: the set of intersection points (0, 1 or 2) with the Plucker Quadric
        @param newtonRaphson: use an iterative Newton Raphson optimisation to increase the precision of the results
        */
        template<class P, class S> static bool findPluckerEdgeWithQuadricIntersection(const P& v1, const P& v2, GeometryPositionType p1, GeometryPositionType p2, std::vector<P>& result, bool newtonRaphson, const S & tolerance);

        /** @brief Compute the intersection of an edge in Plucker space with the Plucker Quadric  */
        template<class P, class S> static bool findPluckerEdgeWithQuadricIntersection(const P& v1, const P& v2, GeometryPositionType p1, GeometryPositionType p2, std::vector<P>& result, const S & tolerance);

        /** @brief Test if an edge has an intersection with the Plucker Quadric  */
        template<class P, class S> static bool hasPluckerEdgeWithQuadricIntersection(const P& v1, const P& v2, GeometryPositionType p1, GeometryPositionType p2, const S & tolerance);

        /** @brief Compute the supporting plane of a convex polygon */
        static MathPlane3d computePlane(const GeometryConvexPolygon& polygon);

        /** @brief Compute the supporting plane of a convex polygon using an approximate normal heuristic*/
        static MathPlane3d computePlaneFromApproximateNormal(const GeometryConvexPolygon& polygon, const MathVector3d& approximateNormal);

        /** @brief Compute the supporting plane of a triangle */
        template<class S>
        static MathPlane3_<S> computePlane(const MathVector3_<S>& v0, const MathVector3_<S>& v1, const MathVector3_<S>& v2);

        /** @brief  Clip a polygon following a plane equation, with an epsilon guard band */
        static bool clipWithGardBand(GeometryConvexPolygon& polygon, const MathPlane3d& aPlane, double anEpsilon);

        /** @brief Compute the 3D line of a Plucker point using two input 3D planes

        The method intersects the Plucker line with two planes, and return the two intersection points defining the 3D line.
        */
        template<class P> static std::pair<MathVector3d, MathVector3d> getBackTo3D(const P& aPoint, const MathPlane3d& aPlane1, const MathPlane3d& aPlane2);

        /** @brief Compute the 3D line of a Plucker point by computing intersection with a bounding box*/
        template<class P> static std::pair<MathVector3d, MathVector3d> getBackTo3D(const P& aPoint);

        /** @brief  Compute the intersection of a plane and a ray in 3D

         plane: ax+by+cz+d = 0
         line: P = aBegin + t * aDirection;
         intersection point: t = - (a * aBegin.x + b * aBegin.y + c * aBegin.z + d)/(a  * aDirection.x + b* aDirection.y + z * aDirection.z);
                               = - (myPlaneDirection.dotProduct(myDir) + w) / (myPlaneDirection.dotProduct(myDir));
        */
       template<class S>
        static bool getPlaneIntersection(const MathPlane3_<S>& plane, const MathVector3_<S>& aBegin, const MathVector3_<S>& aDirection, MathVector3_<S>& anIntersection, double epsilon);

        /** @brief Compute if a polygon is intersected by a plane */
        static bool intersect(const GeometryConvexPolygon& polygon, const MathPlane3d& aPlane);

        /** @brief  Compute the gravity center of a polygon */
        static MathVector3d getGravityCenter(const GeometryConvexPolygon& polygon);

        static bool hasVertexOnFrontSide(const MathPlane3d& plane, SilhouetteMeshFace* face);

        /** @brief   */
        static bool hasVertexOutsidePlane(const MathPlane3d& plane, SilhouetteMeshFace* face);

        /** @brief  Compute a line representative of a polytope, and report how it came out

        The computation is the one computeRepresentativeLine does, with the procedure the configuration asks
        for. The statistics, when one is given, are told what was asked for and how it came out, which is where
        the interface reads how often the two steps disagree about a cell.*/
        template<class P, class S> static RepresentativeLine<P> representativeLine(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron, const S & tolerance, bool optimised, HelperStatisticCollector* statistics = nullptr);

        /** @brief  Compute a line representative of a polytope, in two steps, the second one the configuration asks for

        The first step is the gravity center of the polytope projected onto the Plucker quadric, checked against
        the cell: it is the answer of most cells, and it is also what the query takes when the optimised procedure
        is not asked for. Where the line is not valid and the optimised procedure is asked for, the second step
        looks for a point of the quadric as far from the facets of the polytope as possible: the problem is solved
        in double precision whatever the arithmetic of the query is, the search only proposes a candidate, held to
        the sphere the gravity center lies on, and what is said about it is decided afterwards by the exact
        predicates of the query. Where that search stops outside, a line is built on the segment from the gravity
        center to a point of the cell on the other side of the quadric. The line it gives when none of them reaches the
        interior is still checked, which is how a wrong answer is tracked down.*/
        template<class P, class S> static RepresentativeLine<P> computeRepresentativeLine(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron, const S & tolerance, bool optimised);

        /** @brief  Check a line against the Plucker quadric and against the given facets of a polytope

        The result carries the line, whether the two conditions hold within the tolerance, and the distance to
        the nearest facet. The facets are the ones the polytope gives: they describe the cell every line is
        checked in, and they are collected once by the query and handed over, rather than read again for
        each line.*/
        template<class P, class S> static RepresentativeLine<P> verifyRepresentativeLine(const P& line, PluckerPolyhedron<P>* polyhedron, const S & tolerance, const std::vector<typename PluckerPolytope<P>::CellFacet>& facets);

        /** @brief  Compute the intersection of an edge with a plane */
        static MathVector3_<double> getPlaneIntersectionWithEdge(const MathVector3_<double>& myV1, const MathVector3_<double>& myV2, const MathPlane3_<double>& aPlane);


        template<class P, class S> static P getProjectionOnQuadric(const P& line);
        template<class P, class S> static P getClosestQuadricPoint(const P& line);

        template<class P, class S>
        bool static isEdgeInsidePolytope(const MathVector3d& a, const MathVector3d& b, PluckerPolytope<P>* aPolytope, const MathVector3d& approximateNormal, PluckerPolyhedron<P>* polyhedron, const S & tolerance);

        /** @brief Whether no line of a cell can meet an occluder edge (Charneau, Aveneau and Fuchs 2007, Fig. 3)

        someGenerators are the lines from the vertices of a query polygon through the two endpoints of the edge, oriented
        as the lines of the query: every line through that polygon and the edge is a positive combination of them. When
        one facet of the cell has all of them strictly on the side away from the cell, so has every such line, and none
        of them is in the cell: the edge can split it, but it changes nothing of its lines. A generator within the
        tolerance of the facet never rejects: the test only spares splits, and keeps any edge it is not sure of.*/
        template<class P, class S>
        static bool isEdgeRejectedByCell(const std::vector<P>& someGenerators, PluckerPolytope<P>* aPolytope, PluckerPolyhedron<P>* polyhedron, const S& tolerance);

        /** @brief The size of a cell, for the minimum aperture of the exact solvers (see
        VisibilityExactQueryConfiguration::exactMinimumAperture)

        Both are read on the unit sphere of the six dimensional space, in the metric of the margin of a representative
        line (see verifyRepresentativeLine): the vertices divided by their norm, the facets by theirs. The diameter is the
        largest distance between two vertices, an upper bound on the distance between any two lines of the cell. The
        inradius is the largest margin a point of the cell can have, the radius of the largest ball inside it (its
        Chebyshev centre, by a linear program on the chart through the centroid of the vertices): at most half the
        diameter. A cell lying in one of its facets has an inradius of nought. -1 when the cell gives nothing to measure
        or the program fails: no conclusion is to be drawn from it.*/
        template<class P, class S>
        static double cellDiameter(PluckerPolytope<P>* aPolytope, PluckerPolyhedron<P>* polyhedron);
        template<class P, class S>
        static double cellInradius(PluckerPolytope<P>* aPolytope, PluckerPolyhedron<P>* polyhedron, const S& tolerance, double aDiameter);

        template<class S>
        static bool isBoxInsideConvexHull(const MathVector3_<S>& AABBMin, const MathVector3_<S>& AABBMax, const std::vector<MathPlane3_<S> >& convexHullPlanes);

        static MathVector3d cartesianToSpherical(const MathVector3d& cartesian, bool computeLength = true);
        static MathVector3d sphericalToCartesian(const MathVector3d& spherical);

        static double getTriangleFanAreas(const GeometryConvexPolygon& aPolygon, std::vector<double>& triangleFanAreas);
        static void computeCumulativeProbabilityLookupTable(size_t lookupSize, const std::vector<double>& distribution, std::vector<int>& loopkupTable);
 };

    inline bool MathGeometry::isPointInsidePolygon(const GeometryConvexPolygon& aPolygon, const MathVector3d& aPoint, double tolerance)
    {
        if (aPolygon.getVertexCount() == 0)
            return false;

        if (aPolygon.getVertexCount() == 1)
        {
            MathVector3d r = aPoint - aPolygon.getVertex(0);
            return r.getSquaredNorm() < tolerance;
        }
        if (aPolygon.getVertexCount() == 2)
        {
            MathVector3d ab = aPolygon.getVertex(0) - aPolygon.getVertex(1);
            MathVector3d ac = aPolygon.getVertex(0) - aPoint;
            MathVector3d bc = aPolygon.getVertex(1) - aPoint;

            double test = MathArithmetic<double>::getAbs(ac.getNorm() + bc.getNorm() - ab.getNorm());
            //std::cout << "Test 2D: " << test << std::endl;
            return test < 1e-6; //TODO
        }
        if (MathArithmetic<double>::getAbs(aPolygon.getPlane().dot(aPoint)) > tolerance)
            return false;

        for (int i = 0; i < aPolygon.getVertexCount(); i++)
        {
            MathVector2i myEdge = aPolygon.getEdge(i);
            MathVector3d myNormal = MathVector3d::cross(aPolygon.getPlane().mNormal, aPolygon.getVertex(myEdge.x) - aPolygon.getVertex(myEdge.y));
            MathPlane3d myPlane(myNormal.x, myNormal.y, myNormal.z, -myNormal.dot(aPolygon.getVertex(i)));
            if (myPlane.dot(aPoint) > tolerance)
            {
                return false;
            }
        }

        return true;
    }

    inline bool MathGeometry::isEdgePotentiallyInsideShaft(const std::vector<MathPlane3d> & aShaftPlanes, const MathVector3f & a, const MathVector3f & b, bool exclude)
    {
        // no plane (the shaft of two points at the same place, see GeometryConvexHullBuilder::build): no edge is culled

        //Approximate using a bounding sphere

        MathVector3f myCenter = a;
        myCenter += b;
        myCenter *= 0.5;

        MathVector3f radiusVector = b;
        radiusVector -= a;
        double radius = radiusVector.getNorm()*0.5;

        MathVector3d  myCenterD = convert<MathVector3d>(myCenter);
        for (size_t i = 0; i < aShaftPlanes.size(); i++)
        {
            double d = aShaftPlanes[i].dot(myCenterD);

            if (exclude)
            {
                if (d < -radius)
                {
                    return false;
                }
            }
            else
            {
                if (d <= -radius)
                {
                    return false;
                }
            }
        }
        return true;
    }

    inline bool MathGeometry::hasVertexOnFrontSide(const MathPlane3d & plane, SilhouetteMeshFace * face)
    {
        for (size_t i = 0; i < face->getVertexCount(); i++)
        {
            if (plane.dot(convert<MathVector3d>(face->getVertex(i))) > 0.0)//TODO ADD A TOLERANCE?
            {
                return true;
            }
        }

        return false;
    }

    inline MathVector3d MathGeometry::getGravityCenter(const GeometryConvexPolygon & polygon)
    {
        MathVector3d center;

        for (int i = 0; i < polygon.getVertexCount(); i++)
        {
            center += polygon.getVertex(i);
        }

        center *= (1. / (double)(polygon.getVertexCount()));

        return center;
    }


    template<class P>
    inline MathVector3d MathGeometry::getAnchorPoint(const P & line)
    {
        MathVector3d direction = convert<MathVector3d>(line.getDirection());
        MathVector3d location = convert<MathVector3d>(line.getLocation());
        MathVector3d result = MathVector3_<double>::cross(direction, location);
        double norm = direction.getSquaredNorm();

        if (MathArithmetic<double>::getAbs(norm - 1.0) >= MathArithmetic<double>::Tolerance())
        {
            if (norm <= 0)
            {
                std::cerr << "Can not normalize vector: " << std::endl;// << result.x << "," << result.y << "," << result.z << std::endl;
                result = MathVector3d::Zero();
                V_ASSERT(0);
            }
            else
            {
                result /= norm;
            }
        }

        return result;
    }

    template<class P, class S>
    inline P  MathGeometry::interpolate(S anOffset1, S anOffset2, const P & aVertice1, const P & aVertice2, const S & tolerance)
    {
        P  myVector1 = aVertice1;
        P  myVector2 = aVertice2;

        S lambdaV1 = MathArithmetic<S>::getAbs(anOffset1);
        S lambdaV2 = MathArithmetic<S>::getAbs(anOffset2);

        S eta = lambdaV2 - lambdaV1;
        S gamma;

        S sum;
        S sum2;

        if (eta < -tolerance)
        {
            eta = -eta;
            sum = lambdaV2;
            gamma = lambdaV2;
            sum2 = lambdaV2;
            sum += eta;
        }

        else
        {
            sum = lambdaV1;
            gamma = lambdaV1;
            sum2 = lambdaV1;
            myVector1 = aVertice2;
            sum += eta;
            myVector2 = aVertice1;
        }

        S alpha, beta;

        sum2 += sum;

        if (eta >= tolerance || gamma >= tolerance)
        {
            V_ASSERT(MathArithmetic<S>::getAbs(sum2) > tolerance);
            S div = S(1) / (sum2);
            alpha = gamma * div;
            beta = sum * div;
        }

        else
        {
            alpha = beta = S(0.5);
        }

        myVector1 *= alpha;
        myVector2 *= beta;
        myVector1 += myVector2;

        return myVector1;
    }

    template<class P>
    inline P MathGeometry::createEdgeFromPoints(const MathVector3d& a, const MathVector3d& b)
    {
        return PluckerEdgeCarrier<P>::fromPoints(a, b);
    }

    template<class P, class S>
    inline P MathGeometry::toRealLine(const MathPlucker6d& aLine)
    {
        if constexpr (MathIsExact<S>::value && std::is_same<P, MathPlucker6<S>>::value)
        {
            const MathVector3d d = aLine.getDirection();
            const double length = d.getSquaredNorm();
            if (length > 0.0)
            {
                // the location is p x d for every point p of the line (see MathPlucker6): d x m / |d|^2 is its point closest to the origin
                const MathVector3d p = MathVector3d::cross(d, aLine.getLocation()) * (1.0 / length);
                return P(p, p + d);
            }
        }
        return convert<P>(aLine);
    }

    template<class P, class S>
    inline P MathGeometry::toRealLineIn(const MathPlucker6d& aLine, PluckerPolyhedron<P>* aPolyhedron,
                                        const std::vector<typename PluckerPolytope<P>::CellFacet>& someFacets)
    {
        if constexpr (MathIsExact<S>::value && std::is_same<P, MathPlucker6<S>>::value)
        {
            std::vector<size_t> flats;
            for (const auto& facet : someFacets)
            {
                if (facet.sign == 0.0)
                {
                    flats.push_back(facet.index);
                }
            }
            const MathVector3d dx = aLine.getDirection();
            const double lengthX = dx.getSquaredNorm();
            if (flats.empty() || flats.size() > 2 || !(lengthX > 0.0))
            {
                return toRealLine<P, S>(aLine);
            }
            const MathVector3d px = MathVector3d::cross(dx, aLine.getLocation()) * (1.0 / lengthX);

            /* The exact point of the line of the hyperplane anIndex closest to aLine, and the parameter of the point of
            aLine closest to it.*/
            auto pointOn = [&](size_t anIndex, MathVector3_<S>& aPoint, double& t)
            {
                const P& l = aPolyhedron->get(anIndex);
                const MathVector3_<S>& d = l.getDirection();
                const S dd = d.dot(d);
                if (getExactSign(dd) == 0)
                {
                    return false;
                }
                const MathVector3_<S> base = MathVector3_<S>::cross(d, l.getLocation()) * (S(1.0) / dd);
                const MathVector3d dl = convert<MathVector3d>(d);
                const MathVector3d bl = convert<MathVector3d>(base);
                const MathVector3d w = bl - px;
                const double a = dl.dot(dl), b = dl.dot(dx), c = dx.dot(dx), e1 = dl.dot(w), e2 = dx.dot(w);
                const double denominator = a * c - b * b;
                double s = -e1 / a;
                t = 0.0;
                if (std::fabs(denominator) > 1e-12 * a * c)
                {
                    s = (b * e2 - c * e1) / denominator;
                    t = (a * e2 - b * e1) / denominator;
                }
                aPoint = base + d * S(s);
                return true;
            };

            MathVector3_<S> a, b;
            double ta = 0.0, tb = 0.0;
            if (!pointOn(flats[0], a, ta))
            {
                return toRealLine<P, S>(aLine);
            }
            if (flats.size() == 2)
            {
                if (!pointOn(flats[1], b, tb))
                {
                    return toRealLine<P, S>(aLine);
                }
            }
            else
            {
                // a point of aLine one direction away from where it passes the line l
                b = convert<MathVector3_<S>>(px + dx * (ta + 1.0));
            }
            MathVector3_<S> direction = b - a;
            if (getExactSign(direction.dot(direction)) == 0)
            {
                return toRealLine<P, S>(aLine);
            }
            if (convert<MathVector3d>(direction).dot(dx) < 0.0)
            {
                std::swap(a, b);
                direction = b - a;
            }
            const MathVector3_<S> location = MathVector3_<S>::cross(a, b);
            return P(direction.x, direction.y, direction.z, location.x, location.y, location.z);
        }
        else
        {
            (void)aPolyhedron;
            (void)someFacets;
            return toRealLine<P, S>(aLine);
        }
    }

    template<>
    inline bool MathGeometry::findPluckerEdgeWithQuadricIntersection<MathPlucker6<float>, float>(const MathPlucker6<float> & v1, const MathPlucker6<float> & v2, GeometryPositionType p1, GeometryPositionType p2, std::vector<MathPlucker6<float>> & result, const float & tolerance)
    {
        return findPluckerEdgeWithQuadricIntersection<MathPlucker6<float>, float>(v1, v2, p1, p2, result, true, tolerance);
    }

    template<>
    inline bool MathGeometry::findPluckerEdgeWithQuadricIntersection<MathPlucker6<double>, double>(const MathPlucker6<double> & v1, const MathPlucker6<double> & v2, GeometryPositionType p1, GeometryPositionType p2, std::vector<MathPlucker6<double>> & result, const double & tolerance)
    {
        return findPluckerEdgeWithQuadricIntersection<MathPlucker6<double>, double>(v1, v2, p1, p2, result, true, tolerance);
    }

    template<>
    inline bool MathGeometry::findPluckerEdgeWithQuadricIntersection<MathPlucker2<double>, double>(const MathPlucker2<double> & v1, const MathPlucker2<double> & v2, GeometryPositionType p1, GeometryPositionType p2, std::vector<MathPlucker2<double>> & result, const double & tolerance)
    {
        return findPluckerEdgeWithQuadricIntersection<MathPlucker2<double>, double>(v1, v2, p1, p2, result, true, tolerance);
    }

#ifdef ENABLE_LEDA
    template<>
    inline bool MathGeometry::findPluckerEdgeWithQuadricIntersection<MathPlucker6<MathLedaReal>, MathLedaReal>(const MathPlucker6<MathLedaReal> & v1, const MathPlucker6<MathLedaReal> & v2, GeometryPositionType p1, GeometryPositionType p2, std::vector<MathPlucker6<MathLedaReal> > & result, const MathLedaReal& tolerance)

    {
        return findPluckerEdgeWithQuadricIntersection<MathPlucker6<MathLedaReal>, MathLedaReal>(v1, v2, p1, p2, result, true, tolerance);
    }

#endif

#ifdef ENABLE_GMP
    template<>
    inline bool MathGeometry::findPluckerEdgeWithQuadricIntersection<MathPlucker6<MathGmpFloat>, MathGmpFloat>(const MathPlucker6<MathGmpFloat>& v1, const MathPlucker6<MathGmpFloat>& v2, GeometryPositionType p1, GeometryPositionType p2, std::vector<MathPlucker6<MathGmpFloat>>& result, const MathGmpFloat & tolerance)
    {
        return findPluckerEdgeWithQuadricIntersection<MathPlucker6<MathGmpFloat>, MathGmpFloat>(v1, v2, p1, p2, result, true, tolerance);
    }

    template<>
    inline bool MathGeometry::findPluckerEdgeWithQuadricIntersection<MathPlucker6<MathGmpRational>, MathGmpRational>(const MathPlucker6<MathGmpRational>& v1, const MathPlucker6<MathGmpRational>& v2, GeometryPositionType p1, GeometryPositionType p2, std::vector<MathPlucker6<MathGmpRational>>& result, const MathGmpRational & tolerance)
    {
        return findPluckerEdgeWithQuadricIntersection<MathPlucker6<MathGmpRational>, MathGmpRational>(v1, v2, p1, p2, result, true, tolerance);
    }
#endif

#if ENABLE_MPFR
    template<>
    inline bool MathGeometry::findPluckerEdgeWithQuadricIntersection<MathPlucker6<MathMpfr>, MathMpfr>(const MathPlucker6<MathMpfr>& v1, const MathPlucker6<MathMpfr>& v2, GeometryPositionType p1, GeometryPositionType p2, std::vector<MathPlucker6<MathMpfr>>& result, const MathMpfr & tolerance)
    {
        return findPluckerEdgeWithQuadricIntersection<MathPlucker6<MathMpfr>, MathMpfr>(v1, v2, p1, p2, result, true, tolerance);
    }
#endif

    template<class P, class S>
    inline bool MathGeometry::findPluckerEdgeWithQuadricIntersection(const P & v1, const P & v2, GeometryPositionType p1, GeometryPositionType p2, std::vector<P> & result, bool newtonRaphson, const S & tolerance)
    {
        result.clear();

        if (p1 == ON_BOUNDARY)
        {
            result.push_back(v1);
        }
        if (p2 == ON_BOUNDARY)
        {
            result.push_back(v2);
        }
        if (result.size() > 0)
        {
            return true;
        }

        /* In an exact arithmetic, the crossings are roots of a quadratic: square roots, which have no exact value. They
        are found in double, and each line is built again exactly real (see toRealLine): the extremal stabbing lines are
        output and candidates, never a decision of the CSG. No square root is taken in the exact arithmetic. */
        if constexpr (MathIsExact<S>::value && !std::is_same<P, MathPlucker6<S>>::value)
        {
            /* A family every line of which is real (the directional light): its ends are on the quadric, returned above;
            nothing else crosses it, and the exact arithmetic takes no square root. */
            return false;
        }
        else if constexpr (MathIsExact<S>::value)
        {
            std::vector<MathPlucker6d> approximate;
            if (!findPluckerEdgeWithQuadricIntersection<MathPlucker6d, double>(convert<MathPlucker6d>(v1), convert<MathPlucker6d>(v2), p1, p2, approximate,
                                                                                 newtonRaphson, MathArithmetic<double>::Tolerance()))
            {
                return false;
            }
            for (const MathPlucker6d& line : approximate)
            {
                result.push_back(toRealLine<P, S>(line));
            }
            return !result.empty();
        }

        else
        {
            P  F = v2 - v1;

            S a = F.dot(F);
            S b = F.dot(v1);
            S c = v1.dot(v1);

            // the points v1 + t F of the quadric: a t^2 + 2 b t + c = 0
            std::vector<S> ts;
            if (MathArithmetic<S>::solveHalfQuadratic(a, b, c, tolerance, ts) == 0)
            {
                return false;
            }

            for (size_t i = 0; i < ts.size(); i++)
            {
                S t = ts[i];

                if (t >= -tolerance && t <= 1 + tolerance)
                {
                    if (newtonRaphson)
                    {
                        t = MathArithmetic<S>::refineHalfQuadraticRoot(a, b, c, t, S(1e-18));
                    }
                    if (t >= -tolerance && t <= 1 + tolerance)
                    {
                        result.push_back((F * t + v1));
                    }
                }
            }

    #if _DEBUG
            for (size_t i = 0; i < result.size(); i++)
            {
                V_ASSERT(result[i].dot(result[i]) < tolerance);
            }
    #endif
            return result.size() > 0;
        }
    }

    /* The generic six argument call, what the specializations of each Plucker type
    forward to, and what the families whose every line is real fall into: their edges
    meet the quadric at their endpoints, which the first steps of the seven argument
    procedure already return. */
    template<class P, class S>
    inline bool MathGeometry::findPluckerEdgeWithQuadricIntersection(const P & v1, const P & v2, GeometryPositionType p1, GeometryPositionType p2, std::vector<P> & result, const S & tolerance)
    {
        return findPluckerEdgeWithQuadricIntersection<P, S>(v1, v2, p1, p2, result, true, tolerance);
    }

    template<class P, class S>
    inline bool MathGeometry::hasPluckerEdgeWithQuadricIntersection(const P & v1, const P & v2, GeometryPositionType p1, GeometryPositionType p2, const S & tolerance)
    {
        if (p1 == ON_BOUNDARY || p2 == ON_BOUNDARY)
        {
            return true;
        }

        // an exact arithmetic decides by exact comparisons, with no square root (see exactEdgeCrossesQuadric)
        if constexpr (MathIsExact<S>::value)
        {
            (void)tolerance;
            bool tangent = false;
            return exactEdgeCrossesQuadric<P, S>(v1, v2, p1, p2, tangent);
        }
        else
        {

            P  F = v2 - v1;

            S a = F.dot(F);
            S b = F.dot(v1);
            S c = v1.dot(v1);

            std::vector<S> ts;

            if (a <= tolerance && a >= -tolerance)
            {
                if (b <= tolerance && b >= -tolerance)
                {
                    return false;
                }

                S t = (-c / (2 * b));
                return (t >= -tolerance && t <= 1 + tolerance);
            }
            else
            {
                S b_2 = b * b;
                if (a * a + b_2 + c * c <= tolerance)
                {
                    return false;
                }
                S delta = b_2 - a * c;
                if (delta <= -tolerance)
                {
                    return false; // delta < 0: no root
                }
                if (delta <= tolerance)
                {
                    // delta is 0, single root
                    S t = (-b / a);
                    return (t >= -tolerance && t <= 1 + tolerance);
                }
                else
                {
                    //general case: delta is positive, two roots
                    S sqrt_delta = MathArithmetic<S>::getSqrt(delta);
                    V_ASSERT(MathArithmetic<S>::getAbs(a) >= tolerance);

                    S t = (-b + sqrt_delta) / a;
                    if (t >= -tolerance && t <= 1 + tolerance)
                        return true;
                    t = (-b - sqrt_delta) / a;
                    if (t >= -tolerance && t <= 1 + tolerance)
                        return true;

                    return false;
                }
            }

            return false;
        }
    }

    /** @brief
    //Code from http://www.terathon.com/code/clipping.html
    // A little bit modified: we translate the plane of a distance anEpsilon
    // (to remove a supplementary strip band)
    */

    inline bool MathGeometry::clipWithGardBand(GeometryConvexPolygon & aPolygon, const MathPlane3d & aPlane, double anEpsilon)
    {
        MathPlane3d myPlane(aPlane);
        myPlane.d -= anEpsilon;

        enum
        {
            polygonInterior = 1,
            polygonBoundary = 0,
            polygonExterior = -1
        };

        std::vector<signed char> location(aPolygon.getVertexCount());

        int positive = 0;
        int negative = 0;

        for (size_t a = 0; a < aPolygon.getVertexCount(); a++)
        {
            double d = myPlane.dot(aPolygon.getVertex(a));
            if (d > MathArithmetic<double>::Tolerance())
            {
                location[a] = polygonInterior;
                positive++;
            }
            else if (d < -MathArithmetic<double>::Tolerance())
            {
                location[a] = polygonExterior;
                negative++;
            }
            else
            {
                location[a] = polygonBoundary;
            }
        }

        if (negative == 0)
        {
            return true;
        }
        else if (positive == 0)
        {
            aPolygon.clear();
            return false;
        }
        //	std::cout<<"CLIP -the query polygon"<<std::endl;
        size_t previous = aPolygon.getVertexCount() - 1;

        std::vector<MathVector3d> result;

        for (int index = 0; index < aPolygon.getVertexCount(); index++)
        {
            long loc = location[index];
            if (loc == polygonExterior)
            {
                if (location[previous] == polygonInterior)
                {
                    const MathVector3d& v1 = aPolygon.getVertex(previous);
                    const MathVector3d& v2 = aPolygon.getVertex(index);
                    MathVector3d myRes = getPlaneIntersectionWithEdge(v1, v2, myPlane);
                    result.push_back(myRes);
                }
            }
            else
            {
                const MathVector3d& v1 = aPolygon.getVertex(index);
                if ((loc == polygonInterior) && (location[previous] == polygonExterior))
                {
                    const MathVector3d& v2 = aPolygon.getVertex(previous);
                    MathVector3d myRes = getPlaneIntersectionWithEdge(v1, v2, myPlane);
                    result.push_back(myRes);
                }

                result.push_back(v1);
            }

            previous = index;
        }
        //TODO TEST! (not tested)
        aPolygon = GeometryConvexPolygon(result);

        V_ASSERT(aPolygon.getVertexCount() > 1);
        return (aPolygon.getVertexCount() > 1);
    }

    inline MathPlane3d MathGeometry::computePlane(const GeometryConvexPolygon & polygon)
    {
        bool edgeNotFound = true;
        size_t i = 1;
        MathVector3d myNormal;

        /* Two edges that make a plane: their cross product long enough, or, for a small polygon, at an angle whose sine
        is (the absolute test alone takes the edges of a polygon a millimetre wide as aligned: its plane was then made
        from an axis, the other polygon of a query clipped away behind it). */
        while (edgeNotFound && i < polygon.getVertexCount() - 1)
        {
            const MathVector3d myEdge0 = polygon.getVertex(i) - polygon.getVertex(i - 1);
            const MathVector3d myEdge1 = polygon.getVertex(i + 1) - polygon.getVertex(i);
            myNormal = MathVector3d::cross(myEdge0, myEdge1);
            const double mySquaredNorm = myNormal.getSquaredNorm();
            edgeNotFound = mySquaredNorm < MathArithmetic<double>::Tolerance()
                && !(mySquaredNorm > MathArithmetic<double>::Tolerance() * myEdge0.getSquaredNorm() * myEdge1.getSquaredNorm());
            i++;
        }

        MathVector3d axes[3] = { MathVector3d::X(), MathVector3d::Y(), MathVector3d::Z() };

        if (edgeNotFound && polygon.getVertexCount() > 1)
        {
            MathVector3d myEdge1 = polygon.getVertex(0) - polygon.getVertex(1);

            while (edgeNotFound && i < 3)
            {
                myNormal = MathVector3d::cross(myEdge1, axes[i]);
                edgeNotFound = (myNormal.getSquaredNorm() < MathArithmetic<double>::Tolerance());
                i++;
            }
        }
        if (edgeNotFound)
        {
            myNormal = axes[0];
            edgeNotFound = false;
        }
        V_ASSERT(!edgeNotFound);
        myNormal.normalize();

        return MathPlane3d(myNormal.x, myNormal.y, myNormal.z, -myNormal.dot(polygon.getVertex(0)));
    }

    template<class S>
    inline MathPlane3_<S> MathGeometry::computePlane(const MathVector3_<S>& v0, const MathVector3_<S>& v1, const MathVector3_<S>& v2)
    {
        MathVector3_<S> myNormal = MathVector3_<S>::cross(v1 - v0, v2 - v0);
        myNormal.normalize();

        return MathPlane3_<S>(myNormal.x, myNormal.y, myNormal.z, -myNormal.dot(v0));
    }

    inline MathPlane3d MathGeometry::computePlaneFromApproximateNormal(const GeometryConvexPolygon & aPolygon, const MathVector3d & approximateNormal)
    {
        V_ASSERT(aPolygon.getVertexCount() >= 2);

        MathVector3d edge = aPolygon.getVertex(1) - aPolygon.getVertex(0);

        MathVector3d e1 = MathVector3d::cross(approximateNormal, edge);

        MathVector3d myNormal = MathVector3d::cross(edge, e1);
        myNormal.normalize();

        return MathPlane3d(myNormal.x, myNormal.y, myNormal.z, -myNormal.dot(aPolygon.getVertex(0)));
    }

    template<class P>
    inline std::pair<MathVector3d, MathVector3d> MathGeometry::getBackTo3D(const P & aPoint, const MathPlane3d & aPlane1, const MathPlane3d & aPlane2)
    {
        MathVector3d myBegin = MathGeometry::getAnchorPoint(aPoint);
        MathVector3d myDir = convert<MathVector3d>(aPoint.getDirection());
        V_ASSERT(!myDir.isZero(MathArithmetic<double>::Tolerance()));
        double myMax = myDir.normalize();
        V_ASSERT(myMax > MathArithmetic<double>::Tolerance());
        MathVector3d myResult1;
        MathVector3d myResult2;
        bool result1 = getPlaneIntersection(aPlane1, myBegin, myDir, myResult1, MathArithmetic<double>::Tolerance());
        bool result2 = getPlaneIntersection(aPlane2, myBegin, myDir, myResult2, MathArithmetic<double>::Tolerance());
        V_ASSERT(result1 && result2);

        return std::pair<MathVector3d, MathVector3d>(myResult1, myResult2);
    }

    template<class P>
    inline std::pair<MathVector3d, MathVector3d> MathGeometry::getBackTo3D(const P & aPoint)
    {
        MathVector3d axis[3] = { MathVector3d::X(), MathVector3d::Y(), MathVector3d::Z() };
        int	condition = 0;
        MathVector3d myDir = convert<MathVector3d>(aPoint.getDirection());

        double max = MathArithmetic<double>::getAbs(myDir.dot(axis[0]));

        for (int i = 1; i < 3; i++)
        {
            double dx = MathArithmetic<double>::getAbs(myDir.dot(axis[i]));
            if (dx > max)
            {
                max = dx;
                condition = i;
            }
        }

        MathPlane3d plane1(axis[condition].x, axis[condition].y, axis[condition].z, 1);
        MathPlane3d plane2(axis[condition].x, axis[condition].y, axis[condition].z, -1);

        return getBackTo3D(aPoint, plane1, plane2);
    }

    template<class S>
    inline bool MathGeometry::getPlaneIntersection(const MathPlane3_<S> & plane, const MathVector3_<S> & aBegin, const MathVector3_<S> & aDirection, MathVector3_<S> & anIntersection, double tolerance)
    {
        anIntersection = aBegin;
        MathVector3_<S> myDir(aDirection);

        S lambda = -(plane.dot(aBegin));
        S div = plane.mNormal.dot(myDir);

        if (MathArithmetic<S>::getAbs(div) > tolerance)
        {
            lambda /= div;
            myDir *= lambda;
            anIntersection += myDir;
            V_ASSERT(MathArithmetic<S>::getAbs(plane.dot(anIntersection)) <= tolerance);

            return true;
        }

        return false;
    }

    template<class S>
    inline bool MathGeometry::hitsTriangle(const GeometryRay & ray, const MathVector3_<S> & v0, const MathVector3_<S> & v1, const MathVector3_<S> & v2)
    {
        MathVector3_<S> A = v0 - convert<MathVector3_<S> >(ray.getStart());
        MathVector3_<S> B = v1 - convert<MathVector3_<S> >(ray.getStart());
        MathVector3_<S> C = v2 - convert<MathVector3_<S> >(ray.getStart());

        S Sx;	S Sy;	S Sz;
        int kx;	int ky;	int kz;
        ray.get(Sx, Sy, Sz, kx, ky, kz);

        const S Ax = A[kx] - Sx * A[kz];
        const S Ay = A[ky] - Sy * A[kz];
        const S Bx = B[kx] - Sx * B[kz];
        const S By = B[ky] - Sy * B[kz];
        const S Cx = C[kx] - Sx * C[kz];
        const S Cy = C[ky] - Sy * C[kz];

        S U = Cx * By - Cy * Bx;
        S V = Ax * Cy - Ay * Cx;
        S W = Bx * Ay - By * Ax;

        // Fall back to test against edges using S precision.
        if (U == 0.0 || V == 0.0 || W == 0.0) {
            S CxBy = static_cast<S>(Cx) * static_cast<S>(By);
            S CyBx = static_cast<S>(Cy) * static_cast<S>(Bx);
            U = static_cast<S>(CxBy - CyBx);

            S AxCy = static_cast<S>(Ax) * static_cast<S>(Cy);
            S AyCx = static_cast<S>(Ay) * static_cast<S>(Cx);
            V = static_cast<S>(AxCy - AyCx);

            S BxAy = static_cast<S>(Bx) * static_cast<S>(Ay);
            S ByAx = static_cast<S>(By) * static_cast<S>(Ax);
            W = static_cast<S>(BxAy - ByAx);
        }

        /*if (trace_options_.cull_back_face) {
        if (U < 0.0 || V < 0.0 || W < 0.0) return false;
        }
        */
        if ((U < 0.0 || V < 0.0 || W < 0.0) && (U > 0.0 || V > 0.0 || W > 0.0)) {
            return false;
        }

        S det = U + V + W;
        if (det == 0.0) return false;

        /*
        const S Az = Sz * A[kz];
        const S Bz = Sz * B[kz];
        const S Cz = Sz * C[kz];
        const S D = U * Az + V * Bz + W * Cz;

        const S rcpDet = S(1.0) / det;

        S tt = D * rcpDet;
        if (tt > (*t_inout))
        {
        return false;
        }
        */
        return true;
    }


    template<class S>
    inline MathVector3_<S> MathGeometry::closestPointOnTriangle(const MathVector3_<S> & aPoint,
                                                                const MathVector3_<S> & v0,
                                                                const MathVector3_<S> & v1,
                                                                const MathVector3_<S> & v2)
    {
        /* The Voronoi regions of the triangle, tested by dot products (Ericson, Real-Time
        Collision Detection, 5.1.5): the nearest point is a vertex, a point of an edge, or a
        point of the face, and the same products tell which. The divisions are guarded, so
        the degenerate triangles — a repeated vertex, a line, a point — fall to the region
        they collapse into rather than to a NaN. */

        const S tolerance = MathArithmetic<S>::Tolerance();

        MathVector3_<S> ab = v1 - v0;
        MathVector3_<S> ac = v2 - v0;
        MathVector3_<S> ap = aPoint - v0;

        const S d1 = ab.dot(ap);
        const S d2 = ac.dot(ap);
        if (d1 <= S(0) && d2 <= S(0))
        {
            return v0;
        }

        MathVector3_<S> bp = aPoint - v1;
        const S d3 = ab.dot(bp);
        const S d4 = ac.dot(bp);
        if (d3 >= S(0) && d4 <= d3)
        {
            return v1;
        }

        const S vc = d1 * d4 - d3 * d2;
        if (vc <= S(0) && d1 >= S(0) && d3 <= S(0))
        {
            const S span = d1 - d3;
            if (span > tolerance)
            {
                MathVector3_<S> result = ab;
                result *= (d1 / span);
                result += v0;
                return result;
            }
            return v0;
        }

        MathVector3_<S> cp = aPoint - v2;
        const S d5 = ab.dot(cp);
        const S d6 = ac.dot(cp);
        if (d6 >= S(0) && d5 <= d6)
        {
            return v2;
        }

        const S vb = d5 * d2 - d1 * d6;
        if (vb <= S(0) && d2 >= S(0) && d6 <= S(0))
        {
            const S span = d2 - d6;
            if (span > tolerance)
            {
                MathVector3_<S> result = ac;
                result *= (d2 / span);
                result += v0;
                return result;
            }
            return v0;
        }

        const S va = d3 * d6 - d5 * d4;
        if (va <= S(0) && (d4 - d3) >= S(0) && (d5 - d6) >= S(0))
        {
            const S span = (d4 - d3) + (d5 - d6);
            if (span > tolerance)
            {
                MathVector3_<S> edge = v2 - v1;
                edge *= ((d4 - d3) / span);
                edge += v1;
                return edge;
            }
            return v1;
        }

        const S denom = va + vb + vc;
        if (denom > tolerance)
        {
            const S inverse = S(1) / denom;
            MathVector3_<S> along = ac;
            along *= (vc * inverse);
            MathVector3_<S> across = ab;
            across *= (vb * inverse);
            along += across;
            along += v0;
            return along;
        }

        return v0;
    }

    template<class S>
    inline bool MathGeometry::hitsBeamCapsule(const MathVector3_<S> & axisStart,
                                              const MathVector3_<S> & axisEnd,
                                              const S & radiusAtStart,
                                              const S & radiusAtEnd,
                                              const MathVector3_<S> & v0,
                                              const MathVector3_<S> & v1,
                                              const MathVector3_<S> & v2)
    {
        const S tolerance = MathArithmetic<S>::Tolerance();

        MathVector3_<S> step = axisEnd - axisStart;
        const S axisSquaredLength = step.getSquaredNorm();

        /* A beam that has no length is a ball, the bigger of the two it wanted to be. */
        if (axisSquaredLength <= tolerance * tolerance)
        {
            const S radius = radiusAtStart > radiusAtEnd ? radiusAtStart : radiusAtEnd;
            MathVector3_<S> toNearest = closestPointOnTriangle(axisStart, v0, v1, v2);
            toNearest = axisStart - toNearest;
            return toNearest.getSquaredNorm() <= radius * radius + tolerance;
        }

        auto slackAt = [&](const S t)
        {
            MathVector3_<S> center = axisStart;
            MathVector3_<S> offset = step;
            offset *= t;
            center += offset;

            MathVector3_<S> toNearest = closestPointOnTriangle(center, v0, v1, v2);
            toNearest = center - toNearest;

            const S radius = radiusAtStart + (radiusAtEnd - radiusAtStart) * t;
            return MathArithmetic<S>::getSqrt(toNearest.getSquaredNorm()) - radius;
        };

        auto smaller = [](const S& one, const S& other)
        {
            return one < other ? one : other;
        };

        /* The slack of the ball to the triangle is convex along the axis: the ternary
        descent below shrinks the interval it lives on by a third and two at a time, and
        its least, once taken below nought, is a contact — as is any value it takes on
        the way, which is why those are returned at once. */
        S lo = S(0);
        S hi = S(1);
        S best = slackAt(lo);
        if (best <= S(0))
        {
            return true;
        }
        best = smaller(best, slackAt(hi));

        for (int iteration = 0; iteration < 128; iteration++)
        {
            /* The descent stops where the interval falls under the tolerance: the slack of
            a ball one tolerance further along the axis differs by no more than that, so the
            least the descent holds is within a tolerance of the least there is. */
            if (hi - lo <= MathArithmetic<S>::Tolerance())
            {
                break;
            }

            const S first = lo + (hi - lo) / S(3);
            const S second = hi - (hi - lo) / S(3);

            if (first <= lo || second >= hi)
            {
                break;
            }

            const S slackFirst = slackAt(first);
            if (slackFirst <= S(0))
            {
                return true;
            }
            const S slackSecond = slackAt(second);
            if (slackSecond <= S(0))
            {
                return true;
            }

            if (slackFirst < slackSecond)
            {
                hi = second;
                best = smaller(best, slackFirst);
            }
            else
            {
                lo = first;
                best = smaller(best, slackSecond);
            }
        }

        /* Two tolerances close what the descent stopped a hair short of, and round the
        float error of the whole test: contact reported a breath early misses nothing. */
        return best <= S(2) * tolerance;
    }

    template<class P, class S>
    bool  MathGeometry::isEdgeInsidePolytope(const MathVector3d& a, const MathVector3d& b, PluckerPolytope<P>* aPolytope, const MathVector3d& approximateNormal, PluckerPolyhedron<P>* polyhedron, const S & tolerance)
    {
        MathVector3d e = b;
        e -= a;
        MathVector3d e1 = MathVector3d::cross(approximateNormal, e);
        e1.normalize();
        double d = e.getNorm();
        e1 *= d;
        // Try to split the polytope by the hyperplane of the candidate edge
        bool hasPointInside1 = false;
        bool hasPointInside2 = false;

        {
            P  myHyperplane = MathGeometry::createEdgeFromPoints<P>(a, a + e1);

            for (auto v : aPolytope->getVertices())
            {
                GeometryPositionType position = MathPredicates::getVertexPlaneRelativePosition(myHyperplane,polyhedron->get(v), tolerance);
                if (position == ON_NEGATIVE_SIDE || position == ON_BOUNDARY)
                {
                    hasPointInside1 = true;
                    break;
                }

            }
        }

        {
            P  myHyperplane = MathGeometry::createEdgeFromPoints<P>(b, b + e1);

            for (auto v : aPolytope->getVertices())
            {
                GeometryPositionType position = MathPredicates::getVertexPlaneRelativePosition(myHyperplane, polyhedron->get(v), tolerance);
                if (position == ON_POSITIVE_SIDE || position == ON_BOUNDARY)
                {
                    hasPointInside2 = true;
                    break;
                }
            }
        }

        return hasPointInside1 && hasPointInside2;
    }

    namespace
    {
        typedef std::array<double, 6> CellPoint6;

        // the point (direction, location) of the space, in double, divided by its norm; false for the zero point
        template<class P>
        inline bool unitCellPoint(const P& aPoint, CellPoint6& aUnit)
        {
            const MathVector3d d = convert<MathVector3d>(aPoint.getDirection());
            const MathVector3d l = convert<MathVector3d>(aPoint.getLocation());
            aUnit = { d.x, d.y, d.z, l.x, l.y, l.z };
            double norm = 0.0;
            for (double v : aUnit) norm += v * v;
            norm = std::sqrt(norm);
            if (!(norm > 0.0)) return false;
            for (double& v : aUnit) v /= norm;
            return true;
        }
    }

    template<class P, class S>
    double MathGeometry::cellDiameter(PluckerPolytope<P>* aPolytope, PluckerPolyhedron<P>* polyhedron)
    {
        std::vector<CellPoint6> points;
        for (size_t v : aPolytope->getVertices())
        {
            CellPoint6 p;
            if (unitCellPoint(polyhedron->get(v), p)) points.push_back(p);
        }
        if (points.empty()) return -1.0;
        double best = 0.0;
        for (size_t i = 0; i < points.size(); i++)
        {
            for (size_t j = i + 1; j < points.size(); j++)
            {
                double d = 0.0;
                for (int k = 0; k < 6; k++) d += (points[i][k] - points[j][k]) * (points[i][k] - points[j][k]);
                if (d > best) best = d;
            }
        }
        return std::sqrt(best);
    }

    template<class P, class S>
    double MathGeometry::cellInradius(PluckerPolytope<P>* aPolytope, PluckerPolyhedron<P>* polyhedron, const S& tolerance, double aDiameter)
    {
        std::vector<typename PluckerPolytope<P>::CellFacet> facets;
        bool flat = false;
        aPolytope->getCellFacets(polyhedron, tolerance, facets, flat);
        if (flat) return 0.0;
        if (facets.empty()) return -1.0;

        // the centroid of the unit vertices, inside the cell: the chart through it, and the feasible start of the program
        CellPoint6 c = { 0, 0, 0, 0, 0, 0 };
        size_t count = 0;
        for (size_t v : aPolytope->getVertices())
        {
            CellPoint6 p;
            if (unitCellPoint(polyhedron->get(v), p))
            {
                for (int k = 0; k < 6; k++) c[k] += p[k];
                count++;
            }
        }
        double norm = 0.0;
        for (double v : c) norm += v * v;
        norm = std::sqrt(norm);
        if (count == 0 || !(norm > 0.0)) return -1.0;
        for (double& v : c) v /= norm;

        // an orthonormal basis of the hyperplane orthogonal to c (Gram-Schmidt on the axes, the five best kept)
        std::vector<CellPoint6> basis;
        for (int axis = 0; axis < 6 && basis.size() < 5; axis++)
        {
            CellPoint6 e = { 0, 0, 0, 0, 0, 0 };
            e[axis] = 1.0;
            auto project = [&e](const CellPoint6& u) { double d = 0; for (int k = 0; k < 6; k++) d += e[k] * u[k]; for (int k = 0; k < 6; k++) e[k] -= d * u[k]; };
            project(c);
            for (const CellPoint6& u : basis) project(u);
            double n2 = 0.0;
            for (double v : e) n2 += v * v;
            if (n2 > 1e-6)
            {
                const double n = std::sqrt(n2);
                for (double& v : e) v /= n;
                basis.push_back(e);
            }
        }
        if (basis.size() != 5) return -1.0;

        /* The facet form on a point x = (d, m): direction . m + location . d, positive away from the cell for a sign of
        one. With s = -sign, the depth of x in the facet is s (a . x). Variables u (5) and r; maximize r subject to
        r - s (a . E) u <= s (a . c) for every facet, and |u_k| <= aDiameter: every point of the cell lies within its
        diameter of the centroid, and the bound keeps the chart point close to the unit sphere, where the margin of r
        is the one read on it.*/
        const size_t n = 6;
        std::vector<std::vector<double>> A;
        std::vector<double> b;
        double r0 = 0.0;
        bool first = true;
        for (const typename PluckerPolytope<P>::CellFacet& facet : facets)
        {
            const CellPoint6 a = { facet.location.x, facet.location.y, facet.location.z, facet.direction.x, facet.direction.y, facet.direction.z };
            const double sgn = -facet.sign;
            std::vector<double> row(n, 0.0);
            for (size_t k = 0; k < 5; k++)
            {
                double ae = 0.0;
                for (int q = 0; q < 6; q++) ae += a[q] * basis[k][q];
                row[k] = -sgn * ae;
            }
            row[5] = 1.0;
            double ac = 0.0;
            for (int q = 0; q < 6; q++) ac += a[q] * c[q];
            A.push_back(row);
            b.push_back(sgn * ac);
            if (first || sgn * ac < r0) { r0 = sgn * ac; first = false; }
        }
        const double bound = aDiameter > 0.0 ? aDiameter : 1.0;
        for (size_t k = 0; k < 5; k++)
        {
            std::vector<double> plus(n, 0.0), minus(n, 0.0);
            plus[k] = 1.0;
            minus[k] = -1.0;
            A.push_back(plus); b.push_back(bound);
            A.push_back(minus); b.push_back(bound);
        }
        std::vector<double> objective(n, 0.0);
        objective[5] = 1.0;
        std::vector<double> x0(n, 0.0);
        x0[5] = r0;
        std::vector<double> x;
        if (!MathLinearProgram::maximize(objective, A, b, x0, x))
        {
            return -1.0;
        }
        // the margin of the unit point of the centre: r divided by the norm of c + E u
        CellPoint6 centre = c;
        for (size_t k = 0; k < 5; k++)
        {
            for (int q = 0; q < 6; q++) centre[q] += x[k] * basis[k][q];
        }
        double centreNorm = 0.0;
        for (double v : centre) centreNorm += v * v;
        centreNorm = std::sqrt(centreNorm);
        return centreNorm > 0.0 ? x[5] / centreNorm : -1.0;
    }

    template<class P, class S>
    bool MathGeometry::isEdgeRejectedByCell(const std::vector<P>& someGenerators, PluckerPolytope<P>* aPolytope, PluckerPolyhedron<P>* polyhedron, const S& tolerance)
    {
        if (someGenerators.empty())
        {
            return false;
        }
        std::vector<typename PluckerPolytope<P>::CellFacet> facets;
        bool flat = false;
        aPolytope->getCellFacets(polyhedron, tolerance, facets, flat);
        for (const typename PluckerPolytope<P>::CellFacet& facet : facets)
        {
            if (facet.sign == 0.0)
            {
                continue; // a plane the whole cell lies in has no side away from it
            }
            // the cell lies on the negative side when the sign is 1: the generators must all be on the positive one
            const GeometryPositionType away = facet.sign > 0.0 ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE;
            const P& plane = polyhedron->get(facet.index);
            bool allAway = true;
            for (const P& generator : someGenerators)
            {
                if (MathPredicates::getVertexPlaneRelativePosition(plane, generator, tolerance) != away)
                {
                    allAway = false;
                    break;
                }
            }
            if (allAway)
            {
                return true;
            }
        }
        return false;
    }

    template<class P, class S>
    RepresentativeLine<P> MathGeometry::verifyRepresentativeLine(const P& line, PluckerPolyhedron<P>* polyhedron, const S & tolerance, const std::vector<typename PluckerPolytope<P>::CellFacet>& facets)
    {
        RepresentativeLine<P> result;
        result.line = line;
        result.onQuadric = MathPredicates::getQuadricRelativePosition(line, tolerance) == ON_BOUNDARY;

        /* The parts of the line in double precision, and their six dimensional norm:
        the conversion to MathPlucker6d carried the same parts through. */
        const MathVector3d lineDirection = convert<MathVector3d>(line.getDirection());
        const MathVector3d lineLocation = convert<MathVector3d>(line.getLocation());
        const double norm = MathArithmetic<double>::getSqrt(lineDirection.dot(lineDirection) + lineLocation.dot(lineLocation));

        if (!(norm > 0.0)) return result;

        bool strictlyInside = true;
        bool insideOrOnBoundary = true;
        bool flat = false;
        double margin = 0.0;
        bool measured = false;

        for (size_t i = 0; i < facets.size(); i++)
        {
            const P plane = polyhedron->get(facets[i].index);

            /* The decision is taken by the predicate of the arithmetic the query runs in, so that an exact
            query decides exactly and a double precision one decides by its tolerance.*/
            const GeometryPositionType position = MathPredicates::getVertexPlaneRelativePosition(plane, line, tolerance);

            /* A plane the cell lies in has nothing to be inside of: the line has to lie in it, and no claim of an
            interior point survives it.*/
            const bool satisfied = facets[i].sign == 0.0
                ? position == ON_BOUNDARY
                : position == (facets[i].sign > 0.0 ? ON_NEGATIVE_SIDE : ON_POSITIVE_SIDE);

            if (facets[i].sign == 0.0)
            {
                strictlyInside = false;
                flat = true;
            }
            else
            {
                strictlyInside = strictlyInside && satisfied;
            }

            insideOrOnBoundary = insideOrOnBoundary && (satisfied || position == ON_BOUNDARY);

            /* The depth of the line in the facet, in the very quantity the predicate above reads: the Klein form of
            the plane and the line (P::dot, in every family). The cell lies where the plane is negative for a sign of
            one, so the depth is the opposite of the sign times the form: positive inside, negative outside (see
            cellFacetSlack). */
            const double pairing = facets[i].direction.dot(lineLocation) + facets[i].location.dot(lineDirection);

            const double slack = facets[i].sign == 0.0
                ? 0.0
                : -facets[i].sign * pairing / norm;
            if (!measured || slack < margin)
            {
                margin = slack;
                measured = true;
            }
        }

        /* A line is a certificate only of what has been checked about it: a cell that gave no facet to check
        has nothing said of the line, however boundless it looks, and is refused rather than trusted. */
        result.margin = measured ? margin : 1.0;
        result.insideCell = strictlyInside && !flat && measured;
        result.boundary = measured && !result.insideCell && insideOrOnBoundary && result.onQuadric;

        return result;
    }

    template<class P, class S>
    RepresentativeLine<P> MathGeometry::representativeLine(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron, const S & tolerance, bool optimised, HelperStatisticCollector* statistics)
    {
        // a cell asked again, unchanged, gets the line it was given (see PluckerPolytope::getCachedRepresentativeLine)
        RepresentativeLine<P> result;
        if (!polytope->getCachedRepresentativeLine(polyhedron, optimised, result))
        {
            result = computeRepresentativeLine<P, S>(polytope, polyhedron, tolerance, optimised);
            polytope->setCachedRepresentativeLine(polyhedron, optimised, result);
        }

        if (statistics != nullptr)
        {
            statistics->inc(REPRESENTATIVE_LINE_ASKED_COUNT);

            if (!result.insideCell && !result.boundary)
            {
                statistics->inc(REPRESENTATIVE_LINE_REJECTED_COUNT);
            }
            else
            {
                statistics->inc(result.direct ? REPRESENTATIVE_LINE_DIRECT_COUNT : REPRESENTATIVE_LINE_WALKED_COUNT);

                /* A cell accepted with a margin of a billionth was accepted as good as by luck, and the one it
                came from is where the next wrong answer will be looked for. */
                statistics->recordMeasure(WORST_ACCEPTED_MARGIN, result.margin);
            }
        }

        return result;
    }

    namespace
    {
        /* The distance from a point of the six dimensional space to one facet of a cell, positive for a point inside.
        The side of a point is the Klein form of the plane and the point, the predicate's (P::dot): the direction of
        the one against the location of the other. The cell lies where the form is negative for a sign of one, hence
        the opposite of the sign. The plain scalar product of the parts, which this once was, has nothing to do with
        the side: the walk then climbed a function unrelated to the cell, and hardly ever reached it.*/
        template<class P>
        inline double cellFacetSlack(const typename PluckerPolytope<P>::CellFacet& facet, const MathPlucker6d& point)
        {
            return -facet.sign * (facet.direction.dot(point.getLocation()) + facet.location.dot(point.getDirection()));
        }

        /* The gradient of the Klein form of a facet in the point, as a point of the six dimensional space: the
        location of the plane in the direction slot and its direction in the location slot, so that its scalar
        product with a point is the form (see cellFacetSlack).*/
        template<class P>
        inline MathPlucker6d cellFacetNormal(const typename PluckerPolytope<P>::CellFacet& facet)
        {
            return MathPlucker6d(facet.location.x, facet.location.y, facet.location.z,
                                 facet.direction.x, facet.direction.y, facet.direction.z);
        }

        /* The same, divided by the norm of the point: a Plucker line stands for its line whatever length it is
        given, so only such a ratio means anything.*/
        template<class P>
        inline double worstCellFacetSlack(const std::vector<typename PluckerPolytope<P>::CellFacet>& facets, const MathPlucker6d& point, double norm)
        {
            double worst = 0.0;

            for (size_t i = 0; i < facets.size(); i++)
            {
                const double slack = cellFacetSlack<P>(facets[i], point) / norm;
                if (i == 0 || slack < worst) worst = slack;
            }

            return worst;
        }

        /* Put a point back onto the quadric, and onto the sphere of a chosen radius: the Plucker correction lands
        on the quadric, and rescaling it cannot leave the quadric because its equation is homogeneous.*/
        inline MathPlucker6d retractToQuadric(const MathPlucker6d& point, double radius)
        {
            const MathPlucker6d corrected = MathGeometry::getProjectionOnQuadric<MathPlucker6d, double>(point);
            const double norm = MathArithmetic<double>::getSqrt(corrected.scalarDot(corrected));

            if (!(norm > 0.0)) return corrected;

            return corrected * (radius / norm);
        }

        /* Bring a point back into the planes the whole cell lies in, then onto the quadric and onto the sphere. The
        two do not commute, so this is one step of alternating projections rather than a solution: what the point is
        worth is decided by the check that follows it. */
        inline MathPlucker6d retractToWalls(const MathPlucker6d& point, const std::vector<MathPlucker6d>& walls, double radius)
        {
            MathPlucker6d y = point;

            for (size_t i = 0; i < walls.size(); i++)
            {
                y -= walls[i] * (y.scalarDot(walls[i]) / walls[i].scalarDot(walls[i]));
            }

            return retractToQuadric(y, radius);
        }

        /* A point of the quadric strictly inside a cell, by construction. The center is strictly inside the cell: when
        the cell has a point m on the other side of the quadric, the segment from the center to m crosses the quadric at
        a point that is strictly inside too, by convexity. The points tried are the vertices of the cell, and on an edge
        whose ends are on the same side, the point where the quadratic form is extremal. The crossing deepest in the
        facets is taken. False when no such point is on the other side: the cell only touches the quadric, if at all.*/
        template<class P>
        bool findLineTowardsFarSide(const PluckerPolytope<P>* polytope, const PluckerPolyhedron<P>* polyhedron, const MathPlucker6d& center,
                                    const std::vector<typename PluckerPolytope<P>::CellFacet>& facets, MathPlucker6d& result)
        {
            const double centerForm = center.dot(center);
            double bestMargin = 0.0;
            bool found = false;

            auto tryPoint = [&](const MathPlucker6d& m)
            {
                const double farForm = m.dot(m);
                if (!(centerForm * farForm < 0.0)) return;

                /* The form on center + t (m - center) is a t^2 + 2 b t + centerForm, of opposite signs at nought and
                one: a single root between them. The two roots are centerForm / w and w / a, w without cancellation.*/
                const double mixed = center.dot(m);
                const double a = centerForm - 2.0 * mixed + farForm;
                const double b = mixed - centerForm;
                const double root = MathArithmetic<double>::getSqrt(std::max(0.0, b * b - a * centerForm));
                const double w = b < 0.0 ? root - b : -root - b;
                double t = centerForm / w;
                if (!(t >= 0.0 && t <= 1.0)) t = w / a;
                if (!(t >= 0.0 && t <= 1.0)) return;

                const MathPlucker6d candidate = center * (1.0 - t) + m * t;
                const double norm = MathArithmetic<double>::getSqrt(candidate.scalarDot(candidate));
                if (!(norm > 0.0)) return;

                const double margin = worstCellFacetSlack<P>(facets, candidate, norm);
                if (!found || margin > bestMargin)
                {
                    found = true;
                    bestMargin = margin;
                    result = candidate;
                }
            };

            for (size_t vertex : polytope->getVertices())
            {
                tryPoint(polyhedron->getApproximation(vertex));
            }

            for (const std::pair<size_t, size_t>& edge : polytope->getEdges())
            {
                const MathPlucker6d v1 = polyhedron->getApproximation(edge.first);
                const MathPlucker6d v2 = polyhedron->getApproximation(edge.second);
                const double form1 = v1.dot(v1);
                const double form2 = v2.dot(v2);

                // an edge with its ends on both sides has a vertex on the other side, tried above
                if (!(form1 * form2 > 0.0)) continue;

                const double mixed = v1.dot(v2);
                const double a = form1 - 2.0 * mixed + form2;
                const double t = a != 0.0 ? (form1 - mixed) / a : 0.0;
                if (t > 0.0 && t < 1.0) tryPoint(v1 * (1.0 - t) + v2 * t);
            }

            return found;
        }
    }

    template<class P, class S>
    RepresentativeLine<P> MathGeometry::computeRepresentativeLine(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron, const S & tolerance, bool optimised)
    {
        if constexpr (MathPluckerCellTraits<P>::cAllLinesReal)
        {
            /* The family knows no second step, for it has no first step to recover
            from: the gravity center of the rays of the cell is itself a ray, every
            ray of the family being on the quadric, and the cell, a convex polygon on
            the flat screen of the family, contains its own center. What remains to be
            said is how deep it lies in the facets, which is the verification's, and
            the walk the general space takes to reach a line the projection missed has
            nowhere to go from a line already within. */
            (void)optimised;

            P myGravityCenter = P::Zero();
            auto myVertices = polytope->getVertices();

            for (auto iter = myVertices.begin(); iter != myVertices.end(); iter++)
            {
                myGravityCenter += polyhedron->get(*iter);
            }

            std::vector<typename PluckerPolytope<P>::CellFacet> facets;
            bool flat = false;
            polytope->getCellFacets(polyhedron, tolerance, facets, flat);

            RepresentativeLine<P> result = verifyRepresentativeLine<P, S>(myGravityCenter, polyhedron, tolerance, facets);
            result.direct = true;

            return result;
        }
        else
        {

        /* First step, the procedure the search did for years: the gravity center of the polytope projected onto the
        Plucker quadric. It is not formally correct from a mathematical point of view: the gravity center in Plucker
        space does not correspond to a real line in 3D since it does not belong to the Plucker quadric. However, it
        works well in practice to find an average polytope representative line, and it is checked here rather than
        taken as it was.*/
        P myGravityCenterImaginary = P::Zero();
        auto myVertices = polytope->getVertices();

        if constexpr (MathSoSSupported<P, S>::value)
        {
            /* An exact arithmetic: the deep vertices carry thousands of bits, and their exact sum, every one of its
            products after, costs far more than a candidate is worth. The center is summed from the double
            approximations and taken back exactly: the line it gives is still checked exactly in the cell below.*/
            MathPlucker6d myCenter = MathPlucker6d::Zero();
            for (auto iter = myVertices.begin(); iter != myVertices.end(); iter++)
            {
                myCenter += polyhedron->getApproximation(*iter);
            }
            myGravityCenterImaginary = convert<P>(myCenter);
        }
        else
        {
            for (auto iter = myVertices.begin(); iter != myVertices.end(); iter++)
            {
                size_t v = *iter;
                myGravityCenterImaginary += polyhedron->get(v);
            }
            // the mean, not the sum: the tolerances are for points of the size of the vertices
            if (!myVertices.empty())
            {
                myGravityCenterImaginary = myGravityCenterImaginary * (S(1.0) / S(double(myVertices.size())));
            }
        }

        /* The facets describe the cell the line is checked in: they are read once here, and the same list goes
        to the verification and, should it come to it, to the walk.*/
        std::vector<typename PluckerPolytope<P>::CellFacet> facets;
        bool flat = false;
        polytope->getCellFacets(polyhedron, tolerance, facets, flat);

        /* In an exact arithmetic, the projection is made in double (a square root has no exact value) and the line is
        built again exactly real, and in the planes a flat cell lies in (see toRealLineIn): it is checked exactly in the
        cell below. */
        P myGravityCenterReal = P::Zero();
        if constexpr (MathIsExact<S>::value && std::is_same<P, MathPlucker6<S>>::value)
        {
            /* The sum of the vertices, exactly: when it is a real line already, it is taken as it is. It is the case of
            the flat cells, every line of which passes through a point (a point source, a vertex of the scene): any
            combination of them passes through it too, and a line rebuilt from double coordinates would miss the point. */
            P myExactCenter = P::Zero();
            bool canBeReal = true;
            if constexpr (MathHasSignFilter<S>::value)
            {
                /* The sum in double is off by the rounding of its terms: a product far above what this makes is not zero, and
                the exact sum is left alone (see MathSignFilter for the bound of a product). */
                const MathPlucker6d center = convert<MathPlucker6d>(myGravityCenterImaginary);
                double size = 0.0;
                for (auto iter = myVertices.begin(); iter != myVertices.end(); iter++)
                {
                    const MathPlucker6d& x = polyhedron->getApproximation(*iter);
                    size += std::fabs(x.getDirection().x) + std::fabs(x.getDirection().y) + std::fabs(x.getDirection().z)
                          + std::fabs(x.getLocation().x) + std::fabs(x.getLocation().y) + std::fabs(x.getLocation().z);
                }
                const double bound = 1.0e-15 * double(myVertices.size() + 16) * size * size + 1.0e-250;
                canBeReal = !(std::fabs(center.dot(center)) > bound); // true when the values are no numbers
            }
            if (canBeReal)
            {
                for (auto iter = myVertices.begin(); iter != myVertices.end(); iter++)
                {
                    myExactCenter += polyhedron->get(*iter);
                }
            }
            if (canBeReal && getExactSign(myExactCenter.dot(myExactCenter)) == 0 && !myExactCenter.isZero(S(0.0)))
            {
                myGravityCenterReal = myExactCenter;
            }
            else
            {
                myGravityCenterReal = toRealLineIn<P, S>(getProjectionOnQuadric<MathPlucker6d, double>(convert<MathPlucker6d>(myGravityCenterImaginary)), polyhedron, facets);
            }
        }
        else
        {
            myGravityCenterReal = getProjectionOnQuadric<P, S>(myGravityCenterImaginary);
        }
        V_ASSERT(MathPredicates::getQuadricRelativePosition(myGravityCenterReal, tolerance) == ON_BOUNDARY);

        RepresentativeLine<P> result = verifyRepresentativeLine<P, S>(myGravityCenterReal, polyhedron, tolerance, facets);
        result.direct = true;

        /* A valid line, or a query that did not ask for the optimised procedure, stops here: the two steps answer
        the same thing, which is what the direct flag tells of.*/
        if (!optimised || result.insideCell)
        {
            return result;
        }

        /* Second step, the walk. It starts where the first step lands, and it is held to the sphere the gravity
        center of the polytope lies on: a sphere is the simplest gauge that meets each line of the cell once. A
        cell the gravity center does not answer goes on taking the line the walk gives, or the best it could
        reach, whether or not it lies in the cell.*/
        const MathPlucker6d start = convert<MathPlucker6d>(myGravityCenterImaginary);
        const double radius = MathArithmetic<double>::getSqrt(start.scalarDot(start));

        if (!(radius > 0.0) || facets.empty())
        {
            /* Nothing to walk on, or nowhere to walk to: the line of the first step is kept as it was checked.*/
            return result;
        }

        MathPlucker6d x = retractToQuadric(start, radius);

        /* The planes the whole cell lies in are equalities the line has to stay in, so the walk is held in their
        intersection as well as on the quadric.*/
        std::vector<MathPlucker6d> walls;

        for (size_t i = 0; i < facets.size(); i++)
        {
            if (facets[i].sign != 0.0) continue;

            // the plane as the normal of its Klein form, so that the scalar products below project onto it
            MathPlucker6d wall = cellFacetNormal<P>(facets[i]);

            for (size_t j = 0; j < walls.size(); j++)
            {
                wall -= walls[j] * (wall.scalarDot(walls[j]) / walls[j].scalarDot(walls[j]));
            }

            if (MathArithmetic<double>::getSqrt(wall.scalarDot(wall)) > 1e-12) walls.push_back(wall);
        }

        x = retractToWalls(x, walls, radius);

        const size_t cIterationCount = 64;
        const double cActiveBand = 1e-6;
        double step = 0.25 * radius;

        for (size_t iteration = 0; iteration < cIterationCount; iteration++)
        {
            const double worst = worstCellFacetSlack<P>(facets, x, radius);

            /* Move away from the facets within a band of the worst, all of them together: following the worst one
            alone walks to the middle of the next and gets no further.*/
            // the sum of the signed normals of the active facets: the slack of each one grows against its normal
            MathPlucker6d sum = MathPlucker6d::Zero();
            size_t active = 0;

            for (size_t i = 0; i < facets.size(); i++)
            {
                if (cellFacetSlack<P>(facets[i], x) / radius > worst + cActiveBand) continue;

                sum += cellFacetNormal<P>(facets[i]) * facets[i].sign;
                active++;
            }

            if (active == 0) break;

            /* Away from the facets, laid into the tangent space of the two surfaces the line has to stay on. The
            normals of those two are orthogonal to one another on the quadric, so taking each out in turn is the
            whole of the projection.*/
            const double scale = -1.0 / (double)active;
            MathPlucker6d d = sum * scale;

            d -= x * (d.scalarDot(x) / x.scalarDot(x));

            const MathPlucker6d gradient = x.quadricGradient();
            d -= gradient * (d.scalarDot(gradient) / gradient.scalarDot(gradient));

            for (size_t i = 0; i < walls.size(); i++)
            {
                d -= walls[i] * (d.scalarDot(walls[i]) / walls[i].scalarDot(walls[i]));
            }

            if (!(MathArithmetic<double>::getSqrt(d.scalarDot(d)) > 1e-15 * radius)) break;

            bool moved = false;

            for (size_t attempt = 0; attempt < 4 && !moved; attempt++)
            {
                const MathPlucker6d candidate = retractToWalls(x + d * step, walls, radius);

                if (worstCellFacetSlack<P>(facets, candidate, radius) > worst + 1e-12)
                {
                    x = candidate;
                    step *= 1.5;
                    moved = true;
                }
                else
                {
                    step *= 0.3;
                }
            }

            if (!moved) break;
        }

        /* The walk took over where the first step failed, so the two steps do not answer the same thing here: the
        direct flag tells the statistics that only the second one can be taken for the cell.*/
        RepresentativeLine<P> walked = verifyRepresentativeLine<P, S>(toRealLineIn<P, S>(x, polyhedron, facets), polyhedron, tolerance, facets);
        walked.direct = false;

        if (walked.insideCell) return walked;

        /* The walk is local, and may stop where several facets meet: a line is then built from the gravity center and the
        points of the cell on the other side of the quadric (see findLineTowardsFarSide). One that nearly lies on a facet
        is left out: its cast, in floats, could answer for the neighbours of the cell (see cGrazingMargin).*/
        MathPlucker6d crossing;
        if (!flat && findLineTowardsFarSide<P>(polytope, polyhedron, start, facets, crossing))
        {
            RepresentativeLine<P> constructed = verifyRepresentativeLine<P, S>(toRealLineIn<P, S>(crossing, polyhedron, facets), polyhedron, tolerance, facets);
            constructed.direct = false;
            constructed.constructed = true;

            if (constructed.insideCell && constructed.margin >= cGrazingMargin) return constructed;
        }

        /* The walk could not do better than the first step: where that step certified its line, it stands as the
        answer. It is the only line of the cell that is neither outside of it nor lying on its own walls, and a line
        lying on a wall grazes the silhouette edge it belongs to, which a cast against the scene reads as a hit.*/
        if (result.boundary) return result;

        /* Nothing strictly inside was reached, and the gravity center was not certified either, which is what a
        thin cell, or one flattened against one of its planes, has to answer. The extremal stabbing lines of the
        cell lie on the quadric and in the closed cell by construction, so the best of them goes instead: it
        certifies as much as a line on the boundary can.*/
        RepresentativeLine<P> best = walked;

        for (size_t i = 0; i < polytope->getExtremalStabbingLinesCount(); i++)
        {
            // an extremal stabbing line comes from a square root: in an exact arithmetic it is made real first (see toRealLine)
            P line = polytope->getExtremalStabbingLine(i);
            if constexpr (MathIsExact<S>::value && std::is_same<P, MathPlucker6<S>>::value)
            {
                line = toRealLineIn<P, S>(convert<MathPlucker6d>(line), polyhedron, facets);
            }
            const RepresentativeLine<P> candidate = verifyRepresentativeLine<P, S>(line, polyhedron, tolerance, facets);

            if (candidate.onQuadric && candidate.margin > best.margin) best = candidate;
        }

        return best.boundary ? best : walked;
        }
    }

    inline void MathGeometry::computeRayParameters(const GeometryRay & aRay, double& Sx, double& Sy, double& Sz, int& kx, int& ky, int& kz)
    {
        const MathVector3f& myDirection = aRay.getDirection();

        kz = 0;
        double absDir = fabs(myDirection[0]);
        if (absDir < fabs(myDirection[1]))
        {
            kz = 1;
            absDir = fabs(myDirection[1]);
        }
        if (absDir < fabs(myDirection[2]))
        {
            kz = 2;
            absDir = fabs(myDirection[2]);
        }

        kx = kz + 1;
        if (kx == 3) kx = 0;
        ky = kx + 1;
        if (ky == 3) ky = 0;

        // Swap kx and ky dimention to preserve widing direction of triangles.
        if (myDirection[kz] < 0.0f) std::swap(kx, ky);

        // Claculate shear constants.
        Sx = myDirection[kx] / myDirection[kz];
        Sy = myDirection[ky] / myDirection[kz];
        Sz = 1.0f / myDirection[kz];
    }

    inline bool MathGeometry::hitsBoundingBox(const GeometryRay & aRay, const GeometryAABBf & boundingBox)
    {
        MathVector3f myBoxHalfSize = (boundingBox.getMax() - boundingBox.getMin()) * 0.5f;
        MathVector3f myBoxCenter = boundingBox.getMin() + myBoxHalfSize;

        float fWdU[3], fAWdU[3], fDdU[3], fADdU[3], fAWxDdU[3], fRhs;

        MathVector3f kDiff = aRay.getStart() - myBoxCenter;

        fWdU[0] = aRay.getDirection().x;
        fAWdU[0] = std::fabs(fWdU[0]);
        fDdU[0] = kDiff.x;
        fADdU[0] = std::fabs(fDdU[0]);
        if (fADdU[0] > myBoxHalfSize.x && fDdU[0] * fWdU[0] >= 0.0f)
            return false;

        fWdU[1] = aRay.getDirection().y;
        fAWdU[1] = std::fabs(fWdU[1]);
        fDdU[1] = kDiff.y;
        fADdU[1] = std::fabs(fDdU[1]);
        if (fADdU[1] > myBoxHalfSize.y && fDdU[1] * fWdU[1] >= 0.0f)
            return false;

        fWdU[2] = aRay.getDirection().z;
        fAWdU[2] = std::fabs(fWdU[2]);
        fDdU[2] = kDiff.z;
        fADdU[2] = std::fabs(fDdU[2]);
        if (fADdU[2] > myBoxHalfSize.z && fDdU[2] * fWdU[2] >= 0.0f)
            return false;

        MathVector3f kWxD = MathVector3f::cross(aRay.getDirection(), kDiff);

        fAWxDdU[0] = std::fabs(kWxD.x);
        fRhs = myBoxHalfSize.y * fAWdU[2] + myBoxHalfSize.z * fAWdU[1];
        if (fAWxDdU[0] > fRhs)
            return false;

        fAWxDdU[1] = std::fabs(kWxD.y);
        fRhs = myBoxHalfSize.x * fAWdU[2] + myBoxHalfSize.z * fAWdU[0];
        if (fAWxDdU[1] > fRhs)
            return false;

        fAWxDdU[2] = std::fabs(kWxD.z);
        fRhs = myBoxHalfSize.x * fAWdU[1] + myBoxHalfSize.y * fAWdU[0];
        if (fAWxDdU[2] > fRhs)
            return false;

        return true;
    }

    inline MathVector3_<double> MathGeometry::getPlaneIntersectionWithEdge(const MathVector3_<double> & myV1, const MathVector3_<double> & myV2, const MathPlane3_<double> & aPlane)
    {
        double offset1 = aPlane.dot(myV1);
        double offset2 = aPlane.dot(myV2);

        return interpolate<MathVector3d, double>(offset1, offset2, myV1, myV2, MathArithmetic<double>::Tolerance());
    }

    inline bool MathGeometry::hasVertexOutsidePlane(const MathPlane3d & plane, SilhouetteMeshFace * face)
    {
        for (int i = 0; i < face->getVertexCount(); i++)
        {
            if (std::fabs(plane.dot(convert<MathVector3d>(face->getVertex(i)))) >= MathArithmetic<double>::Tolerance())
            {
                return true;
            }
        }

        return false;
    }

    template<class P, class S>
    inline P MathGeometry::getProjectionOnQuadric(const P& line)
    {
        const MathVector3_<S>& a = line.getDirection();
        const MathVector3_<S>& b = line.getLocation();
        S p = a.dot(b);
        S q = a.getSquaredNorm() + b.getSquaredNorm();

        S mu = 2 * p / ( q+ MathArithmetic<S>::getSqrt(q*q-4*p*p));

        const MathVector3_<S> direction = a - b * mu;
        const MathVector3_<S> location = b - a * mu;
        return P(direction.x, direction.y, direction.z, location.x, location.y, location.z);
    }

    /** @brief Return the closest Plucker point on the Plucker quadric
        Solve the Plucker correction problem as described in the paper
        "Plücker Correction Problem: Analysis and Improvements in Efficiency"*/
    template<class P, class S>
    inline P MathGeometry::getClosestQuadricPoint(const P& line)
    {
        const MathVector3_<S>& a = line.getDirection();
        const MathVector3_<S>& b = line.getLocation();
        const S a1 = a.x, a2 = a.y, a3 = a.z;
        const S b1 = b.x,  b2 = b.y, b3 = b.z;

        const S p = a1*b1 + a2*b2 + a3*b3;
        const S q = a1*a1 + a2*a2 + a3*a3 + b1*b1 + b2*b2 + b3*b3;
        const S mu = 2*p/(q+MathArithmetic<S>::getSqrt(q*q-4*p*p));
        const S u_ = 1/(1-mu*mu);

        const S x1 = (a1-mu*b1)*u_, x2 = (a2-mu*b2)*u_, x3 = (a3-mu*b3)*u_;
        const S y1 = (b1-mu*a1)*u_, y2 = (b2-mu*a2)*u_, y3 = (b3-mu*a3)*u_;

        return P(x1, x2, x3, y1, y2, y3);
    }

    template<class S>
    inline bool isBoxInsideConvexHull(const MathVector3_<S>& AABBMin, const MathVector3_<S>& AABBMax, const std::vector<MathPlane3_<S> >& convexHullPlanes)
    {
            for (const auto& plane: convexHullPlanes)
            {
                double d = std::max(AABBMin.x * plane.getNormal().x, AABBMax.x * plane.getNormal().x)
                         + std::max(AABBMin.y * plane.getNormal().y, AABBMax.y * plane.getNormal().y)
                         + std::max(AABBMin.z * plane.getNormal().z, AABBMax.z * plane.getNormal().z)
                         + plane.d;

                if (d>0)  return false;
            }
            return true;
    }


    inline void GeometryConvexPolygon::computePlane()
    {
        mPlane = MathGeometry::computePlane(*this);
    }

    inline void GeometryRay::initialize(const MathVector3f & aStart, const MathVector3f & aDirection)
    {
        mStart = aStart;
        mDirection = aDirection;

        MathGeometry::computeRayParameters(*this, Sx, Sy, Sz, kx, ky, kz);
    }

    template<>
    inline bool MathGeometry::getPlaneIntersection<float>(const MathPlane3f & plane, const MathVector3f & aBegin, const MathVector3f & aDirection, MathVector3f & anIntersection, double tolerance)
    {
        MathVector3d myIntersection;
        bool result = MathGeometry::getPlaneIntersection<double>(convert<MathPlane3d>(plane),
                                                                 convert<MathVector3d>(aBegin),
                                                                 convert<MathVector3d>(aDirection),
                                                                 myIntersection,
                                                                tolerance);
        anIntersection = convert<MathVector3f>(myIntersection);
        return result;
    }

    inline MathVector3d MathGeometry::uniformSampleTriangle(const MathVector2d& u) 
    {
        double b0, b1;
        if (u.x < u.y) 
        {
            b0 = u.x / 2;
            b1 = u.y - b0;
        } 
        else 
        {
            b1 = u.y / 2;
            b0 = u.x - b1;
        }
        return MathVector3d(b0, b1, 1 - b0 - b1);
    }

    inline MathVector3d MathGeometry::cosineSampleHemisphere(const MathVector2d& u)
    {
        const double r = sqrt(u.x);
        const double theta = 2 * M_PI * u.y;
 
        const double x = r * cos(theta);
        const double y = r * sin(theta);
 
        return MathVector3d(x, y, sqrt(std::max(0.0, 1. - u.x)));
    }
    inline MathVector3d MathGeometry::cartesianToSpherical(const MathVector3d& cartesian, bool computeLength)
    {
        double theta = atan2(cartesian.y, cartesian. x);
        double phi = acos(cartesian.z);
        double r = 1;
        if (computeLength)
        {
            r = cartesian.getNorm();
        }

        return MathVector3d(r,theta,phi);
    }
    
    inline MathVector3d MathGeometry::sphericalToCartesian(const MathVector3d& spherical)
    {
        double sinPhi = sin(spherical.z);
        double cosPhi = cos(spherical.z);
        double sinTheta = sin(spherical.y);
        double cosTheta = cos(spherical.y);
        double r = spherical.z;

        
        return MathVector3d(r * cosTheta * sinPhi, r * sinTheta * sinPhi, r * cosPhi);
    }

    inline double MathGeometry::getTriangleFanAreas(const GeometryConvexPolygon& aPolygon, std::vector<double>& triangleFanAreas)
    {
        double totalArea = 0.0;    
        const MathVector3d& v0 = aPolygon.getVertex(0);
        
        MathVector3d myNormal;
        for (size_t i = 1; i < aPolygon.getVertexCount()-1;i++)
        {
            MathVector3d myEdge0(aPolygon.getVertex(i),v0);
            MathVector3d myEdge1(aPolygon.getVertex(i+1),v0);
            myNormal = MathVector3d::cross(myEdge0,myEdge1);
            double triangleArea = myNormal.getNorm();
            totalArea += triangleArea;
            triangleFanAreas.push_back(triangleArea);
        }

        return totalArea;
    }

    inline void MathGeometry::computeCumulativeProbabilityLookupTable(size_t lookupSize, const std::vector<double>& distribution, std::vector<int>& loopkupTable)
    {
        if (distribution.empty())
        {
            return;
        }
        double distributionSum = 0;
        
        for (auto p : distribution)
        {
            distributionSum += p;
        }
        const double increment = 1.0 / (double)lookupSize;
        double currentIndex = 0;
        double cumulatedProbability = 0;
        double cumulatedProbabilityEndOfInterval = distribution[0];
        loopkupTable.resize(lookupSize);
        
        for (size_t i = 0; i < lookupSize; i++)
        {
            if (cumulatedProbability > cumulatedProbabilityEndOfInterval)
            {
                currentIndex++;
                cumulatedProbabilityEndOfInterval += distribution[currentIndex];
            }
           loopkupTable[i] = currentIndex;
           cumulatedProbability += (increment * distributionSum);         
        }
    }

    inline void MathGeometry::getTangentBasis(const MathVector3d& aUnitVector, MathVector3d& u, MathVector3d& v )
    {
    //    V_ASSERT(MathArithmetic<double>::getAbs(aUnitVector.getSquaredNorm() - 1.0) < MathArithmetic<double>::Tolerance );
        MathVector3d av(MathArithmetic<double>::getAbs(aUnitVector.x),MathArithmetic<double>::getAbs(aUnitVector.y),MathArithmetic<double>::getAbs(aUnitVector.z) );
        
        MathVector3d mainAxis;
        if (av.x >= av.z && av.x >= av.y)
        {
            mainAxis.x = 0; mainAxis.y = 1;mainAxis.z = 0;
        }
        else if (av.y >= av.x && av.y >= av.z)
        {
            mainAxis.x = 0; mainAxis.y = 0;mainAxis.z = 1;
        }
        else
        {   
            V_ASSERT(av.z >= av.x && av.z >= av.x);
            
            mainAxis.x = 1; mainAxis.y = 0;mainAxis.z = 0;
        }
        
        u = MathVector3d::cross(aUnitVector, mainAxis);
        u.normalize();

        v = MathVector3d::cross(aUnitVector,u);
        v.normalize();        

        V_TRACE("n:" << aUnitVector <<  "main:" << mainAxis  << "; u: " << u << "; v: " << v);
    }

    inline double MathGeometry::getZValueForConfidenceLevel(double confidenceLevel, double precision)
    {
        V_ASSERT(confidenceLevel >=0 && confidenceLevel <=1);
        V_ASSERT(precision >=0 && precision <=0.1);

        double zValue = -8;
        double area = 0;
        double constant = 1.0 / sqrt(M_PI*2);
        double expectedArea = 1.0 - confidenceLevel;
        expectedArea *= 0.5;
        expectedArea = 1.0 - expectedArea;
        while (area < expectedArea)
        {
            double normalValue = constant * exp(-zValue * zValue * 0.5);
            area += normalValue * precision;            
            zValue += precision;
        }
        
        return zValue;
    }
}
