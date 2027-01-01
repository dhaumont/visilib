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

#include <sstream>
#include <string>
#include <iostream>
#include <cmath>
#include <algorithm>
#include <limits>
#include <map>
#include <random>

/* The umbrella first, as every consumer of the library takes it: the headers of the
space are caught in a circle of includes otherwise. */
#include "visilib.h"
#include "visibility_exact_query.h"

#include "math_combinatorial.h"
#include "math_conic_2.h"
#include "math_frame_3.h"
#include "math_polynomial.h"
#include "math_integer_predicates.h"
#include "math_plucker_normalization.h"
#include "math_sos.h"
#include "shadow_containment.h"
#include "visibility_occluder_ordering.h"
#include "visibility_large_occluders.h"
#include "visibility_line_measure.h"
#include "visibility_split_tree.h"
#include <array>

#include "math_plucker_parallel_6.h"
#include "plucker_polytope_builder.h"
#include "plucker_polytope_splitter.h"
#include "helper_index_table.h"
#include "silhouette_line_table.h"
#include "silhouette_edge_chains.h"

#ifdef ENABLE_GMP
#include "math_gmp_rational.h"
#include "math_gmp_float.h"
#endif
#ifdef ENABLE_MPFR
#include "math_mpfr.h"
#ifdef ENABLE_CDDLIB
#include "cddlib_polyhedron.h"
#endif
#endif

using namespace visilib;

bool MathCombinatorialTest(std::string& )
{
	{//MathCombinatorial::hasFacet
		if (MathCombinatorial::hasFacet(std::vector<size_t>(), 1))
			{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

		if (MathCombinatorial::hasFacet(std::vector<size_t>{ 1, 2, 3, 4 }, 0))
			{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

		for (size_t i = 1; i <= 6; i++)
		{
			if (!MathCombinatorial::hasFacet(std::vector<size_t>{ 1, 2, 3, 4, 5, 6 }, i))
				{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}
		}
	}

	{//MathCombinatorial::haveAtLeastNCommonFacets
		for (size_t i = 0; i < 5; i++)
		{
			if (MathCombinatorial::haveAtLeastNCommonFacets(std::vector<size_t>{1, 2, 3}, std::vector<size_t>{1, 2, 3}, i) != (i <= 3))
				{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

			if (MathCombinatorial::haveAtLeastNCommonFacets(std::vector<size_t>{1, 2, 3, 4, 5, 6}, std::vector<size_t>{1, 2, 3}, i) != (i <= 3))
				{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

			if (MathCombinatorial::haveAtLeastNCommonFacets(std::vector<size_t>{1, 2, 3}, std::vector<size_t>{4, 5, 6, 7, 8, 9 }, i) != (i <= 0))
				{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

			if (MathCombinatorial::haveAtLeastNCommonFacets(std::vector<size_t>{1, 6, 9, 12, 15, 24, 31}, std::vector<size_t>{6, 8, 10, 22, 24, 25, 31, 32, 33 }, i) != (i <= 3))
				{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

			if (MathCombinatorial::haveAtLeastNCommonFacets(std::vector<size_t>{1, 12, 13, 14, 15, 16}, std::vector<size_t>{1, 2, 3, 4, 5, 6, 7, 16  }, i) != (i <= 2))
				{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

			if (MathCombinatorial::haveAtLeastNCommonFacets(std::vector<size_t>{5, 10, 15, 20, 25, 30}, std::vector<size_t>{11, 12, 13, 14, 15, 16, 17, 18,19  }, i) != (i <= 1))
				{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

			if (MathCombinatorial::haveAtLeastNCommonFacets(std::vector<size_t>{1, 1, 1, 1}, std::vector<size_t>{1, 1, 1, 1, 1, 1 }, i) != (i <= 4))
				{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

			if (MathCombinatorial::haveAtLeastNCommonFacets(std::vector<size_t>{}, std::vector<size_t>{1, 2, 3, 4 }, i) != (i <= 0))
				{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

			if (MathCombinatorial::haveAtLeastNCommonFacets(std::vector<size_t>{1, 2, 3, 4}, std::vector<size_t>{}, i) != (i <= 0))
				{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

			if (MathCombinatorial::haveAtLeastNCommonFacets(std::vector<size_t>{}, std::vector<size_t>{}, i) != (i <= 0))
				{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}
		}
	}

	{//MathCombinatorial::initFacets
		std::vector<size_t> result;
		MathCombinatorial::initFacets(std::vector<size_t>{1, 2, 3}, std::vector<size_t>{1, 2, 3}, 4, result);
		if (result != std::vector<size_t>{ 1, 2, 3, 4 })
			{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

		MathCombinatorial::initFacets(std::vector<size_t>{1, 2, 3}, std::vector<size_t>{1, 2, 3, 4, 5, 6, 7}, 8, result);
		if (result != std::vector<size_t>{ 1, 2, 3, 8 })
			{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

		MathCombinatorial::initFacets(std::vector<size_t>{1, 2, 3, 4, 5, 6, 7}, std::vector<size_t>{1, 2, 3}, 8, result);
		if (result != std::vector<size_t>{ 1, 2, 3, 8 })
			{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

		MathCombinatorial::initFacets(std::vector<size_t>{1, 2, 3, 4, 5, 6}, std::vector<size_t>{2, 4, 6, 8, 10}, 11, result);
		if (result != std::vector<size_t>{ 2, 4, 6, 11 })
			{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}

		MathCombinatorial::initFacets(std::vector<size_t>{1, 2, 3, 4, 5, 6}, std::vector<size_t>{1, 2, 3, 4, 5, 6}, 7, result);
		if (result != std::vector<size_t>{ 1, 2, 3, 4, 5, 6, 7 })
			{ std::cout << "Error in line " <<  __LINE__ -1 << std::endl; return false;}
	}


    std::cout << "MathCombinatorialTest SUCCESS" << std::endl;

	return true;
}

namespace
{
    /* The vectors of the checks are all of integer, or half, coordinates: the moments,
    the projections and the Klein products stay exact whatever the arithmetic, so the
    same expected values hold for double, float and the exact types alike. The square
    rooted checks, normalization and distance, ask of the wrapper arithmetics what
    they do not promise, and are left to the floating ones. */

    template<class S>
    MathVector3_<S> v3(double x, double y, double z)
    {
        return convert<MathVector3_<S>>(MathVector3d(x, y, z));
    }

    bool fail(const int line)
    {
        std::cout << "Error in line " << line << std::endl;
        return false;
    }

    template<class S>
    bool isNought(const S& value, const S& tolerance)
    {
        return MathArithmetic<S>::getAbs(value) <= tolerance;
    }

    /* The exact arithmetics compare with < and <= only, so equality is asked as the
    vanishing of a difference; the data of the checks being exact, a nought
    difference is a nought difference whatever the model. */
    template<class S>
    bool sameVector(const MathVector3_<S>& a, const MathVector3_<S>& b, const S& tolerance)
    {
        return MathVector3_<S>(a - b).isZero(tolerance);
    }

    template<class P, class S>
    bool checkParallelAlgebra(bool checkSqrt)
    {
        const S tolerance = MathArithmetic<S>::Tolerance();

        const MathVector3_<S> dx = v3<S>(1, 0, 0);

        // The rays of the family, along x, through three points.
        const P ray1(dx, v3<S>(2, 3, 5));
        const P ray2(dx, v3<S>(2, -1, 4));
        const P ray3(dx, v3<S>(2, 7, 0));

        // The moment is the cross product, the screen point recovers the projected point,
        // and the quadric is identically nought.
        if (!sameVector(ray1.getLocation(), v3<S>(0, 5, -3), tolerance)) return fail(__LINE__);
        if (!sameVector(ray1.getScreenPoint(), v3<S>(0, 3, 5), tolerance)) return fail(__LINE__);
        if (!isNought(ray1.getQuadric(), tolerance)) return fail(__LINE__);

        // An edge carried by the class: its plane against the rays of the family.
        const P edge = P::throughEdge(v3<S>(0, 1, 1), v3<S>(0, -1, 1));
        const P skewRay(dx, v3<S>(0, 0, 2));
        const P meetRay(dx, v3<S>(0, 0, 1));

        if (!isNought(edge.getQuadric(), tolerance)) return fail(__LINE__);
        if (!isNought(edge.dot(edge), tolerance)) return fail(__LINE__);
        if (!isNought(edge.dot(meetRay), tolerance)) return fail(__LINE__);
        if (!isNought(edge.dot(skewRay) + S(2.0), tolerance)) return fail(__LINE__);

        // The accumulation of the rays from the zero, the gravity center of the family
        // on its screen: what the polytopes are made of, with no correction to chase.
        P acc = P::Zero();
        if (!acc.isZero(tolerance)) return fail(__LINE__);
        acc += ray1;
        acc += ray2;
        acc += ray3;
        acc = acc / S(3.0);

        if (!sameVector(acc.getDirection(), dx, tolerance)) return fail(__LINE__);
        if (!sameVector(acc.getLocation(), v3<S>(0, 3, -3), tolerance)) return fail(__LINE__);
        if (!sameVector(acc.getScreenPoint(), v3<S>(0, 3, 3), tolerance)) return fail(__LINE__);
        if (!isNought(acc.getQuadric(), tolerance)) return fail(__LINE__);

        // A sum across families, where the projection of the moment is what keeps the
        // result a line at all.
        const P rayY(v3<S>(0, 1, 0), v3<S>(1, 0, 0));
        const P mixed = ray1 + rayY;
        if (!sameVector(mixed.getDirection(), v3<S>(1, 1, 0), tolerance)) return fail(__LINE__);
        if (!sameVector(mixed.getLocation(), v3<S>(-2.5, 2.5, -2), tolerance)) return fail(__LINE__);
        if (!isNought(mixed.getQuadric(), tolerance)) return fail(__LINE__);

        // Scaling both parts renormalizes the coordinates and does not move the ray.
        const P doubled = ray1 * S(2.0);
        if (!sameVector(doubled.getLocation(), v3<S>(0, 10, -6), tolerance)) return fail(__LINE__);
        if (!sameVector(doubled.getScreenPoint(), ray1.getScreenPoint(), tolerance)) return fail(__LINE__);

        // The gradient of the quadric swaps the parts, and satisfies the same invariant.
        const P grad = ray1.quadricGradient();
        if (!sameVector(grad.getDirection(), ray1.getLocation(), tolerance)) return fail(__LINE__);
        if (!sameVector(grad.getLocation(), ray1.getDirection(), tolerance)) return fail(__LINE__);
        if (!isNought(grad.getQuadric(), tolerance)) return fail(__LINE__);

        // The ordinary six dimensional norm: 1 + 25 + 9.
        if (!isNought(ray1.scalarDot(ray1) - S(35.0), tolerance)) return fail(__LINE__);

        // A copy, and the output operator the assertions read through.
        const P copy(ray1);
        if (!sameVector(copy.getLocation(), ray1.getLocation(), tolerance)) return fail(__LINE__);
        if (!sameVector(copy.getDirection(), ray1.getDirection(), tolerance)) return fail(__LINE__);

        // the norm and the distance take a square root, which the exact arithmetics do not have
        if constexpr (!MathIsExact<S>::value)
        if (checkSqrt)
        {
            const P one = ray1.getNormalized();
            if (!isNought(one.scalarDot(one) - S(1.0), tolerance * 100)) return fail(__LINE__);
            if (!(one.getScreenPoint() - ray1.getScreenPoint()).isZero(tolerance * 100)) return fail(__LINE__);

            // The offset of two rays of the family, their screen points one unit apart.
            const P next(dx, v3<S>(0, 3, 6));
            if (!isNought(ray1.getDistance(next) - S(1.0), tolerance * 100)) return fail(__LINE__);
        }

        return true;
    }

    /* The supporting types of the exact query, taken with the family as their point
    type. The pipeline itself is not run: what is checked here is that the machinery
    of the space accepts the class, and keeps its predicates and its containers honest
    on the values of the family. */
    bool checkParallelQueryTypes()
    {
        typedef MathPluckerParallel6d ParallelLine;
        typedef PluckerPolyhedron<ParallelLine> ParallelPolyhedron;
        typedef PluckerPolytope<ParallelLine> ParallelPolytope;
        typedef VisibilityExactQuery_<ParallelLine, double> ParallelQuery;

        const double tolerance = MathArithmetic<double>::Tolerance();

        ParallelPolyhedron polyhedron;
        const ParallelLine edge = ParallelLine::throughEdge(MathVector3d(0, 1, 1), MathVector3d(0, -1, 1));
        const ParallelLine ray(MathVector3d(1, 0, 0), MathVector3d(0, 0, 2));

        const size_t index = polyhedron.add(edge, ON_BOUNDARY, false, tolerance);
        if (index != 0) return fail(__LINE__);
        if (polyhedron.getLinesCount() != 1) return fail(__LINE__);
        if (polyhedron.getQuadricRelativePosition(0) != ON_BOUNDARY) return fail(__LINE__);
        if (polyhedron.get(0).dot(ray) >= -tolerance) return fail(__LINE__);

        ParallelPolytope polytope;
        RepresentativeLine<ParallelLine> representative;
        representative.line = ray;
        polytope.setCachedRepresentativeLine(&polyhedron, true, representative);
        if (polytope.getRepresentativeLine().getLocation() != ray.getLocation()) return fail(__LINE__);
        polytope.addExtremalStabbingLine(ray);
        if (polytope.getExtremalStabbingLinesCount() != 1) return fail(__LINE__);
        if (polytope.getExtremalStabbingLine(0).getLocation() != ray.getLocation()) return fail(__LINE__);

        // The predicates of the space, read on the planes and the rays of the family.
        if (MathPredicates::getVertexPlaneRelativePosition(edge, ray, tolerance) != ON_NEGATIVE_SIDE) return fail(__LINE__);
        if (MathPredicates::getQuadricRelativePosition(ray, tolerance) != ON_BOUNDARY) return fail(__LINE__);

        // The query takes the family as its point type: the definition stands, the run
        // of the pipeline is the work of the days after this one.
        (void)sizeof(ParallelQuery);

        return true;
    }

    /* The directional initialization: the cell of the light through two sources,
    built from the direction the centers tell and the vertices of the first source,
    clipped by the half planes of the second. No pair of vertices is ever taken for
    a line here, which is what the general builder does. */
    bool checkDirectionalScreenCell()
    {
        typedef MathPluckerParallel6d ParallelLine;
        typedef PluckerPolyhedron<ParallelLine> ParallelPolyhedron;
        typedef PluckerPolytope<ParallelLine> ParallelPolytope;

        const double tolerance = MathArithmetic<double>::Tolerance();

        // Two unit squares facing each other along x, centers (0,0,0) and (2,0,0).
        const float squareA[] = { 0, -1, -1, 0, 1, -1, 0, 1, 1, 0, -1, 1 };
        const float squareB[] = { 2, -1, -1, 2, 1, -1, 2, 1, 1, 2, -1, 1 };

        // The same square, half the size: its shadow lies within the first one.
        const float squareS[] = { 2, -0.5, -0.5, 2, 0.5, -0.5, 2, 0.5, 0.5, 2, -0.5, 0.5 };
        const float squareW[] = { 0, -2, -2, 0, 2, -2, 0, 2, 2, 0, -2, 2 };

        // Two bars crossing at right angles, their shadows overlapping in a square.
        const float barA[] = { 0, -2, -0.5, 0, 2, -0.5, 0, 2, 0.5, 0, -2, 0.5 };
        const float barB[] = { 2, -0.5, -2, 2, 0.5, -2, 2, 0.5, 2, 2, -0.5, 2 };

        // Coincident shadows: the cell is the square, four corners each lying on two
        // lines of either source, and the center ray answers for it.
        {
            GeometryConvexPolygon a(squareA, 4);
            GeometryConvexPolygon b(squareB, 4);

            ParallelPolyhedron polyhedron;
            PluckerPolytopeBuilder<ParallelLine, double> builder(MathPluckerNormalization<ParallelLine, double>(), tolerance);
            builder.setSourceAxis(MathGeometry::getGravityCenter(b) - MathGeometry::getGravityCenter(a));   // the rays, from a to b
            ParallelPolytope* polytope = builder.build(a, b, &polyhedron);

            if (polytope->getVertices().size() != 4) return fail(__LINE__);
            if (polytope->getEdgeCount() != 4) return fail(__LINE__);
            if (polytope->getExtremalStabbingLinesCount() != 4) return fail(__LINE__);
            if (!polytope->containsRealLines()) return fail(__LINE__);

            const RepresentativeLine<ParallelLine> rep = MathGeometry::representativeLine<ParallelLine, double>(polytope, &polyhedron, tolerance, true);
            if (!rep.insideCell) return fail(__LINE__);
            if (!sameVector(rep.line.getScreenPoint(), MathVector3d(0, 0, 0), tolerance)) return fail(__LINE__);

            delete polytope;
        }

        // A shadow within the other: the cell is the small square, four corners.
        {
            GeometryConvexPolygon a(squareW, 4);
            GeometryConvexPolygon b(squareS, 4);

            ParallelPolyhedron polyhedron;
            PluckerPolytopeBuilder<ParallelLine, double> builder(MathPluckerNormalization<ParallelLine, double>(), tolerance);
            builder.setSourceAxis(MathGeometry::getGravityCenter(b) - MathGeometry::getGravityCenter(a));   // the rays, from a to b
            ParallelPolytope* polytope = builder.build(a, b, &polyhedron);

            if (polytope->getVertices().size() != 4) return fail(__LINE__);
            if (polytope->getEdgeCount() != 4) return fail(__LINE__);

            delete polytope;
        }

        /* The crossing bars: the cell is the square of the overlap, its four corners
        each held by a line of either source. A silhouette plane then cuts it, the
        very split of the solver, and both children keep a certified representative. */
        {
            GeometryConvexPolygon a(barA, 4);
            GeometryConvexPolygon b(barB, 4);

            ParallelPolyhedron polyhedron;
            PluckerPolytopeBuilder<ParallelLine, double> builder(MathPluckerNormalization<ParallelLine, double>(), tolerance);
            builder.setSourceAxis(MathGeometry::getGravityCenter(b) - MathGeometry::getGravityCenter(a));   // the rays, from a to b
            ParallelPolytope* polytope = builder.build(a, b, &polyhedron);

            if (polytope->getVertices().size() != 4) return fail(__LINE__);
            if (polytope->getEdgeCount() != 4) return fail(__LINE__);

            const RepresentativeLine<ParallelLine> rep = MathGeometry::representativeLine<ParallelLine, double>(polytope, &polyhedron, tolerance, true);
            if (!rep.insideCell) return fail(__LINE__);
            if (!sameVector(rep.line.getScreenPoint(), MathVector3d(0, 0, 0), tolerance)) return fail(__LINE__);

            // A screen line at y = 0.25, carried by an edge standing in the light.
            const ParallelLine silPlane = ParallelLine::throughEdge(MathVector3d(0, 0.25, -5), MathVector3d(0, 0.25, 5));
            const size_t silIndex = polyhedron.add(silPlane, ON_BOUNDARY, false, tolerance);

            ParallelPolytope* left = new ParallelPolytope();
            ParallelPolytope* right = new ParallelPolytope();

            const GeometryPositionType position = PluckerPolytopeSplitter<ParallelLine, double>::split(&polyhedron, silPlane, polytope, left, right, silIndex, MathPluckerNormalization<ParallelLine, double>(), tolerance);
            if (position != ON_BOTH_SIDES) return fail(__LINE__);

            left->computeEdgesIntersectingQuadric(&polyhedron, tolerance);
            right->computeEdgesIntersectingQuadric(&polyhedron, tolerance);

            if (!left->containsRealLines()) return fail(__LINE__);
            if (!right->containsRealLines()) return fail(__LINE__);
            if (left->getVertices().size() != 4) return fail(__LINE__);
            if (right->getVertices().size() != 4) return fail(__LINE__);

            const RepresentativeLine<ParallelLine> repLeft = MathGeometry::representativeLine<ParallelLine, double>(left, &polyhedron, tolerance, true);
            const RepresentativeLine<ParallelLine> repRight = MathGeometry::representativeLine<ParallelLine, double>(right, &polyhedron, tolerance, true);
            if (!repLeft.insideCell) return fail(__LINE__);
            if (!repRight.insideCell) return fail(__LINE__);

            // The children stand on either side of the plane that split them.
            if (MathPredicates::getRelativePosition(left, &polyhedron, silPlane, tolerance) != ON_NEGATIVE_SIDE) return fail(__LINE__);
            if (MathPredicates::getRelativePosition(right, &polyhedron, silPlane, tolerance) != ON_POSITIVE_SIDE) return fail(__LINE__);

            delete polytope;
            delete left;
            delete right;
        }

        return true;
    }
    /* The algebra of the pencil, read against the parallel family's checks and
    turned to the point: the rays are built from the light and one of their own
    points, the screen is the plane of directions, and the sums of rays close
    within the pencil without a correction, the pencil being a plane of the
    six dimensional space. */
    template<class P, class S>
    bool checkPerspectiveAlgebra(bool checkSqrt)
    {
        const S tolerance = MathArithmetic<S>::Tolerance();

        // The light, off the origin so that its rays carry a moment of their own.
        const MathVector3_<S> o = v3<S>(0, 0, 1);

        // The rays of the pencil, from the light through three points.
        const P ray1(o, v3<S>(2, 3, 5));
        const P ray2(o, v3<S>(2, -1, 4));

        // The direction is the screen point, the moment is the light crossed with it,
        // and the quadric is identically nought.
        if (!sameVector(ray1.getDirection(), v3<S>(2, 3, 4), tolerance)) return fail(__LINE__);
        if (!sameVector(ray1.getLocation(), v3<S>(-3, 2, 0), tolerance)) return fail(__LINE__);
        if (!sameVector(ray1.getScreenPoint(), v3<S>(2, 3, 4), tolerance)) return fail(__LINE__);
        if (!isNought(ray1.getQuadric(), tolerance)) return fail(__LINE__);

        // An edge carried by the class: its plane against the rays of the pencil.
        const P edge = P::throughEdge(v3<S>(2, 0, 0), v3<S>(2, 2, 0));
        const P meetRay(o, v3<S>(2, 1, 0));

        if (!sameVector(edge.getDirection(), v3<S>(0, 2, 0), tolerance)) return fail(__LINE__);
        if (!sameVector(edge.getLocation(), v3<S>(0, 0, 4), tolerance)) return fail(__LINE__);
        if (!isNought(edge.getQuadric(), tolerance)) return fail(__LINE__);
        if (!isNought(edge.dot(edge), tolerance)) return fail(__LINE__);
        if (!isNought(edge.dot(meetRay), tolerance)) return fail(__LINE__);
        if (!isNought(edge.dot(ray1) - S(20.0), tolerance)) return fail(__LINE__);

        // Two rays of the pencil meet at the light: their Klein form is nought, which
        // is the pencil drawn whole within the quadric.
        if (!isNought(ray1.dot(ray2), tolerance)) return fail(__LINE__);

        // The accumulation of the rays from the zero: the pencil is a plane of the six
        // dimensional space, and the sum of two rays is a ray exactly, no projection
        // having anything to correct.
        P acc = P::Zero();
        if (!acc.isZero(tolerance)) return fail(__LINE__);
        acc += ray1;
        acc += ray2;

        if (!sameVector(acc.getDirection(), v3<S>(4, 2, 7), tolerance)) return fail(__LINE__);
        if (!sameVector(acc.getLocation(), v3<S>(-2, 4, 0), tolerance)) return fail(__LINE__);
        if (!isNought(acc.getQuadric(), tolerance)) return fail(__LINE__);

        // A sum across pencils, where the projection of the moment is what keeps the
        // result a line at all.
        const P rayFromElsewhere(v3<S>(1, 0, 0), v3<S>(3, 1, -4));
        const P mixed = ray1 + rayFromElsewhere;
        if (!sameVector(mixed.getDirection(), v3<S>(4, 4, 0), tolerance)) return fail(__LINE__);
        if (!sameVector(mixed.getLocation(), v3<S>(-4.5, 4.5, 1), tolerance)) return fail(__LINE__);
        if (!isNought(mixed.getQuadric(), tolerance)) return fail(__LINE__);

        // Scaling both parts renormalizes the coordinates and does not move the line,
        // the screen point being homogeneous: twice the direction is the same point.
        const P doubled = ray1 * S(2.0);
        if (!sameVector(doubled.getLocation(), v3<S>(-6, 4, 0), tolerance)) return fail(__LINE__);
        if (!sameVector(doubled.getScreenPoint(), v3<S>(4, 6, 8), tolerance)) return fail(__LINE__);
        if (!isNought(doubled.getQuadric(), tolerance)) return fail(__LINE__);

        // The gradient of the quadric swaps the parts, and satisfies the same invariant.
        const P grad = ray1.quadricGradient();
        if (!sameVector(grad.getDirection(), ray1.getLocation(), tolerance)) return fail(__LINE__);
        if (!sameVector(grad.getLocation(), ray1.getDirection(), tolerance)) return fail(__LINE__);
        if (!isNought(grad.getQuadric(), tolerance)) return fail(__LINE__);

        // The ordinary six dimensional norm: 4 + 9 + 16 + 9 + 4.
        if (!isNought(ray1.scalarDot(ray1) - S(42.0), tolerance)) return fail(__LINE__);

        // A copy, and the output operator the assertions read through.
        const P copy(ray1);
        if (!sameVector(copy.getLocation(), ray1.getLocation(), tolerance)) return fail(__LINE__);
        if (!sameVector(copy.getDirection(), ray1.getDirection(), tolerance)) return fail(__LINE__);

        // the norm and the distance take a square root, which the exact arithmetics do not have
        if constexpr (!MathIsExact<S>::value)
        if (checkSqrt)
        {
            const P one = ray1.getNormalized();
            if (!isNought(one.scalarDot(one) - S(1.0), tolerance * 100)) return fail(__LINE__);
            // The normalization does not move the line: the distance to itself is nought.
            if (!isNought(ray1.getDistance(one), tolerance * 100)) return fail(__LINE__);

            // Two rays of the pencil meet at the light, however far apart they turn.
            if (!isNought(ray1.getDistance(ray2), tolerance * 100)) return fail(__LINE__);

            // Two parallel edges, one unit apart on the x axis.
            const P nextEdge = P::throughEdge(v3<S>(3, 0, 0), v3<S>(3, 2, 0));
            if (!isNought(edge.getDistance(nextEdge) - S(1.0), tolerance * 100)) return fail(__LINE__);
        }

        return true;
    }

    /* The supporting types of the exact query, taken with the pencil as their point
    type, the query itself instantiated: what is checked here is that the machinery
    of the space accepts the class, and keeps its predicates and its containers honest
    on the values of the pencil. */
    bool checkPerspectiveQueryTypes()
    {
        typedef MathPluckerPerspective6d PerspectiveLine;
        typedef PluckerPolyhedron<PerspectiveLine> PerspectivePolyhedron;
        typedef PluckerPolytope<PerspectiveLine> PerspectivePolytope;
        typedef VisibilityExactQuery_<PerspectiveLine, double> PerspectiveQuery;

        const double tolerance = MathArithmetic<double>::Tolerance();

        PerspectivePolyhedron polyhedron;
        const PerspectiveLine edge = PerspectiveLine::throughEdge(MathVector3d(0, 1, 1), MathVector3d(0, -1, 1));
        const PerspectiveLine ray(MathVector3d(0, 0, 0), MathVector3d(1, 0, 2));

        const size_t index = polyhedron.add(edge, ON_BOUNDARY, false, tolerance);
        if (index != 0) return fail(__LINE__);
        if (polyhedron.getLinesCount() != 1) return fail(__LINE__);
        if (polyhedron.getQuadricRelativePosition(0) != ON_BOUNDARY) return fail(__LINE__);
        if (polyhedron.get(0).dot(ray) <= tolerance) return fail(__LINE__);

        PerspectivePolytope polytope;
        polytope.addExtremalStabbingLine(ray);
        if (polytope.getExtremalStabbingLinesCount() != 1) return fail(__LINE__);
        if (polytope.getExtremalStabbingLine(0).getLocation() != ray.getLocation()) return fail(__LINE__);

        // The predicates of the space, read on the planes and the rays of the pencil.
        if (MathPredicates::getVertexPlaneRelativePosition(edge, ray, tolerance) != ON_POSITIVE_SIDE) return fail(__LINE__);
        if (MathPredicates::getQuadricRelativePosition(ray, tolerance) != ON_BOUNDARY) return fail(__LINE__);

        // A ray going through the edge, incidence answered by the Klein form.
        const PerspectiveLine meetRay(MathVector3d(0, 0, 0), MathVector3d(0, 0, 1));
        if (MathPredicates::getVertexPlaneRelativePosition(edge, meetRay, tolerance) != ON_BOUNDARY) return fail(__LINE__);

        // The query takes the pencil as its point type: the instantiation stands, the
        // running of the pipeline is the screen cell's and the visibility suite's.
        (void)sizeof(PerspectiveQuery);

        return true;
    }

    /* The perspective initialization: the cell of the pencil of a point light, built
    from the shadow of the receiver on the screen of directions. No pair of vertices
    is ever taken for a line here, which is what the general builder does, and the
    padding edges of the point source, which every ray meets, stand aside from the
    facets. */
    bool checkPerspectiveScreenCell()
    {
        typedef MathPluckerPerspective6d PerspectiveLine;
        typedef PluckerPolyhedron<PerspectiveLine> PerspectivePolyhedron;
        typedef PluckerPolytope<PerspectiveLine> PerspectivePolytope;

        const double tolerance = MathArithmetic<double>::Tolerance();

        // The light at the origin, and the unit square it shines on at x = 2.
        const float light[] = { 0, 0, 0 };
        const float squareB[] = { 2, -1, -1, 2, 1, -1, 2, 1, 1, 2, -1, 1 };

        // The whole fan of the square: four corners, each held by the two edges of
        // the receiver it stands between, and the center ray answers for the cell.
        {
            GeometryConvexPolygon a(light, 1);
            GeometryConvexPolygon b(squareB, 4);

            PerspectivePolyhedron polyhedron;
            PluckerPolytopeBuilder<PerspectiveLine, double> builder(MathPluckerNormalization<PerspectiveLine, double>(), tolerance);
            PerspectivePolytope* polytope = builder.build(a, b, &polyhedron);

            if (polytope->getVertices().size() != 4) return fail(__LINE__);
            if (polytope->getEdgeCount() != 4) return fail(__LINE__);
            if (polytope->getExtremalStabbingLinesCount() != 4) return fail(__LINE__);
            if (!polytope->containsRealLines()) return fail(__LINE__);

            // The four rays sum to the center ray, pointing at the heart of the square.
            const RepresentativeLine<PerspectiveLine> rep = MathGeometry::representativeLine<PerspectiveLine, double>(polytope, &polyhedron, tolerance, true);
            if (!rep.insideCell) return fail(__LINE__);
            if (!sameVector(rep.line.getScreenPoint(), MathVector3d(8, 0, 0), tolerance)) return fail(__LINE__);
            if (!sameVector(rep.line.getLocation(), MathVector3d(0, 0, 0), tolerance)) return fail(__LINE__);

            delete polytope;
        }

        /* A silhouette plane through the light cuts the fan in two, the very split of
        the solver, and both children keep a certified representative. */
        {
            GeometryConvexPolygon a(light, 1);
            GeometryConvexPolygon b(squareB, 4);

            PerspectivePolyhedron polyhedron;
            PluckerPolytopeBuilder<PerspectiveLine, double> builder(MathPluckerNormalization<PerspectiveLine, double>(), tolerance);
            PerspectivePolytope* polytope = builder.build(a, b, &polyhedron);

            // The screen line y = 0, carried by an edge standing in the beam.
            const PerspectiveLine silPlane = PerspectiveLine::throughEdge(MathVector3d(1, 0, 0), MathVector3d(1, 0, 5));
            const size_t silIndex = polyhedron.add(silPlane, ON_BOUNDARY, false, tolerance);

            PerspectivePolytope* left = new PerspectivePolytope();
            PerspectivePolytope* right = new PerspectivePolytope();

            const GeometryPositionType position = PluckerPolytopeSplitter<PerspectiveLine, double>::split(&polyhedron, silPlane, polytope, left, right, silIndex, MathPluckerNormalization<PerspectiveLine, double>(), tolerance);
            if (position != ON_BOTH_SIDES) return fail(__LINE__);

            left->computeEdgesIntersectingQuadric(&polyhedron, tolerance);
            right->computeEdgesIntersectingQuadric(&polyhedron, tolerance);

            if (!left->containsRealLines()) return fail(__LINE__);
            if (!right->containsRealLines()) return fail(__LINE__);
            if (left->getVertices().size() != 4) return fail(__LINE__);
            if (right->getVertices().size() != 4) return fail(__LINE__);

            const RepresentativeLine<PerspectiveLine> repLeft = MathGeometry::representativeLine<PerspectiveLine, double>(left, &polyhedron, tolerance, true);
            const RepresentativeLine<PerspectiveLine> repRight = MathGeometry::representativeLine<PerspectiveLine, double>(right, &polyhedron, tolerance, true);
            if (!repLeft.insideCell) return fail(__LINE__);
            if (!repRight.insideCell) return fail(__LINE__);

            // The children stand on either side of the plane that split them.
            const GeometryPositionType leftSide = MathPredicates::getRelativePosition(left, &polyhedron, silPlane, tolerance);
            const GeometryPositionType rightSide = MathPredicates::getRelativePosition(right, &polyhedron, silPlane, tolerance);
            if (!((leftSide == ON_NEGATIVE_SIDE && rightSide == ON_POSITIVE_SIDE)
               || (leftSide == ON_POSITIVE_SIDE && rightSide == ON_NEGATIVE_SIDE))) return fail(__LINE__);

            delete polytope;
            delete left;
            delete right;
        }

        return true;
    }
}

bool MathPluckerParallelTest(std::string& )
{
    if (!checkParallelAlgebra<MathPluckerParallel6f, float>(true))
        return false;
    if (!checkParallelAlgebra<MathPluckerParallel6d, double>(true))
        return false;
#ifdef ENABLE_GMP
    if (!checkParallelAlgebra<MathPluckerParallel6<MathGmpRational>, MathGmpRational>(false))
        return false;
    if (!checkParallelAlgebra<MathPluckerParallel6<MathGmpFloat>, MathGmpFloat>(false))
        return false;
#endif
#ifdef ENABLE_LEDA
    if (!checkParallelAlgebra<MathPluckerParallel6<MathLedaReal>, MathLedaReal>(false))
        return false;
#endif
#ifdef ENABLE_MPFR
    MathMpfr::set_default_precision(MathArithmetic<MathMpfr>::bitsCount());
    if (!checkParallelAlgebra<MathPluckerParallel6<MathMpfr>, MathMpfr>(false))
        return false;
#endif

    if (!checkParallelQueryTypes())
        return false;
    if (!checkDirectionalScreenCell())
        return false;

    std::cout << "MathPluckerParallelTest SUCCESS" << std::endl;

    return true;
}

    /* The beam capsule: the convex hull of two balls, one at each end of the axis with the
    radius of that end, which the aperture finder casts wide when its thin line misses — the
    body is made to hold every line of a cell, so that casting it can miss no occluder.

    All the hit and miss points below are dyadic: the float and the double runs compute the
    very same numbers exactly, and no contact asked of the test sits closer to its grazing
    than a sixteenth of a radius, which neither arithmetic rounds across. The nearest-point
    checks use one tenth and six tenths, and are held to a tolerance rather than to nought. */
    template <class S>
    static bool checkBeamCapsule()
    {
        typedef MathVector3_<S> V;

        const V a = v3<S>(0, 0, 0);
        const V b = v3<S>(0, 0, 1);

        auto hits = [](const V& start, const V& end, S r0, S r1, const V& t0, const V& t1, const V& t2)
        {
            return MathGeometry::hitsBeamCapsule<S>(start, end, r0, r1, t0, t1, t2);
        };

        const S r0(0.125);
        const S r1(0.25);

        /* The crossing face: the beam measures 0.1875 at mid-height. */
        {
            const V t0 = v3<S>(0.125, 0, 0.5);
            const V t1 = v3<S>(0.5, 0.25, 0.5);
            const V t2 = v3<S>(0.5, -0.25, 0.5);
            if (!hits(a, b, r0, r1, t0, t1, t2)) return fail(__LINE__);
        }
        {
            const V t0 = v3<S>(0.25, 0, 0.5);
            const V t1 = v3<S>(0.5, 0.25, 0.5);
            const V t2 = v3<S>(0.5, -0.25, 0.5);
            if (hits(a, b, r0, r1, t0, t1, t2)) return fail(__LINE__);
        }

        /* The face lying in a plane parallel to the axis: the old test of the cylinder pierced
        the plane with the axis and called such a face a miss however close it stood — a
        grazing occluder, which is the one a shadow is made of. The ball answers it plainly:
        the axis is 0.125 from the face, the beam is wider there. */
        {
            const V t0 = v3<S>(0.125, 0, 0.4375);
            const V t1 = v3<S>(0.125, 0, 0.5625);
            const V t2 = v3<S>(0.5, 0, 0.5);
            if (!hits(a, b, r0, r1, t0, t1, t2)) return fail(__LINE__);
        }

        /* Beyond the caps: the beam is a body of measure, not an infinite cylinder — a face
        lying past the wide end, four tenths of an axis beyond it, stands out of every ball. */
        {
            const V t0 = v3<S>(0.125, 0, 1.4);
            const V t1 = v3<S>(-0.125, 0.125, 1.4);
            const V t2 = v3<S>(-0.125, -0.125, 1.4);
            if (hits(a, b, r0, r1, t0, t1, t2)) return fail(__LINE__);
        }

        /* Through the cap of the start, on the far side of the axis and yet inside the ball. */
        {
            const V t0 = v3<S>(0.0625, 0, -0.0625);
            const V t1 = v3<S>(-0.125, 0.125, -0.1875);
            const V t2 = v3<S>(-0.125, -0.125, -0.1875);
            if (!hits(a, b, r0, r1, t0, t1, t2)) return fail(__LINE__);
        }

        /* Near the wide end: at the cap itself the beam is a quarter wide. */
        {
            const V t0 = v3<S>(0.2, 0, 1);
            const V t1 = v3<S>(0.5, 0.25, 1);
            const V t2 = v3<S>(0.5, -0.25, 1);
            if (!hits(a, b, r0, r1, t0, t1, t2)) return fail(__LINE__);
        }
        {
            const V t0 = v3<S>(0.3, 0, 1);
            const V t1 = v3<S>(0.5, 0.25, 1);
            const V t2 = v3<S>(0.5, -0.25, 1);
            if (hits(a, b, r0, r1, t0, t1, t2)) return fail(__LINE__);
        }

        /* A beam drawn to nothing is the axis itself: a face straddling the segment is held,
        a face beside it is not. */
        {
            const V t0 = v3<S>(0.0625, 0.0625, 0.5);
            const V t1 = v3<S>(-0.0625, 0.0625, 0.5);
            const V t2 = v3<S>(0, -0.0625, 0.5);
            if (!hits(a, b, S(0), S(0), t0, t1, t2)) return fail(__LINE__);

            const V g0 = v3<S>(0.0625, 0.0625, 0.5);
            const V g1 = v3<S>(0.5, 0.0625, 0.5);
            const V g2 = v3<S>(0.5, -0.0625, 0.5);
            if (hits(a, b, S(0), S(0), g0, g1, g2)) return fail(__LINE__);
        }

        /* The degenerate axis: the beam is the bigger of the two balls it wanted to be. */
        {
            const V t0 = v3<S>(0.2, 0, -0.125);
            const V t1 = v3<S>(0.2, 0.25, 0.125);
            const V t2 = v3<S>(0.4, 0, 0);
            if (!hits(a, a, r1, r0, t0, t1, t2)) return fail(__LINE__);

            const V g0 = v3<S>(0.5, 0, -0.125);
            const V g1 = v3<S>(0.5, 0.25, 0.125);
            const V g2 = v3<S>(0.75, 0, 0);
            if (hits(a, a, r1, r0, g0, g1, g2)) return fail(__LINE__);
        }

        /* The degenerate faces: an edge, then a point — the nearest point of the triangle
        holds for both, and the beam answers them as what they are. */
        {
            const V t0 = v3<S>(0.0625, 0, 0.5);
            const V t1 = v3<S>(0.0625, 0, 0.5);
            const V t2 = v3<S>(0.5, 0, 0.5);
            if (!hits(a, b, r0, r1, t0, t1, t2)) return fail(__LINE__);

            const V g0 = v3<S>(0.3, 0, 0.5);
            const V g1 = v3<S>(0.3, 0, 0.5);
            const V g2 = v3<S>(0.3, 0, 0.5);
            if (hits(a, b, r0, r1, g0, g1, g2)) return fail(__LINE__);

            const V p0 = v3<S>(0.0625, 0, 0.5);
            if (!hits(a, b, r0, r1, p0, p0, p0)) return fail(__LINE__);
        }

        /* The nearest point itself: the front face, a vertex's region, an edge's region. */
        {
            const V tri0 = v3<S>(0, -1, 0);
            const V tri1 = v3<S>(0, 1, 0);
            const V tri2 = v3<S>(0, 0, 1);

            auto offBy = [](const V& one, const V& other)
            {
                V delta = one - other;
                return delta.getSquaredNorm();
            };

            const V front = MathGeometry::closestPointOnTriangle(v3<S>(0.25, 0.1, 0.5), tri0, tri1, tri2);
            if (offBy(front, v3<S>(0, 0.1, 0.5)) > S(1e-12)) return fail(__LINE__);

            const V corner = MathGeometry::closestPointOnTriangle(v3<S>(1, 2, 3), tri0, tri1, tri2);
            if (offBy(corner, v3<S>(0, 0, 1)) > S(1e-12)) return fail(__LINE__);

            const V along = MathGeometry::closestPointOnTriangle(v3<S>(1, 0.6, 0.6), tri0, tri1, tri2);
            if (offBy(along, v3<S>(0, 0.5, 0.5)) > S(1e-12)) return fail(__LINE__);
        }

        return true;
    }

bool MathBeamCapsuleTest(std::string& )
{
    if (!checkBeamCapsule<double>())
        return false;
    if (!checkBeamCapsule<float>())
        return false;

    std::cout << "MathBeamCapsuleTest SUCCESS" << std::endl;

    return true;
}

/* The geometry the shadow discontinuities are traced with: the subsets of a facets description, the roots
of a quadratic, the meeting point of two lines, the frame of a plane and the conic swept by the transversals
of three lines. */
bool MathShadowGeometryTest(std::string&)
{
#define SHADOW_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }

	{//MathCombinatorial::forEachSubset
		std::vector<std::vector<size_t>> subsets;
		MathCombinatorial::forEachSubset(std::vector<size_t>{ 2, 5, 7, 9 }, 3, [&](const std::vector<size_t>& s) { subsets.push_back(s); });
		SHADOW_CHECK(subsets.size() == 4);
		SHADOW_CHECK((subsets[0] == std::vector<size_t>{ 2, 5, 7 }));
		SHADOW_CHECK((subsets[1] == std::vector<size_t>{ 2, 5, 9 }));
		SHADOW_CHECK((subsets[2] == std::vector<size_t>{ 2, 7, 9 }));
		SHADOW_CHECK((subsets[3] == std::vector<size_t>{ 5, 7, 9 }));

		size_t count = 0;
		MathCombinatorial::forEachSubset(std::vector<size_t>{ 1, 2, 3, 4, 5, 6 }, 3, [&](const std::vector<size_t>&) { count++; });
		SHADOW_CHECK(count == 20);

		count = 0;
		MathCombinatorial::forEachSubset(std::vector<size_t>{ 1, 2 }, 3, [&](const std::vector<size_t>&) { count++; });
		SHADOW_CHECK(count == 0);
		MathCombinatorial::forEachSubset(std::vector<size_t>{ 1, 2 }, 0, [&](const std::vector<size_t>&) { count++; });
		SHADOW_CHECK(count == 0);
	}

	{//MathArithmetic::solveHalfQuadratic: a t^2 + 2 b t + c
		const double tol = 1e-12;
		std::vector<double> roots;
		// (t - 1)(t - 3) = t^2 - 4 t + 3
		SHADOW_CHECK(MathArithmetic<double>::solveHalfQuadratic(1.0, -2.0, 3.0, tol, roots) == 2);
		std::sort(roots.begin(), roots.end());
		SHADOW_CHECK(std::fabs(roots[0] - 1.0) < 1e-12 && std::fabs(roots[1] - 3.0) < 1e-12);

		roots.clear();
		// (t - 2)^2 = t^2 - 4 t + 4: one double root
		SHADOW_CHECK(MathArithmetic<double>::solveHalfQuadratic(1.0, -2.0, 4.0, tol, roots) == 1);
		SHADOW_CHECK(std::fabs(roots[0] - 2.0) < 1e-12);

		roots.clear();
		// t^2 + 1: no real root
		SHADOW_CHECK(MathArithmetic<double>::solveHalfQuadratic(1.0, 0.0, 1.0, tol, roots) == 0);

		roots.clear();
		// linear: 2 * 3 t - 6 = 0
		SHADOW_CHECK(MathArithmetic<double>::solveHalfQuadratic(0.0, 3.0, -6.0, tol, roots) == 1);
		SHADOW_CHECK(std::fabs(roots[0] - 1.0) < 1e-12);

		double t = MathArithmetic<double>::refineHalfQuadraticRoot(1.0, -2.0, 3.0, 1.1, 1e-15);
		SHADOW_CHECK(std::fabs(t - 1.0) < 1e-12);
	}

	{//MathPolynomial::findRoots
		// (t - 0.1)(t - 0.5)(t - 0.9) = t^3 - 1.5 t^2 + 0.59 t - 0.045
		std::vector<double> roots;
		MathPolynomiald({ -0.045, 0.59, -1.5, 1.0 }).findRoots(0.0, 1.0, 1e-12, roots);
		SHADOW_CHECK(roots.size() == 3);
		SHADOW_CHECK(std::fabs(roots[0] - 0.1) < 1e-12 && std::fabs(roots[1] - 0.5) < 1e-12 && std::fabs(roots[2] - 0.9) < 1e-12);

		// only the roots in the interval
		roots.clear();
		MathPolynomiald({ -0.045, 0.59, -1.5, 1.0 }).findRoots(0.3, 1.0, 1e-12, roots);
		SHADOW_CHECK(roots.size() == 2);

		// a double root at a critical point: (t - 0.5)^2 (t + 1)
		roots.clear();
		MathPolynomiald({ 0.25, -0.75, 0.0, 1.0 }).findRoots(0.0, 1.0, 1e-12, roots);
		SHADOW_CHECK(roots.size() == 1 && std::fabs(roots[0] - 0.5) < 1e-6);

		// a null leading coefficient lowers the degree; a null polynomial has no root
		roots.clear();
		MathPolynomiald({ -0.5, 1.0, 0.0, 0.0 }).findRoots(0.0, 1.0, 1e-12, roots);
		SHADOW_CHECK(roots.size() == 1 && std::fabs(roots[0] - 0.5) < 1e-12);
		roots.clear();
		MathPolynomiald({ 0.0, 0.0 }).findRoots(0.0, 1.0, 1e-12, roots);
		SHADOW_CHECK(roots.empty());
	}

	{//MathPlucker6::meets / getMeetingPoint
		const MathVector3d p(1.0, 2.0, 3.0);
		MathPlucker6d l1(p, p + MathVector3d(1.0, 0.5, 0.0));
		MathPlucker6d l2(p + MathVector3d(0.0, -1.0, 2.0), p);
		MathPlucker6d skew(MathVector3d(0.0, 0.0, 10.0), MathVector3d(0.0, 1.0, 10.0));
		MathPlucker6d parallel(p + MathVector3d(0.0, 0.0, 1.0), p + MathVector3d(1.0, 0.5, 1.0));

		SHADOW_CHECK(l1.meets(l2, 1e-9));
		SHADOW_CHECK(!l1.meets(skew, 1e-9));
		SHADOW_CHECK(!l1.meets(parallel, 1e-9));

		MathVector3d meeting;
		SHADOW_CHECK(l1.getMeetingPoint(l2, meeting, 1e-12));
		SHADOW_CHECK((meeting - p).getNorm() < 1e-9);
		SHADOW_CHECK(!l1.getMeetingPoint(parallel, meeting, 1e-12));

		MathPlucker6d l3 = MathPlucker6d::fromPointAndDirection(p, MathVector3d(1.0, 0.5, 0.0));
		SHADOW_CHECK((l3.getDirection() - l1.getDirection()).getNorm() < 1e-12);
		SHADOW_CHECK((l3.getLocation() - l1.getLocation()).getNorm() < 1e-12);
	}

	{//MathFrame3
		MathFrame3d frame(MathVector3d(1.0, 1.0, 2.0), MathVector3d(0.0, 0.0, 3.0), MathVector3d(1.0, 1.0, 1.0));
		SHADOW_CHECK(std::fabs(frame.getAxisU().getNorm() - 1.0) < 1e-12);
		SHADOW_CHECK(std::fabs(frame.getAxisU().dot(frame.getNormal())) < 1e-12);
		SHADOW_CHECK((MathVector3d::cross(frame.getAxisU(), frame.getAxisV()) - frame.getNormal()).getNorm() < 1e-12);

		const MathVector2d uv(0.3, -1.7);
		const MathVector3d world = frame.toWorld(uv);
		SHADOW_CHECK(std::fabs(frame.getSignedDistance(world)) < 1e-12);
		SHADOW_CHECK((frame.toLocal(world) - uv).getNorm() < 1e-12);

		const MathPlane3d plane = frame.getPlane();
		SHADOW_CHECK(std::fabs(plane.mNormal.dot(world) + plane.d) < 1e-12);
	}

	{//MathConic2::fromTransversalsOfThreeLines
		// three skew lines, and their transversals: every transversal crosses the plane z = 0 on the conic
		const MathVector3d a[3] = { MathVector3d(0.0, 0.0, 1.0), MathVector3d(0.0, 0.0, 2.0), MathVector3d(0.3, 0.2, 3.0) };
		const MathVector3d d[3] = { MathVector3d(1.0, 0.0, 0.0), MathVector3d(0.0, 1.0, 0.0), MathVector3d(1.0, 1.0, 0.2) };
		MathPlucker6d lines[3];
		for (int i = 0; i < 3; i++)
		{
			lines[i] = MathPlucker6d::fromPointAndDirection(a[i], d[i]);
		}
		MathFrame3d frame(MathVector3d(0.1, -0.2, 0.0), MathVector3d(0.0, 0.0, 1.0), MathVector3d(1.0, 0.2, 0.0));
		MathConic2d conic = MathConic2d::fromTransversalsOfThreeLines(lines, frame);
		SHADOW_CHECK(!conic.isLinear(1e-9));

		size_t tested = 0;
		for (double t = -2.0; t <= 2.0; t += 0.25)
		{
			// the transversal through a(t) on line 0: it meets line 2 where line 2 crosses the plane (a(t), line 1)
			const MathVector3d at = a[0] + d[0] * t;
			MathVector3d normal = MathVector3d::cross(d[1], a[1] - at);
			const double denominator = normal.dot(d[2]);
			if (std::fabs(denominator) < 1e-9)
			{
				continue;
			}
			const double s = normal.dot(at - a[2]) / denominator;
			const MathVector3d ct = a[2] + d[2] * s;
			const MathVector3d direction = ct - at;
			if (std::fabs(direction.z) < 1e-9)
			{
				continue;
			}
			const MathVector3d onPlane = at - direction * (at.z / direction.z);

			const MathPlucker6d transversal(at, ct);
			SHADOW_CHECK(std::fabs(transversal.dot(lines[1])) < 1e-9);
			SHADOW_CHECK(conic.getAlgebraicDistance(frame.toLocal(onPlane)) < 1e-9);
			tested++;
		}
		SHADOW_CHECK(tested > 8);

		// a point away from the regulus is not on the conic
		SHADOW_CHECK(conic.getAlgebraicDistance(MathVector2d(10.0, -7.0)) > 1e-3);
	}

	{//the free direction of an edge moves a line to the side of its hyperplane the cell lies on (finite differences)
		srand(17);
		auto r = []() { return rand() / (double)RAND_MAX - 0.5; };
		for (int k = 0; k < 200; k++)
		{
			const MathVector3d p(r(), r(), r());
			MathVector3d u(r(), r(), r());
			u.normalize();
			const MathPlucker6d line = MathPlucker6d::fromPointAndDirection(p, u);
			const MathPlucker6d plane = MathPlucker6d::fromPointAndDirection(MathVector3d(r(), r(), r()), MathVector3d(r(), r(), r()));
			for (double sign : { 1.0, -1.0 })
			{
				const MathVector3d n = ShadowContainment::getFreeDirection(u, plane, sign);
				const double epsilon = 1e-4;
				const MathPlucker6d moved = MathPlucker6d::fromPointAndDirection(p + n * epsilon, u);
				// sign 1: the cell lies where the plane is negative
				SHADOW_CHECK((plane.dot(moved) - plane.dot(line)) * sign < 0.0);
			}
		}
	}

	{//Teller's containment: three edges met by the z axis at z = 0, 1, 2, perpendicular to it
		const MathVector3d u(0.0, 0.0, 1.0);
		const MathPlucker6d axis = MathPlucker6d::fromPointAndDirection(MathVector3d(0.0, 0.0, 0.0), u);
		const double third = 2.0 * M_PI / 3.0;
		MathPlucker6d planes[3];
		for (int i = 0; i < 3; i++)
		{
			planes[i] = MathPlucker6d::fromPointAndDirection(MathVector3d(0.0, 0.0, double(i)), MathVector3d(std::cos(i * third), std::sin(i * third), 0.0));
		}
		// the free sides spread evenly around the axis: no direction frees the line from the three (Teller's figure 13)
		const double spread[3] = { -1.0, -1.0, -1.0 };
		SHADOW_CHECK(ShadowContainment::classify(axis, planes, spread) == ShadowDiscontinuityArc::UMBRA_BOUNDARY);
		// one free side turned over: the three lie in a half plane, the line moves off to both sides (figure 12)
		const double turned[3] = { 1.0, -1.0, -1.0 };
		SHADOW_CHECK(ShadowContainment::classify(axis, planes, turned) == ShadowDiscontinuityArc::INTERNAL);
		// two free sides antiparallel (two edges coplanar with the line): the test does not apply
		MathPlucker6d coplanar[3] = { planes[0], planes[1], MathPlucker6d::fromPointAndDirection(MathVector3d(0.0, 0.0, 2.0), MathVector3d(1.0, 0.0, 0.0)) };
		const double opposed[3] = { -1.0, -1.0, 1.0 };
		SHADOW_CHECK(ShadowContainment::classify(axis, coplanar, opposed) == ShadowDiscontinuityArc::INDETERMINATE);
		// an edge along the line: no free direction
		MathPlucker6d along[3] = { planes[0], planes[1], MathPlucker6d::fromPointAndDirection(MathVector3d(0.0, 0.0, 0.0), u) };
		SHADOW_CHECK(ShadowContainment::classify(axis, along, spread) == ShadowDiscontinuityArc::INDETERMINATE);
		// a cell lying in one of the planes: no side
		const double flat[3] = { -1.0, 0.0, -1.0 };
		SHADOW_CHECK(ShadowContainment::classify(axis, planes, flat) == ShadowDiscontinuityArc::INDETERMINATE);
		// the orientation of the line does not matter
		const MathPlucker6d reversed = MathPlucker6d::fromPointAndDirection(MathVector3d(0.0, 0.0, 0.0), u * -1.0);
		SHADOW_CHECK(ShadowContainment::classify(reversed, planes, spread) == ShadowDiscontinuityArc::UMBRA_BOUNDARY);
		SHADOW_CHECK(ShadowContainment::classify(reversed, planes, turned) == ShadowDiscontinuityArc::INTERNAL);
	}
#undef SHADOW_CHECK
	return true;
}

/* The incidences of the vertices with the hyperplanes, decided from the facet descriptions, and the merge of the
hyperplanes carrying the same line. */
bool MathIncidenceTest(std::string&)
{
#define INCIDENCE_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }
	const double tolerance = MathArithmetic<double>::Tolerance();

	{//MathCombinatorial::initFacets of a merge: the union of the two descriptions
		std::vector<size_t> result;
		MathCombinatorial::initFacets(std::vector<size_t>{ 1, 2, 5 }, std::vector<size_t>{ 2, 3, 5 }, result);
		INCIDENCE_CHECK((result == std::vector<size_t>{ 1, 2, 3, 5 }));

		result.clear();
		MathCombinatorial::initFacets(std::vector<size_t>{ 4, 7 }, std::vector<size_t>{ 4, 7 }, result);
		INCIDENCE_CHECK((result == std::vector<size_t>{ 4, 7 }));
	}

	{//MathPredicates::getProportionality
		const MathPlucker6d a(MathVector3d(0.1, 0.2, 0.3), MathVector3d(1.0, -0.5, 2.0));
		const MathPlucker6d other(MathVector3d(0.1, 0.2, 0.3), MathVector3d(1.0, -0.5, 2.1));
		INCIDENCE_CHECK(MathPredicates::getProportionality(a, a * 3.0, tolerance) == 1);
		INCIDENCE_CHECK(MathPredicates::getProportionality(a, a * -2.0, tolerance) == -1);
		INCIDENCE_CHECK(MathPredicates::getProportionality(a, other, tolerance) == 0);

		// a rounding far below the tolerance is the same plane, a difference above it is not
		MathPlucker6d nearly = a * 2.0;
		nearly += MathPlucker6d(1e-15, -1e-15, 0.0, 0.0, 1e-15, 0.0);
		INCIDENCE_CHECK(MathPredicates::getProportionality(a, nearly, tolerance) == 1);
		MathPlucker6d apart = a;
		apart += MathPlucker6d(0.0, 1e-6, 0.0, 0.0, 0.0, 0.0);
		INCIDENCE_CHECK(MathPredicates::getProportionality(a, apart, tolerance) == 0);
	}

	{//HelperIndexTable: what a map finds, for keys close to each other, far apart, and aligned as addresses are
		HelperIndexTable table;
		INCIDENCE_CHECK(table.empty() && table.find(0) == HelperIndexTable::cNone);
		for (int pass = 0; pass < 2; pass++) // the second one after clear
		{
			std::map<uint64_t, uint32_t> reference;
			std::mt19937_64 random(7 + pass);
			for (uint32_t i = 0; i < 3000; i++)
			{
				const uint64_t key = i % 3 == 0 ? random() % 2000 : (i % 3 == 1 ? random() : 0x7f0000000000ull + 64 * (random() % 2000));
				const uint32_t expected = reference.emplace(key, i).first->second;
				INCIDENCE_CHECK(table.insert(key, i) == expected && table.size() == reference.size());
			}
			for (const auto& entry : reference)
			{
				INCIDENCE_CHECK(table.find(entry.first) == entry.second);
				INCIDENCE_CHECK(table.contains(entry.first + 1) == (reference.count(entry.first + 1) == 1));
			}
			table.insert(reference.begin()->first, 0) = 12345;
			INCIDENCE_CHECK(table.find(reference.begin()->first) == 12345);
			table.clear();
			INCIDENCE_CHECK(table.empty() && !table.contains(reference.begin()->first));
			table.reserve(10000);
		}
	}

	{//SilhouetteLineTable: the same line, either way, is one line; another line is not
		SilhouetteLineTable<MathPlucker6d, double> table;
		table.reset(10.0, tolerance);
		auto add = [&](const MathVector3d& a, const MathVector3d& b, int& anOrientation)
		{
			return table.findOrAdd(a, b, MathGeometry::createEdgeFromPoints<MathPlucker6d>(a, b), tolerance, anOrientation);
		};
		int orientation = 0;
		const size_t first = add(MathVector3d(0.0, 0.0, 0.0), MathVector3d(1.0, 0.0, 0.0), orientation);
		INCIDENCE_CHECK(orientation == 1);
		const size_t second = add(MathVector3d(3.0, 0.0, 0.0), MathVector3d(2.0, 0.0, 0.0), orientation); // same line, the other way
		INCIDENCE_CHECK(second == first && orientation == -1);
		const size_t third = add(MathVector3d(0.0, 1.0, 0.0), MathVector3d(1.0, 1.0, 0.0), orientation);
		INCIDENCE_CHECK(third != first && orientation == 1);
		INCIDENCE_CHECK(table.getLine(first).mSegmentCount == 2 && table.getLineCount() == 2);

		/* Lines of all directions and places, each found again from a segment elsewhere on it, either way, whatever
		the cells of the hash their keys fall in; a line moved by far more than the tolerance is another line. */
		std::mt19937 generator(7);
		std::uniform_real_distribution<double> uniform(-1.0, 1.0);
		const size_t before = table.getLineCount();
		bool allFound = true;
		bool allApart = true;
		for (int k = 0; k < 2000; k++)
		{
			const MathVector3d origin(5.0 * uniform(generator), 5.0 * uniform(generator), 5.0 * uniform(generator));
			const MathVector3d direction(uniform(generator), uniform(generator), uniform(generator));
			const double t0 = uniform(generator);
			const double t1 = t0 + 0.1 + std::fabs(uniform(generator));
			const size_t line = add(origin + direction * t0, origin + direction * t1, orientation);
			const bool reversed = (k % 2) == 1;
			const double t2 = 2.0 + uniform(generator);
			const double t3 = t2 + 0.1 + std::fabs(uniform(generator));
			int again = 0;
			const size_t found = reversed ? add(origin + direction * t3, origin + direction * t2, again) : add(origin + direction * t2, origin + direction * t3, again);
			allFound = allFound && found == line && again == orientation * (reversed ? -1 : 1);
			const MathVector3d shift(1e-3, -1e-3, 1e-3);
			int apart = 0;
			allApart = allApart && add(origin + shift + direction * t0, origin + shift + direction * t1, apart) != line;
		}
		INCIDENCE_CHECK(allFound);
		INCIDENCE_CHECK(allApart);
		INCIDENCE_CHECK(table.getLineCount() == before + 4000);
	}

	{//SilhouetteEdgeChains: the pieces following each other on one line, within the distance, are one chain
		typedef SilhouetteEdgeChains::Segment Segment;
		std::vector<SilhouetteEdgeChains::Chain> chains;
		// the segments of a polyline of points, each named by its index in the points
		auto polyline = [](const std::vector<MathVector3d>& somePoints, const std::vector<std::pair<size_t, size_t>>& someEdges)
		{
			std::vector<Segment> segments;
			for (const auto& e : someEdges)
				segments.push_back(Segment{ &somePoints[e.first], &somePoints[e.second], somePoints[e.first], somePoints[e.second] });
			return segments;
		};
		// every chain within the distance of its line, its segments along it as their orientation says
		auto isConsistent = [](const std::vector<Segment>& someSegments, const std::vector<SilhouetteEdgeChains::Chain>& someChains, double aDelta)
		{
			for (const SilhouetteEdgeChains::Chain& chain : someChains)
			{
				const MathVector3d axis = chain.mEnd - chain.mStart;
				for (size_t i = 0; i < chain.mSegments.size(); i++)
				{
					const Segment& s = someSegments[chain.mSegments[i]];
					if ((s.mEnd - s.mStart).dot(axis) * chain.mOrientations[i] <= 0.0)
						return false;
					for (const MathVector3d& p : { s.mStart, s.mEnd })
						if (MathVector3d::cross(p - chain.mStart, axis).getNorm() > aDelta * axis.getNorm() * (1.0 + 1e-9))
							return false;
				}
			}
			return true;
		};

		/* The boundary of a triangle of size 0.1 cut in 8 pieces per side, its points moved by the rounding of floats
		(as SINGLE_TRIANGLE_04): the 24 pieces, in any order and either way, are its 3 sides. */
		const double delta = 8.0 * double(std::numeric_limits<float>::epsilon()) * 0.1;
		const MathVector3d corners[3] = { MathVector3d(0.0, 0.0866, -0.05), MathVector3d(0.0, 0.0, 0.1), MathVector3d(0.0, -0.0866, -0.05) };
		std::mt19937 generator(11);
		std::uniform_real_distribution<double> noise(-3e-9, 3e-9);
		std::vector<MathVector3d> points;
		for (int side = 0; side < 3; side++)
			for (int i = 0; i < 8; i++)
			{
				const double t = i / 8.0;
				const MathVector3d p = corners[side] * (1.0 - t) + corners[(side + 1) % 3] * t;
				points.push_back(MathVector3d(double(float(p.x + noise(generator))), double(float(p.y + noise(generator))), double(float(p.z + noise(generator)))));
			}
		std::vector<std::pair<size_t, size_t>> edges;
		for (size_t i = 0; i < 24; i++)
			edges.push_back(i % 3 == 0 ? std::make_pair((i + 1) % 24, i) : std::make_pair(i, (i + 1) % 24));
		std::shuffle(edges.begin(), edges.end(), generator);
		std::vector<Segment> segments = polyline(points, edges);
		SilhouetteEdgeChains::build(segments, delta, chains);
		INCIDENCE_CHECK(chains.size() == 3);
		INCIDENCE_CHECK(chains[0].mSegments.size() == 8 && chains[1].mSegments.size() == 8 && chains[2].mSegments.size() == 8);
		INCIDENCE_CHECK(isConsistent(segments, chains, delta));
		// no distance, no chain
		SilhouetteEdgeChains::build(segments, 0.0, chains);
		INCIDENCE_CHECK(chains.size() == 24);

		/* A circle of 1000 pieces: each turns by far more than the distance, no chain. Of 100000 pieces: the chains
		are short, every one within the distance of its line (no drift along the curve). */
		for (size_t count : { size_t(1000), size_t(100000) })
		{
			std::vector<MathVector3d> circle;
			edges.clear();
			for (size_t i = 0; i < count; i++)
			{
				const double angle = 2.0 * M_PI * double(i) / double(count);
				circle.push_back(MathVector3d(std::cos(angle), std::sin(angle), 0.0));
				edges.push_back(std::make_pair(i, (i + 1) % count));
			}
			const double circleDelta = 8.0 * double(std::numeric_limits<float>::epsilon());
			segments = polyline(circle, edges);
			SilhouetteEdgeChains::build(segments, circleDelta, chains);
			INCIDENCE_CHECK(isConsistent(segments, chains, circleDelta));
			INCIDENCE_CHECK(count == 1000 ? chains.size() == count : chains.size() > count / 100);
		}

		// a kink of ten times the distance, a fold back, and a branch: no chain through them
		const double d = 1e-6;
		std::vector<MathVector3d> kink = { MathVector3d(0.0, 0.0, 0.0), MathVector3d(1.0, 0.0, 0.0), MathVector3d(2.0, 10.0 * d, 0.0) };
		segments = polyline(kink, { { 0, 1 }, { 1, 2 } });
		SilhouetteEdgeChains::build(segments, d, chains);
		INCIDENCE_CHECK(chains.size() == 2);
		std::vector<MathVector3d> fold = { MathVector3d(0.0, 0.0, 0.0), MathVector3d(1.0, 0.0, 0.0), MathVector3d(0.5, 0.0, 0.0) };
		segments = polyline(fold, { { 0, 1 }, { 1, 2 } });
		SilhouetteEdgeChains::build(segments, d, chains);
		INCIDENCE_CHECK(chains.size() == 2);
		std::vector<MathVector3d> branch = { MathVector3d(0.0, 0.0, 0.0), MathVector3d(1.0, 0.0, 0.0), MathVector3d(2.0, 0.0, 0.0), MathVector3d(2.0, 0.1 * d, 0.0) };
		segments = polyline(branch, { { 0, 1 }, { 1, 2 }, { 1, 3 } });
		SilhouetteEdgeChains::build(segments, d, chains);
		INCIDENCE_CHECK(chains.size() == 3);
		// within the distance, either way: one chain, the reversed piece against it
		std::vector<MathVector3d> straight = { MathVector3d(0.0, 0.0, 0.0), MathVector3d(1.0, 0.1 * d, 0.0), MathVector3d(2.0, 0.0, 0.0), MathVector3d(3.0, -0.1 * d, 0.0) };
		segments = polyline(straight, { { 1, 2 }, { 1, 0 }, { 2, 3 } });
		SilhouetteEdgeChains::build(segments, d, chains);
		INCIDENCE_CHECK(chains.size() == 1 && chains[0].mSegments.size() == 3);
		INCIDENCE_CHECK(isConsistent(segments, chains, d));
	}

	{//PluckerPolyhedron::addSplittingHyperplane: a plain add of a boundary hyperplane
		PluckerPolyhedron<MathPlucker6d> polyhedron;
		const MathPlucker6d a(MathVector3d(0.0, 0.0, 0.0), MathVector3d(1.0, 0.0, 0.0));
		const MathPlucker6d other(MathVector3d(0.0, 1.0, 0.0), MathVector3d(1.0, 1.0, 0.0));
		const size_t first = polyhedron.addSplittingHyperplane(a, false, tolerance);
		const size_t second = polyhedron.addSplittingHyperplane(other, false, tolerance);
		INCIDENCE_CHECK(second == first + 1 && polyhedron.getLinesCount() == second + 1);
	}

	{//SilhouetteEdge: a side of an edge merged the other way is the opposite side of its hyperplane
		SilhouetteEdge edge;
		INCIDENCE_CHECK(edge.getEdgeSide(ON_NEGATIVE_SIDE) == ON_NEGATIVE_SIDE);
		edge.mHyperPlaneSign = -1;
		INCIDENCE_CHECK(edge.getEdgeSide(ON_NEGATIVE_SIDE) == ON_POSITIVE_SIDE);
		INCIDENCE_CHECK(edge.getEdgeSide(ON_POSITIVE_SIDE) == ON_NEGATIVE_SIDE);
		INCIDENCE_CHECK(edge.getEdgeSide(ON_BOUNDARY) == ON_BOUNDARY);
		INCIDENCE_CHECK(edge.getEdgeSide(ON_BOTH_SIDES) == ON_BOTH_SIDES);
	}

	{//the splitter reads the incidence of a vertex with one of its facets from its description
		// two triangles facing each other: the initial cell, whose vertices lie on the edges of the two sources
		const float light[] = { -1.0f, 0.0f, 0.3f, -1.0f, 0.26f, -0.15f, -1.0f, -0.26f, -0.15f };
		const float receiver[] = { 1.0f, 0.0f, 0.3f, 1.0f, -0.26f, -0.15f, 1.0f, 0.26f, -0.15f };
		GeometryConvexPolygon a(light, 3);
		GeometryConvexPolygon b(receiver, 3);

		PluckerPolyhedron<MathPlucker6d> polyhedron;
		PluckerPolytopeBuilder<MathPlucker6d, double> builder(MathPluckerNormalization<MathPlucker6d, double>(), tolerance);
		PluckerPolytope<MathPlucker6d>* polytope = builder.build(a, b, &polyhedron);
		INCIDENCE_CHECK(polytope->getEdgeCount() > 0);

		// the hyperplane of the first edge of the light, a facet of the cell, read with an error a thousand times the
		// tolerance: the vertices lying on it must still be found on it, and the cell on one side, unsplit
		/* An error that separates two vertices of the facet: with u1, u2 the two vertices on the unit sphere, the swap of
		u1 - u2 gives a Klein product with a vertex v equal to (u1 - u2) . v, positive on the first and negative on the
		second (Cauchy-Schwarz). */
		std::vector<size_t> incident;
		for (size_t vertex : polytope->getVertices())
		{
			if (MathCombinatorial::hasFacet(polyhedron.getFacetsDescription(vertex), 0))
			{
				incident.push_back(vertex);
			}
		}
		INCIDENCE_CHECK(incident.size() >= 2);
		const MathPlucker6d u1 = polyhedron.get(incident[0]).getNormalized();
		const MathPlucker6d u2 = polyhedron.get(incident[1]).getNormalized();
		MathPlucker6d plane = polyhedron.get(0);
		plane += (u1 - u2).quadricGradient() * 1e-8;

		// the error must put the incident vertices on both sides numerically, or the check below proves nothing
		bool hasNegative = false;
		bool hasPositive = false;
		for (size_t vertex : polytope->getVertices())
		{
			if (MathCombinatorial::hasFacet(polyhedron.getFacetsDescription(vertex), 0))
			{
				const GeometryPositionType numeric = MathPredicates::getVertexPlaneRelativePosition(plane, polyhedron.get(vertex), tolerance);
				hasNegative |= numeric == ON_NEGATIVE_SIDE;
				hasPositive |= numeric == ON_POSITIVE_SIDE;
			}
		}
		INCIDENCE_CHECK(hasNegative && hasPositive);

		const size_t pointsBefore = polyhedron.getLinesCount();
		PluckerPolytope<MathPlucker6d>* left = new PluckerPolytope<MathPlucker6d>();
		PluckerPolytope<MathPlucker6d>* right = new PluckerPolytope<MathPlucker6d>();
		HelperStatisticCollector statistic;
		const GeometryPositionType result = PluckerPolytopeSplitter<MathPlucker6d, double>::split(&polyhedron, plane, polytope, left, right, 0, MathPluckerNormalization<MathPlucker6d, double>(), tolerance, &statistic);

		INCIDENCE_CHECK(result != ON_BOTH_SIDES);
		INCIDENCE_CHECK(polyhedron.getLinesCount() == pointsBefore);
		INCIDENCE_CHECK(statistic.get(INCIDENCE_COMBINATORIAL_COUNT) > 0);

		delete left;
		delete right;
		delete polytope;
	}
#undef INCIDENCE_CHECK
	return true;
}

/* The exact predicates on the points of an integer grid: the 128 bit products, the snapping, the orientation of four
points, and its agreement with the Klein product of the Plucker lines through them. */
bool MathIntegerPredicateTest(std::string&)
{
#define INTEGER_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }

	{//MathInt128
		const int64_t big = int64_t(1) << 62;
		INTEGER_CHECK(MathInt128::multiply(big, big).sign() == 1);
		INTEGER_CHECK(MathInt128::multiply(big, -big).sign() == -1);
		INTEGER_CHECK((MathInt128::multiply(big, big) - MathInt128::multiply(big, big)).sign() == 0);
		// 2^124 - (2^124 - 1): the difference is in the lowest bit
		const MathInt128 a = MathInt128::multiply(big, big);
		const MathInt128 b = MathInt128::multiply(big, big) - MathInt128(1);
		INTEGER_CHECK((a - b).sign() == 1);
		INTEGER_CHECK((b - a).sign() == -1);
		INTEGER_CHECK((MathInt128::multiply(-3, 5) + MathInt128(15)).sign() == 0);
	}

	{//MathIntegerGrid
		MathIntegerGrid grid(3.0);
		INTEGER_CHECK(grid.isValid());
		INTEGER_CHECK(grid.getExtent() >= 3.0 && grid.getExtent() < 6.0 + 1e-12);
		const MathVector3f p(0.123456789f, -2.5f, 1e-9f);
		const MathVector3f q = grid.snap(p);
		INTEGER_CHECK(grid.isOnGrid(q));
		// the floats of ordinary magnitude are already on the grid: only the tiny ones move
		INTEGER_CHECK(q.x == p.x && q.y == p.y);
		INTEGER_CHECK(q.z != p.z && std::fabs(q.z - p.z) <= 0.5 * grid.getStep());
		INTEGER_CHECK(std::fabs(q.x - p.x) <= 0.5 * grid.getStep() && std::fabs(q.z - p.z) <= 0.5 * grid.getStep());
		INTEGER_CHECK(!grid.isOnGrid(MathVector3d(0.1 * grid.getStep(), 0.0, 0.0)));
		INTEGER_CHECK(!grid.isOnGrid(MathVector3d(4.0 * grid.getExtent(), 0.0, 0.0)));
		const MathIntegerPoint i = grid.toInteger(q);
		INTEGER_CHECK(double(i.y) * grid.getStep() == double(q.y));
		INTEGER_CHECK(!MathIntegerGrid().isValid());
	}

	{//orient3d, kleinSign and areCollinear
		MathIntegerGrid grid(1.0);
		srand(7);
		auto randomPoint = [&]()
		{
			return grid.snap(MathVector3f(float(rand()) / RAND_MAX * 2.0f - 1.0f, float(rand()) / RAND_MAX * 2.0f - 1.0f, float(rand()) / RAND_MAX * 2.0f - 1.0f));
		};
		size_t compared = 0;
		for (int k = 0; k < 2000; k++)
		{
			const MathVector3f a = randomPoint(), b = randomPoint(), c = randomPoint(), d = randomPoint();
			const MathIntegerPoint ia = grid.toInteger(a), ib = grid.toInteger(b), ic = grid.toInteger(c), id = grid.toInteger(d);

			// the Klein product of the two lines, in double: its sign must be the exact one whenever it is clearly away from zero
			const double klein = MathPlucker6d(convert<MathVector3d>(a), convert<MathVector3d>(b)).dot(MathPlucker6d(convert<MathVector3d>(c), convert<MathVector3d>(d)));
			if (std::fabs(klein) > 1e-9)
			{
				INTEGER_CHECK(MathIntegerPredicates::kleinSign(ia, ib, ic, id) == (klein > 0 ? 1 : -1));
				compared++;
			}

			// a fourth point built in the plane of the three first, exactly: the orientation is exactly zero
			const MathIntegerPoint planar{ ia.x + 2 * (ib.x - ia.x) - 3 * (ic.x - ia.x), ia.y + 2 * (ib.y - ia.y) - 3 * (ic.y - ia.y), ia.z + 2 * (ib.z - ia.z) - 3 * (ic.z - ia.z) };
			INTEGER_CHECK(MathIntegerPredicates::orient3d(ia, ib, ic, planar) == 0);

			// a third point on the line of the two first
			const MathIntegerPoint aligned{ ia.x + 5 * (ib.x - ia.x), ia.y + 5 * (ib.y - ia.y), ia.z + 5 * (ib.z - ia.z) };
			INTEGER_CHECK(MathIntegerPredicates::areCollinear(ia, ib, aligned));
			INTEGER_CHECK(MathIntegerPredicates::orient3d(ia, ib, aligned, id) == 0);
		}
		INTEGER_CHECK(compared > 1900);

		// the largest grid coordinates: the products reach the top of the 128 bits without overflow
		const int64_t m = (int64_t(1) << (MathIntegerGrid::cBits - 1));
		const MathIntegerPoint o{ -m, -m, -m }, x{ m, -m, -m }, y{ -m, m, -m }, z{ -m, -m, m };
		INTEGER_CHECK(MathIntegerPredicates::orient3d(o, x, y, z) == 1);
		INTEGER_CHECK(MathIntegerPredicates::orient3d(o, y, x, z) == -1);
	}
#undef INTEGER_CHECK
	return true;
}

/* The three normalizations of the Plucker points: none, the unit hypersphere, and the chart of the source and the
receiver. A normalization multiplies a point by a positive factor of its own, so no Klein sign may change; the chart
puts the lines from the source to the receiver, and their positive combinations, at l = 1, and scales the hyperplanes
by a power of two. */
bool MathNormalizationTest(std::string&)
{
#define NORMALIZATION_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }
	typedef MathPluckerNormalization<MathPlucker6d, double> Normalization;

	// a light and a receiver facing each other, slightly tilted: the receiver on the positive side of the light plane
	const float light[] = { -1.0f, 0.0f, 0.3f, -1.1f, 0.26f, -0.15f, -0.9f, -0.26f, -0.15f };
	const float receiver[] = { 1.0f, 0.0f, 0.3f, 1.2f, -0.26f, -0.15f, 0.9f, 0.26f, -0.15f };
	GeometryConvexPolygon a(light, 3);
	GeometryConvexPolygon b(receiver, 3);
	if (a.getPlane().dot(b.getVertex(0)) < 0.0)
	{
		// the windings decide the planes: turn them so that each polygon faces the other, as the query does
		a = GeometryConvexPolygon(std::vector<MathVector3d>{ a.getVertex(0), a.getVertex(2), a.getVertex(1) });
	}
	if (b.getPlane().dot(a.getVertex(0)) < 0.0)
	{
		b = GeometryConvexPolygon(std::vector<MathVector3d>{ b.getVertex(0), b.getVertex(2), b.getVertex(1) });
	}

	double margin = 0.0;
	const MathVector3d chartNormal = Normalization::computeChartNormal(a, b, margin);
	NORMALIZATION_CHECK(margin > 0.5);
	NORMALIZATION_CHECK(std::fabs(chartNormal.getNorm() - 1.0) < 1e-12);

	const Normalization none(NO_NORMALIZATION, chartNormal);
	const Normalization sphere(HYPERSPHERE_NORMALIZATION, chartNormal);
	const Normalization chart(CHART_NORMALIZATION, chartNormal);
	const Normalization* modes[3] = { &none, &sphere, &chart };

	{//the stabbing lines and their positive combinations land in the chart
		for (int i = 0; i < 3; i++)
		{
			for (int j = 0; j < 3; j++)
			{
				const MathPlucker6d line(a.getVertex(i), b.getVertex(j));
				NORMALIZATION_CHECK(chart.getChartValue(line) > 0.0);
				const MathPlucker6d inChart = chart.normalizePoint(line);
				NORMALIZATION_CHECK(std::fabs(chart.getChartValue(inChart) - 1.0) < 1e-12);

				const MathPlucker6d other = chart.normalizePoint(MathPlucker6d(a.getVertex((i + 1) % 3), b.getVertex((j + 2) % 3)));
				const MathPlucker6d combination = inChart * 0.3 + other * 0.7;
				NORMALIZATION_CHECK(std::fabs(chart.getChartValue(combination) - 1.0) < 1e-12);
			}
		}
	}

	{//a reversed line keeps its orientation: divided by |l|, not by l
		const MathPlucker6d forward(a.getVertex(0), b.getVertex(1));
		const MathPlucker6d backward(b.getVertex(1), a.getVertex(0));
		const MathPlucker6d edge(MathVector3d(0.0, -0.3, 0.1), MathVector3d(0.1, 0.4, -0.2));
		const MathPlucker6d forwardInChart = chart.normalizePoint(forward);
		const MathPlucker6d backwardInChart = chart.normalizePoint(backward);
		NORMALIZATION_CHECK(chart.getChartValue(backwardInChart) < 0.0);
		NORMALIZATION_CHECK((forwardInChart.dot(edge) > 0.0) == (forward.dot(edge) > 0.0));
		NORMALIZATION_CHECK((backwardInChart.dot(edge) > 0.0) == (backward.dot(edge) > 0.0));
	}

	{//the hyperplanes are scaled by a power of two: exactly, and their largest coordinate in [0.5, 1)
		const MathPlucker6d edge(MathVector3d(0.123, -4.56, 7.89), MathVector3d(-3.21, 6.54, -0.987));
		const MathPlucker6d scaled = chart.normalizeHyperplane(edge);
		const double c[6] = { scaled.getDirection().x, scaled.getDirection().y, scaled.getDirection().z, scaled.getLocation().x, scaled.getLocation().y, scaled.getLocation().z };
		const double o[6] = { edge.getDirection().x, edge.getDirection().y, edge.getDirection().z, edge.getLocation().x, edge.getLocation().y, edge.getLocation().z };
		double largest = 0.0;
		for (double v : c) largest = std::fmax(largest, std::fabs(v));
		NORMALIZATION_CHECK(largest >= 0.5 && largest < 1.0);
		const double ratio = c[0] / o[0];
		int exponent = 0;
		NORMALIZATION_CHECK(std::frexp(ratio, &exponent) == 0.5);
		for (int k = 0; k < 6; k++)
		{
			NORMALIZATION_CHECK(c[k] == o[k] * ratio); // exact: no rounding
		}
		// an edge parallel to the chart plane, which has no chart value, is a hyperplane like any other
		const MathPlucker6d parallel = MathPlucker6d::fromPointAndDirection(MathVector3d(0.0, 0.2, 0.1), MathVector3d::cross(chartNormal, MathVector3d(0.0, 0.0, 1.0)));
		NORMALIZATION_CHECK(std::fabs(chart.getChartValue(parallel)) < 1e-12);
		NORMALIZATION_CHECK(chart.normalizeHyperplane(parallel).getDirection().getNorm() > 0.0);
	}

	{//no Klein sign depends on the mode
		srand(11);
		auto randomPoint = []() { return MathVector3d(rand() / (double)RAND_MAX - 0.5, rand() / (double)RAND_MAX - 0.5, rand() / (double)RAND_MAX - 0.5); };
		for (int k = 0; k < 500; k++)
		{
			const MathPlucker6d line(a.getVertex(k % 3) + randomPoint() * 0.1, b.getVertex((k + 1) % 3) + randomPoint() * 0.1);
			const MathPlucker6d edge(randomPoint(), randomPoint());
			const double reference = line.dot(edge);
			if (std::fabs(reference) < 1e-9)
			{
				continue;
			}
			for (const Normalization* mode : modes)
			{
				const double value = mode->normalizePoint(line).dot(mode->normalizeHyperplane(edge));
				NORMALIZATION_CHECK((value > 0.0) == (reference > 0.0));
			}
		}
	}
#undef NORMALIZATION_CHECK
	return true;
}

/* Simulation of Simplicity in GMP rational: every sign of the perturbed scene is exact and never zero unless the
incidence is structural, the constructions carry their terms of epsilon, and a split by a hyperplane exactly through
vertices of the cell stays consistent. */
bool MathSimulationOfSimplicityTest(std::string&)
{
#ifdef ENABLE_GMP
#define SOS_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }
	typedef MathGmpRational Q;
	typedef MathPlucker6<Q> L;
	typedef MathSoS<L, Q> SoS;
	const Q tolerance = MathArithmetic<Q>::Tolerance();
	auto point = [](double x, double y, double z) { return MathVector3d(x, y, z); };

	{//the perturbation directions: deterministic, never null, different from one index to the next
		for (size_t i = 0; i < 200; i++)
		{
			SOS_CHECK(!SoS::isZero(SoS::perturbationOf(i)));
			SOS_CHECK(SoS::isZero(SoS::perturbationOf(i) - SoS::perturbationOf(i)));
		}
		size_t different = 0;
		for (size_t i = 0; i + 1 < 200; i++)
		{
			different += SoS::isZero(SoS::perturbationOf(i) - SoS::perturbationOf(i + 1)) ? 0 : 1;
		}
		SOS_CHECK(different == 199);
	}

	// a vertex: the line through a and b; a hyperplane through a meets it, exactly
	const MathVector3d a = point(-1.0, 0.25, 0.5), b = point(1.0, -0.5, 0.125), c = point(0.5, 2.0, -1.0);
	const L vertexLine(a, b);
	const L plane(a, c);
	const L u = SoS::perturbationOf(42);
	SOS_CHECK(getExactSign(plane.dot(vertexLine)) == 0);

	PluckerPolyhedron<L> points;
	points.setSymbolic(true);
	const size_t planeIndex = points.add(plane, ON_BOUNDARY, false, tolerance);
	points.setPerturbation(planeIndex, u);
	const size_t vertexIndex = points.add(vertexLine, ON_BOUNDARY, false, tolerance);
	Q value(0);

	{//an accidental zero is broken at order 1, the same way every time; a structural one is a residual
		size_t order = 0;
		const int s1 = points.getSymbolicSign<Q>(plane, &u, vertexIndex, order, value);
		SOS_CHECK(s1 != 0 && order == 1);
		order = 0;
		const int s2 = points.getSymbolicSign<Q>(plane, &u, vertexIndex, order, value);
		SOS_CHECK(s2 == s1);
		// the same plane unperturbed: nothing breaks the tie
		order = 0;
		SOS_CHECK(points.getSymbolicSign<Q>(plane, nullptr, vertexIndex, order, value) == 0 && order == SoS::cOrder + 1);
	}

	{//a crossing at an end whose value vanishes at order 0: the leading term is that end, the point another one
		size_t endOrder = 0;
		Q endValue(0);
		const int sEnd = points.getSymbolicSign<Q>(plane, &u, vertexIndex, endOrder, endValue);
		// the other end: a line strictly on the other side of the plane, at order 0
		const L candidates[4] = { L(point(-1.0, 0.75, -0.5), point(1.0, 0.5, 0.5)), L(point(1.0, 0.5, 0.5), point(-1.0, 0.75, -0.5)),
		                          L(point(-1.0, -0.75, 0.5), point(1.0, 0.25, -0.5)), L(point(1.0, 0.25, -0.5), point(-1.0, -0.75, 0.5)) };
		L other = candidates[0];
		for (const L& candidate : candidates)
		{
			if (getExactSign(plane.dot(candidate)) == -sEnd)
			{
				other = candidate;
				break;
			}
		}
		const size_t otherIndex = points.add(other, ON_BOUNDARY, false, tolerance);
		size_t otherOrder = 0;
		Q otherValue(0);
		const int sOther = points.getSymbolicSign<Q>(plane, &u, otherIndex, otherOrder, otherValue);
		SOS_CHECK(sEnd != 0 && sOther != 0);
		SOS_CHECK(sEnd != sOther); // the edge crosses the perturbed plane: the case under test
		{
			const size_t crossing = sEnd < 0 ? points.addSymbolicCrossing<Q>(planeIndex, vertexIndex, otherIndex, endOrder, endValue, otherOrder, otherValue, tolerance)
			                                 : points.addSymbolicCrossing<Q>(planeIndex, otherIndex, vertexIndex, otherOrder, otherValue, endOrder, endValue, tolerance);
			// the leading term is a positive multiple of the end on the plane
			SOS_CHECK(MathPredicates::getProportionality(points.get(crossing), vertexLine, Q(0)) == 1);
			SOS_CHECK(!points.areSymbolicPointsEqual<Q>(crossing, vertexIndex));
			SOS_CHECK(!SoS::isZero(points.getSymbolicTerm(crossing, 1)));
			// it lies on the perturbed plane: every coefficient of the plane at the crossing vanishes
			size_t order = 0;
			SOS_CHECK(points.getSymbolicSign<Q>(plane, &u, crossing, order, value) == 0);
		}
	}

	{//the quadric: a line is real by construction (a residual), an interpolated point of two skew lines is not
		SOS_CHECK(points.getSymbolicQuadricSign<Q>(vertexIndex) == 0);
		const L skew(point(0.0, 1.0, 0.0), point(0.0, 1.0, 1.0));
		SOS_CHECK(getExactSign(vertexLine.dot(skew)) != 0);
		SOS_CHECK(points.getSymbolicQuadricSign<Q>(points.add(L(vertexLine + skew), ON_BOUNDARY, false, tolerance)) != 0);
	}

	{//the exact quadric crossing of an edge agrees with the double one on generic edges
		srand(5);
		auto r = []() { return rand() / (double)RAND_MAX - 0.5; };
		size_t compared = 0;
		for (int k = 0; k < 400; k++)
		{
			const MathVector3d p0 = point(r(), r(), r()), p1 = point(r(), r(), r()), p2 = point(r(), r(), r()), p3 = point(r(), r(), r());
			const L v1 = L(p0, p1) + L(p2, p3) * Q(r());
			const L v2 = L(p1, p2) + L(p3, p0) * Q(r());
			const int q1 = getExactSign(v1.dot(v1));
			const int q2 = getExactSign(v2.dot(v2));
			const GeometryPositionType e1 = q1 > 0 ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE;
			const GeometryPositionType e2 = q2 > 0 ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE;
			bool tangent = false;
			const bool exact = SoS::edgeCrossesQuadric(v1, v2, e1, e2, tangent);
			const MathPlucker6d d1 = convert<MathPlucker6d>(v1), d2 = convert<MathPlucker6d>(v2);
			const bool approximate = MathGeometry::hasPluckerEdgeWithQuadricIntersection(d1, d2, e1, e2, 1e-12);
			SOS_CHECK(!tangent);
			SOS_CHECK(exact == approximate);
			SOS_CHECK(exact == SoS::edgeCrossesQuadric(v1, v2, e1, e2, tangent, &d1, &d2)); // the filter in double changes no answer
			compared++;
		}
		SOS_CHECK(compared == 400);
	}

	{//a split of the initial cell by a perturbed hyperplane exactly through one of its vertices
		const float light[] = { -1.0f, 0.0f, 0.25f, -1.0f, 0.25f, -0.125f, -1.0f, -0.25f, -0.125f };
		const float receiver[] = { 1.0f, 0.0f, 0.25f, 1.0f, -0.25f, -0.125f, 1.0f, 0.25f, -0.125f };
		GeometryConvexPolygon lightPolygon(light, 3);
		GeometryConvexPolygon receiverPolygon(receiver, 3);

		PluckerPolyhedron<L> polyhedron;
		PluckerPolytopeBuilder<L, Q> builder(MathPluckerNormalization<L, Q>(), tolerance);
		PluckerPolytope<L>* polytope = builder.build(lightPolygon, receiverPolygon, &polyhedron);
		polyhedron.setSymbolic(true);

		// a silhouette line through the first light vertex and the interior of the receiver: it meets every VV line of that vertex
		const MathVector3d through = convert<MathVector3d>(lightPolygon.getVertex(0));
		const L silhouette(through, point(0.0, 0.0, 0.125)); // it reaches the receiver at (1, 0, 0), inside
		const size_t index = polyhedron.addSplittingHyperplane(silhouette, false, tolerance);
		polyhedron.setPerturbation(index, SoS::perturbationOf(index));

		HelperStatisticCollector statistic;
		PluckerPolytope<L>* left = new PluckerPolytope<L>();
		PluckerPolytope<L>* right = new PluckerPolytope<L>();
		const GeometryPositionType result = PluckerPolytopeSplitter<L, Q>::split(&polyhedron, silhouette, polytope, left, right, index, MathPluckerNormalization<L, Q>(), tolerance, &statistic);

		SOS_CHECK(statistic.get(SOS_TIE_BREAK_COUNT) > 0);     // the vertices of the light vertex were on the plane, exactly
		SOS_CHECK(statistic.get(SOS_RESIDUAL_COUNT) == 0);     // and the perturbation decided them all
		SOS_CHECK(statistic.get(INCIDENCE_NUMERIC_BOUNDARY_COUNT) == 0);
		SOS_CHECK(result == ON_BOTH_SIDES); // the plane goes through the cell: the split under test
		{
			// each child on its side of the perturbed plane, every vertex strictly or by its facets
			for (PluckerPolytope<L>* child : { left, right })
			{
				const GeometryPositionType side = MathPredicates::getRelativePosition(child, &polyhedron, silhouette, tolerance, index);
				SOS_CHECK(side == (child == left ? ON_NEGATIVE_SIDE : ON_POSITIVE_SIDE));
			}
		}
		delete left;
		delete right;
		delete polytope;
	}
#undef SOS_CHECK
#endif
	return true;
}

/* The lazy exact rational (MathLazyRational): the values of GMP rational, decided by intervals first.
- random expressions, built in parallel in GMP rational: the double and MPFI intervals contain the exact value, the
  exact value is the one of GMP rational, and the comparisons agree with it;
- the exact zeros (cancellations) are decided by the exact stage;
- a division by an interval holding zero, and an overflow of the double stage, are decided by the later stages;
- a deep chain gets its exact value, which prunes its expression. */
bool MathLazyRationalTest(std::string&)
{
#if defined(ENABLE_GMP)
#define LAZY_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }
	typedef MathLazyRational L;
	typedef MathGmpRational Q;

	// -1, 0 or +1 as the rational q is below, equal to or above the double d (an infinity bounds everything)
	auto compareToDouble = [](const Q& q, double d)
	{
		if (std::isinf(d)) return d > 0 ? -1 : 1;
		mpq_t t;
		mpq_init(t);
		mpq_set_d(t, d);
		const int c = mpq_cmp(q.v, t);
		mpq_clear(t);
		return c < 0 ? -1 : (c > 0 ? 1 : 0);
	};
	// the intervals of x contain q, read before the exact value of x is asked (it tightens them)
	auto encloses = [&](const L& x, const Q& q)
	{
		if (compareToDouble(q, x.lower()) < 0 || compareToDouble(q, x.upper()) > 0) return false;
#ifdef ENABLE_MPFI
		mpfi_t interval;
		mpfi_init2(interval, L::cIntervalPrecision);
		x.getInterval(interval);
		const bool inside = mpfi_is_inside_q(q.v, interval) != 0;
		mpfi_clear(interval);
#else
		const bool inside = true; // no MPFI stage
#endif
		return inside;
	};

	{//random expressions
		srand(11);
		auto leaf = [](L& x, Q& q)
		{
			const int kind = rand() % 3;
			if (kind == 0)
			{
				const double d = (rand() / (double)RAND_MAX - 0.5) * std::pow(10.0, rand() % 7 - 3);
				x = L(d);
				q = Q(d);
			}
			else if (kind == 1)
			{
				q = Q(double(rand() % 19 - 9)) / Q(double(rand() % 7 + 1)); // a rational no double is
				x = L(q);
			}
			else
			{
				const double d = double(rand() % 5 - 2);
				x = L(d);
				q = Q(d);
			}
		};
		size_t checked = 0;
		for (int trial = 0; trial < 300; trial++)
		{
			L x;
			Q q;
			leaf(x, q);
			for (int step = 0; step < 40; step++)
			{
				L y;
				Q r;
				leaf(y, r);
				switch (rand() % 5)
				{
				case 0: x = x + y; q = q + r; break;
				case 1: x = x - y; q = q - r; break;
				case 2: x = x * y; q = q * r; break;
				case 3: if (mpq_sgn(r.v) != 0) { x = x / y; q = q / r; } break;
				default: x = -x; q = -q; break;
				}
				LAZY_CHECK(encloses(x, q));
				// a comparison with a fresh value, against the exact one
				L z;
				Q s;
				leaf(z, s);
				const int expected = mpq_cmp(q.v, s.v);
				const int c = L::compare(x, z);
				LAZY_CHECK(c == (expected < 0 ? -1 : (expected > 0 ? 1 : 0)));
				checked++;
			}
			LAZY_CHECK(mpq_equal(x.exact().v, q.v) != 0);
		}
		LAZY_CHECK(checked == 300 * 40);
	}

	{//exact zeros are decided by the exact stage
		const L a(0.1), b(Q(1.0) / Q(3.0)), c(Q(-2.0) / Q(7.0));
		const size_t before = L::getStatistics().exactDecisions;
		const L z = (a + b) - a - b;
		LAZY_CHECK(z.sign() == 0);
		const L w = a * b * c - c * (b * a);
		LAZY_CHECK(w.sign() == 0);
		LAZY_CHECK(L::getStatistics().exactDecisions >= before + 2);
		// a value next to zero, beyond the double intervals, decided by the MPFI ones
		const L tiny = (a + L(1e-30)) - a;
		LAZY_CHECK(tiny.sign() > 0);
	}

	{//a division by an interval holding zero, an overflow
		const L small = L(1e-300) * L(1e-300); // underflows: its double interval holds zero
		LAZY_CHECK(small.lower() <= 0.0 && small.upper() >= 0.0);
		const L huge = L(1.0) / small;
		LAZY_CHECK(std::isinf(huge.upper()));
		LAZY_CHECK(huge > L(1e300));
		const L big = L(1e300) * L(1e300); // overflows
		LAZY_CHECK(std::isinf(big.upper()));
		LAZY_CHECK(big > L(1e308));
		LAZY_CHECK(-big < L(-1e308));
	}

	{//a deep chain: its exact value is the one of GMP rational, and computing it prunes the expression
		L x(Q(1.0) / Q(3.0));
		Q q = Q(1.0) / Q(3.0);
		const L step(0.75), shift(Q(1.0) / Q(5.0));
		const Q stepQ(0.75), shiftQ = Q(1.0) / Q(5.0);
		for (int i = 0; i < 2000; i++)
		{
			x = x * step + shift;
			q = q * stepQ + shiftQ;
		}
		LAZY_CHECK(x.hasOperands());
		LAZY_CHECK(encloses(x, q));
		LAZY_CHECK(mpq_equal(x.exact().v, q.v) != 0);
		LAZY_CHECK(!x.hasOperands());
		LAZY_CHECK(encloses(x, q));
	}

#ifdef ENABLE_MPFI
	{//the MPFI interval is allocated only for a comparison the double intervals cannot decide
		const L third = L(Q(1.0) / Q(3.0));
		const L a = third * L(3.0);
		LAZY_CHECK(a > L(0.5)); // decided by the double intervals
		LAZY_CHECK(!a.hasInterval());
		// 1/3 + 2^-80 against 1/3: far below the double precision, within the MPFI one, and not a tie
		const L b = third + L(std::ldexp(1.0, -80));
		const size_t before = L::getStatistics().intervalDecisions;
		LAZY_CHECK(b > third);
		LAZY_CHECK(L::getStatistics().intervalDecisions == before + 1);
		LAZY_CHECK(b.hasInterval());
	}

	{//a value out of a cancellation, wider in double than itself: decided by MPFI, which narrows its double interval
		const L big(1e8), small(1e-8);
		const L x = (big + small) - big; // the double interval is about [-3e-8, 3e-8]
		LAZY_CHECK(x.lower() < 0.0 && x.upper() > 0.0);
		// to_double does not take the middle of that interval (about 0) but the MPFI one
		LAZY_CHECK(std::fabs(x.to_double() - 1e-8) < 1e-20);
		LAZY_CHECK(x > L(0.0));
		LAZY_CHECK(x.lower() > 0.0 && x.upper() < 2e-8);
		// a division by it, and the nodes built from it, are bounded in double
		const L q = L(1.0) / x;
		LAZY_CHECK(std::isfinite(q.lower()) && std::isfinite(q.upper()));
		LAZY_CHECK(q > L(9.9e7) && q < L(1.01e8));
	}
#endif
#undef LAZY_CHECK
#endif
	return true;
}

#if defined(ENABLE_GMP)
/* The comparison of two values of a float arithmetic: -1, 0 or +1.*/
static int compareFloat(const MathGmpFloat& a, const MathGmpFloat& b)
{
	const int c = mpf_cmp(a.v, b.v);
	return c < 0 ? -1 : (c > 0 ? 1 : 0);
}
#ifdef ENABLE_MPFR
static int compareFloat(const MathMpfr& a, const MathMpfr& b)
{
	const int c = mpfr_cmp(a.v, b.v);
	return c < 0 ? -1 : (c > 0 ? 1 : 0);
}
#endif

/* A lazy float (MathLazyGmpFloat, MathLazyMpfr): the values of the float F, decided by intervals first. At the precision
of the queries (MathArithmetic<F>::bitsCount):
- random expressions (+ - * / and negation, magnitudes from 1e-200 to 1e200, cancellations), built in parallel in F and
  in GMP rational: the double and MPFI intervals contain the real value (the rational one), every comparison agrees
  with the eager float one, and the value of the arithmetic is bit for bit the eager float;
- the exact zeros and the cancellations beyond the precision fall through to the float values, as eagerly;
- a square root: its intervals contain the eager value, which it is bit for bit;
- a deep chain gets its float value, which prunes its expression, and its intervals still contain the real value;
- the tolerance is a leaf holding that of F. */
template<class L, class F>
static bool checkLazyFloat(const char* aName)
{
#define LAZY_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << " (" << aName << "): " #condition << std::endl; return false; }
	typedef MathGmpRational Q;
	const auto previousPrecision = F::get_default_precision();
	F::set_default_precision(MathArithmetic<F>::bitsCount());

	auto compareToDouble = [](const Q& q, double d)
	{
		if (std::isinf(d)) return d > 0 ? -1 : 1;
		mpq_t t;
		mpq_init(t);
		mpq_set_d(t, d);
		const int c = mpq_cmp(q.v, t);
		mpq_clear(t);
		return c < 0 ? -1 : (c > 0 ? 1 : 0);
	};
	// the intervals of x contain the real value q
	auto encloses = [&](const L& x, const Q& q)
	{
		if (compareToDouble(q, x.lower()) < 0 || compareToDouble(q, x.upper()) > 0) return false;
#ifdef ENABLE_MPFI
		mpfi_t interval;
		mpfi_init2(interval, L::cIntervalPrecision);
		x.getInterval(interval);
		const bool inside = mpfi_is_inside_q(q.v, interval) != 0;
		mpfi_clear(interval);
#else
		const bool inside = true; // no MPFI stage
#endif
		return inside;
	};

	{//random expressions: the real value enclosed, the comparisons and the values those of the eager float
		srand(13);
		// a leaf: a double (exact in F and in Q) of a magnitude from 1e-200 to 1e200, or a small integer
		auto leaf = [](L& x, F& f, Q& q)
		{
			double d = 0.0;
			if (rand() % 4 == 0)
			{
				d = double(rand() % 5 - 2);
			}
			else
			{
				d = (rand() / (double)RAND_MAX - 0.5) * std::pow(10.0, rand() % 401 - 200);
			}
			x = L(d);
			f = F(d);
			q = Q(d);
		};
		size_t checked = 0;
		size_t floatDecided = 0;
		for (int trial = 0; trial < 300; trial++)
		{
			L x;
			F f;
			Q q;
			leaf(x, f, q);
			for (int step = 0; step < 12; step++)
			{
				L y;
				F g;
				Q r;
				leaf(y, g, r);
				switch (rand() % 6)
				{
				case 0: x = x + y; f = f + g; q = q + r; break;
				case 1: x = x - y; f = f - g; q = q - r; break;
				case 2: x = x * y; f = f * g; q = q * r; break;
				case 3: if (mpq_sgn(r.v) != 0) { x = x / y; f = f / g; q = q / r; } break;
				case 4: { L c = x + y; F h = f + g; Q s = q + r; x = c - y; f = h - g; q = s - r; } break; // a cancellation
				default: x = -x; f = -f; q = -q; break;
				}
				LAZY_CHECK(encloses(x, q));
				// a comparison with a fresh value, against the eager float one
				L z;
				F h;
				Q s;
				leaf(z, h, s);
				const size_t before = L::getStatistics().exactDecisions;
				LAZY_CHECK(L::compare(x, z) == compareFloat(f, h));
				floatDecided += L::getStatistics().exactDecisions - before;
				LAZY_CHECK(x.sign() == compareFloat(f, F(0.0)));
				checked++;
			}
			LAZY_CHECK(compareFloat(x.exact(), f) == 0);
			LAZY_CHECK(encloses(x, q)); // a pruned float node keeps enclosing the real value
		}
		LAZY_CHECK(checked == 300 * 12);
		LAZY_CHECK(floatDecided < checked); // most decisions are taken by the intervals
	}

	{//exact zeros and cancellations beyond the precision: decided by the float values, as eagerly
		const L a(0.1), b(1e200), c(-2.0 / 7.0);
		const F af(0.1), bf(1e200), cf(-2.0 / 7.0);
		const size_t before = L::getStatistics().exactDecisions;
		const L w = a * b * c - c * (b * a);
		const F wf = af * bf * cf - cf * (bf * af);
		LAZY_CHECK(w.sign() == compareFloat(wf, F(0.0)));
		// 1e200 + 1e-200 - 1e200: the float loses 1e-200, the real value keeps it
		const L lost = (b + L(1e-200)) - b;
		const F lostf = (bf + F(1e-200)) - bf;
		LAZY_CHECK(lost.sign() == compareFloat(lostf, F(0.0)));
		LAZY_CHECK(compareFloat(lost.exact(), lostf) == 0);
		LAZY_CHECK(L::getStatistics().exactDecisions >= before + 2);
	}

	{//a square root: enclosing the eager value, which it is bit for bit
		const L two(2.0);
		const L root = two.sqrt();
		const F rootf = F(2.0).sqrt();
		LAZY_CHECK(root.lower() <= std::sqrt(2.0) && root.upper() >= std::sqrt(2.0) && root.upper() - root.lower() < 1e-15);
		LAZY_CHECK(root > L(1.414) && root < L(1.415));
		const L square = root * root - two; // a tie in the reals, not in the floats
		const F squaref = rootf * rootf - F(2.0);
		LAZY_CHECK(square.sign() == compareFloat(squaref, F(0.0)));
		LAZY_CHECK(compareFloat(root.exact(), rootf) == 0);
		LAZY_CHECK(compareFloat(MathArithmetic<L>::getSqrt(L(9.0)).exact(), F(3.0)) == 0);
	}

	{//a deep chain: its float value is the eager one, computing it prunes the expression
		L x(1.0 / 3.0);
		F f(1.0 / 3.0);
		Q q(1.0 / 3.0);
		for (int i = 0; i < 2000; i++)
		{
			x = x * L(0.75) + L(0.2);
			f = f * F(0.75) + F(0.2);
			q = q * Q(0.75) + Q(0.2);
		}
		LAZY_CHECK(x.hasOperands());
		LAZY_CHECK(encloses(x, q));
		LAZY_CHECK(compareFloat(x.exact(), f) == 0);
		LAZY_CHECK(!x.hasOperands());
		LAZY_CHECK(encloses(x, q));
	}

#ifdef ENABLE_MPFI
	{//a value out of a cancellation, wider in double than itself: decided by MPFI, which narrows its double interval
		const L big(1e8), small(1e-8);
		const L x = (big + small) - big; // the double interval is about [-3e-8, 3e-8]
		LAZY_CHECK(x.lower() < 0.0 && x.upper() > 0.0);
		// to_double does not take the middle of that interval (about 0) but the MPFI one
		LAZY_CHECK(std::fabs(x.to_double() - 1e-8) < 1e-20);
		LAZY_CHECK(x > L(0.0));
		LAZY_CHECK(x.lower() > 0.0 && x.upper() < 2e-8);
		// a division by it, and the nodes built from it, are bounded in double
		const L q = L(1.0) / x;
		LAZY_CHECK(std::isfinite(q.lower()) && std::isfinite(q.upper()));
		LAZY_CHECK(q > L(9.9e7) && q < L(1.01e8));
	}
#endif

	{//the tolerance: a leaf holding that of F
		const L tolerance = MathArithmetic<L>::Tolerance();
		LAZY_CHECK(compareFloat(tolerance.exact(), MathArithmetic<F>::Tolerance()) == 0);
		LAZY_CHECK(tolerance > L(0.0) && tolerance < L(1e-190));
		LAZY_CHECK(MathArithmetic<L>::bitsCount() == MathArithmetic<F>::bitsCount());
	}

	F::set_default_precision(previousPrecision);
#undef LAZY_CHECK
	return true;
}
#endif

bool MathLazyGmpFloatTest(std::string&)
{
#if defined(ENABLE_GMP)
	return checkLazyFloat<MathLazyGmpFloat, MathGmpFloat>("lazy GMP float");
#else
	return true;
#endif
}

bool MathLazyMpfrTest(std::string&)
{
#if defined(ENABLE_GMP) && defined(ENABLE_MPFR)
	return checkLazyFloat<MathLazyMpfr, MathMpfr>("lazy MPFR");
#else
	return true;
#endif
}

/* The built-in occluder orderings of the sequential solver (see VisibilityOccluderOrdering), on three occluders placed by
hand in a beam along x, from a light at x = -1 to a receiver at x = 1:
- A on the axis, far from the light, small;
- B off the axis, close to the light, small;
- C close to the axis, in the middle, large. */
bool MathOccluderOrderingTest(std::string&)
{
#define ORDERING_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }
	const float light[] = { -1.0f, 0.0f, 0.2f, -1.0f, 0.2f, -0.1f, -1.0f, -0.2f, -0.1f };
	const float receiver[] = { 1.0f, 0.0f, 0.2f, 1.0f, -0.2f, -0.1f, 1.0f, 0.2f, -0.1f };
	GeometryConvexPolygon lightPolygon(light, 3);
	GeometryConvexPolygon receiverPolygon(receiver, 3);
	const VisibilityOrderingContext context{ &lightPolygon, &receiverPolygon, MathVector3d(-1.0, 0.0, 0.0), MathVector3d(1.0, 0.0, 0.0) };

	const std::vector<VisibilityOccluderCandidate> candidates = []()
	{
		std::vector<VisibilityOccluderCandidate> c = {
			{ 0, nullptr, MathVector3d(0.5, 0.0, 0.0), 0.1 },   // A
			{ 1, nullptr, MathVector3d(-0.5, 0.5, 0.0), 0.1 },  // B
			{ 2, nullptr, MathVector3d(0.0, 0.2, 0.0), 0.3 } }; // C
		for (VisibilityOccluderCandidate& o : c)
		{
			o.key = o.geometryId; // one patch each
		}
		return c;
	}();
	auto order = [&](VisibilityExactQueryConfiguration::OccluderOrderingType aType, unsigned int aSeed)
	{
		std::vector<VisibilityOccluderCandidate> ordered = candidates;
		makeOccluderOrdering(aType, aSeed)->orderOccluders(ordered, context);
		std::vector<size_t> ids;
		for (const auto& c : ordered) ids.push_back(c.geometryId);
		return ids;
	};

	ORDERING_CHECK((order(VisibilityExactQueryConfiguration::GEOMETRY_ID_ORDERING, 0) == std::vector<size_t>{ 0, 1, 2 }));
	// distance to the light plane, less the radius: B 0.4, C 0.7, A 1.4
	ORDERING_CHECK((order(VisibilityExactQueryConfiguration::LIGHT_DISTANCE_ORDERING, 0) == std::vector<size_t>{ 1, 2, 0 }));
	// distance to the axis, less the radius: A 0, C 0 (A first: a tie keeps the order), B 0.4
	ORDERING_CHECK((order(VisibilityExactQueryConfiguration::BEAM_AXIS_ORDERING, 0) == std::vector<size_t>{ 0, 2, 1 }));
	// radius over the distance to the axis: A on the axis (unbounded), C 1.5, B 0.2
	ORDERING_CHECK((order(VisibilityExactQueryConfiguration::APPARENT_SIZE_ORDERING, 0) == std::vector<size_t>{ 0, 2, 1 }));
	// the random ordering: the same seed, the same order; a permutation of the three
	const std::vector<size_t> shuffled = order(VisibilityExactQueryConfiguration::RANDOM_ORDERING, 7);
	ORDERING_CHECK(shuffled == order(VisibilityExactQueryConfiguration::RANDOM_ORDERING, 7));
	std::vector<size_t> sorted = shuffled;
	std::sort(sorted.begin(), sorted.end());
	ORDERING_CHECK((sorted == std::vector<size_t>{ 0, 1, 2 }));

	/* The ray sampling ordering (see VisibilityRaySamplingOrdering), with the rays given by hand: the geometry 0 is hit
	by three rays, 1 by two of them (behind 0) and 2 by one ray of its own. 0 first; once it is processed, its rays are
	subtracted, 1 drops to nought and 2 comes next. */
	{
		VisibilitySampleRays samples;
		const SilhouetteMeshFace* none = nullptr;
		const MathVector3d a(-1.0, 0.0, 0.0), b(1.0, 0.0, 0.0);
		samples.add(a, b, { { 0, none }, { 1, none } });
		samples.add(a, b, { { 0, none }, { 1, none } });
		samples.add(a, b, { { 0, none } });
		samples.add(a, b, { { 2, none } });
		ORDERING_CHECK(!samples.add(a, b, {}));
		ORDERING_CHECK(samples.getRays().size() == 4);
		ORDERING_CHECK(samples.getCount(0) == 3 && samples.getCount(1) == 2 && samples.getCount(2) == 1);
		size_t best = 99;
		ORDERING_CHECK(samples.getBest({ 0, 1, 2 }, best) && best == 0);
		samples.subtract(0);
		ORDERING_CHECK(samples.getCount(1) == 0 && samples.getCount(2) == 1);
		ORDERING_CHECK(samples.getBest({ 1, 2 }, best) && best == 2);
		// a ray hitting a processed geometry is kept subtracted
		samples.add(a, b, { { 0, none }, { 2, none } });
		ORDERING_CHECK(samples.getCount(2) == 1);
		samples.subtract(2);
		// none hit: the smallest tie key, then the first
		samples.setTieKey(1, 0.5);
		ORDERING_CHECK(samples.getBest({ 1 }, best) && best == 1);
	}

	/* The same ordering casting its own rays: a scene of the three candidates as spheres, through a castRay of the test.
	A is on the axis and C close to it: the rays meet them, B off the beam none. The static order goes by count; the
	dynamic one subtracts what is processed. */
	{
		VisibilityOrderingStorage storage;
		VisibilityOrderingContext sampled = context;
		sampled.storage = &storage;
		sampled.rayCount = 200;
		std::mt19937 generator(3);
		sampled.sampleLine = [&](MathVector3d& aBegin, MathVector3d& anEnd)
		{
			std::uniform_real_distribution<double> u(-0.1, 0.1);
			aBegin = MathVector3d(-1.0, u(generator), u(generator));
			anEnd = MathVector3d(1.0, u(generator), u(generator));
			return true;
		};
		sampled.castRay = [&](const MathVector3d& aBegin, const MathVector3d& anEnd, VisibilitySampleHits& someHits)
		{
			someHits.clear();
			for (const auto& c : candidates)
			{
				// the distance from the center to the segment
				const MathVector3d d = anEnd - aBegin;
				const double t = std::max(0.0, std::min(1.0, (c.center - aBegin).dot(d) / d.dot(d)));
				if ((c.center - (aBegin + d * t)).getNorm() < c.radius)
				{
					someHits.push_back(std::make_pair(c.key, static_cast<const SilhouetteMeshFace*>(nullptr)));
				}
			}
			return !someHits.empty();
		};
		const std::unique_ptr<VisibilityOccluderOrdering> ordering = makeOccluderOrdering(VisibilityExactQueryConfiguration::RAY_SAMPLING_ORDERING, 0);
		ORDERING_CHECK(ordering->isDynamic());
		std::vector<VisibilityOccluderCandidate> ordered = candidates;
		ordering->orderOccluders(ordered, sampled);
		ORDERING_CHECK(storage.samples && storage.samples->getRays().size() == 200);
		// B, off the beam, is met by no ray and comes last; A and C by their counts
		const size_t countA = storage.samples->getCount(0), countC = storage.samples->getCount(2);
		ORDERING_CHECK(countA > 0 && countC > 0 && storage.samples->getCount(1) == 0 && countA != countC);
		const size_t first = countA > countC ? 0 : 2, second = 2 - first;
		ORDERING_CHECK(ordered[0].geometryId == first && ordered[1].geometryId == second && ordered[2].geometryId == 1);
		std::vector<VisibilityOccluderCandidate> remaining = candidates;
		size_t next = ordering->nextOccluder(remaining, sampled);
		ORDERING_CHECK(remaining[next].geometryId == first);
		ordering->occluderProcessed(remaining[next], sampled);
		remaining.erase(remaining.begin() + next);
		// the rays through both are subtracted with the first: the second keeps only its own
		ORDERING_CHECK(storage.samples->getCount(second) < (first == 0 ? countC : countA));
		next = ordering->nextOccluder(remaining, sampled);
		// still hit, or tied at nought with B and of a larger apparent size: the second either way
		ORDERING_CHECK(remaining[next].geometryId == second);
	}

	/* The candidates are the silhouette patches: two patches of one geometry give two candidates, keyed by their index
	among the silhouettes, each with the bounding sphere of its own faces; a patch with neither faces nor edges (faces
	outside the shaft) gives none. */
	{
		const std::vector<MathVector3f> vertices = {
			MathVector3f(0.0f, 0.0f, 0.0f), MathVector3f(1.0f, 0.0f, 0.0f), MathVector3f(0.0f, 1.0f, 0.0f),
			MathVector3f(10.0f, 0.0f, 0.0f), MathVector3f(12.0f, 0.0f, 0.0f), MathVector3f(10.0f, 2.0f, 0.0f) };
		std::vector<SilhouetteMeshFace> faces(2, SilhouetteMeshFace());
		for (int f = 0; f < 2; f++)
		{
			faces[f].setFaceIndex(f);
			for (int k = 0; k < 3; k++)
			{
				faces[f].setVertex(k, vertices.data() + 3 * f + k);
			}
		}
		SilhouetteFaceTable table;
		table.reset(&faces);
		Silhouette first(table, 5), empty(table, 5), second(table, 5);
		first.addFace(faces[0]);
		first.addEdge(&faces[0], 0);
		second.addFace(faces[1]);
		second.addEdge(&faces[1], 1);
		const std::vector<Silhouette*> silhouettes = { &first, &empty, &second };
		std::map<size_t, std::vector<Silhouette*>> groups;
		std::vector<VisibilityOccluderCandidate> patches;
		buildOccluderCandidates(silhouettes, groups, patches);
		ORDERING_CHECK(patches.size() == 2);
		ORDERING_CHECK(patches[0].key == 0 && patches[1].key == 2);
		ORDERING_CHECK(patches[0].geometryId == 5 && patches[1].geometryId == 5);
		ORDERING_CHECK(patches[0].patches->size() == 1 && (*patches[0].patches)[0] == &first && (*patches[1].patches)[0] == &second);
		ORDERING_CHECK((patches[0].center - MathVector3d(0.5, 0.5, 0.0)).getNorm() < 1e-9 && std::fabs(patches[0].radius - std::sqrt(0.5)) < 1e-9);
		ORDERING_CHECK((patches[1].center - MathVector3d(11.0, 1.0, 0.0)).getNorm() < 1e-9 && std::fabs(patches[1].radius - std::sqrt(2.0)) < 1e-9);
	}

	/* Within a face, the edges by their length in projection on the receiver, along the axis (x): the edge along x
	vanishes in projection. */
	{
		const std::vector<MathVector3f> vertices = { MathVector3f(0.0f, 0.0f, 0.0f), MathVector3f(1.0f, 0.0f, 0.0f), MathVector3f(1.0f, 0.3f, 0.0f) };
		SilhouetteMeshFace face;
		for (int k = 0; k < 3; k++)
		{
			face.setVertex(k, vertices.data() + k);
		}
		// edge 0: (0,0,0)-(1,0,0), length 0 in projection; edge 1: 0.3; edge 2: 0.3 as well (stable: 1 before 2)
		std::vector<size_t> edgesOfFace = { 0, 1, 2 };
		VisibilityRaySamplingOrdering().orderFaceEdges(face, edgesOfFace, context);
		ORDERING_CHECK((edgesOfFace == std::vector<size_t>{ 1, 2, 0 }));
		ORDERING_CHECK(std::fabs(VisibilityRaySamplingOrdering::getProjectedEdgeLength(face, 0, context)) < 1e-6);
	}
#undef ORDERING_CHECK
	return true;
}

/* The large occluders (see VisibilityLargeOccluderOrdering): the convex patches of an occluder, and the edges a patch hides
from a source. */
bool MathLargeOccluderTest(std::string&)
{
#define LARGE_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }
	typedef VisibilityLargeOccluderOrdering Large;

	// faces over a vertex array, with the neighbours given by the shared edges
	auto makeFaces = [](const std::vector<MathVector3f>& vertices, const std::vector<std::array<int, 3>>& triangles)
	{
		std::vector<SilhouetteMeshFace> faces(triangles.size(), SilhouetteMeshFace());
		for (size_t t = 0; t < triangles.size(); t++)
		{
			for (int k = 0; k < 3; k++)
			{
				faces[t].setVertex(k, vertices.data() + triangles[t][k]);
			}
		}
		for (size_t t = 0; t < triangles.size(); t++)
		{
			for (int k = 0; k < 3; k++)
			{
				const int a = triangles[t][k], b = triangles[t][(k + 1) % 3];
				for (size_t u = 0; u < triangles.size(); u++)
				{
					for (int j = 0; u != t && j < 3; j++)
					{
						if (triangles[u][j] == b && triangles[u][(j + 1) % 3] == a)
						{
							faces[t].setNeighbour(k, int(u));
						}
					}
				}
			}
		}
		return faces;
	};

	{//a unit square of two triangles is one patch; an L of three squares is not one convex patch
		const std::vector<MathVector3f> square = { MathVector3f(0, 0, 0), MathVector3f(1, 0, 0), MathVector3f(1, 1, 0), MathVector3f(0, 1, 0) };
		const std::vector<SilhouetteMeshFace> faces = makeFaces(square, { { 0, 1, 2 }, { 0, 2, 3 } });
		const std::vector<VisibilityOccluderPatch> patches = Large::buildPatches(faces, 7);
		LARGE_CHECK(patches.size() == 1);
		LARGE_CHECK(patches[0].polygon.size() == 4);
		LARGE_CHECK(patches[0].faces.size() == 2);
		LARGE_CHECK(patches[0].geometryId == 7);

		const std::vector<MathVector3f> l = { MathVector3f(0, 0, 0), MathVector3f(1, 0, 0), MathVector3f(2, 0, 0), MathVector3f(0, 1, 0),
		                                      MathVector3f(1, 1, 0), MathVector3f(2, 1, 0), MathVector3f(0, 2, 0), MathVector3f(1, 2, 0) };
		const std::vector<SilhouetteMeshFace> lFaces = makeFaces(l, { { 0, 1, 4 }, { 0, 4, 3 }, { 1, 2, 5 }, { 1, 5, 4 }, { 3, 4, 7 }, { 3, 7, 6 } });
		const std::vector<VisibilityOccluderPatch> lPatches = Large::buildPatches(lFaces, 0);
		LARGE_CHECK(lPatches.size() >= 2);
		size_t covered = 0;
		for (const auto& p : lPatches) covered += p.faces.size();
		LARGE_CHECK(covered == 6);
	}

	{//the edges a square hides from a source square
		const std::vector<MathVector3f> square = { MathVector3f(0, -1, -1), MathVector3f(0, 1, -1), MathVector3f(0, 1, 1), MathVector3f(0, -1, 1) };
		const std::vector<SilhouetteMeshFace> faces = makeFaces(square, { { 0, 1, 2 }, { 0, 2, 3 } });
		const VisibilityOccluderPatch patch = Large::buildPatches(faces, 0)[0];
		const float light[] = { -1.0f, -0.2f, -0.2f, -1.0f, 0.2f, -0.2f, -1.0f, 0.2f, 0.2f, -1.0f, -0.2f, 0.2f };
		const float receiver[] = { 3.0f, -0.2f, -0.2f, 3.0f, 0.2f, -0.2f, 3.0f, 0.2f, 0.2f, 3.0f, -0.2f, 0.2f };
		const GeometryConvexPolygon source(light, 4);
		const GeometryConvexPolygon other(receiver, 4);
		const double margin = Large::cMargin;
		// a short edge just behind the square, in its middle: hidden
		LARGE_CHECK(Large::isHiddenFrom(MathVector3d(0.5, -0.1, 0.0), MathVector3d(0.5, 0.1, 0.0), patch, source, margin));
		// an edge sticking out of the cone of the square: not hidden
		LARGE_CHECK(!Large::isHiddenFrom(MathVector3d(0.5, -0.1, 0.0), MathVector3d(0.5, 3.0, 0.0), patch, source, margin));
		// an edge in front of the square: not hidden
		LARGE_CHECK(!Large::isHiddenFrom(MathVector3d(-0.5, -0.1, 0.0), MathVector3d(-0.5, 0.1, 0.0), patch, source, margin));
		// an edge whose line from a corner of the source grazes the border of the square: not hidden (strict)
		LARGE_CHECK(!Large::isHiddenFrom(MathVector3d(1.0, 1.8, 0.0), MathVector3d(1.0, 1.7, 0.0), patch, source, margin));
		// an edge just in front of the light: the square is not between them, but it is between the edge and the receiver
		LARGE_CHECK(!Large::isHiddenFrom(MathVector3d(-0.9, -0.1, 0.0), MathVector3d(-0.9, 0.1, 0.0), patch, source, margin));
		LARGE_CHECK(Large::isHiddenFrom(MathVector3d(-0.9, -0.1, 0.0), MathVector3d(-0.9, 0.1, 0.0), patch, other, margin));
	}
#undef LARGE_CHECK
	return true;
}

/* The exact arithmetics have no tolerance: every sign is exact, and every line they decide with is exactly real.
- the tolerance of GMP rational and of the lazy rational is 0, and the query uses 0 whatever the configuration asks;
- toRealLine turns a double line into an exactly real line of the arithmetic, close to it;
- the representative line of the initial cell of two triangles is exactly on the quadric and inside the cell. */
template<class Q>
static bool checkExactTolerance(const char* aName)
{
#define EXACT_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << " (" << aName << "): " #condition << std::endl; return false; }
	typedef MathPlucker6<Q> L;
	EXACT_CHECK(getExactSign(MathArithmetic<Q>::Tolerance()) == 0);
	VisibilityExactQueryConfiguration configuration;
	configuration.tolerance = 1e-3;
	EXACT_CHECK(getExactSign(getComputationTolerance<Q>(configuration)) == 0);

	{//toRealLine: exactly real, and close to the double line
		srand(23);
		auto r = []() { return rand() / (double)RAND_MAX - 0.5; };
		for (int k = 0; k < 100; k++)
		{
			const MathPlucker6d line(MathVector3d(r(), r(), r()), MathVector3d(r(), r(), r()));
			const L real = MathGeometry::toRealLine<L, Q>(line);
			EXACT_CHECK(getExactSign(real.dot(real)) == 0);
			const MathPlucker6d back = convert<MathPlucker6d>(real);
			EXACT_CHECK((back.getDirection() - line.getDirection()).getNorm() < 1e-12);
			EXACT_CHECK((back.getLocation() - line.getLocation()).getNorm() < 1e-12);
		}
	}

	{//the representative line of a cell: exactly real, inside the cell
		const float light[] = { -1.0f, 0.0f, 0.3f, -1.0f, 0.26f, -0.15f, -1.0f, -0.26f, -0.15f };
		const float receiver[] = { 1.0f, 0.0f, 0.3f, 1.0f, -0.26f, -0.15f, 1.0f, 0.26f, -0.15f };
		GeometryConvexPolygon lightPolygon(light, 3);
		GeometryConvexPolygon receiverPolygon(receiver, 3);
		PluckerPolyhedron<L> polyhedron;
		const Q tolerance = MathArithmetic<Q>::Tolerance();
		PluckerPolytopeBuilder<L, Q> builder(MathPluckerNormalization<L, Q>(), tolerance);
		PluckerPolytope<L>* polytope = builder.build(lightPolygon, receiverPolygon, &polyhedron);
		polytope->computeEdgesIntersectingQuadric(&polyhedron, tolerance);
		EXACT_CHECK(polytope->containsRealLines());
		for (bool optimised : { false, true })
		{
			const RepresentativeLine<L> representative = MathGeometry::representativeLine<L, Q>(polytope, &polyhedron, tolerance, optimised);
			EXACT_CHECK(getExactSign(representative.line.dot(representative.line)) == 0);
			EXACT_CHECK(representative.onQuadric);
			EXACT_CHECK(representative.insideCell);
		}
		// the crossings of an edge with the quadric (the extremal stabbing lines): found in double, with no square root
		// in the exact arithmetic, and exactly real
		srand(29);
		auto r = []() { return rand() / (double)RAND_MAX - 0.5; };
		size_t found = 0;
		for (int k = 0; k < 50; k++)
		{
			const MathPlucker6d a(MathVector3d(r(), r(), r()), MathVector3d(r(), r(), r()));
			const MathPlucker6d b(MathVector3d(r(), r(), r()), MathVector3d(r(), r(), r()));
			const L v1 = convert<L>(a) + convert<L>(b) * Q(0.5);
			const L v2 = convert<L>(a) - convert<L>(b) * Q(0.5);
			const int s1 = getExactSign(v1.dot(v1)), s2 = getExactSign(v2.dot(v2));
			if (s1 == 0 || s2 == 0 || s1 == s2)
			{
				continue;
			}
			std::vector<L> crossings;
			const bool crosses = MathGeometry::findPluckerEdgeWithQuadricIntersection<L, Q>(v1, v2, s1 > 0 ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE,
			                                                                                 s2 > 0 ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE, crossings, true, tolerance);
			EXACT_CHECK(crosses);
			for (const L& c : crossings)
			{
				EXACT_CHECK(getExactSign(c.dot(c)) == 0);
				found++;
			}
		}
		EXACT_CHECK(found > 0);
		delete polytope;
	}
#undef EXACT_CHECK
	return true;
}

bool MathExactToleranceTest(std::string&)
{
#ifdef ENABLE_GMP
	if (!checkExactTolerance<MathGmpRational>("GMP rational"))
	{
		return false;
	}
#endif
#if defined(ENABLE_GMP)
	if (!checkExactTolerance<MathLazyRational>("lazy rational"))
	{
		return false;
	}
#endif
	return true;
}

/* An edge whose ends are on the same side of the quadric can cross it twice: a cell with every vertex on that side holds
real lines all the same. The edge joins (m + d) and (m - d), the quadric being m.m + d.d + 2 t m.d there: positive at both
ends, and m.m in the middle. */
template<class S>
static bool checkEdgeCrossedTwice(const char* aName)
{
	typedef MathPlucker6<S> L;
	const S tolerance = MathArithmetic<S>::Tolerance();
	// the middle of the edge on the negative side, on the positive side, then on the quadric (the edge touches it)
	const double middles[] = { -0.25, 0.25, 0.0 };
	const bool expected[] = { true, false, false };
	for (int i = 0; i < 3; i++)
	{
		if (i == 2 && !MathIsExact<S>::value)
		{
			continue; // a tangency is told from a crossing in an exact arithmetic only
		}
		PluckerPolyhedron<L> polyhedron;
		PluckerPolytope<L> polytope;
		size_t ends[2];
		for (int k = 0; k < 2; k++)
		{
			const S side(k == 0 ? 1.0 : -1.0);
			const L point(S(1), side, S(0), S(middles[i]), side, S(0));
			ends[k] = polyhedron.add(point, MathPredicates::getQuadricRelativePosition(point, tolerance), false, tolerance);
			polyhedron.initFacetsDescription(ends[k], { 100, 101, 102, 103, size_t(104 + k) });
			if (polyhedron.getQuadricRelativePosition(ends[k]) != ON_POSITIVE_SIDE)
			{
				std::cout << aName << ": the ends must be on the positive side" << std::endl;
				return false;
			}
		}
		polytope.addEdge(ends[0], ends[1], &polyhedron);
		polytope.computeEdgesIntersectingQuadric(&polyhedron, tolerance);
		if (polytope.containsRealLines() != expected[i])
		{
			std::cout << aName << ": real lines " << polytope.containsRealLines() << ", expected " << expected[i] << " (middle " << middles[i] << ")" << std::endl;
			return false;
		}
	}
	return true;
}

/* The quadric can enter a cell through a face and leave its edges alone. The cell is a quadrilateral whose diagonals
cross in m: the quadric is m.m + 1 and m.m + 4 at the ends of each, and stays above m.m + 0.8 on the sides. */
template<class S>
static bool checkFaceCrossedInside(const char* aName)
{
	typedef MathPlucker6<S> L;
	const S tolerance = MathArithmetic<S>::Tolerance();
	const double middles[] = { -0.25, 0.25, 0.0 };
	const bool expected[] = { true, false, false };
	for (int i = 0; i < 3; i++)
	{
		if (i == 2 && !MathIsExact<S>::value)
		{
			continue; // a tangency is told from a crossing in an exact arithmetic only
		}
		PluckerPolyhedron<L> polyhedron;
		PluckerPolytope<L> polytope;
		const double y[] = { 1, 0, -1, 0 };
		const double z[] = { 0, 2, 0, -2 };
		size_t corners[4];
		for (int k = 0; k < 4; k++)
		{
			const L point(S(1), S(y[k]), S(z[k]), S(middles[i]), S(y[k]), S(z[k]));
			corners[k] = polyhedron.add(point, MathPredicates::getQuadricRelativePosition(point, tolerance), false, tolerance);
			polyhedron.initFacetsDescription(corners[k], { 100, 101, 102, size_t(103 + k), size_t(103 + (k + 1) % 4) });
		}
		for (int k = 0; k < 4; k++)
		{
			polytope.addEdge(corners[k], corners[(k + 1) % 4], &polyhedron);
		}
		polytope.computeEdgesIntersectingQuadric(&polyhedron, tolerance);
		if (polytope.containsRealLines() != expected[i])
		{
			std::cout << aName << ", face crossed inside: real lines " << polytope.containsRealLines() << ", expected " << expected[i] << " (middle " << middles[i] << ")" << std::endl;
			return false;
		}
		for (const auto& segment : polytope.getEdgesIntersectingQuadric())
		{
			if (polytope.getEdges().count(segment) != 0)
			{
				std::cout << aName << ", face crossed inside: no side crosses the quadric" << std::endl;
				return false;
			}
		}
	}
	return true;
}

namespace
{
	/* A cell whose vertices are all on one side of the quadric reaches the other side by two, three or four of them (see
	MathQuadricCrossing). In the coordinates p = d + m, n = d - m, the form is (|p|^2 - |n|^2) / 2: points with n = (1, 0, 0)
	and p on a circle or a sphere a little larger than n are outside, and the middle of enough of them is inside. */
	template<class S>
	bool checkQuadricGroups(const char* aName)
	{
		typedef MathPlucker6<S> P;
		auto point = [](int px, int py, int pz, int nx, int ny, int nz)
		{
			const double k = 0.0625;
			return P(S(k * (px + nx)), S(k * (py + ny)), S(k * (pz + nz)), S(k * (px - nx)), S(k * (py - ny)), S(k * (pz - nz)));
		};
		struct Case
		{
			std::vector<P> points;
			size_t size;
		};
		const std::vector<Case> cases =
		{
			{ { point(5, 0, 0, 1, 0, 0), point(-5, 0, 0, 1, 0, 0), point(0, 5, 0, 1, 0, 0) }, 2 },
			// a triangle about the origin of p: its sides pass at 5 or more of it, its middle at 0
			{ { point(10, 0, 0, 4, 0, 0), point(-5, 9, 0, 4, 0, 0), point(-5, -9, 0, 4, 0, 0) }, 3 },
			// a regular tetrahedron: its edges pass at 10 of the origin, its faces at 5.8
			{ { point(10, 10, 10, 4, 0, 0), point(10, -10, -10, 4, 0, 0), point(-10, 10, -10, 4, 0, 0), point(-10, -10, 10, 4, 0, 0) }, 4 },
			// the same faces, reached
			{ { point(10, 10, 10, 7, 0, 0), point(10, -10, -10, 7, 0, 0), point(-10, 10, -10, 7, 0, 0), point(-10, -10, 10, 7, 0, 0) }, 3 },
			// all products of one sign, then negative products that do not suffice
			{ { point(10, 1, 0, 4, 0, 0), point(10, -1, 0, 4, 0, 0), point(10, 0, 1, 4, 0, 0), point(9, 0, 0, 0, 4, 0) }, 0 },
			{ { point(10, 0, 0, 4, 0, 0), point(-5, 9, 0, 0, 4, 0), point(10, 5, 0, 4, 0, 0) }, 0 }
		};
		bool ok = true;
		for (size_t i = 0; i < cases.size(); i++)
		{
			for (int side = 0; side < 2; side++)
			{
				std::vector<P> points = cases[i].points;
				if (side == 1)
				{
					// the moments reversed: the other side of the quadric
					for (P& x : points)
					{
						x = P(x.getDirection().x, x.getDirection().y, x.getDirection().z, S(0) - x.getLocation().x, S(0) - x.getLocation().y, S(0) - x.getLocation().z);
					}
				}
				const size_t size = MathQuadricCrossing::findSmallestGroup<P, S>(points);
				if (size != cases[i].size)
				{
					std::cout << "Error: " << aName << ", quadric group " << i << ", side " << side << ": " << size << " instead of " << cases[i].size << std::endl;
					ok = false;
				}
			}
		}
		return ok;
	}

	/* Random hulls on one side of the quadric: when no group reaches the other side, none of their points does; when one
	does, its size is 2 exactly when a segment crosses. */
	bool checkQuadricGroupsOnRandomHulls()
	{
		srand(77);
		auto r = []() { return 2.0 * (rand() / (double)RAND_MAX) - 1.0; };
		size_t counts[5] = { 0, 0, 0, 0, 0 };
		for (int k = 0; k < 4000; k++)
		{
			std::vector<MathPlucker6d> points;
			const size_t n = 3 + rand() % 5;
			while (points.size() < n)
			{
				const MathVector3d p(r(), r(), r());
				const MathVector3d q(0.45 + 0.15 * r(), 0.15 * r(), 0.15 * r());
				const MathPlucker6d x(p.x + q.x, p.y + q.y, p.z + q.z, p.x - q.x, p.y - q.y, p.z - q.z);
				if (x.dot(x) > 1e-3)
				{
					points.push_back(x);
				}
			}
			const size_t size = MathQuadricCrossing::findSmallestGroup<MathPlucker6d, double>(points);
			counts[size]++;
			bool segment = false;
			for (size_t i = 0; i < n; i++)
			{
				for (size_t j = i + 1; j < n; j++)
				{
					bool tangent = false;
					segment = segment || exactEdgeCrossesQuadric<MathPlucker6d, double>(points[i], points[j], ON_POSITIVE_SIDE, ON_POSITIVE_SIDE, tangent);
				}
			}
			bool inside = false;
			for (int sample = 0; sample < 200 && size == 0; sample++)
			{
				MathPlucker6d x = MathPlucker6d::Zero();
				for (const MathPlucker6d& point : points)
				{
					x += point * std::pow(0.5 * (r() + 1.0), 3.0);
				}
				inside = inside || x.dot(x) < -1e-9;
			}
			if (segment != (size == 2) || inside)
			{
				std::cout << "Error: random hull " << k << ": group of " << size << ", segment " << segment << ", point inside " << inside << std::endl;
				return false;
			}
		}
		std::cout << "    quadric groups of 0, 2, 3, 4 points: " << counts[0] << ", " << counts[2] << ", " << counts[3] << ", " << counts[4] << std::endl;
		return counts[0] > 0 && counts[2] > 0 && counts[3] > 0;
	}
}

bool MathEdgeCrossedTwiceTest(std::string&)
{
	bool ok = checkEdgeCrossedTwice<double>("double") && checkFaceCrossedInside<double>("double");
	ok = checkQuadricGroups<double>("double") && checkQuadricGroupsOnRandomHulls() && ok;
#ifdef ENABLE_GMP
	ok = checkEdgeCrossedTwice<MathGmpRational>("GMP rational") && ok;
	ok = checkFaceCrossedInside<MathGmpRational>("GMP rational") && ok;
	ok = checkQuadricGroups<MathGmpRational>("GMP rational") && ok;
	ok = checkQuadricGroups<MathLazyRational>("lazy rational") && ok;
	ok = checkEdgeCrossedTwice<MathLazyRational>("lazy rational") && ok;
	ok = checkFaceCrossedInside<MathLazyRational>("lazy rational") && ok;
#endif
	return ok;
}

/* The representative line of a cell that holds lines is inside it. The cells are those of two squares split by random
edges between them. A cell holds lines when the segment from the sum of its vertices to one of them crosses the quadric
inside the cell, found here by bisection: the line must then be inside, whatever the first steps of the search did. */
bool MathRepresentativeLineTest(std::string&)
{
#define LINE_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }
	typedef PluckerPolytope<MathPlucker6d> Polytope;
	const double tolerance = MathArithmetic<double>::Tolerance();
	const MathPluckerNormalization<MathPlucker6d, double> normalization;
	const float light[] = { -1, -1, -1, -1, -1, 1, -1, 1, 1, -1, 1, -1 };
	const float receiver[] = { 1, -1, -1, 1, 1, -1, 1, 1, 1, 1, -1, 1 };
	GeometryConvexPolygon a(light, 4);
	GeometryConvexPolygon b(receiver, 4);
	srand(31);
	auto r = [](double aSize) { return aSize * (2.0 * (rand() / (double)RAND_MAX) - 1.0); };
	size_t cells = 0, witnessed = 0, outside = 0;

	for (int scene = 0; scene < 60; scene++)
	{
		PluckerPolyhedron<MathPlucker6d> polyhedron;
		PluckerPolytopeBuilder<MathPlucker6d, double> builder(normalization, tolerance);
		Polytope* polytope = builder.build(a, b, &polyhedron);

		for (int depth = 0; depth < 12; depth++)
		{
			const MathPlucker6d plane(MathVector3d(r(0.7), r(0.8), r(0.8)), MathVector3d(r(0.7), r(0.8), r(0.8)));
			const size_t index = polyhedron.add(plane, ON_BOUNDARY, false, tolerance);
			Polytope* children[] = { new Polytope(), new Polytope() };
			if (PluckerPolytopeSplitter<MathPlucker6d, double>::split(&polyhedron, plane, polytope, children[0], children[1], index, normalization, tolerance) == ON_BOTH_SIDES)
			{
				Polytope* next = nullptr;
				for (Polytope* child : children)
				{
					child->computeEdgesIntersectingQuadric(&polyhedron, tolerance);
					if (!child->containsRealLines()) continue;
					cells++;
					if (next == nullptr || rand() % 2 == 0) next = child;

					std::vector<Polytope::CellFacet> facets;
					bool flat = false;
					child->getCellFacets(&polyhedron, tolerance, facets, flat);
					MathPlucker6d center = MathPlucker6d::Zero();
					for (size_t v : child->getVertices()) center += polyhedron.get(v);
					bool holdsLines = false;
					for (size_t v : child->getVertices())
					{
						const MathPlucker6d vertex = polyhedron.get(v);
						if (!(center.dot(center) * vertex.dot(vertex) < 0.0)) continue;
						double t0 = 0.0, t1 = 1.0;
						for (int k = 0; k < 60; k++)
						{
							const double t = 0.5 * (t0 + t1);
							const MathPlucker6d x = center * (1.0 - t) + vertex * t;
							(x.dot(x) * center.dot(center) > 0.0 ? t0 : t1) = t;
						}
						const RepresentativeLine<MathPlucker6d> witness = MathGeometry::verifyRepresentativeLine<MathPlucker6d, double>(center * (1.0 - t0) + vertex * t0, &polyhedron, tolerance, facets);
						holdsLines = holdsLines || (witness.insideCell && witness.margin > 1.01 * MathGeometry::cGrazingMargin);
					}
					if (holdsLines)
					{
						witnessed++;
						const RepresentativeLine<MathPlucker6d> line = MathGeometry::representativeLine<MathPlucker6d, double>(child, &polyhedron, tolerance, true);
						outside += line.insideCell && line.onQuadric ? 0 : 1;
					}
				}
				if (next != nullptr)
				{
					delete polytope;
					polytope = next;
				}
			}
			for (Polytope* child : children)
			{
				if (child != polytope) delete child;
			}
		}
		delete polytope;
	}

	std::cout << "representative line: " << cells << " cells, " << witnessed << " known to hold lines, outside " << outside << " of them" << std::endl;
	LINE_CHECK(witnessed > 100);
	LINE_CHECK(outside == 0);
#undef LINE_CHECK
	return true;
}

bool MathPluckerPerspectiveTest(std::string& )
{
    if (!checkPerspectiveAlgebra<MathPluckerPerspective6f, float>(true))
        return false;
    if (!checkPerspectiveAlgebra<MathPluckerPerspective6d, double>(true))
        return false;
#ifdef ENABLE_GMP
    if (!checkPerspectiveAlgebra<MathPluckerPerspective6<MathGmpRational>, MathGmpRational>(false))
        return false;
    if (!checkPerspectiveAlgebra<MathPluckerPerspective6<MathGmpFloat>, MathGmpFloat>(false))
        return false;
#endif
#if defined(ENABLE_GMP)
    if (!checkPerspectiveAlgebra<MathPluckerPerspective6<MathLazyRational>, MathLazyRational>(false))
        return false;
    MathGmpFloat::set_default_precision(MathArithmetic<MathGmpFloat>::bitsCount());
    if (!checkPerspectiveAlgebra<MathPluckerPerspective6<MathLazyGmpFloat>, MathLazyGmpFloat>(false))
        return false;
#endif
#ifdef ENABLE_LEDA
    if (!checkPerspectiveAlgebra<MathPluckerPerspective6<MathLedaReal>, MathLedaReal>(false))
        return false;
#endif
#ifdef ENABLE_MPFR
    MathMpfr::set_default_precision(MathArithmetic<MathMpfr>::bitsCount());
    if (!checkPerspectiveAlgebra<MathPluckerPerspective6<MathMpfr>, MathMpfr>(false))
        return false;
    if (!checkPerspectiveAlgebra<MathPluckerPerspective6<MathLazyMpfr>, MathLazyMpfr>(false))
        return false;
#endif

    if (!checkPerspectiveQueryTypes())
        return false;
    if (!checkPerspectiveScreenCell())
        return false;

    std::cout << "MathPluckerPerspectiveTest SUCCESS" << std::endl;

    return true;
}

/* The measure of the lines through two polygons (VisibilityLineMeasure): the form factor of two facing squares against its
closed form, the measures of the cells a hyperplane and two cut the lines into adding up to the whole, and the solid angle and
the area of the point and the directional lights. */
bool MathLineMeasureTest(std::string&)
{
#define MEASURE_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }
	typedef VisibilityLineMeasure Measure;
	auto square = [](double z, double side)
	{
		const double h = 0.5 * side;
		return GeometryConvexPolygon(std::vector<MathVector3d>{ MathVector3d(-h, -h, z), MathVector3d(h, -h, z), MathVector3d(h, h, z), MathVector3d(-h, h, z) });
	};
	const GeometryConvexPolygon source = square(1.0, 1.0);
	const GeometryConvexPolygon receiver = square(0.0, 1.0);

	// two parallel unit squares one apart: F = 2/(pi X Y) [ln sqrt((1+X^2)(1+Y^2)/(1+X^2+Y^2)) + X sqrt(1+Y^2) atan(X/sqrt(1+Y^2)) + Y sqrt(1+X^2) atan(Y/sqrt(1+X^2)) - X atan X - Y atan Y]
	const double X = 1.0, Y = 1.0;
	const double expected = 2.0 / (M_PI * X * Y) * (std::log(std::sqrt((1 + X * X) * (1 + Y * Y) / (1 + X * X + Y * Y)))
		+ X * std::sqrt(1 + Y * Y) * std::atan(X / std::sqrt(1 + Y * Y)) + Y * std::sqrt(1 + X * X) * std::atan(Y / std::sqrt(1 + X * X))
		- X * std::atan(X) - Y * std::atan(Y));
	for (size_t samples : { size_t(256), size_t(4096) })
	{
		Measure measure;
		measure.init(VisibilityLightType::AREA, source, receiver, MathVector3d(0, 0, -1), samples);
		MEASURE_CHECK(measure.isValid());
		// the quadrature sums the form factors from its points: the area of the square times its form factor
		const double formFactor = measure.getTotal() / 1.0;
		std::cout << "  facing squares, " << measure.getSampleCount() << " points: form factor " << formFactor << ", closed form " << expected << std::endl;
		MEASURE_CHECK(std::fabs(formFactor - expected) < (samples < 1000 ? 5e-3 : 1e-3) * expected);
		MEASURE_CHECK(std::fabs(measure.getVisiblePercentage() - 100.0) < 1e-9);
	}

	// a hyperplane between the squares, the line of an edge: its two sides add up to every line
	auto facetOf = [](const MathVector3d& a, const MathVector3d& b, double sign)
	{
		Measure::Facet facet;
		facet.direction = b - a;
		facet.location = MathVector3d::cross(a, b);
		facet.sign = sign;
		return facet;
	};
	{
		Measure measure;
		measure.init(VisibilityLightType::AREA, source, receiver, MathVector3d(0, 0, -1), 256);
		const MathVector3d a(-0.2, -1.0, 0.5), b(0.3, 1.0, 0.5), c(-1.0, 0.1, 0.4), d(1.0, -0.3, 0.6);
		double sides = 0.0;
		double quarters = 0.0;
		for (double s : { 1.0, -1.0 })
		{
			const double side = measure.measure({ facetOf(a, b, s) });
			MEASURE_CHECK(side > 0.0);
			sides += side;
			for (double t : { 1.0, -1.0 })
			{
				quarters += measure.measure({ facetOf(a, b, s), facetOf(c, d, t) });
			}
		}
		MEASURE_CHECK(std::fabs(sides - measure.getTotal()) < 1e-9 * measure.getTotal());
		MEASURE_CHECK(std::fabs(quarters - measure.getTotal()) < 1e-9 * measure.getTotal());
		// a cell lying in a hyperplane has no lines
		Measure::Facet flat = facetOf(a, b, 0.0);
		MEASURE_CHECK(measure.measure({ flat }) == 0.0);
		// the running share: a half taken away
		measure.subtractHidden(measure.measure({ facetOf(a, b, 1.0) }));
		MEASURE_CHECK(measure.getVisiblePercentage() > 0.0 && measure.getVisiblePercentage() < 100.0);
	}

	// a point light one above the center of the unit square: the solid angle 4 asin(a^2 / (a^2 + 4 d^2))
	{
		const GeometryConvexPolygon point(std::vector<MathVector3d>{ MathVector3d(0, 0, 1) });
		Measure measure;
		measure.init(VisibilityLightType::POINT, point, receiver, MathVector3d(0, 0, -1), 0);
		MEASURE_CHECK(measure.isValid());
		MEASURE_CHECK(std::fabs(measure.getTotal() - 4.0 * std::asin(1.0 / 5.0)) < 1e-12);
		const MathVector3d a(-0.2, -1.0, 0.5), b(0.3, 1.0, 0.5);
		MEASURE_CHECK(std::fabs(measure.measure({ facetOf(a, b, 1.0) }) + measure.measure({ facetOf(a, b, -1.0) }) - measure.getTotal()) < 1e-12);
	}

	// a directional light along -z: the area of the receiver, halved by the vertical plane x = 0
	{
		const GeometryConvexPolygon point(std::vector<MathVector3d>{ MathVector3d(0, 0, 1) });
		Measure measure;
		measure.init(VisibilityLightType::DIRECTIONAL, point, receiver, MathVector3d(0, 0, -1), 0);
		MEASURE_CHECK(std::fabs(measure.getTotal() - 1.0) < 1e-12);
		const double half = measure.measure({ facetOf(MathVector3d(0, -1, 0.5), MathVector3d(0, 1, 0.5), 1.0) });
		MEASURE_CHECK(std::fabs(half - 0.5) < 1e-12);
	}

	// a segment light has no measure
	{
		const GeometryConvexPolygon segment(std::vector<MathVector3d>{ MathVector3d(-0.5, 0, 1), MathVector3d(0.5, 0, 1) });
		Measure measure;
		measure.init(VisibilityLightType::AREA, segment, receiver, MathVector3d(0, 0, -1), 256);
		MEASURE_CHECK(!measure.isValid());
		MEASURE_CHECK(measure.getVisiblePercentage() < 0.0);
	}
	return true;
#undef MEASURE_CHECK
}

/* The split tree of one triangle occluder, built by hand: the three hyperplanes of its edges, the leaf of the lines
with the signs of the lines through the triangle hidden, every other one visible. From a point of the receiver, the
visible fragments of the light are the light less the central projection of the triangle from the point: their form
factor is compared with that of the exact clipped polygon, and all the fragments partition the light.*/
bool MathSplitTreeTest(std::string&)
{
#define TREE_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }
	typedef VisibilitySplitTree Tree;
	const std::vector<MathVector3d> source{ MathVector3d(-0.5, -0.5, 1), MathVector3d(0.5, -0.5, 1), MathVector3d(0.5, 0.5, 1), MathVector3d(-0.5, 0.5, 1) };
	const std::vector<MathVector3d> receiver{ MathVector3d(-2, -2, 0), MathVector3d(2, -2, 0), MathVector3d(2, 2, 0), MathVector3d(-2, 2, 0) };
	const std::vector<MathVector3d> triangle{ MathVector3d(-0.3, -0.2, 0.5), MathVector3d(0.4, -0.1, 0.5), MathVector3d(0.0, 0.35, 0.5) };
	const MathVector3d up(0, 0, 1);

	// the hyperplane of an edge, of unit norm, and the form of the line from s to x on it
	auto plane = [](const MathVector3d& a, const MathVector3d& b, MathVector3d& D, MathVector3d& L)
	{
		D = b - a;
		L = MathVector3d::cross(a, b);
		const double norm = std::sqrt(D.dot(D) + L.dot(L));
		D = D * (1.0 / norm);
		L = L * (1.0 / norm);
	};
	auto form = [](const MathVector3d& D, const MathVector3d& L, const MathVector3d& s, const MathVector3d& x)
	{
		return (x - s).dot(L) + MathVector3d::cross(s, x).dot(D);
	};
	MathVector3d D[3], L[3];
	for (int e = 0; e < 3; e++)
	{
		plane(triangle[e], triangle[(e + 1) % 3], D[e], L[e]);
	}
	// the signs of the lines through the triangle (from the center of the light through its centroid)
	const MathVector3d centroid = (triangle[0] + triangle[1] + triangle[2]) * (1.0 / 3.0);
	const MathVector3d through = centroid + (centroid - MathVector3d(0, 0, 1)) * 2.0;
	int blocked[3];
	for (int e = 0; e < 3; e++)
	{
		blocked[e] = form(D[e], L[e], MathVector3d(0, 0, 1), through) < 0.0 ? 0 : 1; // 0: left (negative)
	}

	Tree tree;
	tree.reset(VisibilityLightType::AREA, source, receiver, MathVector3d(0, 0, -1));
	std::vector<std::pair<int, int>> level{ std::make_pair(0, 0) };   // node, the sides taken so far (bits)
	for (int e = 0; e < 3; e++)
	{
		std::vector<std::pair<int, int>> next;
		for (const auto& node : level)
		{
			const std::pair<int, int> children = tree.split(node.first, D[e], L[e], triangle[e], triangle[(e + 1) % 3], size_t(e + 1));
			next.push_back(std::make_pair(children.first, node.second));
			next.push_back(std::make_pair(children.second, node.second | (1 << e)));
		}
		level = next;
	}
	const int blockedBits = blocked[0] | (blocked[1] << 1) | (blocked[2] << 2);
	for (const auto& leaf : level)
	{
		tree.setStatus(leaf.first, leaf.second == blockedBits ? VisibilityCellStatus::HIDDEN : VisibilityCellStatus::VISIBLE);
	}
	tree.finish(true);
	TREE_CHECK(tree.isValid());
	TREE_CHECK(tree.getStatistics().visible == 7 && tree.getStatistics().hidden == 1);

	// the shadow of the triangle on the light seen from x: its central projection onto the plane z = 1, clipped
	auto exactVisible = [&](const MathVector3d& x)
	{
		std::vector<MathVector3d> projected;
		for (const MathVector3d& v : triangle)
		{
			projected.push_back(x + (v - x) * ((1.0 - x.z) / (v.z - x.z)));
		}
		std::vector<MathLineHalfSpace> halfSpaces;
		const double orientation = MathVector3d::cross(projected[1] - projected[0], projected[2] - projected[0]).dot(up) > 0.0 ? 1.0 : -1.0;
		for (int e = 0; e < 3; e++)
		{
			// inside the projected triangle (where the form is negative): the cross product of its edge and the point has its orientation
			MathLineHalfSpace h;
			const MathVector3d edge = projected[(e + 1) % 3] - projected[e];
			h.gradient = MathVector3d::cross(edge, up) * orientation;
			h.constant = -h.gradient.dot(projected[e]);
			halfSpaces.push_back(h);
		}
		std::vector<MathVector3d> shadow;
		const double hidden = MathLineForms::clip(source, halfSpaces, shadow) ? MathLineForms::getFormFactor(x, up, shadow) : 0.0;
		return MathLineForms::getFormFactor(x, up, source) - hidden;
	};

	const double sourceArea = MathLineForms::getArea(source);
	double largest = 0.0;
	size_t penumbra = 0;
	for (int i = 0; i <= 20; i++)
	{
		for (int j = 0; j <= 20; j++)
		{
			const MathVector3d x(-1.5 + 0.15 * i, -1.5 + 0.15 * j, 0.0);
			Tree::Fragments fragments;
			tree.queryFromPoint(x, fragments, true);
			double area = 0.0;
			for (const auto* list : { &fragments.visible, &fragments.hidden, &fragments.undecided })
			{
				for (const auto& fragment : *list)
				{
					area += MathLineForms::getArea(fragment);
				}
			}
			TREE_CHECK(std::fabs(area - sourceArea) < 1e-9);
			const Tree::Lighting lighting = tree.light(x, up);
			const double expected = exactVisible(x);
			TREE_CHECK(std::fabs(lighting.unoccluded - MathLineForms::getFormFactor(x, up, source)) < 1e-12);
			largest = std::max(largest, std::fabs(lighting.visible - expected));
			if (lighting.visible > 1e-6 && lighting.visible < lighting.unoccluded - 1e-6)
			{
				penumbra++;
			}
		}
	}
	std::cout << "  one triangle: largest error of the visible form factor " << largest << ", " << penumbra << " of 441 points in the penumbra" << std::endl;
	TREE_CHECK(largest < 1e-9);
	TREE_CHECK(penumbra > 20);

	{//a segment light: the same tree over a source of two vertices, against point lights spread along it
		const std::vector<MathVector3d> segment{ source[0], source[2] };
		const double length = (segment[1] - segment[0]).getNorm();
		Tree line;
		line.reset(VisibilityLightType::AREA, segment, receiver, MathVector3d(0, 0, -1));
		std::vector<std::pair<int, int>> leaves{ std::make_pair(0, 0) };
		for (int e = 0; e < 3; e++)
		{
			std::vector<std::pair<int, int>> next;
			for (const auto& node : leaves)
			{
				const std::pair<int, int> children = line.split(node.first, D[e], L[e], triangle[e], triangle[(e + 1) % 3], size_t(e + 1));
				next.push_back(std::make_pair(children.first, node.second));
				next.push_back(std::make_pair(children.second, node.second | (1 << e)));
			}
			leaves = next;
		}
		for (const auto& leaf : leaves)
		{
			line.setStatus(leaf.first, leaf.second == blockedBits ? VisibilityCellStatus::HIDDEN : VisibilityCellStatus::VISIBLE);
		}
		line.finish(true);
		TREE_CHECK(line.isValid());
		const int count = 4000;
		size_t partial = 0;
		double worst = 0.0;
		for (int i = 0; i <= 10; i++)
		{
			for (int j = 0; j <= 10; j++)
			{
				const MathVector3d x(-1.5 + 0.3 * i, -1.5 + 0.3 * j, 0.0);
				double whole = 0.0, seen = 0.0;
				for (int k = 0; k < count; k++)
				{
					const MathVector3d d = segment[0] + (segment[1] - segment[0]) * ((k + 0.5) / count) - x;
					const double r = d.getNorm();
					const double part = up.dot(d) / (r * r * r) * length / count;
					// the segment from x crosses the triangle when the three edges see it on one side
					const MathVector3d a = triangle[0] - x, b = triangle[1] - x, c = triangle[2] - x;
					const double s0 = d.dot(MathVector3d::cross(a, b)), s1 = d.dot(MathVector3d::cross(b, c)), s2 = d.dot(MathVector3d::cross(c, a));
					const bool blocked = (s0 > 0.0 && s1 > 0.0 && s2 > 0.0) || (s0 < 0.0 && s1 < 0.0 && s2 < 0.0);
					whole += part;
					seen += blocked ? 0.0 : part;
				}
				const Tree::Lighting lighting = line.light(x, up);
				TREE_CHECK(whole > 0.0 && std::fabs(lighting.unoccluded - whole) < 1e-5 * whole);
				worst = std::max(worst, std::fabs(lighting.visible - seen) / whole);
				partial += seen > 0.01 * whole && seen < 0.99 * whole ? 1 : 0;
			}
		}
		std::cout << "  a segment light: largest error of the visible share " << worst << ", " << partial << " of 121 points in the penumbra" << std::endl;
		TREE_CHECK(worst < 2e-3); // two cuts, each within a step of the sum
		TREE_CHECK(partial > 5);
		// a point on the line of the segment, facing along it: 1 / r0 - 1 / r1
		const MathVector3d along = (segment[1] - segment[0]) * (1.0 / length);
		TREE_CHECK(std::fabs(MathLineForms::getSegmentIrradiance(segment[0] - along, along, segment[0], segment[1]) - (1.0 - 1.0 / (1.0 + length))) < 1e-12);
	}

	// written and read back: the same lighting everywhere, for every kind of light; a truncated stream is refused
	for (VisibilityLightType kind : { VisibilityLightType::AREA, VisibilityLightType::POINT, VisibilityLightType::DIRECTIONAL })
	{
		Tree original;
		original.reset(kind, source, receiver, MathVector3d(0.1, 0.2, -1));
		std::vector<std::pair<int, int>> leaves{ std::make_pair(0, 0) };
		for (int e = 0; e < 3; e++)
		{
			std::vector<std::pair<int, int>> next;
			for (const auto& node : leaves)
			{
				const std::pair<int, int> children = original.split(node.first, D[e], L[e], triangle[e], triangle[(e + 1) % 3], size_t(e + 1));
				next.push_back(std::make_pair(children.first, node.second));
				next.push_back(std::make_pair(children.second, node.second | (1 << e)));
			}
			leaves = next;
		}
		for (const auto& leaf : leaves)
		{
			original.setStatus(leaf.first, leaf.second == blockedBits ? VisibilityCellStatus::HIDDEN : (leaf.second == (blockedBits ^ 1) ? VisibilityCellStatus::UNDECIDED : VisibilityCellStatus::VISIBLE)); // across one edge: the leaf beyond all three holds no line
		}
		original.finish(true);
		std::stringstream stream(std::ios::in | std::ios::out | std::ios::binary);
		original.write(stream);
		const std::string bytes = stream.str();
		Tree copy;
		TREE_CHECK(copy.read(stream));
		TREE_CHECK(copy.isValid() && copy.getKind() == kind && copy.getNodes().size() == original.getNodes().size());
		TREE_CHECK(copy.getLight().getAxis() == original.getLight().getAxis() && copy.getLight().getPoint() == original.getLight().getPoint());
		size_t undecidedCount = 0;
		for (int i = 0; i <= 30; i++)
		{
			for (int j = 0; j <= 30; j++)
			{
				const MathVector3d x(-1.9 + 0.126 * i, -1.9 + 0.126 * j, 0.0);
				const Tree::Lighting a = original.light(x, up);
				const Tree::Lighting b = copy.light(x, up);
				TREE_CHECK(a.visible == b.visible && a.undecided == b.undecided && a.unoccluded == b.unoccluded && a.visited == b.visited);
				// the part of the undecided leaf is told, and is not in the visible one
				TREE_CHECK(a.visible + a.undecided <= a.unoccluded * (1.0 + 1e-9));
				undecidedCount += a.undecided > 0.0 ? 1 : 0;
			}
		}
		TREE_CHECK(undecidedCount > 0);
		std::stringstream truncated(bytes.substr(0, bytes.size() - 5), std::ios::in | std::ios::binary);
		Tree broken;
		TREE_CHECK(!broken.read(truncated) && !broken.isValid() && broken.getNodes().empty());
		std::string otherVersion = bytes;
		otherVersion[0] = char(otherVersion[0] + 1);
		std::stringstream versioned(otherVersion, std::ios::in | std::ios::binary);
		TREE_CHECK(!broken.read(versioned));
	}

	// simplify: the tree of the triangle becomes a chain of three splits, with the same light, for every kind of light
	for (VisibilityLightType kind : { VisibilityLightType::AREA, VisibilityLightType::POINT, VisibilityLightType::DIRECTIONAL })
	{
		for (int withUndecided = 0; withUndecided < 2; withUndecided++)
		{
			Tree original;
			original.reset(kind, source, receiver, MathVector3d(0.1, 0.2, -1));
			std::vector<std::pair<int, int>> leaves{ std::make_pair(0, 0) };
			for (int e = 0; e < 3; e++)
			{
				std::vector<std::pair<int, int>> next;
				for (const auto& node : leaves)
				{
					const std::pair<int, int> children = original.split(node.first, D[e], L[e], triangle[e], triangle[(e + 1) % 3], size_t(e + 1));
					next.push_back(std::make_pair(children.first, node.second));
					next.push_back(std::make_pair(children.second, node.second | (1 << e)));
				}
				leaves = next;
			}
			for (const auto& leaf : leaves)
			{
				original.setStatus(leaf.first, leaf.second == blockedBits ? VisibilityCellStatus::HIDDEN
					: (withUndecided == 1 && leaf.second == (blockedBits ^ 1) ? VisibilityCellStatus::UNDECIDED : VisibilityCellStatus::VISIBLE));
			}
			original.finish(true);
			Tree simplified = original;
			const Tree::Simplification done = simplified.simplify();
			TREE_CHECK(simplified.isValid() && done.nodesBefore == 15 && done.nodesAfter == simplified.getNodes().size() && done.failures == 0);
			if (withUndecided == 0 && kind == VisibilityLightType::AREA)
			{
				TREE_CHECK(done.nodesAfter == 7 && simplified.getStatistics().depth == 3 && simplified.getStatistics().hidden == 1 && simplified.getStatistics().visible == 3);
			}
			TREE_CHECK(done.nodesAfter < 15);
			Tree again = simplified;
			TREE_CHECK(again.simplify().nodesAfter == simplified.getNodes().size());
			std::stringstream stream(std::ios::in | std::ios::out | std::ios::binary);
			simplified.write(stream);
			Tree copy;
			TREE_CHECK(copy.read(stream) && copy.getNodes().size() == simplified.getNodes().size());
			for (size_t n = 0; n < simplified.getNodes().size(); n++)
			{
				const Tree::Node& node = simplified.getNodes()[n];
				TREE_CHECK(node.left < 0 || (node.left > int(n) && node.right > int(n) && simplified.getNodes()[node.left].parent == int(n) && simplified.getNodes()[node.right].parent == int(n)
					&& simplified.getNodes()[node.left].depth == node.depth + 1));
			}
			for (int i = 0; i <= 30; i++)
			{
				for (int j = 0; j <= 30; j++)
				{
					const MathVector3d x(-1.9 + 0.126 * i, -1.9 + 0.126 * j, 0.0);
					const Tree::Lighting a = original.light(x, up), b = simplified.light(x, up), c = copy.light(x, up);
					TREE_CHECK(std::fabs(a.visible - b.visible) < 1e-12 && std::fabs(a.undecided - b.undecided) < 1e-12 && b.visited <= a.visited);
					TREE_CHECK(b.visible == c.visible && b.undecided == c.undecided);
				}
			}
		}
	}

	{//simplify, rule by rule
		// an empty side: the split goes; the mark is kept by the file
		Tree tree1;
		tree1.reset(VisibilityLightType::AREA, source, receiver, MathVector3d(0, 0, -1));
		const std::pair<int, int> top = tree1.split(0, D[0], L[0], triangle[0], triangle[1], 1);
		const std::pair<int, int> below = tree1.split(top.first, D[1], L[1], triangle[1], triangle[2], 2);
		tree1.setEmpty(top.second);
		tree1.setStatus(below.first, VisibilityCellStatus::HIDDEN);
		tree1.setStatus(below.second, VisibilityCellStatus::VISIBLE);
		tree1.finish(true);
		std::stringstream stream(std::ios::in | std::ios::out | std::ios::binary);
		tree1.write(stream);
		Tree read1;
		TREE_CHECK(read1.read(stream) && read1.getNodes()[top.second].empty && !read1.getNodes()[top.second].removed);
		Tree kept1 = read1;   // without the option, an empty leaf is a hidden one
		const Tree::Simplification zero = kept1.simplify();
		TREE_CHECK(zero.emptySplits == 0 && kept1.getStatistics().hidden >= 1 && zero.nodesAfter == 5);
		const Tree::Simplification one = read1.simplify(true);
		TREE_CHECK(one.emptySplits == 1 && one.sameSplits == 0 && one.redundantSplits == 0 && one.nodesAfter == 3 && read1.getNodes()[0].hyperplane == 2);

		// one verdict on both sides, twice; an undecided leaf is not merged with a hidden one
		for (int k = 0; k < 2; k++)
		{
			Tree tree2;
			tree2.reset(VisibilityLightType::AREA, source, receiver, MathVector3d(0, 0, -1));
			const std::pair<int, int> a = tree2.split(0, D[0], L[0], triangle[0], triangle[1], 1);
			const std::pair<int, int> b = tree2.split(a.first, D[1], L[1], triangle[1], triangle[2], 2);
			tree2.setStatus(a.second, VisibilityCellStatus::HIDDEN);
			tree2.setStatus(b.first, VisibilityCellStatus::HIDDEN);
			tree2.setStatus(b.second, k == 0 ? VisibilityCellStatus::HIDDEN : VisibilityCellStatus::UNDECIDED);
			tree2.finish(true);
			const Tree::Simplification two = tree2.simplify();
			TREE_CHECK(k == 0 ? two.sameSplits == 2 && two.nodesAfter == 1 : two.sameSplits == 0 && tree2.getStatistics().undecided == 1);
		}

		// a tree that is not valid is left as it is
		Tree tree3;
		tree3.reset(VisibilityLightType::AREA, source, receiver, MathVector3d(0, 0, -1));
		tree3.split(0, D[0], L[0], triangle[0], triangle[1], 1);
		tree3.finish(false);
		TREE_CHECK(tree3.simplify().nodesAfter == 3 && tree3.getNodes().size() == 3);
	}

	{//random trees of the edges of random triangles: every line keeps its verdict, and the light is the same
		std::mt19937 random(5);
		std::uniform_real_distribution<double> unit(-1.0, 1.0);
		size_t before = 0, after = 0, redundant = 0, failures = 0;
		double worst = 0.0;
		for (int trial = 0; trial < 200; trial++)
		{
			Tree original;
			original.reset(VisibilityLightType::AREA, source, receiver, MathVector3d(0, 0, -1));
			std::vector<int> leaves{ 0 };
			for (int k = 0; k < 25; k++)
			{
				const size_t at = size_t(random()) % leaves.size();
				const MathVector3d a(unit(random), unit(random), 0.5 + 0.2 * unit(random)), b(unit(random), unit(random), 0.5 + 0.2 * unit(random));
				MathVector3d direction = b - a, location = MathVector3d::cross(a, b);
				const double norm = std::sqrt(direction.dot(direction) + location.dot(location));
				const std::pair<int, int> children = original.split(leaves[at], direction * (1.0 / norm), location * (1.0 / norm), a, b, size_t(k + 1));
				leaves[at] = children.first;
				leaves.push_back(children.second);
			}
			for (int leaf : leaves)
			{
				const unsigned int r = random() % 10;
				original.setStatus(leaf, r < 7 ? VisibilityCellStatus::HIDDEN : r < 9 ? VisibilityCellStatus::VISIBLE : VisibilityCellStatus::UNDECIDED);
			}
			original.finish(true);
			Tree simplified = original;
			const Tree::Simplification done = simplified.simplify();
			before += done.nodesBefore;
			after += done.nodesAfter;
			redundant += done.redundantSplits;
			failures += done.failures;
			for (int i = 0; i < 100; i++)
			{
				const MathVector3d x(1.9 * unit(random), 1.9 * unit(random), 0.0);
				const Tree::Lighting a = original.light(x, up), b = simplified.light(x, up);
				worst = std::max(worst, std::max(std::fabs(a.visible - b.visible), std::fabs(a.undecided - b.undecided)));
			}
		}
		std::cout << "  simplify, 200 random trees: " << before << " -> " << after << " nodes, " << redundant << " redundant splits, largest difference of the light " << worst << std::endl;
		TREE_CHECK(redundant > 100 && failures == 0 && worst < 1e-9);
	}

#ifdef ENABLE_CDDLIB
	{//cddlib as the referee, in rationals: no line is strictly inside a leaf before and a leaf of another verdict after
		std::mt19937 random(11);
		std::uniform_real_distribution<double> unit(-1.0, 1.0);
		// the forms of the nodes above a leaf on the lines joining the vertices, positive on its side, the largest value one
		auto getCell = [&](const Tree& aTree, int aLeaf)
		{
			std::vector<std::vector<double>> rows;
			for (int child = aLeaf, n = aTree.getNodes()[aLeaf].parent; n >= 0; child = n, n = aTree.getNodes()[n].parent)
			{
				const Tree::Node& node = aTree.getNodes()[n];
				std::vector<double> row;
				double largest = 0.0;
				for (const MathVector3d& s : source)
				{
					for (const MathVector3d& r : receiver)
					{
						const MathVector3d direction = r - s, moment = MathVector3d::cross(s, r);
						row.push_back((node.direction.dot(moment) + node.location.dot(direction)) / std::sqrt(direction.dot(direction) + moment.dot(moment)));
						largest = std::max(largest, std::fabs(row.back()));
					}
				}
				for (double& value : row)
				{
					value *= (node.left == child ? -1.0 : 1.0) / largest;
				}
				rows.push_back(row);
			}
			return rows;
		};
		size_t pairs = 0, same = 0, sameInside = 0, redundant = 0;
		double widest = -1.0;
		for (int trial = 0; trial < 12; trial++)
		{
			Tree original;
			original.reset(VisibilityLightType::AREA, source, receiver, MathVector3d(0, 0, -1));
			std::vector<int> leaves{ 0 };
			for (int k = 0; k < 14; k++)
			{
				const size_t at = size_t(random()) % leaves.size();
				const MathVector3d a(unit(random), unit(random), 0.5 + 0.2 * unit(random)), b(unit(random), unit(random), 0.5 + 0.2 * unit(random));
				MathVector3d direction = b - a, location = MathVector3d::cross(a, b);
				const double norm = std::sqrt(direction.dot(direction) + location.dot(location));
				const std::pair<int, int> children = original.split(leaves[at], direction * (1.0 / norm), location * (1.0 / norm), a, b, size_t(k + 1));
				leaves[at] = children.first;
				leaves.push_back(children.second);
			}
			for (int leaf : leaves)
			{
				original.setStatus(leaf, random() % 10 < 7 ? VisibilityCellStatus::HIDDEN : VisibilityCellStatus::VISIBLE);
			}
			original.finish(true);
			Tree simplified = original;
			redundant += simplified.simplify().redundantSplits;
			for (int before : leaves)
			{
				const std::vector<std::vector<double>> cell = getCell(original, before);
				for (size_t after = 0; after < simplified.getNodes().size(); after++)
				{
					const Tree::Node& leaf = simplified.getNodes()[after];
					if (leaf.left >= 0)
					{
						continue;
					}
					std::vector<std::vector<double>> both = getCell(simplified, int(after));
					both.insert(both.end(), cell.begin(), cell.end());
					mpq_class value;
					if (both.empty())
					{
						continue;
					}
					TREE_CHECK(computeCddlibLargestMinimum(both, value));
					if (leaf.status == original.getNodes()[before].status)
					{
						same++;
						sameInside += value > 0 ? 1 : 0;
						continue;
					}
					pairs++;
					widest = std::max(widest, value.get_d());
				}
			}
		}
		std::cout << "  simplify against cddlib: " << redundant << " redundant splits, " << pairs << " pairs of leaves of other verdicts, the widest common cell "
			<< widest << "; of the same verdict, " << sameInside << " of " << same << " share lines" << std::endl;
		TREE_CHECK(redundant > 10 && pairs > 100 && sameInside > 50 && widest < 1e-8);
	}
#endif

	// a pruned split makes a leaf again
	Tree small;
	small.reset(VisibilityLightType::AREA, source, receiver, MathVector3d(0, 0, -1));
	const std::pair<int, int> children = small.split(0, D[0], L[0], triangle[0], triangle[1], 1);
	small.split(children.first, D[1], L[1], triangle[1], triangle[2], 2);
	small.prune(0);
	small.setStatus(0, VisibilityCellStatus::VISIBLE);
	small.finish(true);
	TREE_CHECK(small.getStatistics().nodes == 1 && small.getStatistics().visible == 1);
	Tree::Fragments whole;
	small.queryFromPoint(MathVector3d(0, 0, 0), whole);
	TREE_CHECK(whole.visible.size() == 1 && std::fabs(MathLineForms::getArea(whole.visible[0]) - sourceArea) < 1e-12);
	return true;
#undef TREE_CHECK
}

/* The singular value decomposition of matrices of 6 columns, of rank 1 to 6, at several scales: the decomposition holds, the
rank is read in the singular values, and a few sweeps are enough. Without the full rank, columns become rounding noise, and
all the sweeps used to be done (see MathArithmetic::getSingularValueDecomposition).*/
bool MathSingularValueTest(std::string&)
{
#define SVD_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << ", rank " << rank << ", rows " << rowCount << ", scale " << scale << std::endl; return false; }
	std::mt19937 generator(7);
	std::uniform_real_distribution<double> uniform(-1.0, 1.0);
	int largestSweepCount = 0;
	for (double scale : { 1.0, 1e-8, 1e8 })
	{
		for (size_t rank = 1; rank <= 6; rank++)
		{
			for (size_t rowCount = rank; rowCount <= 12; rowCount++)
			{
				for (int trial = 0; trial < 100; trial++)
				{
					// rows that are combinations of rank random ones
					std::vector<std::array<double, 6>> basis(rank), rows(rowCount);
					for (auto& row : basis)
						for (double& x : row) x = uniform(generator);
					for (auto& row : rows)
					{
						row.fill(0.0);
						for (const auto& b : basis)
						{
							const double c = scale * uniform(generator);
							for (size_t i = 0; i < 6; i++) row[i] += c * b[i];
						}
					}
					std::vector<std::array<double, 6>> product = rows;
					std::array<std::array<double, 6>, 6> V;
					std::array<double, 6> sigma;
					const int sweepCount = MathArithmetic<double>::getSingularValueDecomposition<6>(product, V, sigma);
					largestSweepCount = std::max(largestSweepCount, sweepCount);
					SVD_CHECK(sweepCount <= 15);
					for (size_t i = 0; i < 6; i++)
					{
						SVD_CHECK(i == 0 || sigma[i] <= sigma[i - 1]);
						SVD_CHECK(i < rank || sigma[i] <= 1e-14 * sigma[0]);
						for (size_t j = 0; j < 6; j++)
						{
							// V is orthogonal, and so are the columns of A V, of norms sigma
							double v = 0.0, w = 0.0;
							for (size_t r = 0; r < 6; r++) v += V[r][i] * V[r][j];
							for (const auto& row : rows)
							{
								double x = 0.0, y = 0.0;
								for (size_t k = 0; k < 6; k++) { x += row[k] * V[k][i]; y += row[k] * V[k][j]; }
								w += x * y;
							}
							SVD_CHECK(std::fabs(v - (i == j ? 1.0 : 0.0)) < 1e-13);
							SVD_CHECK(std::fabs(w - (i == j ? sigma[i] * sigma[i] : 0.0)) <= 1e-13 * sigma[0] * sigma[0]);
						}
					}
				}
			}
		}
	}
	std::cout << "Singular values: " << largestSweepCount << " sweeps at most" << std::endl;
	return true;
#undef SVD_CHECK
}
