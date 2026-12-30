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
#include <array>
#include <bitset>
#include <cstdint>
#include <map>
#include <type_traits>
#include <utility>
#include <vector>
#include "math_predicates.h"
#include "geometry_convex_polygon.h"
#include "math_combinatorial.h"
#include "plucker_polytope.h"
#include "plucker_polytope_splitter.h"
#include "math_plucker_normalization.h"
#include "plucker_polyhedron.h"
#include "visibility_event_registry.h"

namespace visilib
{
    /** @brief Create the minimal polytope containing all the stabbing lines for polygon a and b */

    template <class P, class S>
    class PluckerPolytopeBuilder
    {
    public:
        /** @brief A builder of the minimal polytope. When aRegistry is given, the edges of the two polygons are recorded in it as the
        features their hyperplanes carry: the first polygon as the light, the second as the receiver.*/
        PluckerPolytopeBuilder(const MathPluckerNormalization<P, S>& aNormalization, S tolerance, VisibilityEventRegistry* aRegistry = nullptr, const MathIntegerGrid& aGrid = MathIntegerGrid());

        /** @brief Create the minimal polytope following Mora et al. An extermal stabbing line is created for each vertex pair of polygon a and b.
        @param a: first source polygon
        @param b: second source polygon
        @param polyhedron: the polyhedron that will contains all the vertices of the polytope
        @return: the created polytope
        */
        PluckerPolytope<P>* build(GeometryConvexPolygon& a, GeometryConvexPolygon& b, PluckerPolyhedron<P>* polyhedron);

        /** @brief The way the lines of the query run (see VisibilityExactQuery_::getRayAxis): the direction of the rays
        of a directional light, which needs it.*/
        void setSourceAxis(const MathVector3d& anAxis)
        {
            mSourceAxis = anAxis;
            mHasSourceAxis = true;
        }

    private:
        /** @brief Add the edges of polygon a and b as hyperplanes of the polyhedron. The approximate normal is used when the polygon is degenerated */
        void addSourcePolygonEdgesAsHyperplanes(PluckerPolyhedron<P>* aPolyhedron, const GeometryConvexPolygon& aPolygon, bool clockWise, const MathVector3d& approximateNormal, VisibilityFeature::Kind aKind);

        /** @brief Add the extremal stabbing lines of a and b as hyperplanes of the polyhedron */
        void addExtremalStabbingLines(PluckerPolytope<P>* polytope, GeometryConvexPolygon& a, GeometryConvexPolygon& b, PluckerPolyhedron<P>* polyhedron);

        /** @brief Create the initial cell of a line family from a direction, the shadow of the first source clipped by the half planes of the second.

        The rays of the family that go through both sources are the rays whose screen
        point lies in the shadow of each of them, and their cell is the intersection of
        two convex polygons, a cell of two dimensions rather than four. No vertex pair
        of the sources is ever taken for a line here, which the general builder has to
        do: the direction of the light, and the vertices of the first source, are all
        the initialization asks for. */
        void addDirectionalScreenCell(PluckerPolytope<P>* polytope, GeometryConvexPolygon& a, GeometryConvexPolygon& b, PluckerPolyhedron<P>* polyhedron);

        /** @brief Create the initial cell of the pencil of a point light, the shadow of the receiver on the screen of directions.

        The rays of the pencil that go through both sources are the rays whose direction points into the receiver: the
        point light is the pencil itself and constrains no half plane, so the cell is the fan of the rays through the
        vertices of the receiver, with no clipping, and no pair of vertices is ever taken for a line. The point is padded
        to a triangle by addSourcePolygonEdgesAsHyperplanes: two of the padding edges run through it and meet every ray of
        the pencil, the third bounds the half space of the rays going to the receiver; the facets of the corners are the
        receiver's own planes, which come after them. */
        void addPerspectiveScreenCell(PluckerPolytope<P>* polytope, GeometryConvexPolygon& a, GeometryConvexPolygon& b, PluckerPolyhedron<P>* polyhedron);

        /** @brief Add to the polyhedron the facets of the hull of the lines from the vertices of a to those of b, and to the
        description of each line those it lies on.

        The edges of the sources give some of the facets only. The others stand for no edge of the scene, but without them
        the descriptions do not tell the edges of the hull (see PluckerPolytopeSplitter::findHullEdges): the four lines
        joining the ends of an edge of a to those of an edge of b are the corners of a tetrahedron, not of a quadrilateral.

        The facets are the extreme rays of the cone of the linear forms positive on every line, found by the double
        description method: from a simplex of independent lines, each other line cuts the rays it is negative on, and adds
        one between each two neighbours it separates. When the lines span less than the whole space (a source that is a
        point or a segment), the forms are taken on independent coordinates.

        The facets have to agree with each other, or edges are lost: in an exact arithmetic they are exact, and in double they
        are found in double as long as no sign is in doubt, else on the exact lines (with GMP). They do not depend on the unit of
        the scene, on the normalization, or on how small a source is next to the other.

        The hyperplane of an edge of a source is described on the lines through its two ends (see addExtremalStabbingLines).
        Other lines lie on it when the sources touch each other's planes: they are added, or the hyperplane would be taken
        for a smaller face.*/
        void addHullFacets(const std::vector<size_t>& someVertices, const GeometryConvexPolygon& a, const GeometryConvexPolygon& b, PluckerPolyhedron<P>* aPolyhedron);

        /** @brief The facets found by findHullFacets: the coefficients of each form (on the direction, then the location of a line),
        and the lines it is zero on, as bits*/
        template<class T>
        struct HullFacets
        {
            size_t mRank = 0; /**< @brief The rank of the lines*/
            std::vector<std::pair<std::array<T, 6>, std::vector<uint64_t>>> mFacets;
        };

        /** @brief The double description of addHullFacets, in the arithmetic T, on the lines points (direction, then location).
        A strict run ends, and returns false, on the first sign the rounding of a double could have changed.*/
        template<class T>
        static bool findHullFacets(std::vector<std::array<T, 6>> points, const T& aTolerance, bool isStrict, HullFacets<T>& aHull);

        static constexpr double cRoundingValue = 1e-13;  /**< @brief The largest value taken for a rounded zero in a strict run*/
        static constexpr double cUncertainValue = 1e-9;  /**< @brief The smallest one whose sign is trusted*/

        /** @brief Create the edges from the facets representation to obtain the polytope skeleton*/
        void addEdges(PluckerPolytope<P>* polytope, const GeometryConvexPolygon& a, const GeometryConvexPolygon& b, PluckerPolyhedron<P>* aPolyhedron);

        MathPluckerNormalization<P, S> mNormalization;  /** < @brief How the points and the hyperplanes are normalized*/
        S mTolerance;         /** < @brief Tolerance used to compute the intersection with the Plucker quadric */
        VisibilityEventRegistry* mRegistry; /** < @brief Where the edges of the polygons are recorded, if any*/
        MathIntegerGrid mGrid;              /** < @brief The grid the polygons are snapped to: the lines through its points get exact predicates*/
        MathVector3d mSourceAxis;           /** < @brief The axis of the query, when given (see setSourceAxis)*/
        bool mHasSourceAxis = false;

        /** @brief Record in the polyhedron that the point anIndex is the line from a to b, when both are grid points*/
        void setInputLine(PluckerPolyhedron<P>* aPolyhedron, size_t anIndex, const MathVector3d& a, const MathVector3d& b)
        {
            if (mGrid.isOnGrid(a) && mGrid.isOnGrid(b))
            {
                aPolyhedron->setInputLine(anIndex, mGrid.toInteger(a), mGrid.toInteger(b));
            }
        }
    };

    template<class P, class S>
    inline PluckerPolytopeBuilder<P, S>::PluckerPolytopeBuilder(const MathPluckerNormalization<P, S>& aNormalization, S aTolerance, VisibilityEventRegistry* aRegistry, const MathIntegerGrid& aGrid)
        : mGrid(aGrid)
    {
        mNormalization = aNormalization;
        mTolerance = aTolerance;
        mRegistry = aRegistry;
    }

    template<class P, class S>
    inline void PluckerPolytopeBuilder<P, S>::addSourcePolygonEdgesAsHyperplanes(PluckerPolyhedron<P>* aPolyhedron, const GeometryConvexPolygon& aPolygon, bool clockWise, const MathVector3d& approximateNormal, VisibilityFeature::Kind aKind)
    {
        size_t n = aPolygon.getVertexCount();
        std::vector<MathVector3d> v;
        // which vertices are geometry: the padding of a degenerated polygon is not (v[1] always is, v[2] for a segment)
        std::vector<bool> isReal;

        if (n < 3)
        {
            // manage the case of a degenerated polygons
            v.resize(3);
            v[1] = aPolygon.getVertex(0);

            if (n == 1)
            {
                // the polygon is a single vertex. We initialize two temporary vertices
                v[0] = v[1] + MathVector3d::X();
                v[2] = v[1] + MathVector3d::Y();
            }
            else if (n == 2)
            {
                // the polygon is a single edge. We initialize one temporary vertex
                v[2] = aPolygon.getVertex(1);

                MathVector3d edge = v[2] - v[1];
                MathVector3d e1 = MathVector3d::cross(approximateNormal, edge);
                e1.normalize();
                e1 *= edge.getNorm();

                v[0] = (v[1] + v[2]) * 0.5 + e1;
            }

            /* We compute an additional vertex that will be used to add two edges to form a valid polygon, in order to make sure that each vertex of the polygon
                is at the intersection of two edges. This ensures later on, in Plucker space, that each extremal line is at the intersection of four hyperplanes of the sources, the other facets coming with addHullFacets.*/

            MathVector3d edge = v[2] - v[1];
            MathVector3d e1 = MathVector3d::cross(approximateNormal, edge);
            e1.normalize();
            e1 *= edge.getNorm();

            v[0] = (v[1] + v[2]) * 0.5 + e1;
            isReal = { false, true, n == 2 };
        }
        else
        {
            // manage the case of a regular convex polygon
            v = aPolygon.getVertices();
            isReal.assign(v.size(), true);
        }
        size_t count = v.size();

        // Compute the oriented Plucker line representation of each edge and store it in Polyhedron
        for (size_t i = 0; i < count; i++)
        {
            const MathVector3d& v1 = v[i % count];
            const MathVector3d& v2 = v[(i + 1) % count];

            P  line = clockWise ? MathGeometry::createEdgeFromPoints<P>(v1, v2) : MathGeometry::createEdgeFromPoints<P>(v2, v1);
            line = mNormalization.normalizeHyperplane(line);
            const size_t index = aPolyhedron->add(line, ON_BOUNDARY, mNormalization.isUnitNorm(), mTolerance);
            if (clockWise)
            {
                setInputLine(aPolyhedron, index, v1, v2);
            }
            else
            {
                setInputLine(aPolyhedron, index, v2, v1);
            }

            if (mRegistry != nullptr)
            {
                VisibilityFeature feature;
                feature.mKind = aKind;
                feature.mEndpoints[0] = v1;
                feature.mEndpoints[1] = v2;
                feature.mRealEndpoint[0] = isReal[i % count];
                feature.mRealEndpoint[1] = isReal[(i + 1) % count];
                // the only real edge of a padded polygon joins its two real vertices
                feature.mSynthetic = !(feature.mRealEndpoint[0] && feature.mRealEndpoint[1]);
                mRegistry->registerHyperplane(index, feature);
            }
        }
    }

    template<class P, class S>
    inline void PluckerPolytopeBuilder<P, S>::addExtremalStabbingLines(PluckerPolytope<P> * polytope, GeometryConvexPolygon & a, GeometryConvexPolygon & b, PluckerPolyhedron<P> * aPolyhedron)
    {
        // There is an extremal stabbing line passing through each vertex of polygon a and each vertex of polygon b.
        // This procedure initialize the facets of each stabbing line, which is the list of edges incident to the lines in 3D space. In Plucker space, it is list of hyperplanes that meet at
        // the Plucker point corresponding to the stabbing line

        size_t count1 = a.getVertexCount();
        size_t count2 = b.getVertexCount();

        size_t mySize1 = count1 > 3 ? count1 : 3;

        std::vector<size_t> myTemp(4);

        int myStabbingNumber = 0;

        // we iterate through all the vertex of polygon a
        for (size_t i = 0; i < count1; i++)
        {
            if (count1 > 2)
            {
                // regular case: the first two facets are the edges of the polygon a
                MathVector2i edges = a.getEdgesOfVertex(i);
                myTemp[0] = edges.x;
                myTemp[1] = edges.y;
            }
            else
            {
                // degenated case (polygon a is a single vertex or an edge): the facets are the additional edges that we have added
                myTemp[0] = i;
                myTemp[1] = i + 1;
            }

            // we iterate through all the vertex of polygon b
            for (int j = 0; j < count2; j++)
            {
                const MathVector3d& v1 = a.getVertex(i);
                const MathVector3d& v2 = b.getVertex(j);
                P  myStabbingLine(v1, v2);
                myStabbingLine = mNormalization.normalizePoint(myStabbingLine);

                polytope->addExtremalStabbingLine(myStabbingLine);
                size_t vertexIndex = aPolyhedron->add(myStabbingLine, ON_BOUNDARY, mNormalization.isUnitNorm(), mTolerance);
                setInputLine(aPolyhedron, vertexIndex, v1, v2);

                if (count2 > 2)
                {
                    // regular case: the first two facets are the edges of the polygon b
                    MathVector2i edges = b.getEdgesOfVertex(j);

                    myTemp[2] = edges.x + mySize1;
                    myTemp[3] = edges.y + mySize1;
                }
                else
                {
                    // degenated case (polygon b is a single vertex or an edge): the facets are the additional edges that we have added
                    myTemp[2] = j + mySize1;
                    myTemp[3] = j + mySize1 + 1;
                }

                aPolyhedron->initFacetsDescription(vertexIndex, myTemp);

                myStabbingNumber++;
            }
        }
    }

    template<class P, class S>
    inline PluckerPolytope<P>* PluckerPolytopeBuilder<P, S>::build(GeometryConvexPolygon & a, GeometryConvexPolygon & b, PluckerPolyhedron<P> * aPolyhedron)
    {
        PluckerPolytope<P>* myPolytope = new PluckerPolytope<P>();

        // The gravity centers are used to compute an approximated normal vector, that will be used when polygons are degenerated
        MathVector3d ga = MathGeometry::getGravityCenter(a);
        MathVector3d gb = MathGeometry::getGravityCenter(b);

        addSourcePolygonEdgesAsHyperplanes(aPolyhedron, a, true, gb - ga, VisibilityFeature::LIGHT_EDGE);
        addSourcePolygonEdgesAsHyperplanes(aPolyhedron, b, false, ga - gb, VisibilityFeature::RECEIVER_EDGE);

        if constexpr (MathPluckerCellTraits<P>::cAllLinesReal)
        {
            if constexpr (MathPluckerCellTraits<P>::cPerspectiveScreen)
            {
                addPerspectiveScreenCell(myPolytope, a, b, aPolyhedron);
            }
            else
            {
                addDirectionalScreenCell(myPolytope, a, b, aPolyhedron);
            }

            if (myPolytope->getVertices().empty())
            {
                /* The shadows do not meet: no ray of the light goes through both
                sources, and the empty cell is the answer, not an error waiting to
                be asserted. */
                return myPolytope;
            }
        }
        else
        {
            addExtremalStabbingLines(myPolytope, a, b, aPolyhedron);
            addEdges(myPolytope, a, b, aPolyhedron);
        }

        myPolytope->computeEdgesIntersectingQuadric(aPolyhedron, mTolerance);
        myPolytope->checkValidity(aPolyhedron, mNormalization.isUnitNorm(), mTolerance);

        return myPolytope;
    }

    template<class P, class S>
    inline void PluckerPolytopeBuilder<P, S>::addPerspectiveScreenCell(PluckerPolytope<P>* polytope, GeometryConvexPolygon & a, GeometryConvexPolygon & b, PluckerPolyhedron<P> * aPolyhedron)
    {
        const size_t countA = a.getVertexCount();
        const size_t countB = b.getVertexCount();

        // the light is the single vertex of the first source (see runExactQuery); a pencil aimed at a point or a segment
        // draws a point or a line on the screen, and keeps the general path
        V_ASSERT(countA == 1);
        V_ASSERT(countB >= 3);
        if (countA != 1 || countB < 3)
        {
            return;
        }

        const MathVector3_<S> myO = convert<MathVector3_<S>>(a.getVertex(0));

        // the ray through each vertex of the receiver; two names of one ray (a receiver seen edge on) come down to one
        std::vector<P> cell;
        for (size_t i = 0; i < countB; i++)
        {
            // brought to the norm the normalization keeps the vertices at: a positive scaling keeps the ray and its incidences
            const P ray = mNormalization.normalizePoint(P(myO, convert<MathVector3_<S>>(b.getVertex(i))));
            if (!cell.empty() && MathPredicates::isEdgeCollapsed(cell.back(), ray, mTolerance))
            {
                continue;
            }
            cell.push_back(ray);
        }
        if (cell.size() > 1 && MathPredicates::isEdgeCollapsed(cell.front(), cell.back(), mTolerance))
        {
            cell.pop_back();
        }
        if (cell.size() < 3)
        {
            // less than a polygon on the screen: the light has no cell to show
            return;
        }

        /* A corner lies on the planes of the receiver's edges through its vertex: the incidence asks the Klein form of
        the receiver's planes, which follow the three padding edges of the point light. */
        const size_t firstReceiverPlane = 3;
        const size_t planeCount = firstReceiverPlane + countB;

        std::vector<size_t> indices;
        for (size_t i = 0; i < cell.size(); i++)
        {
            std::vector<size_t> facets;
            for (size_t f = firstReceiverPlane; f < planeCount; f++)
            {
                if (MathPredicates::getRelativePosition(aPolyhedron->get(f).dot(cell[i]), mTolerance) == ON_BOUNDARY)
                {
                    facets.push_back(f);
                }
            }
            V_ASSERT(!facets.empty());

            const size_t vertexIndex = aPolyhedron->add(cell[i], ON_BOUNDARY, mNormalization.isUnitNorm(), mTolerance);
            aPolyhedron->initFacetsDescription(vertexIndex, facets);

            // the rays of the pencil are real: the extremal stabbing lines of the cell are its corners
            polytope->addExtremalStabbingLine(cell[i]);
            indices.push_back(vertexIndex);
        }

        // the edges join consecutive corners of the fan, each pair held by the receiver's edge between them
        for (size_t i = 0; i < indices.size(); i++)
        {
            polytope->addEdge(indices[i], indices[(i + 1) % indices.size()], aPolyhedron);
        }
    }

    template<class P, class S>
    inline void PluckerPolytopeBuilder<P, S>::addDirectionalScreenCell(PluckerPolytope<P>* polytope, GeometryConvexPolygon & a, GeometryConvexPolygon & b, PluckerPolyhedron<P> * aPolyhedron)
    {
        // The rays of the light: the axis of the query (see VisibilityExactQuery_::getRayAxis), which must be given.
        V_ASSERT(mHasSourceAxis);
        MathVector3d gb = MathGeometry::getGravityCenter(b);
        MathVector3d d = mSourceAxis;
        V_ASSERT(!d.isZero(MathArithmetic<double>::Tolerance()));

        size_t countA = a.getVertexCount();
        size_t countB = b.getVertexCount();

        // The shadow of a degenerated source is a point or a line on the screen, and
        // the cell of such a light is the work of the days after this one.
        V_ASSERT(countA >= 3 && countB >= 3);

        const MathVector3_<S> myD = convert<MathVector3_<S>>(d);

        // The center ray of the second shadow lies strictly inside all its half planes,
        // and tells each of them which side the shadow is on.
        const P refB(myD, convert<MathVector3_<S>>(gb));

        /* The screen polygon starts as the shadow of the first source, the ray of the
        family through each of its vertices, and is clipped by the half planes of the
        edges of the second. The hyperplanes of both sources were added first, in order,
        by addSourcePolygonEdgesAsHyperplanes: the edges of b are planes countA to
        countA + countB. */
        std::vector<P> screen;
        for (size_t i = 0; i < countA; i++)
        {
            screen.push_back(P(myD, convert<MathVector3_<S>>(a.getVertex(i))));
        }

        for (size_t e = 0; e < countB && !screen.empty(); e++)
        {
            const P& plane = aPolyhedron->get(countA + e);

            const S ref = plane.dot(refB);
            V_ASSERT(MathArithmetic<S>::getAbs(ref) > mTolerance);
            const bool positive = ref > S(0.0);

            std::vector<P> clipped;
            const size_t n = screen.size();

            for (size_t i = 0; i < n; i++)
            {
                const P& cur = screen[i];
                const P& next = screen[(i + 1) % n];

                const S dc = plane.dot(cur);
                const S dn = plane.dot(next);

                const bool inCur = positive ? dc >= -mTolerance : dc <= mTolerance;
                const bool inNext = positive ? dn >= -mTolerance : dn <= mTolerance;

                if (inCur)
                {
                    clipped.push_back(cur);

                    if (!inNext)
                    {
                        clipped.push_back(MathGeometry::interpolate(dc, dn, cur, next, mTolerance));
                    }
                }
                else if (inNext)
                {
                    clipped.push_back(MathGeometry::interpolate(dc, dn, cur, next, mTolerance));
                }
            }

            screen.swap(clipped);
        }

        // The debris of a clip grazing an edge, two consecutive names of the same ray,
        // come down to one vertex.
        std::vector<P> cell;
        for (size_t i = 0; i < screen.size(); i++)
        {
            if (!cell.empty() && MathPredicates::isEdgeCollapsed(cell.back(), screen[i], mTolerance))
            {
                continue;
            }
            cell.push_back(screen[i]);
        }
        if (cell.size() > 1 && MathPredicates::isEdgeCollapsed(cell.front(), cell.back(), mTolerance))
        {
            cell.pop_back();
        }

        if (cell.size() < 3)
        {
            // Less than a polygon on the screen: the light has no cell to show.
            return;
        }

        /* A vertex of the cell lies on the boundary lines of the shadow it stands at,
        whichever source they come from: the incidence asks the Klein form of every
        hyperplane, and no bookkeeping of the clip is trusted with the facets. */
        const size_t planeCount = countA + countB;

        std::vector<size_t> indices;
        for (size_t i = 0; i < cell.size(); i++)
        {
            std::vector<size_t> facets;
            for (size_t f = 0; f < planeCount; f++)
            {
                if (MathPredicates::getRelativePosition(aPolyhedron->get(f).dot(cell[i]), mTolerance) == ON_BOUNDARY)
                {
                    facets.push_back(f);
                }
            }
            V_ASSERT(!facets.empty());

            size_t vertexIndex = aPolyhedron->add(cell[i], ON_BOUNDARY, mNormalization.isUnitNorm(), mTolerance);
            aPolyhedron->initFacetsDescription(vertexIndex, facets);

            // The vertices of the family are real rays themselves, the extremal
            // stabbing lines of the cell are its own corners.
            polytope->addExtremalStabbingLine(cell[i]);

            indices.push_back(vertexIndex);
        }

        // The edges join consecutive corners of the screen polygon, each pair of them
        // held by the boundary line they lie on together.
        for (size_t i = 0; i < indices.size(); i++)
        {
            polytope->addEdge(indices[i], indices[(i + 1) % indices.size()], aPolyhedron);
        }
    }

    template<class P, class S>
    template<class T>
    inline bool PluckerPolytopeBuilder<P, S>::findHullFacets(std::vector<std::array<T, 6>> points, const T& aTolerance, bool isStrict, HullFacets<T>& aHull)
    {
        typedef std::array<T, 6> Form;
        struct Ray
        {
            Form form;                   // the values of the form on the coordinates of the lines, see below
            std::vector<uint64_t> zeros; // the lines it is zero on, among those treated, as bits
            MathPlucker6d approximation; // the form as a hyperplane in double, for the sign filter of an exact arithmetic
        };
        auto approximate = [](Ray& aRay)
        {
            if constexpr (MathHasSignFilter<T>::value)
            {
                const Form& f = aRay.form;
                aRay.approximation = MathSignFilter::approximate(MathPlucker6<T>{ f[3], f[4], f[5], f[0], f[1], f[2] });
            }
        };
        auto hasZero = [](const std::vector<uint64_t>& someZeros, size_t aLine) { return ((someZeros[aLine / 64] >> (aLine % 64)) & 1) != 0; };
        auto setZero = [](std::vector<uint64_t>& someZeros, size_t aLine) { someZeros[aLine / 64] |= uint64_t(1) << (aLine % 64); };
        /* Zero within the tolerance, on lines and forms whose largest coordinate is one. In a strict run, a value too small to be
        told from the rounding, or a rounding too large to be taken for zero, ends it: the caller has a better arithmetic.*/
        const T uncertain = isStrict ? T(cUncertainValue) : aTolerance;
        const T tolerance = isStrict ? T(cRoundingValue) : aTolerance;
        auto isUncertain = [&](const T& aMagnitude) { return isStrict && aMagnitude > tolerance && !(aMagnitude > uncertain); };
        const size_t n = points.size();
        const size_t words = (n + 63) / 64;
        auto absolute = [](const T& aValue) { return MathArithmetic<T>::getAbs(aValue); };
        auto evaluate = [](const Form& aForm, const Form& aPoint)
        {
            T sum(0.0);
            for (size_t k = 0; k < 6; k++)
            {
                sum = sum + aForm[k] * aPoint[k];
            }
            return sum;
        };
        // the scale is free: the largest coordinate is brought to one
        auto normalize = [&](Form& aForm)
        {
            T largest(0.0);
            for (const T& c : aForm)
            {
                largest = absolute(c) > largest ? absolute(c) : largest;
            }
            for (T& c : aForm)
            {
                c = c / largest;
            }
        };

        /* The location of a line is the product of two lengths, its direction one length: in another unit of the scene, the
        first outweighs the second or the reverse. The unit is chosen to make their largest coordinates equal (the forms are
        brought back at the end), then each line is scaled. An exact arithmetic needs neither, its tolerance is zero.*/
        T locationScale(1.0);
        if constexpr (!MathIsExact<T>::value)
        {
            T largestDirection(0.0);
            T largestLocation(0.0);
            for (const Form& point : points)
            {
                for (size_t k = 0; k < 3; k++)
                {
                    largestDirection = absolute(point[k]) > largestDirection ? absolute(point[k]) : largestDirection;
                    largestLocation = absolute(point[k + 3]) > largestLocation ? absolute(point[k + 3]) : largestLocation;
                }
            }
            if (largestLocation > T(0.0) && largestDirection > T(0.0))
            {
                locationScale = largestDirection / largestLocation;
            }
            for (Form& point : points)
            {
                for (size_t k = 3; k < 6; k++)
                {
                    point[k] = point[k] * locationScale;
                }
                normalize(point);
            }
        }

        // independent lines, and the coordinates that tell it, by elimination, the largest value left as the pivot
        std::vector<size_t> basis;
        std::vector<size_t> columns;
        std::vector<Form> rows = points;
        while (basis.size() < 6)
        {
            size_t line = 0;
            size_t column = 0;
            for (size_t i = 0; i < n; i++)
            {
                for (size_t k = 0; k < 6; k++)
                {
                    if (absolute(rows[i][k]) > absolute(rows[line][column]))
                    {
                        line = i;
                        column = k;
                    }
                }
            }
            if (isUncertain(absolute(rows[line][column])))
            {
                return false;
            }
            if (!(absolute(rows[line][column]) > tolerance))
            {
                break;
            }
            const Form pivot = rows[line];
            for (Form& row : rows)
            {
                const T factor = row[column] / pivot[column];
                for (size_t k = 0; k < 6; k++)
                {
                    row[k] = row[k] - factor * pivot[k];
                }
                row[column] = T(0.0);
            }
            rows[line].fill(T(0.0));
            basis.push_back(line);
            columns.push_back(column);
        }
        const size_t rank = basis.size();
        aHull.mRank = rank;
        aHull.mFacets.clear();
        if (rank < 2)
        {
            return true;
        }

        // the first rays: the form that is one on a line of the basis and zero on the others (Gauss-Jordan inversion), here on
        // the coordinates of space
        std::vector<std::vector<T>> matrix(rank, std::vector<T>(2 * rank, T(0.0)));
        for (size_t r = 0; r < rank; r++)
        {
            for (size_t c = 0; c < rank; c++)
            {
                matrix[r][c] = points[basis[r]][columns[c]];
            }
            matrix[r][rank + r] = T(1.0);
        }
        for (size_t c = 0; c < rank; c++)
        {
            size_t best = c;
            for (size_t r = c + 1; r < rank; r++)
            {
                best = absolute(matrix[r][c]) > absolute(matrix[best][c]) ? r : best;
            }
            std::swap(matrix[c], matrix[best]);
            const T pivot = matrix[c][c];
            for (T& value : matrix[c])
            {
                value = value / pivot;
            }
            for (size_t r = 0; r < rank; r++)
            {
                if (r == c)
                {
                    continue;
                }
                const T factor = matrix[r][c];
                for (size_t k = 0; k < 2 * rank; k++)
                {
                    matrix[r][k] = matrix[r][k] - factor * matrix[c][k];
                }
            }
        }
        std::vector<Form> dual(rank);
        for (size_t r = 0; r < rank; r++)
        {
            dual[r].fill(T(0.0));
            for (size_t c = 0; c < rank; c++)
            {
                dual[r][columns[c]] = matrix[c][rank + r];
            }
        }

        /* The coordinates of the lines on the basis. A source far smaller than the other makes all the lines nearly dependent,
        and the facets nearly parallel, in the coordinates of space; in these, the lines of the basis are the unit vectors.
        The rounding of the inversion is taken away by reading the coordinates of what is left. An exact arithmetic keeps the
        coordinates of space: nothing is lost there, and the numbers are shorter.*/
        std::vector<Form> coordinates(n);
        std::vector<MathPlucker6d> approximations(n);
        for (size_t i = 0; i < n; i++)
        {
            if constexpr (MathIsExact<T>::value)
            {
                coordinates[i] = points[i];
            }
            else
            {
                coordinates[i].fill(T(0.0));
                Form left = points[i];
                for (size_t pass = 0; pass < 3; pass++)
                {
                    for (size_t r = 0; r < rank; r++)
                    {
                        coordinates[i][r] = coordinates[i][r] + evaluate(dual[r], left);
                    }
                    left = points[i];
                    for (size_t r = 0; r < rank; r++)
                    {
                        for (size_t k = 0; k < 6; k++)
                        {
                            left[k] = left[k] - coordinates[i][r] * points[basis[r]][k];
                        }
                    }
                }
                normalize(coordinates[i]);
            }
            if constexpr (MathHasSignFilter<T>::value)
            {
                const Form& c = coordinates[i];
                approximations[i] = MathSignFilter::approximate(MathPlucker6<T>{ c[0], c[1], c[2], c[3], c[4], c[5] });
            }
        }

        std::vector<Ray> rays(rank);
        for (size_t r = 0; r < rank; r++)
        {
            if constexpr (MathIsExact<T>::value)
            {
                rays[r].form = dual[r];
                normalize(rays[r].form);
            }
            else
            {
                rays[r].form.fill(T(0.0));
                rays[r].form[r] = T(1.0);
            }
            approximate(rays[r]);
            rays[r].zeros.assign(words, 0);
            for (size_t other = 0; other < rank; other++)
            {
                if (other != r)
                {
                    setZero(rays[r].zeros, basis[other]);
                }
            }
        }

        for (size_t i = 0; i < n; i++)
        {
            if (std::find(basis.begin(), basis.end(), i) != basis.end())
            {
                continue;
            }
            std::vector<T> values(rays.size(), T(0.0));
            std::vector<char> hasValue(rays.size(), 0);
            std::vector<int> signs;
            auto getValue = [&](size_t aRay) -> const T&
            {
                if (hasValue[aRay] == 0)
                {
                    values[aRay] = evaluate(rays[aRay].form, coordinates[i]);
                    hasValue[aRay] = 1;
                }
                return values[aRay];
            };
            for (size_t r = 0; r < rays.size(); r++)
            {
                Ray& ray = rays[r];
                int sign = 0;
                if constexpr (MathHasSignFilter<T>::value)
                {
                    // the exact value is asked only when the double one cannot tell its sign, or below to combine two rays
                    sign = MathSignFilter::sign(ray.approximation, approximations[i]);
                }
                if (sign == 0)
                {
                    const T& value = getValue(r);
                    if (isUncertain(absolute(value)))
                    {
                        return false;
                    }
                    sign = value > tolerance ? 1 : (value < -tolerance ? -1 : 0);
                }
                signs.push_back(sign);
                if (signs.back() == 0)
                {
                    setZero(ray.zeros, i);
                }
            }
            std::vector<Ray> next;
            std::vector<uint64_t> common(words);
            std::vector<size_t> positives;
            std::vector<size_t> negatives;
            // the rays zero on each line, as bits: the other way round
            const size_t rayWords = (rays.size() + 63) / 64;
            std::vector<uint64_t> raysOf(n * rayWords, 0);
            for (size_t r = 0; r < rays.size(); r++)
            {
                if (signs[r] != 0)
                {
                    (signs[r] > 0 ? positives : negatives).push_back(r);
                }
                for (size_t w = 0; w < words; w++)
                {
                    for (uint64_t bits = rays[r].zeros[w]; bits != 0; bits &= bits - 1)
                    {
                        const size_t line = w * 64 + std::bitset<64>((bits & (~bits + 1)) - 1).count();
                        raysOf[line * rayWords + r / 64] |= uint64_t(1) << (r % 64);
                    }
                }
            }
            std::vector<uint64_t> holders(rayWords);
            for (size_t a : positives)
            {
                for (size_t b : negatives)
                {
                    // two rays are neighbours when no third one is zero on all the lines both are
                    size_t count = 0;
                    for (size_t w = 0; w < words; w++)
                    {
                        common[w] = rays[a].zeros[w] & rays[b].zeros[w];
                        count += std::bitset<64>(common[w]).count();
                    }
                    if (count + 2 < rank)
                    {
                        continue;
                    }
                    std::fill(holders.begin(), holders.end(), ~uint64_t(0));
                    for (size_t w = 0; w < words; w++)
                    {
                        for (uint64_t bits = common[w]; bits != 0; bits &= bits - 1)
                        {
                            const uint64_t* ofLine = &raysOf[(w * 64 + std::bitset<64>((bits & (~bits + 1)) - 1).count()) * rayWords];
                            for (size_t k = 0; k < rayWords; k++)
                            {
                                holders[k] &= ofLine[k];
                            }
                        }
                    }
                    if (count > 0 && PluckerPolytopeSplitter<P, S>::hasThirdBit(holders))
                    {
                        continue;
                    }
                    const T& positiveValue = getValue(a);
                    const T& negativeValue = getValue(b);
                    Ray ray;
                    for (size_t k = 0; k < 6; k++)
                    {
                        ray.form[k] = positiveValue * rays[b].form[k] - negativeValue * rays[a].form[k];
                    }
                    normalize(ray.form);
                    approximate(ray);
                    ray.zeros = common;
                    setZero(ray.zeros, i);
                    next.push_back(ray);
                }
            }
            for (size_t a = 0; a < rays.size(); a++)
            {
                if (signs[a] >= 0)
                {
                    next.push_back(rays[a]);
                }
            }
            rays.swap(next);
        }

        // back to the coordinates and the unit of space
        for (const Ray& ray : rays)
        {
            Form form = ray.form;
            if constexpr (!MathIsExact<T>::value)
            {
                for (size_t k = 0; k < 6; k++)
                {
                    form[k] = T(0.0);
                    for (size_t r = 0; r < rank; r++)
                    {
                        form[k] = form[k] + ray.form[r] * dual[r][k];
                    }
                    form[k] = k < 3 ? form[k] : form[k] * locationScale;
                }
                normalize(form);
            }
            aHull.mFacets.push_back(std::make_pair(form, ray.zeros));
        }
        return true;
    }

    template<class P, class S>
    inline void PluckerPolytopeBuilder<P, S>::addHullFacets(const std::vector<size_t>& someVertices, const GeometryConvexPolygon& a, const GeometryConvexPolygon& b, PluckerPolyhedron<P>* aPolyhedron)
    {
        typedef std::array<S, 6> Form;
        const size_t n = someVertices.size();
        const size_t words = (n + 63) / 64;
        auto hasZero = [](const std::vector<uint64_t>& someZeros, size_t aLine) { return ((someZeros[aLine / 64] >> (aLine % 64)) & 1) != 0; };
        auto setZero = [](std::vector<uint64_t>& someZeros, size_t aLine) { someZeros[aLine / 64] |= uint64_t(1) << (aLine % 64); };
        auto getCoordinates = [](const auto& aLine)
        {
            const auto d = aLine.getDirection();
            const auto m = aLine.getLocation();
            return std::array<typename std::decay<decltype(d.x)>::type, 6>{ d.x, d.y, d.z, m.x, m.y, m.z };
        };

        std::vector<Form> points;
        for (size_t vertex : someVertices)
        {
            points.push_back(getCoordinates(aPolyhedron->get(vertex)));
        }

        HullFacets<S> hull;
        bool isDone = false;
#ifdef ENABLE_GMP
        if constexpr (std::is_same<S, double>::value)
        {
            isDone = findHullFacets<double>(points, mTolerance, true, hull);
            if (!isDone)
            {
                /* The rounding hides the side of a line: sides parallel but for the last bits of their coordinates, a light far
                smaller than the receiver. A hull whose facets do not agree loses edges, whatever the tolerance: it is computed
                on the exact lines through the vertices, rarely (it is ten times slower or more).*/
                std::vector<std::array<MathGmpRational, 6>> exactPoints;
                for (const MathVector3d& v1 : a.getVertices())
                {
                    for (const MathVector3d& v2 : b.getVertices())
                    {
                        exactPoints.push_back(getCoordinates(MathPlucker6<MathGmpRational>(v1, v2)));
                    }
                }
                V_ASSERT(exactPoints.size() == n);
                HullFacets<MathGmpRational> exactHull;
                findHullFacets<MathGmpRational>(exactPoints, MathGmpRational(0.0), false, exactHull);
                hull.mRank = exactHull.mRank;
                for (const std::pair<std::array<MathGmpRational, 6>, std::vector<uint64_t>>& facet : exactHull.mFacets)
                {
                    Form form;
                    for (size_t k = 0; k < 6; k++)
                    {
                        form[k] = facet.first[k].to_double();
                    }
                    hull.mFacets.push_back(std::make_pair(form, facet.second));
                }
                isDone = true;
            }
        }
#endif
        if (!isDone)
        {
            findHullFacets<S>(points, mTolerance, false, hull);
        }
        aPolyhedron->setCommonFacetsForEdge(hull.mRank > 2 ? hull.mRank - 2 : 0);

        // the facets the edges of the sources already give keep their hyperplanes
        std::map<size_t, std::vector<uint64_t>> known;
        for (size_t i = 0; i < n; i++)
        {
            for (size_t facet : aPolyhedron->getFacetsDescription(someVertices[i]))
            {
                std::vector<uint64_t>& zeros = known[facet];
                zeros.resize(words, 0);
                setZero(zeros, i);
            }
        }
        for (std::pair<const size_t, std::vector<uint64_t>>& facet : known)
        {
            // the smallest face the lines described are on: the hyperplane holds all its lines, unless it crosses the hull
            std::vector<uint64_t> face(words, ~uint64_t(0));
            bool isInFacet = false;
            for (const std::pair<Form, std::vector<uint64_t>>& hullFacet : hull.mFacets)
            {
                bool isIncluded = true;
                for (size_t w = 0; w < words; w++)
                {
                    isIncluded = isIncluded && (facet.second[w] & ~hullFacet.second[w]) == 0;
                }
                for (size_t w = 0; isIncluded && w < words; w++)
                {
                    face[w] &= hullFacet.second[w];
                }
                isInFacet = isInFacet || isIncluded;
            }
            if (!isInFacet || face == facet.second)
            {
                continue;
            }
            // the lines left out lie on it: compared to the products they are made of, whatever the scale of the scene
            const Form plane = getCoordinates(aPolyhedron->get(facet.first));
            const Form form = { plane[3], plane[4], plane[5], plane[0], plane[1], plane[2] };
            std::vector<size_t> added;
            bool isOnAll = true;
            for (size_t i = 0; i < n && isOnAll; i++)
            {
                if (hasZero(face, i) && !hasZero(facet.second, i))
                {
                    added.push_back(i);
                    S value(0.0);
                    S magnitude(0.0);
                    for (size_t k = 0; k < 6; k++)
                    {
                        value = value + form[k] * points[i][k];
                        magnitude = magnitude + MathArithmetic<S>::getAbs(form[k] * points[i][k]);
                    }
                    isOnAll = !(MathArithmetic<S>::getAbs(value) > mTolerance * magnitude);
                }
            }
            if (isOnAll)
            {
                for (size_t i : added)
                {
                    aPolyhedron->addToFacetsDescription(someVertices[i], facet.first);
                }
                facet.second = face;
            }
        }
        for (const std::pair<Form, std::vector<uint64_t>>& hullFacet : hull.mFacets)
        {
            if (std::any_of(known.begin(), known.end(), [&](const std::pair<const size_t, std::vector<uint64_t>>& aFacet) { return aFacet.second == hullFacet.second; }))
            {
                continue;
            }
            // the hyperplane whose Klein form is the form of the facet: its location goes with the directions
            const Form& f = hullFacet.first;
            const P plane = mNormalization.normalizeHyperplane(P{ S(f[3]), S(f[4]), S(f[5]), S(f[0]), S(f[1]), S(f[2]) });
            const size_t index = aPolyhedron->add(plane, ON_BOUNDARY, mNormalization.isUnitNorm(), mTolerance);
            for (size_t i = 0; i < n; i++)
            {
                if (hasZero(hullFacet.second, i))
                {
                    aPolyhedron->addToFacetsDescription(someVertices[i], index);
                }
            }
        }
    }

    template<class P, class S>
    inline void PluckerPolytopeBuilder<P, S>::addEdges(PluckerPolytope<P> * polytope, const GeometryConvexPolygon& a, const GeometryConvexPolygon& b, PluckerPolyhedron<P> * aPolyhedron)
    {
        // the vertices are the points with a description, the hyperplanes have none
        std::vector<size_t> vertices;
        for (int i = 0; i < aPolyhedron->getLinesCount(); i++)
        {
            if (!aPolyhedron->getFacetsDescription(i).empty())
            {
                vertices.push_back(i);
            }
        }
        addHullFacets(vertices, a, b, aPolyhedron);

        /* The corners of the hull, each once. A line is no corner when another one lies on all its facets, and more: it goes
        through a vertex in the middle of a side of its source, and lies inside an edge. On the same facets, the two are one line:
        an edge of a source running through a vertex of the other. Left in, such a line would hide the edges it is on.*/
        std::vector<size_t> corners;
        for (size_t i = 0; i < vertices.size(); i++)
        {
            const std::vector<size_t>& facets = aPolyhedron->getFacetsDescription(vertices[i]);
            bool isCorner = true;
            for (size_t j = 0; j < vertices.size() && isCorner; j++)
            {
                const std::vector<size_t>& others = aPolyhedron->getFacetsDescription(vertices[j]);
                if (i != j && others.size() >= facets.size() && std::includes(others.begin(), others.end(), facets.begin(), facets.end()))
                {
                    isCorner = others.size() == facets.size() && i < j;
                }
            }
            if (isCorner)
            {
                corners.push_back(vertices[i]);
            }
        }

        std::vector<std::pair<size_t, size_t>> edges;
        PluckerPolytopeSplitter<P, S>::findHullEdges(aPolyhedron, corners, edges);
        for (const std::pair<size_t, size_t>& edge : edges)
        {
            polytope->addEdge(corners[edge.first], corners[edge.second], aPolyhedron);
        }
    }
}
