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
#include <unordered_set>

#include "visibility_solver.h"

#include "geometry_convex_polygon.h"
#include "geometry_ray.h"
#include "silhouette_mesh_face.h"
#include "math_geometry.h"
#include "math_plucker_2.h"
#include "math_predicates.h"
#include "plucker_polyhedron.h"
#include "plucker_polytope.h"
#include "plucker_polytope_complex.h"
#include "plucker_polytope_splitter.h"
#include "visibility_exact_query.h"
#include "visibility_occluder_ordering.h"
#include "visibility_large_occluders.h"
#include "silhouette.h"
#include "silhouette_outline.h"
#include <fstream>
#include <sstream>
#include <map>
#include <set>
#include <vector>

namespace visilib
{
    /** @brief One silhouette triangle, with its three edge hyperplanes calibrated.

    A plane is stored as the polyhedron face of its edge, given the sign of the side a line
    through the face centroid stands on: that line crosses the triangle, so the three signed
    planes describe the same thing whatever orientation the edges carry, and no orientation
    question is left to the tests made on them. */

    struct FaceShadow
    {
        const SilhouetteMeshFace *mFace = nullptr;
        int mPlanes[3] = { 0, 0, 0 };
    };

    /** @brief How a cell of lines stands with respect to one calibrated face.

    The crossing of the plane of a triangle carries its three edge forms alike: a line hitting
    it is strictly inside the three planes, or, taken from the back, strictly outside the three.
    A cell inside one plane and outside another therefore holds nothing that reaches the face,
    and a cell uniform on the three holds nothing but lines that do. Anything less strict, a
    cell touching a plane or resting on one vertex, settles nothing and is left unknown. */

    enum CellFacePosition
    {
        FACE_UNKNOWN = 0,   /**< @brief the cell is not strict enough on the planes for a verdict*/
        FACE_BLOCKS,        /**< @brief every line of the cell hits the face*/
        FACE_AVOIDS         /**< @brief no line of the cell hits the face*/
    };

    template <class P>
    class PluckerPolytope;

    /** @brief  */

    template <class P, class S>
    class VisibilitySequentialSolver : public VisibilitySolver<P, S>
    {
    public:
        VisibilitySequentialSolver(VisibilityExactQuery_<P, S> *aSolver,
                                   const MathPluckerNormalization<P, S>& normalization,
                                   S tolerance,
                                   bool detectApertureOnly);

        VisibilityResult resolve();

    private:
        /* Option B blocked predicate: cast the representative line of the polytope
        (converted back to 3D) against the faces of the given silhouette only.
        Returns BLOCKED when the line is occluded by that patch, OUTSIDE when it clears it,
        and UNDEFINED when no line inside the polytope could be found to cast, which is decided
        only by the optimised procedure: the gravity center one is used as it stands.
        A polytope with no real lines is always occluded.
        The result is an enum where BLOCKED is nought: compare it, never test it as a condition.
        The answer is that of one line: the lines of a cell may come in several families, that no line of the cell joins,
        and the others may answer otherwise (see getOutlinePosition). isGrazing tells of a line that hits the patch from
        so close to the boundary of the cell that the cast, in floats, proves nothing. */

        PolytopePositionType isBlockedBySilhouette(PluckerPolytope<P> *aPolytope,
                                   PluckerPolyhedron<P> *aPolyhedron,
                                   const Silhouette *aSilhouette,
                                   bool *isGrazing = nullptr);

        /** @brief The sides a cell has of the planes of the outline, by the index of the plane: 1, -1, 0 across it, and
        cSideInPlane when the cell lies in it.*/
        typedef std::map<int, int> OutlineSides;
        static constexpr int cSideInPlane = 2;

        /** @brief The hyperplane of an edge or of a diagonal of the outline, from the vertex of the lower index to the other*/
        struct OutlinePlane
        {
            size_t mHyperplane;
            int mSign;         /**< @brief -1 when the hyperplane runs the other way (see VisibilityExactQuery_::getSegmentHyperplane)*/
            MathVector3d mBegin;
            MathVector3d mEnd;
        };

        /** @brief The plane from the vertex aBegin of the outline to anEnd, created on demand: its index, and in aSign the
        way it is walked.*/
        int getOutlinePlane(PluckerPolyhedron<P> *aPolyhedron, int aBegin, int anEnd, int &aSign);

        /** @brief How many times the outline of the patch on duty winds around the lines of the cell (see SilhouetteOutline):
        BLOCKED when it does, OUTSIDE when it does not, both for all its lines, whatever the families they come in.

        A cell on the same side of every edge of a loop has it wound around its lines. Otherwise the loop is cut in
        triangles by its diagonals, and those the cell passes inside of are counted. INTERSECTS when the cell is across
        a plane the count needs: aPlaneToCut is that one, -1 for a cell that lies in it.

        OUTSIDE does not prove that the lines miss the patch: they may cross it twice, in opposite ways.*/
        PolytopePositionType getOutlinePosition(PluckerPolytope<P> *aPolytope, PluckerPolyhedron<P> *aPolyhedron,
                                                OutlineSides &someSides, int &aPlaneToCut);

        /** @brief Drop the cell of a slot of the working array if its vertices have all been merged into one, as a piece
        without a real line is: true if it is dropped.

        The cells share their vertices. The splits of its neighbours can prove those of a cell smaller than the tolerance
        one point: it has no edge left, and its lines are, within the tolerance, those of the neighbours.*/
        bool dropCollapsedPolytope(int &aSlot, std::unordered_set<PluckerPolytope<P> *> &toDelete);

        /** @brief Cut the cells of workingArray that the ray cast hides by the planes of the outline, until it is known how
        many times the outline winds around each piece (see getOutlinePosition). The cells the ray cast leaves are not cut.*/
        void splitWithOutline(std::vector<int> &workingArray,
                              std::unordered_set<PluckerPolytope<P> *> &toDelete,
                              const Silhouette *aSilhouette,
                              bool &earlyBlocked);

        PolytopePositionType classifyRelativeToSilhouette(PluckerPolytope<P> *myPolytopeToClassify,
                                          PluckerPolyhedron<P> *myPolyhedron,
                                          const std::vector<SilhouetteMeshEdge> &edges,
                                          const Silhouette *aSilhouette,
                                          bool skipStraddleScan = false
                                          );

        void splitWithAllSilhouetteEdges(std::vector<int> &workingArray,
                                         std::unordered_set<PluckerPolytope<P> *> &toDelete,
                                         const std::vector<SilhouetteMeshEdge> &edges,
                                         const std::map<const SilhouetteMeshFace *, FaceShadow> &shadows,
                                         bool &earlyBlocked);

        void createMissingHyperplanes(PluckerPolyhedron<P> *aPolyhedron,
                                      std::vector<SilhouetteMeshEdge> &edges);

        /* The calibrated faces of a silhouette: one entry per triangle whose three edges are
        all of the pass, once their planes exist. Dense occluders only, whose arrangement is
        the one that never ends without these tests; a sparse silhouette gets an empty map and
        every caller falls back on the pass as it was. */

        void collectFaceShadows(PluckerPolyhedron<P> *aPolyhedron,
                                const std::vector<SilhouetteMeshEdge> &edges,
                                std::map<const SilhouetteMeshFace *, FaceShadow> &shadows) const;

        bool isPolytopeStrictlyInside(PluckerPolytope<P> *aPolytope,
                                      PluckerPolyhedron<P> *aPolyhedron,
                                      int calibratedPlaneId) const;

        CellFacePosition cellAgainstFace(PluckerPolytope<P> *aPolytope,
                                         PluckerPolyhedron<P> *aPolyhedron,
                                         const FaceShadow &shadow) const;

        /* The faces of the occluder on duty that no line of the beam can reach: out of the
        edges of the pass, and out of the ray cast. A face is dropped with its three planes
        and kept with them, never one without the other: the classification concludes that a
        cell is clear of the faces it still casts, and that answer needs the planes of every
        face it keeps. A face missing from the calibrated set is kept: it was not proved of
        anything. */

        void filterUnreachableFaces(const std::map<const SilhouetteMeshFace *, FaceShadow> &shadows,
                                    PluckerPolyhedron<P> *aPolyhedron,
                                    PluckerPolytope<P> *beam,
                                    std::vector<SilhouetteMeshEdge> &edges);

        void classifyAllPolytopes(
            const std::vector<SilhouetteMeshEdge> &edges,
            PluckerPolytopeComplex<P> *complex,
            PluckerPolyhedron<P> *myPolyhedron,
            std::vector<int> &intersectedPolytopes,
            const Silhouette *aSilhouette);

        /** @brief The occluder has been subtracted: the ordering is told, and a dynamic one is given the representative
        lines of the cells left (at most orderingRayCount of them) to sample the lines still free.*/
        void afterOccluder(const VisibilityOccluderCandidate &anOccluder, PluckerPolytopeComplex<P> *complex, PluckerPolyhedron<P> *aPolyhedron);

        void treatIntersectedPolytopes(
            const std::vector<SilhouetteMeshEdge> &edges,
            const std::map<const SilhouetteMeshFace *, FaceShadow> &shadows,
            PluckerPolytopeComplex<P> *complex,
            PluckerPolyhedron<P> *myPolyhedron,
            const std::vector<int> &intersectedPolytopes,
            const Silhouette *aSilhouette);

        MathPluckerNormalization<P, S> mNormalization;
        bool mDetectApertureOnly;
        bool mOptimisedRepresentativeLine;   /**< @brief Whether the representative line of a cell is looked for inside it, or taken from the gravity center*/
        S mTolerance;

        /* The faces of the occluder on duty that no line of the beam reaches, proved against
        the beam itself before any cell was cut. They are out of the ray cast of the blocked
        predicate: a face no line of the beam touches cannot decide anything for any cell, and
        the arrangement keeps the planes of every face it does cast. */
        std::unordered_set<const SilhouetteMeshFace *> mUnreachableFaces;

        /* The outline of the patch on duty, and its planes, created as the cells ask for them. */
        SilhouetteOutline mOutline;
        std::vector<OutlinePlane> mOutlinePlanes;
        std::map<std::pair<int, int>, int> mOutlinePlaneOfVertices;

        /* The order the occluders and their faces are subtracted in (see VisibilityOccluderOrdering): the caller's, or
        the built-in one the configuration names, and what it reads of the query. */
        std::unique_ptr<VisibilityOccluderOrdering> mOwnedOrdering;
        std::unique_ptr<VisibilityOccluderOrdering> mLargeOccluderOrdering;  /**< @brief Wrapping the ordering when the large occluders are asked for*/
        const VisibilityOccluderOrdering* mOrdering;
        VisibilityOrderingContext mOrderingContext;
        VisibilityOrderingStorage mOrderingStorage;   /**< @brief The occluders the ordering adds, for the time of the query*/

        /** @brief The progress of the query, given to the debugger: the edges of the occluders done, and the part of
        the occluder on duty given by the share of its intersected cells treated, over the edges of all the occluders
        (an occluder without edges weighs one).*/
        void reportProgress(double aPassFraction) const;
        size_t mProgressDone = 0;      /**< @brief The weight of the occluders subtracted*/
        size_t mProgressCurrent = 0;   /**< @brief The weight of the occluder on duty*/
        size_t mProgressTotal = 0;     /**< @brief The weight of all the occluders*/
    };

    template <class P, class S>
    VisibilitySequentialSolver<P, S>::VisibilitySequentialSolver(VisibilityExactQuery_<P, S> *mQuery, const MathPluckerNormalization<P, S>& normalization, S tolerance, bool detectApertureOnly)
        : VisibilitySolver<P, S>(mQuery),
          mNormalization(normalization),
          mTolerance(tolerance),
          mDetectApertureOnly(detectApertureOnly)
    {
        /* How the representative line of a cell is found belongs to the query, not to the caller: the interface
        switches it to compare the two procedures, everything else runs the one the configuration asks for. */
        mOptimisedRepresentativeLine = mQuery->getConfiguration().optimisedRepresentativeLine;

        const VisibilityExactQueryConfiguration& configuration = mQuery->getConfiguration();
        if (configuration.customOccluderOrdering != nullptr)
        {
            mOrdering = configuration.customOccluderOrdering;
        }
        else
        {
            mOwnedOrdering = makeOccluderOrdering(configuration.occluderOrdering, configuration.orderingSeed);
            mOrdering = mOwnedOrdering.get();
        }
        if (configuration.largeOccluders)
        {
            mLargeOccluderOrdering.reset(new VisibilityLargeOccluderOrdering(mOrdering, configuration.largeOccluderMinimumHidden, configuration.largeOccluderMaximumCount));
            mOrdering = mLargeOccluderOrdering.get();
        }
        mOrderingContext = VisibilityOrderingContext{ nullptr, nullptr, MathVector3d::Zero(), MathVector3d::Zero() };
    }

    template <class P, class S>
    void VisibilitySequentialSolver<P, S>::createMissingHyperplanes(PluckerPolyhedron<P> *aPolyhedron,
                                                                    std::vector<SilhouetteMeshEdge> &edges)
    {
        for (SilhouetteMeshEdge &myVisibilitySilhouetteEdge : edges)
        {
            if (VisibilitySolver<P, S>::isTimedOut())
            {
                return;
            }

            size_t myPolyhedronFace = myVisibilitySilhouetteEdge.mHyperPlaneIndex;

            if (myPolyhedronFace == 0)
            {
                SilhouetteMeshFace *face = myVisibilitySilhouetteEdge.mFace;

                MathVector2i edge = face->getEdge(myVisibilitySilhouetteEdge.mEdgeIndex);

                MathVector3d a = convert<MathVector3d>(face->getVertex(edge.x));
                MathVector3d b = convert<MathVector3d>(face->getVertex(edge.y));

                /* The sides of a silhouette edge are calibrated from its stored hyperplane wherever this solver reads
                them (see collectFaceShadows), so a hyperplane carried the other way needs no sign here. */
                int myOrientation = 1;
                myPolyhedronFace = VisibilitySolver<P, S>::mQuery->getLineHyperplane(myVisibilitySilhouetteEdge, aPolyhedron, myOrientation);
                myVisibilitySilhouetteEdge.mHyperPlaneIndex = myPolyhedronFace;
                myVisibilitySilhouetteEdge.mHyperPlaneSign = myOrientation;
                // the edge the hyperplane carries, for the shadow discontinuities of the cells kept at the end
                if (VisibilitySolver<P, S>::mQuery->isComputingShadowDiscontinuities())
                {
                    VisibilitySolver<P, S>::registerOccluderEdge(myPolyhedronFace, a, b, myVisibilitySilhouetteEdge);
                }
            }
        }
    }

    template <class P, class S>
    void VisibilitySequentialSolver<P, S>::collectFaceShadows(PluckerPolyhedron<P> *aPolyhedron,
                                                              const std::vector<SilhouetteMeshEdge> &edges,
                                                              std::map<const SilhouetteMeshFace *, FaceShadow> &shadows) const
    {
        shadows.clear();

        if (edges.size() <= 300)
        {
            return;
        }

        std::map<const SilhouetteMeshFace *, std::vector<const SilhouetteMeshEdge *>> grouped;
        for (const SilhouetteMeshEdge &myEdge : edges)
        {
            if (myEdge.mFace != nullptr)
            {
                grouped[myEdge.mFace].push_back(&myEdge);
            }
        }

        for (const auto &group : grouped)
        {
            /* Only a triangle whose three edges are of the pass can be calibrated: a face
            missing one of them has a plane nobody created, and the cone it draws is
            incomplete. */
            if (group.second.size() != 3)
            {
                continue;
            }

            const SilhouetteMeshFace *face = group.first;
            MathVector3f v0 = face->getVertex(0);
            MathVector3f v1 = face->getVertex(1);
            MathVector3f v2 = face->getVertex(2);
            MathVector3f normal = MathVector3f::cross(v1 - v0, v2 - v0);
            if (normal.getSquaredNorm() <= 0.0f)
            {
                continue;
            }
            MathVector3f centroid = v0 + v1 + v2;
            centroid /= 3.0f;
            MathVector3d testPoint = convert<MathVector3d>(centroid + normal);
            MathVector3d testOrigin = convert<MathVector3d>(centroid - normal);
            P testLine = MathGeometry::createEdgeFromPoints<P>(testOrigin, testPoint);
            /* A line across the face, read only by its sign against the planes of the face: it is scaled like the
            hyperplanes, by a positive factor, whatever the chart. */
            testLine = mNormalization.normalizeHyperplane(testLine);

            FaceShadow shadow;
            shadow.mFace = face;
            bool calibrated = true;
            for (int k = 0; k < 3; k++)
            {
                const SilhouetteMeshEdge &se = *group.second[k];
                if (se.mHyperPlaneIndex == 0)
                {
                    calibrated = false;
                    break;
                }
                const P &plane = aPolyhedron->get(se.mHyperPlaneIndex);
                S side = plane.dot(testLine);
                /* A centroid line standing exactly on a plane of its own face draws no
                inside at all: the face is left aside. The exact scalars have no equality,
                and the two strict signs say everything there is to know. */
                if (!(side > S(0)) && !(side < S(0)))
                {
                    calibrated = false;
                    break;
                }
                shadow.mPlanes[k] = side > S(0) ? (int)se.mHyperPlaneIndex : -(int)se.mHyperPlaneIndex;
            }

            if (calibrated)
            {
                shadows[face] = shadow;
            }
        }
    }

    template <class P, class S>
    bool VisibilitySequentialSolver<P, S>::isPolytopeStrictlyInside(PluckerPolytope<P> *aPolytope,
                                                                    PluckerPolyhedron<P> *aPolyhedron,
                                                                    int calibratedPlaneId) const
    {
        if (aPolytope == nullptr)
        {
            return false;
        }

        const std::unordered_set<size_t> &vertices = aPolytope->getVertices();
        if (vertices.empty())
        {
            return false;
        }

        const size_t plane = calibratedPlaneId < 0 ? (size_t)-calibratedPlaneId : (size_t)calibratedPlaneId;
        const P &hyperplane = aPolyhedron->get(plane);
        const GeometryPositionType wanted = calibratedPlaneId > 0 ? ON_POSITIVE_SIDE : ON_NEGATIVE_SIDE;

        for (size_t v : vertices)
        {
            if (MathPredicates::getRelativePosition(hyperplane.dot(aPolyhedron->get(v)), mTolerance) != wanted)
            {
                return false;
            }
        }
        return true;
    }

    template <class P, class S>
    CellFacePosition VisibilitySequentialSolver<P, S>::cellAgainstFace(PluckerPolytope<P> *aPolytope,
                                                                       PluckerPolyhedron<P> *aPolyhedron,
                                                                       const FaceShadow &shadow) const
    {
        int side[3] = { 0, 0, 0 };
        for (int k = 0; k < 3; k++)
        {
            if (isPolytopeStrictlyInside(aPolytope, aPolyhedron, shadow.mPlanes[k]))
            {
                side[k] = 1;
            }
            else if (isPolytopeStrictlyInside(aPolytope, aPolyhedron, -shadow.mPlanes[k]))
            {
                side[k] = -1;
            }
        }

        for (int k = 0; k < 3; k++)
        {
            for (int j = k + 1; j < 3; j++)
            {
                if (side[k] != 0 && side[j] != 0 && side[k] != side[j])
                {
                    return FACE_AVOIDS;
                }
            }
        }

        if (side[0] != 0 && side[1] != 0 && side[2] != 0)
        {
            return FACE_BLOCKS;
        }
        return FACE_UNKNOWN;
    }

    template <class P, class S>
    void VisibilitySequentialSolver<P, S>::filterUnreachableFaces(const std::map<const SilhouetteMeshFace *, FaceShadow> &shadows,
                                                                  PluckerPolyhedron<P> *aPolyhedron,
                                                                  PluckerPolytope<P> *beam,
                                                                  std::vector<SilhouetteMeshEdge> &edges)
    {
        mUnreachableFaces.clear();

        if (shadows.empty() || beam == nullptr)
        {
            return;
        }

        for (const auto &shadow : shadows)
        {
            if (cellAgainstFace(beam, aPolyhedron, shadow.second) == FACE_AVOIDS)
            {
                mUnreachableFaces.insert(shadow.first);
            }
        }

        if (mUnreachableFaces.empty())
        {
            return;
        }

        const size_t edgesBefore = edges.size();
        edges.erase(std::remove_if(edges.begin(), edges.end(),
                                   [this](const SilhouetteMeshEdge &anEdge)
                                   {
                                       return mUnreachableFaces.find(anEdge.mFace) != mUnreachableFaces.end();
                                   }),
                    edges.end());

        HelperStatisticCollector *statistic = VisibilitySolver<P, S>::mQuery->getStatistic();
        statistic->add(SILHOUETTE_FACE_REJECTED_COUNT, mUnreachableFaces.size());
        statistic->add(SILHOUETTE_EDGE_DROPPED_COUNT, edgesBefore - edges.size());

        V_TRACE("beam reaches none of " << mUnreachableFaces.size() << " silhouette faces: "
                                        << edgesBefore << " edges down to " << edges.size());
    }

    template <class P, class S>
    PolytopePositionType VisibilitySequentialSolver<P, S>::isBlockedBySilhouette(PluckerPolytope<P> *aPolytope,
                                                                  PluckerPolyhedron<P> *aPolyhedron,
                                                                  const Silhouette *aSilhouette,
                                                                  bool *isGrazing)
    {
        if (!aPolytope->containsRealLines())
        {
            return BLOCKED;
        }

        const RepresentativeLine<P> representative = MathGeometry::representativeLine<P, S>(aPolytope, aPolyhedron, mTolerance, mOptimisedRepresentativeLine,
                                                            VisibilitySolver<P, S>::mQuery->getStatistic());

        /* A line that lies outside the cell tells nothing about it: it may graze an occluder the cell itself does
        not see, or miss one it does. Asked for a certificate, the search says it does not know and the cell is
        split further instead of concluded from. So it does for a constructed line: it is inside, but a cell so hard to
        find a line in often holds several families of lines, and concluding from one of them loses the others. */
        if (mOptimisedRepresentativeLine && ((!representative.insideCell && !representative.boundary) || representative.constructed))
        {
            V_TRACE("polytope " << aPolytope << " has no verified representative line (margin " << representative.margin << ")");
            return UNDEFINED;
        }

        P repLine = representative.line;

        const MathPlane3d &plane0 = VisibilitySolver<P, S>::mQuery->getQueryPolygon(0)->getPlane();
        const MathPlane3d &plane1 = VisibilitySolver<P, S>::mQuery->getQueryPolygon(1)->getPlane();

        std::pair<MathVector3d, MathVector3d> seg = MathGeometry::getBackTo3D(repLine, plane0, plane1);

        MathVector3d dir = seg.second - seg.first;
        const double len = dir.getNorm();
        if (len <= 0.0)
        {
            return mOptimisedRepresentativeLine ? UNDEFINED : OUTSIDE;
        }
        dir *= (1.0 / len);

        MathVector3f start((float)seg.first.x, (float)seg.first.y, (float)seg.first.z);
        MathVector3f direction((float)dir.x, (float)dir.y, (float)dir.z);
        GeometryRay ray(start, direction);

        /* The faces of the patch, not those of the whole geometry: the pass subtracts one patch, and a cell is split only
        by its edges. A patch is bounded by every edge a line of the query can cross between it and the rest of its mesh
        (its potential silhouette edges and its border edges; the others lie outside the shaft), so the lines of a cell
        split by all of them that can be moved into one another all meet the patch, or all miss it: one line answers for
        its family, and the outline for the others (see classifyRelativeToSilhouette). Another patch of
        the same geometry is not cut into the cell yet: the cell may straddle it, and its faces would answer wrongly. */
        const SilhouetteFaceTable &allFaces = aSilhouette->getMeshFaces();

        for (size_t faceIndex : aSilhouette->getSilhouetteFaces())
        {
            const SilhouetteMeshFace &face = allFaces[faceIndex];
            /* A face the beam cannot reach is out of the question asked here, and its own
            edges are still in the arrangement only as long as another face needs them. */
            if (!mUnreachableFaces.empty() && mUnreachableFaces.find(&face) != mUnreachableFaces.end())
            {
                continue;
            }
            if (MathGeometry::hitsTriangle<float>(ray, face.getVertex(0), face.getVertex(1), face.getVertex(2)))
            {
                if (isGrazing != nullptr)
                {
                    *isGrazing = representative.insideCell && representative.margin < MathGeometry::cGrazingMargin;
                }
                return BLOCKED;
            }
        }
        return OUTSIDE;
    }

    template <class P, class S>
    PolytopePositionType VisibilitySequentialSolver<P, S>::classifyRelativeToSilhouette(PluckerPolytope<P> *aPolytope,
                                                                        PluckerPolyhedron<P> *aPolyhedron,
                                                                        const std::vector<SilhouetteMeshEdge> &edges,
                                                                        const Silhouette *aSilhouette,
                                                                        bool skipStraddleScan)
    {
        if (!aPolytope->containsRealLines())
        {
            V_TRACE("polytope " << aPolytope << " has no real lines: BLOCKED");
            return BLOCKED;
        }

        /* First pass: check whether the polytope straddles any silhouette hyperplane.
        A cell that crosses a hyperplane must be split before we can classify it —
        only a fully one-sided cell has a well-defined representative line.

        The split pass leaves no cell straddling the occluder's planes: a child is born on
        one side of the plane that cut it, inherits from its parent the sides it was already
        on, and the pass carries every survivor through the planes still to come. Asked from
        just out of a pass run to its end, the scan below re-reads what the splitting proved
        plane by plane, and is skipped. */

        bool straddled = false;
        V_TRACE("classify " << aPolytope << " against " << edges.size() << " edges");
        if (!skipStraddleScan)
        {
            for (auto &myEdge : edges)
            {
                size_t myPolyhedronFace = myEdge.mHyperPlaneIndex;
                V_ASSERT(myPolyhedronFace != 0);
                P myHyperplane = aPolyhedron->get(myPolyhedronFace);
                auto myResult = MathPredicates::getRelativePosition(aPolytope, aPolyhedron, myHyperplane, mTolerance, myPolyhedronFace);
                V_TRACE("facet " << myPolyhedronFace << ": " << myResult);
                /* A hyperplane across the cell whose segment no line of the cell meets (Charneau et al., Fig. 3) does not
                make it straddle the occluder: the lines of the cell all miss the edge, as they miss those it lies beside. */
                if (myResult == ON_BOTH_SIDES && !VisibilitySolver<P, S>::mQuery->isEdgeUselessForCell(myEdge, aPolytope, aPolyhedron))
                {
                    straddled = true;
                    break;
                }
            }
        }

        if (straddled)
        {
            V_TRACE("polytope " << aPolytope << " straddles a hyperplane: INTERSECTS");
            return INTERSECTS;
        }

        /* Second pass (Option B): the polytope is on one side of every hyperplane.
        Cast its representative line against the silhouette faces to decide. */

        bool grazing = false;
        const PolytopePositionType position = isBlockedBySilhouette(aPolytope, aPolyhedron, aSilhouette, &grazing);
        V_TRACE("polytope " << aPolytope << " representative line decides " << position);

        /* The cell is dropped whole on that answer, but its real lines may come in several families (the cell is a polytope,
        its lines are where it meets the Plucker quadric), of which the line cast is of one. The outline of the patch
        answers for all of them. The families of lines along a direction or through a point are flat: they have one.
        A line that misses the patch may be no line of the cell, when the cell is thin: the outline is asked too, for the
        proof that every line is blocked, and nothing else. */
        if constexpr (!MathPluckerCellTraits<P>::cAllLinesReal)
        {
            if (position == OUTSIDE)
            {
                OutlineSides sides;
                int planeToCut = -1;
                if (getOutlinePosition(aPolytope, aPolyhedron, sides, planeToCut) == BLOCKED)
                {
                    return BLOCKED;
                }
            }
            else
            {
                OutlineSides sides;
                int planeToCut = -1;
                const PolytopePositionType outlinePosition = getOutlinePosition(aPolytope, aPolyhedron, sides, planeToCut);
                if (outlinePosition == BLOCKED)
                {
                    return BLOCKED;
                }
                if (outlinePosition == INTERSECTS && planeToCut >= 0 && !skipStraddleScan)
                {
                    return INTERSECTS;
                }
                if (outlinePosition == OUTSIDE && grazing)
                {
                    return OUTSIDE;
                }
            }
        }
        return position;
    }

    template <class P, class S>
    int VisibilitySequentialSolver<P, S>::getOutlinePlane(PluckerPolyhedron<P> *aPolyhedron, int aBegin, int anEnd, int &aSign)
    {
        const std::pair<int, int> key(std::min(aBegin, anEnd), std::max(aBegin, anEnd));
        auto iter = mOutlinePlaneOfVertices.find(key);
        if (iter == mOutlinePlaneOfVertices.end())
        {
            OutlinePlane plane;
            plane.mBegin = mOutline.getVertex(key.first);
            plane.mEnd = mOutline.getVertex(key.second);
            /* The line of the table when the segment is on the line of an edge, else a line of its own. Not registered
            as an occluder edge (see createMissingHyperplanes): a diagonal is not one, and the shadow discontinuities
            leave out the facets no edge is registered for. */
            plane.mHyperplane = VisibilitySolver<P, S>::mQuery->getSegmentHyperplane(plane.mBegin, plane.mEnd, aPolyhedron, plane.mSign);
            iter = mOutlinePlaneOfVertices.insert(std::make_pair(key, int(mOutlinePlanes.size()))).first;
            mOutlinePlanes.push_back(plane);
        }
        aSign = aBegin < anEnd ? 1 : -1;
        return iter->second;
    }

    template <class P, class S>
    PolytopePositionType VisibilitySequentialSolver<P, S>::getOutlinePosition(PluckerPolytope<P> *aPolytope, PluckerPolyhedron<P> *aPolyhedron,
                                                                              OutlineSides &someSides, int &aPlaneToCut)
    {
        const int cMaximumFanCount = 8; // the vertices of a loop tried for the center of its diagonals

        aPlaneToCut = -1;

        // the side of the cell of the edge from aBegin to anEnd: 1, -1, or 0 for none, aPlane being then to cut if it can be
        auto getSide = [&](int aBegin, int anEnd, int &aPlane)
        {
            int sign = 1;
            const int index = getOutlinePlane(aPolyhedron, aBegin, anEnd, sign);
            auto iter = someSides.find(index);
            if (iter == someSides.end())
            {
                const OutlinePlane &plane = mOutlinePlanes[index];
                const GeometryPositionType position = MathPredicates::getRelativePosition(aPolytope, aPolyhedron, aPolyhedron->get(plane.mHyperplane), mTolerance, plane.mHyperplane);
                const int side = position == ON_POSITIVE_SIDE ? plane.mSign
                    : position == ON_NEGATIVE_SIDE ? -plane.mSign
                    : position == ON_BOTH_SIDES ? 0 : cSideInPlane;
                iter = someSides.insert(std::make_pair(index, side)).first;
            }
            aPlane = iter->second == 0 ? index : -1;
            return iter->second == cSideInPlane ? 0 : sign * iter->second;
        };

        int winding = 0;
        for (const std::vector<int> &loop : mOutline.getLoops())
        {
            const int count = int(loop.size());
            std::vector<int> sides(count);
            std::vector<int> planes(count);
            int positiveCount = 0;
            int negativeCount = 0;
            for (int i = 0; i < count; i++)
            {
                sides[i] = getSide(loop[i], loop[(i + 1) % count], planes[i]);
                positiveCount += sides[i] > 0 ? 1 : 0;
                negativeCount += sides[i] < 0 ? 1 : 0;
            }
            if (mOutline.getLoops().size() == 1 && (positiveCount == count || negativeCount == count))
            {
                return BLOCKED;
            }

            /* The diagonals from one vertex cut the loop in triangles, and any vertex gives the same count: the one that
            leaves the fewest triangles undecided is taken. */
            const int step = (count + cMaximumFanCount - 1) / cMaximumFanCount;
            int fewest = count;
            int loopWinding = 0;
            int planeToCut = -1;
            for (int apex = 0; apex < count && fewest > 0; apex += step)
            {
                int undecided = 0;
                int fanWinding = 0;
                int fanPlaneToCut = -1;
                for (int k = 1; k + 1 < count && undecided < fewest; k++)
                {
                    const int i = (apex + k) % count;
                    const int j = (apex + k + 1) % count;
                    if (loop[i] == loop[apex] || loop[j] == loop[apex])
                    {
                        continue; // the loop comes back to the vertex: a flat triangle
                    }
                    // passed on two opposite sides, the triangle is not crossed
                    int firstPlane = -1;
                    const int first = getSide(loop[apex], loop[i], firstPlane);
                    if (first * sides[i] < 0)
                    {
                        continue;
                    }
                    int lastPlane = -1;
                    const int last = getSide(loop[j], loop[apex], lastPlane);
                    if (first * last < 0 || sides[i] * last < 0)
                    {
                        continue;
                    }
                    if (first != 0 && sides[i] != 0 && last != 0)
                    {
                        fanWinding += first;
                        continue;
                    }
                    undecided++;
                    if (fanPlaneToCut < 0)
                    {
                        fanPlaneToCut = planes[i] >= 0 ? planes[i] : firstPlane >= 0 ? firstPlane : lastPlane;
                    }
                }
                if (undecided < fewest)
                {
                    fewest = undecided;
                    loopWinding = fanWinding;
                    planeToCut = fanPlaneToCut;
                }
            }
            if (fewest > 0)
            {
                aPlaneToCut = planeToCut;
                return INTERSECTS;
            }
            winding += loopWinding;
        }
        return winding != 0 ? BLOCKED : OUTSIDE;
    }

    template <class P, class S>
    bool VisibilitySequentialSolver<P, S>::dropCollapsedPolytope(int &aSlot, std::unordered_set<PluckerPolytope<P> *> &toDelete)
    {
        VisibilityExactQuery_<P, S> *query = VisibilitySolver<P, S>::mQuery;
        PluckerPolytopeComplex<P> *complex = query->getComplex();
        PluckerPolytope<P> *polytope = complex->getPolytope(aSlot);
        if (polytope->getEdgeCount() > 0)
        {
            return false;
        }
        query->onCellHidden(polytope, reinterpret_cast<PluckerPolyhedron<P> *>(complex->getPolyhedron()));
        toDelete.insert(polytope);
        complex->setPolytope(aSlot, NULL);
        aSlot = -1;
        return true;
    }

    template <class P, class S>
    void VisibilitySequentialSolver<P, S>::splitWithOutline(std::vector<int> &workingArray,
                                                            std::unordered_set<PluckerPolytope<P> *> &toDelete,
                                                            const Silhouette *aSilhouette,
                                                            bool &earlyBlocked)
    {
        VisibilityExactQuery_<P, S> *query = VisibilitySolver<P, S>::mQuery;
        PluckerPolytopeComplex<P> *complex = query->getComplex();
        PluckerPolyhedron<P> *polyhedron = reinterpret_cast<PluckerPolyhedron<P> *>(complex->getPolyhedron());

        // the cells to look at, by their slot of the working array, with the sides known of them
        std::vector<std::pair<size_t, OutlineSides>> stack;
        for (size_t i = 0; i < workingArray.size(); i++)
        {
            if (workingArray[i] >= 0)
            {
                stack.push_back(std::make_pair(i, OutlineSides()));
            }
        }

        while (!stack.empty())
        {
            if (VisibilitySolver<P, S>::isTimedOut())
            {
                return;
            }
            const size_t slot = stack.back().first;
            OutlineSides sides = std::move(stack.back().second);
            stack.pop_back();

            PluckerPolytope<P> *polytope = complex->getPolytope(workingArray[slot]);
            if (polytope == nullptr)
            {
                continue;
            }
            // the splits of other cells since this one was made may have proven some of its vertices one point
            polytope->updateCollapsedEdges(polyhedron, mTolerance, query->getStatistic());
            if (dropCollapsedPolytope(workingArray[slot], toDelete))
            {
                earlyBlocked = true;
                continue;
            }
            polytope->computeEdgesIntersectingQuadric(polyhedron, mTolerance);
            if (isBlockedBySilhouette(polytope, polyhedron, aSilhouette) == OUTSIDE)
            {
                continue;
            }
            int planeToCut = -1;
            if (getOutlinePosition(polytope, polyhedron, sides, planeToCut) != INTERSECTS || planeToCut < 0)
            {
                continue;
            }

            const OutlinePlane &plane = mOutlinePlanes[planeToCut];
            // a cell on one side of the plane of a split of its ancestors, in an exact arithmetic: the plane cannot cut it
            if (MathPredicates::getSplitHistorySide<P, S>(polytope, plane.mHyperplane) != ON_UNKNOWN_POSITION)
            {
                query->getStatistic()->inc(SPLIT_PLANE_SKIPPED_COUNT);
                continue;
            }
            const P hyperplane = polyhedron->get(plane.mHyperplane);
            PluckerPolytope<P> *pieces[2] = { new PluckerPolytope<P>(), new PluckerPolytope<P>() };
            GeometryPositionType result = ON_UNKNOWN_POSITION;
            {
                HelperScopedTimer timer(query->getStatistic(), POLYTOPE_SPLIT);
                result = PluckerPolytopeSplitter<P, S>::split(polyhedron, hyperplane, polytope, pieces[0], pieces[1], plane.mHyperplane, mNormalization, mTolerance, query->getStatistic());
                query->getStatistic()->countSplit(result);
                if (result == ON_BOTH_SIDES)
                {
                    query->getStatistic()->inc(OUTLINE_SPLIT_COUNT);
                }
            }
            query->onSplitDone(polytope, pieces[0], pieces[1], polyhedron, plane.mHyperplane, result);
            if (result != ON_BOTH_SIDES)
            {
                delete pieces[0];
                delete pieces[1];
                continue;
            }
            query->onCellSplit(polytope, pieces[0], pieces[1], polyhedron, plane.mHyperplane, plane.mBegin, plane.mEnd);
            toDelete.insert(polytope);

            // a cell on one side of a plane has its pieces there
            for (auto iter = sides.begin(); iter != sides.end();)
            {
                iter = iter->second == 0 ? sides.erase(iter) : std::next(iter);
            }

            bool isSlotTaken = false;
            for (PluckerPolytope<P> *piece : pieces)
            {
                // the pieces are kept or dropped as those of the silhouette edges (see splitWithAllSilhouetteEdges)
                piece->computeEdgesIntersectingQuadric(polyhedron, mTolerance);
                const bool isReal = piece->containsRealLines();
                const bool isSmall = isReal && query->isCellBelowMinimumAperture(piece, polyhedron);
                if (!isReal || isSmall)
                {
                    if (isSmall)
                    {
                        earlyBlocked = true;
                        query->onCellHidden(piece, polyhedron);
                    }
                    else
                    {
                        query->onCellEmpty(piece);
                    }
                    delete piece;
                    continue;
                }
                const int index = int(complex->getPolytopeCount());
                piece->checkValidity(polyhedron, mNormalization.isUnitNorm(), mTolerance);
                complex->appendPolytope(piece);
                size_t pieceSlot = slot;
                if (isSlotTaken)
                {
                    pieceSlot = workingArray.size();
                    workingArray.push_back(index);
                }
                else
                {
                    workingArray[slot] = index;
                    isSlotTaken = true;
                }
                stack.push_back(std::make_pair(pieceSlot, sides));
            }
            if (!isSlotTaken)
            {
                workingArray[slot] = -1;
            }
        }
    }

    template <class P, class S>
    void VisibilitySequentialSolver<P, S>::splitWithAllSilhouetteEdges(std::vector<int> &workingArray,
                                                                       std::unordered_set<PluckerPolytope<P> *> &toDelete,
                                                                       const std::vector<SilhouetteMeshEdge> &edges,
                                                                       const std::map<const SilhouetteMeshFace *, FaceShadow> &shadows,
                                                                       bool &earlyBlocked)
    {
        PluckerPolytopeComplex<P> *complex = VisibilitySolver<P, S>::mQuery->getComplex();
        PluckerPolyhedron<P> *myPolyhedron = reinterpret_cast<PluckerPolyhedron<P> *>(VisibilitySolver<P, S>::mQuery->getComplex()->getPolyhedron());
         V_TRACE("Preparing to split polytopes with " << edges.size() << " silhouette edges");

        earlyBlocked = false;

        /* The pass walks the edges grouped by face: the three planes of a face then come one
        after the other, and a cell dies at the third of them instead of living through the pass
        to be buried by the classification one by one. The faces come in the order the occluder
        ordering gives them (see VisibilityOccluderOrdering), by default the order they first
        appear in among the edges; the edges of a face keep their order. */
        (void)shadows;

        std::vector<const SilhouetteMeshFace *> faces;
        std::map<const SilhouetteMeshFace *, size_t> faceRank;
        for (const SilhouetteMeshEdge &edge : edges)
        {
            if (faceRank.insert(std::make_pair(edge.mFace, faces.size())).second)
            {
                faces.push_back(edge.mFace);
            }
        }
        mOrdering->orderFaces(faces, mOrderingContext);
        for (size_t f = 0; f < faces.size(); f++)
        {
            faceRank[faces[f]] = f;
        }

        std::vector<size_t> orderedEdges(edges.size());
        for (size_t e = 0; e < orderedEdges.size(); e++)
        {
            orderedEdges[e] = e;
        }
        // within a face, the edges as the ordering ranks them (see orderFaceEdges), else in the order they come in
        const auto edgeRank = rankFaceEdges(faces, *mOrdering, mOrderingContext);
        auto rankOf = [&](size_t e)
        {
            auto rank = edgeRank.find(std::make_pair(static_cast<const SilhouetteMeshFace *>(edges[e].mFace), edges[e].mEdgeIndex));
            return std::make_pair(faceRank[edges[e].mFace], rank != edgeRank.end() ? rank->second : size_t(0));
        };
        std::stable_sort(orderedEdges.begin(), orderedEdges.end(),
                         [&](size_t a, size_t b) { return rankOf(a) < rankOf(b); });

        for (size_t orderedIndex = 0; orderedIndex < orderedEdges.size(); orderedIndex++)
        {
             if (VisibilitySolver<P, S>::isTimedOut())
            {
                return;
            }
            const SilhouetteMeshEdge &myVisibilitySilhouetteEdge = edges[orderedEdges[orderedIndex]];
            SilhouetteMeshFace *face = myVisibilitySilhouetteEdge.mFace;

            MathVector2i edge = face->getEdge(myVisibilitySilhouetteEdge.mEdgeIndex);

            // Create the Plucker representation of the edge and add hyperplane of the edge and add it to the polyhedron

            size_t myPolyhedronFace = myVisibilitySilhouetteEdge.mHyperPlaneIndex;
            V_ASSERT(myPolyhedronFace != 0);

            if (VisibilitySolver<P, S>::mDebugger != nullptr)
            {
                // the edge is known by its hyperplane: the index of the polyhedron facet it splits with
                VisibilitySolver<P, S>::mDebugger->addRemovedEdge(myPolyhedronFace, face->getVertex(edge.x), face->getVertex(edge.y));
            }

            P myHyperplane = myPolyhedron->get(myPolyhedronFace);
           V_TRACE("Preparing to split " << workingArray.size() << " polytopes");
                  
             
            GeometryPositionType myResult = ON_UNKNOWN_POSITION;
            for (int i = workingArray.size() - 1; i >= 0; i--)
            {
                if (VisibilitySolver<P, S>::isTimedOut())
                {
                    return;
                }

                if (workingArray[i] < 0)
                {
                    /* A slot retired by the pruning below: the polytope it held is gone and
                    the remaining edges have nothing left to cut there. */
                    continue;
                }

                PluckerPolytope<P> *myPolytopeToSplit = complex->getPolytope(workingArray[i]);
                V_TRACE("Split  " << myPolytopeToSplit);

                /* No line of the cell meets the segment (Charneau et al., Fig. 3): its hyperplane may cut the cell, the
                cut separates nothing the occluder changes. The cell is left whole for the next edge. */
                if (VisibilitySolver<P, S>::mQuery->isEdgeUselessForCell(myVisibilitySilhouetteEdge, myPolytopeToSplit, myPolyhedron))
                {
                    continue;
                }
         
                PluckerPolytope<P> *myPolytopeLeft = new PluckerPolytope<P>();
                PluckerPolytope<P> *myPolytopeRight = new PluckerPolytope<P>();
                V_TRACE("Creating myPolytopeLeft: " << myPolytopeLeft);
                V_TRACE("Creating myPolytopeRight: " << myPolytopeRight);
                /* A cell on one side of the plane of a split of its ancestors (a collinear piece of this pass, or of
                another occluder, cut it there): the split cannot cut it, and its side is known in an exact arithmetic
                (see MathPredicates::getSplitHistorySide). */
                const GeometryPositionType knownSide = MathPredicates::getSplitHistorySide<P, S>(myPolytopeToSplit, myPolyhedronFace);
                if (knownSide != ON_UNKNOWN_POSITION)
                {
                    VisibilitySolver<P, S>::mQuery->getStatistic()->inc(SPLIT_PLANE_SKIPPED_COUNT);
                    myResult = knownSide;
                }
                else
                {
                    HelperScopedTimer timer(VisibilitySolver<P, S>::mQuery->getStatistic(), POLYTOPE_SPLIT);

                    // the splits of other cells since this one was made may have proven some of its vertices one point
                    if (myPolytopeToSplit->updateCollapsedEdges(myPolyhedron, mTolerance, VisibilitySolver<P, S>::mQuery->getStatistic()))
                    {
                        if (dropCollapsedPolytope(workingArray[i], toDelete))
                        {
                            earlyBlocked = true;
                            delete myPolytopeLeft;
                            delete myPolytopeRight;
                            continue;
                        }
                        myPolytopeToSplit->computeEdgesIntersectingQuadric(myPolyhedron, mTolerance);
                    }
                    myResult = PluckerPolytopeSplitter<P, S>::split(myPolyhedron, myHyperplane, myPolytopeToSplit, myPolytopeLeft, myPolytopeRight, myPolyhedronFace, mNormalization, mTolerance, VisibilitySolver<P, S>::mQuery->getStatistic());
                    VisibilitySolver<P, S>::mQuery->getStatistic()->countSplit(myResult);

                    if (myResult == ON_BOTH_SIDES && !VisibilitySolver<P, S>::mQuery->getConfiguration().silent && VisibilitySolver<P, S>::mQuery->getStatistic()->hasToDisplaySplitCount())
                    {
                        VisibilitySolver<P, S>::mQuery->getStatistic()->displayCounts();
                        V_TRACE("");
                    }
                }
                VisibilitySolver<P, S>::mQuery->onSplitDone(myPolytopeToSplit, myPolytopeLeft, myPolytopeRight, myPolyhedron, myPolyhedronFace, myResult);

                  V_TRACE("result:  " << myResult);
         
                if (myResult == ON_BOTH_SIDES)
                {
                    VisibilitySolver<P, S>::mQuery->onCellSplit(myPolytopeToSplit, myPolytopeLeft, myPolytopeRight, myPolyhedron, myPolyhedronFace,
                        convert<MathVector3d>(face->getVertex(edge.x)), convert<MathVector3d>(face->getVertex(edge.y)));
                    V_ASSERT(MathPredicates::getRelativePosition(myPolytopeLeft, myPolyhedron, myHyperplane, mTolerance, myPolyhedronFace) == ON_NEGATIVE_SIDE);
                    V_ASSERT(MathPredicates::getRelativePosition(myPolytopeRight, myPolyhedron, myHyperplane, mTolerance, myPolyhedronFace) == ON_POSITIVE_SIDE);
                    size_t size_before = complex->getPolytopeCount();

                    myPolytopeLeft->computeEdgesIntersectingQuadric(myPolyhedron, mTolerance);
                    myPolytopeRight->computeEdgesIntersectingQuadric(myPolyhedron, mTolerance);
                 
                    /* A child smaller than the minimum aperture is dropped like one without a real line, and counts as
                    blocked: the pass is kept (see exactMinimumAperture). */
                    const bool smallLeft = myPolytopeLeft->containsRealLines()
                        && VisibilitySolver<P, S>::mQuery->isCellBelowMinimumAperture(myPolytopeLeft, myPolyhedron);
                    if (smallLeft)
                    {
                        earlyBlocked = true;
                    }
                    if (myPolytopeLeft->containsRealLines() && !smallLeft)
                    {
                        myPolytopeLeft->checkValidity(myPolyhedron, mNormalization.isUnitNorm(), mTolerance);
                        complex->appendPolytope(myPolytopeLeft);
                    }
                    else
                    {
                        if (smallLeft)
                        {
                            VisibilitySolver<P, S>::mQuery->onCellHidden(myPolytopeLeft, myPolyhedron);
                        }
                        else
                        {
                            VisibilitySolver<P, S>::mQuery->onCellEmpty(myPolytopeLeft);
                        }
                        delete myPolytopeLeft;
                        myPolytopeLeft = nullptr;
                    }

                    /* A child smaller than the minimum aperture is dropped like one without a real line, and counts as
                    blocked: the pass is kept (see exactMinimumAperture). */
                    const bool smallRight = myPolytopeRight->containsRealLines()
                        && VisibilitySolver<P, S>::mQuery->isCellBelowMinimumAperture(myPolytopeRight, myPolyhedron);
                    if (smallRight)
                    {
                        earlyBlocked = true;
                    }
                    if (myPolytopeRight->containsRealLines() && !smallRight)
                    {
                        myPolytopeRight->checkValidity(myPolyhedron, mNormalization.isUnitNorm(), mTolerance);
                        complex->appendPolytope(myPolytopeRight);
                    }
                    else
                    {
                        if (smallRight)
                        {
                            VisibilitySolver<P, S>::mQuery->onCellHidden(myPolytopeRight, myPolyhedron);
                        }
                        else
                        {
                            VisibilitySolver<P, S>::mQuery->onCellEmpty(myPolytopeRight);
                        }
                        delete myPolytopeRight;
                        myPolytopeRight = nullptr;
                    }
                    toDelete.insert(myPolytopeToSplit);
                    V_TRACE("toDelete.insert:" << myPolytopeToSplit << " at index " << workingArray[i]);
                    
                    if (myPolytopeLeft && myPolytopeRight)
                    {
                        workingArray[i] = size_before;
                        workingArray.push_back(size_before + 1);
                        V_ASSERT(complex->getPolytope(workingArray[i]) == myPolytopeLeft);
                        V_ASSERT(complex->getPolytope(workingArray[workingArray.size() - 1]) == myPolytopeRight);
                    }
                    else if (myPolytopeLeft)
                    {
                        workingArray[i] = size_before;
                        V_ASSERT(complex->getPolytope(workingArray[i]) == myPolytopeLeft);
                    }
                    else if (myPolytopeRight)
                    {
                        workingArray[i] = size_before;
                        V_ASSERT(complex->getPolytope(workingArray[i]) == myPolytopeRight);
                    }
                    else
                    {
                        /* F6: the split produced two empty children — the parent is
                        fully consumed by the hyperplane.  Remove its slot from the
                        working array so the caller never touches it again. */
                        V_TRACE("both children empty after split: parent consumed, removing from workingArray");
                        workingArray.erase(workingArray.begin() + i);
                        i--;
                    }
                }
                else
                {
#ifndef NDEBUG
                    // on both sides when one is thinner than the tolerance: the split leaves the cell whole (see PluckerPolytopeSplitter::split)
                    const GeometryPositionType myPosition = MathPredicates::getRelativePosition(myPolytopeToSplit, myPolyhedron, myHyperplane, mTolerance, myPolyhedronFace);
                    V_ASSERT(myPosition == myResult || (myPosition == ON_BOTH_SIDES && myResult != ON_BOUNDARY));
#endif
                    delete myPolytopeLeft;
                    myPolytopeLeft = nullptr;
                    delete myPolytopeRight;
                    myPolytopeRight = nullptr;
                    V_TRACE("Delete left and right:" << myPolytopeLeft << " " << myPolytopeRight);

                    /* The cell was not split by this edge: it lies on one side of it, and one
                    side of a plane of its face is one side of the three asked for. Uniform on
                    them, every line it holds hits that face: it is blocked, and it goes now,
                    before the edges still to come have carved anything else out of it. It is
                    the verdict the classification after the pass would reach, taken as soon as
                    it is provable — with a dense occluder the difference between an answer and
                    an arrangement that never ends. */

                    if (myResult != ON_BOUNDARY && !shadows.empty())
                    {
                        auto shadow = shadows.find(face);
                        if (shadow != shadows.end() && cellAgainstFace(myPolytopeToSplit, myPolyhedron, shadow->second) == FACE_BLOCKS)
                        {
                            V_TRACE("polytope at slot " << workingArray[i] << " lies in the shadow of one face: blocked");
                            VisibilitySolver<P, S>::mQuery->getStatistic()->inc(POLYTOPE_SHADOW_BLOCKED_COUNT);
                            VisibilitySolver<P, S>::mQuery->onCellHidden(myPolytopeToSplit, myPolyhedron);
                            toDelete.insert(myPolytopeToSplit);
                            complex->setPolytope(workingArray[i], NULL);
                            workingArray[i] = -1;
                            earlyBlocked = true;
                        }
                    }
                  
                }
            }
        }
    }

    template <class P, class S>
    void VisibilitySequentialSolver<P, S>::classifyAllPolytopes(
        const std::vector<SilhouetteMeshEdge> &edges,
        PluckerPolytopeComplex<P> *complex,
        PluckerPolyhedron<P> *myPolyhedron,
        std::vector<int> &intersectedPolytopes,
        const Silhouette *aSilhouette)
    {
        V_TRACE("Preparing to classify " << complex->getPolytopeCount() << " polytopes");

        for (int polytopeIndex = 0; polytopeIndex < complex->getPolytopeCount(); polytopeIndex++)
        {
            if (VisibilitySolver<P, S>::isTimedOut())
            {
                return;
            }

            PluckerPolytope<P> *myPolytopeToClassify = complex->getPolytope(polytopeIndex);
            V_TRACE("classify " << myPolytopeToClassify << " at index " << polytopeIndex);

            PolytopePositionType position = classifyRelativeToSilhouette(myPolytopeToClassify, myPolyhedron, edges, aSilhouette);

            /* A cell that could not be decided is treated as one the silhouette cuts across: it gets split, which
            costs a split and loses nothing. Concluding from a line that is not inside the cell is what loses. */
            if (position == INTERSECTS || position == UNDEFINED)
            {
                V_TRACE("adding to intersectedPolytopes " << myPolytopeToClassify << " at " << polytopeIndex);
                intersectedPolytopes.push_back(polytopeIndex);
            }
            else if (position == BLOCKED)
            {
                V_TRACE("classifyRelativeToSilhouette is blocked: delete " << myPolytopeToClassify << " at " << polytopeIndex);
                VisibilitySolver<P, S>::mQuery->onCellHidden(myPolytopeToClassify, myPolyhedron);
                delete myPolytopeToClassify;
                complex->setPolytope(polytopeIndex, NULL);
            }
            else
            {
                V_ASSERT(position == OUTSIDE);
                V_TRACE("classifyRelativeToSilhouette is outside - skip: " << myPolytopeToClassify << " at " << polytopeIndex);
            }
        }
    }

    template <class P, class S>
    void VisibilitySequentialSolver<P, S>::treatIntersectedPolytopes(
        const std::vector<SilhouetteMeshEdge> &edges,
        const std::map<const SilhouetteMeshFace *, FaceShadow> &shadows,
        PluckerPolytopeComplex<P> *complex,
        PluckerPolyhedron<P> *myPolyhedron,
        const std::vector<int> &intersectedPolytopes,
        const Silhouette *aSilhouette)
    {
        if (intersectedPolytopes.empty())
        {
            V_TRACE("treatIntersectedPolytopes: no intersected polytopes - done");
            return;
        }
        V_TRACE("treatIntersectedPolytopes: prepare to treat " << intersectedPolytopes.size() << " intersected polytopes");

        for (int intersectedIndex = intersectedPolytopes.size() - 1; intersectedIndex >= 0; intersectedIndex--)
        {
           if (VisibilitySolver<P, S>::isTimedOut())
            {
                return;
            }
            // the cells are treated from the last one: those left to do are the indices up to this one
            reportProgress(double(intersectedPolytopes.size() - 1 - intersectedIndex) / double(intersectedPolytopes.size()));
            size_t originalPolytopeCount = complex->getPolytopeCount();
            V_TRACE("originalPolytopeCount stored as " << originalPolytopeCount);

            std::unordered_set<PluckerPolytope<P> *> toDelete;
            std::vector<int> workingArray;
            int originalPolytopeIndex = intersectedPolytopes[intersectedIndex];
            workingArray.push_back(originalPolytopeIndex);

            V_TRACE("before splitWithAllSilhouetteEdges, working array size: " << workingArray.size());

            bool earlyBlocked = false;
            splitWithAllSilhouetteEdges(workingArray, toDelete, edges, shadows, earlyBlocked);
            if constexpr (!MathPluckerCellTraits<P>::cAllLinesReal)
            {
                splitWithOutline(workingArray, toDelete, aSilhouette, earlyBlocked);
            }

            /* The survivors of a pass run to its end are on one side of every plane of the
            occluder: the classification below asks them that question no more. A pass given
            up on mid-way has not visited the planes after the one it stopped at, and its
            cells are scanned as any others would be. */
            const bool splitPassRanToTheEnd = !VisibilitySolver<P, S>::isTimedOut();

            /* A cell the pass buried in a face shadow is a new blocked polytope of this
            occluder: the verdict is taken, and the pass counts as one that found blockage. */
            bool atLeastOneNewPolytopeIsBlocked = earlyBlocked;

            V_TRACE("after splitWithAllSilhouetteEdges, working array size: " << workingArray.size());

            for (int i = 0; i < (int)workingArray.size(); i++)
            {
                if (VisibilitySolver<P, S>::isTimedOut())
                {
                    return;
                }

                if (workingArray[i] < 0)
                {
                    continue;
                }
                int myPolytopeToBlockIndex = workingArray[i];
                PluckerPolytope<P> *myPolytopeToBlock = complex->getPolytope(myPolytopeToBlockIndex);
                if (myPolytopeToBlock == nullptr)
                {
                    continue;
                }

                V_TRACE("computeEdgesIntersectingQuadric for polytope " << myPolytopeToBlock << " at index " << myPolytopeToBlockIndex);
                myPolytopeToBlock->computeEdgesIntersectingQuadric(myPolyhedron, mTolerance);

                V_TRACE("classifyRelativeToSilhouette for polytope " << myPolytopeToBlock << " at index " << myPolytopeToBlockIndex);
                PolytopePositionType position = classifyRelativeToSilhouette(myPolytopeToBlock, myPolyhedron, edges, aSilhouette, splitPassRanToTheEnd);

                if (position == BLOCKED)
                {
                    V_TRACE(myPolytopeToBlock << " isBlocked");
                    V_TRACE("toDelete.insert: " << myPolytopeToBlock << " at index " << workingArray[i]);
                    VisibilitySolver<P, S>::mQuery->onCellHidden(myPolytopeToBlock, myPolyhedron);
                    toDelete.insert(myPolytopeToBlock);
                    atLeastOneNewPolytopeIsBlocked = true;
                    complex->setPolytope(myPolytopeToBlockIndex, NULL);
                    workingArray[i] = -1;
                }
            }

            if (atLeastOneNewPolytopeIsBlocked)
            {
                V_TRACE("atLeastOneNewPolytopeIsBlocked");

                for (int i = 0; i < (int)complex->getPolytopeCount(); i++)
                {
                    PluckerPolytope<P> *myPolytope = complex->getPolytope(i, false);
                    if (toDelete.find(myPolytope) != toDelete.end())
                    {
                        complex->setPolytope(i, NULL);
                    }
                }

                for (auto polytope : toDelete)
                {
                    V_TRACE("delete polytope: " << polytope);
                    delete polytope;
                }
            }
            else
            {
                V_TRACE("!atLeastOneNewPolytopeIsBlocked: revert change");
                // the cells split in this pass are whole again: their subtrees go (a piece split again goes with its ancestor)
                for (auto polytope : toDelete)
                {
                    VisibilitySolver<P, S>::mQuery->onSplitReverted(polytope);
                }
                V_TRACE("complex->getPolytopeCount(): " << complex->getPolytopeCount() << " originalPolytopeCount: " << originalPolytopeCount);

                while (complex->getPolytopeCount() != originalPolytopeCount)
                {
                    V_TRACE("removelast");
                    complex->removeLast();
                }
            }
        }
    }

    template <class P, class S>
    void VisibilitySequentialSolver<P, S>::reportProgress(double aPassFraction) const
    {
        if (VisibilitySolver<P, S>::mDebugger == nullptr || mProgressTotal == 0)
        {
            return;
        }
        const double done = double(mProgressDone) + double(mProgressCurrent) * std::min(1.0, std::max(0.0, aPassFraction));
        VisibilitySolver<P, S>::mDebugger->setProgress(std::min(1.0, done / double(mProgressTotal)));
    }

    template <class P, class S>
    void VisibilitySequentialSolver<P, S>::afterOccluder(const VisibilityOccluderCandidate &anOccluder, PluckerPolytopeComplex<P> *complex, PluckerPolyhedron<P> *aPolyhedron)
    {
        mOrdering->occluderProcessed(anOccluder, mOrderingContext);
        if (!mOrdering->isDynamic())
        {
            return;
        }
        const MathPlane3d &plane0 = VisibilitySolver<P, S>::mQuery->getQueryPolygon(0)->getPlane();
        const MathPlane3d &plane1 = VisibilitySolver<P, S>::mQuery->getQueryPolygon(1)->getPlane();
        const size_t cellCount = complex->getPolytopeCount();
        const size_t maximum = mOrderingContext.rayCount;
        // spread over the cells when there are more of them than rays to add
        const size_t step = (maximum == 0 || cellCount <= maximum) ? 1 : (cellCount + maximum - 1) / maximum;
        for (size_t i = 0; maximum > 0 && i < cellCount; i += step)
        {
            if (VisibilitySolver<P, S>::isTimedOut())
            {
                return;
            }
            PluckerPolytope<P> *myPolytope = complex->getPolytope(i);
            if (myPolytope == nullptr || !myPolytope->containsRealLines())
            {
                continue;
            }
            // the cheap line: the center of gravity of the cell, brought onto the quadric (left out of the statistics)
            const RepresentativeLine<P> representative = MathGeometry::representativeLine<P, S>(myPolytope, aPolyhedron, mTolerance, false);
            const std::pair<MathVector3d, MathVector3d> seg = MathGeometry::getBackTo3D(representative.line, plane0, plane1);
            if ((seg.second - seg.first).getNorm() > 0.0)
            {
                mOrdering->addSample(seg.first, seg.second, mOrderingContext);
            }
        }
    }

    template <class P, class S>
    VisibilityResult VisibilitySequentialSolver<P, S>::resolve()
    {
        PluckerPolytopeComplex<P> *complex = VisibilitySolver<P, S>::mQuery->getComplex();
        PluckerPolyhedron<P> *myPolyhedron = reinterpret_cast<PluckerPolyhedron<P> *>(VisibilitySolver<P, S>::mQuery->getComplex()->getPolyhedron());

        const std::vector<Silhouette *> &mySilhouettes = VisibilitySolver<P, S>::mQuery->getSilhouettes();

        /* The order the occluders are subtracted in (see VisibilityOccluderOrdering): each one described by the bounding
        sphere of the vertices of its silhouette faces, read by the ordering with the two query polygons. */
        mOrderingStorage = VisibilityOrderingStorage();
        VisibilitySolver<P, S>::mQuery->initOrderingContext(mOrderingContext, &mOrderingStorage);

        // one candidate per silhouette patch, with the bounding sphere of its faces (see buildOccluderCandidates)
        std::map<size_t, std::vector<Silhouette*>> myOccluders;
        std::vector<VisibilityOccluderCandidate> myCandidates;
        buildOccluderCandidates(mySilhouettes, myOccluders, myCandidates);
        mOrdering->selectOccluders(myCandidates, mOrderingContext);
        mOrdering->orderOccluders(myCandidates, mOrderingContext);
        for (const VisibilityOccluderCandidate &candidate : myCandidates)
        {
            if (candidate.large)
            {
                VisibilitySolver<P, S>::mQuery->getStatistic()->inc(LARGE_OCCLUDER_COUNT);
            }
            VisibilitySolver<P, S>::mQuery->getStatistic()->add(HIDDEN_EDGE_DROPPED_COUNT, candidate.skippedEdges.size());
        }

        // the weight of each occluder for the progress: its edges, but those the ordering lets it skip
        std::map<size_t, size_t> myProgressWeights;
        mProgressDone = 0;
        mProgressCurrent = 0;
        mProgressTotal = 0;
        for (const VisibilityOccluderCandidate &candidate : myCandidates)
        {
            size_t edgeCount = 0;
            for (const Silhouette *patch : *candidate.patches)
            {
                edgeCount += patch->getMeshEdges().size();
            }
            const size_t weight = std::max<size_t>(1, edgeCount - std::min(edgeCount, candidate.skippedEdges.size()));
            myProgressWeights[candidate.key] = weight;
            mProgressTotal += weight;
        }
        reportProgress(0.0);

        /* The beam, kept whole: the cell the complex starts from is the set of lines through
        the two query polygons, and every cell the pass will cut is a piece of it. Held aside,
        it answers what a silhouette face can ever mean to this query, before the arrangement
        has been taken apart and the question could not be asked again. */

        PluckerPolytope<P> *beam = nullptr;
        if (complex->getPolytopeCount() > 0)
        {
            beam = new PluckerPolytope<P>(*complex->getPolytope(0));
        }

        /* A dynamic ordering (see VisibilityRaySamplingOrdering) picks each occluder when the previous one is done,
        told of what was subtracted; a static one is the order of myCandidates. */
        const bool dynamicOrdering = mOrdering->isDynamic();
        std::vector<VisibilityOccluderCandidate> myRemaining;
        if (dynamicOrdering)
        {
            myRemaining = myCandidates;
        }
        for (size_t candidateIndex = 0; candidateIndex < myCandidates.size(); candidateIndex++)
        {
            if (VisibilitySolver<P, S>::isTimedOut())
            {
                V_TRACE("FAILURE: time budget over");
                delete beam;
                return FAILURE;
            }

            VisibilityOccluderCandidate myPicked;
            if (dynamicOrdering)
            {
                const size_t next = std::min(mOrdering->nextOccluder(myRemaining, mOrderingContext), myRemaining.size() - 1);
                myPicked = myRemaining[next];
                myRemaining.erase(myRemaining.begin() + next);
            }
            const VisibilityOccluderCandidate &candidate = dynamicOrdering ? myPicked : myCandidates[candidateIndex];

            const std::vector<Silhouette*> &myPatches = *candidate.patches;
            Silhouette *mySilhouette = myPatches[0];
            mProgressCurrent = myProgressWeights[candidate.key];

            std::vector<SilhouetteMeshEdge> myEdges;
            std::set<std::pair<SilhouetteMeshFace*, size_t>> mySeen;

            for (size_t patch = 0; patch < myPatches.size(); patch++)
            {
                for (SilhouetteMeshEdge &myEdge : myPatches[patch]->getMeshEdges())
                {
                    // an edge the ordering proved useless (hidden behind an occluder taken first) is left out
                    if (mySeen.insert(std::make_pair(myEdge.mFace, myEdge.mEdgeIndex)).second
                        && candidate.skippedEdges.count(std::make_pair(static_cast<const SilhouetteMeshFace*>(myEdge.mFace), myEdge.mEdgeIndex)) == 0)
                    {
                        myEdges.push_back(myEdge);
                    }
                }
            }

            std::vector<SilhouetteMeshEdge> &edges = myEdges;

            if (edges.empty())
            {
                V_TRACE("silhouette has no edges: apply ray-test-only classification");
                for (int polytopeIndex = 0; polytopeIndex < complex->getPolytopeCount(); polytopeIndex++)
                {
                    PluckerPolytope<P> *myPolytope = complex->getPolytope(polytopeIndex);
                    /* BLOCKED is nought in that enum, which is why it is compared and never just tested. */
                    if (myPolytope != nullptr && isBlockedBySilhouette(myPolytope, myPolyhedron, mySilhouette) == BLOCKED)
                    {
                        V_TRACE("polytope " << myPolytope << " blocked by empty-edge silhouette: delete");
                        VisibilitySolver<P, S>::mQuery->onCellHidden(myPolytope, myPolyhedron);
                        delete myPolytope;
                        complex->setPolytope(polytopeIndex, nullptr);
                    }
                }
                complex->repack();
                afterOccluder(candidate, complex, myPolyhedron);
                mProgressDone += mProgressCurrent;
                mProgressCurrent = 0;
                reportProgress(0.0);
                continue;
            }

            createMissingHyperplanes(myPolyhedron, edges);

            /* The faces this query can ever see, and the ones it cannot: proved against the
            beam once their three planes exist, before any cell is cut. An unreachable face
            goes with its three planes out of the arrangement, and out of the ray cast. */
            std::map<const SilhouetteMeshFace *, FaceShadow> shadows;
            collectFaceShadows(myPolyhedron, edges, shadows);
            filterUnreachableFaces(shadows, myPolyhedron, beam, edges);

            // the coordinates are floats: a vertex this close to a side is taken on it, but by an exact arithmetic
            mOutlinePlanes.clear();
            mOutlinePlaneOfVertices.clear();
            mOutline.build(mySilhouette->getMeshFaces(), mySilhouette->getSilhouetteFaces(), mUnreachableFaces, MathIsExact<S>::value ? 0.0 : 1e-6);

            std::vector<int> intersectedPolytopes;
            classifyAllPolytopes(edges, complex, myPolyhedron, intersectedPolytopes, mySilhouette);

            treatIntersectedPolytopes(edges, shadows, complex, myPolyhedron, intersectedPolytopes, mySilhouette);

            complex->repack();
            afterOccluder(candidate, complex, myPolyhedron);
            mProgressDone += mProgressCurrent;
            mProgressCurrent = 0;
            reportProgress(0.0);
        }

        delete beam;
        beam = nullptr;
        /* No conclusion before this: the loops above give up on an over budget query, and the
        work they left undone is not an answer. */
        if (VisibilitySolver<P, S>::isTimedOut())
        {
            V_TRACE("FAILURE: time budget over");
            return FAILURE;
        }

        V_TRACE("End of procedure:" << complex->getPolytopeCount() << " left");
        if (complex->getPolytopeCount() == 0)
        {
             V_TRACE("HIDDEN: done");
       
            return VisibilitySolver<P, S>::conclude(HIDDEN);
        }
         V_TRACE("visible: prepare to extract stabbinglines");
       
        bool validated = false;

        for (int i = 0; i < complex->getPolytopeCount(); i++)
        {
            PluckerPolytope<P> *myPolytope = complex->getPolytope(i);
            V_TRACE(" extract stabbinglines for " << myPolytope << " at " << i);

            /* A cell no silhouette proved blocked is not yet a sight line. The patches only carry the faces the
            silhouette kept, and an occluder that is not closed has faces no silhouette edge bounds: a line can
            cross one of them and still miss every patch. The scene is asked, in full, before it is called visible. */
            if (mOptimisedRepresentativeLine)
            {
                const int validation = VisibilitySolver<P, S>::mQuery->validateLeafPolytope(myPolytope, myPolyhedron);
                if (validation != 1)
                {
                    V_TRACE(myPolytope << " survives the silhouettes but its line is not a sight line");
                    // hidden (its line hits the scene), or undecided (no line of it was a witness)
                    if (validation == 0)
                    {
                        VisibilitySolver<P, S>::mQuery->onCellHidden(myPolytope, myPolyhedron);
                    }
                    else
                    {
                        VisibilitySolver<P, S>::mQuery->onCellUndecided(myPolytope, myPolyhedron);
                    }
                    continue;
                }
            }

            VisibilitySolver<P, S>::extractStabbingLines(myPolyhedron, myPolytope, mTolerance);
            validated = true;

            /* A cell kept to the end lies on one side of the planes of every occluder that blocks any part of it, and its
            lines are free: a visible cell, whose facets carry the shadow discontinuities. */
            VisibilitySolver<P, S>::mQuery->addVisibleCell(myPolyhedron, myPolytope);
        }

        if (!validated)
        {
            V_TRACE("HIDDEN: no surviving polytope holds a sight line");
            return VisibilitySolver<P, S>::conclude(HIDDEN);
        }

        return VisibilitySolver<P, S>::conclude(VISIBLE);
    }
}
