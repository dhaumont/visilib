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

#include <map>
#include <unordered_map>
#include <unordered_set>
#include <random>
#include <cmath>
#include <limits>
#include "geometry_convex_polygon.h"
#include "silhouette_mesh_face.h"
#include "geometry_occluder_set.h"
#include "helper_statistic_collector.h"
#include "math_geometry.h"
#include "math_predicates.h"
#include "math_plucker_2.h"
#include "math_plucker_normalization.h"
#include "math_sos.h"
#include "math_vector_3.h"
#include "plucker_polytope.h"
#include "plucker_polytope_builder.h"
#include "plucker_polytope_complex.h"
#include "plucker_polytope_lattice_check.h"
#include "visibility_aperture_finder.h"
#include "visibility_aggressive_solver.h"
#include "visibility_sequential_solver.h"
#include "silhouette_container.h"
#include "silhouette_line_table.h"
#include "silhouette_edge_chains.h"
#include "silhouette_processor.h"
#include "visilib.h"
#include "visilib_core.h"
#include "shadow_discontinuity_extractor.h"
#include "visibility_line_measure.h"
#include "visibility_split_tree.h"
#include "visibility_event.h"
#include "visibility_event_registry.h"
#include "visibility_cell_complex.h"
#include "visibility_query_result.h"
#include "helper_monster_case.h"

namespace visilib
{
    class HelperDebugVisualisation;
    class HelperStatisticCollector;

    class GeometryConvexPolygon;
    class SilhouetteMeshFace;
    class GeometryOccluderSet;
    struct VisibilityRay;
    class Silhouette;
    class SilhouetteProcessor;

    template <class S>
    class PluckerPolytope;

    /**@brief Exact visibility query interface class

    This interface is the protoype definition of an exact visibility query between two source polygons
    */
    class VisibilityExactQuery
    {
    public:
        virtual ~VisibilityExactQuery() {};

        virtual VisibilityResult arePolygonsVisible(const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1) = 0;
        virtual void displayStatistic() = 0;
        virtual void getTimingStats(std::map<std::string, double> & stats) = 0;
        virtual void getCounts(std::map<std::string, int> & stats) = 0;

        /**@brief Return the measurements of the query, the values that are neither tallies nor times

        Not a pure virtual: a query that measures nothing has nothing to say about it, and an
        implementation written before the question existed is not made wrong by it being asked. */
        virtual void getMeasures(std::map<std::string, double> & /*measures*/) {}

        /**@brief The statistics of the query (the callers add what they compute from its result, see runExactQuery).*/
        virtual HelperStatisticCollector* getStatistic() = 0;
    };


    /**@brief The tolerance of the predicates of a query in the arithmetic S: the one the configuration asks for, or the
    default of the arithmetic.*/
    template<class S>
    S getComputationTolerance(const VisibilityExactQueryConfiguration& configuration)
    {
        // an exact arithmetic decides every sign exactly: no tolerance, whatever the configuration asks
        if constexpr (MathIsExact<S>::value)
        {
            return S(0.0);
        }
        if (configuration.tolerance == -1)
        {
            return MathArithmetic<S>::Tolerance();
        }
        return S(configuration.tolerance);
    }

    /**@brief Exact Visibility solver implementation class

    This class manages the computation of exact visibility query between two polygons through a set of occluders contained in a scene.
    */
    template<class P, class S>
    class VisibilityExactQuery_ : public VisibilityExactQuery
    {
    public:

        /**@brief A query writing to aResult: its cells, its verdict, its split tree, and its debugging information to the
        debugger of the result (see VisibilityQueryResult). The result must outlive the query.*/
        VisibilityExactQuery_(GeometryOccluderSet* aScene, const VisibilityExactQueryConfiguration& aConfiguration, S tolerance, VisibilityQueryResult& aResult);

        virtual ~VisibilityExactQuery_();

        /**@brief How the Plucker points of the query are normalized (set once the query polygons are built)*/
        const MathPluckerNormalization<P, S>& getNormalization() const
        {
            return mNormalization;
        }

        /**@brief The grid the geometry of the query is snapped to (not valid without the integer predicates)*/
        const MathIntegerGrid& getGrid() const
        {
            return mScene->getGrid();
        }

        /**@brief Whether the query needs every visible cell, not only the answer: for the shadow discontinuities, the
        visibility measure or the split tree. No cell may then be given up while it can still be split.*/
        bool isKeepingEveryVisibleCell() const
        {
            return mExtractingShadows || mMeasuring || mRecording;
        }

        /**@brief Whether the query gathers the shadow discontinuities of its visible cells*/
        bool isComputingShadowDiscontinuities() const
        {
            return mExtractingShadows;
        }

        /**@brief Record that the hyperplane anIndex of the polyhedron carries the occluder edge [a, b], aFlat when it joins
        two coplanar faces; someNormals are the normals of its aFaceCount faces (one or two)*/
        void registerOccluderEdge(size_t anIndex, const MathVector3d& a, const MathVector3d& b, bool aFlat, const MathVector3d* someNormals, int aFaceCount)
        {
            if (!mExtractingShadows)
            {
                return;
            }
            VisibilityFeature feature;
            feature.mKind = VisibilityFeature::OCCLUDER_EDGE;
            feature.mEndpoints[0] = a;
            feature.mEndpoints[1] = b;
            feature.mRealEndpoint[0] = true;
            feature.mRealEndpoint[1] = true;
            feature.mSynthetic = false;
            feature.mFlat = aFlat;
            feature.mFaceCount = aFaceCount;
            for (int i = 0; i < aFaceCount && i < 2; i++)
            {
                feature.mFaceNormals[i] = someNormals[i];
            }
            getEventRegistry().registerHyperplane(anIndex, feature);
        }

        /**@brief Gather the shadow discontinuities of a cell certified visible. The cell must be alive. The traces of its
        discontinuities are computed once, kept in the cell (like its extremal stabbing lines), and handed to the monitor
        of the configuration, if any, which shows them without tracing them again.*/
        void addVisibleCell(PluckerPolyhedron<P>* aPolyhedron, PluckerPolytope<P>* aPolytope)
        {
            onVisibilityProven();
            setHistoryStatus(aPolytope, VisibilityCellStatus::VISIBLE);
            if (mKeepingCells)
            {
                // one of the cells of the result
                getComplex()->keepCell(aPolytope, VisibilityCellStatus::VISIBLE);
                mCellComplex->keepMeasuredFacets(aPolytope);
            }
            if (!mExtractingShadows || aPolytope->hasShadowTraces())
            {
                return;
            }
            // what the extraction reads of the cell, kept in the result for the shadow discontinuities (Phase 2)
            typename ShadowDiscontinuityExtractor<P, S>::CellInput input;
            ShadowDiscontinuityExtractor<P, S>::gatherCell(&getEventRegistry(), aPolyhedron, aPolytope, mTolerance, input);
            std::vector<ShadowDiscontinuityTrace> traces;
            if (mShadowExtractor != nullptr)
            {
                // debug: the discontinuities found so far, shown while the query runs
                mShadowExtractor->addCell(input, aPolyhedron, &traces);
                mConfiguration.shadowMonitor->addTraces(traces);
            }
            mCellComplex->addShadowCell(std::move(input));
            aPolytope->setShadowTraces(std::move(traces));
        }

        /** @brief Directional light: the direction of its rays (see VisibilityLightGeometry::getDirectionalAxis); zero for
        the other lights.*/
        const MathVector3d& getLightDirection() const { return mLightDirection; }

        /**@brief Return the source polygons at the given index */
        GeometryConvexPolygon* getQueryPolygon(size_t i)
        {
            return mQueryPolygon[i];
        }

        /**@brief Return the occluder scene */
        GeometryOccluderSet* getScene()
        {
            return mScene;
        }

        /**@brief Return the polytope complex of the query: that of its result (see VisibilityCellComplex_)*/
        PluckerPolytopeComplex<P>* getComplex()
        {
            return mCellComplex->getComplex();
        }

        /**@brief Return the edges the hyperplanes of the polyhedron carry (those of the result's cells)*/
        VisibilityEventRegistry& getEventRegistry()
        {
            return mCellComplex->getEventRegistry();
        }

        /**@brief Whether the budget of the query is spent, or a stop was requested (the timeout of the result), or the
        query wrote its monster case: past monsterCaseSeconds it writes it here, and stops (see writeMonsterCase).*/
        bool isTimedOut() const
        {
            if (mMonsterStopped)
            {
                return true;
            }
            if (mConfiguration.monsterCaseSeconds > 0.0 && !mConfiguration.monsterCaseFolder.empty()
                && mResult.getTimeout().getElapsed() > mConfiguration.monsterCaseSeconds)
            {
                writeMonsterCase("time");
                return true;
            }
            return mResult.getTimeout().isOver();
        }

        /**@brief Performs the intersection between a segment and the geometry of the scene.

        When an intersection is found, the silhouette are extracted from the intersected face and the silhouette is linked to the polytope
        The links is used for occluder selection.

        With a radius at each end of the segment the test is not the thin line but the beam
        capsule that spans it — every line joining a point of the disk at one end to a point
        of the disk at the other. A cast of that body finds every face any line of the beam
        can touch: an occluder selection made with it cannot miss one the segment itself
        grazes past.
        */
        bool findSceneIntersection(const MathVector3d& aBegin, const MathVector3d& anEnd, std::set<SilhouetteMeshFace*>& intersectedFaces, double radiusAtStart = 0, double radiusAtEnd = 0);
        
        bool hasSceneIntersection(const MathVector3d& aBegin, const MathVector3d& anEnd);

        /** @brief Cast the segment against the whole scene for the ordering: every face it hits, with the key of its
        silhouette patch (one face per patch at least; the Embree container keeps at most HIT_LIST_LENGTH hits). A face of
        no patch is left out. Nothing is drawn. Returns whether the segment hits any face of the scene, in a patch or not.*/
        bool castSampleRay(const MathVector3d& aBegin, const MathVector3d& anEnd, VisibilitySampleHits& someHits);

        /** @brief The key of a silhouette patch for the orderings: its index in getSilhouettes(); cNoOccluderKey for none.*/
        size_t getSilhouetteIndex(const Silhouette* aSilhouette);

        /** @brief The key of the silhouette patch of a face of the scene, cNoOccluderKey for a face of no patch.*/
        size_t getPatchOf(const SilhouetteMeshFace* aFace)
        {
            return getSilhouetteIndex(mSilhouetteProcessor->findSilhouette(const_cast<SilhouetteMeshFace*>(aFace)));
        }

        /** @brief Whether the aperture finder orders its edges cell by cell from the sample rays (a dynamic ordering, see
        VisibilityRaySamplingOrdering), rather than in the fixed order of getEdgeOrder.*/
        bool isCellAdaptiveOrder() const
        {
            return mCellAdaptiveOrder;
        }

        /** @brief The sample rays of the ordering of the aperture finder (nullptr when it has none).*/
        const VisibilitySampleRays* getApertureFinderSamples() const
        {
            return mApertureOrderingStorage.samples.get();
        }

        /** @brief The order the aperture finder tries the silhouette edges in (see buildEdgeOrder); empty for the default
        ordering.*/
        const std::vector<std::pair<Silhouette*, size_t>>& getEdgeOrder() const
        {
            return mEdgeOrder;
        }

        /** @brief What an occluder ordering reads of the query: the two polygons and their centers, the storage of the
        solver, and the sampling of RAY_SAMPLING_ORDERING (lines drawn from orderingSeed, cast with castSampleRay).*/
        void initOrderingContext(VisibilityOrderingContext& aContext, VisibilityOrderingStorage* aStorage);

        void extractAllSilhouettes();

        /**@brief The simplification of the silhouettes, once they are extracted: every piece of every silhouette edge is
        given its line in the line table of the query (see SilhouetteLineTable), shared with the other pieces on the
        same 3D line, whatever their occluder; the pieces of a chain of nearly collinear pieces (see
        SilhouetteEdgeChains, getEdgeChainDistance) share the line through the ends of the chain.*/
        void simplifySilhouettes();

        /**@brief The largest distance of the inner vertices of a chain of silhouette pieces to its line, for vertices of
        norm up to aRadius (see VisibilityExactQueryConfiguration::edgeChainTolerance); 0 for no chain.*/
        double getEdgeChainDistance(double aRadius) const;

        /**@brief The hyperplane of the line of aPiece in aPolyhedron, created from aPiece when the line has none: with
        its input line when its ends are on the grid, and its symbolic perturbation. aSign is the orientation of aPiece
        relative to the hyperplane.*/
        size_t getLineHyperplane(const SilhouetteMeshEdge& aPiece, PluckerPolyhedron<P>* aPolyhedron, int& aSign);

        /**@brief The hyperplane of the line from a to b in aPolyhedron, that of the line table when the segment lies on
        one of its lines, else a line added to the table: a segment that is not an edge, a diagonal of an outline. It
        gets no input line. aSign is the orientation of the segment relative to the hyperplane.*/
        size_t getSegmentHyperplane(const MathVector3d& a, const MathVector3d& b, PluckerPolyhedron<P>* aPolyhedron, int& aSign);

        /**@brief The hyperplane of the line aLine of the table, created from the segment from a to b (aSign times the
        line) when the line has none; with its input line when anInputLine and its ends are on the grid.*/
        size_t createLineHyperplane(size_t aLine, bool anInputLine, PluckerPolyhedron<P>* aPolyhedron);

        /**@brief The clip of the occluders to the planes of the query polygons (see VisibilityExactQueryConfiguration::clipOccludersToSources),
        in the faces the query sees of the occluder aGeometryId (mFaceTables): a face behind a plane, or on it, is left
        out, and a face crossing one replaced by its part in front of both. someFaces are the faces to clip (all of them
        when nullptr); the extra triangles of the clipped faces are added to them.*/
        void clipOccluderFaces(size_t aGeometryId, std::vector<uint32_t>* someFaces);

        /**@brief Given a polytope, finds a set of occluders that is intersected by the set of lines that the polytope represents.

        The occluder finding is done using a ray-tracing operation, the ray(s) direction used to perform the sampling beeing either a "representative line" of the polytope,
        or the extremal stabbing line of the polytope.
        */
        int collectAllOccluders(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron, std::vector<Silhouette*>& occluders, std::vector<P>& polytopeLines);

        /**@brief Compute the beam capsule that encloses every line of a polytope cell.

        The extremal stabbing lines of the cell pierce the two query planes at the points
        that bound the piercing region of the cell: the enclosing disk of each end's points
        gives one ball of the capsule, and every line of the cell — a segment joining a
        point of one region to a point of the other — runs through the body between them.

        The two centers are the mean of each end's points and the two radii the greatest
        distance to them, the representative line's own piercing points counted among them;
        a smallest enclosing circle would tighten each end further and is left as a later
        refinement.

        A stabbing line piercing far outside its polygon is an artifact of the arithmetic —
        a line near-parallel to the plane has its piercing point anywhere — and is left out
        of both disks, while every real vertex of the cell is checked against them and the
        radius grown to hold one that escapes: the beam's purpose is to miss no occluder,
        so it errs by width and never by measure.

        Returns false when the cell has nothing to bound the region with; the caller then
        abstains, as it did before any beam was asked.
        */
        bool computeOccluderSearchBeam(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron, const P& representativeLine, MathVector3d& beamStart, MathVector3d& beamEnd, double& radiusStart, double& radiusEnd);

        /**@brief Check that the representative line of a leaf polytope is a valid witness of visibility: the line must intersect the two source polygons and must not be blocked by the scene.

        Returns 1 if the representative line is a valid, unoccluded witness, 0 if it is occluded, and -1 if the sample is invalid (its endpoints are not inside both source polygons).
        When the representative line is no witness (outside the cell, or missing a polygon), another line of the cell is
        tried before giving up (see findLeafWitness).
        */
        int validateLeafPolytope(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron);

        /**@brief Another witness for a leaf whose representative line is none (see validateLeafPolytope): a real line strictly
        inside the cell, built from its extremal stabbing lines, cast in the scene. A leaf no edge crosses holds lines all
        visible or all hidden, so any of its lines answers for all of them. Thin cells need it: the representative line
        of a cell a few thousandths wide may fall outside, and the visible cell was dropped (the walls of a crack, lit
        from its end). Returns 1 visible, 0 hidden, -1 when no candidate lies strictly inside the cell and both polygons.
        The general space only: the perspective families (point and directional lights) have no such lines to sum.*/
        int findLeafWitness(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron);

        /**@brief A line from the source to the receiver no occluder blocks has been found: told to the debugger.*/
        void onVisibilityProven()
        {
            if (mDebugger != nullptr)
            {
                mDebugger->setVisibilityProven();
            }
        }

        /**@brief A cell found hidden, whatever hid it: its lines leave the visible ones of the visibility measure (see
        VisibilityExactQueryConfiguration::computeVisibilityMeasure). Nothing when the query does not measure.*/
        void onCellHidden(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron)
        {
            subtractCellMeasure(polytope, polyhedron, false);
            setHistoryStatus(polytope, VisibilityCellStatus::HIDDEN);
        }

        /**@brief A split of aParent by the hyperplane aPlane that gave aResult: with VISILIB_CHECK_LATTICE, its cells are
        checked (see PluckerPolytopeLatticeChecker). It only reads them; nothing otherwise.*/
        void onSplitDone(PluckerPolytope<P>* aParent, PluckerPolytope<P>* aLeft, PluckerPolytope<P>* aRight, PluckerPolyhedron<P>* aPolyhedron, size_t aPlane, GeometryPositionType aResult)
        {
            if (mLatticeChecker)
            {
                mLatticeChecker->checkSplit(aPolyhedron, aParent, aLeft, aRight, aPlane, aResult);
            }
        }

        /**@brief A cell split in two by the hyperplane aPlane of the polyhedron, the hyperplane of the occluder edge from
        aBegin to anEnd: its children aLeft (the negative side) and aRight join the split tree, when one is recorded.*/
        void onCellSplit(PluckerPolytope<P>* aParent, PluckerPolytope<P>* aLeft, PluckerPolytope<P>* aRight, PluckerPolyhedron<P>* polyhedron, size_t aPlane, const MathVector3d& aBegin, const MathVector3d& anEnd)
        {
            // the depth of the splits, for the monster cases: past monsterCaseDepth the case is written, and the query stops
            if (!mConfiguration.monsterCaseFolder.empty() && aLeft != nullptr)
            {
                mMonsterDepth = std::max(mMonsterDepth, aLeft->getSplitPlanes().size());
                if (mConfiguration.monsterCaseDepth > 0 && mMonsterDepth > mConfiguration.monsterCaseDepth)
                {
                    writeMonsterCase("depth");
                }
            }
            if (!mRecording || aParent == nullptr || aParent->getHistoryNode() < 0)
            {
                return;
            }
            // the hyperplane as the cells read it (see PluckerPolytope::getCellFacets): of unit norm
            const P& plane = polyhedron->get(aPlane);
            MathVector3d direction = convert<MathVector3d>(plane.getDirection());
            MathVector3d location = convert<MathVector3d>(plane.getLocation());
            const double norm = std::sqrt(direction.dot(direction) + location.dot(location));
            if (norm > 0.0)
            {
                direction = direction * (1.0 / norm);
                location = location * (1.0 / norm);
            }
            const std::pair<int, int> children = mSplitTree->split(aParent->getHistoryNode(), direction, location, aBegin, anEnd, aPlane);
            aLeft->setHistoryNode(children.first);
            aRight->setHistoryNode(children.second);
        }

        /**@brief The split of aPolytope taken back (its pieces are gone, the cell is whole again): its subtree goes.*/
        void onSplitReverted(PluckerPolytope<P>* aPolytope)
        {
            if (mRecording && aPolytope != nullptr)
            {
                mSplitTree->prune(aPolytope->getHistoryNode());
            }
        }

        /**@brief A leaf no line certified visible or hidden (validateLeafPolytope answered -1): its lines leave the
        visible ones, counted apart. Nothing when the query does not measure.*/
        void onCellUndecided(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron)
        {
            subtractCellMeasure(polytope, polyhedron, true);
            setHistoryStatus(polytope, VisibilityCellStatus::UNDECIDED);
            if (mKeepingCells)
            {
                getComplex()->keepCell(polytope, VisibilityCellStatus::UNDECIDED);
                mCellComplex->keepMeasuredFacets(polytope);
            }
        }


        /**@brief Compute a visibility query to determine if the two polygons given as input are mutually visible or not */
        VisibilityResult arePolygonsVisible(const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1);
        /*
        const std::unordered_set<PluckerPolytope<P>*>& getPolytopes(VisibilitySilhouette* silhouette)
        {
            return mSilhouetteToPolytopeDictionary.find(silhouette)->second;
        }

        bool hasSilhouette(PluckerPolytope<P>* polytope)
        {
            return mPolytopeToSilhouetteDictionary.find(polytope) != mPolytopeToSilhouetteDictionary.end();
        }
        */


        /**@brief Find the next edge to be processed by the query
        */
        bool findNextEdge(size_t& aSilhouetteEdgeIndex, Silhouette * &aSilhouette, PluckerPolytope<P> * polytope, const std::string & occlusionTreeNodeSymbol);


        const std::vector<Silhouette*>& getSilhouettes()
        {
            return mSilhouetteContainer->getSilhouettes();
        }

        void setApproximateNormal(const MathVector3d & a)
        {
            mApproximateNormal = a;
        }

        const MathVector3d& getApproximateNormal() const
        {
            return mApproximateNormal;
        }
        bool isOccluded(PluckerPolytope<P> * polytope, PluckerPolyhedron<P>* polyhedron, const std::vector <Silhouette*> & silhouettes, const std::vector<P> & polytopeLines);

        /**@brief Whether no line of the cell meets the segment of the silhouette edge, so that splitting the cell with it is
        useless (Charneau, Aveneau and Fuchs 2007, Fig. 3; see MathGeometry::isEdgeRejectedByCell). Counted as
        EDGE_CELL_REJECTED_COUNT. Always false with rejectUselessEdges off, and for the point and the directional
        lights, whose cells live in a family of lines rather than in the general space.*/
        bool isEdgeUselessForCell(const SilhouetteMeshEdge& anEdge, PluckerPolytope<P>* aPolytope, PluckerPolyhedron<P>* aPolyhedron);

        /**@brief Whether the cell is smaller than the minimum aperture (see VisibilityExactQueryConfiguration::exactMinimumAperture):
        its diameter, or else twice its inradius, below the threshold of the query. Always false with the option off.*/
        bool isCellBelowMinimumAperture(PluckerPolytope<P>* aPolytope, PluckerPolyhedron<P>* aPolyhedron);

        /**@brief Whether the query drops the cells smaller than a minimum aperture (see isCellBelowMinimumAperture)*/
        bool hasMinimumAperture() const
        {
            return mMinimumApertureThreshold > 0.0;
        }

        /**@brief Return the configuration the query is running with */
        const VisibilityExactQueryConfiguration& getConfiguration() const
        {
            return mConfiguration;
        }

        /**@brief Return the statistic collector */
        HelperStatisticCollector* getStatistic()
        {
            return &mStatistic;
        }

        /**@brief Output the computation statistic in the console */
        void displayStatistic()
        {
            getStatistic()->display();
        }

        void getTimingStats(std::map<std::string, double> & stats)
        {
            return mStatistic.getTimingStats(stats);
        }

        void getCounts(std::map<std::string, int> & stats)
        {
            return mStatistic.getCounts(stats);
        }

        void getMeasures(std::map<std::string, double> & stats)
        {
            return mStatistic.getMeasures(stats);
        }
    private:

        /**@brief Create the initial source polygons from the polygons provided as input

        If the suport plane of one of the input polygon intersect the other polygon, we clip the intersected polygon using the equation of the support plane.
        After both input polygons have been clipped, we are sure that the supporting planes of the two source polygons do not intersect inside one of the source polygons
        */
        bool createInitialPolygons(const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1, bool normalization);

        /**@brief The way the lines of the query run, from the light to the receiver: the rays of a directional light,
        else the axis between the centers of the two polygons.*/
        const MathVector3d& getRayAxis() const
        {
            return mConfiguration.getLightType() == VisibilityLightType::DIRECTIONAL ? mLightDirection : mSourceAxis;
        }

        /**@brief Directional light: its direction (mLightDirection) from the center of vertices0, and its polygon,
        vertices1 projected onto the light plane, into someProjected (oriented toward the receiver). UNKNOWN when the
        query goes on with it; else the result of the query, already written: FAILURE for a light at the origin or a
        receiver of fewer than three vertices, HIDDEN for a receiver the rays graze or wholly behind the light plane.*/
        VisibilityResult prepareDirectionalLight(const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1, std::vector<float>& someProjected)
        {
            std::vector<MathVector3d> myReceiver;
            MathVector3d myCenter(0, 0, 0);
            for (size_t i = 0; i < numVertices0; i++)
            {
                myCenter += MathVector3d(vertices0[3 * i], vertices0[3 * i + 1], vertices0[3 * i + 2]);
            }
            if (numVertices0 > 0)
            {
                myCenter = myCenter * (1.0 / double(numVertices0));
            }
            for (size_t i = 0; i < numVertices1; i++)
            {
                myReceiver.push_back(MathVector3d(vertices1[3 * i], vertices1[3 * i + 1], vertices1[3 * i + 2]));
            }
            mLightDirection = VisibilityLightGeometry::getDirectionalAxis(myCenter);
            mLightCenter = myCenter;
            if (mLightDirection.isZero(0.0) || myReceiver.size() < 3)
            {
                if (!mConfiguration.silent)
                    std::cerr << "Directional light: " << (myReceiver.size() < 3 ? "the receiver must be a polygon" : "the center of the light must not be the origin") << std::endl;
                mResult.setVisibility(FAILURE, false);
                return FAILURE;
            }
            const MathVector3d myReceiverNormal = VisibilityLightGeometry::getNormal(myReceiver);
            bool myAhead = false;
            for (const MathVector3d& r : myReceiver)
            {
                myAhead = myAhead || (r - myCenter).dot(mLightDirection) > 0.0;
            }
            std::vector<MathVector3d> mySource = VisibilityLightGeometry::projectOnLightPlane(myReceiver, myCenter, mLightDirection);
            if (!myAhead || std::fabs(myReceiverNormal.dot(mLightDirection)) <= 1e-9)
            {
                // no ray reaches the receiver: hidden, the split tree a single hidden leaf
                VisibilityLightGeometry myLight;
                myLight.reset(VisibilityLightType::DIRECTIONAL, mySource, myReceiver, mLightDirection);
                mResult.setLight(myLight);
                if (mConfiguration.isRequested(VisibilityExactQueryConfiguration::LIGHTING)
                    && mConfiguration.solverType != VisibilityExactQueryConfiguration::MONTE_CARLO && !mConfiguration.detectApertureOnly)
                {
                    VisibilitySplitTree* myTree = mResult.createSplitTree();
                    myTree->reset(VisibilityLightType::DIRECTIONAL, mySource, myReceiver, mLightDirection);
                    myTree->setStatus(0, VisibilityCellStatus::HIDDEN);
                    myTree->finish(true);
                    if (mConfiguration.splitTree != nullptr)
                    {
                        *mConfiguration.splitTree = *myTree;
                    }
                }
                mResult.setVisibility(HIDDEN, true);
                return HIDDEN;
            }
            // the light faces the receiver: its normal along the rays
            if (VisibilityLightGeometry::getNormal(mySource).dot(mLightDirection) < 0.0)
            {
                std::reverse(mySource.begin(), mySource.end());
            }
            someProjected.clear();
            for (const MathVector3d& v : mySource)
            {
                someProjected.push_back(float(v.x));
                someProjected.push_back(float(v.y));
                someProjected.push_back(float(v.z));
            }
            return UNKNOWN;
        }

        /**@brief The light of the configuration; with aSegmentIsNone, NONE for an area light of fewer than three vertices
        (a segment light: no light geometry, no split tree). Polygon 0 must be set.*/
        VisibilityLightType getQueryLightType(bool aSegmentIsNone) const
        {
            const VisibilityLightType type = mConfiguration.getLightType();
            if (aSegmentIsNone && type == VisibilityLightType::AREA && mQueryPolygon[0]->getVertexCount() < 3)
            {
                return VisibilityLightType::NONE;
            }
            return type;
        }

        /**@brief The light and the receiver of the query, as it uses them (the polygons clipped against each other; NONE
        for a light of fewer than three vertices that is not a point light)*/
        VisibilityLightGeometry makeLightGeometry() const
        {
            VisibilityLightGeometry light;
            if (mQueryPolygon[0] == nullptr || mQueryPolygon[1] == nullptr)
            {
                return light;
            }
            const VisibilityLightType kind = getQueryLightType(true);
            std::vector<MathVector3d> source, receiver;
            for (size_t i = 0; i < mQueryPolygon[0]->getVertexCount(); i++)
            {
                source.push_back(mQueryPolygon[0]->getVertex(i));
            }
            for (size_t i = 0; i < mQueryPolygon[1]->getVertexCount(); i++)
            {
                receiver.push_back(mQueryPolygon[1]->getVertex(i));
            }
            light.reset(kind, source, receiver, mLightDirection);
            return light;
        }

        VisibilityExactQueryConfiguration mConfiguration;                     /**< @brief The configuration parameters of the query*/
        VisibilityQueryResult& mResult;                        /**< @brief Where the query writes what it computes*/
        VisibilityCellComplex_<P, S>* mCellComplex = nullptr;  /**< @brief The cells of the query, owned by the result*/
        VisibilitySplitTree* mSplitTree = nullptr;             /**< @brief The split tree being recorded, owned by the result (null when not recorded)*/
        GeometryOccluderSet* mScene;                                         /**< @brief The scene containing the triangle mesh occluders*/
        GeometryConvexPolygon* mQueryPolygon[2];               /**< @brief The two convex polygonal sources*/
        MathVector3d mSourceAxis;                              /**< @brief From the center of query polygon 0 to the center of query polygon 1, computed once with the polygons: their separation*/
        MathVector3d mLightDirection;                          /**< @brief Directional light: the direction of its rays, from the center of the light toward the origin (see VisibilityLightGeometry::getDirectionalAxis); zero for the other lights*/
        MathVector3d mLightCenter;                             /**< @brief Directional light: the center of the light, on its plane*/
        HelperVisualDebugger* mDebugger;                             /**< @brief The visual debugging information of the query*/
        HelperStatisticCollector mStatistic;                   /**< @brief The statistics of the query*/
        SilhouetteProcessor* mSilhouetteProcessor;   /**< @brief The silhouette processor for silhouette optimization heuristic*/

        S mTolerance;                                           /**< @brief The tolerance parameter used during computation*/
        MathPluckerNormalization<P, S> mNormalization;          /**< @brief How the Plucker points of the query are normalized*/
        std::unique_ptr<PluckerPolytopeLatticeChecker<P, S>> mLatticeChecker; /**< @brief The lattice check of the splits, null when it is off (see onSplitDone)*/
        MathVector3d mApproximateNormal;
        /** @brief The links between the polytopes and the silhouettes*/
 //      std::unordered_map<VisibilitySilhouette*, std::unordered_set<PluckerPolytope<P>*>> mSilhouetteToPolytopeDictionary;

        SilhouetteContainer* mSilhouetteContainer;
        /** @brief The faces of each occluder as this query sees them: those of the occluder set, shared and only read,
        with the faces the query clipped (see SilhouetteFaceTable). The silhouettes and the ray hits point into them.*/
        std::vector<SilhouetteFaceTable> mFaceTables;

        ShadowDiscontinuityExtractor<P, S>* mShadowExtractor;            /**< @brief Debug: the shadow discontinuities found so far, for the monitor of the configuration (see addVisibleCell)*/
        bool mExtractingShadows = false;                                 /**< @brief Whether the visible cells are read for the shadow discontinuities (see addVisibleCell)*/
        bool mMeasuring = false;                                         /**< @brief Whether the query prepares the visibility measure (see VisibilityCellComplex_::initMeasure)*/
        bool mRecording = false;                                         /**< @brief Whether the query records its split tree (VisibilityExactQueryConfiguration::splitTree)*/
        bool mKeepingCells = false;                                      /**< @brief Whether the visible and undecided cells stay in the result (a post-processing reads them)*/
        std::vector<float> mInputVertices[2];                            /**< @brief The two polygons as the query was given them, for its monster case*/
        std::vector<std::vector<uint32_t>> mShaftFaces;                  /**< @brief The faces of the shaft, by occluder, for the monster case (empty: every face, the scene was not filtered)*/
        mutable bool mMonsterStopped = false;                            /**< @brief Whether the query wrote its monster case, and stops (see isTimedOut)*/
        mutable size_t mMonsterDepth = 0;                                /**< @brief The deepest split of the query, kept when monster cases are asked for*/

        /**@brief Write the monster case of the query (aTrigger: "time" or "depth"), once, and stop it: isTimedOut answers
        true from now on. The result holds the path (VisibilityQueryResult::getMonsterCasePath). See HelperMonsterCase.*/
        void writeMonsterCase(const char* aTrigger) const
        {
            if (mMonsterStopped)
            {
                return;
            }
            mMonsterStopped = true;
            std::string error;
            const std::string path = HelperMonsterCase::write(mConfiguration, aTrigger, mResult.getTimeout().getElapsed(), mMonsterDepth,
                mInputVertices[0], mInputVertices[1], mScene, mShaftFaces, error);
            if (path.empty())
            {
                std::cerr << "monster case not written: " << error << std::endl;
                return;
            }
            mResult.setMonsterCasePath(path);
            if (!mConfiguration.silent)
            {
                std::cerr << "monster case (" << aTrigger << "): " << path << std::endl;
            }
        }

        /**@brief The verdict on a cell, written on its leaf of the split tree when one is recorded.*/
        void setHistoryStatus(PluckerPolytope<P>* aPolytope, VisibilityCellStatus aStatus)
        {
            if (mRecording && aPolytope != nullptr)
            {
                mSplitTree->setStatus(aPolytope->getHistoryNode(), aStatus);
            }
        }

        /**@brief Debug only: take the measure of a cell off the visible lines, and tell the debugger the shares now (its
        convergence plot). The form factor itself is computed from the cells of the result (see
        VisibilityQueryResult::computeFormFactor).*/
        void subtractCellMeasure(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron, bool undecided)
        {
            if (!mMeasuring || mDebugger == nullptr || polytope == nullptr)
            {
                return;
            }
            // the cell from its facets, each with its side (a cell without real lines has no line through both polygons)
            VisibilityLineMeasure& lineMeasure = mCellComplex->getLineMeasure();
            const double measure = mCellComplex->measureCell(polytope);
            if (undecided)
            {
                lineMeasure.subtractUndecided(measure);
            }
            else
            {
                lineMeasure.subtractHidden(measure);
            }
            publishVisibilityMeasure();
        }

        void publishVisibilityMeasure()
        {
            if (mDebugger != nullptr && mMeasuring)
            {
                const VisibilityLineMeasure& lineMeasure = mCellComplex->getLineMeasure();
                mDebugger->setVisibilityMeasure(lineMeasure.getVisiblePercentage(), lineMeasure.getUndecidedPercentage());
            }
        }
        /** @brief The order the aperture finder tries the silhouette edges in (see buildEdgeOrder): empty with the default
        ordering, which keeps the order of the silhouette container*/
        std::vector<std::pair<Silhouette*, size_t>> mEdgeOrder;

        /**@brief Build mEdgeOrder from the occluder ordering of the configuration (nothing for the default one)*/
        void buildApertureFinderEdgeOrder();

        bool mCellAdaptiveOrder = false;                                 /**< @brief See isCellAdaptiveOrder*/
        VisibilityOrderingStorage mApertureOrderingStorage;              /**< @brief The sample rays of the ordering of the aperture finder*/
        std::unordered_map<const Silhouette*, size_t> mSilhouetteIndex;  /**< @brief See getSilhouetteIndex*/

        /** @brief The lines from the vertices of the source, and from those of the receiver, through the two endpoints of
        an edge, oriented as the lines of the query (see isEdgeUselessForCell). A side is empty when the edge touches or
        crosses the plane of that polygon.*/
        struct EdgeGenerators
        {
            std::vector<P> source;
            std::vector<P> receiver;
        };
        std::map<std::pair<const SilhouetteMeshFace*, size_t>, EdgeGenerators> mEdgeGenerators; /**< @brief Per edge, computed once a query*/
        SilhouetteLineTable<P, S> mLineTable;                   /**< @brief The lines of the pieces of the silhouette edges (see simplifySilhouettes)*/
        double mMinimumApertureThreshold = 0.0;  /**< @brief The size under which a cell is dropped (0: none), see isCellBelowMinimumAperture*/
        void buildEdgeGenerators(const MathVector3d& a, const MathVector3d& b, EdgeGenerators& someGenerators) const;
        /** @brief The links between the silhouettes and the polytopes*/
    //    std::unordered_map<PluckerPolytope<P>*, std::unordered_set<VisibilitySilhouette*>> mPolytopeToSilhouetteDictionary;
    };

    template<class P, class S>
    VisibilityExactQuery_<P, S>::VisibilityExactQuery_(GeometryOccluderSet * aScene, const VisibilityExactQueryConfiguration & aConfiguration, S aTolerance, VisibilityQueryResult& aResult)
        : mConfiguration(aConfiguration),
        mResult(aResult),
        mScene(aScene),
        mDebugger(aResult.getDebugger()),
        mShadowExtractor(nullptr)
    {

        mStatistic.setDisplaySplitOccurence(aConfiguration.displaySplitOccurence);

        {
            HelperScopedTimer timer(getStatistic(), SILHOUETTE_PROCESSING);
            mSilhouetteProcessor = new SilhouetteProcessor(&mStatistic);
        }
        mQueryPolygon[0] = nullptr;
        mQueryPolygon[1] = nullptr;

        mTolerance = aTolerance;
        mSilhouetteContainer = new SilhouetteContainer(); // its rays cast in the prepared occluder set (see extractAllSilhouettes)
    }

    template<class P, class S>
    VisibilityExactQuery_<P, S>::~VisibilityExactQuery_()
    {
        delete mSilhouetteProcessor;
        delete mQueryPolygon[0];
        delete mQueryPolygon[1];
        delete mSilhouetteContainer;
        if (mShadowExtractor != nullptr && mConfiguration.shadowMonitor != nullptr)
        {
            // a query left half way: the monitor stops gathering
            mConfiguration.shadowMonitor->finish(std::vector<ShadowDiscontinuityArc>());
        }
        delete mShadowExtractor;
     }

    template<class P, class S>
    bool VisibilityExactQuery_<P, S>::createInitialPolygons(const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1, bool)
    {
        GeometryConvexPolygon myQuery0(vertices0, numVertices0);
        GeometryConvexPolygon myQuery1(vertices1, numVertices1);

        // the plane of a polygon comes from consecutive edges, that a repeated or a flat vertex breaks: computed again without it
        for (GeometryConvexPolygon* polygon : { &myQuery0, &myQuery1 })
        {
            const bool hasRepeated = polygon->removeRepeatedVertices();
            const bool hasFlat = polygon->removeFlatVertices();
            if (hasRepeated || hasFlat)
            {
                polygon->setPlane(MathGeometry::computePlane(*polygon));
            }
        }

        MathVector3d g1 = MathGeometry::getGravityCenter(myQuery0);
        MathVector3d g2 = MathGeometry::getGravityCenter(myQuery1);

        MathVector3d myN = g2 - g1;
        myN.normalize();
        if (myQuery0.getVertexCount() < 3 || myQuery1.getVertexCount() < 3)
        {

            if (myQuery0.getVertexCount() == 2)
            {
                myQuery0.setPlane(MathGeometry::computePlaneFromApproximateNormal(myQuery0, myN));
            }
            else if (myQuery0.getVertexCount() == 1)
            {
                MathVector3d myNormal = myN;
                myNormal.normalize();
                myQuery0.setPlane(MathPlane3d(myNormal.x, myNormal.y, myNormal.z, -myNormal.dot(myQuery0.getVertex(0))));
            }

            if (myQuery1.getVertexCount() == 2)
            {
                myN.x = -myN.x; myN.y = -myN.y; myN.z = -myN.z;
                myQuery1.setPlane(MathGeometry::computePlaneFromApproximateNormal(myQuery1, myN));
            }
            else if (myQuery1.getVertexCount() == 1)
            {
                myN.x = -myN.x; myN.y = -myN.y; myN.z = -myN.z;
                MathVector3d myNormal = myN;
                myNormal.normalize();
                myQuery1.setPlane(MathPlane3d(myNormal.x, myNormal.y, myNormal.z, -myNormal.dot(myQuery1.getVertex(0))));
            }
        }
        setApproximateNormal(myN);

        /* A directional light lies on its plane, across its rays (see prepareDirectionalLight): its plane is that one, not
        the one its vertices give, which is lost for a receiver the rays nearly graze, the light then a sliver. */
        const bool myDirectional = mConfiguration.getLightType() == VisibilityLightType::DIRECTIONAL && !mLightDirection.isZero(0.0);
        const MathPlane3d myLightPlane(mLightDirection.x, mLightDirection.y, mLightDirection.z, -mLightDirection.dot(mLightCenter));
        if (myDirectional)
        {
            myQuery0.setPlane(myLightPlane);
        }

        /* The guard band of the mutual clipping: GuardBandClipping, or, when the polygon crosses the plane of the other
        (vertices on both sides of it), cRelativeClipMargin of its size. Clipped at 1e-12, a light crossing the plane of
        the receiver keeps an edge on that plane: the lines through it lie in the plane of the receiver to about 1e-11,
        and where they cross it, the receiver points of the shadow discontinuities, is lost (arcs running from the
        receiver to the light). The sliver left out sees the other polygon at grazing angles: its share is negligible. */
        auto getClipMargin = [](const GeometryConvexPolygon& aPolygon, const MathPlane3d& aPlane)
        {
            const double cRelativeClipMargin = 1e-4;
            const double length = aPlane.mNormal.getNorm();
            bool front = false, back = false;
            double size = 0.0;
            const size_t count = aPolygon.getVertexCount();
            for (size_t i = 0; i < count; i++)
            {
                const double distance = length > 0.0 ? aPlane.dot(aPolygon.getVertex(i)) / length : 0.0;
                front = front || distance > MathArithmetic<double>::Tolerance();
                back = back || distance < -MathArithmetic<double>::Tolerance();
                size = std::max(size, (aPolygon.getVertex((i + 1) % count) - aPolygon.getVertex(i)).getNorm());
            }
            const double margin = front && back ? cRelativeClipMargin * size * length : 0.0;
            return std::max(margin, MathArithmetic<double>::GuardBandClipping());
        };

        if (!MathGeometry::clipWithGardBand(myQuery0, myQuery1.getPlane(), getClipMargin(myQuery0, myQuery1.getPlane())))
        {
            if (!mConfiguration.silent)
                std::cout << "Clipping failure" << std::endl;
            return false;
        }
        V_ASSERT(myQuery0.isValid());
        if (myDirectional)
        {
            myQuery0.setPlane(myLightPlane);   // a clip computes the plane again
        }

        if (!MathGeometry::clipWithGardBand(myQuery1, myQuery0.getPlane(), getClipMargin(myQuery1, myQuery0.getPlane())))
        {
            if (!mConfiguration.silent)
                std::cout << "Clipping failure" << std::endl;
            return false;
        }
        V_ASSERT(myQuery1.isValid());

        V_ASSERT(MathPredicates::getRelativePosition(myQuery0.getVertices(), myQuery1.getPlane()) == ON_POSITIVE_SIDE);
        V_ASSERT(MathPredicates::getRelativePosition(myQuery1.getVertices(), myQuery0.getPlane()) == ON_POSITIVE_SIDE);

        // the clipping may have put a vertex on another one
        myQuery0.removeRepeatedVertices();
        myQuery1.removeRepeatedVertices();

        mQueryPolygon[0] = new GeometryConvexPolygon(myQuery0);
        mQueryPolygon[1] = new GeometryConvexPolygon(myQuery1);

        return true;
    }

    template<class P, class S>
    VisibilityResult VisibilityExactQuery_<P, S>::arePolygonsVisible(const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1)
    {
        VisibilityResult result = UNKNOWN;

#if defined(ENABLE_GMP)
        /* The lazy arithmetics count their decisions for the whole thread: the query records what it added.*/
        struct LazyStatisticScope
        {
            HelperStatisticCollector* statistic;
            MathLazyStatistics start;
            ~LazyStatisticScope()
            {
                const MathLazyStatistics& now = getMathLazyStatistics();
                statistic->add(LAZY_DOUBLE_DECISION_COUNT, now.doubleDecisions - start.doubleDecisions);
                statistic->add(LAZY_INTERVAL_DECISION_COUNT, now.intervalDecisions - start.intervalDecisions);
                statistic->add(LAZY_EXACT_DECISION_COUNT, now.exactDecisions - start.exactDecisions);
                statistic->add(LAZY_EXACT_EVALUATION_COUNT, now.exactEvaluations - start.exactEvaluations);
            }
        } lazyStatistics{ &mStatistic, getMathLazyStatistics() };
#endif

        HelperScopedTimer timer(&mStatistic, VISIBILITY_QUERY);

        // the result holds this query only: its cells are those the query works on
        mResult.clear();
        mInputVertices[0].assign(vertices0, vertices0 + 3 * numVertices0);
        mInputVertices[1].assign(vertices1, vertices1 + 3 * numVertices1);
        mShaftFaces.clear();
        mMonsterStopped = false;
        mMonsterDepth = 0;
        mCellComplex = new VisibilityCellComplex_<P, S>();
        mResult.setCellComplex(mCellComplex);
        mSplitTree = nullptr;

        if (mDebugger != nullptr)
        {
            // the debugger restarts the clock of its timeout
            mDebugger->clear();
            mSilhouetteProcessor->attachVisualisationDebugger(mDebugger);
        }
        else
        {
            mResult.getTimeout().restart();
        }

        /* A directional light is its center: its rays run from it toward the origin, and its polygon is the receiver
        projected along them onto the light plane (see VisibilityLightGeometry), so that every point of the receiver has
        its ray. A receiver the rays graze, or wholly behind the light plane, gets none of them: hidden, at once. */
        std::vector<float> myProjected0;
        mLightDirection = MathVector3d(0, 0, 0);
        if (mConfiguration.getLightType() == VisibilityLightType::DIRECTIONAL)
        {
            const VisibilityResult myDirectional = prepareDirectionalLight(vertices0, numVertices0, vertices1, numVertices1, myProjected0);
            if (myDirectional != UNKNOWN)
            {
                return myDirectional;
            }
            vertices0 = &myProjected0[0];
            numVertices0 = myProjected0.size() / 3;
        }

        /* With the integer predicates, the occluders and the two polygons are snapped to one grid holding them all, with
        room to spare: the predicates between the lines through their vertices are then exact (MathIntegerPredicates).
        Without, the occluders read the geometry of the caller again. */
        std::vector<float> mySnapped0;
        std::vector<float> mySnapped1;
        if (mConfiguration.integerPredicates)
        {
            double myExtent = mScene->getExtent();
            for (size_t i = 0; i < 3 * numVertices0; i++) myExtent = std::max(myExtent, std::fabs(double(vertices0[i])));
            for (size_t i = 0; i < 3 * numVertices1; i++) myExtent = std::max(myExtent, std::fabs(double(vertices1[i])));
            const MathIntegerGrid myGrid(2.0 * myExtent);
            mScene->setGrid(myGrid);

            mySnapped0.assign(vertices0, vertices0 + 3 * numVertices0);
            mySnapped1.assign(vertices1, vertices1 + 3 * numVertices1);
            for (float& c : mySnapped0) c = myGrid.snap(c);
            for (float& c : mySnapped1) c = myGrid.snap(c);
            vertices0 = &mySnapped0[0];
            vertices1 = &mySnapped1[0];
        }
        else
        {
            mScene->setGrid(MathIntegerGrid());
        }

        {
            HelperScopedTimer timerBuild(&mStatistic, POLYTOPE_BUILD);
            if (!createInitialPolygons(vertices0, numVertices0, vertices1, numVertices1, mConfiguration.normalization != NO_NORMALIZATION))
            {
                if (!mConfiguration.silent)
                    std::cout << "Polygon initialization error" << std::endl;
                mResult.setVisibility(FAILURE, false);
                return FAILURE;
            }
        }
        // the axis of the query, once: the separation of the polygons
        mSourceAxis = MathGeometry::getGravityCenter(*mQueryPolygon[1]) - MathGeometry::getGravityCenter(*mQueryPolygon[0]);

        /* The normalization of the points of the query. The chart needs the source and the receiver well apart: each one
        lies on the positive side of the plane of the other after the clipping, and the chart normal is the one of the
        two planes the other polygon stands further from. A chart too thin to be trusted falls back to the hypersphere. */
        /* An exact arithmetic on the general lines decides every predicate of the CSG exactly, and breaks the ties by
        Simulation of Simplicity (see MathSoS): the polyhedron carries the symbolic perturbation. The hypersphere needs
        a square root, which leaves the rationals: the chart takes its place. */
        bool mySymbolic = false;
        if constexpr (MathSoSSupported<P, S>::value)
        {
            mySymbolic = mConfiguration.simulationOfSimplicity;
        }
        getComplex()->getPolyhedron()->setSymbolic(mySymbolic);

        {
            NormalizationType myType = mConfiguration.normalization;
            /* An exact arithmetic (with or without the symbolic perturbation) has no square root: the hypersphere would put
            the points on the sphere only to the rounding of an approximate root, and nothing is taken for zero there (the
            tolerance is 0). The chart, a division, takes its place; failing it, no normalization. */
            const bool myExact = MathIsExact<S>::value;
            if (myExact && myType == HYPERSPHERE_NORMALIZATION)
            {
                if (!mConfiguration.silent)
                    std::cerr << "Exact arithmetic: the hypersphere normalization needs a square root, the chart is used instead" << std::endl;
                myType = CHART_NORMALIZATION;
            }
            MathVector3_<S> myChartNormal = MathVector3_<S>::Zero();
            if (myType == CHART_NORMALIZATION)
            {
                double myMargin = 0.0;
                myChartNormal = MathPluckerNormalization<P, S>::computeChartNormal(*mQueryPolygon[0], *mQueryPolygon[1], myMargin);
                const double mySeparation = mSourceAxis.getNorm();
                if (!(myMargin > 1e-6 * mySeparation))
                {
                    // the hypersphere, or nothing in an exact arithmetic
                    myType = myExact ? NO_NORMALIZATION : HYPERSPHERE_NORMALIZATION;
                    if (!mConfiguration.silent)
                        std::cerr << "Chart normalization: the source and the receiver are too close to their planes (margin " << myMargin
                                  << "), falling back to " << (myExact ? "no normalization" : "the hypersphere") << std::endl;
                }
            }
            mNormalization = MathPluckerNormalization<P, S>(myType, myChartNormal);
        }

        getEventRegistry().clear();
        if (mConfiguration.getLightType() == VisibilityLightType::DIRECTIONAL)
        {
            // the rays run along the axis of the query: the edges are grouped by their trace on the screen across them (see
            // VisibilityEventRegistry::setProjection)
            getEventRegistry().setProjection(mLightDirection);
        }
        else if (MathPluckerCellTraits<P>::cPerspectiveScreen)
        {
            // the rays leave the point of the light: the edges are grouped by their trace on the screen seen from it
            getEventRegistry().setCentralProjection(MathGeometry::getGravityCenter(*mQueryPolygon[0]), mSourceAxis);
        }
        delete mShadowExtractor;
        mShadowExtractor = nullptr;
        mExtractingShadows = false;
        if (mConfiguration.isRequested(VisibilityExactQueryConfiguration::SHADOW_DISCONTINUITIES))
        {
            /* The shadows are traced on the plane of the receiver: a point or a segment has none. The discontinuities are
            read from every visible cell, which only the exact solvers produce, in their complete mode: the aperture finder
            as it certifies each cell, the sequential solver with the cells it keeps at its end. */
            if (mQueryPolygon[1]->getVertexCount() < 3)
            {
                if (!mConfiguration.silent)
                    std::cerr << "Shadow discontinuities: the receiver (query polygon 1) must be a polygon" << std::endl;
            }
            else if (mConfiguration.solverType == VisibilityExactQueryConfiguration::MONTE_CARLO || mConfiguration.detectApertureOnly)
            {
                if (!mConfiguration.silent)
                    std::cerr << "Shadow discontinuities: an exact solver with detectApertureOnly off is required" << std::endl;
            }
            else
            {
                mCellComplex->initShadows(*mQueryPolygon[0], *mQueryPolygon[1], getRayAxis());
                mExtractingShadows = true;
                if (mConfiguration.shadowMonitor != nullptr)
                {
                    // debug: the arcs found so far are followed while the query runs
                    mShadowExtractor = mCellComplex->createShadowExtractor();
                }
            }
        }
        /* The split tree is recorded by the exact solvers that search the whole beam: with an early stop, some cells are
        never decided.*/
        mRecording = false;
        if (mConfiguration.isRequested(VisibilityExactQueryConfiguration::LIGHTING))
        {
            if (mConfiguration.splitTree != nullptr)
            {
                // the tree of the configuration (deprecated) gets a copy of the result's at the end
                mConfiguration.splitTree->clear();
            }
            mRecording = mConfiguration.solverType != VisibilityExactQueryConfiguration::MONTE_CARLO && !mConfiguration.detectApertureOnly;
        }
        if (mRecording)
        {
            mSplitTree = mResult.createSplitTree();
        }
        /* The cells stay in the result when a post-processing reads them: the shadow discontinuities, the form factor (and
        the reserved ones). Only a complete exact search decides them all.*/
        mKeepingCells = (mConfiguration.isRequested(VisibilityExactQueryConfiguration::SHADOW_DISCONTINUITIES)
            || mConfiguration.isRequested(VisibilityExactQueryConfiguration::FORM_FACTOR)
            || mConfiguration.isRequested(VisibilityExactQueryConfiguration::DISCONTINUITY_MESH)
            || mConfiguration.isRequested(VisibilityExactQueryConfiguration::AMBIENT_OCCLUSION))
            && mConfiguration.solverType != VisibilityExactQueryConfiguration::MONTE_CARLO && !mConfiguration.detectApertureOnly;
        /* The visibility measure starts from every line through both polygons, and loses the cells found hidden as the
        solver finds them: only a complete exact search finds them all. */
        mMeasuring = false;
        if (mConfiguration.isRequested(VisibilityExactQueryConfiguration::FORM_FACTOR) && mConfiguration.solverType != VisibilityExactQueryConfiguration::MONTE_CARLO
            && !mConfiguration.detectApertureOnly)
        {
            // the measure tells a segment light itself (see VisibilityLineMeasure::init)
            mCellComplex->initMeasure(getQueryLightType(false), *mQueryPolygon[0], *mQueryPolygon[1], getRayAxis(), mConfiguration.visibilityMeasureSamples, mTolerance);
            mMeasuring = mCellComplex->getLineMeasure().isValid();
            publishVisibilityMeasure();
        }
        if (mConfiguration.shadowMonitor != nullptr)
        {
            // from now on another thread may read the traces of the cells found so far
            if (mShadowExtractor != nullptr)
            {
                mConfiguration.shadowMonitor->start();
            }
            else
            {
                mConfiguration.shadowMonitor->clear();
            }
        }

        if (mQueryPolygon[0]->getVertexCount() == 1 && mQueryPolygon[1]->getVertexCount() == 1)
        {
            /* The rays are cast against the silhouette container: it has to be filled first, or the segment
            meets nothing and every pair of points is answered visible. */
            {
                HelperScopedTimer timer(getStatistic(), SILHOUETTE_PROCESSING);
                mSilhouetteProcessor->init(*mQueryPolygon[0], *mQueryPolygon[1]);
                extractAllSilhouettes();
            }
            {
                HelperScopedTimer timer(getStatistic(), RAY_INTERSECTION);
                mSilhouetteContainer->prepare();
            }
            std::set<SilhouetteMeshFace*> intersectedFaces;
            result = findSceneIntersection(mQueryPolygon[0]->getVertex(0), mQueryPolygon[1]->getVertex(0), intersectedFaces) ? HIDDEN : VISIBLE;
        }
        else
        {
            {
                HelperScopedTimer timer(getStatistic(), SILHOUETTE_PROCESSING);
                //mScene->get()->restoreFacesGeometry(mScene);

                mSilhouetteProcessor->init(*mQueryPolygon[0], *mQueryPolygon[1]);
                extractAllSilhouettes();
                simplifySilhouettes();
            }
            {
                HelperScopedTimer timer(getStatistic(), RAY_INTERSECTION);
                mSilhouetteContainer->prepare();
            }

            {
                HelperScopedTimer timerBuild(&mStatistic, POLYTOPE_BUILD);

                PluckerPolytopeBuilder<P, S> builder(mNormalization, mTolerance, mExtractingShadows ? &getEventRegistry() : nullptr, mScene->getGrid());
                builder.setSourceAxis(getRayAxis());
                PluckerPolytope<P>* myPolytope = builder.build(*mQueryPolygon[0], *mQueryPolygon[1], getComplex()->getPolyhedron());
                getComplex()->appendPolytope(myPolytope);
                mLatticeChecker.reset();
                if (PluckerLatticeCheckSwitch::isEnabled())
                {
                    mLatticeChecker.reset(new PluckerPolytopeLatticeChecker<P, S>(mTolerance, getStatistic()));
                    mLatticeChecker->setInitialCell(getComplex()->getPolyhedron(), myPolytope);
                }

                /* The measure of all the lines is that of the initial cell: the beam through both polygons, which the
                polygons alone do not give when a light is not an area one (the lines of a directional light through the
                receiver need not cross the light polygon).*/
                if (mRecording)
                {
                    // the root of the split tree is the initial cell
                    const VisibilityLightType kind = getQueryLightType(true);
                    std::vector<MathVector3d> source, receiver;
                    for (size_t i = 0; i < mQueryPolygon[0]->getVertexCount(); i++)
                    {
                        source.push_back(mQueryPolygon[0]->getVertex(i));
                    }
                    for (size_t i = 0; i < mQueryPolygon[1]->getVertexCount(); i++)
                    {
                        receiver.push_back(mQueryPolygon[1]->getVertex(i));
                    }
                    myPolytope->setHistoryNode(mSplitTree->reset(kind, source, receiver, mLightDirection));
                }
                if (mMeasuring)
                {
                    mCellComplex->setInitialCell(myPolytope);
                    mMeasuring = mCellComplex->getLineMeasure().isValid();
                    publishVisibilityMeasure();
                }

                /* The minimum aperture, read against the initial cell: the lines through the two polygons stand for
                their size, as the normalized aperture is the square of the aperture over that size.*/
                mMinimumApertureThreshold = 0.0;
                if (mConfiguration.exactMinimumAperture && mConfiguration.minimumNormalizedApertureSize > 0.0)
                {
                    const double diameter = MathGeometry::cellDiameter<P, S>(myPolytope, getComplex()->getPolyhedron());
                    if (diameter > 0.0)
                    {
                        mMinimumApertureThreshold = std::sqrt(mConfiguration.minimumNormalizedApertureSize) * diameter;
                    }
                }
            }
            VisibilitySolver<P, S>* solver;

            // the order the aperture finder tries the edges in, from the occluder ordering of the configuration
            mEdgeOrder.clear();
            mEdgeGenerators.clear();
            mCellAdaptiveOrder = false;
            mApertureOrderingStorage = VisibilityOrderingStorage();
            mSilhouetteIndex.clear();
            if (mConfiguration.solverType == VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER)
            {
                buildApertureFinderEdgeOrder();
            }

            switch (mConfiguration.solverType)
            {
                case VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER:
                    solver = new VisibilityApertureFinder<P, S>(this, mNormalization, mTolerance, mConfiguration.detectApertureOnly);
                break;

                case VisibilityExactQueryConfiguration::MONTE_CARLO:
                    solver = new VisibilityAggressiveSolver<P, S>(this, mTolerance,
                                       mConfiguration.detectApertureOnly, 
                                       mConfiguration.minimumNormalizedApertureSize,
                                       mConfiguration.confidenceValue);
                break;                
                case VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER:
                    solver = new VisibilitySequentialSolver<P, S>(this, mNormalization, mTolerance, mConfiguration.detectApertureOnly);
                break;
            }
            if (mDebugger != nullptr)
            {
                solver->attachVisualisationDebugger(mDebugger);
            }
            result = solver->resolve();
          
            delete solver;
        }
        /* The verdict, and whether every line was searched: an early stop, Monte Carlo, a timeout or a failure leave the
        cells undecided, and no post-processing can read them.*/
        const bool complete = result != FAILURE && !isTimedOut() && !mConfiguration.detectApertureOnly
            && mConfiguration.solverType != VisibilityExactQueryConfiguration::MONTE_CARLO;
        mResult.setVisibility(result, complete);
        mResult.setLight(makeLightGeometry());
        if (mRecording)
        {
            // a search given up leaves cells unsplit: no point can be lit from its tree
            mSplitTree->finish(complete);
            if (mConfiguration.splitTree != nullptr)
            {
                *mConfiguration.splitTree = *mSplitTree;
            }
        }

        if (mShadowExtractor != nullptr)
        {
            // debug: the monitor gets the arcs joined over the cells (the result traces them again, see
            // VisibilityQueryResult::computeShadowDiscontinuities)
            std::vector<ShadowDiscontinuityArc> arcs;
            mShadowExtractor->getArcs(arcs);
            mConfiguration.shadowMonitor->finish(arcs);
            delete mShadowExtractor;
            mShadowExtractor = nullptr;
        }

        // the cells the search is done with go: the result keeps the visible and undecided ones, when asked for
        getComplex()->finish();
        return result;
    }

    template<class P, class S>
    void VisibilityExactQuery_<P, S>::buildApertureFinderEdgeOrder()
    {
        /* The default ordering (by geometry id, with no ordering of the caller) is the order of the silhouette container:
        the search runs as it always did. */
        if (mConfiguration.customOccluderOrdering == nullptr && mConfiguration.occluderOrdering == VisibilityExactQueryConfiguration::GEOMETRY_ID_ORDERING)
        {
            return;
        }
        std::unique_ptr<VisibilityOccluderOrdering> owned;
        const VisibilityOccluderOrdering* ordering = mConfiguration.customOccluderOrdering;
        if (ordering == nullptr)
        {
            owned = makeOccluderOrdering(mConfiguration.occluderOrdering, mConfiguration.orderingSeed);
            ordering = owned.get();
        }
        // what the ordering reads of the query; its sample rays are kept for the order cell by cell
        VisibilityOrderingContext context;
        initOrderingContext(context, &mApertureOrderingStorage);
        buildEdgeOrder(mSilhouetteContainer->getSilhouettes(), *ordering, context, mEdgeOrder);
        mCellAdaptiveOrder = ordering->isDynamic() && mApertureOrderingStorage.samples != nullptr;
    }

    template<class P, class S>
    void VisibilityExactQuery_<P, S>::buildEdgeGenerators(const MathVector3d& a, const MathVector3d& b, EdgeGenerators& someGenerators) const
    {
        /* Each polygon lies on the positive side of the plane of the other (see createInitialPolygons), and the lines of
        the query run from the source to the receiver. A line through the source and a point e of the edge is oriented
        source to e when e is on the side of the receiver, e to source when it is behind the source; a line through the
        receiver and e, e to receiver when e is on the side of the source, receiver to e when it is beyond the receiver.*/
        auto side = [&](const GeometryConvexPolygon& aPolygon, bool isSource, std::vector<P>& someLines)
        {
            const MathPlane3d& plane = aPolygon.getPlane();
            const double margin = MathArithmetic<double>::Tolerance();
            const double da = plane.dot(a);
            const double db = plane.dot(b);
            int sign = 0;
            if (da > margin && db > margin)
            {
                sign = 1;
            }
            else if (da < -margin && db < -margin)
            {
                sign = -1;
            }
            else
            {
                return; // the edge touches or crosses the plane: no hull of lines through both
            }
            for (size_t i = 0; i < aPolygon.getVertexCount(); i++)
            {
                const MathVector3d v = convert<MathVector3d>(aPolygon.getVertex(i));
                for (const MathVector3d& e : { a, b })
                {
                    const bool fromVertex = isSource ? sign > 0 : sign < 0;
                    const P line = fromVertex ? P(v, e) : P(e, v);
                    someLines.push_back(mNormalization.normalizePoint(line));
                }
            }
        };
        side(*mQueryPolygon[0], true, someGenerators.source);
        side(*mQueryPolygon[1], false, someGenerators.receiver);
    }

    template<class P, class S>
    bool VisibilityExactQuery_<P, S>::isEdgeUselessForCell(const SilhouetteMeshEdge& anEdge, PluckerPolytope<P>* aPolytope, PluckerPolyhedron<P>* aPolyhedron)
    {
        if constexpr (MathPluckerCellTraits<P>::cAllLinesReal)
        {
            return false;
        }
        else
        {
            if (!mConfiguration.rejectUselessEdges || anEdge.mFace == nullptr)
            {
                return false;
            }
            const std::pair<const SilhouetteMeshFace*, size_t> key(anEdge.mFace, anEdge.mEdgeIndex);
            auto it = mEdgeGenerators.find(key);
            if (it == mEdgeGenerators.end())
            {
                const MathVector2i ends = anEdge.mFace->getEdge(anEdge.mEdgeIndex);
                EdgeGenerators generators;
                buildEdgeGenerators(convert<MathVector3d>(anEdge.mFace->getVertex(ends.x)), convert<MathVector3d>(anEdge.mFace->getVertex(ends.y)), generators);
                it = mEdgeGenerators.emplace(key, std::move(generators)).first;
            }
            if (MathGeometry::isEdgeRejectedByCell<P, S>(it->second.source, aPolytope, aPolyhedron, mTolerance)
                || MathGeometry::isEdgeRejectedByCell<P, S>(it->second.receiver, aPolytope, aPolyhedron, mTolerance))
            {
                getStatistic()->inc(EDGE_CELL_REJECTED_COUNT);
                return true;
            }
            return false;
        }
    }

    template<class P, class S>
    bool VisibilityExactQuery_<P, S>::isCellBelowMinimumAperture(PluckerPolytope<P>* aPolytope, PluckerPolyhedron<P>* aPolyhedron)
    {
        if (!(mMinimumApertureThreshold > 0.0))
        {
            return false;
        }
        const double diameter = MathGeometry::cellDiameter<P, S>(aPolytope, aPolyhedron);
        if (diameter < 0.0)
        {
            return false;
        }
        if (diameter < mMinimumApertureThreshold)
        {
            getStatistic()->inc(SMALL_CELL_DIAMETER_REJECTED_COUNT);
            return true;
        }
        // the inradius is at most half the diameter: only a cell wide enough on the whole asks for the program
        getStatistic()->inc(SMALL_CELL_PROGRAM_COUNT);
        const double inradius = MathGeometry::cellInradius<P, S>(aPolytope, aPolyhedron, mTolerance, diameter);
        if (inradius >= 0.0 && 2.0 * inradius < mMinimumApertureThreshold)
        {
            getStatistic()->inc(SMALL_CELL_INRADIUS_REJECTED_COUNT);
            return true;
        }
        return false;
    }

    template<class P, class S>
    bool VisibilityExactQuery_<P, S>::findNextEdge(size_t& aSilhouetteEdgeIndex, Silhouette * &aSilhouette, PluckerPolytope<P> * aPolytope, const std::string & occlusionTreeNodeSymbol)
    {
        HelperScopedTimer timer(getStatistic(), OCCLUDER_TREATMENT);
#ifdef OUTPUT_DEBUG_FILE
        std::ofstream& debugOutput = mDebugger->getDebugOutput();
        V_LOG(debugOutput, "VisibilityExactQuery<P, S>::findTheBestValidEdge BEGIN", occlusionTreeNodeSymbol);
#endif

        // the order of the occluder ordering, when it is not the default one: the first edge still active
        if (!mEdgeOrder.empty())
        {
            for (const std::pair<Silhouette*, size_t>& edge : mEdgeOrder)
            {
                if (edge.first->getEdges()[edge.second].mIsActive)
                {
                    aSilhouette = edge.first;
                    aSilhouetteEdgeIndex = edge.second;
                    return true;
                }
            }
            return false;
        }

        const std::vector<Silhouette*>& mySilhouettes = mSilhouetteContainer->getSilhouettes();

        double myScore = 1e32;
        bool found = false;

        Silhouette* mySilhouette = nullptr;

        MathPlane3d aPlane0 = getQueryPolygon(0)->getPlane();

        const MathPlane3d& myPlane = getQueryPolygon(0)->getPlane();
        for (auto iter = mySilhouettes.begin(); iter != mySilhouettes.end(); iter++)
        {
            Silhouette* s = (*iter);

            auto& edges = s->getEdges();

            for (size_t silhouetteEdgeIndex = 0; silhouetteEdgeIndex < edges.size(); silhouetteEdgeIndex++)
            {
                SilhouetteEdge& edge = edges[silhouetteEdgeIndex];
                if (edge.mIsActive)
                {
                    /*
                    if (edge.mScore < 0.0)
                    {
                        ConnectedMeshElement* f = edge.mFace;
                        size_t edgeIndex = edge.mEdgeIndex;
                        MathVector2i ei = f->getEdge(edgeIndex);
                        edge.mScore = aPlane0.dot(convert<MathVector3d>(f->getVertex(ei.x)));
                    }
                    if (edge.mScore < myScore)
                    */
                    {
                        found = true;
                        myScore = edge.mScore;
                        aSilhouetteEdgeIndex = silhouetteEdgeIndex;
                        mySilhouette = s;
                    }
                }
                if (found)
                    break;
            }

            if (found)
                break;
        }

        if (found)
        {
#ifdef OUTPUT_DEBUG_FILE
            std::stringstream ss;
            ss << "VisibilityExactQuery<P, S>::findTheBestValidEdge END return True (Edge found)";
            V_LOG(debugOutput, ss.str(), occlusionTreeNodeSymbol);
#endif
            aSilhouette = mySilhouette;

        }
        else
        {
#ifdef OUTPUT_DEBUG_FILE
            V_LOG(debugOutput, "VisibilityExactQuery<P, S>::findTheBestValidEdge END return False (No edge found)", occlusionTreeNodeSymbol);
#endif
        }
        return found;
    }

    template<class P, class S>
    bool VisibilityExactQuery_<P, S>::isOccluded(PluckerPolytope<P>* polytope, PluckerPolyhedron<P>* polyhedron, const std::vector <Silhouette*> & aSilhouettes, const std::vector<P> & polytopeLines)
    {
        // the strict reading keeps every visible cell
        return SilhouetteContainer::isOccluded(polytope, polyhedron, aSilhouettes, polytopeLines, mTolerance, isKeepingEveryVisibleCell());
    }

    template<class P, class S>
    bool VisibilityExactQuery_<P, S>::findSceneIntersection(const MathVector3d & aBegin, const MathVector3d & anEnd, std::set<SilhouetteMeshFace*> & anIntersectedFaces, double radiusAtStart, double radiusAtEnd)
    {
        const bool thin = (radiusAtStart == 0.0 && radiusAtEnd == 0.0);

        /* Early stop traces no fat ray: it stops at the first aperture it can prove, and the
        body a wide cast searches with is the whole cell — the very thing it declined to
        examine. A wide cast reaching here is a caller that asked the finder for work it is
        switched off to do, so the beam is refused rather than traced: the answer stays the
        thin one, which is all early stop ever meant to have. */
        if (!thin && mConfiguration.detectApertureOnly)
        {
            V_ASSERT(false);
            return false;
        }

        MathVector3d myBegin = aBegin;
        MathVector3d myDir = anEnd - aBegin;
        double myMax = myDir.normalize();

        VisibilityRay myRay;
        myRay.org[0] = (float)myBegin.x;
        myRay.org[1] = (float)myBegin.y;
        myRay.org[2] = (float)myBegin.z;
        myRay.dir[0] = (float)myDir.x;
        myRay.dir[1] = (float)myDir.y;
        myRay.dir[2] = (float)myDir.z;
        myRay.tfar = (float)myMax;
        myRay.tnear = 0;

        bool intersect = false;

        {
            HelperScopedTimer timer(getStatistic(), RAY_INTERSECTION);
            getStatistic()->inc(RAY_COUNT);

            intersect = mSilhouetteContainer->intersect(&myRay, radiusAtStart, radiusAtEnd);
        }

        if (mDebugger != nullptr && thin)
        {
            mDebugger->addSamplingLine(convert<MathVector3f>(aBegin), convert<MathVector3f>(anEnd), intersect);
        }

        if (intersect)
        {
            for (size_t i = 0; i < myRay.mPrimitiveIds.size(); i++)
            {
                //:TODO: replace wihth accessors
                size_t myPrimitive = myRay.mPrimitiveIds[i];
                size_t geometryId = myRay.mGeometryIds[i];

                SilhouetteMeshFace* myFace = const_cast<SilhouetteMeshFace*>(&mFaceTables[geometryId][myPrimitive]);
                anIntersectedFaces.insert(myFace);
            }
            return true;
        }

        if (mDebugger != nullptr && thin)
        {
            mDebugger->addStabbingLine(convert<MathVector3f>(aBegin), convert<MathVector3f>(anEnd));
        }

        return false;
    }

    template<class P, class S>
    bool VisibilityExactQuery_<P, S>::castSampleRay(const MathVector3d& aBegin, const MathVector3d& anEnd, VisibilitySampleHits& someHits)
    {
        someHits.clear();
        MathVector3d myDir = anEnd - aBegin;
        const double myMax = myDir.normalize();

        VisibilityRay myRay;
        myRay.org[0] = (float)aBegin.x;
        myRay.org[1] = (float)aBegin.y;
        myRay.org[2] = (float)aBegin.z;
        myRay.dir[0] = (float)myDir.x;
        myRay.dir[1] = (float)myDir.y;
        myRay.dir[2] = (float)myDir.z;
        myRay.tfar = (float)myMax;
        myRay.tnear = 0;

        bool intersect = false;
        {
            HelperScopedTimer timer(getStatistic(), RAY_INTERSECTION);
            getStatistic()->inc(RAY_COUNT);
            intersect = mSilhouetteContainer->intersect(&myRay);
        }
        if (!intersect)
        {
            return false;
        }
        for (size_t i = 0; i < myRay.mPrimitiveIds.size(); i++)
        {
            const size_t geometryId = myRay.mGeometryIds[i];
            const SilhouetteMeshFace* face = &mFaceTables[geometryId][myRay.mPrimitiveIds[i]];
            const size_t key = getPatchOf(face);
            if (key == cNoOccluderKey)
            {
                continue;
            }
            const auto hit = std::make_pair(key, face);
            if (std::find(someHits.begin(), someHits.end(), hit) == someHits.end())
            {
                someHits.push_back(hit);
            }
        }
        return true;
    }

    template<class P, class S>
    size_t VisibilityExactQuery_<P, S>::getSilhouetteIndex(const Silhouette* aSilhouette)
    {
        if (aSilhouette == nullptr)
        {
            return cNoOccluderKey;
        }
        const std::vector<Silhouette*>& silhouettes = mSilhouetteContainer->getSilhouettes();
        if (mSilhouetteIndex.size() != silhouettes.size())
        {
            mSilhouetteIndex.clear();
            for (size_t i = 0; i < silhouettes.size(); i++)
            {
                mSilhouetteIndex[silhouettes[i]] = i;
            }
        }
        auto index = mSilhouetteIndex.find(aSilhouette);
        return index == mSilhouetteIndex.end() ? cNoOccluderKey : index->second;
    }

    template<class P, class S>
    void VisibilityExactQuery_<P, S>::initOrderingContext(VisibilityOrderingContext& aContext, VisibilityOrderingStorage* aStorage)
    {
        aContext.light = getQueryPolygon(0);
        aContext.receiver = getQueryPolygon(1);
        aContext.lightCenter = MathGeometry::getGravityCenter(*aContext.light);
        aContext.receiverCenter = MathGeometry::getGravityCenter(*aContext.receiver);
        aContext.storage = aStorage;
        aContext.statistic = getStatistic();
        aContext.rayCount = mConfiguration.orderingRayCount;

        // the lines of the query, as Monte Carlo draws them, from a generator of their own: reproducible from the seed
        std::shared_ptr<std::mt19937> generator = std::make_shared<std::mt19937>(mConfiguration.orderingSeed);
        VisibilityRandomSource random;
        random.random = [generator]() { return std::uniform_real_distribution<double>(0.0, 1.0)(*generator); };
        std::shared_ptr<VisibilityLineSampler> sampler = std::make_shared<VisibilityLineSampler>(*aContext.light, *aContext.receiver, mLightDirection, random);
        aContext.sampleLine = [sampler](MathVector3d& aBegin, MathVector3d& anEnd) { return sampler->sample(aBegin, anEnd); };
        aContext.castRay = [this](const MathVector3d& aBegin, const MathVector3d& anEnd, VisibilitySampleHits& someHits)
        {
            return castSampleRay(aBegin, anEnd, someHits);
        };
        aContext.patchOf = [this](const SilhouetteMeshFace* aFace) { return getPatchOf(aFace); };
        // the lines of the initial sampling, and those added during the query, are drawn with the sampling lines of Monte Carlo
        aContext.showSamplingLine = nullptr;
        if (mDebugger != nullptr)
        {
            HelperVisualDebugger* debugger = mDebugger;
            aContext.showSamplingLine = [debugger](const MathVector3d& aBegin, const MathVector3d& anEnd, bool aIsBlocked)
            {
                debugger->addSamplingLine(convert<MathVector3f>(aBegin), convert<MathVector3f>(anEnd), aIsBlocked);
            };
        }
    }

    template<class P, class S>
    bool VisibilityExactQuery_<P, S>::hasSceneIntersection(const MathVector3d & aBegin, const MathVector3d & anEnd)
    {
        MathVector3d myBegin = aBegin;
        MathVector3d myDir = anEnd - aBegin;
        double myMax = myDir.normalize();

        VisibilityRay myRay;
        myRay.org[0] = (float)myBegin.x;
        myRay.org[1] = (float)myBegin.y;
        myRay.org[2] = (float)myBegin.z;
        myRay.dir[0] = (float)myDir.x;
        myRay.dir[1] = (float)myDir.y;
        myRay.dir[2] = (float)myDir.z;
        myRay.tfar = (float)myMax;
        myRay.tnear = 0;

        bool intersect = false;

        {
            HelperScopedTimer timer(getStatistic(), RAY_INTERSECTION);
            getStatistic()->inc(RAY_COUNT);

            intersect = mSilhouetteContainer->intersect(&myRay);
        }

        if (mDebugger != nullptr)
        {
            mDebugger->addSamplingLine(convert<MathVector3f>(aBegin), convert<MathVector3f>(anEnd), intersect);
        }

        return intersect;
    }
    template<class P, class S>
    void VisibilityExactQuery_<P, S>::extractAllSilhouettes()
    {
        const size_t occluderCount = mScene->getOccluderCount();
        mFaceTables.resize(occluderCount);

        /* The faces that may lie in the shaft, from the face hierarchy of the prepared occluder set: the others have no
        edge in it, and would only be visited to be found outside. Without a hierarchy (a set not prepared), every face
        is visited.*/
        const GeometryFaceBvh& bvh = mScene->getFaceBvh();
        const std::vector<MathPlane3d>* shaftPlanes = mSilhouetteProcessor->getShaftPlanes();
        // the hierarchy has the faces as they were prepared, not snapped to the grid of the integer predicates
        const bool prepared = bvh.size() > 0 && !mScene->getGrid().isValid();
        const bool filtered = prepared && shaftPlanes != nullptr;
        mSilhouetteContainer->setOccluders(prepared ? mScene : nullptr, mConfiguration.useEmbree);
        std::vector<std::vector<uint32_t>> candidates(filtered ? occluderCount : 0);
        if (filtered)
        {
            bvh.collectInShaft(*shaftPlanes, [&candidates](const GeometryFaceBvh::Face& aFace)
            {
                candidates[aFace.geometryId].push_back(aFace.face);
            });
            for (auto& faces : candidates)
            {
                std::sort(faces.begin(), faces.end()); // the seeds in the order of the full scan
            }
            if (!mConfiguration.monsterCaseFolder.empty())
            {
                mShaftFaces = candidates;
            }
        }

        for (size_t geometryId = 0; geometryId < occluderCount; geometryId++)
        {
            std::vector<Silhouette*> silhouettes;
            mFaceTables[geometryId].reset(mScene->getOccluderConnectedFaces(geometryId));
            if (mConfiguration.clipOccludersToSources)
            {
                clipOccluderFaces(geometryId, filtered ? &candidates[geometryId] : nullptr);
            }

            mSilhouetteProcessor->extractSilhouette(geometryId, mFaceTables[geometryId], mConfiguration.silhouetteOptimization, silhouettes,
                                                    filtered ? &candidates[geometryId] : nullptr);

            for (auto s:silhouettes)
            {
                mSilhouetteContainer->addSilhouette(s);
            }

        }
    }

    template<class P, class S>
    void VisibilityExactQuery_<P, S>::simplifySilhouettes()
    {
        const std::vector<Silhouette*>& silhouettes = mSilhouetteContainer->getSilhouettes();
        auto getEnds = [](const SilhouetteMeshEdge& aPiece, MathVector3d& a, MathVector3d& b)
        {
            const MathVector2i ends = aPiece.mFace->getEdge(aPiece.mEdgeIndex);
            a = convert<MathVector3d>(aPiece.mFace->getVertex(ends.x));
            b = convert<MathVector3d>(aPiece.mFace->getVertex(ends.y));
        };
        // the hash of the table is scaled by the coordinates of the pieces
        double radius = 0.0;
        for (Silhouette* s : silhouettes)
        {
            for (const SilhouetteMeshEdge& piece : s->getMeshEdges())
            {
                MathVector3d a, b;
                getEnds(piece, a, b);
                radius = std::max(radius, std::max(a.getNorm(), b.getNorm()));
            }
        }
        mLineTable.reset(radius, MathArithmetic<S>::to_double(mTolerance));
        const double chainDistance = getEdgeChainDistance(radius);
        size_t chainedCount = 0;
        std::vector<SilhouetteEdgeChains::Segment> segments;
        std::vector<SilhouetteEdgeChains::Chain> chains;
        for (Silhouette* s : silhouettes)
        {
            // the chains of the pieces of the silhouette, their vertices named by their address in the mesh
            std::vector<SilhouetteMeshEdge>& pieces = s->getMeshEdges();
            segments.clear();
            for (const SilhouetteMeshEdge& piece : pieces)
            {
                const MathVector2i ends = piece.mFace->getEdge(piece.mEdgeIndex);
                const MathVector3f& a = piece.mFace->getVertex(ends.x);
                const MathVector3f& b = piece.mFace->getVertex(ends.y);
                segments.push_back(SilhouetteEdgeChains::Segment{ &a, &b, convert<MathVector3d>(a), convert<MathVector3d>(b) });
            }
            SilhouetteEdgeChains::build(segments, chainDistance, chains);
            // a chain is one segment from its start to its end in the line table
            for (const SilhouetteEdgeChains::Chain& chain : chains)
            {
                int orientation = 1;
                const P plucker = mNormalization.normalizeHyperplane(MathGeometry::createEdgeFromPoints<P>(chain.mStart, chain.mEnd));
                const size_t line = mLineTable.findOrAdd(chain.mStart, chain.mEnd, plucker, mTolerance, orientation);
                for (size_t i = 0; i < chain.mSegments.size(); i++)
                {
                    SilhouetteMeshEdge& piece = pieces[chain.mSegments[i]];
                    piece.mLine = line;
                    piece.mLineSign = orientation * chain.mOrientations[i];
                }
                chainedCount += chain.mSegments.size() - 1;
            }
        }
        // within a silhouette, the pieces on one line the same way are one candidate of the CSG
        size_t pieceCount = 0;
        size_t edgeCount = 0;
        for (Silhouette* s : silhouettes)
        {
            s->mergeCollinearEdges();
            pieceCount += s->getMeshEdges().size();
            edgeCount += s->getEdges().size();
        }
        getStatistic()->add(SILHOUETTE_PIECE_COUNT, pieceCount);
        getStatistic()->add(SILHOUETTE_MERGED_EDGE_COUNT, edgeCount);
        getStatistic()->add(SILHOUETTE_LINE_COUNT, mLineTable.getLineCount());
        getStatistic()->add(SILHOUETTE_CHAINED_PIECE_COUNT, chainedCount);
    }

    template<class P, class S>
    double VisibilityExactQuery_<P, S>::getEdgeChainDistance(double aRadius) const
    {
        double tolerance = mConfiguration.edgeChainTolerance;
        if (tolerance < 0.0)
        {
            // the rounding of the float vertices, in double only: the other precisions keep the input exact
            tolerance = mConfiguration.precision == VisibilityExactQueryConfiguration::DOUBLE ? 8.0 * double(std::numeric_limits<float>::epsilon()) : 0.0;
        }
        return tolerance * aRadius;
    }

    template<class P, class S>
    size_t VisibilityExactQuery_<P, S>::createLineHyperplane(size_t aLine, bool anInputLine, PluckerPolyhedron<P>* aPolyhedron)
    {
        typename SilhouetteLineTable<P, S>::Line& line = mLineTable.getLine(aLine);
        if (line.mHyperPlaneIndex == 0)
        {
            // created from the first segment of the line (a chain: through its ends), oriented as the line
            const MathVector3d a = line.mStart;
            const MathVector3d b = line.mEnd;
            const P hyperplane = mNormalization.normalizeHyperplane(MathGeometry::createEdgeFromPoints<P>(a, b));
            const size_t index = aPolyhedron->addSplittingHyperplane(hyperplane, mNormalization.isUnitNorm(), mTolerance);
            const MathIntegerGrid& grid = getGrid();
            if (anInputLine && grid.isOnGrid(a) && grid.isOnGrid(b))
            {
                aPolyhedron->setInputLine(index, grid.toInteger(a), grid.toInteger(b));
            }
            // the symbolic perturbation of the new hyperplane (Simulation of Simplicity, exact arithmetic)
            if constexpr (MathSoSSupported<P, S>::value)
            {
                if (aPolyhedron->isSymbolic())
                {
                    aPolyhedron->setPerturbation(index, MathSoS<P, S>::perturbationOf(index));
                }
            }
            line.mHyperPlaneIndex = index;
            line.mHyperPlaneSign = 1;
        }
        return line.mHyperPlaneIndex;
    }

    template<class P, class S>
    size_t VisibilityExactQuery_<P, S>::getLineHyperplane(const SilhouetteMeshEdge& aPiece, PluckerPolyhedron<P>* aPolyhedron, int& aSign)
    {
        const size_t index = createLineHyperplane(aPiece.mLine, true, aPolyhedron);
        // the piece is mLineSign times the line, the hyperplane mHyperPlaneSign times the line
        aSign = aPiece.mLineSign * mLineTable.getLine(aPiece.mLine).mHyperPlaneSign;
        return index;
    }

    template<class P, class S>
    size_t VisibilityExactQuery_<P, S>::getSegmentHyperplane(const MathVector3d& a, const MathVector3d& b, PluckerPolyhedron<P>* aPolyhedron, int& aSign)
    {
        int orientation = 1;
        const P plucker = mNormalization.normalizeHyperplane(MathGeometry::createEdgeFromPoints<P>(a, b));
        const size_t line = mLineTable.findOrAdd(a, b, plucker, mTolerance, orientation);
        const size_t index = createLineHyperplane(line, false, aPolyhedron);
        aSign = orientation * mLineTable.getLine(line).mHyperPlaneSign;
        return index;
    }

    template<class P, class S>
    void VisibilityExactQuery_<P, S>::clipOccluderFaces(size_t aGeometryId, std::vector<uint32_t>* someFaces)
    {
        /* The planes, of unit normal, the side kept n.x > offset: that of the receiver, then that of the source (the
        order of the scene bake's clip of old). Each query polygon has its plane with the other polygon on its positive
        side, that of a point or of a segment included (see the construction of the query polygons).*/
        struct ClipPlane
        {
            MathVector3d normal;
            double offset;
        };
        std::vector<ClipPlane> planes;
        for (int i = 1; i >= 0; i--)
        {
            const MathPlane3d& plane = mQueryPolygon[i]->getPlane();
            MathVector3d normal(plane.getNormal());
            const double length = normal.getNorm();
            if (length > 0.0)
            {
                planes.push_back(ClipPlane{ normal * (1.0 / length), -plane.d / length });
            }
        }
        // the scene is in floats: its points on a plane are on it to the float rounding
        const double tolerance = 1e-6 * std::max(mScene->getExtent(), 1e-30);

        SilhouetteFaceTable& table = mFaceTables[aGeometryId];
        const std::vector<SilhouetteMeshFace>& faces = table.getSharedFaces();
        const size_t count = someFaces != nullptr ? someFaces->size() : faces.size();
        std::vector<MathVector3d> polygon, clipped;
        std::vector<int> neighbours, clippedNeighbours;
        std::vector<double> distances;
        std::vector<MathVector3f> vertices;
        for (size_t k = 0; k < count; k++)
        {
            const size_t f = someFaces != nullptr ? (*someFaces)[k] : k;
            const SilhouetteMeshFace& face = faces[f];
            if (face.isExcluded())
            {
                continue;
            }
            polygon.clear();
            neighbours.clear();
            for (size_t i = 0; i < face.getVertexCount(); i++)
            {
                polygon.push_back(convert<MathVector3d>(face.getVertex(i)));
                neighbours.push_back(face.getNeighbours(i));   // of the edge from the vertex i to i + 1
            }
            bool cut = false, left = false;
            for (const ClipPlane& c : planes)
            {
                distances.clear();
                bool inFront = false, behind = false;
                for (const MathVector3d& v : polygon)
                {
                    double d = c.normal.dot(v) - c.offset;
                    if (std::fabs(d) <= tolerance)
                    {
                        d = 0.0;
                    }
                    distances.push_back(d);
                    inFront = inFront || d > 0.0;
                    behind = behind || d < 0.0;
                }
                if (!inFront)
                {
                    left = true;   // on the plane or behind it: blocks no line between the polygons
                    break;
                }
                if (!behind)
                {
                    continue;
                }
                /* Sutherland-Hodgman. Each vertex kept carries the neighbour of the edge that starts at it: an edge of
                the face keeps its neighbour, an edge along the plane has none.*/
                clipped.clear();
                clippedNeighbours.clear();
                const size_t n = polygon.size();
                for (size_t i = 0; i < n; i++)
                {
                    const size_t j = (i + 1) % n;
                    if (distances[i] >= 0.0)
                    {
                        clipped.push_back(polygon[i]);
                        clippedNeighbours.push_back(distances[i] == 0.0 && distances[j] < 0.0 ? -1 : neighbours[i]);
                    }
                    if ((distances[i] > 0.0 && distances[j] < 0.0) || (distances[i] < 0.0 && distances[j] > 0.0))
                    {
                        // the cut point from the two ends in one order, so that both faces of the edge find the same
                        MathVector3d a = polygon[i], b = polygon[j];
                        if (b.x < a.x || (b.x == a.x && (b.y < a.y || (b.y == a.y && b.z < a.z))))
                        {
                            std::swap(a, b);
                        }
                        const double da = c.normal.dot(a) - c.offset, db = c.normal.dot(b) - c.offset;
                        clipped.push_back(a + (b - a) * (da / (da - db)));
                        clippedNeighbours.push_back(distances[i] > 0.0 ? -1 : neighbours[i]);
                    }
                }
                polygon.swap(clipped);
                neighbours.swap(clippedNeighbours);
                cut = true;
            }
            if (left || polygon.size() < 3)
            {
                table.skip(f);
                continue;
            }
            if (cut)
            {
                const size_t before = table.size();
                vertices.clear();
                for (const MathVector3d& v : polygon)
                {
                    vertices.push_back(convert<MathVector3f>(v));
                }
                table.replace(f, vertices, neighbours);
                if (someFaces != nullptr)
                {
                    for (size_t extra = before; extra < table.size(); extra++)
                    {
                        someFaces->push_back(uint32_t(extra)); // a seed of the extraction too
                    }
                }
            }
        }
    }

    template<class P, class S>
    int VisibilityExactQuery_<P, S>::collectAllOccluders(PluckerPolytope<P> * aPolytope, PluckerPolyhedron<P> * polyhedron, std::vector<Silhouette*> & occluders, std::vector<P> & polytopeLines)
    {
        RepresentativeLine<P> myRepresentative;
        {
             HelperScopedTimer timer(getStatistic(), STABBING_LINE_EXTRACTION);

             myRepresentative = MathGeometry::representativeLine<P, S>(aPolytope, polyhedron, mTolerance, mConfiguration.optimisedRepresentativeLine, &mStatistic);
        }

        P myRepresentativeLine = myRepresentative.line;

        myRepresentativeLine = mNormalization.normalizePoint(myRepresentativeLine);

        // the polytope keeps the line it was given (see PluckerPolytope::getRepresentativeLine)
        polytopeLines.push_back(myRepresentativeLine);

        /* Which occluders a cell still has to be cut by is not to be read from a line lying outside of it: the cell
        is left alone, and the search comes back to it with a smaller one. */
        if (mConfiguration.optimisedRepresentativeLine && !myRepresentative.insideCell && !myRepresentative.boundary)
        {
            return -1;
        }

        const GeometryConvexPolygon& polygon0 = *getQueryPolygon(0);
        const GeometryConvexPolygon& polygon1 = *getQueryPolygon(1);
        const MathPlane3d& aPlane0 = polygon0.getPlane();
        const MathPlane3d& aPlane1 = polygon1.getPlane();

        std::pair<MathVector3d, MathVector3d> centerLine = MathGeometry::getBackTo3D(myRepresentativeLine, aPlane0, aPlane1);

        bool isInsidePolygons = MathGeometry::isPointInsidePolygon(polygon0, centerLine.first, MathArithmetic<double>::Tolerance())
            && MathGeometry::isPointInsidePolygon(polygon1, centerLine.second, MathArithmetic<double>::Tolerance());
    
        if (!isInsidePolygons)
        {          
            return -1;
        }

        std::set<SilhouetteMeshFace*> intersectedFaces;
        const bool hit = findSceneIntersection(centerLine.first, centerLine.second, intersectedFaces);

        /* The thin line went through and saw nothing: what it crossed is not nothing. Cast
        beside it the beam capsule that holds every line of this cell — the wall a grazing
        aperture hides is a face the beam reaches — and take what it finds for the cell's
        occluders. The verdict of the thin line stands, and nought is what comes back: the
        cell is visible, and the gathered silhouettes are what the subdivision still has to
        peel the shadow off. */
        if (!hit && !mConfiguration.detectApertureOnly)
        {
            MathVector3d beamStart;
            MathVector3d beamEnd;
            double radiusStart = 0.0;
            double radiusEnd = 0.0;

            if (computeOccluderSearchBeam(aPolytope, polyhedron, myRepresentativeLine, beamStart, beamEnd, radiusStart, radiusEnd))
            {
                getStatistic()->inc(FAT_RAY_CAST_COUNT);

                const size_t facesBefore = intersectedFaces.size();
                if (findSceneIntersection(beamStart, beamEnd, intersectedFaces, radiusStart, radiusEnd))
                {
                    getStatistic()->add(FAT_RAY_FACE_COUNT, intersectedFaces.size() - facesBefore);
                }
            }
            else
            {
                /* Nothing to bound the cell with, nothing to answer the cell from: it is left
                undecided, as the pass always did when its line could not be trusted. */
                return -1;
            }
        }

        for (auto myFace : intersectedFaces)
        {
            Silhouette* s = mSilhouetteProcessor->findSilhouette(myFace);
            //   V_ASSERT(s);
            if (s)
                occluders.push_back(s);
        }
        return hit ? 1 : 0;
    }

    template<class P, class S>
    bool VisibilityExactQuery_<P, S>::computeOccluderSearchBeam(PluckerPolytope<P> * aPolytope, PluckerPolyhedron<P> * polyhedron, const P & representativeLine, MathVector3d & beamStart, MathVector3d & beamEnd, double & radiusStart, double & radiusEnd)
    {
        {
            HelperScopedTimer timer(getStatistic(), STABBING_LINE_EXTRACTION);

            if (aPolytope->getExtremalStabbingLinesCount() == 0)
            {
                aPolytope->computeExtremalStabbingLines(polyhedron, mTolerance);
            }
        }

        if (aPolytope->getExtremalStabbingLinesCount() == 0)
        {
            return false;
        }

        const GeometryConvexPolygon& polygon0 = *getQueryPolygon(0);
        const GeometryConvexPolygon& polygon1 = *getQueryPolygon(1);
        const MathPlane3d& aPlane0 = polygon0.getPlane();
        const MathPlane3d& aPlane1 = polygon1.getPlane();

        /* The safety disk of a polygon: a line of the cell pierces its polygon, so a
        piercing point fallen well outside stands no chance of being an extreme of the cell
        at all — the back to three dimensions of a stabbing line run near-parallel to the
        plane lands anywhere, and a point like that must bound nothing. */
        auto safetyDisk = [](const GeometryConvexPolygon& polygon)
        {
            const MathVector3d center = MathGeometry::getGravityCenter(polygon);
            double radius = 0.0;
            for (size_t vertex = 0; vertex < polygon.getVertexCount(); vertex++)
            {
                MathVector3d toVertex = convert<MathVector3d>(polygon.getVertex(vertex)) - center;
                const double distance = toVertex.getNorm();
                if (distance > radius)
                {
                    radius = distance;
                }
            }
            return std::make_pair(center, radius * 1.25 + MathArithmetic<double>::Tolerance());
        };

        const std::pair<MathVector3d, double> disk0 = safetyDisk(polygon0);
        const std::pair<MathVector3d, double> disk1 = safetyDisk(polygon1);

        auto piercesWithin = [](const MathVector3d& point, const std::pair<MathVector3d, double>& disk)
        {
            if (!std::isfinite(point.x) || !std::isfinite(point.y) || !std::isfinite(point.z))
            {
                return false;
            }
            MathVector3d toPoint = point - disk.first;
            return toPoint.getSquaredNorm() <= disk.second * disk.second;
        };

        std::vector<MathVector3d> ends0;
        std::vector<MathVector3d> ends1;

        for (size_t i = 0; i < aPolytope->getExtremalStabbingLinesCount(); i++)
        {
            const std::pair<MathVector3d, MathVector3d> line = MathGeometry::getBackTo3D(aPolytope->getExtremalStabbingLine(i), aPlane0, aPlane1);

            if (piercesWithin(line.first, disk0) && piercesWithin(line.second, disk1))
            {
                ends0.push_back(line.first);
                ends1.push_back(line.second);
            }
            else
            {
                V_TRACE("extremal stabbing line pierces outside its polygon: left out of the beam");
            }
        }

        if (ends0.empty())
        {
            return false;
        }

        auto enclose = [](const std::vector<MathVector3d>& points, MathVector3d& center, double& radius)
        {
            center = MathVector3d();
            for (size_t i = 0; i < points.size(); i++)
            {
                center += points[i];
            }
            center *= 1.0 / (double)points.size();

            radius = 0.0;
            for (size_t i = 0; i < points.size(); i++)
            {
                MathVector3d toPoint = points[i] - center;
                const double distance = toPoint.getNorm();
                if (distance > radius)
                {
                    radius = distance;
                }
            }
        };

        /* The mean and the greatest distance per end: a smallest enclosing circle would
        tighten both ends further, and is the refinement left standing for later. */
        enclose(ends0, beamStart, radiusStart);
        enclose(ends1, beamEnd, radiusEnd);

        /* The representative line is a line of the cell: its piercing points, which the
        caller held inside the polygons, bound as much as any stabbing line does. */
        const std::pair<MathVector3d, MathVector3d> centerLine = MathGeometry::getBackTo3D(representativeLine, aPlane0, aPlane1);
        MathVector3d toStart = centerLine.first - beamStart;
        radiusStart = std::max(radiusStart, toStart.getNorm());
        MathVector3d toEnd = centerLine.second - beamEnd;
        radiusEnd = std::max(radiusEnd, toEnd.getNorm());

        /* The guard the beam keeps on itself: the disk of an end must hold the piercing
        points of every real line of the cell, not only of the stabbing lines believed to
        bound them. The cell's vertices that are real lines are such lines, and they are at
        hand: the radius that fails to hold one grows to hold it, and says so. */
        for (size_t vertexIndex : aPolytope->getVertices())
        {
            if (polyhedron->getQuadricRelativePosition(vertexIndex) != ON_BOUNDARY)
            {
                continue;
            }

            const std::pair<MathVector3d, MathVector3d> line = MathGeometry::getBackTo3D(polyhedron->get(vertexIndex), aPlane0, aPlane1);

            if (piercesWithin(line.first, disk0) && (line.first - beamStart).getNorm() > radiusStart)
            {
                V_TRACE("beam grown at its start for a cell vertex the stabbing lines left outside");
                radiusStart = (line.first - beamStart).getNorm();
            }
            if (piercesWithin(line.second, disk1) && (line.second - beamEnd).getNorm() > radiusEnd)
            {
                V_TRACE("beam grown at its end for a cell vertex the stabbing lines left outside");
                radiusEnd = (line.second - beamEnd).getNorm();
            }
        }

        /* A breath of room over the exact enclosing: the beam is cast in floats, and the
        face it must not miss is often the one it grazes. */
        radiusStart = radiusStart * 1.0001 + MathArithmetic<double>::Tolerance();
        radiusEnd = radiusEnd * 1.0001 + MathArithmetic<double>::Tolerance();

        return true;
    }

    template<class P, class S>
    int VisibilityExactQuery_<P, S>::validateLeafPolytope(PluckerPolytope<P> * aPolytope, PluckerPolyhedron<P> * polyhedron)
    {
        RepresentativeLine<P> myRepresentative;
        {
            HelperScopedTimer timer(getStatistic(), STABBING_LINE_EXTRACTION);

            myRepresentative = MathGeometry::representativeLine<P, S>(aPolytope, polyhedron, mTolerance, mConfiguration.optimisedRepresentativeLine, &mStatistic);
        }

        P myRepresentativeLine = myRepresentative.line;

        myRepresentativeLine = mNormalization.normalizePoint(myRepresentativeLine);

        /* A leaf is certified visible from a line that is a real line of the cell: one outside of it says nothing,
        and saying so here keeps the answer short of a wrong one. */
        if (mConfiguration.optimisedRepresentativeLine && !myRepresentative.insideCell && !myRepresentative.boundary)
        {
            return findLeafWitness(aPolytope, polyhedron);
        }

        const GeometryConvexPolygon& polygon0 = *getQueryPolygon(0);
        const GeometryConvexPolygon& polygon1 = *getQueryPolygon(1);
        const MathPlane3d& aPlane0 = polygon0.getPlane();
        const MathPlane3d& aPlane1 = polygon1.getPlane();

        std::pair<MathVector3d, MathVector3d> centerLine = MathGeometry::getBackTo3D(myRepresentativeLine, aPlane0, aPlane1);

        bool isInsidePolygons = MathGeometry::isPointInsidePolygon(polygon0, centerLine.first, MathArithmetic<double>::Tolerance())
            && MathGeometry::isPointInsidePolygon(polygon1, centerLine.second, MathArithmetic<double>::Tolerance());

        if (!isInsidePolygons)
        {
            return findLeafWitness(aPolytope, polyhedron);
        }

        std::set<SilhouetteMeshFace*> intersectedFaces;
        bool hit = findSceneIntersection(centerLine.first, centerLine.second, intersectedFaces);

        /* A line this close to the boundary of the leaf may hit, in the floats of the cast, a face the leaf only touches
        (an exact arithmetic calls it inside, however close), and a constructed line may be of another family of lines than
        most of the leaf: another line of the leaf may prove it visible. */
        if (hit && myRepresentative.insideCell && (myRepresentative.margin < MathGeometry::cGrazingMargin || myRepresentative.constructed)
            && findLeafWitness(aPolytope, polyhedron) == 1)
        {
            return 1;
        }

        return hit ? 0 : 1;
    }

    template<class P, class S>
    int VisibilityExactQuery_<P, S>::findLeafWitness(PluckerPolytope<P> * aPolytope, PluckerPolyhedron<P> * polyhedron)
    {
        if constexpr (MathPluckerCellTraits<P>::cAllLinesReal)
        {
            return -1;
        }
        else
        {
            mStatistic.inc(LEAF_WITNESS_ASKED_COUNT);

            std::vector<typename PluckerPolytope<P>::CellFacet> facets;
            bool flat = false;
            std::vector<MathPlucker6d> stabbing;
            {
                HelperScopedTimer timer(getStatistic(), STABBING_LINE_EXTRACTION);
                aPolytope->getCellFacets(polyhedron, mTolerance, facets, flat);
                if (flat)
                {
                    return -1; // no interior to take a line from
                }
                if (aPolytope->getExtremalStabbingLinesCount() == 0)
                {
                    aPolytope->computeExtremalStabbingLines(polyhedron, mTolerance);
                }
                for (size_t i = 0; i < aPolytope->getExtremalStabbingLinesCount(); i++)
                {
                    const MathPlucker6d line = convert<MathPlucker6d>(aPolytope->getExtremalStabbingLine(i));
                    const double norm = std::sqrt(line.scalarDot(line));
                    if (norm > 0.0)
                    {
                        stabbing.push_back(line * (1.0 / norm));
                    }
                }
            }
            if (stabbing.empty())
            {
                return -1;
            }

            /* The candidates, each brought back to the quadric: the sum of the extremal stabbing lines, then that sum
            pulled towards each of them, then the sums of two of them. They lie on the boundary of the cell, and a sum of
            lines not on the same facets is inside it before the projection; the projection may push it out of a thin
            cell, which the facets then tell. */
            MathPlucker6d center = MathPlucker6d::Zero();
            for (const MathPlucker6d& line : stabbing)
            {
                center += line;
            }
            std::vector<MathPlucker6d> candidates = { center };
            for (size_t i = 0; i < stabbing.size(); i++)
            {
                candidates.push_back(center + stabbing[i] * double(stabbing.size()));
            }
            for (size_t i = 0; i < stabbing.size(); i++)
            {
                for (size_t j = i + 1; j < stabbing.size(); j++)
                {
                    candidates.push_back(stabbing[i] + stabbing[j]);
                }
            }

            const GeometryConvexPolygon& polygon0 = *getQueryPolygon(0);
            const GeometryConvexPolygon& polygon1 = *getQueryPolygon(1);
            const double margin = 1e-9;
            for (const MathPlucker6d& candidate : candidates)
            {
                const MathPlucker6d projected = MathGeometry::getProjectionOnQuadric<MathPlucker6d, double>(candidate);
                const double norm = std::sqrt(projected.scalarDot(projected));
                if (!(norm > 0.0))
                {
                    continue;
                }
                // the cell holds its lines with one orientation, unknown here: both are tried
                for (double orientation : { 1.0, -1.0 })
                {
                    const MathPlucker6d line = projected * (orientation / norm);
                    bool inside = true;
                    for (const auto& facet : facets)
                    {
                        const double value = line.getDirection().dot(facet.location) + line.getLocation().dot(facet.direction);
                        if (!(facet.sign * value < -margin))
                        {
                            inside = false;
                            break;
                        }
                    }
                    if (!inside)
                    {
                        continue;
                    }
                    const std::pair<MathVector3d, MathVector3d> segment = MathGeometry::getBackTo3D(line, polygon0.getPlane(), polygon1.getPlane());
                    if (!MathGeometry::isPointInsidePolygon(polygon0, segment.first, MathArithmetic<double>::Tolerance())
                        || !MathGeometry::isPointInsidePolygon(polygon1, segment.second, MathArithmetic<double>::Tolerance()))
                    {
                        continue;
                    }
                    std::set<SilhouetteMeshFace*> intersectedFaces;
                    if (findSceneIntersection(segment.first, segment.second, intersectedFaces))
                    {
                        return 0;
                    }
                    mStatistic.inc(LEAF_WITNESS_VISIBLE_COUNT);
                    return 1;
                }
            }
            return -1;
        }
    }


}
