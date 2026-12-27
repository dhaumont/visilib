/*
Visilib, an open source library for exact visibility computation.
Copyright(C) 2021 by Denis Haumont

This file is part of Visilib.

Visilib is free software : you can redistribute it and / or modify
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

#include <sys/types.h>
#include <string>
#include <vector>
#include "geometry_mesh_description.h"
#include "geometry_occluder_set.h"
#include "helper_timeout.h"
#include "helper_visual_debugger.h"
#include "math_plucker_normalization_type.h"
#include "visibility_light_type.h"


namespace visilib
{
    /** @brief Configuration of a visibility query.*/

    class VisibilityOccluderOrdering;
    class ShadowDiscontinuityMonitor;
    class VisibilitySplitTree;
    class VisibilityQueryResult;

    struct VisibilityExactQueryConfiguration
    {
        /** @brief Arithmetic model presision  */
        enum PrecisionType
        {
            FLOAT,       /**< @brief Single floating point aritmetic*/
            DOUBLE       /**< @brief Double floating point aritmetic*/
    #ifdef ENABLE_LEDA
            , LEDA_REAL      /**< @brief Exact arithmetic (based on LEDA)*/
#endif
#ifdef ENABLE_GMP
            , GMP_FLOAT     /**< @brief Extended precision arithmetic (based on GMP) */
            , GMP_RATIONAL  /**< @brief Rational arithmetic (based on GMP) */
#endif
#ifdef ENABLE_MPFR
            , MPFR
#endif
#if defined(ENABLE_GMP)
            , LAZY_RATIONAL /**< @brief The values of GMP_RATIONAL, decided by double (and, when built with MPFI, multiprecision) intervals before the exact rationals (see MathLazyRational) */
            , LAZY_GMP_FLOAT /**< @brief The values of GMP_FLOAT, decided by double (and, when built with MPFI, multiprecision) intervals before the GMP floats (see MathLazy) */
#endif
#ifdef ENABLE_MPFR
            , LAZY_MPFR     /**< @brief The values of MPFR, decided by double (and, when built with MPFI, multiprecision) intervals before the MPFR floats (see MathLazy) */
#endif
            , PRECISION_COUNT
        };

        /** @brief The name of an arithmetic, the one of its enumerator: the case files and the trace store it.*/
        static const char* getPrecisionName(PrecisionType aPrecision)
        {
            switch (aPrecision)
            {
            case FLOAT: return "FLOAT";
            case DOUBLE: return "DOUBLE";
#ifdef ENABLE_LEDA
            case LEDA_REAL: return "LEDA_REAL";
#endif
#ifdef ENABLE_GMP
            case GMP_FLOAT: return "GMP_FLOAT";
            case GMP_RATIONAL: return "GMP_RATIONAL";
#endif
#ifdef ENABLE_MPFR
            case MPFR: return "MPFR";
#endif
#if defined(ENABLE_GMP)
            case LAZY_RATIONAL: return "LAZY_RATIONAL";
            case LAZY_GMP_FLOAT: return "LAZY_GMP_FLOAT";
#endif
#ifdef ENABLE_MPFR
            case LAZY_MPFR: return "LAZY_MPFR";
#endif
            default: return "UNKNOWN";
            }
        }

        /** @brief The arithmetic of a name (see getPrecisionName); false, and aPrecision untouched, when there is none.*/
        static bool findPrecision(const std::string& aName, PrecisionType& aPrecision)
        {
            for (int i = 0; i < PRECISION_COUNT; i++)
            {
                if (aName == getPrecisionName(PrecisionType(i)))
                {
                    aPrecision = PrecisionType(i);
                    return true;
                }
            }
            return false;
        }

        /** @brief Whether the solver was compiled for an arithmetic: every one of PrecisionType, but those left out by a
        VISILIB_NO_... definition (the CMake variable VISILIB_ARITHMETICS). They keep their place in the enum; a
        query asking for one fails.*/
        static bool isAvailable(PrecisionType aPrecision)
        {
            switch (aPrecision)
            {
#ifndef VISILIB_NO_FLOAT
            case FLOAT:
#endif
#ifndef VISILIB_NO_DOUBLE
            case DOUBLE:
#endif
#if defined(ENABLE_LEDA) && !defined(VISILIB_NO_LEDA_REAL)
            case LEDA_REAL:
#endif
#if defined(ENABLE_GMP) && !defined(VISILIB_NO_GMP_FLOAT)
            case GMP_FLOAT:
#endif
#if defined(ENABLE_GMP) && !defined(VISILIB_NO_GMP_RATIONAL)
            case GMP_RATIONAL:
#endif
#if defined(ENABLE_MPFR) && !defined(VISILIB_NO_MPFR)
            case MPFR:
#endif
#if defined(ENABLE_GMP) && !defined(VISILIB_NO_LAZY_RATIONAL)
            case LAZY_RATIONAL:
#endif
#if defined(ENABLE_GMP) && !defined(VISILIB_NO_LAZY_GMP_FLOAT)
            case LAZY_GMP_FLOAT:
#endif
#if defined(ENABLE_MPFR) && !defined(VISILIB_NO_LAZY_MPFR)
            case LAZY_MPFR:
#endif
                return true;
            default:
                return false;
            }
        }

        /** @brief The order in which the sequential solver subtracts the occluders and their faces (see VisibilityOccluderOrdering)*/
        enum OccluderOrderingType
        {
            GEOMETRY_ID_ORDERING,     /**< @brief The occluders by geometry id, the faces as the silhouettes give them (the order of before)*/
            LIGHT_DISTANCE_ORDERING,  /**< @brief The closest to the plane of the light first*/
            BEAM_AXIS_ORDERING,       /**< @brief The closest to the axis of the beam (the light center to the receiver center) first*/
            APPARENT_SIZE_ORDERING,   /**< @brief The largest seen from the axis of the beam first*/
            RANDOM_ORDERING,          /**< @brief A shuffle, reproducible from orderingSeed*/
            RAY_SAMPLING_ORDERING,    /**< @brief The occluders hit by the most sample rays still free first, the count kept up to date as the sequential solver goes (see VisibilityRaySamplingOrdering)*/
            OCCLUDER_ORDERING_COUNT
        };


        enum SolverType
        {
            EXACT_APERTURE_FINDER,
            EXACT_SEQUENTIAL_SOLVER,
            MONTE_CARLO,
            SOLVER_COUNT
        };

        VisibilityExactQueryConfiguration()
        {
            silhouetteOptimization = true;
            normalization = NO_NORMALIZATION;
            optimisedRepresentativeLine = true;
            precision = DOUBLE;
            detectApertureOnly = false;
            useEmbree = false;
            tolerance = -1.0;
            edgeChainTolerance = -1.0;
            solverType = EXACT_APERTURE_FINDER;
            minimumNormalizedApertureSize = 0.00175;
            confidenceValue = 0.99;
            displaySplitOccurence = 10000;
            directionalLight = false;
            lightType = VisibilityLightType::AREA;
            maximumRecursionDepth = 2000;
            computeShadowDiscontinuities = false;
            enlargedReceiver = false;
            clipOccludersToSources = false;
            computeVisibilityMeasure = false;
            visibilityMeasureSamples = 256;
            integerPredicates = false;
            simulationOfSimplicity = true;
            occluderOrdering = GEOMETRY_ID_ORDERING;
            orderingSeed = 0;
            orderingRayCount = 200;
            customOccluderOrdering = nullptr;
            largeOccluders = false;
            rejectUselessEdges = true;
            exactMinimumAperture = false;
            largeOccluderMinimumHidden = 2;
            largeOccluderMaximumCount = 64;
            shadowMonitor = nullptr;
            splitTree = nullptr;
            postProcessing = NO_POST_PROCESSING;
            trace = false;
            silent = false;
            monsterCaseSeconds = 0.0;
            monsterCaseDepth = 0;
        }

        /* A field added to the configuration is copied here, and written in the trace (HelperTraceLog::writeConfiguration). */
        VisibilityExactQueryConfiguration(const VisibilityExactQueryConfiguration& other)
        {
            silhouetteOptimization = other.silhouetteOptimization;
            normalization = other.normalization;
            optimisedRepresentativeLine = other.optimisedRepresentativeLine;
            precision = other.precision;
            detectApertureOnly = other.detectApertureOnly;
            useEmbree = other.useEmbree;
            tolerance = other.tolerance;
            edgeChainTolerance = other.edgeChainTolerance;
            solverType = other.solverType;
            minimumNormalizedApertureSize = other.minimumNormalizedApertureSize;
            confidenceValue = other.confidenceValue;
            displaySplitOccurence = other.displaySplitOccurence;
            directionalLight = other.directionalLight;
            lightType = other.lightType;
            maximumRecursionDepth = other.maximumRecursionDepth;
            computeShadowDiscontinuities = other.computeShadowDiscontinuities;
            enlargedReceiver = other.enlargedReceiver;
            clipOccludersToSources = other.clipOccludersToSources;
            computeVisibilityMeasure = other.computeVisibilityMeasure;
            visibilityMeasureSamples = other.visibilityMeasureSamples;
            integerPredicates = other.integerPredicates;
            simulationOfSimplicity = other.simulationOfSimplicity;
            occluderOrdering = other.occluderOrdering;
            orderingSeed = other.orderingSeed;
            orderingRayCount = other.orderingRayCount;
            customOccluderOrdering = other.customOccluderOrdering;
            largeOccluders = other.largeOccluders;
            rejectUselessEdges = other.rejectUselessEdges;
            exactMinimumAperture = other.exactMinimumAperture;
            largeOccluderMinimumHidden = other.largeOccluderMinimumHidden;
            largeOccluderMaximumCount = other.largeOccluderMaximumCount;
            shadowMonitor = other.shadowMonitor;
            splitTree = other.splitTree;
            postProcessing = other.postProcessing;
            trace = other.trace;
            traceFile = other.traceFile;
            silent = other.silent;
            monsterCaseFolder = other.monsterCaseFolder;
            monsterCaseSeconds = other.monsterCaseSeconds;
            monsterCaseDepth = other.monsterCaseDepth;
        }

        /** @brief The post-processings a query can be asked for (Phase 2, see VisibilityQueryResult): each one makes the
        query keep in its result what it reads. They need an exact solver without early stop (detectApertureOnly off):
        otherwise the result is not complete, and they are refused.*/
        enum PostProcessing
        {
            NO_POST_PROCESSING = 0,
            SHADOW_DISCONTINUITIES = 1 << 0,  /**< @brief The shadow discontinuities on the receiver (VisibilityQueryResult::computeShadowDiscontinuities): the visible cells, as the extraction reads them, and the edges of the hyperplanes*/
            FORM_FACTOR = 1 << 1,             /**< @brief The visibility measure (VisibilityQueryResult::computeFormFactor): the visible and undecided cells*/
            LIGHTING = 1 << 2,                /**< @brief The from-point lighting of the receiver (VisibilityQueryResult::getSplitTree): the history of the splits*/
            DISCONTINUITY_MESH = 1 << 3,      /**< @brief Reserved, not computed yet: the visible cells and the edges of the hyperplanes are kept*/
            AMBIENT_OCCLUSION = 1 << 4        /**< @brief Reserved, not computed yet: the visible and undecided cells are kept*/
        };

        /** @brief Whether aPostProcessing is asked for: by postProcessing, or by the deprecated fields that stand for it
        (computeShadowDiscontinuities, computeVisibilityMeasure, splitTree).*/
        bool isRequested(PostProcessing aPostProcessing) const
        {
            if ((postProcessing & aPostProcessing) != 0)
            {
                return true;
            }
            switch (aPostProcessing)
            {
            case SHADOW_DISCONTINUITIES: return computeShadowDiscontinuities;
            case FORM_FACTOR: return computeVisibilityMeasure;
            case LIGHTING: return splitTree != nullptr;
            default: return false;
            }
        }

        bool silhouetteOptimization;                  /**< @brief Use silhouette optimization*/
        NormalizationType normalization;              /**< @brief How the Plucker points are brought to a common scale: none, the unit hypersphere, or the chart of the source and the receiver (see MathPluckerNormalization)*/
        bool optimisedRepresentativeLine;
        PrecisionType precision;                      /**< @brief Arithmetic model precision t*/
        bool detectApertureOnly;                      /**< @brief Stop the query as soon as a visible line has been found (off by default; always off for computeShadowDiscontinuities)*/
        bool useEmbree;
        double tolerance;                                 /**< @brief The tolerance of the predicates (-1: the default of the arithmetic); ignored by the exact arithmetics (GMP_RATIONAL, LAZY_RATIONAL), whose tolerance is 0; the lazy floats (LAZY_GMP_FLOAT, LAZY_MPFR) keep that of their float*/
        /** @brief The chains of nearly collinear silhouette edges (see SilhouetteEdgeChains): the edges following each other
        through a shared vertex, all within delta = edgeChainTolerance * R of one line (R the largest norm of their
        vertices: the rounding of a float scales with it), share the hyperplane through the ends of the chain. -1: 8
        FLT_EPSILON in DOUBLE, the rounding of the float vertices, and no chain in the other precisions; 0: no chain. A
        chain gives up exactness for the input: its inner vertices may be up to delta off its line.*/
        double edgeChainTolerance;
        SolverType solverType;                            /**< @brief The solver of computeShadowDiscontinuities: the aperture finder or the sequential solver (Monte Carlo traces no arc: the aperture finder runs in its place). areVisible always runs the aperture finder, or Monte Carlo*/
        double minimumNormalizedApertureSize;
        double confidenceValue;
        int displaySplitOccurence;                        /**< @brief The split count periodicity for which the statistics are displayed*/
        bool directionalLight;                            /**< @brief Deprecated, see lightType: a directional light, when lightType is VisibilityLightType::AREA*/
        VisibilityLightType lightType;                            /**< @brief The light: an area light, a directional light or a point light (see VisibilityLightType)*/

        /** @brief The light of the query: lightType, or a directional light when the deprecated flag asks for one.*/
        VisibilityLightType getLightType() const
        {
            return lightType == VisibilityLightType::AREA && directionalLight ? VisibilityLightType::DIRECTIONAL : lightType;
        }
        int maximumRecursionDepth;                        /**< @brief Recursion depth beyond which the aperture finder reports an overflow and fails the query*/
        unsigned int postProcessing;                      /**< @brief The post-processings the result is kept for: a combination of PostProcessing (none by default)*/
        bool computeShadowDiscontinuities;                /**< @brief Deprecated, see postProcessing (SHADOW_DISCONTINUITIES). Trace the shadow discontinuities of the light (polygon 0) on the receiver (polygon 1): needs an exact solver with detectApertureOnly off (see computeShadowDiscontinuities)*/
        bool enlargedReceiver;                            /**< @brief Trace the shadows on an enlarged receiver: a polygon of the receiver plane holding every shadow of the occluders, in place of the receiver polygon (see computeShadowDiscontinuities, computeShadowReceiver)*/
        bool clipOccludersToSources;                      /**< @brief Keep of the occluders only their part between the planes of the two polygons: a face behind the plane of either polygon, or on it, is left out, and a face crossing it is clipped to it in the query (the occluder set is not written). The visibility of lines is decided, not that of segments: an occluder behind the receiver, or behind the light, would otherwise block lines no segment between them crosses. A point light's plane is the one through it parallel to the other polygon. The scene bake turns it on*/
        bool computeVisibilityMeasure;                    /**< @brief Deprecated, see postProcessing (FORM_FACTOR). Measure the share of the lines from the source to the receiver left visible, in percent: the measure of all of them less that of each cell found hidden (see VisibilityLineMeasure), given to the debugger as the query runs. Exact solvers without early stop only; a segment light has none*/
        size_t visibilityMeasureSamples;                  /**< @brief The points of the quadrature of the visibility measure (two polygons only)*/
        bool integerPredicates;                           /**< @brief Snap the occluders and the query polygons to an integer grid (MathIntegerGrid), so that the predicates between the input lines are exact: the geometry moves by at most half a step of the grid, about 2^-24 of the size of the scene*/
        bool simulationOfSimplicity;                      /**< @brief With an exact arithmetic (GMP_RATIONAL, LAZY_RATIONAL), decide the predicates of the CSG exactly and break their ties by Simulation of Simplicity (see MathSoS); off, the exact arithmetic still compares with the tolerance. Ignored by the other precisions (the lazy floats LAZY_GMP_FLOAT and LAZY_MPFR included: they are not exact) and by a directional light*/
        OccluderOrderingType occluderOrdering;            /**< @brief Both exact solvers: the order the occluders and their faces are subtracted in by the sequential solver, and the order the aperture finder tries their edges in (see VisibilityOccluderOrdering)*/
        unsigned int orderingSeed;                        /**< @brief The seed of RANDOM_ORDERING, and of the sample rays of RAY_SAMPLING_ORDERING*/
        size_t orderingRayCount;                          /**< @brief RAY_SAMPLING_ORDERING: the sample rays cast before the query (the lines through the two polygons, drawn as Monte Carlo draws them)*/
        const VisibilityOccluderOrdering* customOccluderOrdering; /**< @brief Both exact solvers: an ordering of the caller, which overrides occluderOrdering when set (the caller keeps it alive during the query)*/
        bool largeOccluders;                              /**< @brief EXACT_SEQUENTIAL_SOLVER only (the aperture finder ignores it): take first the occluder patches that hide the most silhouette edges, and leave the edges they hide out (see VisibilityLargeOccluderOrdering); combined with the ordering above*/
        bool rejectUselessEdges;                          /**< @brief Both exact solvers, area light: an edge does not split a cell none of whose lines meets it, which the lines from the source (or the receiver) through the edge prove by all lying beyond one facet of the cell (Charneau et al. 2007, Fig. 3). On by default; off only to measure what it saves*/
        bool exactMinimumAperture;                        /**< @brief Both exact solvers: a cell smaller than the minimum aperture (minimumNormalizedApertureSize, the square of the aperture over the size of the query polygons) is not searched any further (an optimization: a hole found by a ray of a larger cell still answers visible, and the sequential solver drops the cell as blocked): its diameter, or failing that twice its inradius, is below sqrt(minimumNormalizedApertureSize) times the diameter of the initial cell (see MathGeometry::cellDiameter). Off by default: the exact answer*/
        size_t largeOccluderMinimumHidden;                /**< @brief The fewest silhouette edges a patch must hide to be taken as a large occluder*/
        size_t largeOccluderMaximumCount;                 /**< @brief The most large occluders taken*/
        VisibilitySplitTree* splitTree;                   /**< @brief Deprecated, see postProcessing (LIGHTING) and VisibilityQueryResult::getSplitTree: a copy of the tree of the result is written there at the end. Both exact solvers, without early stop: the history of the splits of the query is written there, each leaf with its verdict, to light any point of the receiver afterwards (see VisibilitySplitTree); the caller keeps it alive during the query. Nothing is recorded when null (the default)*/
        ShadowDiscontinuityMonitor* shadowMonitor;        /**< @brief computeShadowDiscontinuities: a view of the discontinuities, whose traces another thread may read while the query runs (see ShadowDiscontinuityMonitor); the caller keeps it alive during the query*/
        bool trace;                                       /**< @brief Debug trace: every call to the library made with this configuration (areVisible, computeVisibility, computeShadowDiscontinuities, computeShadowReceiver, and the Phase 2 of its result) is logged to traceFile, with its parameters, a summary of the occluders and every field of the configuration (see HelperTraceLog). Off by default*/
        bool silent;                                      /**< @brief No console output from the queries made with this configuration: the periodic split counts of the solvers, the notes and warnings of the query, the statistics at its end. Off by default*/
        std::string traceFile;                            /**< @brief The trace: a JSON-lines file the records are appended to (empty: visilib_trace.jsonl in the working directory); the caller picks one per bake, or per run*/
        std::string monsterCaseFolder;                    /**< @brief Monster cases (debug): the folder a query writes its case to when it runs longer than monsterCaseSeconds or splits a cell deeper than monsterCaseDepth; the query then stops, incomplete (see HelperMonsterCase, VisibilityQueryResult::getMonsterCasePath). The case is a JSON (the two polygons as given, every field of the configuration) and an OBJ of the occluder faces in the shaft. Empty: off (the default)*/
        double monsterCaseSeconds;                        /**< @brief Monster cases: the time of a query, in seconds, past which its case is written; 0 or less: no limit (the default)*/
        size_t monsterCaseDepth;                          /**< @brief Monster cases: the number of splits behind a cell (PluckerPolytope::getSplitPlanes) past which the case is written; 0: no limit (the default)*/
    };



    /** @brief Result of a visibility computation */
    enum VisibilityResult
    {
        VISIBLE,  /**< @brief Mutually visible*/
        HIDDEN,   /**< @brief Mutually hidden*/
        UNKNOWN,  /**< @brief Visibility not determined yet*/
        FAILURE   /**< @brief Error occured during computation*/
    };

    /**< @brief Compute if two convex source primitives are mutually visible through the occluders contained in a scene

    The exact query always runs the aperture finder: configuration.solverType asks only for Monte Carlo, the sequential
    solver being kept for computeShadowDiscontinuities.
    @param scene: a scene containing the occluders
    @param vertices0: a pointer to the vertices of the first convex primitive source
    @param numVertices0: the number of vertices of the first convex primitive source
    @param vertices1: a pointer to the vertices of the second convex primitive source
    @param numVertices1: the number of vertices of the second convex primitive source
    @param configuration: configuration parameters of the query  (optional)
    @param debugger: container for debug information during computation (optional)
    @return: the mutual visibility of the two source primitives
    */

    VisibilityResult areVisible(GeometryOccluderSet* scene,
                                const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1,
                                const VisibilityExactQueryConfiguration& configuration = VisibilityExactQueryConfiguration(),
                                HelperVisualDebugger* debugger = nullptr);

    /**< @brief Phase 1 of an exact query: compute the visibility between two convex source primitives through the occluders
    of a scene, into result (see VisibilityQueryResult): the verdict, the light and the receiver it used, and what the
    post-processings asked for in configuration.postProcessing read (the visible and undecided cells, the split tree).
    Phase 2 then runs on the result, as many times as needed: VisibilityQueryResult::computeShadowDiscontinuities,
    computeFormFactor, getSplitTree for the lighting. The debugging information goes to the debugger of the result, and
    its timeout stops the query.
    @param scene: a scene containing the occluders
    @param vertices0: a pointer to the vertices of the first convex primitive source (the light)
    @param numVertices0: the number of vertices of the first convex primitive source
    @param vertices1: a pointer to the vertices of the second convex primitive source (the receiver)
    @param numVertices1: the number of vertices of the second convex primitive source
    @param configuration: configuration parameters of the query
    @param result: what the query computes, replaced
    @return: the mutual visibility of the two source primitives
    */
    VisibilityResult computeVisibility(GeometryOccluderSet* scene,
                                const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1,
                                const VisibilityExactQueryConfiguration& configuration,
                                VisibilityQueryResult& result);

    struct ShadowDiscontinuityArc;

    /**< @brief Compute the discontinuities of the shadow a light casts on a receiver plane through the occluders of a scene

    The light is the first convex primitive and the receiver the second one, a polygon: the discontinuities are the curves
    of its plane where the part of the light seen from a point changes in nature, the traces of the critical lines that
    touch the occluders. Each arc is a VE event (a vertex and an edge, traced as a segment) or an EEE event (three edges,
    traced as a conic arc), in the coordinates of the receiver frame (see ShadowDiscontinuityArc). The configuration is
    used as given, except that the solver runs without early stop, which the extraction needs: the aperture finder or the
    sequential solver, as configuration.solverType says (Monte Carlo traces no arc: the aperture finder runs in its
    place). With configuration.shadowMonitor, another thread can read the traces of the discontinuities found so far while the query runs. With
    configuration.enlargedReceiver, the shadows are traced on an enlarged receiver: the receiver polygon only
    gives the plane, and is replaced by a polygon of that plane holding every shadow the occluders cast on it (an
    unbounded shadow is followed ten sizes of the scene away).
    @param scene: a scene containing the occluders
    @param lightVertices: a pointer to the vertices of the light
    @param numLightVertices: the number of vertices of the light (1 for a point light, 2 for a linear light)
    @param receiverVertices: a pointer to the vertices of the receiver polygon
    @param numReceiverVertices: the number of vertices of the receiver polygon (at least 3)
    @param arcs: the discontinuity arcs, replaced by those of the query
    @param configuration: configuration parameters of the query  (optional)
    @param debugger: container for debug information during computation (optional)
    @return: the mutual visibility of the light and of the receiver
    */
    VisibilityResult computeShadowDiscontinuities(GeometryOccluderSet* scene,
                                const float* lightVertices, size_t numLightVertices, const float* receiverVertices, size_t numReceiverVertices,
                                std::vector<ShadowDiscontinuityArc>& arcs,
                                const VisibilityExactQueryConfiguration& configuration = VisibilityExactQueryConfiguration(),
                                HelperVisualDebugger* debugger = nullptr);

    /**< @brief The receiver polygon computeShadowDiscontinuities traces the shadows on: with configuration.enlargedReceiver,
    the polygon of the receiver plane enlarged to hold every shadow of the occluders (see ShadowReceiver), else the
    receiver as given. For a point light, the projection is made from the center of the light, as the query does.
    @param scene: a scene containing the occluders
    @param lightVertices: a pointer to the vertices of the light
    @param numLightVertices: the number of vertices of the light
    @param receiverVertices: a pointer to the vertices of the receiver polygon
    @param numReceiverVertices: the number of vertices of the receiver polygon
    @param receiver: the vertices of the receiver polygon (x, y, z each), replaced
    @param configuration: configuration parameters of the query
    @return: true when the receiver was enlarged; false when it is the given one (the option is off, the receiver is
    not a polygon, or the scene holds no occluder)
    */
    bool computeShadowReceiver(GeometryOccluderSet* scene,
                                const float* lightVertices, size_t numLightVertices, const float* receiverVertices, size_t numReceiverVertices,
                                std::vector<float>& receiver,
                                const VisibilityExactQueryConfiguration& configuration = VisibilityExactQueryConfiguration());

};

#ifndef VISILIB_COMPILED
#include "visilib.hpp"
#else
/* The solver is compiled once, in the visilib library (see the CMake option VISILIB_COMPILED_LIBRARY): only what the
callers read of a query is declared here, not the templates of the solver (visibility_exact_query.h). */
#include "visilib_core.h"
#include "visibility_query_result.h"
#include "visibility_event.h"
#include "shadow_discontinuity_monitor.h"
#include "geometry_convex_polygon.h"
#include "geometry_occluder_set.h"
#include "helper_trace_log.h"
#endif

/**@mainpage
# Visilib #

The visilib project aims to provide an efficient C++ library for exact visibility computation in 3D.

The main feature of the current version is exact occlusion query between two polygons, a polygonand a segment, or between two segments, and allows to answer the fundamental question "Are these two polygons mutually visible?".The principal application is from - region occlusion cullingand exact Potentially Visible Set computation(PVS).The visibility determination is exactand make no simplification, in opposition to conservative or aggressive visibility methods : visilib performs the complete penumbra fusion of the occluders, by the mean of CSG operations in Pl�cker space.All the technical details are described in the companion paper "A Low Dimensional Framework for Exact Polygon-to-Polygon Occlusion Queries", presented at EGSR 2005 (cf.download section)

###Features###

- Available exact visibility query :
-polygon to polygon
- segment to segment
- segment to polygon
- point to point
- point to segment
- point to polygon

- robust arithmetic computation via exact artithmetic via LEDA, MPFR and GMP libraries(multiple precision arithmetic combined with interval arithmetic computations)
- fast ray - triangle intersection based on Intel Embree library
- easy to use : header only library

- Visibility performed via CSG(Constructive Solid Geometry) operations in Plucker space :
-Optimal minimum polytope building algorithm in Plucker space
- Polytope splitting algorithm using only skeleton of polytopes(verticesand edges)
- Silhouette optimization algortihm reducing drastically the number of CSG operations
- Guided aperture samplingand early termination : rays are casted in the visibility apertures left by the previously processed occluders, leading to early termination in case of mutual visibility
- Occluder selection using previous queries
- Computational Geometry predicates in Plucker space

###Applications###
- Potentially Visible Set computation(PVS)
- Sound propagation(edge diffraction)
- Shadow and lighting computation
- Robotic

*/


