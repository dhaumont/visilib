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


#include "visilib_core.h"
#include "visilib.h"
#include "visibility_exact_query.h"
#include "shadow_receiver.h"
#include "visibility_query_result.h"
#include "shadow_discontinuity_monitor.h"
#include "geometry_convex_polygon.h"
#include "geometry_occluder_set.h"
#include "helper_trace_log.h"

#ifdef ENABLE_GMP
#include <gmp.h>
#endif

using namespace visilib;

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

template<class S>
inline void configureArithmeticPrecision()
{
    S::set_default_precision(MathArithmetic<S>::bitsCount());
}

/* The query of the arithmetic the configuration asks for, its lines of the family Family: the general space
(MathPlucker6), the rays of a directional light (MathPluckerParallel6) or of a point light (MathPluckerPerspective6). */
template<template<class> class Family>
inline VisibilityExactQuery* createExactQueryOfFamily(GeometryOccluderSet* scene, const VisibilityExactQueryConfiguration& configuration, VisibilityQueryResult& result)
{
    switch (configuration.precision)
    {
#ifdef ENABLE_LEDA
    case VisibilityExactQueryConfiguration::LEDA_REAL:
        return new VisibilityExactQuery_<Family<MathLedaReal>, MathLedaReal>(scene, configuration, getComputationTolerance<MathLedaReal>(configuration), result);
#endif
#ifdef ENABLE_GMP
    case VisibilityExactQueryConfiguration::GMP_FLOAT:
        configureArithmeticPrecision<MathGmpFloat>();
        return new VisibilityExactQuery_<Family<MathGmpFloat>, MathGmpFloat>(scene, configuration, getComputationTolerance<MathGmpFloat>(configuration), result);
    case VisibilityExactQueryConfiguration::GMP_RATIONAL:
        return new VisibilityExactQuery_<Family<MathGmpRational>, MathGmpRational>(scene, configuration, getComputationTolerance<MathGmpRational>(configuration), result);
#endif
#if defined(ENABLE_GMP)
    case VisibilityExactQueryConfiguration::LAZY_RATIONAL:
        return new VisibilityExactQuery_<Family<MathLazyRational>, MathLazyRational>(scene, configuration, getComputationTolerance<MathLazyRational>(configuration), result);
    case VisibilityExactQueryConfiguration::LAZY_GMP_FLOAT:
        // the precision of the GMP floats the lazy values compute when the intervals do not decide
        configureArithmeticPrecision<MathGmpFloat>();
        return new VisibilityExactQuery_<Family<MathLazyGmpFloat>, MathLazyGmpFloat>(scene, configuration, getComputationTolerance<MathLazyGmpFloat>(configuration), result);
#endif
#ifdef ENABLE_MPFR
    case VisibilityExactQueryConfiguration::MPFR:
        configureArithmeticPrecision<MathMpfr>();
        return new VisibilityExactQuery_<Family<MathMpfr>, MathMpfr>(scene, configuration, getComputationTolerance<MathMpfr>(configuration), result);
    case VisibilityExactQueryConfiguration::LAZY_MPFR:
        configureArithmeticPrecision<MathMpfr>();
        return new VisibilityExactQuery_<Family<MathLazyMpfr>, MathLazyMpfr>(scene, configuration, getComputationTolerance<MathLazyMpfr>(configuration), result);
#endif
    case VisibilityExactQueryConfiguration::DOUBLE:
        return new VisibilityExactQuery_<Family<double>, double>(scene, configuration, getComputationTolerance<double>(configuration), result);
    default:
        return new VisibilityExactQuery_<Family<float>, float>(scene, configuration, getComputationTolerance<float>(configuration), result);
    }
}

/* The query of the arithmetic and of the light the configuration asks for:
- a directional light: rays all parallel, from the center of the light toward the origin, the light the receiver
  projected along them (see VisibilityExactQuery_::prepareDirectionalLight), the initial cell read on the screen of
  that family rather than on the pairs of vertices of the general space;
- a point light: the rays from the point (the light given as its point, see runExactQuery), the initial cell the
  shadow of the receiver on the screen of directions from it;
- an area light: every line through the two sources, the general space. */
inline VisibilityExactQuery* createExactQuery(GeometryOccluderSet* scene, const VisibilityExactQueryConfiguration& configuration, VisibilityQueryResult& result)
{
    switch (configuration.getLightType())
    {
    case VisibilityLightType::DIRECTIONAL:
        return createExactQueryOfFamily<MathPluckerParallel6>(scene, configuration, result);
    case VisibilityLightType::POINT:
        return createExactQueryOfFamily<MathPluckerPerspective6>(scene, configuration, result);
    default:
        return createExactQueryOfFamily<MathPlucker6>(scene, configuration, result);
    }
}

/* Run one query into result (its debugger and timeout included), and hand back its shadow discontinuities when someArcs
is given. */
inline VisibilityResult runExactQuery(GeometryOccluderSet* scene, const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1,
    const VisibilityExactQueryConfiguration& configuration, VisibilityQueryResult& result, std::vector<ShadowDiscontinuityArc>* someArcs)
{
    HelperVisualDebugger* debugger = result.getDebugger();
    if (vertices0 == 0 || vertices1 == 0)
    {
        if (!configuration.silent)
            std::cerr << "Error: invalid number of vertices" << std::endl;
        result.clear();
        result.setVisibility(FAILURE, false);
        return FAILURE;
    }

    if (scene == nullptr || dynamic_cast<GeometryOccluderSet*>(scene) == nullptr)
    {
        if (!configuration.silent)
            std::cerr << "Error: invalid scene" << std::endl;
        result.clear();
        result.setVisibility(FAILURE, false);
        return FAILURE;
    }
    if (vertices0 == nullptr || vertices1 == nullptr)
    {
        if (!configuration.silent)
            std::cerr << "Error: invalid vertex array" << std::endl;
        result.clear();
        result.setVisibility(FAILURE, false);
        return FAILURE;
    }

    /* A point light is its point: the single vertex of the light, or its center. The pencil of a point light draws the
    shadow of a polygon on the screen of its directions: a receiver of a point or a segment keeps the general path,
    with the point as its light. */
    VisibilityExactQueryConfiguration myConfiguration(configuration);
    float myLightPoint[3] = { 0.0f, 0.0f, 0.0f };
    if (configuration.getLightType() == VisibilityLightType::POINT)
    {
        for (size_t i = 0; i < numVertices0; i++)
        {
            for (int c = 0; c < 3; c++)
            {
                myLightPoint[c] += vertices0[3 * i + c] / float(numVertices0);
            }
        }
        if (numVertices0 == 1)
        {
            std::copy(vertices0, vertices0 + 3, myLightPoint);
        }
        vertices0 = myLightPoint;
        numVertices0 = 1;
        if (numVertices1 < 3)
        {
            myConfiguration.lightType = VisibilityLightType::AREA;
            myConfiguration.directionalLight = false;
        }
    }

    VisibilityExactQuery* query = createExactQuery(scene, myConfiguration, result);

    VisibilityResult visibility = query->arePolygonsVisible(vertices0, numVertices0, vertices1, numVertices1);

    if (someArcs != nullptr)
    {
        // Phase 2, for the callers of the former interface: the arcs from the visible cells of the result
        result.computeShadowDiscontinuities(*someArcs);
        for (const ShadowDiscontinuityArc& arc : *someArcs)
        {
            switch (arc.mContainment)
            {
            case ShadowDiscontinuityArc::UMBRA_BOUNDARY: query->getStatistic()->inc(SHADOW_UMBRA_BOUNDARY_COUNT); break;
            case ShadowDiscontinuityArc::INTERNAL: query->getStatistic()->inc(SHADOW_INTERNAL_COUNT); break;
            case ShadowDiscontinuityArc::INDETERMINATE: query->getStatistic()->inc(SHADOW_INDETERMINATE_COUNT); break;
            default: break;
            }
        }
        result.addToDebugger(*someArcs);
    }

    if (debugger)
    {
        query->getTimingStats(debugger->getTimings());
        query->getCounts(debugger->getCounters());
        query->getMeasures(debugger->getMeasures());

        if (debugger->getDisplayStatistics() && !configuration.silent)
        {
            query->displayStatistic();

            std::cout << "RESULT ";
            switch(visibility)
            {
                case UNKNOWN: std::cout << "UNKNOWN " << std::endl; break;
                case FAILURE: std::cout << "FAILURE " << std::endl; break;
                case VISIBLE: std::cout << "VISIBLE " << std::endl; break;
                case HIDDEN: std::cout <<  "OCCLUDED" << std::endl; break;
            }
        }
    }
    delete query;

    return visibility;
}

/* The time since aStart, in seconds: the time of a traced call. */
inline double getTraceSeconds(const std::chrono::steady_clock::time_point& aStart)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - aStart).count();
}

/* The enlarged receiver of computeShadowReceiver, not traced: computeShadowDiscontinuities reads it too. */
inline bool computeShadowReceiverUntraced(GeometryOccluderSet* scene, const float* lightVertices, size_t numLightVertices,
    const float* receiverVertices, size_t numReceiverVertices, std::vector<float>& receiver, const VisibilityExactQueryConfiguration& configuration);

inline VisibilityResult visilib::computeVisibility(GeometryOccluderSet* scene, const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1,
    const VisibilityExactQueryConfiguration& configuration, VisibilityQueryResult& result)
{
    // the Phase 2 of the result is traced with the query, and only then
    result.setTrace(std::string(), 0);
    if (!configuration.trace)
    {
        return runExactQuery(scene, vertices0, numVertices0, vertices1, numVertices1, configuration, result, nullptr);
    }
    const std::string path = HelperTraceLog::getPath(configuration);
    const uint64_t id = HelperTraceLog::writeCall(configuration, "computeVisibility", scene, vertices0, numVertices0, vertices1, numVertices1);
    const auto start = std::chrono::steady_clock::now();
    const VisibilityResult visibility = runExactQuery(scene, vertices0, numVertices0, vertices1, numVertices1, configuration, result, nullptr);
    HelperTraceLog::writeResult(path, id, "computeVisibility", &visibility, getTraceSeconds(start),
        std::string(",\"complete\":") + HelperTraceLog::writeBool(result.isComplete()));
    result.setTrace(path, id);
    return visibility;
}

inline VisibilityResult visilib::areVisible(GeometryOccluderSet* scene, const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1,
    const VisibilityExactQueryConfiguration& configuration, HelperVisualDebugger* debugger)
{
    // the from-region query is answered by the aperture finder (or sampled by Monte Carlo)
    VisibilityExactQueryConfiguration myConfiguration(configuration);
    if (myConfiguration.solverType == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER)
    {
        myConfiguration.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
    }
    myConfiguration.computeShadowDiscontinuities = false;
    myConfiguration.postProcessing &= ~unsigned(VisibilityExactQueryConfiguration::SHADOW_DISCONTINUITIES);
    myConfiguration.shadowMonitor = nullptr;
    VisibilityQueryResult result;
    result.attachDebugger(debugger);
    if (!configuration.trace)
    {
        return runExactQuery(scene, vertices0, numVertices0, vertices1, numVertices1, myConfiguration, result, nullptr);
    }
    const uint64_t id = HelperTraceLog::writeCall(configuration, "areVisible", scene, vertices0, numVertices0, vertices1, numVertices1);
    const auto start = std::chrono::steady_clock::now();
    const VisibilityResult visibility = runExactQuery(scene, vertices0, numVertices0, vertices1, numVertices1, myConfiguration, result, nullptr);
    HelperTraceLog::writeResult(HelperTraceLog::getPath(configuration), id, "areVisible", &visibility, getTraceSeconds(start));
    return visibility;
}

inline VisibilityResult visilib::computeShadowDiscontinuities(GeometryOccluderSet* scene, const float* lightVertices, size_t numLightVertices,
    const float* receiverVertices, size_t numReceiverVertices, std::vector<ShadowDiscontinuityArc>& arcs,
    const VisibilityExactQueryConfiguration& configuration, HelperVisualDebugger* debugger)
{
    /* Every visible cell holds a part of the discontinuities: the query must not stop at the first one, and only the exact
    solvers build the cells, the aperture finder or the sequential solver. */
    VisibilityExactQueryConfiguration shadowConfiguration(configuration);
    shadowConfiguration.computeShadowDiscontinuities = true;
    shadowConfiguration.detectApertureOnly = false;
    if (shadowConfiguration.solverType != VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER)
    {
        shadowConfiguration.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
    }

    arcs.clear();
    if (configuration.shadowMonitor != nullptr)
    {
        // the arcs of a previous query go, even if this one fails before it starts
        configuration.shadowMonitor->clear();
    }
    VisibilityQueryResult result;
    result.attachDebugger(debugger);
    const uint64_t id = configuration.trace
        ? HelperTraceLog::writeCall(configuration, "computeShadowDiscontinuities", scene, lightVertices, numLightVertices, receiverVertices, numReceiverVertices) : 0;
    const auto start = std::chrono::steady_clock::now();
    std::vector<float> receiver;
    const bool enlarged = computeShadowReceiverUntraced(scene, lightVertices, numLightVertices, receiverVertices, numReceiverVertices, receiver, configuration);
    const VisibilityResult visibility = enlarged
        ? runExactQuery(scene, lightVertices, numLightVertices, &receiver[0], receiver.size() / 3, shadowConfiguration, result, &arcs)
        : runExactQuery(scene, lightVertices, numLightVertices, receiverVertices, numReceiverVertices, shadowConfiguration, result, &arcs);
    if (configuration.trace)
    {
        HelperTraceLog::writeResult(HelperTraceLog::getPath(configuration), id, "computeShadowDiscontinuities", &visibility, getTraceSeconds(start),
            ",\"arcs\":" + std::to_string(arcs.size()) + ",\"enlarged\":" + HelperTraceLog::writeBool(enlarged)
            + ",\"receiver\":" + HelperTraceLog::writeFloats(receiver.data(), receiver.size()));
    }
    return visibility;
}

inline bool visilib::computeShadowReceiver(GeometryOccluderSet* scene, const float* lightVertices, size_t numLightVertices,
    const float* receiverVertices, size_t numReceiverVertices, std::vector<float>& receiver, const VisibilityExactQueryConfiguration& configuration)
{
    if (!configuration.trace)
    {
        return computeShadowReceiverUntraced(scene, lightVertices, numLightVertices, receiverVertices, numReceiverVertices, receiver, configuration);
    }
    const uint64_t id = HelperTraceLog::writeCall(configuration, "computeShadowReceiver", scene, lightVertices, numLightVertices, receiverVertices, numReceiverVertices);
    const auto start = std::chrono::steady_clock::now();
    const bool enlarged = computeShadowReceiverUntraced(scene, lightVertices, numLightVertices, receiverVertices, numReceiverVertices, receiver, configuration);
    HelperTraceLog::writeResult(HelperTraceLog::getPath(configuration), id, "computeShadowReceiver", nullptr, getTraceSeconds(start),
        std::string(",\"enlarged\":") + HelperTraceLog::writeBool(enlarged) + ",\"receiver\":" + HelperTraceLog::writeFloats(receiver.data(), receiver.size()));
    return enlarged;
}

inline bool computeShadowReceiverUntraced(GeometryOccluderSet* scene, const float* lightVertices, size_t numLightVertices,
    const float* receiverVertices, size_t numReceiverVertices, std::vector<float>& receiver, const VisibilityExactQueryConfiguration& configuration)
{
    receiver.clear();
    if (receiverVertices != nullptr)
    {
        receiver.assign(receiverVertices, receiverVertices + 3 * numReceiverVertices);
    }
    if (!configuration.enlargedReceiver || scene == nullptr || lightVertices == nullptr || receiverVertices == nullptr)
    {
        return false;
    }
    // a point light is its point (see runExactQuery): its center, for the rays through the occluders too
    float myLightPoint[3] = { 0.0f, 0.0f, 0.0f };
    if (configuration.getLightType() == VisibilityLightType::POINT && numLightVertices > 1)
    {
        for (size_t i = 0; i < numLightVertices; i++)
        {
            for (int c = 0; c < 3; c++)
            {
                myLightPoint[c] += lightVertices[3 * i + c] / float(numLightVertices);
            }
        }
        lightVertices = myLightPoint;
        numLightVertices = 1;
    }
    std::vector<float> enlarged;
    if (!ShadowReceiver::computeEnlargedReceiver(scene, lightVertices, numLightVertices, receiverVertices, numReceiverVertices, configuration.getLightType() == VisibilityLightType::DIRECTIONAL, enlarged,
                                                 configuration.clipOccludersToSources))
    {
        return false;
    }
    receiver.swap(enlarged);
    return true;
}
