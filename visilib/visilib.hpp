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
#include "geometry_convex_polygon.h"
#include "geometry_occluder_set.h"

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

/* The query of the arithmetic and of the line family the configuration asks for. */
inline VisibilityExactQuery* createExactQuery(GeometryOccluderSet* scene, const VisibilityExactQueryConfiguration& configuration)
{
    VisibilityExactQuery* query = nullptr;

    if (configuration.directionalLight)
    {
        /* The directional light: the query holds rays of a family, all parallel to
        the direction the two source centers tell, and the initialization of the
        polytopes reads the screen of that family rather than the pairs of vertices
        of the general space. */
        switch (configuration.precision)
        {
#ifdef ENABLE_LEDA
        case VisibilityExactQueryConfiguration::LEDA_REAL:
            query = new VisibilityExactQuery_<MathPluckerParallel6<MathLedaReal>, MathLedaReal>(
                scene,
                configuration,
                getComputationTolerance<MathLedaReal>(configuration));
            break;
#endif
#ifdef ENABLE_GMP
        case VisibilityExactQueryConfiguration::GMP_FLOAT:
            configureArithmeticPrecision<MathGmpFloat>();
            query = new VisibilityExactQuery_<MathPluckerParallel6<MathGmpFloat>, MathGmpFloat>(
                scene,
                configuration,
                getComputationTolerance<MathGmpFloat>(configuration));
            break;
        case VisibilityExactQueryConfiguration::GMP_RATIONAL:
            query = new VisibilityExactQuery_<MathPluckerParallel6<MathGmpRational>, MathGmpRational>(
                scene,
                configuration,
                getComputationTolerance<MathGmpRational>(configuration));
            break;
#endif
#if defined(ENABLE_GMP) && defined(ENABLE_MPFI)
        case VisibilityExactQueryConfiguration::LAZY_RATIONAL:
            query = new VisibilityExactQuery_<MathPluckerParallel6<MathLazyRational>, MathLazyRational>(
                scene,
                configuration,
                getComputationTolerance<MathLazyRational>(configuration));
            break;
#endif
#ifdef ENABLE_MPFR
        case VisibilityExactQueryConfiguration::MPFR:
            configureArithmeticPrecision<MathMpfr>();
            query = new VisibilityExactQuery_<MathPluckerParallel6<MathMpfr>, MathMpfr>(
                scene,
                configuration,
                getComputationTolerance<MathMpfr>(configuration));
            break;
#endif
        case VisibilityExactQueryConfiguration::DOUBLE:
            query = new VisibilityExactQuery_<MathPluckerParallel6<double>, double>(
                scene,
                configuration,
                getComputationTolerance<double>(configuration));
            break;

        default:
            query = new VisibilityExactQuery_<MathPluckerParallel6<float>, float>(
                scene,
                configuration,
                getComputationTolerance<float>(configuration));
            break;
        }
    }
    else
    switch (configuration.precision)
    {
#ifdef ENABLE_LEDA
      case VisibilityExactQueryConfiguration::LEDA_REAL:
        query = new VisibilityExactQuery_<MathPlucker6<MathLedaReal>, MathLedaReal>(
            scene,
            configuration,
            getComputationTolerance<MathLedaReal>(configuration));
        break;
#endif
#ifdef ENABLE_GMP
    case VisibilityExactQueryConfiguration::GMP_FLOAT:
        configureArithmeticPrecision<MathGmpFloat>();
        query = new VisibilityExactQuery_<MathPlucker6<MathGmpFloat>, MathGmpFloat>(
            scene,
            configuration,
            getComputationTolerance<MathGmpFloat>(configuration));
        break;
    case VisibilityExactQueryConfiguration::GMP_RATIONAL:
        query = new VisibilityExactQuery_<MathPlucker6<MathGmpRational>,  MathGmpRational>(
             scene,
             configuration,
             getComputationTolerance<MathGmpRational>(configuration));
        break;
#endif
#if defined(ENABLE_GMP) && defined(ENABLE_MPFI)
    case VisibilityExactQueryConfiguration::LAZY_RATIONAL:
        query = new VisibilityExactQuery_<MathPlucker6<MathLazyRational>, MathLazyRational>(
             scene,
             configuration,
             getComputationTolerance<MathLazyRational>(configuration));
        break;
#endif
#ifdef ENABLE_MPFR
    case VisibilityExactQueryConfiguration::MPFR:
        configureArithmeticPrecision<MathMpfr>();
        query = new VisibilityExactQuery_<MathPlucker6<MathMpfr>, MathMpfr>(
            scene,
            configuration,
            getComputationTolerance<MathMpfr>(configuration));
        break;
#endif
    case VisibilityExactQueryConfiguration::DOUBLE:
        query = new VisibilityExactQuery_<MathPlucker6<double>, double>(
            scene,
            configuration,
            getComputationTolerance<double>(configuration));
        break;

    default:
        float tolerance = configuration.tolerance == -1 ? MathArithmetic<float>::Tolerance() : configuration.tolerance;
        query = new VisibilityExactQuery_<MathPlucker6<float>, float>(
            scene,
            configuration,
            getComputationTolerance<float>(configuration));
        break;
    }

    return query;
}

/* Run one query, and hand back its shadow discontinuities when someArcs is given. */
inline VisibilityResult runExactQuery(GeometryOccluderSet* scene, const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1,
    const VisibilityExactQueryConfiguration& configuration, HelperVisualDebugger* debugger, std::vector<ShadowDiscontinuityArc>* someArcs)
{
    if (vertices0 == 0 || vertices1 == 0)
    {
        std::cerr << "Error: invalid number of vertices" << std::endl;
        return FAILURE;
    }

    if (scene == nullptr || dynamic_cast<GeometryOccluderSet*>(scene) == nullptr)
    {
        std::cerr << "Error: invalid scene" << std::endl;
        return FAILURE;
    }
    if (vertices0 == nullptr || vertices1 == nullptr)
    {
        std::cerr << "Error: invalid vertex array" << std::endl;
        return FAILURE;
    }

    VisibilityExactQuery* query = createExactQuery(scene, configuration);

    query->attachVisualisationDebugger(debugger);

    VisibilityResult result = query->arePolygonsVisible(vertices0, numVertices0, vertices1, numVertices1);

    if (debugger)
    {
        query->getTimingStats(debugger->getTimings());
        query->getCounts(debugger->getCounters());
        query->getMeasures(debugger->getMeasures());

        if (debugger->getDisplayStatistics())
        {
            query->displayStatistic();

            std::cout << "RESULT ";
            switch(result)
            {
                case UNKNOWN: std::cout << "UNKNOWN " << std::endl; break;
                case FAILURE: std::cout << "FAILURE " << std::endl; break;
                case VISIBLE: std::cout << "VISIBLE " << std::endl; break;
                case HIDDEN: std::cout <<  "OCCLUDED" << std::endl; break;
            }
        }
    }
    if (someArcs != nullptr)
    {
        *someArcs = query->getShadowDiscontinuities();
    }
    delete query;

    return result;
}

inline VisibilityResult visilib::areVisible(GeometryOccluderSet* scene, const float* vertices0, size_t numVertices0, const float* vertices1, size_t numVertices1,
    const VisibilityExactQueryConfiguration& configuration, HelperVisualDebugger* debugger)
{
    return runExactQuery(scene, vertices0, numVertices0, vertices1, numVertices1, configuration, debugger, nullptr);
}

inline VisibilityResult visilib::computeShadowDiscontinuities(GeometryOccluderSet* scene, const float* lightVertices, size_t numLightVertices,
    const float* receiverVertices, size_t numReceiverVertices, std::vector<ShadowDiscontinuityArc>& arcs,
    const VisibilityExactQueryConfiguration& configuration, HelperVisualDebugger* debugger)
{
    /* Every visible cell holds a part of the discontinuities: the query must not stop at the first one, and only the
    aperture finder builds them. */
    VisibilityExactQueryConfiguration shadowConfiguration(configuration);
    shadowConfiguration.computeShadowDiscontinuities = true;
    shadowConfiguration.detectApertureOnly = false;
    shadowConfiguration.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;

    arcs.clear();
    if (configuration.infiniteReceiver)
    {
        std::vector<float> receiver;
        if (scene != nullptr && lightVertices != nullptr && receiverVertices != nullptr
            && ShadowReceiver::computeInfiniteReceiver(scene, lightVertices, numLightVertices, receiverVertices, numReceiverVertices, configuration.directionalLight, receiver))
        {
            return runExactQuery(scene, lightVertices, numLightVertices, &receiver[0], receiver.size() / 3, shadowConfiguration, debugger, &arcs);
        }
    }
    return runExactQuery(scene, lightVertices, numLightVertices, receiverVertices, numReceiverVertices, shadowConfiguration, debugger, &arcs);
}
