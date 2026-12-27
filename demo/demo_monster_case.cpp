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

#include <filesystem>
#include <fstream>
#include <memory>
#include <vector>

#include "demo_monster_case.h"
#include "helper_trace_log.h"
#include "external/json/json.hpp"

using namespace visilib;

namespace visilibDemo
{
    namespace
    {
        bool readJson(const std::string& aPath, nlohmann::json& aRoot)
        {
            std::ifstream input(aPath);
            if (!input.is_open())
                return false;
            aRoot = nlohmann::json::parse(input, nullptr, false);
            return !aRoot.is_discarded() && aRoot.is_object();
        }

        /* The enumerator of 0 .. aCount - 1 whose name (HelperTraceLog::getName) is aName. False when none is. */
        template <class E, class F>
        bool findByName(const std::string& aName, int aCount, F aGetName, E& aValue)
        {
            for (int i = 0; i < aCount; i++)
            {
                if (aName == aGetName(E(i)))
                {
                    aValue = E(i);
                    return true;
                }
            }
            return false;
        }

        template <class T>
        void readValue(const nlohmann::json& anObject, const char* aKey, T& aValue)
        {
            if (anObject.contains(aKey) && !anObject[aKey].is_null())
                aValue = anObject[aKey].get<T>();
        }

        bool readFloats(const nlohmann::json& aRoot, const char* aKey, std::vector<float>& someValues)
        {
            if (!aRoot.contains(aKey) || !aRoot[aKey].is_array())
                return false;
            someValues.clear();
            for (const nlohmann::json& value : aRoot[aKey])
            {
                if (!value.is_number())
                    return false;
                someValues.push_back(value.get<float>());
            }
            return true;
        }

        /* The configuration of the case, its fields as HelperTraceLog::writeConfiguration wrote them; false, anError
        saying why, when an enumeration is not known or the arithmetic is not built. The pointers (the split tree, the
        shadow monitor, a custom ordering) are of the process that wrote it: none. The trace is off. */
        bool readConfiguration(const nlohmann::json& c, VisibilityExactQueryConfiguration& aConfiguration, std::string& anError)
        {
            typedef VisibilityExactQueryConfiguration C;
            const std::string precision = c.value("precision", std::string());
            if (!findByName(precision, int(C::PRECISION_COUNT), [](C::PrecisionType p) { return std::string(C::getPrecisionName(p)); }, aConfiguration.precision))
            {
                anError = "the arithmetic '" + precision + "' is not built";
                return false;
            }
            if (!C::isAvailable(aConfiguration.precision))
            {
                anError = "the arithmetic '" + precision + "' is not built";
                return false;
            }
            const std::string normalization = c.value("normalization", std::string());
            const std::string solver = c.value("solverType", std::string());
            const std::string light = c.value("lightType", std::string());
            const std::string ordering = c.value("occluderOrdering", std::string());
            if (!findByName(normalization, 3, [](NormalizationType t) { return std::string(HelperTraceLog::getName(t)); }, aConfiguration.normalization)
                || !findByName(solver, int(C::SOLVER_COUNT), [](C::SolverType t) { return std::string(HelperTraceLog::getName(t)); }, aConfiguration.solverType)
                || !findByName(light, int(VisibilityLightType::COUNT), [](VisibilityLightType t) { return std::string(HelperTraceLog::getName(t)); }, aConfiguration.lightType)
                || !findByName(ordering, int(C::OCCLUDER_ORDERING_COUNT), [](C::OccluderOrderingType t) { return std::string(HelperTraceLog::getName(t)); }, aConfiguration.occluderOrdering))
            {
                anError = "an unknown setting (normalization '" + normalization + "', solver '" + solver + "', light '" + light + "', ordering '" + ordering + "')";
                return false;
            }
            readValue(c, "silhouetteOptimization", aConfiguration.silhouetteOptimization);
            readValue(c, "optimisedRepresentativeLine", aConfiguration.optimisedRepresentativeLine);
            readValue(c, "detectApertureOnly", aConfiguration.detectApertureOnly);
            readValue(c, "useEmbree", aConfiguration.useEmbree);
            readValue(c, "tolerance", aConfiguration.tolerance);
            readValue(c, "edgeChainTolerance", aConfiguration.edgeChainTolerance);
            readValue(c, "minimumNormalizedApertureSize", aConfiguration.minimumNormalizedApertureSize);
            readValue(c, "confidenceValue", aConfiguration.confidenceValue);
            readValue(c, "displaySplitOccurence", aConfiguration.displaySplitOccurence);
            readValue(c, "silent", aConfiguration.silent);
            readValue(c, "directionalLight", aConfiguration.directionalLight);
            readValue(c, "maximumRecursionDepth", aConfiguration.maximumRecursionDepth);
            readValue(c, "postProcessing", aConfiguration.postProcessing);
            readValue(c, "computeShadowDiscontinuities", aConfiguration.computeShadowDiscontinuities);
            readValue(c, "enlargedReceiver", aConfiguration.enlargedReceiver);
            readValue(c, "clipOccludersToSources", aConfiguration.clipOccludersToSources);
            readValue(c, "computeVisibilityMeasure", aConfiguration.computeVisibilityMeasure);
            readValue(c, "visibilityMeasureSamples", aConfiguration.visibilityMeasureSamples);
            readValue(c, "integerPredicates", aConfiguration.integerPredicates);
            readValue(c, "simulationOfSimplicity", aConfiguration.simulationOfSimplicity);
            readValue(c, "orderingSeed", aConfiguration.orderingSeed);
            readValue(c, "orderingRayCount", aConfiguration.orderingRayCount);
            readValue(c, "largeOccluders", aConfiguration.largeOccluders);
            readValue(c, "rejectUselessEdges", aConfiguration.rejectUselessEdges);
            readValue(c, "exactMinimumAperture", aConfiguration.exactMinimumAperture);
            readValue(c, "largeOccluderMinimumHidden", aConfiguration.largeOccluderMinimumHidden);
            readValue(c, "largeOccluderMaximumCount", aConfiguration.largeOccluderMaximumCount);
            aConfiguration.trace = false;
            aConfiguration.traceFile.clear();
            return true;
        }
    }

    bool DemoMonsterCase::isMonsterCase(const std::string& aPath)
    {
        nlohmann::json root;
        return readJson(aPath, root) && root.value("kind", std::string()) == "visilib_monster_case";
    }

    bool DemoMonsterCase::read(const std::string& aPath, DemoConfiguration& aConfiguration, std::string& anError)
    {
        nlohmann::json root;
        if (!readJson(aPath, root) || root.value("kind", std::string()) != "visilib_monster_case")
        {
            anError = "not a monster case";
            return false;
        }
        std::vector<float> polygon0, polygon1;
        if (!readFloats(root, "vertices0", polygon0) || !readFloats(root, "vertices1", polygon1) || polygon0.size() < 3 || polygon1.size() < 3
            || polygon0.size() % 3 != 0 || polygon1.size() % 3 != 0)
        {
            anError = "no polygons";
            return false;
        }
        const std::string occluders = root.value("occluders", std::string());
        const std::filesystem::path objPath = std::filesystem::absolute(std::filesystem::path(aPath).parent_path() / occluders);
        if (occluders.empty() || !std::filesystem::exists(objPath))
        {
            anError = "no occluder file " + objPath.string();
            return false;
        }
        if (!root.contains("configuration") || !root["configuration"].is_object())
        {
            anError = "no configuration";
            return false;
        }
        auto configuration = std::make_shared<VisibilityExactQueryConfiguration>();
        try
        {
            if (!readConfiguration(root["configuration"], *configuration, anError))
                return false;
        }
        catch (const nlohmann::json::exception& exception)
        {
            anError = std::string("a setting of the wrong type: ") + exception.what();
            return false;
        }

        /* The mode of the query of the case: the region mode asks the aperture finder for an early answer, with an area
        light; the other queries (the shadow mode, the scene bake) open in the shadow mode. Both modes replay a case. */
        const VisibilityExactQueryConfiguration& q = *configuration;
        typedef VisibilityExactQueryConfiguration C;
        const bool region = q.detectApertureOnly && q.solverType == C::EXACT_APERTURE_FINDER && q.lightType == VisibilityLightType::AREA;
        DemoConfiguration& c = aConfiguration;
        c.mode = region ? DemoConfiguration::REGION_VISIBILITY : DemoConfiguration::SHADOW_DISCONTINUITY;
        // the light and the shadow settings the query had (the receiver is not enlarged again: see makeQueryConfiguration)
        c.lightKind = q.lightType;
        c.pencilCoordinates = q.lightType == VisibilityLightType::POINT || c.pencilCoordinates;
        c.areaLightVertexCount = std::max<size_t>(2, polygon0.size() / 3);
        c.enlargedReceiver = false;
        c.shadowArcs = (q.postProcessing & C::SHADOW_DISCONTINUITIES) != 0 || q.computeShadowDiscontinuities;
        c.formFactor = (q.postProcessing & C::FORM_FACTOR) != 0 || q.computeVisibilityMeasure;
        c.polygon0 = polygon0;
        c.polygon1 = polygon1;
        c.vertexCount0 = polygon0.size() / 3;
        c.vertexCount1 = polygon1.size() / 3;
        c.occluderFile = objPath.string();
        c.occluders.clear();
        c.occluderScaling = 1.0f;
        c.occluderRotationX = c.occluderRotationY = c.occluderRotationZ = 0.0f;
        c.globalScaling = 1.0f;
        c.hasViewMatrix = false;
        // the settings put back on top of the configuration (applySettings), as the case had them
        c.precisionType = q.precision;
        c.silhouetteOptimisation = q.silhouetteOptimization;
        c.normalization = q.normalization;
        c.tolerance = q.tolerance;
        c.edgeChainTolerance = q.edgeChainTolerance;
        c.occluderOrdering = q.occluderOrdering;
        c.orderingRayCount = int(q.orderingRayCount);
        c.confidenceValue = q.confidenceValue;
#if EMBREE
        c.embree = q.useEmbree;
#endif
        // shown in the interface, not put back: the case keeps its own
        c.monteCarlo = q.solverType == VisibilityExactQueryConfiguration::MONTE_CARLO;
        c.solverType = c.monteCarlo ? VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER : q.solverType;
        c.largeOccluders = q.largeOccluders;
        c.replayConfiguration = configuration;
        return true;
    }

    void DemoMonsterCase::applySettings(const DemoConfiguration& aSettings, VisibilityExactQueryConfiguration& aConfiguration)
    {
        aConfiguration.precision = aSettings.precisionType;
        aConfiguration.silhouetteOptimization = aSettings.silhouetteOptimisation;
        aConfiguration.normalization = aSettings.normalization;
        aConfiguration.tolerance = aSettings.tolerance;
        aConfiguration.edgeChainTolerance = aSettings.edgeChainTolerance;
        aConfiguration.occluderOrdering = aSettings.occluderOrdering;
        aConfiguration.orderingRayCount = size_t(std::max(0, aSettings.orderingRayCount));
        aConfiguration.confidenceValue = aSettings.confidenceValue;
#if EMBREE
        aConfiguration.useEmbree = aSettings.embree;
#endif
        aConfiguration.silent = aSettings.silent;
        aConfiguration.monsterCaseFolder = aSettings.monsterCaseSeconds > 0.0 || aSettings.monsterCaseDepth > 0
            ? aSettings.getMonsterCaseFolder() : std::string();
        aConfiguration.monsterCaseSeconds = aSettings.monsterCaseSeconds;
        aConfiguration.monsterCaseDepth = size_t(std::max(0, aSettings.monsterCaseDepth));
    }
}
