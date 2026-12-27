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

/* The trace of the library calls (VisibilityExactQueryConfiguration::trace, HelperTraceLog): each traced call writes a
"call" record before it runs and a "result" record after, a Phase 2 on a traced result a "phase2" record, every line a
JSON object. The records carry the vertices given, to the bit, and every field of the configuration; a nested call
(the enlarged receiver of computeShadowDiscontinuities) is not logged twice; the lines of concurrent calls stay whole;
and nothing is written with the trace off. */

#define _USE_MATH_DEFINES
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

#include "../demo/demo_helper.h"
#include "../demo/external/json/json.hpp"
#include "test_definition.h"
#include "helper_triangle_mesh_container.h"
#include "visibility_query_result.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
    /* Every field of the configuration, as the trace names them. */
    const char* const cConfigurationFields[] = {
        "silhouetteOptimization", "normalization", "optimisedRepresentativeLine", "precision", "detectApertureOnly", "useEmbree",
        "tolerance", "edgeChainTolerance", "solverType", "minimumNormalizedApertureSize", "confidenceValue", "displaySplitOccurence", "silent", "directionalLight",
        "lightType", "effectiveLightType", "maximumRecursionDepth", "postProcessing", "postProcessingFlags",
        "computeShadowDiscontinuities", "enlargedReceiver", "clipOccludersToSources", "computeVisibilityMeasure",
        "visibilityMeasureSamples", "integerPredicates", "simulationOfSimplicity", "occluderOrdering", "orderingSeed",
        "orderingRayCount", "customOccluderOrdering", "largeOccluders", "rejectUselessEdges", "exactMinimumAperture",
        "largeOccluderMinimumHidden", "largeOccluderMaximumCount", "splitTree", "shadowMonitor", "trace", "traceFile",
        "monsterCaseFolder", "monsterCaseSeconds", "monsterCaseDepth" };

    /* The records of a trace, each line parsed; false when a line is not a JSON object. */
    bool readTrace(const std::string& aPath, std::vector<nlohmann::json>& someRecords, std::string& aReason)
    {
        someRecords.clear();
        std::ifstream stream(aPath);
        std::string line;
        while (std::getline(stream, line))
        {
            nlohmann::json record = nlohmann::json::parse(line, nullptr, false);
            if (record.is_discarded() || !record.is_object())
            {
                aReason = aPath + ": a line is not a JSON object: " + line.substr(0, 120);
                return false;
            }
            someRecords.push_back(record);
        }
        return true;
    }

    /* The floats of the record, to the bit those given. */
    bool sameFloats(const nlohmann::json& anArray, const std::vector<float>& someValues)
    {
        if (!anArray.is_array() || anArray.size() != someValues.size())
            return false;
        for (size_t i = 0; i < someValues.size(); i++)
            if (anArray[i].get<float>() != someValues[i])
                return false;
        return true;
    }

#define TRACE_CHECK(condition) do { if (!(condition)) { aReason = std::string("trace: ") + #condition; return false; } } while (0)

    bool checkTrace(std::string& aReason)
    {
        const std::filesystem::path folder = std::filesystem::temp_directory_path() / "visilib_trace_test";
        std::filesystem::remove_all(folder);
        std::filesystem::create_directories(folder);

        std::vector<float> light, receiver;
        DemoHelper::generatePolygon(light, 3, 0.1f, float(-M_PI) + 0.3f, 1.0f);
        DemoHelper::generatePolygon(receiver, 4, 0.3f, 0.3f, 1.0f);
        HelperTriangleMeshContainer* meshes = DemoHelper::loadOccluders(std::string(DemoConfiguration::cDefaultOccluders), 1.0f);
        TRACE_CHECK(meshes != nullptr);
        GeometryOccluderSet* occluders = DemoHelper::createOccluderSet(meshes);

        VisibilityExactQueryConfiguration config;
        config.detectApertureOnly = false;
        config.postProcessing = VisibilityExactQueryConfiguration::SHADOW_DISCONTINUITIES;
        config.trace = true;

        // computeVisibility, then its Phase 2: a call, its result and a phase2, of the same id
        config.traceFile = (folder / "query.jsonl").string();
        VisibilityQueryResult result;
        const VisibilityResult visibility = computeVisibility(occluders, &light[0], light.size() / 3, &receiver[0], receiver.size() / 3, config, result);
        std::vector<ShadowDiscontinuityArc> arcs;
        result.computeShadowDiscontinuities(arcs);
        std::vector<nlohmann::json> records;
        if (!readTrace(config.traceFile, records, aReason))
            return false;
        TRACE_CHECK(records.size() == 3);
        TRACE_CHECK(records[0]["record"] == "call" && records[1]["record"] == "result" && records[2]["record"] == "phase2");
        TRACE_CHECK(records[0]["function"] == "computeVisibility");
        TRACE_CHECK(records[0]["id"] == records[1]["id"] && records[0]["id"] == records[2]["id"]);
        TRACE_CHECK(sameFloats(records[0]["vertices0"], light) && sameFloats(records[0]["vertices1"], receiver));
        TRACE_CHECK(records[0]["occluders"]["count"] == occluders->getOccluderCount());
        TRACE_CHECK(records[0]["occluders"]["bbox"].is_array());
        const nlohmann::json& written = records[0]["configuration"];
        for (const char* field : cConfigurationFields)
        {
            if (!written.contains(field))
            {
                aReason = std::string("trace: the configuration has no field ") + field;
                return false;
            }
        }
        TRACE_CHECK(written.size() == sizeof(cConfigurationFields) / sizeof(cConfigurationFields[0]));
        TRACE_CHECK(written["precision"] == "DOUBLE" && written["postProcessingFlags"][0] == "SHADOW_DISCONTINUITIES");
        TRACE_CHECK(written["traceFile"] == config.traceFile);
        TRACE_CHECK(records[1]["visibility"] == HelperTraceLog::getName(visibility));
        TRACE_CHECK(records[2]["function"] == "VisibilityQueryResult::computeShadowDiscontinuities" && records[2]["arcs"] == arcs.size());
        std::cout << "  computeVisibility: " << HelperTraceLog::getName(visibility) << ", " << arcs.size() << " arcs, 3 records" << std::endl;

        // computeShadowDiscontinuities on an enlarged receiver: one call, the enlarged receiver not logged on its own
        config.traceFile = (folder / "shadow.jsonl").string();
        config.enlargedReceiver = true;
        std::vector<ShadowDiscontinuityArc> shadowArcs;
        computeShadowDiscontinuities(occluders, &light[0], light.size() / 3, &receiver[0], receiver.size() / 3, shadowArcs, config);
        if (!readTrace(config.traceFile, records, aReason))
            return false;
        TRACE_CHECK(records.size() == 2);
        TRACE_CHECK(records[0]["function"] == "computeShadowDiscontinuities" && records[1]["record"] == "result");
        TRACE_CHECK(records[1]["arcs"] == shadowArcs.size() && records[1]["enlarged"] == true);
        config.enlargedReceiver = false;

        // concurrent calls on one file: every line whole
        config.traceFile = (folder / "threads.jsonl").string();
        config.detectApertureOnly = true;
        config.postProcessing = VisibilityExactQueryConfiguration::NO_POST_PROCESSING;
        std::vector<std::thread> threads;
        for (int t = 0; t < 8; t++)
        {
            threads.emplace_back([&]()
            {
                for (int i = 0; i < 20; i++)
                    areVisible(occluders, &light[0], light.size() / 3, &receiver[0], receiver.size() / 3, config);
            });
        }
        for (std::thread& thread : threads)
            thread.join();
        if (!readTrace(config.traceFile, records, aReason))
            return false;
        TRACE_CHECK(records.size() == 8 * 20 * 2);

        // the trace off: no file
        config.trace = false;
        config.traceFile = (folder / "off.jsonl").string();
        VisibilityQueryResult quiet;
        computeVisibility(occluders, &light[0], light.size() / 3, &receiver[0], receiver.size() / 3, config, quiet);
        quiet.computeShadowDiscontinuities(arcs);
        TRACE_CHECK(!std::filesystem::exists(config.traceFile));

        delete occluders;
        delete meshes;
        return true;
    }
}

bool TraceLogTest(std::string& aReason)
{
    return checkTrace(aReason);
}
