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

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <limits>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>

#include "visilib.h"

namespace visilib
{
    /** @brief The trace of the calls to the library (VisibilityExactQueryConfiguration::trace): one JSON object per line,
    appended to the file of the configuration (traceFile).

    A call writes a "call" record before it runs, with its parameters, a summary of the occluders and every field of
    the configuration, so that a query that hangs or crashes still leaves its inputs; then a "result" record with the
    same id, its verdict and its time. The Phase 2 of a traced query (VisibilityQueryResult::computeShadowDiscontinuities,
    computeFormFactor) writes a "phase2" record with the id of the query. The writes of all the threads are serialized,
    and each record opens and closes the file, so that every line is complete on disk once written.*/
    class HelperTraceLog
    {
    public:
        /** @brief The log of aConfiguration: its traceFile, or visilib_trace.jsonl in the working directory.*/
        static std::string getPath(const VisibilityExactQueryConfiguration& aConfiguration)
        {
            return aConfiguration.traceFile.empty() ? std::string("visilib_trace.jsonl") : aConfiguration.traceFile;
        }

        /** @brief Write the "call" record of aFunction, before it runs; returns the id of the call.*/
        static uint64_t writeCall(const VisibilityExactQueryConfiguration& aConfiguration, const char* aFunction, GeometryOccluderSet* aScene,
            const float* aVertices0, size_t aVertexCount0, const float* aVertices1, size_t aVertexCount1)
        {
            static std::atomic<uint64_t> sNextId(1);
            const uint64_t id = sNextId++;
            std::ostringstream line;
            line << "{\"record\":\"call\",\"id\":" << id
                << ",\"time\":" << quote(getTime())
                << ",\"thread\":" << quote(getThread())
                << ",\"function\":" << quote(aFunction)
                << ",\"vertices0\":" << writeFloats(aVertices0, 3 * aVertexCount0)
                << ",\"vertices1\":" << writeFloats(aVertices1, 3 * aVertexCount1)
                << ",\"occluders\":" << writeOccluders(aScene)
                << ",\"configuration\":" << writeConfiguration(aConfiguration)
                << "}";
            append(getPath(aConfiguration), line.str());
            return id;
        }

        /** @brief Write the "result" record of the call anId: its verdict (none when null, for the calls that give
        none), its time in seconds, and someFields, more members of the object (each written as ,"name":value), or empty.*/
        static void writeResult(const std::string& aPath, uint64_t anId, const char* aFunction, const VisibilityResult* aVisibility, double aSeconds,
            const std::string& someFields = std::string())
        {
            std::ostringstream line;
            line << "{\"record\":\"result\",\"id\":" << anId
                << ",\"time\":" << quote(getTime())
                << ",\"function\":" << quote(aFunction);
            if (aVisibility != nullptr)
            {
                line << ",\"visibility\":" << quote(getName(*aVisibility));
            }
            line << ",\"seconds\":" << writeDouble(aSeconds)
                << someFields << "}";
            append(aPath, line.str());
        }

        /** @brief Write the "phase2" record of aFunction, run on the result of the call anId: someFields as in writeResult.*/
        static void writePhase2(const std::string& aPath, uint64_t anId, const char* aFunction, bool anOk, const std::string& someFields)
        {
            std::ostringstream line;
            line << "{\"record\":\"phase2\",\"id\":" << anId
                << ",\"time\":" << quote(getTime())
                << ",\"thread\":" << quote(getThread())
                << ",\"function\":" << quote(aFunction)
                << ",\"ok\":" << (anOk ? "true" : "false")
                << someFields << "}";
            append(aPath, line.str());
        }

        /** @brief Every field of the configuration, by name, as a JSON object: the enumerations by the names of their
        values, the pointers by whether they are set. A field added to VisibilityExactQueryConfiguration is added here.*/
        static std::string writeConfiguration(const VisibilityExactQueryConfiguration& c)
        {
            typedef VisibilityExactQueryConfiguration C;
            std::ostringstream o;
            o << "{\"silhouetteOptimization\":" << writeBool(c.silhouetteOptimization)
                << ",\"normalization\":" << quote(getName(c.normalization))
                << ",\"optimisedRepresentativeLine\":" << writeBool(c.optimisedRepresentativeLine)
                << ",\"precision\":" << quote(getName(c.precision))
                << ",\"detectApertureOnly\":" << writeBool(c.detectApertureOnly)
                << ",\"useEmbree\":" << writeBool(c.useEmbree)
                << ",\"tolerance\":" << writeDouble(c.tolerance)
                << ",\"edgeChainTolerance\":" << writeDouble(c.edgeChainTolerance)
                << ",\"solverType\":" << quote(getName(c.solverType))
                << ",\"minimumNormalizedApertureSize\":" << writeDouble(c.minimumNormalizedApertureSize)
                << ",\"confidenceValue\":" << writeDouble(c.confidenceValue)
                << ",\"displaySplitOccurence\":" << c.displaySplitOccurence
                << ",\"silent\":" << writeBool(c.silent)
                << ",\"directionalLight\":" << writeBool(c.directionalLight)
                << ",\"lightType\":" << quote(getName(c.lightType))
                << ",\"effectiveLightType\":" << quote(getName(c.getLightType()))
                << ",\"maximumRecursionDepth\":" << c.maximumRecursionDepth
                << ",\"postProcessing\":" << c.postProcessing
                << ",\"postProcessingFlags\":[";
            const std::pair<C::PostProcessing, const char*> flags[] = {
                { C::SHADOW_DISCONTINUITIES, "SHADOW_DISCONTINUITIES" }, { C::FORM_FACTOR, "FORM_FACTOR" }, { C::LIGHTING, "LIGHTING" },
                { C::DISCONTINUITY_MESH, "DISCONTINUITY_MESH" }, { C::AMBIENT_OCCLUSION, "AMBIENT_OCCLUSION" } };
            bool first = true;
            for (const auto& flag : flags)
            {
                if ((c.postProcessing & flag.first) != 0)
                {
                    o << (first ? "" : ",") << quote(flag.second);
                    first = false;
                }
            }
            o << "]"
                << ",\"computeShadowDiscontinuities\":" << writeBool(c.computeShadowDiscontinuities)
                << ",\"enlargedReceiver\":" << writeBool(c.enlargedReceiver)
                << ",\"clipOccludersToSources\":" << writeBool(c.clipOccludersToSources)
                << ",\"computeVisibilityMeasure\":" << writeBool(c.computeVisibilityMeasure)
                << ",\"visibilityMeasureSamples\":" << c.visibilityMeasureSamples
                << ",\"integerPredicates\":" << writeBool(c.integerPredicates)
                << ",\"simulationOfSimplicity\":" << writeBool(c.simulationOfSimplicity)
                << ",\"occluderOrdering\":" << quote(getName(c.occluderOrdering))
                << ",\"orderingSeed\":" << c.orderingSeed
                << ",\"orderingRayCount\":" << c.orderingRayCount
                << ",\"customOccluderOrdering\":" << writeBool(c.customOccluderOrdering != nullptr)
                << ",\"largeOccluders\":" << writeBool(c.largeOccluders)
                << ",\"rejectUselessEdges\":" << writeBool(c.rejectUselessEdges)
                << ",\"exactMinimumAperture\":" << writeBool(c.exactMinimumAperture)
                << ",\"largeOccluderMinimumHidden\":" << c.largeOccluderMinimumHidden
                << ",\"largeOccluderMaximumCount\":" << c.largeOccluderMaximumCount
                << ",\"splitTree\":" << writeBool(c.splitTree != nullptr)
                << ",\"shadowMonitor\":" << writeBool(c.shadowMonitor != nullptr)
                << ",\"trace\":" << writeBool(c.trace)
                << ",\"traceFile\":" << quote(c.traceFile)
                << "}";
            return o.str();
        }

        /** @brief The occluders, summed up: their count, their faces and vertices, the faces left out, and the bounding
        box of their vertices (null without any).*/
        static std::string writeOccluders(GeometryOccluderSet* aScene)
        {
            if (aScene == nullptr)
            {
                return "null";
            }
            size_t faces = 0, vertices = 0;
            float lower[3] = { 0.0f, 0.0f, 0.0f }, upper[3] = { 0.0f, 0.0f, 0.0f };
            for (size_t i = 0; i < aScene->getOccluderCount(); i++)
            {
                const GeometryDiscreteMeshDescription* mesh = aScene->getOccluder(i);
                faces += mesh->faceCount;
                for (size_t v = 0; v < mesh->vertexCount && mesh->vertexArray != nullptr; v++, vertices++)
                {
                    for (int k = 0; k < 3; k++)
                    {
                        const float x = mesh->vertexArray[3 * v + k];
                        lower[k] = vertices == 0 ? x : std::min(lower[k], x);
                        upper[k] = vertices == 0 ? x : std::max(upper[k], x);
                    }
                }
            }
            std::ostringstream o;
            o << "{\"count\":" << aScene->getOccluderCount() << ",\"faces\":" << faces << ",\"vertices\":" << vertices
                << ",\"excludedFaces\":" << aScene->getExcludedFaces().size() << ",\"bbox\":";
            if (vertices == 0)
            {
                o << "null";
            }
            else
            {
                o << "[" << writeFloats(lower, 3) << "," << writeFloats(upper, 3) << "]";
            }
            o << "}";
            return o.str();
        }

        /** @brief aCount floats as a JSON array, each written so that it reads back to the bit (null when not finite).*/
        static std::string writeFloats(const float* someValues, size_t aCount)
        {
            if (someValues == nullptr)
            {
                return "null";
            }
            std::ostringstream o;
            o << std::setprecision(std::numeric_limits<float>::max_digits10) << "[";
            for (size_t i = 0; i < aCount; i++)
            {
                o << (i == 0 ? "" : ",");
                if (std::isfinite(someValues[i]))
                {
                    o << someValues[i];
                }
                else
                {
                    o << "null";
                }
            }
            o << "]";
            return o.str();
        }

        static std::string writeDouble(double aValue)
        {
            if (!std::isfinite(aValue))
            {
                return "null";
            }
            std::ostringstream o;
            o << std::setprecision(std::numeric_limits<double>::max_digits10) << aValue;
            return o.str();
        }

        static const char* writeBool(bool aValue)
        {
            return aValue ? "true" : "false";
        }

        /** @brief aText as a JSON string: quoted, with the quotes, the backslashes and the control characters escaped.*/
        static std::string quote(const std::string& aText)
        {
            std::string o = "\"";
            for (const char ch : aText)
            {
                switch (ch)
                {
                case '"': o += "\\\""; break;
                case '\\': o += "\\\\"; break;
                case '\n': o += "\\n"; break;
                case '\r': o += "\\r"; break;
                case '\t': o += "\\t"; break;
                default:
                    if ((unsigned char)ch < 0x20)
                    {
                        char buffer[8];
                        std::snprintf(buffer, sizeof(buffer), "\\u%04x", (unsigned)(unsigned char)ch);
                        o += buffer;
                    }
                    else
                    {
                        o += ch;
                    }
                }
            }
            return o + "\"";
        }

        static const char* getName(VisibilityResult aVisibility)
        {
            switch (aVisibility)
            {
            case VISIBLE: return "VISIBLE";
            case HIDDEN: return "HIDDEN";
            case UNKNOWN: return "UNKNOWN";
            default: return "FAILURE";
            }
        }

    private:
        /* The lines of every thread, one at a time, each in a single write of the file. */
        static void append(const std::string& aPath, const std::string& aLine)
        {
            static std::mutex sMutex;
            std::lock_guard<std::mutex> lock(sMutex);
            std::ofstream stream(aPath, std::ios::app | std::ios::binary);
            stream << aLine << '\n';
        }

        /* The local time, to the millisecond: YYYY-MM-DDTHH:MM:SS.mmm */
        static std::string getTime()
        {
            const auto now = std::chrono::system_clock::now();
            const std::time_t seconds = std::chrono::system_clock::to_time_t(now);
            const long long milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(now.time_since_epoch()).count() % 1000;
            std::tm local{};
#ifdef _WIN32
            localtime_s(&local, &seconds);
#else
            localtime_r(&seconds, &local);
#endif
            char buffer[40];
            std::strftime(buffer, sizeof(buffer), "%Y-%m-%dT%H:%M:%S", &local);
            char result[48];
            std::snprintf(result, sizeof(result), "%s.%03lld", buffer, milliseconds);
            return result;
        }

        static std::string getThread()
        {
            std::ostringstream o;
            o << std::this_thread::get_id();
            return o.str();
        }

        static const char* getName(NormalizationType aType)
        {
            switch (aType)
            {
            case NO_NORMALIZATION: return "NO_NORMALIZATION";
            case HYPERSPHERE_NORMALIZATION: return "HYPERSPHERE_NORMALIZATION";
            case CHART_NORMALIZATION: return "CHART_NORMALIZATION";
            default: return "UNKNOWN";
            }
        }

        static const char* getName(VisibilityExactQueryConfiguration::PrecisionType aType)
        {
            typedef VisibilityExactQueryConfiguration C;
            switch (aType)
            {
            case C::FLOAT: return "FLOAT";
            case C::DOUBLE: return "DOUBLE";
#ifdef ENABLE_LEDA
            case C::LEDA_REAL: return "LEDA_REAL";
#endif
#ifdef ENABLE_GMP
            case C::GMP_FLOAT: return "GMP_FLOAT";
            case C::GMP_RATIONAL: return "GMP_RATIONAL";
#endif
#ifdef ENABLE_MPFR
            case C::MPFR: return "MPFR";
#endif
#if defined(ENABLE_GMP)
            case C::LAZY_RATIONAL: return "LAZY_RATIONAL";
            case C::LAZY_GMP_FLOAT: return "LAZY_GMP_FLOAT";
#endif
#ifdef ENABLE_MPFR
            case C::LAZY_MPFR: return "LAZY_MPFR";
#endif
            default: return "UNKNOWN";
            }
        }

        static const char* getName(VisibilityExactQueryConfiguration::SolverType aType)
        {
            typedef VisibilityExactQueryConfiguration C;
            switch (aType)
            {
            case C::EXACT_APERTURE_FINDER: return "EXACT_APERTURE_FINDER";
            case C::EXACT_SEQUENTIAL_SOLVER: return "EXACT_SEQUENTIAL_SOLVER";
            case C::MONTE_CARLO: return "MONTE_CARLO";
            default: return "UNKNOWN";
            }
        }

        static const char* getName(VisibilityLightType aType)
        {
            switch (aType)
            {
            case VisibilityLightType::AREA: return "AREA_LIGHT";
            case VisibilityLightType::DIRECTIONAL: return "DIRECTIONAL_LIGHT";
            case VisibilityLightType::POINT: return "POINT_LIGHT";
            default: return "UNKNOWN";
            }
        }

        static const char* getName(VisibilityExactQueryConfiguration::OccluderOrderingType aType)
        {
            typedef VisibilityExactQueryConfiguration C;
            switch (aType)
            {
            case C::GEOMETRY_ID_ORDERING: return "GEOMETRY_ID_ORDERING";
            case C::LIGHT_DISTANCE_ORDERING: return "LIGHT_DISTANCE_ORDERING";
            case C::BEAM_AXIS_ORDERING: return "BEAM_AXIS_ORDERING";
            case C::APPARENT_SIZE_ORDERING: return "APPARENT_SIZE_ORDERING";
            case C::RANDOM_ORDERING: return "RANDOM_ORDERING";
            case C::RAY_SAMPLING_ORDERING: return "RAY_SAMPLING_ORDERING";
            default: return "UNKNOWN";
            }
        }
    };
}
