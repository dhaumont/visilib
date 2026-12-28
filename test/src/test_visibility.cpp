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

#include <chrono>
#include <string>
#include <iostream>
#include <sstream>

#include "../demo/demo_helper.h"
#include "test_definition.h"
#include "test_image.h"

using namespace visilib;
using namespace visilibDemo;


bool testConfiguration(const DemoConfiguration& configuration, VisibilityResult expected, const std::string& filename)
{
    std::vector<float> v0, v1;


    DemoHelper::generatePolygon(v0, configuration.vertexCount0, configuration.scaling0, configuration.phi0 - 3.14519f, configuration.globalScaling);
    DemoHelper::generatePolygon(v1, configuration.vertexCount1, configuration.scaling1, configuration.phi1, configuration.globalScaling);

    VisibilityExactQueryConfiguration config;
    config.silhouetteOptimization = true;
    config.normalization = configuration.normalization;
    config.precision = configuration.precisionType;
    config.detectApertureOnly = false;

    auto meshContainer = DemoHelper::loadOccluders("slot_off_axis_01", configuration.globalScaling);
    GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

     HelperVisualDebugger debugger;
    debugger.getTimeout().setMaximumDuration(queryBudgetSeconds());
    debugger.setDisplayStatistics(false);

    auto result = visilib::areVisible(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, config, &debugger);

    if (testImagesEnabled())
    {
        std::ostringstream label;
        label << configuration.vertexCount0 << "_" << configuration.vertexCount1 << "_precision" << int(config.precision)
              << "_scaling" << configuration.globalScaling << "_normalization" << int(config.normalization)
              << (config.silhouetteOptimization ? "_silhouette" : "");
        writeTestImage(label.str(), occluderSet, v0, v1, result, debugger.getTimeout().isOver(), config.detectApertureOnly, debugger);
    }

    if (result != expected)
    {
        // what the query said, and whether its time budget ran out, before the configuration is printed
        std::cout << "  answered " << (result == VISIBLE ? "VISIBLE" : result == HIDDEN ? "HIDDEN" : result == FAILURE ? "FAILURE" : "UNKNOWN")
                  << (debugger.getTimeout().isOver() ? " (time budget exhausted)" : "") << std::endl;
    }

    return (result == expected);
}

bool VisibilityTest(std::string& )
{
    std::vector<VisibilityExactQueryConfiguration::PrecisionType> precisions = { VisibilityExactQueryConfiguration::DOUBLE };
#ifdef ENABLE_LEDA
    precisions.push_back(VisibilityExactQueryConfiguration::LEDA_REAL);
#endif
#ifdef ENABLE_MPFR
    precisions.push_back(VisibilityExactQueryConfiguration::MPFR);
#endif
#ifdef ENABLE_GMP
    precisions.push_back(VisibilityExactQueryConfiguration::GMP_FLOAT);
    precisions.push_back(VisibilityExactQueryConfiguration::GMP_RATIONAL);
#endif
#if defined(ENABLE_GMP)
    precisions.push_back(VisibilityExactQueryConfiguration::LAZY_RATIONAL);
#endif
    std::vector<float> globalScalings = {0.05f, 0.1f, 1.f, 5.0f };
    // 7 at most: the hull of the lines between two polygons of n vertices has about n^4 facets (see visilib.md, section 10)
    std::vector<size_t> vertexCount = { 1,2,3,5,7 };
    std::vector<NormalizationType> normalizations = { HYPERSPHERE_NORMALIZATION, NO_NORMALIZATION, CHART_NORMALIZATION };
    std::vector<float> phis = { 0.0};
    std::vector<bool> silhouetteOptimization = {true,false};
    bool result = true;
  
    int i = 0;
    size_t passedCount = 0;
    for (auto silhouette : silhouetteOptimization)
    {
        for (auto precision : precisions)
        {
            if (skipPrecision("VisibilityTest", precision))
            {
                continue;
            }
            for (auto globalScaling : globalScalings)
            {
                for (auto v0 : vertexCount)
                {
                    for (auto v1 : vertexCount)
                    {
                        for (auto phi : phis)
                        {
                            for (auto normalization : normalizations)
                            {
                                DemoConfiguration configuration;
                                configuration.globalScaling = globalScaling;
                                configuration.phi0 = configuration.phi1 = phi;
                                configuration.vertexCount0 = v0;
                                configuration.vertexCount1 = v1;
                                configuration.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
                                configuration.exactArithmetic = false;
                                configuration.normalization = normalization;
                                configuration.scaling0 = 0.14;
                                configuration.scaling1 = 0.14;
                                configuration.silhouetteOptimisation = silhouette;
                                configuration.precisionType = precision;
                                std::stringstream ss;
                                ss << v0 << "_" << v1 << ".obj";

                                if (!testConfiguration(configuration, VISIBLE, ss.str()))
                                {   configuration.displaySummary();
                                    std::cout << " FAILED" << std::endl;
                                    result = false;
                                }
                                else
                                {
                                    passedCount++;
                                }
                                i++;
                            }
                        }
                    }
                }
            }
        }
    }

    std::cout << "VisibilityTest: " << passedCount << " of " << i << " configurations passed" << std::endl;

    return result;
}

namespace
{
    /* A wall standing across the light: the quad of the plane x, between y0 and y1,
    between z0 and z1, as the two triangles of a mesh. */
    HelperTriangleMesh* createWall(float x, float y0, float y1, float z0, float z1)
    {
        std::vector<float> vertices =
        {
            x, y0, z0,
            x, y1, z0,
            x, y1, z1,
            x, y0, z1
        };
        std::vector<int> triangles = { 0, 1, 2, 0, 2, 3 };
        return new HelperTriangleMesh(vertices, triangles);
    }

    GeometryOccluderSet* createWallScene(const std::vector<HelperTriangleMesh*>& walls)
    {
        HelperTriangleMeshContainer* container = new HelperTriangleMeshContainer();
        for (auto wall : walls)
        {
            container->add(wall);
        }
        return DemoHelper::createOccluderSet(container);
    }

    /* One query of the directional pipeline: a light centered at (-2, 0, 0), its rays along +x toward the origin, on a
    square at x = 2 (the light is that square projected onto the plane x = -2, see VisibilityLightGeometry), solved by
    one of the two exact solvers. */
    VisibilityResult runDirectionalQuery(GeometryOccluderSet* scene, VisibilityExactQueryConfiguration::SolverType solverType, const std::string& name)
    {
        std::vector<float> v0 = { -2, -1, -1, -2, 1, -1, -2, 1, 1, -2, -1, 1 };
        std::vector<float> v1 = { 2, -1, -1, 2, -1, 1, 2, 1, 1, 2, 1, -1 };

        VisibilityExactQueryConfiguration config;
        config.lightType = VisibilityLightType::DIRECTIONAL;
        config.precision = VisibilityExactQueryConfiguration::DOUBLE;
        config.solverType = solverType;
        config.detectApertureOnly = false;

        HelperVisualDebugger debugger;
        debugger.getTimeout().setMaximumDuration(queryBudgetSeconds());
        debugger.setDisplayStatistics(false);

        const VisibilityResult answer = visilib::areVisible(scene, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, config, &debugger);
        writeTestImage(name + (solverType == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER ? "_sequential" : "_aperture"),
                       scene, v0, v1, answer, debugger.getTimeout().isOver(), config.detectApertureOnly, debugger);
        return answer;
    }

    bool checkDirectionalCase(const char* name, const std::vector<HelperTriangleMesh*>& walls, VisibilityResult expected)
    {
        bool result = true;
        // the from-region query always runs the aperture finder
        const VisibilityExactQueryConfiguration::SolverType solvers[] =
        {
            VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER
        };

        for (auto solverType : solvers)
        {
            GeometryOccluderSet* scene = createWallScene(walls);
            const VisibilityResult answer = runDirectionalQuery(scene, solverType, name);

            if (answer != expected)
            {
                std::cout << "DirectionalVisibilityTest: " << name << " with solver "
                          << (solverType == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER ? "SEQUENTIAL" : "APERTURE")
                          << " answered " << (int)answer << ", expected " << (int)expected << std::endl;
                result = false;
            }
        }
        return result;
    }
}

namespace
{
    /* One query of the pencil pipeline: a point light at the origin shining on a unit square at x = 2, solved by one of
    the two exact solvers, in an arithmetic and a normalization. */
    VisibilityResult runPointQuery(GeometryOccluderSet* scene, VisibilityExactQueryConfiguration::SolverType solverType,
                                   VisibilityExactQueryConfiguration::PrecisionType precision, NormalizationType normalization)
    {
        std::vector<float> v0 = { 0, 0, 0 };
        std::vector<float> v1 = { 2, -1, -1, 2, -1, 1, 2, 1, 1, 2, 1, -1 };

        VisibilityExactQueryConfiguration config;
        config.lightType = VisibilityLightType::POINT;
        config.precision = precision;
        config.solverType = solverType;
        config.normalization = normalization;
        config.detectApertureOnly = false;

        HelperVisualDebugger debugger;
        debugger.getTimeout().setMaximumDuration(queryBudgetSeconds());
        debugger.setDisplayStatistics(false);

        return visilib::areVisible(scene, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, config, &debugger);
    }

    bool checkPointCase(const char* name, const std::vector<HelperTriangleMesh*>& walls, VisibilityResult expected)
    {
        bool result = true;
        std::vector<VisibilityExactQueryConfiguration::PrecisionType> precisions = { VisibilityExactQueryConfiguration::DOUBLE };
#if defined(ENABLE_GMP)
        precisions.push_back(VisibilityExactQueryConfiguration::LAZY_RATIONAL);
#endif
        for (auto precision : precisions)
        {
            if (skipPrecision("PointVisibilityTest", precision))
            {
                continue;
            }
            for (auto normalization : { NO_NORMALIZATION, CHART_NORMALIZATION, HYPERSPHERE_NORMALIZATION })
            {
                // the from-region query always runs the aperture finder
                for (auto solverType : { VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER })
                {
                    GeometryOccluderSet* scene = createWallScene(walls);
                    const VisibilityResult answer = runPointQuery(scene, solverType, precision, normalization);
                    if (answer != expected)
                    {
                        std::cout << "PointVisibilityTest: " << name << " with solver "
                                  << (solverType == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER ? "SEQUENTIAL" : "APERTURE")
                                  << ", precision " << int(precision) << ", normalization " << int(normalization)
                                  << " answered " << (int)answer << ", expected " << (int)expected << std::endl;
                        result = false;
                    }
                }
            }
        }
        return result;
    }
}

/* The pencil pipeline, end to end: a point light (VisibilityLightType::POINT) runs the query with the
rays from its point as the point type (MathPluckerPerspective6). The scenes are the four shapes a wall can take across the
beam, as for the directional light. */
bool PointVisibilityTest(std::string&)
{
    bool result = true;

    // no occluder: the point sees the square
    if (!checkPointCase("empty scene", {}, VISIBLE))
        result = false;

    // a wall wider than the cone of the square: nothing of the light gets through
    if (!checkPointCase("full wall", { createWall(1.0f, -3.0f, 3.0f, -3.0f, 3.0f) }, HIDDEN))
        result = false;

    // a wall covering half of the cone: the other half passes
    if (!checkPointCase("half wall", { createWall(1.0f, -3.0f, 0.0f, -3.0f, 3.0f) }, VISIBLE))
        result = false;

    // a patch outside the cone of the receiver: it hides nothing
    if (!checkPointCase("off beam patch", { createWall(1.0f, 2.0f, 3.0f, 2.0f, 3.0f) }, VISIBLE))
        result = false;

    if (result)
    {
        std::cout << "PointVisibilityTest SUCCESS" << std::endl;
    }
    return result;
}

namespace
{
    /* The split tree of a directional light against the rays themselves. The light is its center c alone, off the axis:
    its rays run along -c / |c|, and its polygon is the receiver projected onto its plane (see VisibilityLightGeometry).
    Two receivers, one behind a half wall, the other beside it: both trees must take the same rays, their light on the
    light plane, every point of the receiver in the beam, and lit exactly where the ray back to the light plane misses
    the wall. */
    bool checkDirectionalLighting()
    {
        const MathVector3d center(-3.0f, 0.6f, 0.4f);   // as the query reads it, in floats
        const MathVector3d rays = center * (-1.0 / center.getNorm());
        const float light[] = { float(center.x), float(center.y), float(center.z) };
        // the half wall of the plane x = 1, y in [-3, 0], z in [-3, 3]
        GeometryOccluderSet* scene = createWallScene({ createWall(1.0f, -3.0f, 0.0f, -3.0f, 3.0f) });
        auto blocked = [&](const MathVector3d& x, double& aMargin)
        {
            const double s = (x.x - 1.0) / rays.x;   // back along the rays to the wall plane
            const MathVector3d p = x - rays * s;
            aMargin = std::min(std::min(std::fabs(p.y + 3.0), std::fabs(p.y)), std::min(std::fabs(p.z + 3.0), std::fabs(p.z - 3.0)));
            return p.y >= -3.0 && p.y <= 0.0 && p.z >= -3.0 && p.z <= 3.0;
        };
        bool ok = true;
        const float offsets[] = { 0.0f, 3.0f };
        for (float offset : offsets)
        {
            // a square of the plane x = 2, facing the light (normal -x)
            const std::vector<float> receiver = { 2, -1 + offset, -1, 2, -1 + offset, 1, 2, 1 + offset, 1, 2, 1 + offset, -1 };
            VisibilityExactQueryConfiguration config;
            config.lightType = VisibilityLightType::DIRECTIONAL;
            config.precision = VisibilityExactQueryConfiguration::DOUBLE;
            config.solverType = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
            config.detectApertureOnly = false;
            config.postProcessing = VisibilityExactQueryConfiguration::LIGHTING;
            config.clipOccludersToSources = true;
            VisibilityQueryResult result;
            visilib::computeVisibility(scene, light, 1, &receiver[0], receiver.size() / 3, config, result);
            std::shared_ptr<const VisibilitySplitTree> tree = result.getSplitTree();
            if (tree == nullptr || !tree->isValid())
            {
                std::cout << "DirectionalVisibilityTest: lighting, receiver at y + " << offset << ": no split tree" << std::endl;
                ok = false;
                continue;
            }
            const VisibilityLightGeometry& geometry = tree->getLight();
            double plane = 0.0;
            for (const MathVector3d& v : geometry.getSource())
                plane = std::max(plane, std::fabs((v - center).dot(rays)));
            const bool sameRays = (geometry.getAxis() - rays).getNorm() < 1e-12;
            size_t wrong = 0, outside = 0, checked = 0;
            const int n = 21;
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                {
                    const MathVector3d x(2.0, -0.95 + offset + 1.9 * i / (n - 1), -0.95 + 1.9 * j / (n - 1));
                    const VisibilitySplitTree::Lighting lighting = tree->light(x, MathVector3d(-1, 0, 0));
                    if (!(lighting.unoccluded > 0.0))
                    {
                        outside++;
                        continue;
                    }
                    double margin = 0.0;
                    const bool dark = blocked(x, margin);
                    if (margin < 1e-6)
                        continue;   // on the edge of the shadow
                    checked++;
                    const bool lit = lighting.visible > 0.5 * lighting.unoccluded;
                    wrong += lit == dark ? 1 : 0;
                }
            }
            const bool caseOk = sameRays && plane < 1e-5 && outside == 0 && wrong == 0 && checked > 0;
            std::cout << "  lighting, receiver at y + " << offset << ": rays " << (sameRays ? "fixed" : "WRONG") << ", light off its plane by " << plane
                      << ", " << outside << " points out of the beam, " << wrong << " of " << checked << " points against the ray" << (caseOk ? " OK" : " FAILED") << std::endl;
            ok = ok && caseOk;
        }
        delete scene;
        return ok;
    }
}

/* The directional pipeline, end to end: the query of VisibilityExactQuery_ run with
the family as its point type, from the factory of visilib.hpp to the answer. The
scenes are the four shapes a wall can take across the light between two squares. */
bool DirectionalVisibilityTest(std::string& )
{
    bool result = true;

    // No occluder: the two squares see each other.
    if (!checkDirectionalCase("empty scene", {}, VISIBLE))
        result = false;

    // A wall wider than both shadows: nothing of the light gets through.
    if (!checkDirectionalCase("full wall", { createWall(1.0f, -3.0f, 3.0f, -3.0f, 3.0f) }, HIDDEN))
        result = false;

    // A wall covering half of the beam: the other half passes.
    if (!checkDirectionalCase("half wall", { createWall(1.0f, -3.0f, 0.0f, -3.0f, 3.0f) }, VISIBLE))
        result = false;

    // A patch outside the shadow of either square: it hides nothing.
    if (!checkDirectionalCase("off beam patch", { createWall(1.0f, 2.0f, 3.0f, 2.0f, 3.0f) }, VISIBLE))
        result = false;

    // The split tree of the light against its rays, on two receivers.
    if (!checkDirectionalLighting())
        result = false;

    if (!result)
        return false;

    std::cout << "DirectionalVisibilityTest SUCCESS" << std::endl;
    return true;
}

namespace
{
    /* One query of the agreement test: the scene and the polygons of VisibilityTest, in one arithmetic. Its answer,
    whether its time budget ran out, and its duration.*/
    struct AgreementOutcome
    {
        VisibilityResult answer = UNKNOWN;
        bool timedOut = false;
        double seconds = 0.0;
    };

    AgreementOutcome runAgreementQuery(const DemoConfiguration& configuration, VisibilityExactQueryConfiguration::PrecisionType precision)
    {
        std::vector<float> v0, v1;
        DemoHelper::generatePolygon(v0, configuration.vertexCount0, configuration.scaling0, configuration.phi0 - 3.14519f, configuration.globalScaling);
        DemoHelper::generatePolygon(v1, configuration.vertexCount1, configuration.scaling1, configuration.phi1, configuration.globalScaling);

        VisibilityExactQueryConfiguration config;
        config.silhouetteOptimization = true;
        config.normalization = configuration.normalization;
        config.precision = precision;
        config.detectApertureOnly = false;

        auto meshContainer = DemoHelper::loadOccluders("slot_off_axis_01", configuration.globalScaling);
        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

        HelperVisualDebugger debugger;
        debugger.getTimeout().setMaximumDuration(queryBudgetSeconds());
        debugger.setDisplayStatistics(false);

        AgreementOutcome outcome;
        const auto start = std::chrono::steady_clock::now();
        outcome.answer = visilib::areVisible(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, config, &debugger);
        outcome.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        outcome.timedOut = debugger.getTimeout().isOver();
        return outcome;
    }
}

/* The lazy floats (LAZY_GMP_FLOAT, LAZY_MPFR) answer as their eager float (GMP_FLOAT, MPFR): a subset of the
configurations of VisibilityTest, each run in both. A pair where either query ran out of time is skipped (its answer is
the budget's, not the arithmetic's). The durations and the share of the decisions taken by each stage of the lazy
values are printed: the speed-up is the point of the lazy floats. */
bool LazyFloatAgreementTest(std::string&)
{
    std::vector<std::pair<VisibilityExactQueryConfiguration::PrecisionType, VisibilityExactQueryConfiguration::PrecisionType>> pairs;
#if defined(ENABLE_GMP)
    pairs.push_back({ VisibilityExactQueryConfiguration::GMP_FLOAT, VisibilityExactQueryConfiguration::LAZY_GMP_FLOAT });
#endif
#ifdef ENABLE_MPFR
    pairs.push_back({ VisibilityExactQueryConfiguration::MPFR, VisibilityExactQueryConfiguration::LAZY_MPFR });
#endif
    const char* names[] = { "VISIBLE", "HIDDEN", "UNKNOWN", "FAILURE" };
    bool result = true;
    for (const auto& pair : pairs)
    {
        if (skipPrecision("LazyFloatAgreementTest", pair.first) || skipPrecision("LazyFloatAgreementTest", pair.second))
        {
            continue;
        }
        size_t agreed = 0, skipped = 0, count = 0;
        double eagerSeconds = 0.0, lazySeconds = 0.0;
#if defined(ENABLE_GMP)
        const MathLazyStatistics before = getMathLazyStatistics();
#endif
        for (float globalScaling : { 0.1f, 1.0f, 5.0f })
        {
            for (size_t v0 : { 1, 3, 7 })
            {
                for (size_t v1 : { 1, 3, 7 })
                {
                    for (NormalizationType normalization : { HYPERSPHERE_NORMALIZATION, NO_NORMALIZATION, CHART_NORMALIZATION })
                    {
                        DemoConfiguration configuration;
                        configuration.globalScaling = globalScaling;
                        configuration.phi0 = configuration.phi1 = 0.0f;
                        configuration.vertexCount0 = v0;
                        configuration.vertexCount1 = v1;
                        configuration.normalization = normalization;
                        configuration.scaling0 = 0.14;
                        configuration.scaling1 = 0.14;

                        const AgreementOutcome eager = runAgreementQuery(configuration, pair.first);
                        const AgreementOutcome lazy = runAgreementQuery(configuration, pair.second);
                        count++;
                        if (eager.timedOut || lazy.timedOut)
                        {
                            skipped++;
                            continue;
                        }
                        eagerSeconds += eager.seconds;
                        lazySeconds += lazy.seconds;
                        if (eager.answer == lazy.answer)
                        {
                            agreed++;
                        }
                        else
                        {
                            std::cout << "LazyFloatAgreementTest: " << DemoHelper::precisionTag(pair.second) << " answered " << names[int(lazy.answer)]
                                      << ", " << DemoHelper::precisionTag(pair.first) << " " << names[int(eager.answer)]
                                      << " (scaling " << globalScaling << ", v0 " << v0 << ", v1 " << v1 << ", normalization " << int(normalization) << ")" << std::endl;
                            result = false;
                        }
                    }
                }
            }
        }
        std::cout << "LazyFloatAgreementTest: " << DemoHelper::precisionTag(pair.second) << " agrees with " << DemoHelper::precisionTag(pair.first)
                  << " on " << agreed << " of " << count - skipped << " configurations (" << skipped << " skipped: time budget); "
                  << eagerSeconds << " s eager, " << lazySeconds << " s lazy" << std::endl;
#if defined(ENABLE_GMP)
        const MathLazyStatistics& now = getMathLazyStatistics();
        std::cout << "  lazy decisions: " << now.doubleDecisions - before.doubleDecisions << " double, "
                  << now.intervalDecisions - before.intervalDecisions << " MPFI, "
                  << now.exactDecisions - before.exactDecisions << " float; "
                  << now.exactEvaluations - before.exactEvaluations << " float evaluations" << std::endl;
#endif
    }
    return result;
}

/* A vertex given twice in a row (the cuts of a polygon through one of its vertices make such copies): the light or the
receiver is the same polygon, and so must be the answer and the light its points receive. Each vertex of two triangles is
repeated in turn: v0 v1 v1 v2 has no two consecutive edges to make its plane from. */
bool RepeatedVertexTest(std::string& errorMessage)
{
    const std::vector<float> polygons[2] = { { 0, -1, -1, 0, 1, -1, 0, 0, 1 }, { 2, -1, -1, 2, 0, 1, 2, 1, -1 } };
    const struct { const char* name; std::vector<HelperTriangleMesh*> walls; VisibilityResult expected; } scenes[] =
    {
        { "empty scene", {}, VISIBLE },
        { "half wall", { createWall(1.0f, -3.0f, 0.0f, -3.0f, 3.0f) }, VISIBLE },
        { "full wall", { createWall(1.0f, -3.0f, 3.0f, -3.0f, 3.0f) }, HIDDEN }
    };
    size_t failures = 0, queries = 0;
    for (const auto& scene : scenes)
    {
        GeometryOccluderSet* occluders = createWallScene(scene.walls);
        for (auto precision : { VisibilityExactQueryConfiguration::DOUBLE, VisibilityExactQueryConfiguration::GMP_RATIONAL })
        {
            if (skipPrecision("RepeatedVertexTest", precision))
            {
                continue;
            }
            for (auto solver : { VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER, VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER })
            {
                double reference = 0.0;
                // repeated: 0 for none, then the vertices of the light, then those of the receiver
                for (size_t repeated = 0; repeated <= 6; repeated++)
                {
                    std::vector<float> given[2] = { polygons[0], polygons[1] };
                    if (repeated > 0)
                    {
                        std::vector<float>& polygon = given[(repeated - 1) / 3];
                        const size_t at = 3 * ((repeated - 1) % 3);
                        const std::vector<float> copy(polygon.begin() + at, polygon.begin() + at + 3);
                        polygon.insert(polygon.begin() + at, copy.begin(), copy.end());
                    }
                    VisibilityExactQueryConfiguration config;
                    config.precision = precision;
                    config.solverType = solver;
                    config.detectApertureOnly = false;
                    config.postProcessing = VisibilityExactQueryConfiguration::LIGHTING;
                    config.silent = true;
                    VisibilityQueryResult result;
                    result.getTimeout().setMaximumDuration(queryBudgetSeconds());
                    const VisibilityResult answer = visilib::computeVisibility(occluders, &given[0][0], given[0].size() / 3, &given[1][0], given[1].size() / 3, config, result);
                    std::shared_ptr<const VisibilitySplitTree> tree = result.getSplitTree();
                    double visible = -1.0;
                    if (tree != nullptr && tree->isValid())
                    {
                        visible = tree->light(MathVector3d(2.0, 0.1, -0.3), MathVector3d(-1, 0, 0)).visible;
                    }
                    if (repeated == 0)
                    {
                        reference = visible;
                    }
                    queries++;
                    if (answer != scene.expected || visible < 0.0 || std::fabs(visible - reference) > 1e-9)
                    {
                        std::cout << "RepeatedVertexTest: " << scene.name << ", solver " << int(solver) << ", precision " << int(precision) << ", repeated " << repeated
                                  << ": answered " << int(answer) << ", expected " << int(scene.expected) << ", light " << visible << " against " << reference << std::endl;
                        failures++;
                    }
                }
            }
        }
    }
    std::cout << "RepeatedVertexTest: " << queries - failures << " of " << queries << " queries passed" << std::endl;
    if (failures > 0)
    {
        errorMessage = "a repeated vertex changes the answer or the light received";
    }
    return failures == 0;
}
