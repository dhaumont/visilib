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


    DemoHelper::generatePolygon(v0, configuration.vertexCount0, configuration.scaling0, configuration.phi - 3.14519f, configuration.globalScaling);
    DemoHelper::generatePolygon(v1, configuration.vertexCount1, configuration.scaling1, configuration.phi, configuration.globalScaling);

    VisibilityExactQueryConfiguration config;
    config.silhouetteOptimization = true;
    config.normalization = configuration.normalization;
    config.precision = configuration.precisionType;
    config.detectApertureOnly = false;

    DemoConfiguration::SCENE_TYPE s = DemoConfiguration::SLOT_OFF_AXIS_01;
    auto meshContainer = DemoHelper::createScene(s, configuration.globalScaling);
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
#if defined(ENABLE_GMP) && defined(ENABLE_MPFI)
    precisions.push_back(VisibilityExactQueryConfiguration::LAZY_RATIONAL);
#endif
    std::vector<float> globalScalings = {0.05f, 0.1f, 1.f, 5.0f };
    std::vector<size_t> vertexCount = { 1,2,3,5,7,9,11 };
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
                                configuration.phi = phi;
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

    /* One query of the directional pipeline: two unit squares facing each other along
    x, their centers giving the direction of the light, solved by one of the two
    exact solvers. */
    VisibilityResult runDirectionalQuery(GeometryOccluderSet* scene, VisibilityExactQueryConfiguration::SolverType solverType, const std::string& name)
    {
        std::vector<float> v0 = { 0, -1, -1, 0, 1, -1, 0, 1, 1, 0, -1, 1 };
        std::vector<float> v1 = { 2, -1, -1, 2, -1, 1, 2, 1, 1, 2, 1, -1 };

        VisibilityExactQueryConfiguration config;
        config.directionalLight = true;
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
        const VisibilityExactQueryConfiguration::SolverType solvers[] =
        {
            VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER,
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
        config.lightType = VisibilityExactQueryConfiguration::POINT_LIGHT;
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
#if defined(ENABLE_GMP) && defined(ENABLE_MPFI)
        precisions.push_back(VisibilityExactQueryConfiguration::LAZY_RATIONAL);
#endif
        for (auto precision : precisions)
        {
            for (auto normalization : { NO_NORMALIZATION, CHART_NORMALIZATION, HYPERSPHERE_NORMALIZATION })
            {
                for (auto solverType : { VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER, VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER })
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

/* The pencil pipeline, end to end: a point light (VisibilityExactQueryConfiguration::POINT_LIGHT) runs the query with the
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

    if (!result)
        return false;

    std::cout << "DirectionalVisibilityTest SUCCESS" << std::endl;
    return true;
}
