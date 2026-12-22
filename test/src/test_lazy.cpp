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

/* The lazy trees (VisibilityLazyShadow, VisibilityLazyAmbientOcclusion) against references without a tree: the light cut
by every triangle in turn (exact), closed forms, and rays. */

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include "../demo/demo_helper.h"
#include "../demo/demo_scene_baker.h"
#include "test_definition.h"
#include "helper_synthetic_mesh_builder.h"
#include "visibility_lazy_ambient_occlusion.h"
#include "visibility_lazy_shadow.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
#define LAZY_CHECK(condition) if (!(condition)) { errorMessage = std::string("line ") + std::to_string(__LINE__) + ": " #condition; return false; }

    typedef std::vector<MathVector3d> Points;

    /* A scene: its meshes, the prepared set, and its triangles as triples of points. */
    struct LazyScene
    {
        std::unique_ptr<HelperTriangleMeshContainer> container;
        std::unique_ptr<GeometryOccluderSet> set;
        Points triangles;

        void prepare()
        {
            set.reset(DemoHelper::createOccluderSet(container.get()));
            for (size_t id : container->getGeometryIds())
            {
                std::unique_ptr<GeometryDiscreteMeshDescription> mesh(container->createTriangleMeshDescription(id));
                for (size_t f = 0; f < mesh->faceCount; f++)
                    for (int i : mesh->getIndices(f))
                        triangles.push_back(MathVector3d(mesh->vertexArray[3 * i], mesh->vertexArray[3 * i + 1], mesh->vertexArray[3 * i + 2]));
            }
        }

        void setTriangles(const std::vector<float>& someVertices)
        {
            std::vector<int> indices;
            for (size_t i = 0; i < someVertices.size() / 3; i++)
                indices.push_back(int(i));
            container.reset(new HelperTriangleMeshContainer());
            container->add(new HelperTriangleMesh(someVertices, indices));
            prepare();
        }
    };

    std::vector<float> createRandomTriangles(int aCount, unsigned aSeed, double aSize, double aHeight)
    {
        std::mt19937 generator(aSeed);
        std::uniform_real_distribution<double> uniform(-1.0, 1.0);
        std::vector<float> vertices;
        for (int t = 0; t < aCount; t++)
        {
            const MathVector3d center(uniform(generator), uniform(generator), 0.05 + 0.5 * aHeight * (1.0 + uniform(generator)));
            for (int k = 0; k < 3; k++)
                for (double c : { center.x, center.y, center.z })
                    vertices.push_back(float(c + aSize * uniform(generator)));
        }
        return vertices;
    }

    /* The parts of aPolygon out of the triangle seen from x: without a tree, one cut after the other. Behind the triangle
    only, unless aLines (a polygon of directions: every direction meeting it is blocked). */
    void subtractTriangle(const MathVector3d& x, const MathVector3d* aTriangle, bool aLines, std::vector<Points>& someFragments)
    {
        MathVector3d normal = MathVector3d::cross(aTriangle[1] - aTriangle[0], aTriangle[2] - aTriangle[0]);
        const double distance = normal.dot(aTriangle[0] - x);
        if (std::fabs(distance) < 1e-9 * normal.getNorm())
            return;
        std::vector<MathLineHalfSpace> planes;   // inside where the form is negative
        const double side = distance > 0.0 ? 1.0 : -1.0;
        if (!aLines)
        {
            MathLineHalfSpace beyond;
            beyond.gradient = normal * -side;
            beyond.constant = normal.dot(aTriangle[0]) * side;
            planes.push_back(beyond);
        }
        for (int e = 0; e < 3; e++)
        {
            MathLineHalfSpace h;
            h.gradient = MathVector3d::cross(aTriangle[e] - x, aTriangle[(e + 1) % 3] - x) * -side;
            h.constant = aLines ? 0.0 : -h.gradient.dot(x);
            planes.push_back(h);
        }
        std::vector<Points> kept;
        for (Points& fragment : someFragments)
        {
            Points inside = fragment, negative, positive;
            std::vector<Points> outside;
            for (const MathLineHalfSpace& h : planes)
            {
                if (inside.empty())
                    break;
                double lowest = 1e300, highest = -1e300;
                for (const MathVector3d& p : inside)
                {
                    lowest = std::min(lowest, h.evaluate(p));
                    highest = std::max(highest, h.evaluate(p));
                }
                if (highest <= 0.0)
                    continue;
                if (lowest >= 0.0)
                {
                    outside.push_back(inside);
                    inside.clear();
                    break;
                }
                MathLineForms::split(inside, h, negative, positive);
                if (!positive.empty())
                    outside.push_back(positive);
                inside = negative;
            }
            if (inside.empty())
                kept.push_back(fragment);   // untouched: not cut
            else
                kept.insert(kept.end(), outside.begin(), outside.end());
        }
        someFragments.swap(kept);
    }

    bool isBlocked(const LazyScene& aScene, const MathVector3d& x, const MathVector3d& d, double& aDistance)
    {
        aDistance = 1e300;
        for (size_t t = 0; t + 2 < aScene.triangles.size(); t += 3)
        {
            const MathVector3d* v = aScene.triangles.data() + t;
            const MathVector3d normal = MathVector3d::cross(v[1] - v[0], v[2] - v[0]);
            const double along = normal.dot(d);
            if (along == 0.0)
                continue;
            const double s = normal.dot(v[0] - x) / along;
            if (!(s > 1e-9) || s >= aDistance)
                continue;
            const MathVector3d p = x + d * s;
            bool inside = true;
            for (int e = 0; e < 3 && inside; e++)
                inside = MathVector3d::cross(v[(e + 1) % 3] - v[e], p - v[e]).dot(normal) >= 0.0;
            if (inside)
                aDistance = s;
        }
        return aDistance < 1e299;
    }

    bool checkShadow(const std::string& aName, LazyScene& aScene, const Points& aLight, double aSize, std::string& errorMessage)
    {
        const MathVector3d up(0, 0, 1);
        const Points surface{ MathVector3d(-aSize, -aSize, 0), MathVector3d(aSize, -aSize, 0), MathVector3d(aSize, aSize, 0), MathVector3d(-aSize, aSize, 0) };
        VisibilityLazyShadow shadow, other, small;
        shadow.reset(*aScene.set, aLight, surface, up, 1);
        other.reset(*aScene.set, aLight, surface, up, 12345);
        small.reset(*aScene.set, aLight, surface, up, 7);
        small.getTree().setNodeBudget(50);
        std::mt19937 generator(3);
        std::uniform_real_distribution<double> uniform(-1.0, 1.0);
        const int points = 200;
        int penumbra = 0;
        double worst = 0.0, worstRays = 0.0;
        for (int k = 0; k < points; k++)
        {
            const MathVector3d x(aSize * uniform(generator), aSize * uniform(generator), 0.0);
            const VisibilitySplitTree::Lighting lighting = shadow.light(x, up);
            Points front = shadow.getLight();
            std::vector<Points> fragments{ front };
            for (size_t t = 0; t + 2 < aScene.triangles.size(); t += 3)
                subtractTriangle(x, aScene.triangles.data() + t, false, fragments);
            double expected = 0.0;
            for (const Points& fragment : fragments)
                expected += MathLineForms::getIrradiance(x, up, fragment);
            const double whole = lighting.unoccluded;
            worst = std::max(worst, std::fabs(lighting.visible - expected) / whole);
            worst = std::max(worst, std::fabs(other.light(x, up).visible - expected) / whole);
            worst = std::max(worst, std::fabs(small.light(x, up).visible - expected) / whole);
            penumbra += expected > 0.01 * whole && expected < 0.99 * whole ? 1 : 0;
            if (k < 20 && front.size() == 4)
            {
                // the reference itself, against rays to a grid of the light (a parallelogram)
                double seen = 0.0, all = 0.0, distance = 0.0;
                const MathVector3d normal = MathVector3d::cross(front[1] - front[0], front[3] - front[0]);
                for (int i = 0; i < 80; i++)
                {
                    for (int j = 0; j < 80; j++)
                    {
                        const MathVector3d d = front[0] + (front[1] - front[0]) * ((i + 0.5) / 80) + (front[3] - front[0]) * ((j + 0.5) / 80) - x;
                        const double part = up.dot(d) * std::fabs(normal.dot(d)) / (d.dot(d) * d.dot(d));
                        all += part;
                        seen += isBlocked(aScene, x, d, distance) && distance < 1.0 ? 0.0 : part;
                    }
                }
                worstRays = std::max(worstRays, std::fabs(expected / whole - seen / all));
            }
        }
        const VisibilityLazyTree::Statistics& s = shadow.getTree().getStatistics();
        std::cout << "  " << aName << ": " << penumbra << " of " << points << " points in the penumbra, error " << worst << " (rays against the reference: " << worstRays << "), "
            << s.occluders << " occluders, " << s.nodes << " nodes, " << s.visited / s.queries << " visited per point; restarts of the small tree: " << small.getTree().getStatistics().restarts << std::endl;
        LAZY_CHECK(penumbra >= 5);
        LAZY_CHECK(worst < 1e-8);
        LAZY_CHECK(worstRays < 0.03);
        return true;
    }

    bool runShadow(std::string& errorMessage)
    {
        const Points light{ MathVector3d(-0.3, -0.3, 1.5), MathVector3d(-0.3, 0.3, 1.5), MathVector3d(0.3, 0.3, 1.5), MathVector3d(0.3, -0.3, 1.5) };
        for (const char* name : { "single_triangle_01", "degenerate_occlusion_fusion", "degenerate_cracked_cubes", "degenerate_cube_grid", "noisy_cube" })
        {
            DemoConfiguration c = DemoConfiguration::defaultsFor(DemoConfiguration::SCENE_RENDERING);
            c.occluders = name;
            c.occluderHeight = 0.05f;
            LazyScene scene;
            scene.container.reset(DemoHelper::createLightingScene(c));
            LAZY_CHECK(scene.container != nullptr);
            // the layout centers the scene: put its lowest point above the ground
            float lowest = 0, highest = 0;
            DemoHelper::getHeightRange(scene.container.get(), lowest, highest);
            for (HelperTriangleMesh* mesh : scene.container->getMeshArray())
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(0, 0, 0.05f - lowest));
            scene.prepare();
            Points above = light;
            for (MathVector3d& p : above)
                p.z = 0.05 + (highest - lowest) + 0.8;
            if (!checkShadow(name, scene, above, name == std::string("single_triangle_01") ? 0.35 : 1.0, errorMessage))
                return false;
        }
        {
            LazyScene scene;   // upright triangles whose planes cut the light: crossed in both directions
            scene.setTriangles({ 0, -0.5f, 0.3f, 0, 0.5f, 0.3f, 0, 0, 1.2f, -0.4f, 0.05f, 0.2f, 0.4f, 0.0f, 0.2f, 0.1f, 0.02f, 0.9f });
            if (!checkShadow("planes cutting the light", scene, light, 1.0, errorMessage))
                return false;
        }
        {
            LazyScene scene;   // touching the ground, through it, on it, through the light plane, and above it
            scene.setTriangles({ 0, -0.5f, 0, 0.1f, 0.5f, 0, 0, 0, 0.8f, -0.5f, -0.5f, -0.4f, -0.2f, 0.4f, -0.3f, -0.4f, 0.1f, 0.7f, 0.2f, 0.2f, 0, 0.6f, 0.2f, 0, 0.4f, 0.6f, 0,
                0.1f, 0.1f, 1.0f, 0.4f, 0.2f, 2.0f, 0.3f, -0.4f, 1.9f, -0.5f, -0.5f, 1.7f, 0.5f, -0.5f, 1.7f, 0, 0.5f, 1.7f });
            if (!checkShadow("across the ground and the light plane", scene, light, 1.0, errorMessage))
                return false;
        }
        LazyScene scene;
        scene.setTriangles(createRandomTriangles(150, 11, 0.25, 1.2));
        if (!checkShadow("150 random triangles", scene, light, 1.0, errorMessage)
            || !checkShadow("segment light", scene, { MathVector3d(-0.4, 0.1, 1.5), MathVector3d(0.4, -0.2, 1.8) }, 1.0, errorMessage)
            || !checkShadow("light through the ground", scene, { MathVector3d(1.6, -0.5, -0.5), MathVector3d(1.6, 0.5, -0.5), MathVector3d(1.8, 0.5, 1.0), MathVector3d(1.8, -0.5, 1.0) }, 1.0, errorMessage))
            return false;
        return true;
    }

    bool runAmbientOcclusion(std::string& errorMessage)
    {
        const MathVector3d up(0, 0, 1);
        const Points surface{ MathVector3d(-0.5, -0.5, 0), MathVector3d(0.5, -0.5, 0), MathVector3d(0.5, 0.5, 0), MathVector3d(-0.5, 0.5, 0) };
        std::mt19937 generator(5);
        std::uniform_real_distribution<double> uniform(0.0, 1.0);
        {
            // a wide ceiling at the height h: 1 - (h / r)^2; with the falloff, its mean over s, the radius s^2 r
            LazyScene ceiling;
            const float h = 0.3f, w = 5.0f;
            ceiling.setTriangles({ -w, -w, h, w, -w, h, w, w, h, -w, -w, h, w, w, h, -w, w, h });
            double worst = 0.0, worstFalloff = 0.0;
            for (double radius : { 0.25, 0.35, 0.8, 2.0 })
            {
                const double a = double(h) / radius;
                const double s0 = std::sqrt(a);
                const double plain = a < 1.0 ? 1.0 - a * a : 0.0;
                const double falloff = a < 1.0 ? (1.0 - s0) - a * a * (1.0 / (s0 * s0 * s0) - 1.0) / 3.0 : 0.0;
                VisibilityLazyAmbientOcclusion hard, soft;
                hard.reset(*ceiling.set, surface, up, radius, false);
                soft.reset(*ceiling.set, surface, up, radius, true);
                for (int k = 0; k < 50; k++)
                {
                    const MathVector3d x(uniform(generator) - 0.5, uniform(generator) - 0.5, 0.0);
                    worst = std::max(worst, std::fabs(hard.getOcclusion(x) - plain));
                    worstFalloff = std::max(worstFalloff, std::fabs(soft.getOcclusion(x) - falloff));
                }
            }
            std::cout << "  ceiling: error " << worst << ", with the falloff " << worstFalloff << std::endl;
            LAZY_CHECK(worst < 1e-9);
            LAZY_CHECK(worstFalloff < 1e-3);
        }
        for (int variant = 0; variant < 2; variant++)
        {
            // random triangles, many through one another and some through the surface, against stratified cosine weighted rays
            LazyScene scene;
            scene.setTriangles(createRandomTriangles(variant == 0 ? 60 : 250, 17u + unsigned(variant), variant == 0 ? 0.4 : 0.15, 0.8));
            for (double radius : { 0.3, 0.7 })
            {
                VisibilityLazyAmbientOcclusion hard, soft, hardOther, softOther;
                hard.reset(*scene.set, surface, up, radius, false, 1);
                soft.reset(*scene.set, surface, up, radius, true, 1);
                hardOther.reset(*scene.set, surface, up, radius, false, 99);
                softOther.reset(*scene.set, surface, up, radius, true, 99);
                hardOther.getTree().setNodeBudget(200);
                const int side = 100, points = 25;
                double mean = 0.0, worst = 0.0, worstSoft = 0.0, worstSeed = 0.0, worstSeedSoft = 0.0;
                for (int k = 0; k < points; k++)
                {
                    const MathVector3d x(uniform(generator) - 0.5, uniform(generator) - 0.5, 0.0);
                    double blocked = 0.0, weighted = 0.0;
                    for (int i = 0; i < side; i++)
                    {
                        for (int j = 0; j < side; j++)
                        {
                            const double r = std::sqrt((i + uniform(generator)) / side), a = 2.0 * M_PI * (j + uniform(generator)) / side;
                            double t = 0.0;
                            if (isBlocked(scene, x, MathVector3d(r * std::cos(a), r * std::sin(a), std::sqrt(std::max(0.0, 1.0 - r * r))), t) && t < radius)
                            {
                                blocked += 1.0;
                                weighted += 1.0 - std::sqrt(t / radius);
                            }
                        }
                    }
                    const double exact = hard.getOcclusion(x), exactSoft = soft.getOcclusion(x);
                    mean += exact / points;
                    worst = std::max(worst, std::fabs(exact - blocked / (side * side)));
                    worstSoft = std::max(worstSoft, std::fabs(exactSoft - weighted / (side * side)));
                    worstSeed = std::max(worstSeed, std::fabs(exact - hardOther.getOcclusion(x)));
                    worstSeedSoft = std::max(worstSeedSoft, std::fabs(exactSoft - softOther.getOcclusion(x)));
                }
                std::cout << "  " << scene.triangles.size() / 3 << " triangles, radius " << radius << ": mean occlusion " << mean << ", against rays " << worst << ", falloff " << worstSoft
                    << "; between two seeds " << worstSeed << ", falloff " << worstSeedSoft << "; " << hard.getTree().getStatistics().nodes << " nodes, falloff " << soft.getTree().getStatistics().nodes << std::endl;
                LAZY_CHECK(mean > 0.05 && mean < 0.95);
                LAZY_CHECK(worst < 0.012 && worstSoft < 0.012);
                LAZY_CHECK(worstSeed < 1e-8);
                LAZY_CHECK(worstSeedSoft < 1e-3);
            }
        }
        return true;
    }

    void bake(std::shared_ptr<DemoBakedScene> aScene, DemoSceneBaker::Job aJob, size_t aRecords)
    {
        DemoSceneBaker baker;
        aJob.maximumRecords = aRecords;
        baker.start(aScene, aJob);
        while (baker.isRunning())
        {
            baker.poll();
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
        }
    }

    /* The openness of x through the trees of a side of a patch; false when one of them is missing. */
    bool getOpenness(const DemoBakedScene& aScene, size_t aPatch, size_t aSide, const MathVector3d& x, const MathVector3d& n, double& anOpenness, double& anUndecided)
    {
        anOpenness = anUndecided = 0.0;
        for (size_t light = 0; light < aScene.getLightCount(aPatch); light++)
        {
            const DemoBakeEntry entry = aScene.getEntry(light, aPatch, aSide);
            if (entry.status != DemoBakeStatus::TREE || entry.tree == nullptr)
                return false;
            const VisibilitySplitTree::Lighting lighting = entry.tree->light(x, n);
            anOpenness += lighting.visible;
            anUndecided += lighting.undecided;
        }
        return true;
    }

    /* The bake of the ambient occlusion: its trees against rays stopped at the box, and against the lazy tree in it. */
    bool runAmbientOcclusionBake(std::string& errorMessage)
    {
        LazyScene scene;
        scene.setTriangles({
            0.2f, 0.3f, 0.15f, 0.7f, 0.25f, 0.2f, 0.45f, 0.7f, 0.3f,        // slanted, above the ground
            0.1f, 0.8f, 0.0f, 0.5f, 0.9f, 0.0f, 0.3f, 0.85f, 0.35f,         // standing on it
            0.75f, 0.1f, -0.1f, 0.8f, 0.6f, 0.05f, 0.95f, 0.35f, 0.25f });  // through it
        const double radius = 0.3;
        std::shared_ptr<DemoSceneTriangles> triangles = std::make_shared<DemoSceneTriangles>();
        triangles->build(*scene.container);
        std::vector<DemoReceiverPatch> patches;
        DemoPerTriangleGrouping().build(*triangles, patches);
        DemoReceiverPatch ground;
        LAZY_CHECK(DemoReceiverGrouping::makePatch({ MathVector3d(0, 0, 0), MathVector3d(1, 0, 0), MathVector3d(1, 1, 0), MathVector3d(0, 1, 0) }, ground));
        ground.ground = ground.oneSided = true;
        patches.push_back(ground);

        const std::string folder = (std::filesystem::temp_directory_path() / "visilib_ambient_bake_test").string();
        std::filesystem::create_directories(folder);
        VisibilityExactQueryConfiguration config;
        config.solverType = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
        DemoSceneBaker::Job job;
        job.config = DemoSceneBaker::makeConfiguration(config);
        job.triangles = triangles;
        job.ambientOcclusion = true;
        job.radius = radius;
        job.threads = 8;

        // the five faces whole, and cut into tiles; the latter stopped and resumed, between two tiles of one patch
        std::shared_ptr<DemoBakedScene> scenes[2];
        for (int split = 0; split < 2; split++)
        {
            job.hemisphereEdge = split == 0 ? 0.0 : 0.6;
            job.path = folder + (split == 0 ? "/whole.vbake" : "/split.vbake");
            std::filesystem::remove(job.path);
            std::vector<size_t> counts;
            for (const DemoReceiverPatch& patch : patches)
            {
                for (size_t side : { DemoBakedScene::FRONT, DemoBakedScene::BACK })
                    LAZY_CHECK(DemoSceneBaker::getAmbientTiles(patch, side, radius, job.hemisphereEdge).size() == size_t(DemoSceneBaker::getAmbientTileCount(patch, radius, job.hemisphereEdge)));
                counts.push_back(size_t(DemoSceneBaker::getAmbientTileCount(patch, radius, job.hemisphereEdge)));
            }
            LAZY_CHECK(split == 0 ? counts[0] == 5 : counts[0] > 5);
            auto open = [&](DemoBakeFile::OpenResult& aResult)
            {
                std::shared_ptr<DemoBakedScene> baked = std::make_shared<DemoBakedScene>();
                baked->setPatches(patches, triangles->size(), counts);
                job.hash = DemoSceneBaker::computeHash(*triangles, *baked, job);
                std::string message;
                aResult = DemoBakeFile::open(job.path, job.hash, *baked, false, message);
                return baked;
            };
            DemoBakeFile::OpenResult opened = DemoBakeFile::STALE;
            const auto start = std::chrono::steady_clock::now();
            std::shared_ptr<DemoBakedScene> baked = open(opened);
            LAZY_CHECK(opened == DemoBakeFile::CREATED);
            if (split == 1)
            {
                bake(baked, job, 7);
                LAZY_CHECK(baked->getCounts(DemoBakedScene::cAllLights).getDone() == 7);
                baked = open(opened);
                LAZY_CHECK(opened == DemoBakeFile::RESUMED && baked->getCounts(DemoBakedScene::cAllLights).getDone() == 7);
            }
            bake(baked, job, 0);
            baked = open(opened);   // as written
            const DemoBakedScene::Counts total = baked->getCounts(DemoBakedScene::cAllLights);
            std::cout << "  " << (split == 0 ? "whole faces" : "faces in tiles") << ": " << total.getDone() << " of " << total.total << " queries, " << total.trees << " trees, " << total.unlit << " unlit, "
                << total.failed << " failed, in " << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << " s" << std::endl;
            LAZY_CHECK(opened == DemoBakeFile::RESUMED && total.getDone() == total.total && total.failed == 0 && total.timedOut == 0);
            LAZY_CHECK(total.unlit == counts.back());   // the back of the ground
            LAZY_CHECK(baked->getStatus(0, DemoBakedScene::BACK) == DemoBakeStatus::TREE && baked->getStatus(patches.size() - 1, DemoBakedScene::BACK) == DemoBakeStatus::UNLIT);
            scenes[split] = baked;
        }

        std::mt19937 generator(9);
        std::uniform_real_distribution<double> uniform(0.0, 1.0);
        double worstLazy = 0.0, worstSplit = 0.0, worstRays = 0.0, darkest = 1.0, undecided = 0.0;
        size_t points = 0, exact = 0;
        for (size_t p = 0; p < patches.size(); p++)
        {
            for (size_t side = 0; side < (patches[p].oneSided ? 1u : 2u); side++)
            {
                const MathVector3d n = patches[p].normal * (side == DemoBakedScene::BACK ? -1.0 : 1.0);
                const Points& polygon = patches[p].polygon;
                // the planes of the box, and that of the patch
                std::vector<MathPlane3d> planes{ MathPlane3d(n, -n.dot(polygon[0])) };
                for (const Points& tile : DemoSceneBaker::getAmbientTiles(patches[p], side, radius, 0.0))
                {
                    MathVector3d inward = MathVector3d::cross(tile[1] - tile[0], tile[2] - tile[0]);
                    inward = inward * (1.0 / inward.getNorm());
                    planes.push_back(MathPlane3d(inward, -inward.dot(tile[0])));
                }
                VisibilityLazyAmbientOcclusion lazy;
                lazy.resetInRegion(*scene.set, polygon, n, planes);
                MathVector3d u, v;
                DemoReceiverGrouping::getBasis(n, u, v);
                for (int k = 0; k < (patches[p].ground ? 60 : 15); k++)
                {
                    const size_t t = 1 + size_t(k) % (polygon.size() - 2);
                    double a = uniform(generator), b = uniform(generator);
                    if (a + b > 1.0)
                    {
                        a = 1.0 - a;
                        b = 1.0 - b;
                    }
                    const MathVector3d x = polygon[0] + (polygon[t] - polygon[0]) * a + (polygon[t + 1] - polygon[0]) * b;
                    double open[2] = { 0.0, 0.0 }, left[2] = { 0.0, 0.0 };
                    LAZY_CHECK(getOpenness(*scenes[0], p, side, x, n, open[0], left[0]) && getOpenness(*scenes[1], p, side, x, n, open[1], left[1]));
                    const double expected = 1.0 - lazy.getOcclusion(x);
                    worstLazy = std::max(worstLazy, std::fabs(open[0] - expected));
                    worstSplit = std::max(worstSplit, std::fabs(open[0] - open[1]));
                    undecided = std::max(undecided, std::max(left[0], left[1]));
                    darkest = std::min(darkest, expected);
                    points++;
                    exact += std::max(std::fabs(open[0] - expected), std::fabs(open[1] - expected)) < 1e-6 ? 1 : 0;
                    if (k % 5 != 0)
                        continue;
                    const int strata = 80;
                    int free = 0;
                    for (int i = 0; i < strata; i++)
                    {
                        for (int j = 0; j < strata; j++)
                        {
                            const double r = std::sqrt((i + uniform(generator)) / strata), angle = 2.0 * M_PI * (j + uniform(generator)) / strata;
                            const MathVector3d d = u * (r * std::cos(angle)) + v * (r * std::sin(angle)) + n * std::sqrt(std::max(0.0, 1.0 - r * r));
                            double end = 1e300, distance = 0.0;
                            for (size_t q = 1; q < planes.size(); q++)
                                if (planes[q].mNormal.dot(d) < 0.0)
                                    end = std::min(end, -planes[q].dot(x) / planes[q].mNormal.dot(d));
                            free += isBlocked(scene, x, d, distance) && distance < end ? 0 : 1;
                        }
                    }
                    worstRays = std::max(worstRays, std::fabs(expected - double(free) / (strata * strata)));
                }
            }
        }
        std::cout << "  " << points << " points, the darkest " << darkest << ": trees against the lazy tree in the box " << worstLazy << ", against rays " << worstRays
            << ", whole faces against tiles " << worstSplit << ", undecided " << undecided << "; the three within 1e-6 at " << exact << " points" << std::endl;
        LAZY_CHECK(darkest < 0.7);
        /* The trees and the lazy tree are the same function, and agree to the rounding at most points. At the others, one
        of the two bakes is off by up to 1e-3 where the other agrees with the lazy tree: an exact query loses a thin cell,
        and another one when the solver or the precision changes (see the known issues of visilib.md). */
        LAZY_CHECK(exact >= points * 4 / 5);
        LAZY_CHECK(worstLazy < 2e-3);
        LAZY_CHECK(worstSplit < 2e-3);
        LAZY_CHECK(worstRays < 0.02);
        std::filesystem::remove_all(folder);
        return true;
    }
}

bool AmbientOcclusionBakeTest(std::string& errorMessage)
{
    return runAmbientOcclusionBake(errorMessage);
}

bool LazyShadowTest(std::string& errorMessage)
{
    return runShadow(errorMessage);
}

bool LazyAmbientOcclusionTest(std::string& errorMessage)
{
    return runAmbientOcclusion(errorMessage);
}
