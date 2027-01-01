/*
Visilib, an open source library for exact visibility computation.
Copyright(C) 2020 by Denis Haumont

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

/* The scene rendering mode of the demo (see complete_scene.md): the grouping of the scene triangles into receivers, the
bake of their split trees, its file, and the resume of an interrupted bake. */

#include <algorithm>
#include <array>
#include <chrono>
#include <cstring>
#include <iterator>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>

#include "../demo/demo_helper.h"
#include "../demo/demo_scene_receivers.h"
#include "../demo/demo_bake_file.h"
#include "../demo/demo_scene_baker.h"
#include "../demo/demo_raytracer.h"
#include "../demo/demo_scene_setup.h"
#include "helper_synthetic_mesh_builder.h"
#include "test_definition.h"
#include "math_line_halfspace.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
#define SCENE_CHECK(condition) if (!(condition)) { errorMessage = std::string("line ") + std::to_string(__LINE__) + ": " #condition; return false; }

    /* A box between two corners, its triangles facing out (as in test_solvers.cpp). */
    HelperTriangleMesh* createSceneBox(float x0, float y0, float z0, float x1, float y1, float z1)
    {
        const std::vector<float> vertices = { x0, y0, z0, x1, y0, z0, x1, y1, z0, x0, y1, z0, x0, y0, z1, x1, y0, z1, x1, y1, z1, x0, y1, z1 };
        const std::vector<int> triangles = { 0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4, 2, 3, 7, 2, 7, 6, 1, 2, 6, 1, 6, 5, 0, 4, 7, 0, 7, 3 };
        return new HelperTriangleMesh(vertices, triangles);
    }

    /* Every triangle in exactly one patch; each patch convex, counterclockwise about its normal, its triangles in its
    plane, facing its way, and inside it. */
    bool checkPatches(const DemoSceneTriangles& someTriangles, const std::vector<DemoReceiverPatch>& somePatches, std::string& errorMessage)
    {
        std::vector<int> owner(someTriangles.size(), -1);
        // the grouping joins faces in a plane to a share of the scene size (float input): the checks use that scale
        GeometryAABBd box;
        for (const DemoSceneTriangle& t : someTriangles.getTriangles())
        {
            for (const MathVector3d& v : t.vertices)
            {
                box.grow(v);
            }
        }
        const double sceneSize = box.getDiagonal();
        for (size_t p = 0; p < somePatches.size(); p++)
        {
            const DemoReceiverPatch& patch = somePatches[p];
            const std::vector<MathVector3d>& polygon = patch.polygon;
            SCENE_CHECK(polygon.size() >= 3 && std::fabs(patch.normal.getNorm() - 1.0) < 1e-9);
            double size = 0.0;
            for (size_t i = 0; i < polygon.size(); i++)
                size = std::max(size, (polygon[(i + 1) % polygon.size()] - polygon[i]).getNorm());
            for (size_t i = 0; i < polygon.size(); i++)
            {
                const MathVector3d& a = polygon[i];
                const MathVector3d& b = polygon[(i + 1) % polygon.size()];
                const MathVector3d& c = polygon[(i + 2) % polygon.size()];
                SCENE_CHECK(MathVector3d::cross(b - a, c - b).dot(patch.normal) > 0.0);
            }
            for (size_t t : patch.triangles)
            {
                SCENE_CHECK(t < someTriangles.size() && owner[t] == -1);
                owner[t] = int(p);
                const DemoSceneTriangle& triangle = someTriangles[t];
                SCENE_CHECK(triangle.getAreaNormal().dot(patch.normal) > 0.0);
                for (const MathVector3d& v : triangle.vertices)
                {
                    SCENE_CHECK(std::fabs((v - polygon[0]).dot(patch.normal)) < 1e-5 * std::max(size, sceneSize));
                    for (size_t i = 0; i < polygon.size(); i++)
                    {
                        const MathVector3d& a = polygon[i];
                        const MathVector3d& b = polygon[(i + 1) % polygon.size()];
                        SCENE_CHECK(MathVector3d::cross(b - a, v - a).dot(patch.normal) > -1e-5 * size * std::max(size, sceneSize));
                    }
                }
            }
        }
        for (size_t t = 0; t < someTriangles.size(); t++)
        {
            const double area = 0.5 * someTriangles[t].getAreaNormal().getNorm();
            SCENE_CHECK(owner[t] >= 0 || !(area > 1e-12));
        }
        return true;
    }

    /* The preview of the edit mode of the occluders (DemoHelper::computeOccluderPreview): the occluders built with
    one transform, through the matrix, are those built with the other, in both layouts, the lighting layout setting
    them on the ground at the height asked. */
    bool checkOccluderPreview(std::string& errorMessage)
    {
        for (DemoConfiguration::Mode mode : { DemoConfiguration::SCENE_RENDERING, DemoConfiguration::REGION_VISIBILITY })
        {
            DemoConfiguration committed = DemoConfiguration::defaultsFor(mode);
            committed.occluders = "cubes_and_grid";
            committed.occluderScaling = 0.7f;
            committed.occluderRotationX = float(M_PI_4);
            committed.occluderHeight = 0.5f;
            const bool lighting = committed.isLightingLayout();
            float lift = 0.0f;
            std::unique_ptr<HelperTriangleMeshContainer> built(lighting ? DemoHelper::createLightingScene(committed, &lift) : DemoHelper::createRegionScene(committed));
            SCENE_CHECK(built != nullptr);
            const struct { float scaling, x, y, z, height; } edits[] = {
                { 0.7f, float(M_PI_4), 0.0f, 0.0f, 0.5f }, { 1.3f, 0.0f, float(M_PI_2), 0.0f, 0.0f },
                { 2.0f, float(-M_PI_4), float(M_PI), float(3 * M_PI_4), 1.5f }, { 0.2f, 0.0f, 0.0f, float(M_PI_2), 0.25f } };
            for (const auto& e : edits)
            {
                DemoConfiguration edited = committed;
                edited.occluderScaling = e.scaling;
                edited.occluderRotationX = e.x;
                edited.occluderRotationY = e.y;
                edited.occluderRotationZ = e.z;
                edited.occluderHeight = e.height;
                const MathMatrix4f preview = DemoHelper::computeOccluderPreview(committed, edited, lift, built.get());
                std::unique_ptr<HelperTriangleMeshContainer> expected(lighting ? DemoHelper::createLightingScene(edited) : DemoHelper::createRegionScene(edited));
                SCENE_CHECK(expected != nullptr && expected->getMeshArray().size() == built->getMeshArray().size());
                float extent = 1.0f;
                for (const HelperTriangleMesh* mesh : expected->getMeshArray())
                    for (const MathVector3f& p : mesh->getVertices())
                        extent = std::max(extent, std::max(std::fabs(p.x), std::max(std::fabs(p.y), std::fabs(p.z))));
                float worst = 0.0f;
                for (size_t m = 0; m < built->getMeshArray().size(); m++)
                {
                    const std::vector<MathVector3f>& from = built->getMeshArray()[m]->getVertices();
                    const std::vector<MathVector3f>& to = expected->getMeshArray()[m]->getVertices();
                    SCENE_CHECK(from.size() == to.size());
                    for (size_t v = 0; v < from.size(); v++)
                        worst = std::max(worst, (preview.multiply(from[v]) - to[v]).getNorm());
                }
                SCENE_CHECK(worst <= 1e-4f * extent);
            }
        }
        return true;
    }

    /* Whether the edges of a mesh are met once each way, and its volume positive, the plain way: the reference of
    DemoSceneTriangles::isClosedOutward. */
    bool isClosedOutwardReference(const HelperTriangleMesh& aMesh)
    {
        const std::vector<int>& indices = aMesh.getIndices();
        const std::vector<MathVector3f>& vertices = aMesh.getVertices();
        std::map<std::pair<int, int>, int> edges;
        double volume = 0.0;
        for (size_t f = 0; 3 * f + 2 < indices.size(); f++)
        {
            MathVector3d p[3];
            for (size_t k = 0; k < 3; k++)
            {
                const MathVector3f& v = vertices[size_t(indices[3 * f + k])];
                p[k] = MathVector3d(v.x, v.y, v.z);
                edges[std::make_pair(indices[3 * f + k], indices[3 * f + (k + 1) % 3])]++;
            }
            volume += p[0].dot(MathVector3d::cross(p[1], p[2]));
        }
        for (const auto& edge : edges)
        {
            const auto reverse = edges.find(std::make_pair(edge.first.second, edge.first.first));
            if (edge.second != 1 || reverse == edges.end() || reverse->second != 1)
                return false;
        }
        return !edges.empty() && volume > 0.0;
    }

    /* The closed meshes told from the others, by the edges alone: a box, and the box with a defect. A bipyramid of many
    sides too, whose two apexes have all the edges: its patches are its triangles, found without a search of them all. */
    bool checkClosedMeshes(std::string& errorMessage)
    {
        const std::vector<float> corners = { 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1 };
        const std::vector<int> box = { 0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4, 1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6, 3, 0, 4, 3, 4, 7 };
        std::vector<std::vector<int>> cases(7, box);
        cases[1].resize(33);                                      // a hole
        std::swap(cases[2][0], cases[2][1]);                      // a triangle turned over
        cases[3].insert(cases[3].end(), { 0, 2, 1 });             // a triangle twice
        for (size_t f = 0; f < 12; f++)
            std::swap(cases[4][3 * f], cases[4][3 * f + 1]);      // wound inward
        cases[5].insert(cases[5].end(), { 0, 0, 6 });             // a degenerate triangle, its edge 0 6 met once each way
        cases[6].insert(cases[6].end(), { 0, 0, 1 });             // the same on an edge of the box
        const bool expected[7] = { true, false, false, false, false, true, false };
        for (size_t i = 0; i < cases.size(); i++)
        {
            HelperTriangleMeshContainer container;
            container.add(new HelperTriangleMesh(corners, cases[i]));
            DemoSceneTriangles triangles;
            triangles.build(container);
            SCENE_CHECK(isClosedOutwardReference(*container.getMeshArray()[0]) == expected[i]);
            SCENE_CHECK(triangles.isClosedOutward(0) == expected[i]);
        }

        const int sides = 50000;
        std::vector<float> vertices = { 0, 0, -1, 0, 0, 1 };
        std::vector<int> indices;
        for (int i = 0; i < sides; i++)
        {
            const double angle = 2.0 * 3.14159265358979323846 * i / sides;
            vertices.insert(vertices.end(), { float(100.0 * std::cos(angle)), float(100.0 * std::sin(angle)), 0.0f });
            const int a = 2 + i, b = 2 + (i + 1) % sides;
            indices.insert(indices.end(), { 1, a, b, 0, b, a });
        }
        HelperTriangleMeshContainer container;
        container.add(new HelperTriangleMesh(vertices, indices));
        DemoSceneTriangles triangles;
        triangles.build(container);
        SCENE_CHECK(triangles.isClosedOutward(0));
        std::vector<DemoReceiverPatch> patches;
        DemoPlanarPatchGrouping().build(triangles, patches);
        std::vector<int> taken(triangles.size(), 0);
        for (const DemoReceiverPatch& patch : patches)
            for (size_t t : patch.triangles)
                taken[t]++;
        SCENE_CHECK(std::count(taken.begin(), taken.end(), 1) == std::ptrdiff_t(taken.size()));
        return true;
    }

    bool checkGroupings(std::string& errorMessage)
    {
        static_assert(std::is_nothrow_move_constructible<DemoReceiverPatch>::value, "a vector of patches that grows must move them, not copy them");
        /* The noise of the noisy scenes is the one of their file (see DemoAssetGenerator): the same on every run. */
        for (const std::string scene : { "simple_cube", "noisy_cube", "cubes_and_grid", "noisy_sphere" })
        {
            DemoConfiguration configuration = DemoConfiguration::defaultsFor(DemoConfiguration::SCENE_RENDERING);
            configuration.occluders = scene;
            HelperTriangleMeshContainer* container = DemoHelper::createLightingScene(configuration);
            if (container == nullptr)
            {
                errorMessage = scene + ": the occluders do not read";
                return false;
            }
            DemoSceneTriangles triangles;
            triangles.build(*container);
            for (size_t mesh = 0; mesh < container->getMeshArray().size(); mesh++)
            {
                if (triangles.isClosedOutward(mesh) != isClosedOutwardReference(*container->getMeshArray()[mesh]))
                {
                    errorMessage = scene + ": a closed mesh taken for an open one, or the reverse";
                    delete container;
                    return false;
                }
            }
            size_t counts[2] = { 0, 0 };
            for (int type = 0; type < 2; type++)
            {
                std::vector<DemoReceiverPatch> patches;
                DemoReceiverGrouping::create(DemoReceiverGrouping::Type(type))->build(triangles, patches);
                counts[type] = patches.size();
                if (!checkPatches(triangles, patches, errorMessage))
                {
                    errorMessage = scene + ", " + DemoReceiverGrouping::typeName(DemoReceiverGrouping::Type(type)) + ": " + errorMessage;
                    delete container;
                    return false;
                }
            }
            std::cout << "    " << scene << ": " << triangles.size() << " triangles, " << counts[1] << " planar patches" << std::endl;
            delete container;
            /* The simple cube is subdivided once: each face is two triangles cut in four, the vertices of the middle of
            the diagonal not shared (the two halves of a face are not adjacent, for the occluder set either). */
            if (scene == "simple_cube" && (triangles.size() != 48 || counts[0] != 48 || counts[1] != 12))
            {
                errorMessage = "the simple cube: 48 triangles in 48 patches, and in 12 planar patches";
                return false;
            }
        }
        return true;
    }

    /* The bake of the boxes of the exclusion test: a unit cube, a small box above it, a square area light above both. */
    struct BakeScene
    {
        HelperTriangleMeshContainer* container = nullptr;
        DemoSceneTriangles triangles;
        std::vector<DemoReceiverPatch> patches;
        DemoSceneBaker::Job job;

        /* anOpenWall adds an open quad standing between the boxes, in the plane x = 0.5, its normal along x: the light
        reaches both its sides. */
        BakeScene(const std::string& aPath, bool anOpenWall = false)
        {
            container = new HelperTriangleMeshContainer();
            container->add(createSceneBox(0.0f, 0.0f, 0.0f, 1.0f, 1.0f, 1.0f));
            container->add(createSceneBox(0.4f, 0.35f, 1.3f, 0.6f, 0.55f, 1.4f));
            if (anOpenWall)
                container->add(new HelperTriangleMesh({ 0.5f, 0.1f, 1.05f, 0.5f, 0.9f, 1.05f, 0.5f, 0.9f, 1.25f, 0.5f, 0.1f, 1.25f }, { 0, 1, 2, 0, 2, 3 }));
            triangles.build(*container);
            DemoPlanarPatchGrouping().build(triangles, patches);
            job.path = aPath;
            job.light = { 0.2f, 0.2f, 2.0f, 0.2f, 0.8f, 2.0f, 0.8f, 0.8f, 2.0f, 0.8f, 0.2f, 2.0f };
            VisibilityExactQueryConfiguration config;
            config.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
            job.config = DemoSceneBaker::makeConfiguration(config);
            job.triangles = std::make_shared<const DemoSceneTriangles>(triangles);
        }
        ~BakeScene()
        {
            delete container;
        }

        /* The receivers, read from the bake file (created when missing). */
        std::shared_ptr<DemoBakedScene> open(DemoBakeFile::OpenResult& aResult, bool aDiscard = false)
        {
            std::shared_ptr<DemoBakedScene> scene = std::make_shared<DemoBakedScene>();
            scene->setPatches(patches, triangles.size(), 1);
            job.hash = DemoSceneBaker::computeHash(triangles, *scene, job.light, job.config);
            std::string message;
            aResult = DemoBakeFile::open(job.path, job.hash, *scene, aDiscard, message);
            return scene;
        }

        /* Bake, stopped once aRecords receivers are written (0: all), or at once with anAbort (the query in progress
        dropped). */
        void bake(std::shared_ptr<DemoBakedScene> aScene, size_t aRecords, bool anAbort = false)
        {
            DemoSceneBaker baker;
            DemoSceneBaker::Job limited = job;
            limited.maximumRecords = aRecords;
            baker.start(aScene, limited);
            if (anAbort)
                baker.requestStop();
            while (baker.isRunning())
            {
                baker.poll();
                std::this_thread::sleep_for(std::chrono::milliseconds(2));
            }
        }
    };

    /* The light of a patch at the centroids of its triangles and a few points of each, through its tree. */
    std::vector<double> sampleLighting(const DemoBakedScene& aScene, const DemoSceneTriangles& someTriangles)
    {
        std::vector<double> values;
        for (size_t p = 0; p < aScene.getPatches().size(); p++)
        {
            for (size_t side = 0; side < DemoBakedScene::SIDE_COUNT; side++)
            {
                const DemoBakeEntry entry = aScene.getEntry(0, p, side);
                values.push_back(double(int(entry.status)));
                if (entry.status != DemoBakeStatus::TREE)
                    continue;
                const MathVector3d normal = aScene.getPatches()[p].normal * (side == DemoBakedScene::BACK ? -1.0 : 1.0);
                for (size_t t : aScene.getPatches()[p].triangles)
                {
                    const DemoSceneTriangle& triangle = someTriangles[t];
                    for (const MathVector3d& weights : { MathVector3d(1, 1, 1) * (1.0 / 3.0), MathVector3d(0.6, 0.2, 0.2), MathVector3d(0.1, 0.1, 0.8) })
                    {
                        const MathVector3d x = triangle.vertices[0] * weights.x + triangle.vertices[1] * weights.y + triangle.vertices[2] * weights.z;
                        const VisibilitySplitTree::Lighting lighting = entry.tree->light(x, normal);
                        values.push_back(lighting.visible);
                        values.push_back(lighting.undecided);
                    }
                }
            }
        }
        return values;
    }

    bool checkBake(std::string& errorMessage)
    {
        const std::string folder = (std::filesystem::temp_directory_path() / "visilib_scene_bake_test").string();
        std::filesystem::create_directories(folder);
        const std::string whole = folder + "/whole.vbake", resumed = folder + "/resumed.vbake";
        std::filesystem::remove(whole);
        std::filesystem::remove(resumed);

        // in one go
        BakeScene a(whole);
        DemoBakeFile::OpenResult opened;
        std::shared_ptr<DemoBakedScene> sceneA = a.open(opened);
        SCENE_CHECK(opened == DemoBakeFile::CREATED);
        const auto start = std::chrono::steady_clock::now();
        a.bake(sceneA, 0);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        const DemoBakedScene::Counts counts = sceneA->getCounts(0);
        std::cout << "    bake: " << counts.total << " receivers, " << counts.trees << " trees, " << counts.unlit << " unlit, " << counts.timedOut
                  << " timed out, " << counts.failed << " failed, in " << seconds << " s" << std::endl;
        // 12 patches, two sides each: the boxes are closed and wound outward, their backs are unlit
        SCENE_CHECK(counts.total == 24 && counts.getDone() == 24 && counts.timedOut == 0 && counts.failed == 0 && counts.unlit >= 17 && counts.trees >= 2);

        /* Exact: the top face of the cube is lit as a free quad at its place under the small box (the cube below it,
        behind the receiver, blocks no segment from the light). */
        {
            int top = -1;
            for (size_t p = 0; p < sceneA->getPatches().size(); p++)
            {
                const DemoReceiverPatch& patch = sceneA->getPatches()[p];
                if (patch.normal.z > 0.999 && std::fabs(patch.polygon[0].z - 1.0) < 1e-6)
                    top = int(p);
            }
            SCENE_CHECK(top >= 0 && sceneA->getEntry(0, size_t(top), DemoBakedScene::FRONT).status == DemoBakeStatus::TREE);
            HelperTriangleMeshContainer alone;
            alone.add(createSceneBox(0.4f, 0.35f, 1.3f, 0.6f, 0.55f, 1.4f));
            GeometryOccluderSet* aloneSet = DemoHelper::createOccluderSet(&alone);
            const std::vector<float> quad = { 0.0f, 0.0f, 1.0f, 1.0f, 0.0f, 1.0f, 1.0f, 1.0f, 1.0f, 0.0f, 1.0f, 1.0f };
            VisibilityQueryResult result;
            visilib::computeVisibility(aloneSet, &a.job.light[0], 4, &quad[0], 4, a.job.config, result);
            delete aloneSet;
            std::shared_ptr<const VisibilitySplitTree> free = result.getSplitTree();
            SCENE_CHECK(free != nullptr && free->isValid());
            const VisibilitySplitTree& tree = *sceneA->getEntry(0, size_t(top), DemoBakedScene::FRONT).tree;
            double largest = 0.0, lit = 0.0;
            size_t penumbra = 0;
            for (int i = 0; i <= 20; i++)
            {
                for (int j = 0; j <= 20; j++)
                {
                    const MathVector3d x(0.025 + 0.0475 * i, 0.025 + 0.0475 * j, 1.0);
                    const VisibilitySplitTree::Lighting baked = tree.light(x, MathVector3d(0, 0, 1));
                    const VisibilitySplitTree::Lighting expected = free->light(x, MathVector3d(0, 0, 1));
                    largest = std::max(largest, std::fabs(baked.visible - expected.visible) + std::fabs(baked.undecided - expected.undecided));
                    lit += baked.visible;
                    if (baked.visible > 1e-6 && baked.visible < baked.unoccluded - 1e-6)
                        penumbra++;
                }
            }
            std::cout << "    the top of the cube against a free quad: largest difference " << largest << ", " << penumbra << " of 441 points in the penumbra" << std::endl;
            SCENE_CHECK(largest < 1e-9 && lit > 0.0 && penumbra > 20);
        }

        // stopped three times, resumed from the file each time
        BakeScene b(resumed);
        std::shared_ptr<DemoBakedScene> sceneB = b.open(opened);
        SCENE_CHECK(opened == DemoBakeFile::CREATED);
        size_t stops = 0, done = 0;
        for (size_t records : { size_t(2), size_t(3), size_t(3) })
        {
            b.bake(sceneB, records);
            stops++;
            done += records;
            sceneB = b.open(opened);
            SCENE_CHECK(opened == DemoBakeFile::RESUMED && sceneB->getCounts(0).getDone() == done);
        }
        // stopped at once: what was written stays readable
        b.bake(sceneB, 0, true);
        sceneB = b.open(opened);
        SCENE_CHECK(opened == DemoBakeFile::RESUMED && sceneB->getCounts(0).getDone() >= done);
        stops++;
        b.bake(sceneB, 0);
        SCENE_CHECK(sceneB->getCounts(0).getDone() == 24);

        // the same trees: the same light at the same points
        const std::vector<double> lightA = sampleLighting(*sceneA, a.triangles), lightB = sampleLighting(*sceneB, b.triangles);
        SCENE_CHECK(lightA.size() == lightB.size());
        double largest = 0.0;
        for (size_t i = 0; i < lightA.size(); i++)
            largest = std::max(largest, std::fabs(lightA[i] - lightB[i]));
        SCENE_CHECK(largest == 0.0);

        /* The ground enlarged by the bake: a small square under the cube, which the cube's shadow overflows. The tree
        keeps the enlarged polygon, and the setting is part of the hash. */
        {
            const std::string grounded = folder + "/ground.vbake";
            std::filesystem::remove(grounded);
            BakeScene d(grounded);
            DemoReceiverPatch ground;
            SCENE_CHECK(DemoReceiverGrouping::makePatch({ MathVector3d(0.3, 0.3, -0.1), MathVector3d(0.7, 0.3, -0.1), MathVector3d(0.7, 0.7, -0.1), MathVector3d(0.3, 0.7, -0.1) }, ground));
            ground.ground = true;
            ground.oneSided = true;
            d.patches.push_back(ground);
            std::shared_ptr<DemoBakedScene> plain = d.open(opened);
            const uint64_t plainHash = d.job.hash;
            d.job.config.enlargedReceiver = true;
            std::shared_ptr<DemoBakedScene> sceneD = d.open(opened, true);
            SCENE_CHECK(d.job.hash != plainHash && opened == DemoBakeFile::CREATED);
            d.bake(sceneD, 0);
            const DemoBakeEntry entry = sceneD->getEntry(0, sceneD->getGroundPatches()[0], DemoBakedScene::FRONT);
            SCENE_CHECK(entry.status == DemoBakeStatus::TREE);
            const std::vector<MathVector3d> polygon = sceneD->getGroundPolygon(0);
            double area = 0.0;
            for (size_t i = 1; i + 1 < polygon.size(); i++)
                area += 0.5 * MathVector3d::cross(polygon[i] - polygon[0], polygon[i + 1] - polygon[0]).getNorm();
            std::cout << "    the ground enlarged: area " << area << " (given 0.16), " << polygon.size() << " vertices" << std::endl;
            SCENE_CHECK(area > 1.0 && std::fabs(polygon[0].z + 0.1) < 1e-6);
            // a point of the ground out of the given square, in the umbra of the cube
            SCENE_CHECK(entry.tree->light(MathVector3d(0.1, 0.5, -0.1), MathVector3d(0, 0, 1)).visible < 1e-12);
            std::filesystem::remove(grounded);
        }

        // the pool against one worker: the same trees (the queries are independent)
        {
            const std::string single = folder + "/single.vbake";
            std::filesystem::remove(single);
            BakeScene c(single);
            c.job.threads = 1;
            std::shared_ptr<DemoBakedScene> sceneC = c.open(opened);
            c.bake(sceneC, 0);
            a.job.threads = 4;
            SCENE_CHECK(DemoSceneBaker::getThreadCount(c.job) == 1 && DemoSceneBaker::getThreadCount(a.job) == 4);
            const std::vector<double> lightC = sampleLighting(*sceneC, c.triangles);
            SCENE_CHECK(lightC == lightA);
            std::filesystem::remove(single);
        }

        // read back from the file: the same again
        std::shared_ptr<DemoBakedScene> reread = a.open(opened);
        SCENE_CHECK(opened == DemoBakeFile::RESUMED);
        const std::vector<double> lightC = sampleLighting(*reread, a.triangles);
        SCENE_CHECK(lightC == lightA);

        // a record cut in the middle: read up to the last good one, and the file cut there
        const uintmax_t size = std::filesystem::file_size(whole);
        std::filesystem::resize_file(whole, size - 7);
        std::shared_ptr<DemoBakedScene> cut = a.open(opened);
        SCENE_CHECK(opened == DemoBakeFile::RESUMED && cut->getCounts(0).getDone() == 23 && std::filesystem::file_size(whole) < size - 7);
        a.bake(cut, 0);
        SCENE_CHECK(cut->getCounts(0).getDone() == 24 && sampleLighting(*cut, a.triangles) == lightA);

        // other settings: the file is stale, and left as it is
        const uintmax_t before = std::filesystem::file_size(whole);
        a.job.light[2] = 2.5f;
        std::shared_ptr<DemoBakedScene> stale = a.open(opened);
        SCENE_CHECK(opened == DemoBakeFile::STALE && std::filesystem::file_size(whole) == before);
        std::shared_ptr<DemoBakedScene> discarded = a.open(opened, true);
        SCENE_CHECK(opened == DemoBakeFile::CREATED && discarded->getCounts(0).getDone() == 0);

        std::cout << "    resumed after " << stops << " stops: the same " << lightA.size() << " values" << std::endl;
        std::filesystem::remove_all(folder);
        return true;
    }

    /* The same traces, in any order: each trace of one set has a trace of the other of the same event and the same
    polyline within aTolerance (or reversed). */
    bool sameTraces(const std::vector<ShadowDiscontinuityTrace>& a, const std::vector<ShadowDiscontinuityTrace>& b, double aTolerance)
    {
        if (a.size() != b.size())
            return false;
        auto close = [aTolerance](const MathVector3d& p, const MathVector3d& q) { return (p - q).getNorm() <= aTolerance; };
        std::vector<bool> used(b.size(), false);
        for (const ShadowDiscontinuityTrace& t : a)
        {
            bool found = false;
            for (size_t j = 0; j < b.size() && !found; j++)
            {
                const ShadowDiscontinuityTrace& u = b[j];
                if (used[j] || u.mEvent != t.mEvent || u.mPoints.size() != t.mPoints.size() || t.mPoints.empty())
                    continue;
                bool forward = true, backward = true;
                for (size_t k = 0; k < t.mPoints.size(); k++)
                {
                    forward = forward && close(t.mPoints[k], u.mPoints[k]);
                    backward = backward && close(t.mPoints[k], u.mPoints[t.mPoints.size() - 1 - k]);
                }
                if (forward || backward)
                    used[j] = found = true;
            }
            if (!found)
                return false;
        }
        return true;
    }

    /* Split large polygons: a polygon cut into tiles covers it; the planar patches of a split scene keep under the
    split; the tiles of a split ground light their points as the whole ground does. */
    bool checkSplit(std::string& errorMessage)
    {
        // a unit square cut by thirds: 9 tiles of its area, counterclockwise about its normal
        {
            const MathVector3d normal(0, 0, 1);
            std::vector<std::vector<MathVector3d>> tiles;
            SCENE_CHECK(DemoReceiverGrouping::splitPolygon({ MathVector3d(0, 0, 2), MathVector3d(1, 0, 2), MathVector3d(1, 1, 2), MathVector3d(0, 1, 2) }, normal, 1.0 / 3.0, tiles));
            double area = 0.0;
            for (const std::vector<MathVector3d>& tile : tiles)
            {
                DemoReceiverPatch patch;
                SCENE_CHECK(DemoReceiverGrouping::makePatch(tile, patch) && patch.normal.dot(normal) > 0.999999);
                for (size_t i = 1; i + 1 < tile.size(); i++)
                    area += 0.5 * MathVector3d::cross(tile[i] - tile[0], tile[i + 1] - tile[0]).dot(normal);
                SCENE_CHECK(std::fabs(tile[0].z - 2.0) < 1e-12);
            }
            SCENE_CHECK(tiles.size() == 9 && std::fabs(area - 1.0) < 1e-12);
            // a triangle: the tiles hold its area, the squares out of it left out
            SCENE_CHECK(DemoReceiverGrouping::splitPolygon({ MathVector3d(0, 0, 0), MathVector3d(1, 0, 0), MathVector3d(0, 1, 0) }, normal, 0.25, tiles));
            area = 0.0;
            for (const std::vector<MathVector3d>& tile : tiles)
                for (size_t i = 1; i + 1 < tile.size(); i++)
                    area += 0.5 * MathVector3d::cross(tile[i] - tile[0], tile[i + 1] - tile[0]).dot(normal);
            SCENE_CHECK(tiles.size() == 10 && std::fabs(area - 0.5) < 1e-12);
            // too many tiles: refused
            SCENE_CHECK(!DemoReceiverGrouping::splitPolygon({ MathVector3d(0, 0, 0), MathVector3d(1, 0, 0), MathVector3d(0, 1, 0) }, normal, 1e-4, tiles, 1000) && tiles.empty());
        }

        // a split scene: no planar patch longer than the split
        {
            DemoConfiguration configuration = DemoConfiguration::defaultsFor(DemoConfiguration::SCENE_RENDERING);
            configuration.occluders = "cubes_and_grid";
            HelperTriangleMeshContainer* container = DemoHelper::createLightingScene(configuration);
            SCENE_CHECK(container != nullptr);
            DemoSceneTriangles unsplit;
            unsplit.build(*container);
            // half the longest edge of the scene: some triangles are split, not all
            double sceneLongest = 0.0;
            for (const DemoSceneTriangle& t : unsplit.getTriangles())
                for (int k = 0; k < 3; k++)
                    sceneLongest = std::max(sceneLongest, (t.vertices[(k + 1) % 3] - t.vertices[k]).getNorm());
            const double limit = 0.5 * sceneLongest;
            SCENE_CHECK(HelperSyntheticMeshBuilder::splitLongEdges(container, float(limit)));
            DemoSceneTriangles triangles;
            triangles.build(*container);
            std::vector<DemoReceiverPatch> patches;
            DemoReceiverGrouping::create(DemoReceiverGrouping::PLANAR_PATCHES, limit)->build(triangles, patches);
            delete container;
            if (!checkPatches(triangles, patches, errorMessage))
            {
                errorMessage = "the split cubes_and_grid: " + errorMessage;
                return false;
            }
            double longest = 0.0;
            for (const DemoReceiverPatch& patch : patches)
                for (size_t i = 0; i < patch.polygon.size(); i++)
                    longest = std::max(longest, (patch.polygon[(i + 1) % patch.polygon.size()] - patch.polygon[i]).getNorm());
            std::cout << "    cubes_and_grid split at " << limit << ": " << unsplit.size() << " -> " << triangles.size() << " triangles, " << patches.size()
                      << " planar patches, the longest edge " << longest << std::endl;
            SCENE_CHECK(longest <= limit * (1.0 + 1e-6) && triangles.size() > unsplit.size());
        }

        // the ground under the boxes, whole and in 16 tiles: the same light at the same points
        {
            const std::string folder = (std::filesystem::temp_directory_path() / "visilib_scene_bake_test").string();
            std::filesystem::create_directories(folder);
            const std::string wholePath = folder + "/ground_whole.vbake", tiledPath = folder + "/ground_tiled.vbake";
            std::filesystem::remove(wholePath);
            std::filesystem::remove(tiledPath);
            // reaching past the shadow of the cube, its penumbra in several tiles
            const std::vector<MathVector3d> square = { MathVector3d(-0.4, -0.4, -0.1), MathVector3d(1.4, -0.4, -0.1), MathVector3d(1.4, 1.4, -0.1), MathVector3d(-0.4, 1.4, -0.1) };
            DemoReceiverPatch ground;
            SCENE_CHECK(DemoReceiverGrouping::makePatch(square, ground));
            ground.ground = true;
            ground.oneSided = true;

            /* The sequential solver without the silhouette optimization: the tiles must light as the whole ground,
            and two query defects make them differ otherwise, both found with this check (a ray sampling of the light
            as the reference):
            - the aperture finder under-lights the outer corners of the corner tiles: at (-0.389, 1.389, -0.1) a ratio
              of 0.41 where the whole ground and the sequential solver give 0.494;
            - the silhouette optimization misses a sliver of penumbra near the edge of a receiver (in another scene, a
              tile read fully lit where the reference gives 0.946, the whole ground 0.993: both wrong, by different
              amounts). Off, every receiver gives 0.946. */
            BakeScene whole(wholePath);
            whole.job.config.solverType = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
            whole.job.config.silhouetteOptimization = false;
            whole.patches.push_back(ground);
            DemoBakeFile::OpenResult opened;
            std::shared_ptr<DemoBakedScene> sceneWhole = whole.open(opened);
            whole.bake(sceneWhole, 0);
            SCENE_CHECK(sceneWhole->getGroundPatches().size() == 1);
            const DemoBakeEntry wholeEntry = sceneWhole->getEntry(0, sceneWhole->getGroundPatches()[0], DemoBakedScene::FRONT);
            SCENE_CHECK(wholeEntry.status == DemoBakeStatus::TREE);

            BakeScene tiled(tiledPath);
            std::vector<std::vector<MathVector3d>> tiles;
            SCENE_CHECK(DemoReceiverGrouping::splitPolygon(square, ground.normal, 0.45, tiles) && tiles.size() == 16);
            for (const std::vector<MathVector3d>& tile : tiles)
            {
                DemoReceiverPatch patch;
                SCENE_CHECK(DemoReceiverGrouping::makePatch(tile, patch));
                patch.ground = true;
                patch.oneSided = true;
                tiled.patches.push_back(patch);
            }
            tiled.job.groundSplit = true;
            tiled.job.config.solverType = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
            tiled.job.config.silhouetteOptimization = false;
            std::shared_ptr<DemoBakedScene> sceneTiled = tiled.open(opened);
            tiled.bake(sceneTiled, 0);
            SCENE_CHECK(sceneTiled->getGroundPatches().size() == 16);
            // the hull of the tiles is the ground
            const std::vector<MathVector3d> hull = sceneTiled->getGroundPolygon(0);
            double hullArea = 0.0;
            for (size_t i = 1; i + 1 < hull.size(); i++)
                hullArea += 0.5 * MathVector3d::cross(hull[i] - hull[0], hull[i + 1] - hull[0]).getNorm();
            SCENE_CHECK(hull.size() == 4 && std::fabs(hullArea - 1.8 * 1.8) < 1e-9);

            double largest = 0.0;
            size_t points = 0, penumbra = 0;
            for (size_t p : sceneTiled->getGroundPatches())
            {
                const DemoBakeEntry entry = sceneTiled->getEntry(0, p, DemoBakedScene::FRONT);
                SCENE_CHECK(entry.status == DemoBakeStatus::TREE);
                const std::vector<MathVector3d>& tile = sceneTiled->getPatches()[p].polygon;
                MathVector3d center(0, 0, 0);
                for (const MathVector3d& x : tile)
                    center += x * (1.0 / double(tile.size()));
                for (const MathVector3d& x : tile)
                {
                    for (double w : { 0.0, 0.3, 0.7, 0.95 })
                    {
                        const MathVector3d point = center + (x - center) * w;
                        const VisibilitySplitTree::Lighting a = entry.tree->light(point, MathVector3d(0, 0, 1));
                        const VisibilitySplitTree::Lighting b = wholeEntry.tree->light(point, MathVector3d(0, 0, 1));
                        largest = std::max(largest, std::fabs(a.visible - b.visible) + std::fabs(a.undecided - b.undecided));
                        points++;
                        if (b.visible > 1e-6 && b.visible < b.unoccluded - 1e-6)
                            penumbra++;
                    }
                }
            }
            std::cout << "    the ground in 16 tiles against the whole ground: largest difference " << largest << " at " << points << " points, " << penumbra
                      << " in the penumbra" << std::endl;
            SCENE_CHECK(largest < 1e-9 && penumbra > 10);
            std::filesystem::remove(wholePath);
            std::filesystem::remove(tiledPath);
        }
        return true;
    }

    /* Backface culling: a bake of the FRONT sides alone leaves the BACK sides PENDING in the file; resumed without the
    culling, the same file gets the BACK sides, the FRONT ones kept as they were, and lights as a bake of both sides
    in one go. */
    bool checkBakeFrontOnly(std::string& errorMessage)
    {
        const std::string folder = (std::filesystem::temp_directory_path() / "visilib_scene_bake_test").string();
        std::filesystem::create_directories(folder);
        const std::string front = folder + "/front.vbake", both = folder + "/both.vbake";
        std::filesystem::remove(front);
        std::filesystem::remove(both);

        BakeScene a(front, true);
        DemoBakeFile::OpenResult opened;
        std::shared_ptr<DemoBakedScene> scene = a.open(opened);
        SCENE_CHECK(opened == DemoBakeFile::CREATED);
        const size_t patches = scene->getPatches().size();
        // the wall: lit on both sides
        int wall = -1;
        for (size_t p = 0; p < patches; p++)
            if (std::fabs(scene->getPatches()[p].normal.x) > 0.999 && std::fabs(scene->getPatches()[p].polygon[0].x - 0.5) < 1e-6)
                wall = int(p);
        SCENE_CHECK(wall >= 0 && !scene->getPatches()[size_t(wall)].oneSided);

        a.job.frontOnly = true;
        a.bake(scene, 0);
        DemoBakedScene::Counts frontCounts = scene->getCounts(0, true), allCounts = scene->getCounts(0);
        std::cout << "    front only: " << frontCounts.getDone() << " / " << frontCounts.total << " front sides, " << allCounts.getDone() << " / " << allCounts.total
                  << " sides" << std::endl;
        SCENE_CHECK(frontCounts.total == patches && frontCounts.getDone() == patches && frontCounts.timedOut == 0 && frontCounts.failed == 0);
        SCENE_CHECK(allCounts.total == 2 * patches && allCounts.getDone() == patches);
        std::vector<DemoBakeEntry> fronts;
        for (size_t p = 0; p < patches; p++)
        {
            fronts.push_back(scene->getEntry(0, p, DemoBakedScene::FRONT));
            SCENE_CHECK(fronts.back().status != DemoBakeStatus::PENDING);
            SCENE_CHECK(scene->getEntry(0, p, DemoBakedScene::BACK).status == DemoBakeStatus::PENDING);
        }
        SCENE_CHECK(fronts[size_t(wall)].status == DemoBakeStatus::TREE);

        // the same file, its back sides still pending; a bake without the culling adds them
        scene = a.open(opened);
        SCENE_CHECK(opened == DemoBakeFile::RESUMED && scene->getCounts(0, true).getDone() == patches && scene->getCounts(0).getDone() == patches);
        a.job.frontOnly = false;
        a.bake(scene, 0);
        allCounts = scene->getCounts(0);
        SCENE_CHECK(allCounts.getDone() == 2 * patches && allCounts.timedOut == 0 && allCounts.failed == 0);
        for (size_t p = 0; p < patches; p++)
        {
            const DemoBakeEntry entry = scene->getEntry(0, p, DemoBakedScene::FRONT);
            // not queried again
            SCENE_CHECK(entry.status == fronts[p].status && entry.seconds == fronts[p].seconds);
        }
        SCENE_CHECK(scene->getEntry(0, size_t(wall), DemoBakedScene::BACK).status == DemoBakeStatus::TREE);

        // as both sides in one go
        BakeScene b(both, true);
        std::shared_ptr<DemoBakedScene> sceneBoth = b.open(opened);
        SCENE_CHECK(opened == DemoBakeFile::CREATED);
        b.bake(sceneBoth, 0);
        SCENE_CHECK(sampleLighting(*scene, a.triangles) == sampleLighting(*sceneBoth, b.triangles));

        // the trees simplified: the same file to resume, the same light read again from it, fewer nodes
        const std::string simple = folder + "/simple.vbake";
        std::filesystem::remove(simple);
        BakeScene s(simple, true);
        std::shared_ptr<DemoBakedScene> sceneSimple = s.open(opened);
        SCENE_CHECK(opened == DemoBakeFile::CREATED && s.job.hash == b.job.hash);
        s.job.simplifyTrees = true;
        s.bake(sceneSimple, 0);
        sceneSimple = s.open(opened);
        SCENE_CHECK(opened == DemoBakeFile::RESUMED && sceneSimple->getCounts(0).getDone() == 2 * patches);
        const std::vector<double> expected = sampleLighting(*sceneBoth, b.triangles), simplified = sampleLighting(*sceneSimple, s.triangles);
        SCENE_CHECK(expected.size() == simplified.size());
        for (size_t i = 0; i < expected.size(); i++)
            SCENE_CHECK(std::fabs(expected[i] - simplified[i]) < 1e-9);
        size_t nodes[2] = { 0, 0 };
        for (size_t p = 0; p < patches; p++)
        {
            for (size_t side = 0; side < DemoBakedScene::SIDE_COUNT; side++)
            {
                const DemoBakeEntry entries[2] = { sceneBoth->getEntry(0, p, side), sceneSimple->getEntry(0, p, side) };
                SCENE_CHECK(entries[0].status == entries[1].status);
                for (int k = 0; k < 2; k++)
                    nodes[k] += entries[k].tree != nullptr ? entries[k].tree->getNodes().size() : 0;
            }
        }
        std::cout << "    simplified trees: " << nodes[0] << " -> " << nodes[1] << " nodes" << std::endl;
        SCENE_CHECK(nodes[1] > 0 && nodes[1] < nodes[0]);
        std::filesystem::remove(simple);
        std::filesystem::remove(front);
        std::filesystem::remove(both);
        return true;
    }

    /* A segment light: every side the light reaches gets a tree, its light that of point lights spread along the segment
    (a ray cast from each to the point), for the two exact solvers. The
    error is that of the points on the segment, bounded on average and at each point: a cell given up shows at a few
    points only. The light aslant has cells of several families of lines (see SolverCellFamiliesTest). */
    bool checkBakeSegment(std::string& errorMessage)
    {
        const std::string path = (std::filesystem::temp_directory_path() / "visilib_scene_bake_segment_test.vbake").string();
        // over the boxes; aslant, its line through the ground; beside the cube, its line through the ground there
        const std::vector<std::vector<float>> lights = {
            { 0.1f, 0.25f, 2.0f, 0.85f, 0.75f, 2.1f }, { -0.4f, 0.5f, 1.5f, 0.5f, 0.5f, 2.0f }, { 1.4f, 1.35f, 0.6f, 1.45f, 1.4f, 1.8f } };
        for (size_t l = 0; l < lights.size(); l++)
        {
            for (auto solver : { VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER, VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER })
            {
                std::filesystem::remove(path);
                BakeScene a(path);
                a.job.light = lights[l];
                a.job.config.solverType = solver;
                a.job.config.silent = true;
                DemoReceiverPatch ground;
                DemoReceiverGrouping::makePatch({ MathVector3d(-1, -1, -0.1), MathVector3d(2, -1, -0.1), MathVector3d(2, 2, -0.1), MathVector3d(-1, 2, -0.1) }, ground);
                ground.ground = true;
                ground.oneSided = true;
                a.patches.push_back(ground);
                DemoBakeFile::OpenResult opened;
                std::shared_ptr<DemoBakedScene> scene = a.open(opened);
                a.bake(scene, 0);
                scene = a.open(opened);   // as read back from the file
                const DemoBakedScene::Counts counts = scene->getCounts(0);
                SCENE_CHECK(counts.getDone() == counts.total && counts.timedOut == 0 && counts.failed == 0 && counts.trees >= 2);

                const MathVector3d s0(lights[l][0], lights[l][1], lights[l][2]), s1(lights[l][3], lights[l][4], lights[l][5]);
                const int count = 500;
                size_t points = 0, penumbra = 0;
                double worst = 0.0, sum = 0.0;
                for (size_t p = 0; p < scene->getPatches().size(); p++)
                {
                    const DemoReceiverPatch& patch = scene->getPatches()[p];
                    const DemoBakeEntry entry = scene->getEntry(0, p, DemoBakedScene::FRONT);
                    // a side the light crosses the plane of is left to the ray tracer, which clips the light to its front
                    const double front0 = (s0 - patch.polygon[0]).dot(patch.normal), front1 = (s1 - patch.polygon[0]).dot(patch.normal);
                    if (entry.status != DemoBakeStatus::TREE || front0 <= 0.0 || front1 <= 0.0)
                        continue;
                    const std::vector<MathVector3d>& polygon = patch.polygon;
                    const int steps = patch.ground ? 15 : 4;
                    for (size_t k = 1; k + 1 < polygon.size(); k++)
                    {
                        for (int i = 0; i < steps; i++)
                        {
                            for (int j = 0; i + j < steps; j++)
                            {
                                const MathVector3d x = polygon[0] + (polygon[k] - polygon[0]) * ((i + 0.31) / steps) + (polygon[k + 1] - polygon[0]) * ((j + 0.27) / steps);
                                double whole = 0.0, seen = 0.0;
                                for (int n = 0; n < count; n++)
                                {
                                    const MathVector3d d = s0 + (s1 - s0) * ((n + 0.5) / count) - x;
                                    const double r = d.getNorm();
                                    bool blocked = false;
                                    for (const DemoSceneTriangle& t : a.triangles.getTriangles())
                                    {
                                        const MathVector3d normal = t.getAreaNormal();
                                        const double along = d.dot(normal), at = (t.vertices[0] - x).dot(normal);
                                        // met strictly between x and the light: the receiver itself is met at x
                                        if (along == 0.0 || !(at / along > 1e-7 && at / along < 1.0))
                                            continue;
                                        const MathVector3d q = x + d * (at / along);
                                        bool inside = true;
                                        for (int e = 0; e < 3 && inside; e++)
                                            inside = MathVector3d::cross(t.vertices[(e + 1) % 3] - t.vertices[e], q - t.vertices[e]).dot(normal) >= 0.0;
                                        blocked = blocked || inside;
                                    }
                                    const double part = d.dot(patch.normal) / (r * r * r);
                                    whole += part;
                                    seen += blocked ? 0.0 : part;
                                }
                                const VisibilitySplitTree::Lighting lighting = entry.tree->light(x, patch.normal);
                                const double error = std::fabs(lighting.visible / lighting.unoccluded - seen / whole);
                                worst = std::max(worst, error);
                                sum += error;
                                penumbra += seen > 0.02 * whole && seen < 0.98 * whole ? 1 : 0;
                                points++;
                            }
                        }
                    }
                }
                std::filesystem::remove(path);
                std::cout << "    segment light " << l << ", solver " << int(solver) << ": " << counts.trees << " trees, error of the visible share " << sum / double(points)
                          << " on average, " << worst << " at most, " << penumbra << " of " << points << " points in the penumbra" << std::endl;
                SCENE_CHECK(points > 200 && penumbra > 20);
                SCENE_CHECK(sum < 2e-3 * double(points));
                SCENE_CHECK(worst < 5e-3);
            }
        }
        return true;
    }

    /* The scene mode extracting the shadow discontinuities (see DemoConfiguration::SceneExtract): the ground under the
    boxes of checkBake, baked with its arcs, and the arcs of the shadow mode's query on that ground; the arcs kept by the
    bake file; the bake of the arcs alone, without a tree; a file of an older version refused. */
    bool checkBakeArcs(std::string& errorMessage)
    {
        const std::string folder = (std::filesystem::temp_directory_path() / "visilib_scene_arcs_test").string();
        std::filesystem::create_directories(folder);
        DemoBakeFile::OpenResult opened;
        DemoReceiverPatch ground;
        SCENE_CHECK(DemoReceiverGrouping::makePatch({ MathVector3d(-1.0, -1.0, -0.1), MathVector3d(2.0, -1.0, -0.1), MathVector3d(2.0, 2.0, -0.1), MathVector3d(-1.0, 2.0, -0.1) }, ground));
        ground.ground = true;
        ground.oneSided = true;
        VisibilityExactQueryConfiguration base;
        base.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;

        // the shadow and the arcs, on the ground alone
        const std::string both = folder + "/both.vbake";
        std::filesystem::remove(both);
        BakeScene a(both);
        a.patches = { ground };
        const uint64_t shadowHash = (a.open(opened), a.job.hash);
        a.job.config = DemoSceneBaker::makeConfiguration(base, true, true);
        std::shared_ptr<DemoBakedScene> sceneA = a.open(opened, true);
        SCENE_CHECK(opened == DemoBakeFile::CREATED && a.job.hash != shadowHash);
        a.bake(sceneA, 0);
        const DemoBakeEntry entry = sceneA->getEntry(0, 0, DemoBakedScene::FRONT);
        SCENE_CHECK(entry.status == DemoBakeStatus::TREE && entry.tree != nullptr && entry.tree->isValid() && !entry.traces.empty());
        SCENE_CHECK(sceneA->getCounts(0).arcs == entry.traces.size());

        /* The shadow mode on the same ground: the query from the light to it, every occluder, its arcs. The boxes lie
        between the planes of the light and of the ground, so the clip of the bake cuts nothing and the arcs agree. */
        {
            GeometryOccluderSet* set = DemoHelper::createOccluderSet(a.container);
            std::vector<float> receiver;
            for (const MathVector3d& v : ground.polygon)
            {
                receiver.push_back(float(v.x)); receiver.push_back(float(v.y)); receiver.push_back(float(v.z));
            }
            VisibilityExactQueryConfiguration config(base);
            config.detectApertureOnly = false;
            config.postProcessing = VisibilityExactQueryConfiguration::SHADOW_DISCONTINUITIES;
            VisibilityQueryResult result;
            visilib::computeVisibility(set, &a.job.light[0], a.job.light.size() / 3, &receiver[0], receiver.size() / 3, config, result);
            std::vector<ShadowDiscontinuityArc> arcs;
            SCENE_CHECK(result.computeShadowDiscontinuities(arcs));
            delete set;
            std::vector<ShadowDiscontinuityTrace> traces;
            for (const ShadowDiscontinuityArc& arc : arcs)
                traces.push_back(ShadowDiscontinuityTrace(arc));
            std::cout << "    the ground with its arcs: " << entry.traces.size() << " arcs baked, " << traces.size() << " traced by the shadow mode" << std::endl;
            SCENE_CHECK(sameTraces(entry.traces, traces, 1e-6));
        }

        // read back from the file: the same arcs, to the bit
        {
            std::shared_ptr<DemoBakedScene> reread = a.open(opened);
            SCENE_CHECK(opened == DemoBakeFile::RESUMED);
            std::vector<ShadowDiscontinuityTrace> traces;
            reread->getTraces(0, traces);
            SCENE_CHECK(sameTraces(entry.traces, traces, 0.0) && reread->getEntry(0, 0, DemoBakedScene::FRONT).tree != nullptr);
        }

        // the arcs alone: no tree, the same arcs, a bake of its own
        {
            const std::string arcsOnly = folder + "/arcs.vbake";
            std::filesystem::remove(arcsOnly);
            BakeScene b(arcsOnly);
            b.patches = { ground };
            b.job.config = DemoSceneBaker::makeConfiguration(base, false, true);
            std::shared_ptr<DemoBakedScene> sceneB = b.open(opened);
            SCENE_CHECK(opened == DemoBakeFile::CREATED && b.job.hash != a.job.hash && b.job.hash != shadowHash);
            const size_t revision = sceneB->getRevision();
            b.bake(sceneB, 0);
            const DemoBakeEntry arcs = sceneB->getEntry(0, 0, DemoBakedScene::FRONT);
            SCENE_CHECK(arcs.status == DemoBakeStatus::TREE && arcs.tree == nullptr && sameTraces(arcs.traces, entry.traces, 1e-9));
            SCENE_CHECK(sceneB->getRevision() > revision);
            std::shared_ptr<DemoBakedScene> reread = b.open(opened);
            SCENE_CHECK(opened == DemoBakeFile::RESUMED && reread->getEntry(0, 0, DemoBakedScene::FRONT).tree == nullptr
                && sameTraces(reread->getEntry(0, 0, DemoBakedScene::FRONT).traces, arcs.traces, 0.0));
        }

        /* A file of an older version (the shadow of the boxes of checkBake, its header's version taken back by one):
        only the current version is read, so it opens as DAMAGED and is left as it is; a discarding open makes a new one. */
        {
            const std::string old = folder + "/old.vbake";
            std::filesystem::remove(old);
            BakeScene c(old);
            std::shared_ptr<DemoBakedScene> fresh = c.open(opened);
            c.bake(fresh, 0);
            std::string bytes;
            {
                std::ifstream input(old, std::ios::binary);
                bytes.assign(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
            }
            const uint32_t older = DemoBakeFile::cVersion - 1;
            bytes.replace(4, 4, reinterpret_cast<const char*>(&older), 4);
            {
                std::ofstream output(old, std::ios::binary | std::ios::trunc);
                output << bytes;
            }
            c.open(opened);
            std::string after;
            {
                std::ifstream input(old, std::ios::binary);
                after.assign(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
            }
            SCENE_CHECK(opened == DemoBakeFile::DAMAGED && after == bytes);
            std::shared_ptr<DemoBakedScene> rebuilt = c.open(opened, true);
            SCENE_CHECK(opened == DemoBakeFile::CREATED && rebuilt->getCounts(0).getDone() == 0);
            std::cout << "    a bake file of version " << older << ": refused (DAMAGED), left as it is, then made anew" << std::endl;
        }

        std::filesystem::remove_all(folder);
        return true;
    }

    /* The trees of receivers the solvers got wrong, against rays, over two boxes:
    - a small tile, seen beside the boxes: the aperture finder took lit lines for hidden by a box they pass beside;
    - a ground with a vertex a little inside of a straight side, as the rounding of its coordinates to floats leaves it:
      both solvers lost cells. */
    bool checkReceiverPolygons(std::string& errorMessage)
    {
        const std::vector<std::array<float, 6>> boxes = { { -0.3f, -0.3f, 0.3f, 0.3f, 0.3f, 0.6f }, { 0.4f, -0.5f, 0.2f, 0.6f, -0.1f, 0.9f } };
        HelperTriangleMeshContainer container;
        for (const std::array<float, 6>& b : boxes)
        {
            std::vector<float> vertices;
            for (int i = 0; i < 8; i++)
                for (float x : { b[(i & 1) ? 3 : 0], b[(i & 2) ? 4 : 1], b[(i & 4) ? 5 : 2] })
                    vertices.push_back(x);
            container.add(new HelperTriangleMesh(vertices, { 0, 2, 3, 0, 3, 1, 4, 5, 7, 4, 7, 6, 0, 1, 5, 0, 5, 4, 2, 6, 7, 2, 7, 3, 1, 3, 7, 1, 7, 5, 0, 4, 6, 0, 6, 2 }));
        }
        std::unique_ptr<GeometryOccluderSet> occluderSet(DemoHelper::createOccluderSet(&container));
        const std::vector<float> light = { -0.3f, -0.3f, 2.0f, -0.3f, 0.3f, 2.0f, 0.3f, 0.3f, 2.0f, 0.3f, -0.3f, 2.0f };

        auto isBlocked = [&](const MathVector3d& a, const MathVector3d& b)
        {
            for (const std::array<float, 6>& box : boxes)
            {
                double t0 = 0.0, t1 = 1.0;
                for (int c = 0; c < 3; c++)
                {
                    const double d = b[c] - a[c];
                    if (d == 0.0)
                    {
                        if (a[c] < box[c] || a[c] > box[c + 3])
                            t1 = -1.0;
                        continue;
                    }
                    const double u = (box[c] - a[c]) / d, v = (box[c + 3] - a[c]) / d;
                    t0 = std::max(t0, std::min(u, v));
                    t1 = std::min(t1, std::max(u, v));
                }
                if (t0 < t1)
                    return true;
            }
            return false;
        };
        // the visible share of the light at a point of the ground: the form factor of each piece of the light
        auto getShare = [&](const MathVector3d& x)
        {
            const int count = 60;
            double all = 0.0, seen = 0.0;
            for (int i = 0; i < count; i++)
            {
                for (int j = 0; j < count; j++)
                {
                    const MathVector3d p(-0.3 + 0.6 * (i + 0.5) / count, -0.3 + 0.6 * (j + 0.5) / count, 2.0);
                    const double distance = (p - x).getSquaredNorm(), weight = 1.0 / (distance * distance);
                    all += weight;
                    seen += isBlocked(x, p) ? 0.0 : weight;
                }
            }
            return seen / all;
        };

        struct Receiver
        {
            const char* name;
            std::vector<float> polygon;
            double x0, y0, x1, y1;   // where its light is read
        };
        const float inside = -1.5f + 1.2e-7f;
        const std::vector<Receiver> receivers = {
            { "tile", { -1.0f, 0.0f, 0.0f, -0.5f, 0.0f, 0.0f, -0.5f, 0.5f, 0.0f, -1.0f, 0.5f, 0.0f }, -1.0, 0.0, -0.5, 0.5 },
            { "ground", { -1.5f, -1.5f, 0.0f, 1.5f, -1.5f, 0.0f, 1.5f, 1.5f, 0.0f, -1.5f, 1.5f, 0.0f }, -1.5, -1.5, 1.5, 1.5 },
            { "ground, a vertex on a side", { -1.5f, -1.5f, 0.0f, 1.5f, -1.5f, 0.0f, 1.5f, 1.5f, 0.0f, -1.5f, 1.5f, 0.0f, -1.5f, 1.2f, 0.0f }, -1.5, -1.5, 1.5, 1.5 },
            { "ground, a vertex inside of a side", { -1.5f, -1.5f, 0.0f, 1.5f, -1.5f, 0.0f, 1.5f, 1.5f, 0.0f, -1.5f, 1.5f, 0.0f, inside, 1.2f, 0.0f }, -1.5, -1.5, 1.5, 1.5 } };
        SCENE_CHECK(inside > -1.5f);
        for (const Receiver& receiver : receivers)
        {
            const int count = 14;
            std::vector<MathVector3d> points;
            std::vector<double> shares;
            for (int i = 0; i < count * count; i++)
            {
                points.push_back(MathVector3d(receiver.x0 + (receiver.x1 - receiver.x0) * (i % count + 0.5) / count, receiver.y0 + (receiver.y1 - receiver.y0) * (i / count + 0.5) / count, 0.0));
                shares.push_back(getShare(points.back()));
            }
            for (auto solver : { VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER, VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER })
            {
                VisibilityExactQueryConfiguration base;
                base.solverType = solver;
                base.silent = true;
                base.silhouetteOptimization = false;   // it misses a part of the penumbra of a small receiver
                VisibilityQueryResult result;
                visilib::computeVisibility(occluderSet.get(), &light[0], light.size() / 3, &receiver.polygon[0], receiver.polygon.size() / 3, DemoSceneBaker::makeConfiguration(base), result);
                const std::shared_ptr<const VisibilitySplitTree> tree = result.getSplitTree();
                SCENE_CHECK(tree != nullptr && tree->isValid());
                double worst = 0.0;
                for (size_t i = 0; i < points.size(); i++)
                {
                    const VisibilitySplitTree::Lighting lighting = tree->light(points[i], MathVector3d(0, 0, 1));
                    worst = std::max(worst, std::fabs((lighting.unoccluded > 0.0 ? lighting.visible / lighting.unoccluded : 0.0) - shares[i]));
                }
                std::cout << "    " << receiver.name << ", solver " << int(solver) << ": the tree and the rays differ by " << worst << " at most" << std::endl;
                SCENE_CHECK(worst < 0.02);   // the rays: 60 x 60 on the light
            }
        }
        return true;
    }

    /* The enlarged ground of the coplanar checkerboard: its cubes have many edges in common planes, and the corners of the
    cells are carried by several vertices a few tolerances apart. Cells lost their edges there, then their lines: the light
    was 0.05 for 0.21 at (-0.77, -0.04). The tree against rays, on two rows of points. */
    bool checkCheckerboard(std::string& errorMessage)
    {
        DemoConfiguration c = DemoConfiguration::defaultsFor(DemoConfiguration::SCENE_RENDERING);
        c.occluders = "degenerate_coplanar_checkerboard";
        c.silent = true;
        c.areaLightVertexCount = 4;
        c.scaling0 = 0.1f;
        c.sourcePhi = 0.5f;
        c.occluderOrdering = VisibilityExactQueryConfiguration::GEOMETRY_ID_ORDERING;   // the splits in the order that lost the edges
        std::string message;
        std::unique_ptr<HelperTriangleMeshContainer> container(DemoSceneSetup::createScene(c, nullptr, message));
        SCENE_CHECK(container != nullptr);
        std::vector<float> light, ground, receiver;
        DemoSceneSetup::generateLightingPolygons(c, container.get(), light, ground);
        const std::vector<MathVector3d> triangles = DemoSceneSetup::getTriangles(*container);
        const std::vector<MathVector3d> corners = DemoSceneSetup::toPoints(light);
        SCENE_CHECK(corners.size() == 4);
        std::unique_ptr<GeometryOccluderSet> occluderSet(DemoHelper::createOccluderSet(container.get()));
        const VisibilityExactQueryConfiguration configuration = DemoSceneBaker::makeConfiguration(DemoSceneSetup::makeQueryConfiguration(c));
        visilib::computeShadowReceiver(occluderSet.get(), &light[0], light.size() / 3, &ground[0], ground.size() / 3, receiver, configuration);
        SCENE_CHECK(receiver.size() >= 9);

        auto isBlocked = [&](const MathVector3d& a, const MathVector3d& b)
        {
            const MathVector3d d = b - a;
            for (size_t i = 0; i < triangles.size(); i += 3)
            {
                const MathVector3d e1 = triangles[i + 1] - triangles[i], e2 = triangles[i + 2] - triangles[i], q = MathVector3d::cross(d, e2);
                const double determinant = e1.dot(q);
                if (std::fabs(determinant) < 1e-18)
                    continue;
                const MathVector3d s = a - triangles[i], r = MathVector3d::cross(s, e1);
                const double u = s.dot(q) / determinant, v = d.dot(r) / determinant, t = e2.dot(r) / determinant;
                if (u >= 0.0 && v >= 0.0 && u + v <= 1.0 && t > 1e-6 && t < 1.0 - 1e-6)
                    return true;
            }
            return false;
        };
        const MathVector3d side0 = corners[1] - corners[0], side1 = corners[3] - corners[0], normal = MathVector3d::cross(side0, side1);

        for (auto solver : { VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER, VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER })
        {
            VisibilityExactQueryConfiguration query = configuration;
            query.solverType = solver;
            VisibilityQueryResult result;
            visilib::computeVisibility(occluderSet.get(), &light[0], light.size() / 3, &receiver[0], receiver.size() / 3, query, result);
            const std::shared_ptr<const VisibilitySplitTree> tree = result.getSplitTree();
            SCENE_CHECK(tree != nullptr && tree->isValid());
            double worst = 0.0;
            for (int i = 0; i < 60; i++)
            {
                const MathVector3d x(-1.0 + 0.7 * (i / 2 + 0.5) / 30, i % 2 == 0 ? -0.0403 : 0.0403, 0.0);
                const int count = 80;
                double all = 0.0, seen = 0.0;
                for (int k = 0; k < count * count; k++)
                {
                    const MathVector3d p = corners[0] + side0 * ((k % count + 0.5) / count) + side1 * ((k / count + 0.5) / count), d = p - x;
                    const double distance = d.dot(d), weight = d.z * std::fabs(d.dot(normal)) / (distance * distance);
                    all += weight;
                    seen += isBlocked(x, p) ? 0.0 : weight;
                }
                const VisibilitySplitTree::Lighting lighting = tree->light(x, MathVector3d(0, 0, 1));
                worst = std::max(worst, std::fabs((lighting.unoccluded > 0.0 ? lighting.visible / lighting.unoccluded : 0.0) - seen / all));
            }
            std::cout << "    checkerboard, solver " << int(solver) << ": the tree and the rays differ by " << worst << " at most" << std::endl;
            SCENE_CHECK(worst < 0.02);
        }
        return true;
    }

    /* What the queries of the bake cost (DemoSceneBaker::Job::onRecord): one call per record, and the counters of each side
    those of its query run alone. A segment light runs several queries for a side, an unlit side none. */
    bool checkBakeCosts(std::string& errorMessage)
    {
        const std::string folder = (std::filesystem::temp_directory_path() / "visilib_scene_cost_test").string();
        std::filesystem::create_directories(folder);
        struct Record
        {
            size_t patch, side;
            DemoBakeStatus status;
            float seconds;
            DemoSceneBaker::Cost cost;
        };
        for (int l = 0; l < 2; l++)
        {
            const std::string path = folder + "/cost.vbake";
            std::filesystem::remove(path);
            BakeScene a(path);
            if (l == 1)
                a.job.light.resize(6);   // a segment
            std::vector<Record> records;
            a.job.onRecord = [&records](size_t aPatch, size_t aSide, size_t aLight, const DemoBakeEntry& anEntry, const DemoSceneBaker::Cost& aCost)
            {
                if (aLight == 0)
                    records.push_back(Record{ aPatch, aSide, anEntry.status, anEntry.seconds, aCost });
            };
            DemoBakeFile::OpenResult opened;
            std::shared_ptr<DemoBakedScene> scene = a.open(opened);
            a.bake(scene, 0);
            SCENE_CHECK(records.size() == scene->getCounts(0).total);

            std::unique_ptr<HelperTriangleMeshContainer> occluders(DemoSceneBaker::createOccluders(a.triangles));
            std::unique_ptr<GeometryOccluderSet> occluderSet(DemoHelper::createOccluderSet(occluders.get()));
            size_t compared = 0, queries = 0;
            long long splits = 0;
            for (const Record& record : records)
            {
                const HelperQueryStatistics& cost = record.cost.statistics;
                queries += record.cost.queries;
                splits += cost.counters[POLYTOPE_SPLIT_COUNT];
                SCENE_CHECK(record.status == scene->getEntry(0, record.patch, record.side).status && record.seconds == float(record.cost.seconds));
                SCENE_CHECK((record.cost.queries == 0) == (record.status == DemoBakeStatus::UNLIT));
                if (record.cost.queries == 0)
                {
                    SCENE_CHECK(cost.counters == HelperQueryStatistics().counters && cost.seconds == HelperQueryStatistics().seconds);
                    continue;
                }
                SCENE_CHECK(cost.seconds[VISIBILITY_QUERY] > 0.0);
                if (l == 1)
                    continue;
                const std::vector<float> receiver = DemoSceneBaker::getReceiver(a.patches[record.patch], record.side);
                const std::vector<float> light = DemoSceneBaker::getLightFacing(a.job.light, receiver, a.job.config.getLightType());
                VisibilityQueryResult result;
                visilib::computeVisibility(occluderSet.get(), &light[0], light.size() / 3, &receiver[0], receiver.size() / 3, a.job.config, result);
                SCENE_CHECK(record.cost.queries == 1 && result.getStatistics().counters == cost.counters);
                compared++;
            }
            SCENE_CHECK(splits > 0 && (l == 1 ? queries > 0 : compared > 0));
            std::cout << "    costs, " << (l == 0 ? "area" : "segment") << " light: " << records.size() << " records, " << queries << " queries, " << splits << " splits, "
                << compared << " compared with their query alone" << std::endl;
        }

        // a query stopped by its budget keeps its counters; the next one on the result starts from zero
        {
            DemoConfiguration c = DemoConfiguration::defaultsFor(DemoConfiguration::SCENE_RENDERING);
            c.occluders = "cubes_and_grid_100";
            std::string message;
            std::unique_ptr<HelperTriangleMeshContainer> container(DemoSceneSetup::createScene(c, nullptr, message));
            SCENE_CHECK(container != nullptr);
            std::unique_ptr<GeometryOccluderSet> occluderSet(DemoHelper::createOccluderSet(container.get()));
            std::vector<float> light, ground;
            DemoSceneSetup::generateLightingPolygons(c, container.get(), light, ground);
            const VisibilityExactQueryConfiguration config = DemoSceneBaker::makeConfiguration(DemoSceneSetup::makeQueryConfiguration(c));
            VisibilityQueryResult result;
            result.getTimeout().setMaximumDuration(0.05);
            visilib::computeVisibility(occluderSet.get(), &light[0], light.size() / 3, &ground[0], ground.size() / 3, config, result);
            SCENE_CHECK(!result.isComplete() && result.getTimeout().isOver());
            SCENE_CHECK(result.getStatistics().counters[POLYTOPE_SPLIT_COUNT] > 0 && result.getStatistics().seconds[VISIBILITY_QUERY] >= 0.04);
            std::cout << "    a query stopped after 0.05 s: " << result.getStatistics().counters[POLYTOPE_SPLIT_COUNT] << " splits kept" << std::endl;
            result.clear();
            SCENE_CHECK(result.getStatistics().counters == HelperQueryStatistics().counters);
        }

        std::filesystem::remove_all(folder);
        return true;
    }

    /* The setup shared by the demo and the benchmark program, headless: settings written to a file and read back make the
    same bake; the costs of the pixels of the image of each method add up to its totals; the seed changes the samples of
    Monte Carlo, and nothing else. */
    bool checkSetup(std::string& errorMessage)
    {
        const std::string folder = (std::filesystem::temp_directory_path() / "visilib_scene_setup_test").string();
        std::filesystem::create_directories(folder);
        DemoConfiguration c = DemoConfiguration::defaultsFor(DemoConfiguration::SCENE_RENDERING);
        c.occluders = "simple_cube";
        c.sceneSplitSize = 0.25;
        c.sourcePhi = 0.37f;
        SCENE_CHECK(c.sceneSimplifyTrees);   // on by default
        c.sceneSimplifyTrees = false;
        uint64_t hashes[2] = { 0, 0 };
        std::unique_ptr<HelperTriangleMeshContainer> container;
        std::vector<float> light, ground;
        std::shared_ptr<DemoBakedScene> bake;
        DemoSceneBaker::Job job;
        std::string message;
        for (int k = 0; k < 2; k++)
        {
            if (k == 1)
            {
                c.writeConfig(folder + "/case.json");
                c = DemoConfiguration::defaultsFor(DemoConfiguration::SCENE_RENDERING);
                c.readConfig(folder + "/case.json");
            }
            container.reset(DemoSceneSetup::createScene(c, nullptr, message));
            SCENE_CHECK(container != nullptr);
            DemoSceneSetup::generateLightingPolygons(c, container.get(), light, ground);
            DemoSceneSetup::EnlargedGround enlarged;
            SCENE_CHECK(DemoSceneSetup::makeJob(c, DemoSceneSetup::makeQueryConfiguration(c), *container, light, ground, folder + "/setup.vbake", enlarged, bake, job, message));
            hashes[k] = job.hash;
            SCENE_CHECK(!job.simplifyTrees);   // read again from the file
        }
        SCENE_CHECK(hashes[0] == hashes[1] && hashes[0] != 0);
        SCENE_CHECK(job.occluders != nullptr);   // made to enlarge the split ground, and given to the bake
        {
            // the hash of the values as they are written is that of their bytes, as the files made before have it
            std::ostringstream bytes(std::ios::binary);
            DemoBakeFile::Hasher hasher;
            for (int i = 0; i < 100; i++)
            {
                HelperBinaryStream::write(bytes, MathVector3d(i, -0.5 * i, 1.0 / (i + 1)));
                HelperBinaryStream::write(bytes, uint8_t(3 * i));
                HelperBinaryStream::write(hasher, MathVector3d(i, -0.5 * i, 1.0 / (i + 1)));
                HelperBinaryStream::write(hasher, uint8_t(3 * i));
            }
            SCENE_CHECK(hasher.getHash() == DemoBakeFile::hash(bytes.str()) && DemoBakeFile::hash("a") == 0x44bd8ad473cd9906ull);
        }
        std::filesystem::remove(job.path);
        SCENE_CHECK(DemoBakeFile::open(job.path, job.hash, *bake, false, message) == DemoBakeFile::CREATED);
        DemoSceneBaker baker;
        SCENE_CHECK(baker.start(bake, job));
        while (baker.isRunning())
        {
            baker.poll();
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
        }
        {
            // the occluders given to the bake are those it makes when it has none, or has them with other BVH leaves
            const std::vector<double> reference = sampleLighting(*bake, *job.triangles);
            SCENE_CHECK(std::find(reference.begin(), reference.end(), double(int(DemoBakeStatus::TREE))) != reference.end());
            for (int k = 0; k < 2; k++)
            {
                DemoSceneBaker::Job other = job;
                other.path = folder + "/other.vbake";
                other.occluders = k == 0 ? nullptr : std::make_shared<DemoSceneBaker::Occluders>(*job.triangles, job.bvhLeafSize + 3);
                std::filesystem::remove(other.path);
                std::shared_ptr<DemoBakedScene> scene = std::make_shared<DemoBakedScene>();
                scene->setPatches(bake->getPatches(), job.triangles->size(), 1);
                SCENE_CHECK(DemoBakeFile::open(other.path, other.hash, *scene, false, message) == DemoBakeFile::CREATED);
                DemoSceneBaker otherBaker;
                SCENE_CHECK(otherBaker.start(scene, other));
                while (otherBaker.isRunning())
                {
                    otherBaker.poll();
                    std::this_thread::sleep_for(std::chrono::milliseconds(2));
                }
                SCENE_CHECK(sampleLighting(*scene, *job.triangles) == reference);
            }
        }

        VisibilityLightGeometry geometry;
        SCENE_CHECK(DemoSceneSetup::getSceneLight(c, light, ground, geometry));
        DemoCamera camera;
        DemoCamera::Pose pose;
        pose.position[1] = -2.0;
        pose.position[2] = 1.2;
        const double length = std::sqrt(2.0 * 2.0 + 0.8 * 0.8);
        pose.direction[1] = 2.0 / length;
        pose.direction[2] = -0.8 / length;
        pose.up[1] = 0.8 / length;
        pose.up[2] = 2.0 / length;
        const int width = 160, height = 120;
        DemoCamera::getPoseModelview(pose, DemoCamera::getPoseDistance(DemoCamera::PERSPECTIVE, 1.0, 45.0, width, height), 1.0, camera.modelview);
        DemoCamera::getProjection(DemoCamera::PERSPECTIVE, 45.0, 1.0, width, height, width, height, camera.projection);
        camera.viewport[2] = width;
        camera.viewport[3] = height;
        std::atomic<float> progress(0.0f);
        std::atomic<bool> stop(false);
        std::vector<float> reference;
        for (int method : { int(DemoRayTracer::SPLIT_TREE), int(DemoRayTracer::MONTE_CARLO), int(DemoRayTracer::LAZY), int(DemoRayTracer::SOFT_SHADOW_VOLUME) })
        {
            c.display.softShadowMethod = method;
            c.display.softShadowSamples = 16;
            for (int side = 1; side <= 2; side++)
            {
                c.display.softShadowSupersampling = side;
                DemoRayTracer tracer;
                DemoSceneSetup::setRayTracer(tracer, c, *container);
                DemoSceneSetup::setRayTracerScene(tracer, c, geometry, bake->getGroundPolygon(0), DemoSceneSetup::readsTrees(c) ? bake : nullptr);
                SCENE_CHECK(int(tracer.getMethod()) == method);
                tracer.render(camera, width, progress, stop);
                const DemoRayTracer::Statistics& s = tracer.getStatistics();
                const DemoRayTracer::PixelCost& nodes = s.visitedPerPixel;
                const DemoRayTracer::PixelCost& rays = s.shadowRaysPerPixel;
                const bool trees = method == DemoRayTracer::SPLIT_TREE || method == DemoRayTracer::LAZY;
                SCENE_CHECK(s.receiverPixels > 1000 && s.unresolvedPixels == 0);
                SCENE_CHECK(rays.total == s.shadowRays && (nodes.total > 0) == trees && (rays.total > 0) == !trees);
                if (side == 1)   // a view ray per pixel: the mean of the image is that of its pixels
                    SCENE_CHECK(std::fabs(nodes.mean - s.meanVisited) <= 1e-9 * s.meanVisited);
                for (const DemoRayTracer::PixelCost* cost : { &nodes, &rays })
                {
                    SCENE_CHECK(cost->median <= cost->p95 && cost->p95 <= cost->max && cost->mean <= double(cost->max));
                    SCENE_CHECK(cost->worstX >= 0 && cost->worstX < width && cost->worstY >= 0 && cost->worstY < height);
                    SCENE_CHECK(std::fabs(cost->mean * double(s.receiverPixels) - double(cost->total)) <= 1e-6 * double(cost->total));
                }
                const DemoRayTracer::PixelCost& cost = trees ? nodes : rays;
                std::cout << "    method " << method << ", " << side * side << " rays per pixel: " << (trees ? "nodes" : "shadow rays") << " per pixel " << cost.mean << ", median "
                    << cost.median << ", 95% " << cost.p95 << ", largest " << cost.max << " at " << cost.worstX << ", " << cost.worstY << std::endl;

                std::vector<float> ratios;
                tracer.getVisibilityRatios(ratios);
                if (side == 2)
                    continue;
                // the seed: the default again gives the same image, another one another noise about it
                size_t differing[2] = { 0, 0 };
                for (int k = 0; k < 2; k++)
                {
                    std::vector<float> again;
                    tracer.setSeed(k == 0 ? 0u : 12345u);
                    tracer.render(camera, width, progress, stop);
                    tracer.getVisibilityRatios(again);
                    for (size_t i = 0; i < again.size(); i++)
                        differing[k] += again[i] != ratios[i] ? 1 : 0;
                }
                SCENE_CHECK(differing[0] == 0 && (differing[1] > 0) == !trees);
            }
        }

        container.reset();
        std::filesystem::remove_all(folder);
        return true;
    }

    /* The frustum of the bake order (DemoCamera): a camera at z = 10 looking down -z, 90 degrees, near 1, far 100. And
    the matrix it is made of (MathMatrix4d): its product and inverse. */
    /* The order of the sides of the bake, against a plain sort of all of them: with and without a view, of both sides or
    one, for several lights, some baked already, on a scene of many receivers of equal sizes and depths. */
    bool checkOrder(std::string& errorMessage)
    {
        const double zNear = 1.0, zFar = 100.0;
        const double modelview[16] = { 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, -10, 1 };
        const double projection[16] = { 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, (zFar + zNear) / (zNear - zFar), -1, 0, 0, 2 * zFar * zNear / (zNear - zFar), 0 };
        DemoCamera camera;
        camera.modelview = MathMatrix4d(modelview);
        camera.projection = MathMatrix4d(projection);

        // squares of three sizes on the points of a grid, before and behind the camera: many are equal
        std::mt19937 random(1);
        std::vector<DemoReceiverPatch> patches;
        std::vector<size_t> lightCounts;
        for (int i = 0; i < 2000; i++)
        {
            const double x = 10.0 * (int(random() % 7) - 3), z = 5.0 * (int(random() % 9) - 4), half = 0.5 * double(1 + random() % 3);
            DemoReceiverPatch patch;
            SCENE_CHECK(DemoReceiverGrouping::makePatch({ MathVector3d(x - half, -half, z), MathVector3d(x + half, -half, z), MathVector3d(x + half, half, z), MathVector3d(x - half, half, z) }, patch));
            patch.ground = random() % 4 == 0;
            patches.push_back(patch);
            lightCounts.push_back(1 + random() % 3);
        }
        DemoBakedScene scene;
        scene.setPatches(patches, 0, lightCounts);
        for (size_t p = 0; p < patches.size(); p++)
        {
            for (size_t side = 0; side < DemoBakedScene::SIDE_COUNT; side++)
            {
                for (size_t light = 0; light < lightCounts[p]; light++)
                {
                    DemoBakeEntry entry;
                    entry.status = DemoBakeStatus(random() % size_t(DemoBakeStatus::COUNT));
                    scene.setEntry(light, p, side, entry);
                }
            }
        }

        for (int settings = 0; settings < 8; settings++)
        {
            DemoSceneBaker::Job job;
            job.hasFrustum = (settings & 1) != 0;
            job.frontOnly = (settings & 2) != 0;
            job.retryFailed = (settings & 4) != 0;
            camera.getFrustum(job.frustum);
            job.depth = camera.getDepthPlane();

            typedef std::array<size_t, 3> Side;   // patch, light, side
            std::vector<Side> expected;
            std::vector<bool> inside(patches.size());
            std::vector<double> depths(patches.size()), areas(patches.size(), 0.0);
            std::set<size_t> insidePatches;
            for (size_t p = 0; p < patches.size(); p++)
            {
                const std::vector<MathVector3d>& polygon = patches[p].polygon;
                inside[p] = !job.hasFrustum || DemoCamera::isInFrustum(job.frustum, polygon);
                depths[p] = job.hasFrustum ? DemoCamera::getViewDepth(job.depth, polygon) : 0.0;
                for (size_t i = 1; i + 1 < polygon.size(); i++)
                    areas[p] += 0.5 * MathVector3d::cross(polygon[i] - polygon[0], polygon[i + 1] - polygon[0]).getNorm();
                for (size_t side = 0; side < (job.frontOnly ? 1u : 2u); side++)
                {
                    for (size_t light = 0; light < lightCounts[p]; light++)
                    {
                        const DemoBakeStatus status = scene.getEntry(light, p, side).status;
                        SCENE_CHECK(scene.getEntryStatus(light, p, side) == status);
                        if (status == DemoBakeStatus::PENDING || (job.retryFailed && (status == DemoBakeStatus::TIMED_OUT || status == DemoBakeStatus::FAILED)))
                        {
                            expected.push_back({ p, light, side });
                            if (inside[p])
                                insidePatches.insert(p);
                        }
                    }
                }
            }
            std::stable_sort(expected.begin(), expected.end(), [&](const Side& a, const Side& b)
            {
                const size_t pa = a[0], pb = b[0];
                if (inside[pa] != inside[pb])
                    return bool(inside[pa]);
                if (inside[pa])
                    return depths[pa] != depths[pb] ? depths[pa] < depths[pb] : areas[pa] > areas[pb];
                if (patches[pa].ground != patches[pb].ground)
                    return patches[pa].ground;
                return areas[pa] > areas[pb];
            });
            size_t insideCount = 0;
            std::vector<Side> sides;
            for (const DemoSceneBaker::Side& side : DemoSceneBaker::getSidesToBake(scene, job, insideCount))
                sides.push_back({ side.patch, side.light, side.side });
            SCENE_CHECK(sides == expected && !sides.empty());
            SCENE_CHECK(insideCount == insidePatches.size() && insideCount > 0);
            SCENE_CHECK(!job.hasFrustum || insideCount < patches.size() / 2);
        }
        return true;
    }

    bool checkFrustum(std::string& errorMessage)
    {
        const double zNear = 1.0, zFar = 100.0;
        const double modelview[16] = { 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, -10, 1 };
        const double projection[16] = { 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, (zFar + zNear) / (zNear - zFar), -1, 0, 0, 2 * zFar * zNear / (zNear - zFar), 0 };
        DemoCamera camera;
        camera.modelview = MathMatrix4d(modelview);
        camera.projection = MathMatrix4d(projection);

        // the matrix: inverse, product, singular
        MathMatrix4d inverse;
        SCENE_CHECK(camera.projection.invert(inverse));
        const MathMatrix4d product = camera.projection * inverse;
        for (int i = 0; i < 16; i++)
            SCENE_CHECK(std::fabs(product[i] - MathMatrix4d::identity()[i]) < 1e-12);
        SCENE_CHECK(!MathMatrix4d().invert(inverse));

        auto square = [](double aX, double aZ, double aHalf)
        {
            return std::vector<MathVector3d>{ MathVector3d(aX - aHalf, -aHalf, aZ), MathVector3d(aX + aHalf, -aHalf, aZ), MathVector3d(aX + aHalf, aHalf, aZ), MathVector3d(aX - aHalf, aHalf, aZ) };
        };
        GeometryConvexHull frustum;
        camera.getFrustum(frustum);
        SCENE_CHECK(frustum.getFaces().size() == 6);
        SCENE_CHECK(DemoCamera::isInFrustum(frustum, square(0, 0, 1)));      // in front
        SCENE_CHECK(!DemoCamera::isInFrustum(frustum, square(0, 20, 1)));    // behind the camera
        SCENE_CHECK(!DemoCamera::isInFrustum(frustum, square(50, 0, 1)));    // off to the side
        SCENE_CHECK(!DemoCamera::isInFrustum(frustum, square(0, -200, 1)));  // past the far plane
        SCENE_CHECK(DemoCamera::isInFrustum(frustum, square(0, 0, 50)));     // across the frustum, no vertex in it
        SCENE_CHECK(DemoCamera::isInFrustum(frustum, square(10, 0, 1)));     // across the right plane
        // front to back: the depth of the nearest vertex, 0 across the camera plane
        const MathPlane3d depth = camera.getDepthPlane();
        SCENE_CHECK(std::fabs(DemoCamera::getViewDepth(depth, square(0, 0, 1)) - 10.0) < 1e-12);
        SCENE_CHECK(std::fabs(DemoCamera::getViewDepth(depth, square(0, -5, 1)) - 15.0) < 1e-12);
        SCENE_CHECK(DemoCamera::getViewDepth(depth, square(0, 20, 1)) == 0.0);
        return true;
    }
#undef SCENE_CHECK
}

bool SceneBakeTest(std::string& errorMessage)
{
    return checkOccluderPreview(errorMessage) && checkClosedMeshes(errorMessage) && checkGroupings(errorMessage) && checkFrustum(errorMessage) && checkOrder(errorMessage) && checkSplit(errorMessage) && checkBake(errorMessage) && checkBakeFrontOnly(errorMessage) && checkBakeArcs(errorMessage) && checkBakeSegment(errorMessage)
        && checkBakeCosts(errorMessage) && checkReceiverPolygons(errorMessage) && checkCheckerboard(errorMessage) && checkSetup(errorMessage);
}
