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

/* The monster cases (VisibilityExactQueryConfiguration::monsterCaseFolder, see HelperMonsterCase): a query past its
split depth, or its time, writes its case and stops, incomplete; the case holds the polygons given, to the bit, every
field of the configuration, and an OBJ of the faces of the shaft, fewer than those of the scene. Read back by the demo
(DemoMonsterCase), it runs the query again on those faces alone, with the same answer and form factor as on the whole
scene. With no
limit, nothing is written. */

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "../demo/demo_helper.h"
#include "../demo/demo_monster_case.h"
#include "../demo/external/json/json.hpp"
#include "test_definition.h"
#include "helper_triangle_mesh_container.h"
#include "visibility_query_result.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
#define MONSTER_CHECK(condition) do { if (!(condition)) { aReason = std::string("monster case: ") + #condition; return false; } } while (0)

    size_t countFaces(const HelperTriangleMeshContainer* aContainer)
    {
        size_t count = 0;
        for (const HelperTriangleMesh* mesh : aContainer->getMeshArray())
            count += mesh->getIndices().size() / 3;
        return count;
    }

    bool checkMonsterCase(std::string& aReason)
    {
        const std::filesystem::path folder = std::filesystem::temp_directory_path() / "visilib_monster_case_test";
        std::filesystem::remove_all(folder);

        DemoConfiguration scene;
        scene.occluders = "cubes_and_grid";
        std::unique_ptr<HelperTriangleMeshContainer> meshes(DemoHelper::createRegionScene(scene));
        MONSTER_CHECK(meshes != nullptr);
        std::unique_ptr<GeometryOccluderSet> occluders(DemoHelper::createOccluderSet(meshes.get()));
        std::vector<float> v0, v1;
        DemoHelper::generateRegionQuery(scene, v0, v1);

        VisibilityExactQueryConfiguration config;
        config.solverType = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
        config.detectApertureOnly = false;
        config.silent = true;
        // the form factor compares the replay with the whole scene, beyond the verdict
        config.postProcessing = VisibilityExactQueryConfiguration::FORM_FACTOR;
        config.computeVisibilityMeasure = true;

        // the reference: the whole scene, no limit, and nothing written
        config.monsterCaseFolder = folder.string();
        VisibilityQueryResult reference;
        const VisibilityResult answer = computeVisibility(occluders.get(), &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, config, reference);
        MONSTER_CHECK(reference.isComplete() && reference.getMonsterCasePath().empty());
        MONSTER_CHECK(!std::filesystem::exists(folder));
        double formFactor = -1.0, undecided = -1.0;
        MONSTER_CHECK(reference.computeFormFactor(formFactor, undecided));

        // past the split depth: the case, and the query stopped
        config.monsterCaseDepth = 2;
        VisibilityQueryResult deep;
        computeVisibility(occluders.get(), &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, config, deep);
        const std::string path = deep.getMonsterCasePath();
        MONSTER_CHECK(!path.empty() && !deep.isComplete());
        std::ifstream input(path);
        const nlohmann::json root = nlohmann::json::parse(input, nullptr, false);
        MONSTER_CHECK(root.is_object() && root["kind"] == "visilib_monster_case" && root["trigger"] == "depth");
        MONSTER_CHECK(root["depth"].get<size_t>() > config.monsterCaseDepth);
        MONSTER_CHECK(root["vertices0"].size() == v0.size() && root["vertices0"][0].get<float>() == v0[0]);
        MONSTER_CHECK(root["configuration"]["solverType"] == "EXACT_SEQUENTIAL_SOLVER" && root["configuration"]["monsterCaseDepth"] == 2);
        const size_t faces = root["faces"].get<size_t>();
        const size_t sceneFaces = countFaces(meshes.get());
        MONSTER_CHECK(faces > 0 && faces < sceneFaces && root["sceneFaces"].get<size_t>() == sceneFaces);

        // read back by the demo, and run again on the faces of the OBJ alone: the answer of the whole scene
        DemoConfiguration replay;
        std::string error;
        if (!DemoMonsterCase::read(path, replay, error))
        {
            aReason = "monster case: not read back: " + error;
            return false;
        }
        MONSTER_CHECK(replay.replayConfiguration != nullptr && replay.polygon0 == v0 && replay.polygon1 == v1);
        MONSTER_CHECK(replay.replayConfiguration->solverType == config.solverType && !replay.replayConfiguration->detectApertureOnly);
        // not a query of the region mode: it opens in the shadow mode, whose layout reads the same faces, not lifted
        MONSTER_CHECK(replay.mode == DemoConfiguration::SHADOW_DISCONTINUITY && replay.hasExplicitPolygons());
        float lift = -1.0f;
        std::unique_ptr<HelperTriangleMeshContainer> lighting(DemoHelper::createLightingScene(replay, &lift));
        MONSTER_CHECK(lighting != nullptr && countFaces(lighting.get()) == faces && lift == 0.0f);
        std::unique_ptr<HelperTriangleMeshContainer> shaft(DemoHelper::createRegionScene(replay));
        MONSTER_CHECK(shaft != nullptr && countFaces(shaft.get()) == faces);
        std::unique_ptr<GeometryOccluderSet> shaftOccluders(DemoHelper::createOccluderSet(shaft.get()));
        VisibilityExactQueryConfiguration again(*replay.replayConfiguration);
        again.monsterCaseFolder.clear();
        VisibilityQueryResult replayed;
        const VisibilityResult replayedAnswer = computeVisibility(shaftOccluders.get(), &replay.polygon0[0], replay.polygon0.size() / 3,
            &replay.polygon1[0], replay.polygon1.size() / 3, again, replayed);
        MONSTER_CHECK(replayed.isComplete() && replayedAnswer == answer);
        double replayedFormFactor = -1.0, replayedUndecided = -1.0;
        MONSTER_CHECK(replayed.computeFormFactor(replayedFormFactor, replayedUndecided));
        MONSTER_CHECK(std::abs(replayedFormFactor - formFactor) < 1e-9 && std::abs(replayedUndecided - undecided) < 1e-9);

        // past the time: the case too
        config.monsterCaseDepth = 0;
        config.monsterCaseSeconds = 1e-9;
        VisibilityQueryResult slow;
        computeVisibility(occluders.get(), &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, config, slow);
        MONSTER_CHECK(!slow.getMonsterCasePath().empty() && !slow.isComplete());
        std::ifstream slowInput(slow.getMonsterCasePath());
        const nlohmann::json slowRoot = nlohmann::json::parse(slowInput, nullptr, false);
        MONSTER_CHECK(slowRoot.is_object() && slowRoot["trigger"] == "time");

        std::cout << "  " << faces << " of " << sceneFaces << " faces in the case, " << root["depth"] << " splits deep; replayed "
                  << (replayedAnswer == VISIBLE ? "VISIBLE" : replayedAnswer == HIDDEN ? "HIDDEN" : "other") << ", form factor "
                  << replayedFormFactor << "% as the whole scene" << std::endl;
        std::filesystem::remove_all(folder);
        return true;
    }
}

bool MonsterCaseTest(std::string& aReason)
{
    return checkMonsterCase(aReason);
}
