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

/* The occluder scenes of the demo, written to disk (see DemoAssetGenerator): every generated scene as an .obj and a
description, every model of demo/data as a description. The test writes them to the folder the demo and the other
tests read, then reads every description of that folder back, and checks that a generated scene reads back as the
very meshes it was written from, to the bit: the exact alignments of the degenerate scenes live in the last digit of
the floats. */

#include <algorithm>
#include <cstring>
#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "../demo/demo_helper.h"
#include "../demo/demo_occluders_scene.h"
#include "../demo/demo_asset_generator.h"
#include "test_definition.h"
#include "helper_triangle_mesh_container.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
    /* The same meshes, in the same order, with the same indices and the same vertices to the bit. */
    bool sameMeshes(const HelperTriangleMeshContainer& aWritten, const HelperTriangleMeshContainer& aRead, std::string& aReason)
    {
        const auto& written = aWritten.getMeshArray();
        const auto& read = aRead.getMeshArray();
        if (written.size() != read.size())
        {
            aReason = std::to_string(written.size()) + " meshes written, " + std::to_string(read.size()) + " read";
            return false;
        }
        for (size_t m = 0; m < written.size(); m++)
        {
            const std::vector<MathVector3f>& v0 = written[m]->getVertices();
            const std::vector<MathVector3f>& v1 = read[m]->getVertices();
            if (v0.size() != v1.size() || written[m]->getIndices() != read[m]->getIndices())
            {
                aReason = "mesh " + std::to_string(m) + ": not the same vertex count or faces";
                return false;
            }
            for (size_t i = 0; i < v0.size(); i++)
            {
                if (std::memcmp(&v0[i].x, &v1[i].x, sizeof(float)) != 0
                    || std::memcmp(&v0[i].y, &v1[i].y, sizeof(float)) != 0
                    || std::memcmp(&v0[i].z, &v1[i].z, sizeof(float)) != 0)
                {
                    aReason = "mesh " + std::to_string(m) + ", vertex " + std::to_string(i) + ": not the same float";
                    return false;
                }
            }
        }
        return true;
    }
}

bool CreateAssets(std::string& errorMessage)
{
    const std::string folder = DemoOccludersScene::folder();
    std::string message;
    if (!DemoAssetGenerator::createAssets(folder, message))
    {
        errorMessage = message;
        return false;
    }
    std::cout << "    " << message << std::endl;

    // every description of the folder reads, and so does its geometry
    const std::vector<DemoOccludersScene> scenes = DemoOccludersScene::list(folder);
    /* The scenes the generator writes must read. The other descriptions of the folder (models of the data folder not
    in the repository, formats not read yet) are only parsed: list leaves out the formats that cannot be read. */
    std::vector<std::string> owned = DemoAssetGenerator::generatedStems();
    const std::vector<std::string> imported = DemoAssetGenerator::importedStems();
    owned.insert(owned.end(), imported.begin(), imported.end());
    size_t found = 0;
    for (const DemoOccludersScene& scene : scenes)
    {
        if (std::find(owned.begin(), owned.end(), scene.stem) == owned.end())
            continue;
        found++;
        HelperTriangleMeshContainer* container = DemoHelper::loadOccluders(scene, 1.0f);
        if (container == nullptr)
        {
            errorMessage = scene.stem + ": " + scene.geometryPath() + " does not read";
            return false;
        }
        delete container;
    }
    if (found != owned.size())
    {
        errorMessage = std::to_string(found) + " of the " + std::to_string(owned.size()) + " scenes written read back from " + folder;
        return false;
    }

    // a generated scene reads back as it was written
    for (const std::string& stem : DemoAssetGenerator::generatedStems())
    {
        HelperTriangleMeshContainer* written = DemoAssetGenerator::generate(stem);
        HelperTriangleMeshContainer* read = DemoHelper::loadOccluders(stem, 1.0f);
        std::string reason = read == nullptr ? std::string("does not read") : std::string();
        const bool same = read != nullptr && sameMeshes(*written, *read, reason);
        delete written;
        delete read;
        if (!same)
        {
            errorMessage = stem + ": " + reason;
            return false;
        }
    }
    return true;
}

/* The portal scenes of Teller's antipenumbra paper (DemoAssetGenerator::buildPortalScene): the light of the data
lands on the demo's default light (same plane, center and circumradius as S at phi0 = eta0 = 0), each portal is a hole
inside its wall, and no wall cuts through another (adjacent walls only meet along the line their planes share). */
bool AntipenumbraScenes(std::string& errorMessage)
{
    DemoConfiguration configuration;
    std::vector<float> v0, v1;
    DemoHelper::generateRegionQuery(configuration, v0, v1);
    MathVector3d lightCenter = MathVector3d::Zero();
    for (size_t i = 0; i < v0.size(); i += 3)
        lightCenter += MathVector3d(v0[i], v0[i + 1], v0[i + 2]) * (3.0 / (double)v0.size());
    double lightRadius = 0;
    for (size_t i = 0; i < v0.size(); i += 3)
        lightRadius = std::max(lightRadius, (MathVector3d(v0[i], v0[i + 1], v0[i + 2]) - lightCenter).getNorm());

    for (const std::string stem : { "antipenumbra_dc2", "antipenumbra_good4" })
    {
        DemoAssetGenerator::PortalScene scene;
        std::string reason;
        if (!DemoAssetGenerator::buildPortalScene(stem, scene, reason))
        {
            errorMessage = stem + ": " + reason;
            return false;
        }
        if (scene.holes.size() != 3 || scene.walls.size() != 3 || scene.triangles.size() != 3)
        {
            errorMessage = stem + ": " + std::to_string(scene.walls.size()) + " walls instead of 3";
            return false;
        }

        MathVector3d center = MathVector3d::Zero();
        for (const MathVector3d& v : scene.light)
            center += v * (1.0 / (double)scene.light.size());
        double radius = 0, offPlane = 0;
        for (const MathVector3d& v : scene.light)
        {
            radius = std::max(radius, (v - center).getNorm());
            offPlane = std::max(offPlane, std::fabs(v.x - lightCenter.x));
        }
        if ((center - lightCenter).getNorm() > 1e-6 || std::fabs(radius - lightRadius) > 1e-6 || offPlane > 1e-6)
        {
            std::ostringstream message;
            message << stem << ": the light is centered on " << center << ", radius " << radius << ", off its plane by "
                << offPlane << "; the demo light on " << lightCenter << ", radius " << lightRadius;
            errorMessage = message.str();
            return false;
        }

        /* No wall edge passes strictly through another wall. */
        for (size_t i = 0; i < scene.walls.size(); i++)
        {
            for (size_t j = 0; j < scene.walls.size(); j++)
            {
                if (i == j)
                    continue;
                const std::vector<MathVector3d>& target = scene.walls[j];
                MathVector3d normal = MathVector3d::cross(target[1] - target[0], target[2] - target[0]);
                normal.normalize();
                const std::vector<MathVector3d>& wall = scene.walls[i];
                for (size_t e = 0; e < wall.size(); e++)
                {
                    const MathVector3d& p = wall[e];
                    const MathVector3d& q = wall[(e + 1) % wall.size()];
                    const double dp = normal.dot(p - target[0]), dq = normal.dot(q - target[0]);
                    if (!((dp > 1e-9 && dq < -1e-9) || (dp < -1e-9 && dq > 1e-9)))
                        continue;
                    const MathVector3d x = p + (q - p) * (dp / (dp - dq));
                    bool inside = true;
                    for (size_t k = 0; k < target.size() && inside; k++)
                        inside = MathVector3d::cross(target[(k + 1) % target.size()] - target[k], x - target[k]).dot(normal) > 1e-9;
                    if (inside)
                    {
                        errorMessage = stem + ": wall " + std::to_string(i + 1) + " cuts through wall " + std::to_string(j + 1);
                        return false;
                    }
                }
            }
        }
        std::cout << "    " << stem << ": 3 portals, walls of " << scene.walls[0].size() << ", " << scene.walls[1].size()
            << ", " << scene.walls[2].size() << " sides, " << (scene.triangles[0].size() + scene.triangles[1].size()
            + scene.triangles[2].size()) / 3 << " triangles" << std::endl;
    }
    return true;
}
