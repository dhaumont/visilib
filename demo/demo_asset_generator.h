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

#pragma once

#include <string>
#include <vector>

#include "math_vector_3.h"

namespace visilib
{
    class HelperTriangleMeshContainer;
}

namespace visilibDemo
{
    /* The occluder scenes the demo and the tests read, made once and written to disk: every generated scene as an
    .obj and its DemoOccludersScene description, every model of the data folder as a description pointing at its file.
    Run by the CreateAssets test; what it writes is committed, so that the demo needs no test run. The output does not
    change from one run to the next: the scenes drawing on rand() reseed it, each with a seed of its own. */
    class DemoAssetGenerator
    {
    public:
        /* Writes every scene in aFolder (DemoOccludersScene::folder() for the demo), creating the folder. */
        static bool createAssets(const std::string& aFolder, std::string& aMessage);

        /* The geometry of a generated scene, as written to its .obj (nullptr for an unknown stem). */
        static visilib::HelperTriangleMeshContainer* generate(const std::string& aStem);

        /* The stems of the generated scenes, and of the imported models. */
        static std::vector<std::string> generatedStems();
        static std::vector<std::string> importedStems();

        /* A portal scene of Teller's antipenumbra paper (previous_work/antipenumbra.pdf, figures 3 and 4): a sequence
        of convex portals, each a hole in a wall, the walls slices of one box. The first contour of the data is the
        light: it is moved onto the demo's default light (phi0 = eta0 = 0, globalScaling 1, size 0.1: centered on
        (-1, 0, 0) in the plane x = -1, circumradius 0.1) and left out of the scene. */
        struct PortalScene
        {
            std::vector<visilib::MathVector3d> light;                   /**< The first contour, moved onto the demo light. */
            std::vector<std::vector<visilib::MathVector3d>> holes;      /**< The portals, in their order away from the light. */
            std::vector<std::vector<visilib::MathVector3d>> walls;      /**< The wall of each portal, a convex polygon. */
            std::vector<std::vector<visilib::MathVector3d>> triangles;  /**< The triangles of each wall, three vertices each. */
        };

        /* The portal scene of a generated stem (antipenumbra_dc2, antipenumbra_good4); false, with the reason, for
        another stem or when a check of the construction fails (a hole outside its wall, triangles not covering the
        wall less the hole). */
        static bool buildPortalScene(const std::string& aStem, PortalScene& aScene, std::string& aReason);
    };
}
