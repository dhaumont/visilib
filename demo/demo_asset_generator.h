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
    };
}
