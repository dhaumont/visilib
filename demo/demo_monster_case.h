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

#include <string>
#include "visilib.h"
#include "demo_helper.h"

namespace visilibDemo
{
    using visilib::VisibilityExactQueryConfiguration;

    /* A monster case written by the library (see HelperMonsterCase), opened in the demo to watch and run again its
    query: the region mode with the two polygons of the query (DemoConfiguration::polygon0, polygon1), the OBJ of its
    occluders read as it stands (occluderFile), and its configuration as the base of the queries
    (replayConfiguration).

    The settings of the interface that the case is read into, and put back on top of its configuration by
    applySettings: the arithmetic, the silhouette optimisation, the normalization, the tolerances, the occluder
    ordering and its rays, the confidence, embree, silent, and the monster case limits. The rest stays as the query
    had it, whatever the region mode would set: the solver, the light, the early stop, the large occluders, the
    minimum aperture, the measure, the post-processings, the clip of the occluders, the integer predicates, the
    symbolic perturbation. */
    class DemoMonsterCase
    {
    public:
        /* Whether the file is a monster case (a JSON object of kind visilib_monster_case). */
        static bool isMonsterCase(const std::string& aPath);

        /* Read the case into aConfiguration. False, aConfiguration untouched and anError saying why, when the file
        does not read, or its arithmetic is not built. */
        static bool read(const std::string& aPath, DemoConfiguration& aConfiguration, std::string& anError);

        /* The settings of aSettings that override the configuration of a case (see the class), written to aConfiguration. */
        static void applySettings(const DemoConfiguration& aSettings, VisibilityExactQueryConfiguration& aConfiguration);
    };
}
