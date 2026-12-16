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

namespace visilibDemo
{
    /* A set of occluders imported from disk, described by a JSON file of the occluder folder (see folder()): the name
    the Geometry combo shows, the geometry file and its format, and the starting values of the sliders of the
    Occluders section. A scene is known by its stem, the name of its JSON file without the extension: the case files
    and the tests refer to it by that stem. */
    struct DemoOccludersScene
    {
        /* The formats a description may name. Only those of isSupported are read: the others are listed in the
        folder ahead of their reader, and left out of the Geometry combo. */
        enum FileFormat
        {
            OBJ,
            GLB,
            FBX,
            FILE_FORMAT_COUNT
        };

        /* Whether the geometry of this format can be read (OBJ only, for now). */
        static bool isSupported(FileFormat aFormat);

        std::string name;               /* the label of the Geometry combo */
        std::string filename;           /* the geometry file, relative to the folder of the JSON file */
        FileFormat format = OBJ;
        float size = 1.0f;              /* the Size of the Occluders section */
        float rotationX = 0.0f;         /* the Rotation X, Y and Z of the Occluders section, in radians */
        float rotationY = 0.0f;
        float rotationZ = 0.0f;
        /* Whether the geometry is brought to the unit box when it is read, its degenerate faces dropped: what a model
        written in any units needs. The generated scenes are written where they belong, and keep this off. */
        bool fitToUnitBox = false;

        /* Not serialized: where the description was read from. */
        std::string stem;               /* the file name of the JSON file, without ".json" */
        std::string folderPath;         /* the folder of the JSON file */

        /* The geometry file, filename resolved against the folder of the JSON file. */
        std::string geometryPath() const;

        /* Reads a description, filling stem and folderPath from the path. False, with the description left as it was,
        when the file is missing or is not a JSON object; a key of the wrong type is reported and ignored. */
        bool read(const std::string& aJsonPath);

        /* Writes the description, every key whatever its value. */
        bool write(const std::string& aJsonPath) const;

        /* The description as a JSON document, without touching the disk. */
        std::string jsonString() const;

        static const char* formatName(FileFormat aFormat);

        /* The folder of the occluder descriptions: occluders/ in the data folder of the demo. */
        static std::string folder();

        /* The descriptions of a folder, sorted by name (the order of the Geometry combo). The files that do not read
        are reported and left out, and so, with aSupportedOnly, are those of a format that cannot be read yet. */
        static std::vector<DemoOccludersScene> list(const std::string& aFolder, bool aSupportedOnly = true);

        /* The description of the given stem in the occluder folder. False when there is none. */
        static bool find(const std::string& aStem, DemoOccludersScene& aScene);
    };
}
