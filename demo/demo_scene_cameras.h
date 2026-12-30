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

#include "demo_camera.h"

namespace visilibDemo
{
    /* A named camera of a scene: its mode, its vertical field of view in degrees and its pose (see DemoCamera::Pose). */
    struct DemoSceneCamera
    {
        std::string name;
        visilib::DemoCamera::Mode mode = visilib::DemoCamera::PERSPECTIVE;
        double fov = 45.0;
        visilib::DemoCamera::Pose pose;
    };

    /* The named cameras of a scene, in the order of their file: one JSON file per scene, cameras/<stem>.json in the data
    folder of the demo, <stem> being that of the occluder description (see DemoOccludersScene). The views to compare the
    algorithms from are saved there. The size of the image is not: it is that of the right view of the demo.

    The file may be edited by hand, to rename a camera for one. addToFile and removeFromFile read it again before they
    write it, and refuse to when something in it was not understood: writing would lose it. */
    class DemoSceneCameras
    {
    public:
        /* The folder of the camera files, and the file of a scene. */
        static std::string folder();
        static std::string path(const std::string& aStem);

        /* Reads the file; a missing file is an empty list. A camera without a valid name, position or direction, or
        with the name of another, is left out; another key of the wrong type keeps its default. False when anything was
        left out or ignored, or the file is not valid, anError saying what. */
        bool read(const std::string& aPath, std::string& anError);

        /* Writes the file through a temporary one, creating its folder. */
        bool write(const std::string& aPath, std::string& anError) const;

        /* The list read from the file, a camera added at its end or removed, and the file written. When false (anError
        says why), the file and this list are as they were. */
        bool addToFile(const std::string& aPath, const DemoSceneCamera& aCamera, std::string& anError);
        bool removeFromFile(const std::string& aPath, const std::string& aName, std::string& anError);

        /* False when the name is empty or already used. */
        bool add(const DemoSceneCamera& aCamera);
        bool remove(const std::string& aName);
        /* The camera of that name, null when there is none. */
        const DemoSceneCamera* find(const std::string& aName) const;
        /* The first of "camera 1", "camera 2"... not used. */
        std::string defaultName() const;

        const std::vector<DemoSceneCamera>& getCameras() const { return mCameras; }
        void clear() { mCameras.clear(); }

        static const char* modeName(visilib::DemoCamera::Mode aMode);

    private:
        std::vector<DemoSceneCamera> mCameras;
    };
}
