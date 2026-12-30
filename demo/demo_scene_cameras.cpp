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

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>

#include "demo_scene_cameras.h"
#include "demo_helper.h"
/* Included by path relative to this file, as in demo_helper.cpp, for the test target. */
#include "external/json/json.hpp"

using namespace visilibDemo;
using visilib::DemoCamera;

namespace
{
    void addError(std::string& anError, const std::string& aMessage)
    {
        anError += (anError.empty() ? "" : "; ") + aMessage;
    }

    /* Three finite numbers. */
    bool readVector(const nlohmann::json& aCamera, const char* aKey, double aVector[3])
    {
        if (!aCamera.contains(aKey) || !aCamera[aKey].is_array() || aCamera[aKey].size() != 3)
            return false;
        double v[3];
        for (int k = 0; k < 3; k++)
        {
            if (!aCamera[aKey][k].is_number())
                return false;
            v[k] = aCamera[aKey][k].get<double>();
            if (!std::isfinite(v[k]))
                return false;
        }
        std::copy(v, v + 3, aVector);
        return true;
    }

    bool isZero(const double aVector[3])
    {
        return aVector[0] == 0.0 && aVector[1] == 0.0 && aVector[2] == 0.0;
    }

    /* A number above 0, the value kept and the key reported when it is anything else. */
    void readPositive(const nlohmann::json& aCamera, const char* aKey, double& aValue, const std::string& aName, std::string& anError)
    {
        if (!aCamera.contains(aKey))
            return;
        const double value = aCamera[aKey].is_number() ? aCamera[aKey].get<double>() : 0.0;
        if (value > 0.0 && std::isfinite(value))
            aValue = value;
        else
            addError(anError, "'" + aName + "': invalid " + aKey);
    }
}

const char* DemoSceneCameras::modeName(DemoCamera::Mode aMode)
{
    switch (aMode)
    {
    case DemoCamera::ORTHO: return "ortho";
    case DemoCamera::PERSPECTIVE: return "perspective";
    case DemoCamera::WALK: return "walk";
    default: return "unknown";
    }
}

std::string DemoSceneCameras::folder()
{
    return DemoHelper::dataFolder() + "/cameras";
}

std::string DemoSceneCameras::path(const std::string& aStem)
{
    return folder() + "/" + aStem + ".json";
}

bool DemoSceneCameras::read(const std::string& aPath, std::string& anError)
{
    mCameras.clear();
    anError.clear();
    std::error_code code;
    if (!std::filesystem::exists(aPath, code) && !code)
        return true;
    std::ifstream input(aPath.c_str());
    if (!input.is_open())
    {
        anError = "the file cannot be read";
        return false;
    }
    const nlohmann::json root = nlohmann::json::parse(input, nullptr, false);
    if (root.is_discarded() || !root.is_object() || !root.contains("cameras") || !root["cameras"].is_array())
    {
        anError = "not a valid JSON list of cameras";
        return false;
    }

    size_t index = 0;
    for (const nlohmann::json& entry : root["cameras"])
    {
        index++;
        DemoSceneCamera camera;
        if (!entry.is_object() || !entry.contains("name") || !entry["name"].is_string() || entry["name"].get<std::string>().empty())
        {
            addError(anError, "camera number " + std::to_string(index) + " left out: no name");
            continue;
        }
        camera.name = entry["name"].get<std::string>();
        if (!readVector(entry, "position", camera.pose.position) || !readVector(entry, "direction", camera.pose.direction) || isZero(camera.pose.direction))
        {
            addError(anError, "'" + camera.name + "' left out: invalid position or direction");
            continue;
        }
        if (entry.contains("up") && (!readVector(entry, "up", camera.pose.up) || isZero(camera.pose.up)))
        {
            camera.pose.up[0] = camera.pose.up[1] = 0.0;
            camera.pose.up[2] = 1.0;
            addError(anError, "'" + camera.name + "': invalid up");
        }
        if (entry.contains("type"))
        {
            bool known = false;
            for (int mode = 0; mode < int(DemoCamera::MODE_COUNT); mode++)
            {
                if (entry["type"].is_string() && entry["type"].get<std::string>() == modeName(DemoCamera::Mode(mode)))
                {
                    camera.mode = DemoCamera::Mode(mode);
                    known = true;
                }
            }
            if (!known)
                addError(anError, "'" + camera.name + "': invalid type");
        }
        readPositive(entry, "fov", camera.fov, camera.name, anError);
        readPositive(entry, "zoom", camera.pose.zoom, camera.name, anError);
        if (!add(camera))
            addError(anError, "'" + camera.name + "' left out: the name is used twice");
    }
    return anError.empty();
}

bool DemoSceneCameras::write(const std::string& aPath, std::string& anError) const
{
    nlohmann::ordered_json root;
    root["cameras"] = nlohmann::ordered_json::array();
    for (const DemoSceneCamera& camera : mCameras)
    {
        const DemoCamera::Pose& pose = camera.pose;
        nlohmann::ordered_json entry;
        entry["name"] = camera.name;
        entry["type"] = modeName(camera.mode);
        entry["position"] = { pose.position[0], pose.position[1], pose.position[2] };
        entry["direction"] = { pose.direction[0], pose.direction[1], pose.direction[2] };
        entry["up"] = { pose.up[0], pose.up[1], pose.up[2] };
        entry["fov"] = camera.fov;
        entry["zoom"] = pose.zoom;
        root["cameras"].push_back(entry);
    }

    std::error_code code;
    const std::filesystem::path folderPath = std::filesystem::path(aPath).parent_path();
    if (!folderPath.empty())
        std::filesystem::create_directories(folderPath, code);
    const std::string temporary = aPath + ".tmp";
    {
        std::ofstream output(temporary.c_str());
        // a name typed with bytes that are not UTF-8 is written with replacement characters, not thrown at
        output << root.dump(2, ' ', false, nlohmann::json::error_handler_t::replace) << std::endl;
        output.close();
        if (!output)
        {
            std::filesystem::remove(temporary, code);
            anError = "cannot write " + temporary;
            return false;
        }
    }
    std::filesystem::rename(temporary, aPath, code);
    if (code)
    {
        anError = "cannot write " + aPath + ": " + code.message();
        std::filesystem::remove(temporary, code);
        return false;
    }
    return true;
}

bool DemoSceneCameras::addToFile(const std::string& aPath, const DemoSceneCamera& aCamera, std::string& anError)
{
    DemoSceneCameras cameras;
    if (!cameras.read(aPath, anError))
        return false;
    if (!cameras.add(aCamera))
    {
        anError = aCamera.name.empty() ? "the name is empty" : "'" + aCamera.name + "' exists already";
        return false;
    }
    if (!cameras.write(aPath, anError))
        return false;
    *this = cameras;
    return true;
}

bool DemoSceneCameras::removeFromFile(const std::string& aPath, const std::string& aName, std::string& anError)
{
    DemoSceneCameras cameras;
    if (!cameras.read(aPath, anError))
        return false;
    if (!cameras.remove(aName))
    {
        anError = "'" + aName + "' is not in the file any more";
        return false;
    }
    if (!cameras.write(aPath, anError))
        return false;
    *this = cameras;
    return true;
}

bool DemoSceneCameras::add(const DemoSceneCamera& aCamera)
{
    if (aCamera.name.empty() || find(aCamera.name) != nullptr)
        return false;
    mCameras.push_back(aCamera);
    return true;
}

bool DemoSceneCameras::remove(const std::string& aName)
{
    const auto last = std::remove_if(mCameras.begin(), mCameras.end(), [&aName](const DemoSceneCamera& aCamera) { return aCamera.name == aName; });
    const bool found = last != mCameras.end();
    mCameras.erase(last, mCameras.end());
    return found;
}

const DemoSceneCamera* DemoSceneCameras::find(const std::string& aName) const
{
    for (const DemoSceneCamera& camera : mCameras)
    {
        if (camera.name == aName)
            return &camera;
    }
    return nullptr;
}

std::string DemoSceneCameras::defaultName() const
{
    int number = 1;
    while (find("camera " + std::to_string(number)) != nullptr)
        number++;
    return "camera " + std::to_string(number);
}
