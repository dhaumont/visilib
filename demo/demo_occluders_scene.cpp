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
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

#include "demo_occluders_scene.h"
#include "demo_helper.h"
/* Included by path relative to this file, as in demo_helper.cpp, for the test target. */
#include "external/json/json.hpp"

using namespace visilibDemo;

namespace
{
    /* The shortest decimal that reads back as the same float, so that 0.1f is written 0.1. */
    double asJsonNumber(float aValue)
    {
        for (int digits = 1; digits <= std::numeric_limits<float>::max_digits10; ++digits)
        {
            std::ostringstream text;
            text << std::setprecision(digits) << aValue;
            if (std::strtof(text.str().c_str(), nullptr) == aValue)
                return std::strtod(text.str().c_str(), nullptr);
        }
        return static_cast<double>(aValue);
    }

    void warnType(const nlohmann::json& aRoot, const char* aKey, const std::string& aPath)
    {
        if (aRoot.contains(aKey))
            std::cerr << "occluders: '" << aPath << "': key '" << aKey << "' has an unexpected type (" << aRoot[aKey].type_name() << ")" << std::endl;
    }

    void readString(const nlohmann::json& aRoot, const char* aKey, std::string& aValue, const std::string& aPath)
    {
        if (aRoot.contains(aKey) && aRoot[aKey].is_string()) aValue = aRoot[aKey].get<std::string>();
        else warnType(aRoot, aKey, aPath);
    }

    void readBool(const nlohmann::json& aRoot, const char* aKey, bool& aValue, const std::string& aPath)
    {
        if (aRoot.contains(aKey) && aRoot[aKey].is_boolean()) aValue = aRoot[aKey].get<bool>();
        else warnType(aRoot, aKey, aPath);
    }

    void readFloat(const nlohmann::json& aRoot, const char* aKey, float& aValue, const std::string& aPath)
    {
        if (aRoot.contains(aKey) && aRoot[aKey].is_number() && std::isfinite(aRoot[aKey].get<double>()))
            aValue = static_cast<float>(aRoot[aKey].get<double>());
        else warnType(aRoot, aKey, aPath);
    }

    std::string baseName(const std::string& aPath)
    {
        const size_t slash = aPath.find_last_of("/\\");
        return slash == std::string::npos ? aPath : aPath.substr(slash + 1);
    }

    std::string folderOf(const std::string& aPath)
    {
        const size_t slash = aPath.find_last_of("/\\");
        return slash == std::string::npos ? std::string(".") : aPath.substr(0, slash);
    }
}

std::string DemoOccludersScene::geometryPath() const
{
    if (!filename.empty() && (filename[0] == '/' || filename[0] == '\\' || (filename.size() > 1 && filename[1] == ':')))
        return filename;
    return (folderPath.empty() ? std::string(".") : folderPath) + "/" + filename;
}

const char* DemoOccludersScene::formatName(FileFormat aFormat)
{
    switch (aFormat)
    {
    case OBJ: return "obj";
    case GLB: return "glb";
    case FBX: return "fbx";
    default: return "unknown";
    }
}

bool DemoOccludersScene::isSupported(FileFormat aFormat)
{
    // the formats with a reader: extended as readers are added
    static const FileFormat supported[] = { OBJ, GLB };
    for (FileFormat format : supported)
    {
        if (format == aFormat)
            return true;
    }
    return false;
}

bool DemoOccludersScene::read(const std::string& aJsonPath)
{
    std::ifstream input(aJsonPath.c_str());
    if (!input.is_open())
        return false;

    nlohmann::json root = nlohmann::json::parse(input, nullptr, false);
    if (root.is_discarded() || !root.is_object())
    {
        std::cerr << "occluders: '" << aJsonPath << "' is not a valid JSON object" << std::endl;
        return false;
    }

    DemoOccludersScene scene;
    const std::string fileName = baseName(aJsonPath);
    scene.stem = fileName.size() > 5 && fileName.compare(fileName.size() - 5, 5, ".json") == 0 ? fileName.substr(0, fileName.size() - 5) : fileName;
    scene.folderPath = folderOf(aJsonPath);
    scene.name = scene.stem;

    readString(root, "name", scene.name, aJsonPath);
    readString(root, "filename", scene.filename, aJsonPath);

    std::string format = formatName(OBJ);
    readString(root, "format", format, aJsonPath);
    bool known = false;
    for (int i = 0; i < FILE_FORMAT_COUNT; i++)
    {
        if (format == formatName(FileFormat(i)))
        {
            scene.format = FileFormat(i);
            known = true;
        }
    }
    if (!known)
    {
        std::cerr << "occluders: '" << aJsonPath << "': unknown format '" << format << "'" << std::endl;
        return false;
    }

    readFloat(root, "size", scene.size, aJsonPath);
    readFloat(root, "rotationX", scene.rotationX, aJsonPath);
    readFloat(root, "rotationY", scene.rotationY, aJsonPath);
    readFloat(root, "rotationZ", scene.rotationZ, aJsonPath);
    readBool(root, "fitToUnitBox", scene.fitToUnitBox, aJsonPath);

    if (scene.filename.empty())
    {
        std::cerr << "occluders: '" << aJsonPath << "' names no geometry file" << std::endl;
        return false;
    }

    *this = scene;
    return true;
}

std::string DemoOccludersScene::jsonString() const
{
    nlohmann::ordered_json root;
    root["name"] = name;
    root["filename"] = filename;
    root["format"] = formatName(format);
    root["size"] = asJsonNumber(size);
    root["rotationX"] = asJsonNumber(rotationX);
    root["rotationY"] = asJsonNumber(rotationY);
    root["rotationZ"] = asJsonNumber(rotationZ);
    root["fitToUnitBox"] = fitToUnitBox;
    return root.dump(2);
}

bool DemoOccludersScene::write(const std::string& aJsonPath) const
{
    std::ofstream output(aJsonPath.c_str());
    if (!output.is_open())
    {
        std::cerr << "occluders: cannot write '" << aJsonPath << "'" << std::endl;
        return false;
    }
    output << jsonString() << std::endl;
    return output.good();
}

std::string DemoOccludersScene::folder()
{
    return DemoHelper::dataFolder() + "/occluders";
}

std::vector<DemoOccludersScene> DemoOccludersScene::list(const std::string& aFolder, bool aSupportedOnly)
{
    std::vector<DemoOccludersScene> scenes;
    for (const std::string& file : DemoHelper::listJsonFiles(aFolder))
    {
        DemoOccludersScene scene;
        if (scene.read(aFolder + "/" + file) && (!aSupportedOnly || isSupported(scene.format)))
            scenes.push_back(scene);
    }
    std::stable_sort(scenes.begin(), scenes.end(),
        [](const DemoOccludersScene& a, const DemoOccludersScene& b) { return a.name < b.name; });
    return scenes;
}

bool DemoOccludersScene::find(const std::string& aStem, DemoOccludersScene& aScene)
{
    return !aStem.empty() && aScene.read(folder() + "/" + aStem + ".json");
}
