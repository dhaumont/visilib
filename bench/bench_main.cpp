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
/* The benchmark program: the bakes and the images of the scene rendering mode of the demo, measured without its window.
It writes raw data only, from which scripts/benchmark.py computes its metrics.

    visilibBench defaults [--scene STEM] [--case C]
        the settings of the scene rendering mode, as a JSON document on the standard output; with a scene, with the size
        and the rotations its description starts it with; with a case file, as the demo reads it (the keys of the older
        files translated, or left out)
    visilibBench bake --config C --out DIR [--max-seconds S] [--max-sides N] [--cameras F]
        a fresh bake of the settings C, stopped after S seconds or N sides: bake.vbake, receivers.csv (a row per side of
        a receiver), then bake.json. With cameras, the receivers seen by the first one (1024 x 768) come first, front to
        back, as in the demo. On one thread, N sides are always the same ones: the same work for a profile
    visilibBench simplify --config C --bake B --out FILE [--points N] [--empty 1]
        the bake B with its split trees simplified (VisibilitySplitTree::simplify), written to FILE, which may be B; and what it
        gains, as a JSON document on the standard output: the nodes, the bytes, the time, and at N points of each receiver
        (16) the nodes visited, the time and the largest difference before and after, of the light and of the areas of the
        light seen, hidden and undecided. With --empty 1, the cells the solver found without real lines go too
    visilibBench check --config C --cameras F --images I
        read them, and measure nothing: an error says what is wrong
    visilibBench reference --config C --cameras F --images I --references DIR [--renew-before T]
        the reference images of I that are missing in DIR, or older than T (in seconds since 1970)
    visilibBench render --config C --bake B --cameras F --images I --references DIR --out DIR [--pictures DIR]
        the images I of the bake B, compared with their references: a line added to images.jsonl for each, and its PNG
        files, <camera>/<width>x<height>/<name>.png in the folder of the pictures (images in the output folder by default)

C is a case file of the demo, F a file of saved cameras (see DemoSceneCameras). I is a JSON object:
    repeat              the times each image is measured (1)
    supersampling       the view rays per pixel: this many, squared (1)
    shading, intensity  "irradiance" or "visibility_ratio", and the factor of the light (1): of every PNG file
    png                 false: no PNG file of the images nor of their errors
    errorScale          the difference of the visible share of the light drawn white in the error images (0.1)
    referenceSamples    2048
    images              the images: objects with id (copied to the output), camera, width, height, name (that of the file),
                        method ("split_tree", "monte_carlo", "lazy" or "soft_shadow_volume") and samples (64)

Exit status: 0 done, 1 error, 2 stopped by the time limit (what was written so far is valid). */

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "visilib.h"
#include "helper_binary_stream.h"
#include "../demo/demo_bake_file.h"
#include "../demo/demo_camera.h"
#include "../demo/demo_helper.h"
#include "../demo/demo_image_file.h"
#include "../demo/demo_occluders_scene.h"
#include "../demo/demo_raytracer.h"
#include "../demo/demo_scene_baker.h"
#include "../demo/demo_scene_cameras.h"
#include "../demo/demo_scene_setup.h"
#include "../demo/external/json/json.hpp"

using namespace visilib;
using namespace visilibDemo;

namespace
{
    typedef nlohmann::ordered_json Json;
    typedef std::chrono::steady_clock Clock;

    enum ExitStatus
    {
        DONE = 0,
        FAILED = 1,
        STOPPED = 2
    };

    /* The seed of the reference images: another one than that of the images (0), whose samples they must not share. */
    const unsigned cReferenceSeed = 0x5bd1e995u;

    double getSeconds(const Clock::time_point& aStart)
    {
        return std::chrono::duration<double>(Clock::now() - aStart).count();
    }

    /* The time of day, in seconds since 1970. */
    double getDate()
    {
        return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
    }

    std::string toHex(uint64_t aValue)
    {
        std::ostringstream text;
        text << std::hex << std::setw(16) << std::setfill('0') << aValue;
        return text.str();
    }

    /* The options of the command line: --name value, or --name alone for a flag. */
    class Options
    {
    public:
        Options(int aCount, char** someArguments, const std::set<std::string>& someNames, const std::set<std::string>& someFlags)
        {
            for (int i = 2; i < aCount; i++)
            {
                const std::string argument = someArguments[i];
                const std::string name = argument.compare(0, 2, "--") == 0 ? argument.substr(2) : "";
                if (someFlags.count(name) != 0)
                    mValues[name] = "1";
                else if (someNames.count(name) != 0 && i + 1 < aCount)
                    mValues[name] = someArguments[++i];
                else
                    throw std::runtime_error("unexpected argument, or option without its value: " + argument);
            }
        }

        bool has(const std::string& aName) const { return mValues.count(aName) != 0; }

        const std::string& get(const std::string& aName) const
        {
            const auto found = mValues.find(aName);
            if (found == mValues.end())
                throw std::runtime_error("missing option --" + aName);
            return found->second;
        }

    private:
        std::map<std::string, std::string> mValues;
    };

    Json readJson(const std::string& aPath)
    {
        std::ifstream input(aPath);
        if (!input.is_open())
            throw std::runtime_error("cannot read " + aPath);
        Json root = Json::parse(input, nullptr, false);
        if (root.is_discarded() || !root.is_object())
            throw std::runtime_error(aPath + " is not a JSON object");
        return root;
    }

    /* Written beside, then renamed: a file that exists is whole. */
    void writeFile(const std::string& aPath, const std::string& someBytes)
    {
        const std::string temporary = aPath + ".tmp";
        {
            std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
            output << someBytes;
            output.close();
            if (!output)
                throw std::runtime_error("cannot write " + temporary);
        }
        std::filesystem::rename(temporary, aPath);
    }

    /* The settings of the file against those that were read from it: a value out of its range, or of the wrong type, is
    replaced by the reader of the demo, and another setting than the one asked for would be measured. */
    void checkSettings(const Json& aGiven, const Json& aRead, const std::string& aPath)
    {
        for (auto it = aGiven.begin(); it != aGiven.end(); ++it)
        {
            const std::string path = aPath.empty() ? it.key() : aPath + "." + it.key();
            if (!aRead.contains(it.key()))
                continue;
            const Json& read = aRead[it.key()];
            if (it.value().is_object() && read.is_object())
                checkSettings(it.value(), read, path);
            else if (it.value().is_number() && read.is_number())
            {
                const double a = it.value().get<double>(), b = read.get<double>();   // some are kept in single precision
                if (std::fabs(a - b) > 1e-6 * std::max(std::fabs(a), std::fabs(b)))
                    throw std::runtime_error("the setting " + path + " cannot be " + it.value().dump() + " (read as " + read.dump() + ")");
            }
            else if (path != "view.matrix" && it.value() != read)
                throw std::runtime_error("the setting " + path + " cannot be " + it.value().dump() + " (read as " + read.dump() + ")");
        }
    }

    /* The settings, and what they make: the occluders, the light and the ground. */
    struct Scene
    {
        DemoConfiguration configuration;
        std::unique_ptr<HelperTriangleMeshContainer> container;
        std::vector<float> light, ground;
        VisibilityLightGeometry geometry;
        std::string message;          /* what the split of the geometry did */
        DemoSceneSetup::EnlargedGround enlargedGround;

        void build()
        {
            const DemoConfiguration& c = configuration;
            container.reset(DemoSceneSetup::createScene(c, nullptr, message));
            if (container == nullptr)
                throw std::runtime_error("no occluders read for '" + c.occluders + "'");
            DemoSceneSetup::generateLightingPolygons(c, container.get(), light, ground);
            if (!DemoSceneSetup::getSceneLight(c, light, ground, geometry))
                throw std::runtime_error("these settings have no light, or no ground");
        }

        void read(const std::string& aPath)
        {
            const Json given = readJson(aPath);
            configuration = DemoConfiguration::defaultsFor(DemoConfiguration::SCENE_RENDERING);
            configuration.readConfig(aPath);
            checkSettings(given, Json::parse(configuration.jsonString()), "");
            if (!configuration.isSceneRendering())
                throw std::runtime_error("the mode of the settings must be the scene rendering, or the ambient occlusion");
            if (configuration.monteCarlo)
                throw std::runtime_error("the setting monteCarlo is of the queries of the other modes: ask for a monte_carlo image");
            if (!VisibilityExactQueryConfiguration::isAvailable(configuration.precisionType))
                throw std::runtime_error("the program was built without the arithmetic of the settings");
        }

        /* The ground of an image that reads no bake, as a bake would enlarge it (none when the settings have none). */
        std::vector<MathVector3d> getGround()
        {
            const DemoConfiguration& c = configuration;
            if (!c.hasSceneGround())
                return std::vector<MathVector3d>();
            if (c.isAmbientOcclusion() || !c.isReceiverEnlarged())
                return geometry.getReceiver();
            return enlargedGround.get(c, container.get(), light, ground, DemoSceneSetup::makeQueryConfiguration(c), geometry.getReceiver());
        }

        /* The box of what is seen: it gives the clipping planes of the perspective views, as in the demo. */
        GeometryAABBd getBounds(const std::vector<MathVector3d>& aGround) const
        {
            GeometryAABBd bounds;
            for (const HelperTriangleMesh* mesh : container->getMeshArray())
                for (const MathVector3f& p : mesh->getVertices())
                    bounds.grow(convert<MathVector3d>(p));
            for (const std::vector<MathVector3d>& polygon : { DemoSceneSetup::toPoints(light), DemoSceneSetup::toPoints(ground), aGround })
                for (const MathVector3d& p : polygon)
                    bounds.grow(p);
            return bounds;
        }
    };

    /* An image to render, and what every image of the run shares. */
    struct ImageRequest
    {
        Json id;
        std::string name;
        std::string camera;
        std::string methodName;
        DemoRayTracer::Method method = DemoRayTracer::SPLIT_TREE;
        int width = 0, height = 0, samples = 64;
    };

    struct ImageRun
    {
        int repeat = 1, supersampling = 1, referenceSamples = 2048;
        DemoRayTracer::Shading shading = DemoRayTracer::IRRADIANCE;
        double intensity = 1.0, errorScale = 0.1;
        bool png = true;
        std::vector<ImageRequest> images;

        void read(const std::string& aPath)
        {
            const Json root = readJson(aPath);
            auto fail = [&aPath](const std::string& aWhat) { throw std::runtime_error(aPath + ": " + aWhat); };
            repeat = root.value("repeat", repeat);
            supersampling = root.value("supersampling", supersampling);
            referenceSamples = root.value("referenceSamples", referenceSamples);
            intensity = root.value("intensity", intensity);
            errorScale = root.value("errorScale", errorScale);
            png = root.value("png", png);
            const std::string shadingName = root.value("shading", std::string("irradiance"));
            if (shadingName == "visibility_ratio")
                shading = DemoRayTracer::VISIBILITY_RATIO;
            else if (shadingName != "irradiance")
                fail("shading must be irradiance or visibility_ratio");
            if (repeat < 1 || supersampling < 1 || supersampling > 8 || referenceSamples < 1 || !(intensity >= 0.0) || !(errorScale > 0.0))
                fail("repeat, supersampling (1 to 8), referenceSamples, intensity or errorScale out of range");
            static const std::map<std::string, DemoRayTracer::Method> cMethods = { { "split_tree", DemoRayTracer::SPLIT_TREE },
                { "monte_carlo", DemoRayTracer::MONTE_CARLO }, { "lazy", DemoRayTracer::LAZY }, { "soft_shadow_volume", DemoRayTracer::SOFT_SHADOW_VOLUME } };
            if (!root.contains("images") || !root["images"].is_array())
                fail("no list of images");
            for (const Json& image : root["images"])
            {
                ImageRequest request;
                request.id = image.contains("id") ? image["id"] : Json();
                request.camera = image.value("camera", std::string());
                request.methodName = image.value("method", std::string());
                request.name = image.value("name", request.methodName);
                request.width = image.value("width", 0);
                request.height = image.value("height", 0);
                request.samples = image.value("samples", request.samples);
                const auto found = cMethods.find(request.methodName);
                if (found == cMethods.end())
                    fail("unknown method '" + request.methodName + "'");
                request.method = found->second;
                if (request.width < 16 || request.height < 16 || request.width > 16384 || request.height > 16384 || request.samples < 1 || request.samples > 4096)
                    fail("the size of an image is of 16 to 16384 pixels, its samples 1 to 4096");
                images.push_back(request);
            }
        }
    };

    /* A name as a file name: what is not a letter, a digit, a dot, a plus or a minus becomes _. The same rule as that of
    scripts/benchmark.py. */
    std::string toFileName(const std::string& aName)
    {
        std::string name = aName;
        for (char& c : name)
            if (!((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '.' || c == '-' || c == '+' || (c & 0x80) != 0))
                c = '_';
        return name;
    }

    DemoSceneCameras readCameras(const std::string& aPath)
    {
        DemoSceneCameras cameras;
        std::string error;
        if (!std::filesystem::exists(aPath) || !cameras.read(aPath, error))
            throw std::runtime_error("the cameras " + aPath + ": " + (error.empty() ? "no file" : error));
        return cameras;
    }

    const DemoSceneCamera& findCamera(const DemoSceneCameras& someCameras, const std::string& aName)
    {
        const DemoSceneCamera* camera = someCameras.find(aName);
        if (camera == nullptr)
            throw std::runtime_error("no camera named '" + aName + "'");
        return *camera;
    }

    /* The saved camera, its image filling the view: a view of the demo of that size shows the same. */
    DemoCamera makeCamera(const DemoSceneCamera& aCamera, double aScaling, int aWidth, int aHeight, const GeometryAABBd& someBounds)
    {
        DemoCamera camera;
        const double distance = DemoCamera::getPoseDistance(aCamera.mode, aScaling, aCamera.fov, aWidth, aHeight);
        DemoCamera::getPoseModelview(aCamera.pose, distance, aScaling, camera.modelview);
        double zNear = 0.0, zFar = 0.0;
        if (aCamera.mode != DemoCamera::ORTHO && !DemoCamera::getDepthRange(camera.modelview, distance, &someBounds.getMin(), &someBounds.getMax(), zNear, zFar))
            zNear = zFar = 0.0;
        DemoCamera::getProjection(aCamera.mode, aCamera.fov, aScaling, aWidth, aHeight, aWidth, aHeight, camera.projection, zNear, zFar);
        camera.viewport[2] = aWidth;
        camera.viewport[3] = aHeight;
        return camera;
    }

    /* The reference images, in a folder of files <camera>__<key>: .f32, the visible share of the light at each pixel (see
    DemoRayTracer::getVisibilityRatios), .png, and .json, written last. */
    class References
    {
    public:
        /* The scene is that of the settings before its geometry is split: a split changes no image. */
        References(const Scene& aScene, const std::string& aFolder) : mFolder(aFolder)
        {
            if (aScene.configuration.splitsGeometry())
            {
                mUnsplit.configuration = aScene.configuration;
                mUnsplit.configuration.sceneSplit &= ~DemoConfiguration::SPLIT_GEOMETRY;
            }
            else
                mUnsplit.configuration = aScene.configuration;
            mUnsplit.build();
            mTriangles = DemoSceneSetup::getTriangles(*mUnsplit.container);
        }

        /* The key of an image: the hash of all that it shows, and of how it is sampled and drawn. Neither the settings of the
        solver, nor the splits, nor the program enter it. */
        std::string getKey(const ImageRun& aRun, const DemoSceneCamera& aCamera, int aWidth, int aHeight) const
        {
            const DemoConfiguration& c = mUnsplit.configuration;
            std::ostringstream bytes(std::ios::binary);
            auto write = [&bytes](double aValue) { HelperBinaryStream::write(bytes, aValue); };
            auto writePoints = [&](const std::vector<MathVector3d>& somePoints)
            {
                write(double(somePoints.size()));
                for (const MathVector3d& p : somePoints)
                    for (double x : { p.x, p.y, p.z })
                        write(x);
            };
            write(1.0);   // the version of the key
            writePoints(mTriangles);
            write(double(int(c.getLightType())));
            writePoints(DemoSceneSetup::toPoints(mUnsplit.light));
            writePoints(DemoSceneSetup::toPoints(mUnsplit.ground));
            write(c.isReceiverEnlarged() ? 1.0 : 0.0);
            write(c.hasSceneGeometry() ? 1.0 : 0.0);
            write(c.hasSceneGround() ? 1.0 : 0.0);
            write(c.sceneBackfaceCulling ? 1.0 : 0.0);
            write(c.isAmbientOcclusion() ? c.getAmbientRadius() : 0.0);
            write(c.isAmbientOcclusion() && c.display.ambientFalloff ? 1.0 : 0.0);
            write(c.hasImageShadows() ? 1.0 : 0.0);
            write(c.globalScaling);
            write(double(int(aCamera.mode)));
            write(aCamera.mode == DemoCamera::ORTHO ? 0.0 : aCamera.fov);
            for (const double* vector : { aCamera.pose.position, aCamera.pose.direction, aCamera.pose.up })
                for (int k = 0; k < 3; k++)
                    write(vector[k]);
            write(aCamera.pose.zoom);
            for (double x : { double(aWidth), double(aHeight), double(aRun.supersampling), double(aRun.referenceSamples), double(int(aRun.shading)), aRun.intensity })
                write(x);
            return toHex(DemoBakeFile::hash(bytes.str()));
        }

        std::string getPath(const std::string& aCamera, const std::string& aKey, const char* anExtension) const
        {
            return mFolder + "/" + toFileName(aCamera) + "__" + aKey + anExtension;
        }

        /* Read a reference; false when it is missing, not whole, or older than aDate. */
        bool read(const std::string& aCamera, const std::string& aKey, int aWidth, int aHeight, std::vector<float>& someRatios, double aDate = 0.0) const
        {
            const std::string path = getPath(aCamera, aKey, ".json");
            if (!std::filesystem::exists(path) || !std::filesystem::exists(getPath(aCamera, aKey, ".png")) || readJson(path).value("date", 0.0) < aDate)
                return false;
            std::ifstream input(getPath(aCamera, aKey, ".f32"), std::ios::binary);
            someRatios.resize(size_t(aWidth) * size_t(aHeight));
            const std::streamsize size = std::streamsize(someRatios.size() * sizeof(float));
            input.read(reinterpret_cast<char*>(someRatios.data()), size);
            return input.gcount() == size;
        }

        /* Render and write a reference; its time. */
        double render(const ImageRun& aRun, const DemoSceneCamera& aCamera, const std::string& aKey, int aWidth, int aHeight)
        {
            DemoConfiguration c = mUnsplit.configuration;
            c.display.softShadowMethod = DemoRayTracer::MONTE_CARLO;
            c.display.softShadowSamples = aRun.referenceSamples;
            c.display.softShadowSupersampling = aRun.supersampling;
            const std::vector<MathVector3d> ground = mUnsplit.getGround();
            const DemoCamera camera = makeCamera(aCamera, c.globalScaling, aWidth, aHeight, mUnsplit.getBounds(ground));
            DemoRayTracer tracer;
            DemoSceneSetup::setRayTracer(tracer, c, *mUnsplit.container);
            DemoSceneSetup::setRayTracerScene(tracer, c, mUnsplit.geometry, ground, nullptr);
            tracer.setSeed(cReferenceSeed);
            std::atomic<float> progress(0.0f);
            const std::atomic<bool> stop(false);
            tracer.render(camera, aWidth, progress, stop);

            std::vector<float> ratios;
            tracer.getVisibilityRatios(ratios);
            std::vector<unsigned char> image;
            tracer.compose(aRun.shading, float(aRun.intensity), image);
            std::filesystem::create_directories(mFolder);
            writeFile(getPath(aCamera.name, aKey, ".f32"), std::string(reinterpret_cast<const char*>(ratios.data()), ratios.size() * sizeof(float)));
            if (!DemoImageFile::writePng(getPath(aCamera.name, aKey, ".png"), aWidth, aHeight, 4, image))
                throw std::runtime_error("cannot write " + getPath(aCamera.name, aKey, ".png"));
            Json info;
            info["key"] = aKey;
            info["scene"] = c.occluders;
            info["camera"] = aCamera.name;
            info["width"] = aWidth;
            info["height"] = aHeight;
            info["samples"] = aRun.referenceSamples;
            info["supersampling"] = aRun.supersampling;
            info["seconds"] = tracer.getStatistics().seconds;
            info["date"] = getDate();
            writeFile(getPath(aCamera.name, aKey, ".json"), info.dump(2) + "\n");
            return tracer.getStatistics().seconds;
        }

    private:
        Scene mUnsplit;
        std::vector<MathVector3d> mTriangles;
        std::string mFolder;
    };

    /* An image against its reference, over the pixels lit in both: the difference of the visible share of the light. */
    struct ImageError
    {
        double rmse = 0.0, maximum = 0.0;
        size_t pixels = 0;        /* lit in both */
        size_t mismatched = 0;    /* lit in one of the two only */
    };

    /* The error, and its image: black for none, white from aScale up, magenta where only one of the two is lit. */
    ImageError compare(const std::vector<float>& someRatios, const std::vector<float>& aReference, double aScale, std::vector<unsigned char>& anImage)
    {
        ImageError error;
        double sum = 0.0;
        anImage.assign(3 * someRatios.size(), 0);
        for (size_t i = 0; i < someRatios.size(); i++)
        {
            const bool lit = someRatios[i] >= 0.0f, referenceLit = aReference[i] >= 0.0f;
            if (lit != referenceLit)
            {
                error.mismatched++;
                anImage[3 * i] = anImage[3 * i + 2] = 255;
            }
            else if (lit)
            {
                const double difference = std::fabs(double(someRatios[i]) - double(aReference[i]));
                error.pixels++;
                error.maximum = std::max(error.maximum, difference);
                sum += difference * difference;
                const unsigned char value = (unsigned char)std::lround(255.0 * std::min(1.0, difference / aScale));
                std::fill_n(&anImage[3 * i], 3, value);
            }
        }
        error.rmse = error.pixels > 0 ? std::sqrt(sum / double(error.pixels)) : 0.0;
        return error;
    }

    const char* getStatusName(DemoBakeStatus aStatus)
    {
        switch (aStatus)
        {
        case DemoBakeStatus::TREE: return "tree";
        case DemoBakeStatus::UNLIT: return "unlit";
        case DemoBakeStatus::TIMED_OUT: return "timed_out";
        case DemoBakeStatus::FAILED: return "failed";
        default: return "pending";
        }
    }

    double getArea(const std::vector<MathVector3d>& aPolygon)
    {
        double area = 0.0;
        for (size_t i = 1; i + 1 < aPolygon.size(); i++)
            area += 0.5 * MathVector3d::cross(aPolygon[i] - aPolygon[0], aPolygon[i + 1] - aPolygon[0]).getNorm();
        return area;
    }

    /* receivers.csv: a row per side baked, in the order they end, flushed as it goes. The columns of a tree are empty
    without one. The counters keep their names, the timers get the suffix _seconds. */
    class ReceiversFile
    {
    public:
        explicit ReceiversFile(const std::string& aPath) : mPath(aPath), mOutput(aPath, std::ios::trunc)
        {
            mOutput << std::setprecision(9) << "patch,side,light,ground,status,area,queries,seconds,tree_nodes,leaves_visible,leaves_hidden,leaves_undecided,tree_depth,arcs";
            for (int i = 0; i < COUNTER_LAST; i++)
                mOutput << "," << HelperStatisticCollector::getCounterName(i);
            for (int i = 0; i < TIMER_LAST; i++)
                mOutput << "," << HelperStatisticCollector::getTimerName(i) << "_seconds";
            mOutput << "\n";
            check();
        }

        void write(const DemoReceiverPatch& aPatch, size_t aPatchIndex, size_t aSide, size_t aLight, const DemoBakeEntry& anEntry, const DemoSceneBaker::Cost& aCost)
        {
            mOutput << aPatchIndex << "," << (aSide == DemoBakedScene::FRONT ? "front" : "back") << "," << aLight << "," << (aPatch.ground ? 1 : 0) << ","
                << getStatusName(anEntry.status) << "," << getArea(aPatch.polygon) << "," << aCost.queries << "," << aCost.seconds << ",";
            if (anEntry.tree != nullptr)
            {
                const VisibilitySplitTree::Statistics tree = anEntry.tree->getStatistics();
                mOutput << tree.nodes << "," << tree.visible << "," << tree.hidden << "," << tree.undecided << "," << tree.depth;
            }
            else
                mOutput << ",,,,";
            mOutput << "," << anEntry.traces.size();
            for (long long counter : aCost.statistics.counters)
                mOutput << "," << counter;
            for (double seconds : aCost.statistics.seconds)
                mOutput << "," << seconds;
            mOutput << "\n";
            mOutput.flush();
        }

        void check() const
        {
            if (!mOutput)
                throw std::runtime_error("cannot write " + mPath);
        }

    private:
        std::string mPath;
        std::ofstream mOutput;
    };

    int runDefaults(const Options& someOptions)
    {
        DemoConfiguration c = DemoConfiguration::defaultsFor(DemoConfiguration::SCENE_RENDERING);
        if (someOptions.has("scene"))
        {
            c.occluders = someOptions.get("scene");
            DemoOccludersScene scene;
            if (!DemoOccludersScene::find(c.occluders, scene) || !DemoOccludersScene::isSupported(scene.format))
                throw std::runtime_error("no scene named '" + c.occluders + "' in " + DemoOccludersScene::folder() + ", or of a format that cannot be read");
            DemoHelper::resetOccluderTransform(c);
        }
        if (someOptions.has("case"))
        {
            readJson(someOptions.get("case"));   // an error when it cannot be read: the demo goes on without
            c.readConfig(someOptions.get("case"));
        }
        std::cout << c.jsonString() << std::endl;
        return DONE;
    }

    int runBake(const Options& someOptions)
    {
        const std::string folder = someOptions.get("out");
        const double limit = someOptions.has("max-seconds") ? std::stod(someOptions.get("max-seconds")) : 0.0;
        const Clock::time_point start = Clock::now();
        Scene scene;
        scene.read(someOptions.get("config"));
        scene.build();
        std::filesystem::create_directories(folder);
        // the files of a former bake: this one replaces them
        for (const char* name : { "/bake.vbake", "/receivers.csv", "/bake.json" })
            std::filesystem::remove(folder + name);

        std::shared_ptr<DemoBakedScene> bake;
        DemoSceneBaker::Job job;
        std::string message;
        if (!DemoSceneSetup::makeJob(scene.configuration, DemoSceneSetup::makeQueryConfiguration(scene.configuration), *scene.container, scene.light, scene.ground,
            folder + "/bake.vbake", scene.enlargedGround, bake, job, message))
            throw std::runtime_error(message);
        if (DemoBakeFile::open(job.path, job.hash, *bake, true, message) != DemoBakeFile::CREATED)
            throw std::runtime_error(message);
        if (someOptions.has("max-sides"))
            job.maximumRecords = std::stoul(someOptions.get("max-sides"));
        if (someOptions.has("cameras"))
        {
            const DemoSceneCameras cameras = readCameras(someOptions.get("cameras"));
            if (cameras.getCameras().empty())
                throw std::runtime_error("no camera in " + someOptions.get("cameras"));
            const std::vector<MathVector3d> ground = scene.configuration.hasSceneGround() ? scene.geometry.getReceiver() : std::vector<MathVector3d>();
            const DemoCamera camera = makeCamera(cameras.getCameras().front(), scene.configuration.globalScaling, 1024, 768, scene.getBounds(ground));
            camera.getFrustum(job.frustum);
            job.depth = camera.getDepthPlane();
            job.hasFrustum = true;
        }
        ReceiversFile receivers(folder + "/receivers.csv");
        job.onRecord = [&](size_t aPatch, size_t aSide, size_t aLight, const DemoBakeEntry& anEntry, const DemoSceneBaker::Cost& aCost)
        {
            receivers.write(bake->getPatches()[aPatch], aPatch, aSide, aLight, anEntry, aCost);
        };
        const double setupSeconds = getSeconds(start);

        DemoSceneBaker baker;
        const Clock::time_point bakeStart = Clock::now();
        baker.start(bake, job);
        job.occluders = nullptr;   // the baker has them: freed at the end of its bake
        bool stopped = false;
        while (baker.isRunning())
        {
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
            if (limit > 0.0 && !stopped && getSeconds(bakeStart) >= limit)
            {
                stopped = true;
                baker.requestStop();
            }
            baker.poll();
        }
        const double wallSeconds = getSeconds(bakeStart);
        if (!baker.getError().empty())
            throw std::runtime_error(baker.getError());
        receivers.check();

        const DemoBakedScene::Counts counts = bake->getCounts(DemoBakedScene::cAllLights, job.frontOnly);
        const bool complete = counts.getDone() == counts.total;
        Json info;
        info["complete"] = complete;
        info["wall_seconds"] = wallSeconds;
        info["setup_seconds"] = setupSeconds;
        info["threads"] = baker.getThreadCount();
        info["triangles"] = job.triangles->size();
        info["patches"] = bake->getPatches().size();
        info["ground_patches"] = bake->getGroundPatches().size();
        info["sides"] = counts.total;
        info["sides_done"] = counts.getDone();
        info["file_bytes"] = std::filesystem::file_size(job.path);
        info["bake_hash"] = toHex(job.hash);
        info["monster_cases"] = baker.getMonsterCaseCount();
        info["message"] = scene.message;
        info["date"] = getDate();
        writeFile(folder + "/bake.json", info.dump(2) + "\n");
        return complete ? DONE : STOPPED;
    }

    int runCheck(const Options& someOptions)
    {
        Scene scene;
        scene.read(someOptions.get("config"));
        const DemoSceneCameras cameras = readCameras(someOptions.get("cameras"));
        ImageRun run;
        run.read(someOptions.get("images"));
        for (const ImageRequest& image : run.images)
        {
            findCamera(cameras, image.camera);
            if (image.method == DemoRayTracer::SPLIT_TREE && !scene.configuration.extractsShadow())
                throw std::runtime_error("the bake extracts no shadow (sceneRendering.extract): it lights no split_tree image");
        }
        return DONE;
    }

    int runReference(const Options& someOptions)
    {
        const double date = someOptions.has("renew-before") ? std::stod(someOptions.get("renew-before")) : 0.0;
        Scene scene;
        scene.read(someOptions.get("config"));
        const DemoSceneCameras cameras = readCameras(someOptions.get("cameras"));
        ImageRun run;
        run.read(someOptions.get("images"));
        References references(scene, someOptions.get("references"));
        std::set<std::string> done;
        for (const ImageRequest& image : run.images)
        {
            const DemoSceneCamera& camera = findCamera(cameras, image.camera);
            const std::string key = references.getKey(run, camera, image.width, image.height);
            std::vector<float> ratios;
            if (!done.insert(image.camera + "\n" + key).second || references.read(camera.name, key, image.width, image.height, ratios, date))
                continue;
            const double seconds = references.render(run, camera, key, image.width, image.height);
            std::cout << "reference " << references.getPath(camera.name, key, ".png") << ": " << seconds << " s" << std::endl;
        }
        return DONE;
    }

    /* Points inside a convex polygon, the same ones on every run: on the segments from its center to its border. */
    std::vector<MathVector3d> getPointsInside(const std::vector<MathVector3d>& aPolygon, size_t aCount)
    {
        std::vector<MathVector3d> points;
        const MathVector3d center = VisibilityLightGeometry::getCenter(aPolygon);
        for (size_t i = 0; i < aCount && aPolygon.size() >= 3; i++)
        {
            // the multiples of two irrational numbers, spread evenly
            const double along = std::fmod((double(i) + 0.5) * 0.7548776662466927, 1.0) * double(aPolygon.size());
            const double out = std::sqrt(std::fmod((double(i) + 0.5) * 0.5698402909980532, 1.0)) * 0.999;
            const size_t edge = std::min(aPolygon.size() - 1, size_t(along));
            const MathVector3d border = aPolygon[edge] + (aPolygon[(edge + 1) % aPolygon.size()] - aPolygon[edge]) * (along - double(edge));
            points.push_back(center + (border - center) * out);
        }
        return points;
    }

    int runSimplify(const Options& someOptions)
    {
        Scene scene;
        scene.read(someOptions.get("config"));
        scene.build();
        const size_t pointCount = someOptions.has("points") ? std::stoul(someOptions.get("points")) : 16;
        const bool removesEmpty = someOptions.has("empty") && someOptions.get("empty") != "0";
        std::shared_ptr<DemoBakedScene> bake;
        DemoSceneBaker::Job job;
        std::string message;
        if (!DemoSceneSetup::makeJob(scene.configuration, DemoSceneSetup::makeQueryConfiguration(scene.configuration), *scene.container, scene.light, scene.ground,
            someOptions.get("bake"), scene.enlargedGround, bake, job, message))
            throw std::runtime_error(message);
        job.occluders = nullptr;
        if (!std::filesystem::exists(job.path) || DemoBakeFile::open(job.path, job.hash, *bake, false, message) != DemoBakeFile::RESUMED)
            throw std::runtime_error("the bake " + job.path + " is not one of these settings: " + (message.empty() ? "no file" : message));
        const double bytesBefore = double(std::filesystem::file_size(job.path));

        VisibilitySplitTree::Simplification total;
        size_t trees = 0, points = 0, different = 0, emptyPoints = 0, depthBefore = 0, depthAfter = 0;
        double simplifySeconds = 0.0, querySeconds = 0.0, largest = 0.0, visitedBefore = 0.0, visitedAfter = 0.0, secondsBefore = 0.0, secondsAfter = 0.0, emptyShare = 0.0, largestArea = 0.0;
        for (size_t p = 0; p < bake->getPatches().size(); p++)
        {
            for (size_t light = 0; light < bake->getLightCount(p); light++)
            {
                for (size_t side = 0; side < DemoBakedScene::SIDE_COUNT; side++)
                {
                    if (bake->getEntryStatus(light, p, side) != DemoBakeStatus::TREE)
                        continue;
                    DemoBakeEntry entry = bake->getEntry(light, p, side);
                    if (entry.tree == nullptr)
                        continue;
                    const std::shared_ptr<const VisibilitySplitTree> before = entry.tree;
                    const Clock::time_point start = Clock::now();
                    const std::shared_ptr<VisibilitySplitTree> after = std::make_shared<VisibilitySplitTree>(*before);
                    total.add(after->simplify(removesEmpty));
                    simplifySeconds += getSeconds(start);
                    querySeconds += entry.seconds;
                    trees++;
                    depthBefore += size_t(before->getStatistics().depth);
                    depthAfter += size_t(after->getStatistics().depth);

                    const MathVector3d normal = before->getReceiverNormal();
                    const std::vector<MathVector3d> samples = getPointsInside(before->getReceiver(), pointCount);
                    std::vector<VisibilitySplitTree::Lighting> lights[2];
                    for (int k = 0; k < 2; k++)
                    {
                        const VisibilitySplitTree& tree = k == 0 ? *before : *after;
                        const Clock::time_point lightStart = Clock::now();
                        for (const MathVector3d& x : samples)
                            lights[k].push_back(tree.light(x, normal));
                        (k == 0 ? secondsBefore : secondsAfter) += getSeconds(lightStart);
                    }
                    for (size_t i = 0; i < samples.size(); i++)
                    {
                        points++;
                        visitedBefore += double(lights[0][i].visited);
                        visitedAfter += double(lights[1][i].visited);
                        // as a share of the whole light
                        const double whole = std::fabs(lights[0][i].unoccluded) > 0.0 ? std::fabs(lights[0][i].unoccluded) : 1.0;
                        const double difference = std::max(std::fabs(lights[0][i].visible - lights[1][i].visible), std::fabs(lights[0][i].undecided - lights[1][i].undecided)) / whole;
                        largest = std::max(largest, difference);
                        different += difference > 1e-9 ? 1 : 0;
                        // the light by verdict, as areas: no angle of thin fragments to round
                        VisibilitySplitTree::Fragments fragments, simplified;
                        before->queryFromPoint(samples[i], fragments, true);
                        after->queryFromPoint(samples[i], simplified, true);
                        if (before->getKind() == VisibilityLightType::AREA)
                        {
                            auto getArea = [](const std::vector<std::vector<MathVector3d>>& someFragments)
                            {
                                double area = 0.0;
                                for (const std::vector<MathVector3d>& fragment : someFragments)
                                    area += MathLineForms::getArea(fragment);
                                return area;
                            };
                            const double area = std::max(1e-300, MathLineForms::getArea(before->getSource()));
                            for (auto list : { &VisibilitySplitTree::Fragments::visible, &VisibilitySplitTree::Fragments::hidden, &VisibilitySplitTree::Fragments::undecided })
                                largestArea = std::max(largestArea, std::fabs(getArea(fragments.*list) - getArea(simplified.*list)) / area);
                        }
                        // the light that goes to cells said without real lines
                        double share = 0.0;
                        for (const std::vector<MathVector3d>& fragment : fragments.empty)
                            share += before->getKind() == VisibilityLightType::AREA ? std::fabs(MathLineForms::getIrradiance(samples[i], normal, fragment)) / whole : 1.0;
                        emptyPoints += share > 1e-9 ? 1 : 0;
                        emptyShare = std::max(emptyShare, share);
                    }
                    entry.tree = after;
                    bake->setEntry(light, p, side, entry);
                }
            }
        }
        const Clock::time_point start = Clock::now();
        if (!DemoBakeFile::rewrite(someOptions.get("out"), job.hash, *bake))
            throw std::runtime_error("cannot write " + someOptions.get("out"));
        const double writeSeconds = getSeconds(start);

        const double treeCount = double(std::max<size_t>(1, trees)), count = double(std::max<size_t>(1, points));
        Json info;
        info["trees"] = trees;
        info["nodes"] = { total.nodesBefore, total.nodesAfter };
        info["removed_splits"] = { { "empty", total.emptySplits }, { "same", total.sameSplits }, { "redundant", total.redundantSplits } };
        info["programs"] = total.programs;
        info["failures"] = total.failures;
        info["mean_depth"] = { double(depthBefore) / treeCount, double(depthAfter) / treeCount };
        info["bytes"] = { bytesBefore, double(std::filesystem::file_size(someOptions.get("out"))) };
        info["simplify_seconds"] = simplifySeconds;
        info["query_seconds"] = querySeconds;
        info["write_seconds"] = writeSeconds;
        info["points"] = points;
        info["visited_per_point"] = { visitedBefore / count, visitedAfter / count };
        info["microseconds_per_point"] = { 1e6 * secondsBefore / count, 1e6 * secondsAfter / count };
        info["largest_difference"] = largest;
        info["different_points"] = different;
        info["largest_area_difference"] = largestArea;
        info["points_lit_through_empty_cells"] = emptyPoints;
        info["largest_empty_share"] = emptyShare;
        std::cout << info.dump(2) << std::endl;
        return DONE;
    }

    Json toJson(const DemoRayTracer::PixelCost& aCost)
    {
        Json cost;
        cost["total"] = aCost.total;
        cost["mean"] = aCost.mean;
        cost["median"] = aCost.median;
        cost["p95"] = aCost.p95;
        cost["max"] = aCost.max;
        cost["worst_x"] = aCost.worstX;
        cost["worst_y"] = aCost.worstY;
        return cost;
    }

    int runRender(const Options& someOptions)
    {
        Scene scene;
        scene.read(someOptions.get("config"));
        const DemoSceneCameras cameras = readCameras(someOptions.get("cameras"));
        ImageRun run;
        run.read(someOptions.get("images"));
        scene.build();
        const std::string folder = someOptions.get("out");
        const std::string pictures = someOptions.has("pictures") ? someOptions.get("pictures") : folder + "/images";

        // the bake, read once: that of these settings
        std::shared_ptr<DemoBakedScene> bake;
        DemoSceneBaker::Job job;
        std::string message;
        if (!DemoSceneSetup::makeJob(scene.configuration, DemoSceneSetup::makeQueryConfiguration(scene.configuration), *scene.container, scene.light, scene.ground,
            someOptions.get("bake"), scene.enlargedGround, bake, job, message))
            throw std::runtime_error(message);
        if (!std::filesystem::exists(job.path) || DemoBakeFile::open(job.path, job.hash, *bake, false, message) != DemoBakeFile::RESUMED)
            throw std::runtime_error("the bake " + job.path + " is not one of these settings: " + (message.empty() ? "no file" : message));
        const References references(scene, someOptions.get("references"));

        // every method lights the ground of the bake
        std::vector<MathVector3d> ground;
        if (scene.configuration.hasSceneGround())
        {
            if (!scene.configuration.isAmbientOcclusion())
                ground = bake->getGroundPolygon(0);
            if (ground.size() < 3)
                ground = scene.geometry.getReceiver();
        }
        const GeometryAABBd bounds = scene.getBounds(ground);
        std::filesystem::create_directories(folder);
        std::ofstream lines(folder + "/images.jsonl", std::ios::app);
        for (const ImageRequest& image : run.images)
        {
            const DemoSceneCamera& saved = findCamera(cameras, image.camera);
            DemoConfiguration c = scene.configuration;
            c.display.softShadowMethod = int(image.method);
            c.display.softShadowSamples = image.samples;
            c.display.softShadowSupersampling = run.supersampling;
            if (DemoSceneSetup::readsTrees(c) && !c.extractsShadow())
                throw std::runtime_error("the bake extracts no shadow (sceneRendering.extract): it lights no split_tree image");
            const DemoCamera camera = makeCamera(saved, c.globalScaling, image.width, image.height, bounds);

            Json line, runs = Json::array();
            line["id"] = image.id;
            line["date"] = getDate();
            line["camera"] = image.camera;
            line["name"] = image.name;
            line["method"] = image.methodName;
            line["samples"] = image.samples;
            line["width"] = image.width;
            line["height"] = image.height;
            line["supersampling"] = run.supersampling;
            line["threads"] = std::max(1, int(std::thread::hardware_concurrency()));
            std::vector<float> ratios;
            std::vector<unsigned char> pixels;
            for (int r = 0; r < run.repeat; r++)
            {
                // a ray tracer of its own for each: nothing is left from the one before
                const Clock::time_point start = Clock::now();
                DemoRayTracer tracer;
                DemoSceneSetup::setRayTracer(tracer, c, *scene.container);
                DemoSceneSetup::setRayTracerScene(tracer, c, scene.geometry, ground, DemoSceneSetup::readsTrees(c) ? bake : nullptr);
                const double setupSeconds = getSeconds(start);
                std::atomic<float> progress(0.0f);
                const std::atomic<bool> stop(false);
                tracer.render(camera, image.width, progress, stop);
                const DemoRayTracer::Statistics& s = tracer.getStatistics();
                // the occluder set of the lazy methods is a setup too, though made by the render
                Json measure;
                measure["seconds"] = s.seconds - s.occluderSeconds;
                measure["setup_seconds"] = setupSeconds + s.occluderSeconds;
                measure["view_seconds"] = s.viewSeconds;
                runs.push_back(measure);
                if (r > 0)
                    continue;
                line["view_rays"] = s.viewRays;
                line["shadow_rays"] = s.shadowRays;
                line["receiver_pixels"] = s.receiverPixels;
                line["undecided_pixels"] = s.undecidedPixels;
                line["unresolved_pixels"] = s.unresolvedPixels;
                line["nodes_per_pixel"] = toJson(s.visitedPerPixel);
                line["shadow_rays_per_pixel"] = toJson(s.shadowRaysPerPixel);
                line["lazy_trees"] = s.lazyTrees;
                line["lazy_occluders"] = s.lazyOccluders;
                line["lazy_nodes"] = s.lazyNodes;
                line["volume_points"] = s.volumePoints;
                line["volume_tested"] = s.volumeTested;
                line["volume_projected"] = s.volumeProjected;
                line["embree"] = s.embree;
                line["packet_width"] = s.packetWidth;
                tracer.getVisibilityRatios(ratios);
                if (run.png)
                    tracer.compose(run.shading, float(run.intensity), pixels);
            }
            line["runs"] = runs;

            // the comparison with the reference, and the files: once the measures are done
            const std::string key = references.getKey(run, saved, image.width, image.height);
            std::vector<float> reference;
            std::vector<unsigned char> errorPixels;
            const bool compared = references.read(saved.name, key, image.width, image.height, reference);
            if (compared)
            {
                const ImageError error = compare(ratios, reference, run.errorScale, errorPixels);
                line["error"] = { { "rmse", error.rmse }, { "max", error.maximum }, { "pixels", error.pixels }, { "mismatched_pixels", error.mismatched } };
                line["reference"] = key;
            }
            else
                std::cerr << "no reference " << key << " for the camera '" << saved.name << "': the image is not compared" << std::endl;
            if (run.png)
            {
                const std::string relative = toFileName(image.camera) + "/" + std::to_string(image.width) + "x" + std::to_string(image.height);
                const std::string images = pictures + "/" + relative;
                std::filesystem::create_directories(images);
                const std::string name = toFileName(image.name);
                if (!DemoImageFile::writePng(images + "/" + name + ".png", image.width, image.height, 4, pixels)
                    || (compared && !DemoImageFile::writePng(images + "/" + name + "__error.png", image.width, image.height, 3, errorPixels)))
                    throw std::runtime_error("cannot write the images in " + images);
                line["png"] = relative + "/" + name + ".png";
                if (compared)
                {
                    line["error_png"] = relative + "/" + name + "__error.png";
                    std::filesystem::copy_file(references.getPath(saved.name, key, ".png"), images + "/reference.png", std::filesystem::copy_options::overwrite_existing);
                }
            }
            lines << line.dump() << std::endl;
            if (!lines)
                throw std::runtime_error("cannot write " + folder + "/images.jsonl");
            std::cout << image.camera << " " << image.name << " " << image.width << "x" << image.height << ": " << runs[0]["seconds"].get<double>() << " s" << std::endl;
        }
        return DONE;
    }
}

int main(int argc, char** argv)
{
    const std::string command = argc > 1 ? argv[1] : "";
    try
    {
        if (command == "defaults")
            return runDefaults(Options(argc, argv, { "scene", "case" }, {}));
        if (command == "bake")
            return runBake(Options(argc, argv, { "config", "out", "max-seconds", "max-sides", "cameras" }, {}));
        if (command == "simplify")
            return runSimplify(Options(argc, argv, { "config", "bake", "out", "points", "empty" }, {}));
        if (command == "reference")
            return runReference(Options(argc, argv, { "config", "cameras", "images", "references", "renew-before" }, {}));
        if (command == "check")
            return runCheck(Options(argc, argv, { "config", "cameras", "images" }, {}));
        if (command == "render")
            return runRender(Options(argc, argv, { "config", "bake", "cameras", "images", "references", "out", "pictures" }, {}));
        std::cerr << "usage: visilibBench defaults | check | bake | simplify | reference | render (see bench/bench_main.cpp)" << std::endl;
    }
    catch (const std::exception& error)
    {
        std::cerr << "visilibBench " << command << ": " << error.what() << std::endl;
    }
    return FAILED;
}
