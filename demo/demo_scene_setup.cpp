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
#include "demo_scene_setup.h"

#include <algorithm>
#include <iostream>

#include "helper_synthetic_mesh_builder.h"

using namespace visilib;

namespace visilibDemo
{
    std::vector<MathVector3d> DemoSceneSetup::toPoints(const std::vector<float>& someCoordinates)
    {
        std::vector<MathVector3d> points;
        for (size_t i = 0; i + 2 < someCoordinates.size(); i += 3)
            points.push_back(MathVector3d(someCoordinates[i], someCoordinates[i + 1], someCoordinates[i + 2]));
        return points;
    }

    VisibilityExactQueryConfiguration DemoSceneSetup::makeQueryConfiguration(const DemoConfiguration& aConfiguration)
    {
        VisibilityExactQueryConfiguration config;
        config.silhouetteOptimization = aConfiguration.silhouetteOptimisation;
        config.normalization = aConfiguration.normalization;
        config.lightType = aConfiguration.getLightType();
        config.precision = aConfiguration.precisionType;
        config.solverType = aConfiguration.getSolverType();
        config.occluderOrdering = aConfiguration.occluderOrdering;
        config.silent = aConfiguration.silent;
        config.orderingRayCount = size_t(std::max(0, aConfiguration.orderingRayCount));
        config.largeOccluders = aConfiguration.largeOccluders;
        config.detectApertureOnly = aConfiguration.isDetectApertureOnly();
        config.tolerance = aConfiguration.tolerance;
        config.edgeChainTolerance = aConfiguration.edgeChainTolerance;
        config.confidenceValue = aConfiguration.confidenceValue;
        config.enlargedReceiver = aConfiguration.isReceiverEnlarged();
        config.minimumNormalizedApertureSize = aConfiguration.getNormalizedMinimumApertureSize();
        // the exact solvers drop the cells smaller than the aperture when it is checked (Monte Carlo always reads it)
        config.exactMinimumAperture = aConfiguration.minimumApertureEnabled && !aConfiguration.monteCarlo;
        // shadow mode: the visible share of the lines from the light to the receiver, measured on the cells
        config.computeVisibilityMeasure = aConfiguration.isShadowDiscontinuity() && !aConfiguration.monteCarlo
            && aConfiguration.shadowArcs && aConfiguration.formFactor;
        config.visibilityMeasureSamples = size_t(std::max(1, aConfiguration.measureSamples));
#if EMBREE 
        config.useEmbree = aConfiguration.embree;
#endif
        config.monsterCaseFolder = aConfiguration.monsterCaseSeconds > 0.0 || aConfiguration.monsterCaseDepth > 0
            ? aConfiguration.getMonsterCaseFolder() : std::string();
        config.monsterCaseSeconds = aConfiguration.monsterCaseSeconds;
        config.monsterCaseDepth = size_t(std::max(0, aConfiguration.monsterCaseDepth));
        return config;
    }

    HelperTriangleMeshContainer* DemoSceneSetup::createScene(const DemoConfiguration& aConfiguration, float* aLift, std::string& aSplitMessage)
    {
        aSplitMessage.clear();
        HelperTriangleMeshContainer* container = aConfiguration.isLightingLayout()
            ? DemoHelper::createLightingScene(aConfiguration, aLift)
            : DemoHelper::createRegionScene(aConfiguration);
        // the scene rendering mode with its geometry split: every view, the occluders and the bake see the split triangles
        if (container != nullptr && aConfiguration.isSceneRendering() && aConfiguration.splitsGeometry())
        {
            size_t before = 0, after = 0;
            for (const HelperTriangleMesh* mesh : container->getMeshArray())
                before += mesh->getIndiceCount() / 3;
            const bool complete = HelperSyntheticMeshBuilder::splitLongEdges(container, float(aConfiguration.sceneSplitSize));
            for (const HelperTriangleMesh* mesh : container->getMeshArray())
                after += mesh->getIndiceCount() / 3;
            aSplitMessage = "geometry split: " + std::to_string(before) + " -> " + std::to_string(after) + " triangles"
                + (complete ? "" : " (stopped early: too many triangles, raise the maximum edge)");
        }
        return container;
    }

    void DemoSceneSetup::generateLightingPolygons(const DemoConfiguration& aConfiguration, const HelperTriangleMeshContainer* aContainer,
        std::vector<float>& aLight, std::vector<float>& aGround)
    {
        // the sphere of the light is centred on the occluders
        float zMin = 0.0f, zMax = 0.0f;
        DemoHelper::getHeightRange(aContainer, zMin, zMax);
        DemoHelper::generateLightingQuery(aConfiguration, aLight, aGround, 0.5f * (zMin + zMax));
    }

    VisibilityLightGeometry DemoSceneSetup::makeLight(const DemoConfiguration& aConfiguration, const std::vector<MathVector3d>& aSource,
        const std::vector<MathVector3d>& aReceiver)
    {
        VisibilityLightGeometry light;
        switch (aConfiguration.getLightType())
        {
        case VisibilityLightType::DIRECTIONAL:
            return VisibilityLightGeometry::makeDirectional(VisibilityLightGeometry::getCenter(aSource), aReceiver);
        case VisibilityLightType::POINT:
            light.reset(VisibilityLightType::POINT, aSource, aReceiver, MathVector3d(0, 0, 0));
            return light;
        default:
            light.reset(VisibilityLightType::AREA, aSource, aReceiver, MathVector3d(0, 0, 0));
            return light;
        }
    }

    bool DemoSceneSetup::getSceneLight(const DemoConfiguration& aConfiguration, const std::vector<float>& aLight, const std::vector<float>& aGround,
        VisibilityLightGeometry& aGeometry)
    {
        const std::vector<MathVector3d> source = toPoints(aLight), receiver = toPoints(aGround);
        if (source.empty() || receiver.size() < 3)
            return false;
        aGeometry = makeLight(aConfiguration, source, receiver);
        return true;
    }

    std::vector<MathVector3d> DemoSceneSetup::EnlargedGround::get(const DemoConfiguration& aConfiguration, const std::vector<float>& aLight,
        const DemoSceneTriangles& someTriangles, const DemoReceiverPatch& aGround, const VisibilityExactQueryConfiguration& aQuery,
        std::shared_ptr<DemoSceneBaker::Occluders>& someOccluders)
    {
        someOccluders = nullptr;
        const std::string key = aConfiguration.caseFileName();
        if (key == mKey)
            return mPolygon;
        std::vector<float> given;
        for (const MathVector3d& p : aGround.polygon)
        {
            given.push_back(float(p.x));
            given.push_back(float(p.y));
            given.push_back(float(p.z));
        }
        // the occluders of the bake, as its queries see them
        someOccluders = std::make_shared<DemoSceneBaker::Occluders>(someTriangles, size_t(aConfiguration.faceBvhLeafSize));
        std::vector<float> receiver;
        visilib::computeShadowReceiver(someOccluders->getSet(), &aLight[0], aLight.size() / 3, &given[0], given.size() / 3, receiver, aQuery);
        std::vector<MathVector3d> polygon;
        for (size_t i = 0; i + 2 < receiver.size(); i += 3)
            polygon.push_back(MathVector3d(receiver[i], receiver[i + 1], receiver[i + 2]));
        DemoReceiverPatch enlarged;
        if (polygon.size() < 3 || !DemoReceiverGrouping::makePatch(polygon, enlarged))
            polygon = aGround.polygon;
        else if (enlarged.normal.dot(aGround.normal) < 0.0)
            std::reverse(polygon.begin(), polygon.end());
        mKey = key;
        mPolygon = polygon;
        return polygon;
    }

    std::vector<MathVector3d> DemoSceneSetup::EnlargedGround::get(const DemoConfiguration& aConfiguration, const HelperTriangleMeshContainer* aContainer,
        const std::vector<float>& aLight, const std::vector<float>& aGround, const VisibilityExactQueryConfiguration& aQuery, const std::vector<MathVector3d>& aGiven)
    {
        // the ground of the bake: the receiver polygon, as makeJob takes it
        DemoReceiverPatch patch;
        if (aContainer == nullptr || aLight.empty() || !DemoReceiverGrouping::makePatch(toPoints(aGround), patch))
            return aGiven;
        if (mKey == aConfiguration.caseFileName())
            return mPolygon;
        DemoSceneTriangles triangles;
        triangles.build(*aContainer);
        const VisibilityExactQueryConfiguration config = DemoSceneBaker::makeConfiguration(aQuery, aConfiguration.extractsShadow(), aConfiguration.extractsDiscontinuities());
        std::shared_ptr<DemoSceneBaker::Occluders> occluders;
        return get(aConfiguration, aLight, triangles, patch, config, occluders);
    }

    bool DemoSceneSetup::makeJob(const DemoConfiguration& aConfiguration, const VisibilityExactQueryConfiguration& aQuery, const HelperTriangleMeshContainer& aContainer,
        const std::vector<float>& aLight, const std::vector<float>& aGround, const std::string& aPath, EnlargedGround& anEnlargedGround,
        std::shared_ptr<DemoBakedScene>& aBake, DemoSceneBaker::Job& aJob, std::string& aMessage)
    {
        const DemoConfiguration& c = aConfiguration;
        aBake = nullptr;
        DemoSceneTriangles triangles;
        triangles.build(aContainer);
        std::vector<DemoReceiverPatch> patches;
        std::shared_ptr<DemoSceneBaker::Occluders> occluders;   // made to enlarge the ground: the bake has the same
        const VisibilityExactQueryConfiguration config = DemoSceneBaker::makeConfiguration(aQuery, c.extractsShadow(), c.extractsDiscontinuities());
        // the receivers asked for: the scene triangles grouped, the ground, or both; a split scene keeps its
        // patches under the split size
        if (c.hasSceneGeometry())
            DemoReceiverGrouping::create(DemoReceiverGrouping::Type(c.sceneGrouping), c.splitsGeometry() ? c.sceneSplitSize : 0.0)->build(triangles, patches);
        if (c.hasSceneGround())
        {
            DemoReceiverPatch patch;
            if (DemoReceiverGrouping::makePatch(toPoints(aGround), patch))
            {
                patch.ground = true;
                patch.oneSided = true;   // lit from above: the occluders stand on it
                if (!c.splitsGround())
                    patches.push_back(patch);
                else
                {
                    /* The ground cut into tiles, each a receiver of its own: enlarged first when asked (the baker
                    enlarges no tile, see DemoSceneBaker::Job::groundSplit). */
                    const std::vector<MathVector3d> polygon = config.enlargedReceiver ? anEnlargedGround.get(c, aLight, triangles, patch, config, occluders) : patch.polygon;
                    std::vector<std::vector<MathVector3d>> tiles;
                    if (!DemoReceiverGrouping::splitPolygon(polygon, patch.normal, c.sceneSplitSize, tiles))
                    {
                        aMessage = "the ground split would make too many tiles: raise the maximum edge";
                        return false;
                    }
                    for (const std::vector<MathVector3d>& tile : tiles)
                    {
                        DemoReceiverPatch tilePatch;
                        if (!DemoReceiverGrouping::makePatch(tile, tilePatch))
                            continue;
                        tilePatch.ground = true;
                        tilePatch.oneSided = true;
                        patches.push_back(tilePatch);
                    }
                }
            }
        }
        std::shared_ptr<DemoBakedScene> bake = std::make_shared<DemoBakedScene>();
        aJob = DemoSceneBaker::Job();
        if (c.isAmbientOcclusion())
        {
            // no light: each side of a receiver has a query per tile of the box around it
            aJob.ambientOcclusion = true;
            aJob.radius = c.getAmbientRadius();
            aJob.hemisphereEdge = c.splitsHemisphere() ? c.sceneHemisphereSize : 0.0;
            std::vector<size_t> tiles;
            double total = 0.0;
            for (const DemoReceiverPatch& patch : patches)
            {
                const double count = DemoSceneBaker::getAmbientTileCount(patch, aJob.radius, aJob.hemisphereEdge);
                total += count;
                tiles.push_back(total > 2e6 ? 0 : size_t(count));
            }
            if (total > 2e6)
            {
                aMessage = "the hemisphere split would make too many queries: raise its maximum edge";
                return false;
            }
            bake->setPatches(std::move(patches), triangles.size(), tiles);
        }
        else
        {
            bake->setPatches(std::move(patches), triangles.size(), 1);
            aJob.light = aLight;
        }
        aJob.config = config;
        aJob.groundSplit = c.hasSceneGround() && c.splitsGround();
        aJob.hash = DemoSceneBaker::computeHash(triangles, *bake, aJob);
        aJob.path = aPath;
        aJob.maximumSeconds = c.sceneMaxSeconds;
        aJob.simplifyTrees = c.sceneSimplifyTrees;
        aJob.frontOnly = c.sceneBackfaceCulling;
        aJob.bvhLeafSize = size_t(c.faceBvhLeafSize);
        aJob.threads = size_t(std::max(0, c.sceneThreads));
        aJob.triangles = std::make_shared<const DemoSceneTriangles>(std::move(triangles));
        aJob.occluders = occluders;
        aBake = bake;
        return true;
    }

    std::vector<MathVector3d> DemoSceneSetup::getTriangles(HelperTriangleMeshContainer& aContainer)
    {
        std::vector<MathVector3d> triangles;
        for (size_t id : aContainer.getGeometryIds())
        {
            GeometryDiscreteMeshDescription* mesh = aContainer.createTriangleMeshDescription(id);
            GeometryTriangleMeshDescription* description = dynamic_cast<GeometryTriangleMeshDescription*>(mesh);
            if (description != nullptr)
            {
                for (size_t f = 0; f < description->faceCount; f++)
                {
                    for (int k = 0; k < 3; k++)
                    {
                        const size_t i = description->indexArray[3 * f + k];
                        triangles.push_back(MathVector3d(description->vertexArray[3 * i], description->vertexArray[3 * i + 1], description->vertexArray[3 * i + 2]));
                    }
                }
            }
            delete mesh;
        }
        return triangles;
    }

    bool DemoSceneSetup::readsTrees(const DemoConfiguration& aConfiguration)
    {
        return aConfiguration.hasImageShadows() && aConfiguration.getImageMethod() == DemoRayTracer::SPLIT_TREE;
    }

    void DemoSceneSetup::setRayTracer(DemoRayTracer& aRayTracer, const DemoConfiguration& aConfiguration, HelperTriangleMeshContainer& aContainer)
    {
        // before the triangles: they are built once
        aRayTracer.setEmbree(aConfiguration.display.rayTracing == DemoDisplayOptions::RAY_TRACING_EMBREE);
        aRayTracer.setTriangles(getTriangles(aContainer));
        aRayTracer.setSupersampling(std::max(1, std::min(8, aConfiguration.display.softShadowSupersampling)));
        aRayTracer.setShadows(aConfiguration.hasImageShadows());
        aRayTracer.setBvhLeafSize(size_t(aConfiguration.faceBvhLeafSize));
        aRayTracer.setBackfaceCulling(aConfiguration.isSceneRendering() && aConfiguration.sceneBackfaceCulling);
    }

    void DemoSceneSetup::setRayTracerScene(DemoRayTracer& aRayTracer, const DemoConfiguration& aConfiguration, const VisibilityLightGeometry& aLight,
        const std::vector<MathVector3d>& aGround, std::shared_ptr<const DemoBakedScene> aBake)
    {
        aRayTracer.setScene(aLight, aGround, aBake, aConfiguration.display.softShadowSamples, aConfiguration.hasSceneGeometry());
        if (aConfiguration.hasImageShadows() && aConfiguration.getImageMethod() == DemoRayTracer::LAZY)
            aRayTracer.setLazy();
        else if (aConfiguration.hasImageShadows() && aConfiguration.getImageMethod() == DemoRayTracer::SOFT_SHADOW_VOLUME)
            aRayTracer.setSoftShadowVolume();
        if (aConfiguration.isAmbientOcclusion())
            aRayTracer.setAmbientOcclusion(aConfiguration.getAmbientRadius(), aConfiguration.display.ambientFalloff);
    }
}
