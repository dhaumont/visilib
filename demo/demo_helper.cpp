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
#define _USE_MATH_DEFINES
#include <math.h>
#include <iomanip>
#include <sstream>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <algorithm>
#include <chrono>
#include <ctime>
#include <filesystem>

#ifdef _WIN32
#include <windows.h>
#include <direct.h>
#else
#include <dirent.h>
#include <sys/stat.h>
#include <sys/types.h>
#endif
#include "demo_helper.h"
#include "demo_gltf_reader.h"
#include "math_vector_3.h"
#include "math_arithmetic.h"
#include "helper_triangle_mesh_container.h"
#include "helper_geometry_scene_reader.h"
#include "helper_synthetic_mesh_builder.h"
#include "visilib_core.h"
#include "visibility_line_sampler.h"
/* Included by path relative to this file so that the test target, which also compiles
demo_helper.cpp without adding demo/external/json to its include dirs, still finds it. */
#include "external/json/json.hpp"

using namespace visilib;
using namespace visilibDemo;

void DemoHelper::generatePolygon(std::vector<float>& v, size_t vertexCount, float size, float phi, float scaling, float eta)
{
    std::vector<MathVector3f> vertices;
    std::vector<int> indices;

    /* The polygon of the xy plane, its normal z turned by pi/2 - eta about y, to (cos eta, 0, sin eta), then by phi
    about z, to the radial direction (cos eta cos phi, cos eta sin phi, sin eta), and moved out along it. At eta = 0
    it is the polygon of the x layout. */
    HelperSyntheticMeshBuilder::generateRegularPolygon(indices, vertices, vertexCount);
    HelperSyntheticMeshBuilder::scale(vertices, size * scaling);
    HelperSyntheticMeshBuilder::rotate(vertices, 0, (float)M_PI_2 - eta, phi);
    HelperSyntheticMeshBuilder::translate(vertices,  MathVector3f(scaling * cos(eta) * cos(phi), scaling * cos(eta) * sin(phi), scaling * sin(eta)));

    v.clear();
    for (size_t i = 0; i < vertices.size(); i++)
    {
        v.push_back(vertices[i].x); v.push_back(vertices[i].y); v.push_back(vertices[i].z);
    }
}

/* S sits opposite R, so its eta is negated: the same eta turns both polygons the same way about the origin. */
void DemoHelper::generateRegionQuery(const DemoConfiguration& configuration, std::vector<float>& v0, std::vector<float>& v1)
{
    generatePolygon(v0, configuration.vertexCount0, configuration.scaling0, configuration.phi0 - (float)M_PI, configuration.globalScaling, -configuration.eta0);
    generatePolygon(v1, configuration.vertexCount1, configuration.scaling1, configuration.phi1, configuration.globalScaling, configuration.eta1);
}

bool DemoHelper::load(visilib::HelperTriangleMeshContainer* scene, const std::string& fileName, bool removeDegeneratedTriangles)
{
    HelperGeometrySceneReader reader(scene);

    bool result = reader.readFileObj(fileName);

    if (removeDegeneratedTriangles)
    {
        scene->removeDegeneratedTriangles(0.000001f);
    }
    return result;
}

namespace
{
    /* The triangles of a model flat at the precision of its floats are dropped: those whose edge cross product (twice
    their area, as a vector) is below 1e-12 times the squared diagonal of the model's box in every coordinate. The
    threshold follows the size of the model, whatever its units: an absolute one dropped the real triangles of a
    dense model (the 5 million of model.glb are each smaller than 1e-6 in its units). */
    void removeFlatTriangles(HelperTriangleMeshContainer* aContainer)
    {
        GeometryAABBf box;
        for (const HelperTriangleMesh* mesh : aContainer->getMeshArray())
        {
            for (const MathVector3f& v : mesh->getVertices())
            {
                box.grow(v);
            }
        }
        if (box.isEmpty())
            return;
        const float diagonal = box.getExtent().getSquaredNorm();
        aContainer->removeDegeneratedTriangles(1e-12f * diagonal);
    }
}

HelperTriangleMeshContainer* DemoHelper::loadOccluders(const DemoOccludersScene& aScene, float aGlobalScaling)
{
    HelperTriangleMeshContainer* container = new HelperTriangleMeshContainer();

    /* A model is read as it stands and brought to the unit box, so that whatever units the file was written in,
    the thing set between the two query polygons is one box wide; the faces left degenerate by the reading are
    dropped on the way in. The generated scenes are written where they belong. A file that is not there gives no
    scene at all rather than an empty box. */
    bool loaded = false;
    switch (aScene.format)
    {
    case DemoOccludersScene::OBJ:
        loaded = load(container, aScene.geometryPath(), false);
        break;
    case DemoOccludersScene::GLB:
    {
        std::string error;
        loaded = DemoGltfReader::read(aScene.geometryPath(), container, error);
        if (!loaded)
            std::cerr << "occluders: " << error << std::endl;
        break;
    }
    default:
        std::cerr << "occluders: the format " << DemoOccludersScene::formatName(aScene.format) << " of '" << aScene.stem << "' cannot be read yet" << std::endl;
        delete container;
        return nullptr;
    }
    if (!loaded || container->getGeometryCount() == 0)
    {
        std::cerr << "occluders: cannot read '" << aScene.geometryPath() << "' (" << aScene.stem << ")" << std::endl;
        delete container;
        return nullptr;
    }

    if (aScene.fitToUnitBox)
    {
        removeFlatTriangles(container);
        HelperSyntheticMeshBuilder::rescaleToUnitBox(container);
    }
    HelperSyntheticMeshBuilder::scale(container, aGlobalScaling);
    return container;
}

HelperTriangleMeshContainer* DemoHelper::loadOccluders(const std::string& aStem, float aGlobalScaling)
{
    DemoOccludersScene scene;
    if (!DemoOccludersScene::find(aStem, scene))
    {
        if (!aStem.empty())
            std::cerr << "occluders: no description '" << aStem << "' in " << DemoOccludersScene::folder() << std::endl;
        return nullptr;
    }
    return loadOccluders(scene, aGlobalScaling);
}

void DemoHelper::resetOccluderTransform(DemoConfiguration& aConfiguration)
{
    DemoOccludersScene scene;
    if (!DemoOccludersScene::find(aConfiguration.occluders, scene))
        scene = DemoOccludersScene();
    aConfiguration.occluderScaling = scene.size;
    aConfiguration.occluderRotationX = scene.rotationX;
    aConfiguration.occluderRotationY = scene.rotationY;
    aConfiguration.occluderRotationZ = scene.rotationZ;
}

GeometryOccluderSet* DemoHelper::createOccluderSet(HelperTriangleMeshContainer* aContainer, size_t aBvhLeafSize)
{
    GeometryOccluderSet* occluderSet = new GeometryOccluderSet();
    occluderSet->setFaceBvhLeafSize(aBvhLeafSize);
    // no container (the occluders did not read): no occluder
    for (size_t index = 0; aContainer != nullptr && index < aContainer->getGeometryCount(); index++)
    {
        GeometryDiscreteMeshDescription* info = aContainer->createTriangleMeshDescription(index);
        occluderSet->addOccluder(info);
    }
    occluderSet->prepare();

    return occluderSet;
}

void DemoHelper::getDefaultOrientation(float& theta, float& phi)
{
    /* Every scene starts standing the x axis of the test cases on z. */
    theta = 0.0f;
    phi = (float)M_PI_2;
}

void DemoHelper::transformOccluders(HelperTriangleMeshContainer* container, const DemoConfiguration& configuration)
{
    HelperSyntheticMeshBuilder::scale(container, configuration.occluderScaling);
    HelperSyntheticMeshBuilder::rotate(container, configuration.occluderRotationX, configuration.occluderRotationY, configuration.occluderRotationZ);
}

namespace
{
    /* The occluders of a monster case, read as they stand: not brought to the unit box, not scaled, turned nor lifted,
    so that the faces are those the query had (both layouts, see DemoMonsterCase). */
    HelperTriangleMeshContainer* loadOccluderFile(const DemoConfiguration& configuration)
    {
        DemoOccludersScene scene;
        scene.filename = configuration.occluderFile;
        scene.stem = std::filesystem::path(configuration.occluderFile).stem().string();
        scene.format = DemoOccludersScene::OBJ;
        scene.fitToUnitBox = false;
        return DemoHelper::loadOccluders(scene, 1.0f);
    }
}

HelperTriangleMeshContainer* DemoHelper::createRegionScene(const DemoConfiguration& configuration)
{
    if (!configuration.occluderFile.empty())
    {
        return loadOccluderFile(configuration);
    }
    HelperTriangleMeshContainer* container = loadOccluders(configuration.occluders, configuration.globalScaling);
    if (container != nullptr)
    {
        transformOccluders(container, configuration);
    }
    return container;
}

MathMatrix4f DemoHelper::getOccluderMatrix(const DemoConfiguration& aConfiguration)
{
    MathMatrix4f scale = MathMatrix4f::identity();
    scale.at(0, 0) = scale.at(1, 1) = scale.at(2, 2) = aConfiguration.occluderScaling;
    MathMatrix4f rotateX, rotateY, rotateZ;
    rotateX.setRotateX(aConfiguration.occluderRotationX);
    rotateY.setRotateY(aConfiguration.occluderRotationY);
    rotateZ.setRotateZ(aConfiguration.occluderRotationZ);
    return rotateZ * rotateY * rotateX * scale;
}

MathMatrix4f DemoHelper::computeOccluderPreview(const DemoConfiguration& aCommitted, const DemoConfiguration& anEdited, float aLift,
                                                const HelperTriangleMeshContainer* aContainer)
{
    MathMatrix4f undo = MathMatrix4f::identity();
    getOccluderMatrix(aCommitted).invert(undo);
    MathMatrix4f preview = getOccluderMatrix(anEdited) * undo;
    if (!anEdited.isLightingLayout())
    {
        return preview;
    }
    // the lift undone, then the lowest point of the occluders transformed set at the edited height
    MathMatrix4f lower = MathMatrix4f::identity();
    lower.setTranslation(MathVector3f(0.0f, 0.0f, -aLift));
    preview = preview * lower;
    float zMin = std::numeric_limits<float>::max();
    if (aContainer != nullptr)
    {
        for (const HelperTriangleMesh* mesh : aContainer->getMeshArray())
        {
            for (const MathVector3f& p : mesh->getVertices())
            {
                zMin = std::min(zMin, preview.multiply(p).z);
            }
        }
    }
    if (zMin == std::numeric_limits<float>::max())
    {
        zMin = 0.0f;
    }
    MathMatrix4f raise = MathMatrix4f::identity();
    raise.setTranslation(MathVector3f(0.0f, 0.0f, anEdited.occluderHeight * anEdited.globalScaling - zMin));
    return raise * preview;
}

HelperTriangleMeshContainer* DemoHelper::createLightingScene(const DemoConfiguration& configuration, float* aLift)
{
    if (!configuration.occluderFile.empty())
    {
        if (aLift != nullptr)
        {
            *aLift = 0.0f;
        }
        return loadOccluderFile(configuration);
    }
    HelperTriangleMeshContainer* container = loadOccluders(configuration.occluders, configuration.globalScaling);
    if (container == nullptr)
    {
        return nullptr;
    }

    float theta = 0.0f, phi = 0.0f;
    getDefaultOrientation(theta, phi);

    /* The scale commutes with the rotations: the default orientation, then the occluder transform, as in the region
    scene. */
    HelperSyntheticMeshBuilder::rotate(container, 0.0f, phi, theta);
    transformOccluders(container, configuration);

    // set on the ground: the lowest point of the occluders at the height occluderHeight above the receiver (z = 0)
    float zMin = 0.0f, zMax = 0.0f;
    getHeightRange(container, zMin, zMax);
    const float lift = configuration.occluderHeight * configuration.globalScaling - zMin;
    HelperSyntheticMeshBuilder::translate(container, MathVector3f(0.0f, 0.0f, lift));
    if (aLift != nullptr)
    {
        *aLift = lift;
    }
    return container;
}

void DemoHelper::getHeightRange(const HelperTriangleMeshContainer* container, float& zMin, float& zMax)
{
    zMin = std::numeric_limits<float>::max();
    zMax = -std::numeric_limits<float>::max();
    if (container != nullptr)
    {
        for (const HelperTriangleMesh* mesh : container->getMeshArray())
        {
            for (const MathVector3f& p : mesh->getVertices())
            {
                zMin = std::min(zMin, p.z);
                zMax = std::max(zMax, p.z);
            }
        }
    }
    if (zMin > zMax)
    {
        zMin = zMax = 0.0f;
    }
}

void DemoHelper::generateLightingQuery(const DemoConfiguration& configuration, std::vector<float>& v0, std::vector<float>& v1, float aLightCenterHeight)
{
    const float scaling = configuration.globalScaling;
    auto flatten = [](const std::vector<MathVector3f>& vertices, std::vector<float>& v)
    {
        v.clear();
        for (const MathVector3f& p : vertices)
        {
            v.push_back(p.x); v.push_back(p.y); v.push_back(p.z);
        }
    };

    /* The source: a polygon of the xy plane, its normal z turned to the radial direction
    d = (sin phi cos theta, sin phi sin theta, cos phi) by the rotation by phi about y then theta about z, so that
    it is tangent to the sphere, then moved out to the sphere. The winding of generateRegularPolygon gives it the
    normal -d: it faces the origin, as both polygons of the x layout do. */
    {
        std::vector<MathVector3f> vertices;
        std::vector<int> indices;
        HelperSyntheticMeshBuilder::generateRegularPolygon(indices, vertices, configuration.getSourceVertexCount());
        HelperSyntheticMeshBuilder::scale(vertices, configuration.scaling0 * scaling);
        HelperSyntheticMeshBuilder::rotate(vertices, 0.0f, configuration.sourcePhi, configuration.sourceTheta);
        const float phi = configuration.sourcePhi, theta = configuration.sourceTheta;
        const MathVector3f d(sin(phi) * cos(theta), sin(phi) * sin(theta), cos(phi));
        // the sphere of the light is centred on the occluders
        HelperSyntheticMeshBuilder::translate(vertices, d * (configuration.sourceRadius * scaling) + MathVector3f(0.0f, 0.0f, aLightCenterHeight));
        flatten(vertices, v0);
    }

    /* The receiver: a horizontal polygon turned about z, on the ground (z = 0). The half turn about x gives it the
    normal +z: it faces the light. */
    {
        std::vector<MathVector3f> vertices;
        std::vector<int> indices;
        HelperSyntheticMeshBuilder::generateRegularPolygon(indices, vertices, configuration.vertexCount1);
        HelperSyntheticMeshBuilder::scale(vertices, configuration.scaling1 * scaling);
        HelperSyntheticMeshBuilder::rotate(vertices, (float)M_PI, 0.0f, configuration.receiverRotation);
        flatten(vertices, v1);
    }
}

void DemoHelper::exportQueryToObj(const std::string& fileName, const std::vector<float>& v0, const std::vector<float>& v1, const HelperTriangleMeshContainer & aScene, float aScaling)
{
    std::ofstream myOutput(fileName.c_str());
    auto myMeshArray  = aScene.getMeshArray();
    int myOffset = 1;

    DemoHelper::appendPolygonRepresentationToFileObj(myOutput, myOffset, v0, 0.01 * aScaling);
    DemoHelper::appendPolygonRepresentationToFileObj(myOutput, myOffset, v1, 0.01 * aScaling);

    for (auto iter = myMeshArray.begin(); iter != myMeshArray.end(); iter++)
    {
        HelperGeometrySceneReader::appendMeshToFileObj(myOutput, myOffset, (*iter)->getVertices(), (*iter)->getIndices());
    }

    myOutput.close();   
}

void DemoHelper::appendPolygonRepresentationToFileObj(std::ofstream& stream, int& anOffset, const std::vector<float>& vertices, float aScaling)
{
    size_t myVertexCount = vertices.size() / 3;
    if (myVertexCount == 0)
        return;
    size_t i = 1;
    if (myVertexCount == 1)
    {
            //export a sphere to represent single points
        MathVector3f translation(vertices[0], vertices[1], vertices[2]);
        std::vector<int> sphere_indices;
        std::vector<MathVector3f> sphere_vertices;
        HelperSyntheticMeshBuilder::generateSphere(2, sphere_indices,  sphere_vertices);
        HelperSyntheticMeshBuilder::scale(sphere_vertices, aScaling);
        HelperSyntheticMeshBuilder::translate(sphere_vertices, translation);
        
        HelperGeometrySceneReader::appendMeshToFileObj(stream, anOffset, sphere_vertices, sphere_indices);            
    }
    else if (myVertexCount == 2)
    {
        std::vector<int> myIndices = {0,1};
        std::vector<MathVector3f> myVertices = 
        {
            MathVector3f(vertices[0], vertices[1], vertices[2]),
            MathVector3f(vertices[3], vertices[4], vertices[5])
        };

        HelperGeometrySceneReader::appendSegmentsToFileObj(stream, anOffset, myVertices, myIndices);      
    }
    else 
    {
        HelperGeometrySceneReader::appendPolygonToFileObj(stream, anOffset, vertices);
    }
}


void DemoHelper::configureDemoConfiguration(const std::string& name, DemoConfiguration& configuration)
{
}

const char* DemoConfiguration::modeName(Mode aMode)
{
    return aMode == SHADOW_DISCONTINUITY ? "SHADOW DISCONTINUITY" : aMode == SCENE_RENDERING ? "SCENE RENDERING" : aMode == AMBIENT_OCCLUSION ? "AMBIENT OCCLUSION" : "REGION VISIBILITY";
}

VisibilityLightType DemoConfiguration::getLightType() const
{
    if (isAmbientOcclusion())
    {
        return VisibilityLightType::AREA;   // the sources are the faces of the boxes around the receivers
    }
    if (isLightingLayout())
    {
        switch (lightKind)
        {
        case VisibilityLightType::DIRECTIONAL: return VisibilityLightType::DIRECTIONAL;
        case VisibilityLightType::POINT: return pencilCoordinates ? VisibilityLightType::POINT : VisibilityLightType::AREA;
        default: return VisibilityLightType::AREA;
        }
    }
    return isPencilChoiceAvailable() && pencilCoordinates ? VisibilityLightType::POINT : VisibilityLightType::AREA;
}

bool DemoConfiguration::isSourceSwapped() const
{
    return getLightType() == VisibilityLightType::POINT && mode == REGION_VISIBILITY && vertexCount1 == 1 && vertexCount0 != 1;
}

size_t DemoConfiguration::getSourceVertexCount() const
{
    if (isLightingLayout())
    {
        /* A point light is its single vertex, and so is a directional light: its rays run from it toward the origin,
        and the library takes as its polygon the receiver projected along them (see visilib::VisibilityLightGeometry). */
        switch (lightKind)
        {
        case VisibilityLightType::POINT:
        case VisibilityLightType::DIRECTIONAL: return 1;
        default: return std::max<size_t>(areaLightVertexCount, 2);
        }
    }
    return vertexCount0;
}

VisibilityExactQueryConfiguration::SolverType DemoConfiguration::getSolverType() const
{
    if (monteCarlo)
    {
        return VisibilityExactQueryConfiguration::MONTE_CARLO;
    }
    /* The region mode runs the aperture finder (areVisible always does). The shadow mode traces the arcs with the
    solver chosen, the aperture finder or the sequential solver. */
    return mode == REGION_VISIBILITY ? VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER : solverType;
}

double DemoConfiguration::getMinimumApertureSize() const
{
    return (minimumApertureEnabled || monteCarlo) ? minimumApertureSize : 0.0;
}

double DemoConfiguration::getNormalizedMinimumApertureSize() const
{
    const double polygonSize = 2.0 * std::max(scaling0, scaling1);
    const double aperture = getMinimumApertureSize();
    return (aperture * aperture) / (polygonSize * polygonSize);
}

size_t DemoConfiguration::getMonteCarloRayCount() const
{
    return GeometryConvexPolygonRandomSampler::getSampleCount(getNormalizedMinimumApertureSize(), confidenceValue);
}

bool DemoConfiguration::isPencilChoiceAvailable() const
{
    if (isLightingLayout())
    {
        return lightKind == VisibilityLightType::POINT;
    }
    // a single point at exactly one end: two points are a segment, cast as one ray
    return (vertexCount0 == 1) != (vertexCount1 == 1);
}

DemoConfiguration DemoConfiguration::defaultsFor(Mode aMode)
{
    DemoConfiguration d;
    d.mode = aMode;
    if (aMode == SHADOW_DISCONTINUITY)
    {
        d.solverType = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
        d.enlargedReceiver = true;
        d.display.stabbingLines = false;
    }
    else if (aMode == SCENE_RENDERING)
    {
        // each receiver is lit through the split tree of its query, without early stop; the ground is enlarged to hold
        // every shadow, as in the shadow mode (the bake computes it, see DemoSceneBaker)
        d.solverType = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
        d.enlargedReceiver = true;
        d.display.stabbingLines = false;
    }
    else if (aMode == AMBIENT_OCCLUSION)
    {
        d.solverType = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
        d.display.stabbingLines = false;
        d.display.softShadowMethod = 2;   // lazy: neither a bake nor noise
        d.scaling1 = 1.0f;                // the ground: no shadow enlarges it
    }
    return d;
}

void DemoConfiguration::setMode(Mode aMode)
{
    const DemoConfiguration d = defaultsFor(aMode);
    // the ground at the default size of the mode left takes that of the new one
    if (scaling1 == defaultsFor(mode).scaling1)
        scaling1 = d.scaling1;
    mode = aMode;
    solverType = d.solverType;
    enlargedReceiver = d.enlargedReceiver;
    display.samplingLines = d.display.samplingLines;
    display.stabbingLines = d.display.stabbingLines;
    if (aMode == AMBIENT_OCCLUSION)
        display.softShadowMethod = d.display.softShadowMethod;
}

void DemoConfiguration::resetSection(Section section)
{
    const DemoConfiguration d = defaultsFor(mode);
    switch (section)
    {
    case SECTION_SCENE:
        occluders = d.occluders;
        resetSection(SECTION_OCCLUDERS);
        break;
    case SECTION_OCCLUDERS:
        // the size and rotations the description of the occluders starts them with
        DemoHelper::resetOccluderTransform(*this);
        occluderHeight = d.occluderHeight;
        break;
    case SECTION_QUERY_POLYGONS:
        vertexCount0 = d.vertexCount0;
        vertexCount1 = d.vertexCount1;
        scaling0 = d.scaling0;
        scaling1 = d.scaling1;
        phi0 = d.phi0;
        eta0 = d.eta0;
        phi1 = d.phi1;
        eta1 = d.eta1;
        break;
    case SECTION_QUERY_LIGHT:
        lightKind = d.lightKind;
        areaLightVertexCount = d.areaLightVertexCount;
        scaling0 = d.scaling0;
        sourceTheta = d.sourceTheta;
        sourcePhi = d.sourcePhi;
        sourceRadius = d.sourceRadius;
        vertexCount1 = d.vertexCount1;
        scaling1 = d.scaling1;
        receiverRotation = d.receiverRotation;
        enlargedReceiver = d.enlargedReceiver;
        shadowArcs = d.shadowArcs;
        formFactor = d.formFactor;
        break;
    case SECTION_DISPLAY:
        display = d.display;
        cameraMode = d.cameraMode;
        cameraFov = d.cameraFov;
        walkSpeed = d.walkSpeed;
        break;
    case SECTION_SOLVER_TRACES:
        display.removedEdges = d.display.removedEdges;
        display.removedTriangles = d.display.removedTriangles;
        display.samplingLines = d.display.samplingLines;
        display.samplingLinesFree = d.display.samplingLinesFree;
        display.samplingLinesBlocked = d.display.samplingLinesBlocked;
        display.stabbingLines = d.display.stabbingLines;
        display.extremalStabbingLines = d.display.extremalStabbingLines;
        break;
    case SECTION_SOFT_SHADOW:
        display.softShadowShading = d.display.softShadowShading;
        display.lightIntensity = d.display.lightIntensity;
        display.softShadowMethod = d.display.softShadowMethod;
        display.softShadowSamples = d.display.softShadowSamples;
        display.softShadowSupersampling = d.display.softShadowSupersampling;
        display.softShadowShadows = d.display.softShadowShadows;
        display.ambientFalloff = d.display.ambientFalloff;
        ambientRadius = d.ambientRadius;
        display.rayTracing = d.display.rayTracing;
        break;
    case SECTION_SCENE_RENDERING:
        sceneGrouping = d.sceneGrouping;
        sceneReceivers = d.sceneReceivers;
        sceneExtract = d.sceneExtract;
        sceneBackfaceCulling = d.sceneBackfaceCulling;
        sceneSplit = d.sceneSplit;
        sceneSplitSize = d.sceneSplitSize;
        sceneSimplifyTrees = d.sceneSimplifyTrees;
        sceneHemisphereSize = d.sceneHemisphereSize;
        sceneMaxSeconds = d.sceneMaxSeconds;
        sceneThreads = d.sceneThreads;
        break;
    case SECTION_ADVANCED:
        // the occluder ordering is read by both exact solvers; the solver and the large occluders are of the shadow mode
        occluderOrdering = d.occluderOrdering;
        orderingRayCount = d.orderingRayCount;
        measureSamples = d.measureSamples;
        if (isLightingLayout())
        {
            solverType = d.solverType;
            largeOccluders = d.largeOccluders;
        }
        precisionType = d.precisionType;
        normalization = d.normalization;
        tolerance = d.tolerance;
        edgeChainTolerance = d.edgeChainTolerance;
        globalScaling = d.globalScaling;
        silhouetteOptimisation = d.silhouetteOptimisation;
        faceBvhLeafSize = d.faceBvhLeafSize;
        pencilCoordinates = d.pencilCoordinates;
#if EMBREE
        embree = d.embree;
#endif
        trace = d.trace;
        silent = d.silent;
        monsterCaseFolder = d.monsterCaseFolder;
        monsterCaseSeconds = d.monsterCaseSeconds;
        monsterCaseDepth = d.monsterCaseDepth;
        break;
    }
}

void DemoConfiguration::displaySettings()
{
    std::cout << std::endl << "Current Demo Settings: " << std::endl;

    std::cout << "  [Occluders:" << occluders << "]";
    std::cout << "[Source Size: " << scaling0 << " and " << scaling1 << "]";
    std::cout << "[Source Vertices: " << vertexCount0 << " and " << vertexCount1 << "]";
    std::cout << "[GlobalScaling:" << globalScaling << "]";
    std::cout << "[Tolerance:" << tolerance << "]";
    std::cout << std::endl;

    std::cout << "  [Mode: " << modeName(mode) << "]";
    std::cout << "[Silhouette: " << getStatusString(silhouetteOptimisation) << "]";
    std::cout << "[Normalization: " << normalizationName(normalization) << "]";
    std::cout << "[Light: " << lightName(getLightType()) << "]";
    std::cout << "[SolverType: " << toStr(getSolverType())<< "]";
    std::cout << "[Minimum aperture: " << getMinimumApertureSize() << "]";
  
    std::cout << "  [Arithmetic: " << toStr(precisionType) << "]" << std::endl;
#if EMBREE           
    std::cout << "[Embree:" << getStatusString(embree) << "]" << std::endl;
#endif

}


namespace
{
    /* Keys written by writeConfig: used to tell a typo apart from a key that belongs to
    a newer build of the demo. */
    const char* const cConfigKeys[] = {
        "mode", "vertexCount0", "vertexCount1", "silhouetteOptimisation", "faceBvhLeafSize",
        "normalizationType", "scaling0", "scaling1", "phi0", "eta0", "phi1", "eta1", "occluders", "globalScaling",
        "precisionType", "solverType", "monteCarlo", "tolerance", "edgeChainTolerance", "minimumApertureEnabled", "minimumApertureSize", "confidenceValue",
        "expected", "occluderOrdering", "orderingRayCount", "measureSamples", "largeOccluders",
        "lightKind", "areaLightVertexCount", "pencilCoordinates",
        "sourceTheta", "sourcePhi", "sourceRadius", "receiverRotation", "occluderHeight",
        "occluderRotationX", "occluderRotationY", "occluderRotationZ", "occluderScaling",
        "enlargedReceiver", "shadowArcs", "formFactor", "sceneRendering", "view", "trace", "silent",
        "monsterCaseFolder", "monsterCaseSeconds", "monsterCaseDepth", "polygon0", "polygon1", "occluderFile",
        /* The keys of the case files of before the two modes, still in the test case folder until the tests are
        refactored: "scaling" and "normalization" are read, the others are known and ignored. */
        "scaling", "normalization", "phi", "eta", "detectApertureOnly", "directionalLight", "lightType", "lightingLayout",
        "shadowDiscontinuities", "optimisedRepresentativeLine",
        // the receiver of the shadow mode is now on the ground, the occluders take the height (occluderHeight)
        "receiverHeight",
        // the scene as its index in the scene enum, before the scenes became files: ignored
        "sceneIndex"
#if EMBREE
        , "embree"
#endif
    };

    bool isKnownConfigKey(const std::string& key)
    {
        for (size_t i = 0; i < sizeof(cConfigKeys) / sizeof(cConfigKeys[0]); ++i)
        {
            if (key == cConfigKeys[i])
                return true;
        }
        return false;
    }

    /* Widening a float to double prints artifacts (0.21f becomes 0.20999999344348907).
    Emit the shortest decimal that reads back as the very same float, so the file stays
    readable without losing precision. */
    double asJsonNumber(float value)
    {
        for (int digits = 1; digits <= std::numeric_limits<float>::max_digits10; ++digits)
        {
            std::ostringstream text;
            text << std::setprecision(digits) << value;
            if (std::strtof(text.str().c_str(), nullptr) != value)
                continue;
            return std::strtod(text.str().c_str(), nullptr);
        }
        return static_cast<double>(value);
    }

    /* A present key carrying the wrong JSON type is reported and ignored, so that a
    hand edited file cannot silently half-apply. */
    void warnUnexpectedType(const nlohmann::json& root, const char* key)
    {
        if (root.contains(key))
            std::cerr << "config: key '" << key << "' has an unexpected type (" << root[key].type_name() << ")" << std::endl;
    }

    void readBool(const nlohmann::json& root, const char* key, bool& value)
    {
        if (root.contains(key) && root[key].is_boolean()) value = root[key].get<bool>();
        else warnUnexpectedType(root, key);
    }

    void readString(const nlohmann::json& root, const char* key, std::string& value)
    {
        if (root.contains(key) && root[key].is_string()) value = root[key].get<std::string>();
        else warnUnexpectedType(root, key);
    }

    /* An array of numbers, the coordinates of a polygon; a key absent leaves the values as they are. */
    void readFloats(const nlohmann::json& root, const char* key, std::vector<float>& values)
    {
        if (!root.contains(key))
            return;
        if (!root[key].is_array())
        {
            warnUnexpectedType(root, key);
            return;
        }
        std::vector<float> read;
        for (const nlohmann::json& value : root[key])
        {
            if (!value.is_number())
            {
                warnUnexpectedType(root, key);
                return;
            }
            read.push_back(value.get<float>());
        }
        values = read;
    }

    /* Numbers are read through double so that a hand edited file cannot overflow the
    target type: non finite values, or values outside the target range, are reported and
    dropped instead of quietly turning into inf or a wrapped integer. */
    template <typename T>
    void readNumber(const nlohmann::json& root, const char* key, T& value)
    {
        if (!root.contains(key))
            return;
        if (root[key].is_number())
        {
            const double candidate = root[key].get<double>();
            if (std::isfinite(candidate)
                && candidate <= static_cast<double>(std::numeric_limits<T>::max())
                && candidate >= static_cast<double>(std::numeric_limits<T>::lowest()))
            {
                value = static_cast<T>(candidate);
                return;
            }
            std::cerr << "config: key '" << key << "' is not a finite value in range, keeping "
                << value << std::endl;
            return;
        }
        warnUnexpectedType(root, key);
    }

    /* Vertex counts must be a whole number in a range the demo can actually build:
    accepting -5 as size_t would wrap around to 1.8e19 and hang the mesh generator. */
    const size_t cMaxVertexCount = 1024;

    void readCount(const nlohmann::json& root, const char* key, size_t& value)
    {
        if (!root.contains(key))
            return;
        if (root[key].is_number_integer())
        {
            const long long count = root[key].get<long long>();
            if (count >= 1 && count <= static_cast<long long>(cMaxVertexCount))
            {
                value = static_cast<size_t>(count);
                return;
            }
        }
        std::cerr << "config: key '" << key << "' must be an integer in [1, "
            << cMaxVertexCount << "], keeping " << value << std::endl;
    }

    /* The other enum fields are stored as their numeric value, as in the previous text format, and
    must stay inside the enumerators the scene builders know about. */
    template <typename T>
    void readEnum(const nlohmann::json& root, const char* key, T& value, int count)
    {
        if (!root.contains(key))
            return;
        if (root[key].is_number_integer())
        {
            const long long index = root[key].get<long long>();
            if (index >= 0 && index < static_cast<long long>(count))
            {
                value = static_cast<T>(index);
                return;
            }
        }
        std::cerr << "config: key '" << key << "' must be an integer in [0, " << count
            << "[, keeping " << static_cast<int>(value) << std::endl;
    }

    /* The arithmetic is stored by its name, which does not depend on the libraries the enum was compiled with. One that
    the solver was not compiled for is kept: it is the one of the file. */
    void readPrecision(const nlohmann::json& root, const char* key, VisibilityExactQueryConfiguration::PrecisionType& value)
    {
        if (!root.contains(key))
            return;
        if (root[key].is_string() && VisibilityExactQueryConfiguration::findPrecision(root[key].get<std::string>(), value))
            return;
        std::cerr << "config: key '" << key << "' must be the name of an arithmetic, such as \"DOUBLE\", keeping "
            << VisibilityExactQueryConfiguration::getPrecisionName(value) << std::endl;
    }

    std::string tolowerCopy(const std::string& text)
    {
        std::string result = text;
        for (size_t i = 0; i < result.size(); ++i)
        {
            if (result[i] >= 'A' && result[i] <= 'Z') result[i] = char(result[i] - 'A' + 'a');
        }
        return result;
    }

    /* File names are built from numbers, and a dot in a file name reads like an
    extension: 0.21 is written 0_21. Lower case, because two names differing only by
    case would be a mess on a case insensitive filesystem. */
    std::string fileNameTag(double value)
    {
        std::ostringstream text;
        text << value;

        std::string tag = tolowerCopy(text.str());
        for (size_t i = 0; i < tag.size(); ++i)
        {
            if (tag[i] == '.' || tag[i] == '-' || tag[i] == '+') tag[i] = '_';
        }
        return tag;
    }

    /* toStr spells the enums out for the console ("double 64 bits; tol = 1e-11"), which
    makes unreadable and space ridden file names, so the names use short codes. */
    std::string solverTag(VisibilityExactQueryConfiguration::SolverType solver)
    {
        const std::string name = tolowerCopy(DemoConfiguration::toStr(solver));

        if (name.find("aperture") != std::string::npos) return "finder";
        if (name.find("sequential") != std::string::npos) return "sequential";
        if (name.find("monte") != std::string::npos) return "mc";
        return "solver";
    }

    bool readFile(const std::string& path, std::string& content)
    {
        std::ifstream input(path.c_str());
        if (!input.is_open())
            return false;

        std::ostringstream buffer;
        buffer << input.rdbuf();
        content = buffer.str();
        return true;
    }

    /* Only the last component may be missing, and an existing folder is not an error. */
    void ensureFolder(const std::string& folder)
    {
#ifdef _WIN32
        _mkdir(folder.c_str());
#else
        mkdir(folder.c_str(), 0777);
#endif
    }

    /* Trailing blanks carry no meaning in a JSON document, but they do differ when two
    files are compared as text. */
    std::string trimmed(const std::string& text)
    {
        size_t end = text.size();
        while (end > 0 && (text[end - 1] == '\n' || text[end - 1] == '\r' || text[end - 1] == ' ' || text[end - 1] == '\t'))
            --end;
        return text.substr(0, end);
    }

    /* The flags of the display options, by their name in the "display" object of the view. */
    template <typename O, typename F>
    void forEachDisplayFlag(O& options, F f)
    {
        f("scene", options.scene);
        f("bvhLeaves", options.bvhLeaves);
        f("grid", options.grid);
        f("axes", options.axes);
        f("removedEdges", options.removedEdges);
        f("removedTriangles", options.removedTriangles);
        f("stabbingLines", options.stabbingLines);
        f("extremalStabbingLines", options.extremalStabbingLines);
        f("samplingLines", options.samplingLines);
        f("samplingLinesFree", options.samplingLinesFree);
        f("samplingLinesBlocked", options.samplingLinesBlocked);
        f("shadowEEE", options.shadowEEE);
        f("shadowVE", options.shadowVE);
        f("shadowInternal", options.shadowInternal);
        f("liveShadowArcs", options.liveShadowArcs);
        f("apertures", options.apertures);
        f("cullSourceBackFaces", options.cullSourceBackFaces);
    }

    /* The keys that change what is computed: every key but the view. Two files that agree on them hold the
    same case, whatever they show. */
    nlohmann::json withoutView(nlohmann::json root)
    {
        if (root.is_object())
            root.erase("view");
        return root;
    }
}

std::string DemoConfiguration::jsonString() const
{
    /* Every setting is written, whatever its value: a case file holds no default left implicit. */
    nlohmann::json root;

    root["mode"] = int(mode);
    root["occluders"] = occluders;
    root["occluderScaling"] = asJsonNumber(occluderScaling);
    root["occluderRotationX"] = asJsonNumber(occluderRotationX);
    root["occluderRotationY"] = asJsonNumber(occluderRotationY);
    root["occluderRotationZ"] = asJsonNumber(occluderRotationZ);

    root["vertexCount0"] = vertexCount0;
    root["vertexCount1"] = vertexCount1;
    root["scaling0"] = asJsonNumber(scaling0);
    root["scaling1"] = asJsonNumber(scaling1);
    root["phi0"] = asJsonNumber(phi0);
    root["eta0"] = asJsonNumber(eta0);
    root["phi1"] = asJsonNumber(phi1);
    root["eta1"] = asJsonNumber(eta1);

    root["lightKind"] = int(lightKind);
    root["areaLightVertexCount"] = areaLightVertexCount;
    root["sourceTheta"] = asJsonNumber(sourceTheta);
    root["sourcePhi"] = asJsonNumber(sourcePhi);
    root["sourceRadius"] = asJsonNumber(sourceRadius);
    root["receiverRotation"] = asJsonNumber(receiverRotation);
    root["occluderHeight"] = asJsonNumber(occluderHeight);
    root["enlargedReceiver"] = enlargedReceiver;
    root["shadowArcs"] = shadowArcs;
    root["formFactor"] = formFactor;
    root["sceneRendering"] = { { "grouping", sceneGrouping }, { "receivers", sceneReceivers }, { "extract", sceneExtract }, { "backfaceCulling", sceneBackfaceCulling }, { "simplifyTrees", sceneSimplifyTrees }, { "split", sceneSplit }, { "splitSize", sceneSplitSize }, { "hemisphereSize", sceneHemisphereSize }, { "ambientRadius", ambientRadius }, { "maxSeconds", sceneMaxSeconds }, { "threads", sceneThreads } };

    root["monteCarlo"] = monteCarlo;
    root["minimumApertureEnabled"] = minimumApertureEnabled;
    root["minimumApertureSize"] = minimumApertureSize;
    root["confidenceValue"] = confidenceValue;

    root["solverType"] = solverType;
    root["occluderOrdering"] = int(occluderOrdering);
    root["orderingRayCount"] = orderingRayCount;
    root["measureSamples"] = measureSamples;
    root["largeOccluders"] = largeOccluders;
    root["precisionType"] = VisibilityExactQueryConfiguration::getPrecisionName(precisionType);
    root["normalizationType"] = int(normalization);
    root["tolerance"] = tolerance;
    root["edgeChainTolerance"] = edgeChainTolerance;
    root["globalScaling"] = asJsonNumber(globalScaling);
    root["silhouetteOptimisation"] = silhouetteOptimisation;
    root["faceBvhLeafSize"] = faceBvhLeafSize;
    root["pencilCoordinates"] = pencilCoordinates;
#if EMBREE
    root["embree"] = embree;
#endif
    root["trace"] = trace;
    root["silent"] = silent;
    root["monsterCaseFolder"] = monsterCaseFolder;
    root["monsterCaseSeconds"] = monsterCaseSeconds;
    root["monsterCaseDepth"] = monsterCaseDepth;
    // a monster case: its polygons and its occluders (see DemoMonsterCase)
    if (hasExplicitPolygons())
    {
        nlohmann::json polygons[2];
        for (int i = 0; i < 2; i++)
            for (float x : (i == 0 ? polygon0 : polygon1))
                polygons[i].push_back(asJsonNumber(x));
        root["polygon0"] = polygons[0];
        root["polygon1"] = polygons[1];
    }
    if (!occluderFile.empty())
        root["occluderFile"] = occluderFile;

    /* Only written when set: a file exported straight from the interface carries no
    expectation, and its absence must not show up as an empty key. */
    if (!expected.empty())
        root["expected"] = expected;

    nlohmann::json view;
    view["editMode"] = editMode;
    nlohmann::json flags;
    forEachDisplayFlag(display, [&flags](const char* key, const bool& value) { flags[key] = value; });
    view["display"] = flags;
    view["softShadow"] = { { "shading", display.softShadowShading }, { "intensity", display.lightIntensity },
        { "method", display.softShadowMethod }, { "samples", display.softShadowSamples },
        { "supersampling", display.softShadowSupersampling }, { "shadows", display.softShadowShadows }, { "falloff", display.ambientFalloff }, { "rayTracing", display.rayTracing } };
    if (hasViewMatrix)
    {
        view["matrix"] = viewMatrix;
    }
    view["mode"] = cameraMode;
    view["fov"] = cameraFov;
    view["walkSpeed"] = walkSpeed;
    root["view"] = view;

    return root.dump(2);
}

void DemoConfiguration::writeConfig(const std::string& filename)
{
    std::ofstream output(filename);
    if (!output.is_open())
    {
        std::cerr << "config: cannot write '" << filename << "'" << std::endl;
        return;
    }
    output << jsonString() << std::endl;
    output.close();
}

std::string DemoConfiguration::caseFileName() const
{
    /* The mode and the scene, then one segment per setting that differs from the default of a configuration of the
    same mode: the name stays short, and two different setups still never share it. */
    const DemoConfiguration d = defaultsFor(mode);

    std::ostringstream file;
    file << (mode == SHADOW_DISCONTINUITY ? "shadow" : mode == SCENE_RENDERING ? "scene" : mode == AMBIENT_OCCLUSION ? "ao" : "region") << "__" << (occluders.empty() ? std::string("none") : tolowerCopy(occluders));

    auto segment = [&file](bool differs, const std::string& tag, const std::string& value)
    {
        if (differs)
            file << "__" << tag << value;
    };
    auto pair = [](const std::string& a, const std::string& b) { return a + "_" + b; };

    segment(occluderScaling != d.occluderScaling || occluderRotationX != d.occluderRotationX
            || occluderRotationY != d.occluderRotationY || occluderRotationZ != d.occluderRotationZ,
        "oc", pair(pair(fileNameTag(occluderRotationX), fileNameTag(occluderRotationY)), pair(fileNameTag(occluderRotationZ), fileNameTag(occluderScaling))));

    if (mode == REGION_VISIBILITY)
    {
        segment(vertexCount0 != d.vertexCount0 || vertexCount1 != d.vertexCount1, "s", pair(std::to_string(vertexCount0), std::to_string(vertexCount1)));
        segment(scaling0 != d.scaling0 || scaling1 != d.scaling1, "sc", pair(fileNameTag(scaling0), fileNameTag(scaling1)));
        segment(phi0 != d.phi0 || eta0 != d.eta0 || phi1 != d.phi1 || eta1 != d.eta1, "pe",
            pair(pair(fileNameTag(phi0), fileNameTag(eta0)), pair(fileNameTag(phi1), fileNameTag(eta1))));
    }
    else
    {
        static const char* lights[] = { "area", "point", "dir" };
        const bool lit = !isAmbientOcclusion();   // the ambient occlusion has no light
        segment(lit && lightKind != d.lightKind, "", lights[int(lightKind)]);
        segment(lit && lightKind != VisibilityLightType::POINT && (areaLightVertexCount != d.areaLightVertexCount || scaling0 != d.scaling0),
            "l", pair(std::to_string(areaLightVertexCount), fileNameTag(scaling0)));
        segment(lit && (sourceTheta != d.sourceTheta || sourcePhi != d.sourcePhi || sourceRadius != d.sourceRadius),
            "st", pair(pair(fileNameTag(sourceTheta), fileNameTag(sourcePhi)), fileNameTag(sourceRadius)));
        segment(vertexCount1 != d.vertexCount1 || scaling1 != d.scaling1 || receiverRotation != d.receiverRotation,
            "rc", pair(pair(std::to_string(vertexCount1), fileNameTag(scaling1)), fileNameTag(receiverRotation)));
        segment(occluderHeight != d.occluderHeight, "oh", fileNameTag(occluderHeight));
        segment(isAmbientOcclusion() && ambientRadius != d.ambientRadius, "rad", fileNameTag(ambientRadius));
        if (isSceneRendering())
        {
            segment(sceneGrouping != d.sceneGrouping, "grp", std::to_string(sceneGrouping));
            segment(lit && sceneExtract != d.sceneExtract, "ext", std::to_string(sceneExtract));
            // the names of before for the geometry with or without the ground
            segment(sceneReceivers != d.sceneReceivers, "gnd", sceneReceivers == SCENE_GEOMETRY ? "0" : sceneReceivers == SCENE_GROUND_ONLY ? "only" : "1");
            // the split: a bake of its own (its triangles, its patches and its tiles differ)
            // a split of no division is no split: the same bake as none
            const int split = (splitsGeometry() ? SPLIT_GEOMETRY : 0) | (splitsGround() ? SPLIT_GROUND : 0);
            segment(split != SPLIT_NONE, "split", pair(std::to_string(split), fileNameTag(sceneSplitSize)));
            segment(splitsHemisphere(), "hemi", fileNameTag(sceneHemisphereSize));
        }
        // the scene mode always enlarges its ground, the ambient occlusion never (see isReceiverEnlarged): the flag is not part of their names
        segment(enlargedReceiver != d.enlargedReceiver && !isSceneRendering(), "enl", enlargedReceiver ? "1" : "0");
        if (mode == SHADOW_DISCONTINUITY)
        {
            segment(shadowArcs != d.shadowArcs, "arc", shadowArcs ? "1" : "0");
            segment(shadowArcs && formFactor != d.formFactor, "ff", formFactor ? "1" : "0");
        }
        segment(solverType != d.solverType && !monteCarlo, "", solverTag(solverType));
    }

    /* The occluder ordering, read by both exact solvers; the large occluders only by the sequential solver (shadow mode). */
    const bool sequential = isLightingLayout() && solverType == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
    segment(!monteCarlo && (occluderOrdering != d.occluderOrdering || (sequential && largeOccluders != d.largeOccluders)),
        "ord", sequential ? pair(std::to_string(int(occluderOrdering)), largeOccluders ? "1" : "0") : std::to_string(int(occluderOrdering)));
    segment(!monteCarlo && occluderOrdering == VisibilityExactQueryConfiguration::RAY_SAMPLING_ORDERING && orderingRayCount != d.orderingRayCount,
        "nr", std::to_string(orderingRayCount));

    segment(monteCarlo, "mc", fileNameTag(confidenceValue));
    segment(getMinimumApertureSize() != d.getMinimumApertureSize(), "ap", fileNameTag(getMinimumApertureSize()));
    segment(precisionType != d.precisionType, "", DemoHelper::precisionTag(precisionType));
    segment(normalization != d.normalization, "n", std::to_string(int(normalization)));
    segment(tolerance != d.tolerance, "tol", fileNameTag(tolerance));
    segment(edgeChainTolerance != d.edgeChainTolerance, "ect", fileNameTag(edgeChainTolerance));
    segment(globalScaling != d.globalScaling, "gs", fileNameTag(globalScaling));
    segment(silhouetteOptimisation != d.silhouetteOptimisation, "sil", "0");
    segment(faceBvhLeafSize != d.faceBvhLeafSize, "bvh", std::to_string(faceBvhLeafSize));
    segment(isPencilChoiceAvailable() && pencilCoordinates != d.pencilCoordinates, "pc", "0");
#if EMBREE
    segment(embree != d.embree, "emb", embree ? "1" : "0");
#endif
    file << ".json";

    return file.str();
}

bool DemoConfiguration::writeTestCase(const std::string& folder, std::string& message) const
{
    const std::string name = caseFileName();
    const std::string path = folder + "/" + name;
    const std::string body = jsonString();

    std::string existing;
    if (readFile(path, existing))
    {
        if (trimmed(existing) == body)
        {
            message = name + " already holds these settings";
            return false;
        }

        /* The same case seen differently: the view is brought up to date, and every other key of the file,
        the expectation written by hand among them, stays as it is. The expectation is the only key the
        interface does not set, so it is left out of the comparison. */
        nlohmann::json old = nlohmann::json::parse(existing, nullptr, false);
        nlohmann::json current = nlohmann::json::parse(body, nullptr, false);
        nlohmann::json oldCase = withoutView(old);
        nlohmann::json currentCase = withoutView(current);
        if (!old.is_discarded() && old.is_object())
        {
            if (oldCase.contains("expected") && !currentCase.contains("expected"))
                currentCase["expected"] = oldCase["expected"];

        }
        if (old.is_discarded() || !old.is_object() || oldCase != currentCase)
        {
            message = name + " already exists with different content, keeping it as it is";
            return false;
        }
        old["view"] = current["view"];
        std::ofstream output(path.c_str());
        if (!output.is_open())
        {
            message = "could not write " + path;
            return false;
        }
        output << old.dump(2) << std::endl;
        message = "updated the view of " + path;
        return true;
    }

    ensureFolder(folder);

    std::ofstream output(path.c_str());
    if (!output.is_open())
    {
        message = "could not write " + path;
        return false;
    }

    output << body << std::endl;
    output.close();

    message = "wrote " + path;
    return true;
}

void DemoConfiguration::readConfig(const std::string& filename)
{
    std::ifstream input(filename);
    if (!input.is_open())
        return;

    /* Never throw on a hand edited file: is_discarded reports the syntax error and the
    current configuration is kept untouched. */
    nlohmann::json root = nlohmann::json::parse(input, nullptr, false);
    input.close();

    if (root.is_discarded() || !root.is_object())
    {
        std::cerr << "config: '" << filename << "' is not a valid JSON object" << std::endl;
        return;
    }

    readEnum(root, "mode", mode, MODE_COUNT);
    readCount(root, "vertexCount0", vertexCount0);
    readCount(root, "vertexCount1", vertexCount1);
    readBool(root, "silhouetteOptimisation", silhouetteOptimisation);
    readNumber(root, "faceBvhLeafSize", faceBvhLeafSize);
    faceBvhLeafSize = std::max(4, std::min(1024, faceBvhLeafSize));
    /* The normalization was a flag, the hypersphere or nothing, before the chart joined them: a file of that time
    still says which of the two it was. */
    bool myHyperSphere = false;
    if (root.contains("normalization"))
    {
        readBool(root, "normalization", myHyperSphere);
        normalization = myHyperSphere ? HYPERSPHERE_NORMALIZATION : NO_NORMALIZATION;
    }
    if (root.contains("normalizationType") && root["normalizationType"].is_number_integer())
    {
        const int myType = root["normalizationType"].get<int>();
        if (myType >= int(NO_NORMALIZATION) && myType <= int(CHART_NORMALIZATION))
        {
            normalization = NormalizationType(myType);
        }
        else
        {
            std::cerr << "config: unknown normalizationType " << myType << ", kept " << normalizationName(normalization) << std::endl;
        }
    }
    readEnum(root, "lightKind", lightKind, int(VisibilityLightType::COUNT));
    readCount(root, "areaLightVertexCount", areaLightVertexCount);
    readBool(root, "pencilCoordinates", pencilCoordinates);
    readBool(root, "monteCarlo", monteCarlo);
    readBool(root, "minimumApertureEnabled", minimumApertureEnabled);

    /* A file of before the per-source sizes gives one "scaling" to the two of them: it
    fills both, where the per-source keys, which a newer file carries, have the last word. */
    if (root.contains("scaling") && root["scaling"].is_number())
    {
        readNumber(root, "scaling", scaling0);
        scaling1 = scaling0;
    }
    readNumber(root, "scaling0", scaling0);
    readNumber(root, "scaling1", scaling1);

    /* The case files of before the per-polygon angles give one phi and one eta to both polygons; the per-polygon
    keys, which a newer file carries, have the last word. */
    float myAngle = 0.0f;
    if (root.contains("phi") && root["phi"].is_number())
    {
        readNumber(root, "phi", myAngle);
        phi0 = phi1 = myAngle;
    }
    if (root.contains("eta") && root["eta"].is_number())
    {
        readNumber(root, "eta", myAngle);
        eta0 = eta1 = myAngle;
    }
    readNumber(root, "phi0", phi0);
    readNumber(root, "eta0", eta0);
    readNumber(root, "phi1", phi1);
    readNumber(root, "eta1", eta1);
    /* The files of before the scenes became files store an index in an enum that is gone: they name no occluders,
    and no geometry is read for them. */
    occluders.clear();
    readString(root, "occluders", occluders);
    readNumber(root, "globalScaling", globalScaling);
    readPrecision(root, "precisionType", precisionType);
    readEnum(root, "solverType", solverType, VisibilityExactQueryConfiguration::SOLVER_COUNT);
    // Monte Carlo is a checkbox of its own: the combo holds the exact solvers only
    if (solverType == VisibilityExactQueryConfiguration::MONTE_CARLO)
    {
        solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
        monteCarlo = true;
    }
    readEnum(root, "occluderOrdering", occluderOrdering, VisibilityExactQueryConfiguration::OCCLUDER_ORDERING_COUNT);
    readNumber(root, "orderingRayCount", orderingRayCount);
    readNumber(root, "measureSamples", measureSamples);
    readBool(root, "largeOccluders", largeOccluders);
    readNumber(root, "tolerance", tolerance);
    readNumber(root, "edgeChainTolerance", edgeChainTolerance);
    readNumber(root, "minimumApertureSize", minimumApertureSize);
    readNumber(root, "confidenceValue", confidenceValue);
    readString(root, "expected", expected);

    readNumber(root, "sourceTheta", sourceTheta);
    readNumber(root, "sourcePhi", sourcePhi);
    readNumber(root, "sourceRadius", sourceRadius);
    readNumber(root, "receiverRotation", receiverRotation);
    readNumber(root, "occluderHeight", occluderHeight);
    readNumber(root, "occluderRotationX", occluderRotationX);
    readNumber(root, "occluderRotationY", occluderRotationY);
    readNumber(root, "occluderRotationZ", occluderRotationZ);
    readNumber(root, "occluderScaling", occluderScaling);

    readBool(root, "enlargedReceiver", enlargedReceiver);
    // the scene mode always enlarges its ground: a file written before says so too
    if (mode == SCENE_RENDERING)
        enlargedReceiver = true;
    readBool(root, "shadowArcs", shadowArcs);
    readBool(root, "formFactor", formFactor);
    if (root.contains("sceneRendering") && root["sceneRendering"].is_object())
    {
        const nlohmann::json& scene = root["sceneRendering"];
        readNumber(scene, "grouping", sceneGrouping);
        sceneGrouping = std::max(0, std::min(1, sceneGrouping));
        // the files of before have the ground as a flag: off, the geometry alone
        bool ground = true;
        readBool(scene, "ground", ground);
        sceneReceivers = ground ? SCENE_GEOMETRY_AND_GROUND : SCENE_GEOMETRY;
        readNumber(scene, "receivers", sceneReceivers);
        sceneReceivers = std::max(0, std::min(int(SCENE_RECEIVERS_COUNT) - 1, sceneReceivers));
        readNumber(scene, "extract", sceneExtract);
        sceneExtract = std::max(0, std::min(int(SCENE_EXTRACT_COUNT) - 1, sceneExtract));
        sceneBackfaceCulling = true;
        readBool(scene, "backfaceCulling", sceneBackfaceCulling);
        sceneSimplifyTrees = true;
        readBool(scene, "simplifyTrees", sceneSimplifyTrees);
        sceneSplit = SPLIT_NONE;
        readNumber(scene, "split", sceneSplit);
        sceneSplit = std::max(0, std::min(int(SCENE_SPLIT_COUNT) - 1, sceneSplit));
        sceneSplitSize = DemoConfiguration().sceneSplitSize;
        readNumber(scene, "splitSize", sceneSplitSize);
        if (!(sceneSplitSize >= 0.0))
            sceneSplitSize = DemoConfiguration().sceneSplitSize;
        sceneHemisphereSize = DemoConfiguration().sceneHemisphereSize;
        readNumber(scene, "hemisphereSize", sceneHemisphereSize);
        if (!(sceneHemisphereSize > 0.0))
            sceneHemisphereSize = DemoConfiguration().sceneHemisphereSize;
        ambientRadius = DemoConfiguration().ambientRadius;
        readNumber(scene, "ambientRadius", ambientRadius);
        if (!(ambientRadius > 0.0))
            ambientRadius = DemoConfiguration().ambientRadius;
        readNumber(scene, "maxSeconds", sceneMaxSeconds);
        sceneMaxSeconds = std::max(0.0, sceneMaxSeconds);
        readNumber(scene, "threads", sceneThreads);
        sceneThreads = std::max(0, sceneThreads);
    }

    /* The view: without it, or without its matrix, the demo keeps its display and resets the camera. Without a camera
mode, it opens in ortho. */
    hasViewMatrix = false;
    cameraMode = DemoCamera::ORTHO;
    cameraFov = 45.0;
    walkSpeed = 0.5;
    if (root.contains("view") && root["view"].is_object())
    {
        const nlohmann::json& view = root["view"];
        if (view.contains("editMode") && view["editMode"].is_number_integer())
        {
            const int myMode = view["editMode"].get<int>();
            if (myMode >= 0 && myMode <= 2)
                editMode = myMode;
        }
        if (view.contains("display") && view["display"].is_object())
        {
            const nlohmann::json& flags = view["display"];
            forEachDisplayFlag(display, [&flags](const char* key, bool& value) { readBool(flags, key, value); });
        }
        if (view.contains("softShadow") && view["softShadow"].is_object())
        {
            const nlohmann::json& image = view["softShadow"];
            readNumber(image, "shading", display.softShadowShading);
            display.lightIntensity = 1.0;
            readNumber(image, "intensity", display.lightIntensity);
            readNumber(image, "method", display.softShadowMethod);
            readNumber(image, "samples", display.softShadowSamples);
            readNumber(image, "supersampling", display.softShadowSupersampling);
            readBool(image, "shadows", display.softShadowShadows);
            display.ambientFalloff = false;
            readBool(image, "falloff", display.ambientFalloff);
            readNumber(image, "rayTracing", display.rayTracing);
            display.rayTracing = std::max(0, std::min(int(DemoDisplayOptions::RAY_TRACING_COUNT) - 1, display.rayTracing));
#ifndef EMBREE
            if (display.rayTracing == DemoDisplayOptions::RAY_TRACING_EMBREE)
                display.rayTracing = DemoDisplayOptions::RAY_TRACING_DEFAULT;
#endif
            display.softShadowSupersampling = std::max(1, std::min(8, display.softShadowSupersampling));
            display.softShadowMethod = std::max(0, std::min(3, display.softShadowMethod));
            display.softShadowSamples = std::max(1, std::min(4096, display.softShadowSamples));
            display.softShadowShading = std::max(0, std::min(1, display.softShadowShading));
            display.lightIntensity = std::max(0.0, std::min(1e6, display.lightIntensity));
        }
        readEnum(view, "mode", cameraMode, DemoCamera::MODE_COUNT);
        readNumber(view, "fov", cameraFov);
        cameraFov = std::max(20.0, std::min(100.0, cameraFov));
        readNumber(view, "walkSpeed", walkSpeed);
        walkSpeed = std::max(1e-3, std::min(100.0, walkSpeed));
        if (view.contains("matrix") && view["matrix"].is_array() && view["matrix"].size() == 16)
        {
            hasViewMatrix = true;
            for (size_t i = 0; i < 16; ++i)
            {
                const nlohmann::json& entry = view["matrix"][i];
                if (!entry.is_number() || !std::isfinite(entry.get<double>()))
                {
                    std::cerr << "config: the view matrix is not 16 finite numbers, the view is reset" << std::endl;
                    hasViewMatrix = false;
                    break;
                }
                viewMatrix[i] = entry.get<double>();
            }
        }
    }
#if EMBREE
    readBool(root, "embree", embree);
#endif
    readBool(root, "trace", trace);
    readBool(root, "silent", silent);
    readString(root, "monsterCaseFolder", monsterCaseFolder);
    readNumber(root, "monsterCaseSeconds", monsterCaseSeconds);
    readNumber(root, "monsterCaseDepth", monsterCaseDepth);
    // a file without a monster case leaves the one opened before
    clearMonsterCase();
    readFloats(root, "polygon0", polygon0);
    readFloats(root, "polygon1", polygon1);
    readString(root, "occluderFile", occluderFile);

    /* Unknown keys are reported and skipped rather than rejected: a file written by a
    newer build must still load in an older one, and vice versa. */
    for (auto it = root.begin(); it != root.end(); ++it)
    {
        if (!isKnownConfigKey(it.key()))
            std::cout << "config: ignoring unknown key '" << it.key() << "'" << std::endl;
    }
}

const std::string DemoConfiguration::toStr(VisibilityExactQueryConfiguration::PrecisionType p)
{
    std::stringstream stream;
    switch (p) 
    {
    case VisibilityExactQueryConfiguration::FLOAT:
        stream <<  "FLOAT "  << MathArithmetic<float>::bitsCount()<< " bits; tol = " << MathArithmetic<float>::Tolerance();
        break;
    case VisibilityExactQueryConfiguration::DOUBLE:
         stream << "DOUBLE " << MathArithmetic<double>::bitsCount()<< " bits; tol = " << MathArithmetic<double>::Tolerance();
        break;
#ifdef ENABLE_LEDA
    case VisibilityExactQueryConfiguration::LEDA_REAL:
        stream << "LEDA_REAL " <<MathArithmetic<MathLedaReal>::bitsCount()<< " bits; tol = " << MathArithmetic<MathLedaReal>::Tolerance();
        break;
#endif
#ifdef ENABLE_GMP
    case VisibilityExactQueryConfiguration::GMP_FLOAT:
        stream << "GMP_FLOAT "  <<MathArithmetic<MathGmpFloat>::bitsCount()<< " bits; tol = " << MathArithmetic<MathGmpFloat>::Tolerance();
        break;
    case VisibilityExactQueryConfiguration::GMP_RATIONAL:
        stream << "GMP_RATIONAL; tol = " << MathArithmetic<MathGmpRational>::Tolerance();
        break;
    case VisibilityExactQueryConfiguration::LAZY_RATIONAL:
        stream << "LAZY_RATIONAL; tol = " << MathArithmetic<MathLazyRational>::Tolerance();
        break;
    case VisibilityExactQueryConfiguration::LAZY_GMP_FLOAT:
        stream << "LAZY_GMP_FLOAT " << MathArithmetic<MathLazyGmpFloat>::bitsCount() << " bits; tol = " << MathArithmetic<MathLazyGmpFloat>::Tolerance();
        break;

#endif
#ifdef ENABLE_MPFR
    case VisibilityExactQueryConfiguration::MPFR:
        stream << "MPFR " << MathArithmetic<MathMpfr>::bitsCount() << " bits; tol = " << MathArithmetic<MathMpfr>::Tolerance();
        break;
    case VisibilityExactQueryConfiguration::LAZY_MPFR:
        stream << "LAZY_MPFR " << MathArithmetic<MathLazyMpfr>::bitsCount() << " bits; tol = " << MathArithmetic<MathLazyMpfr>::Tolerance();
        break;

#endif
    default:
        stream << "UNKNOWN";
        break;
    }

    return stream.str();
}


const std::string DemoConfiguration::toStr(VisibilityExactQueryConfiguration::SolverType p)
{
    switch (p) 
    {
    case VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER:
        return "EXACT_APERTURE_FINDER";
        break;
    case VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER:
        return "EXACT_SEQUENTIAL_SOLVER";
        break;
    case VisibilityExactQueryConfiguration::MONTE_CARLO:
        return "MONTE_CARLO";
        break;
    }
    return "UNKNOWN";
}

const std::string DemoConfiguration::toStr(visilib::VisibilityResult result)
{
    switch (result)
    {
        case visilib::VISIBLE: return "VISIBLE";
        case visilib::HIDDEN:  return "HIDDEN";
        case visilib::UNKNOWN: return "UNKNOWN";
        default:               return "FAILURE";
    }
}

/* Anything that is not VISIBLE or HIDDEN reads back as UNKNOWN, which the
consistency test takes for "no pin": a hand edited typo stays honest instead of
failing with a wrong expectation. */
visilib::VisibilityResult DemoConfiguration::resultFromName(const std::string& name)
{
    if (name == "VISIBLE") return visilib::VISIBLE;
    if (name == "HIDDEN")  return visilib::HIDDEN;
    return visilib::UNKNOWN;
}

void DemoConfiguration::displaySummary()
{
    std::string method = toStr(solverType);
    std::cout << method << " [Occluders : " << occluders << ", scaling: " << globalScaling << std::endl;
    std::cout << ", v0: " << vertexCount0 << ", vv1: " << vertexCount1 << "; phi: " << phi0 << ", " << phi1 << "; eta: " << eta0 << ", " << eta1;
    std::cout << "; precision: "<< toStr(precisionType) <<"; tolerance:" << tolerance << "; normalization: " << normalizationName(normalization) << "] ";
}

/* toStr spells the enums out for the console ("double 64 bits; tol = 1e-11"), which
makes unreadable and space ridden file names, so the names use short codes. */
std::string DemoHelper::precisionTag(VisibilityExactQueryConfiguration::PrecisionType precision)
{
    const std::string name = tolowerCopy(DemoConfiguration::toStr(precision));

    if (name.find("leda") != std::string::npos) return "LEDA";
    if (name.find("lazy_gmp_float") != std::string::npos) return "LAZYF";
    if (name.find("lazy_mpfr") != std::string::npos) return "LAZYM";
    if (name.find("lazy") != std::string::npos) return "LAZYQ";
    if (name.find("rational") != std::string::npos) return "GMPQ";
    if (name.find("gmp") != std::string::npos) return "GMPF";
    if (name.find("mpfr") != std::string::npos) return "MPFR";
    if (name.find("float") != std::string::npos) return "SP";
    return "DP";
}

std::string DemoHelper::testCaseFolder()
{
    /* The demo runs from wherever it is started, so the folder it saves into has to be
    known at configure time rather than guessed from the current directory. */
#ifdef TEST_CASES_DIR
    return TEST_CASES_DIR;
#else
    return "test_cases";
#endif
}

std::string DemoHelper::dataFolder()
{
#ifdef DEMO_DATA_DIR
    return DEMO_DATA_DIR;
#else
    return "demo/data";
#endif
}

std::string DemoConfiguration::getMonsterCaseFolder() const
{
    return monsterCaseFolder.empty() ? (std::filesystem::path(DemoHelper::testCaseFolder()) / "monster").string() : monsterCaseFolder;
}

std::string DemoHelper::traceFolder()
{
    const std::string folder = (std::filesystem::path(dataFolder()).parent_path() / "traces").string();
    std::error_code error;
    std::filesystem::create_directories(folder, error);
    return folder;
}

std::string DemoHelper::getTimestamp(bool aMilliseconds)
{
    const auto now = std::chrono::system_clock::now();
    const std::time_t seconds = std::chrono::system_clock::to_time_t(now);
    std::tm local{};
#ifdef _WIN32
    localtime_s(&local, &seconds);
#else
    localtime_r(&seconds, &local);
#endif
    char buffer[40];
    std::strftime(buffer, sizeof(buffer), "%Y-%m-%d_%H-%M-%S", &local);
    std::string stamp = buffer;
    if (aMilliseconds)
    {
        char milliseconds[8];
        snprintf(milliseconds, sizeof(milliseconds), "-%03d", int(std::chrono::duration_cast<std::chrono::milliseconds>(now.time_since_epoch()).count() % 1000));
        stamp += milliseconds;
    }
    return stamp;
}

std::vector<std::string> DemoHelper::listTestCaseFiles(const std::string& folder, bool withLightingLayout)
{
    std::vector<std::string> files = listJsonFiles(folder);

    if (!withLightingLayout)
    {
        files.erase(std::remove_if(files.begin(), files.end(),
            [](const std::string& name) { return name.find(cLightingTag) != std::string::npos || name.compare(0, 8, "shadow__") == 0 || name.compare(0, 4, "ao__") == 0; }), files.end());
    }
    return files;
}

std::vector<std::string> DemoHelper::listJsonFiles(const std::string& folder)
{
    std::vector<std::string> files;

#ifdef _WIN32
    WIN32_FIND_DATAA entry;
    HANDLE search = FindFirstFileA((folder + "\*.json").c_str(), &entry);
    if (search == INVALID_HANDLE_VALUE)
        return files;

    do
    {
        files.push_back(entry.cFileName);
    } while (FindNextFileA(search, &entry) != 0);
    FindClose(search);
#else
    DIR* directory = opendir(folder.c_str());
    if (directory == nullptr)
        return files;

    /* readdir is only asked about names, the .json suffix is the filter. */
    struct dirent* entry = nullptr;
    while ((entry = readdir(directory)) != nullptr)
    {
        const std::string name(entry->d_name);
        if (name.size() > 5 && name.compare(name.size() - 5, 5, ".json") == 0)
            files.push_back(name);
    }
    closedir(directory);
#endif

    /* The list is what the interface shows, so it must come out in the same order every
    time; readdir has no ordering promise. */
    std::sort(files.begin(), files.end());
    return files;
}
