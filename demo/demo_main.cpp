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

#ifdef _WIN32
#include <windows.h>
#endif
#ifdef USE_GLUT
#ifdef __APPLE__
#define GL_SILENCE_DEPRECATION \
#include <OpenGL/gl.h>
#include <GLUT/glut.h>
#else
#include <GL/gl.h>
#include <GL/glut.h>
#include <GL/freeglut.h>
#endif
#endif

#include <imgui.h>
#include <misc/cpp/imgui_stdlib.h>
#include <backends/imgui_impl_glut.h>
#include <backends/imgui_impl_opengl2.h>

#include <string>
#include <array>
#include <map>
#include <memory>
#include <set>
#include <atomic>
#include <chrono>
#include <mutex>
#include <thread>
#include <iostream>
#include <fstream>
#include <filesystem>
#define _USE_MATH_DEFINES
#include <math.h>
#include <stdio.h>
#include <execinfo.h>
#include <signal.h>
#include <stdlib.h>
#include <unistd.h>
// #include "xmmintrin.h"
// #include "pmmintrin.h"

#include "helper_triangle_mesh_container.h"
#include "helper_synthetic_mesh_builder.h"
#include "helper_geometry_scene_reader.h"
#include "demo_viewer_glut.h"
#include "demo_debug_visualisation_gl.h"
#include "demo_helper.h"
#include "demo_image_file.h"
#include "demo_raytracer.h"
#include "demo_scene_cameras.h"
#include "demo_scene_receivers.h"
#include "demo_bake_file.h"
#include "demo_file_browser.h"
#include "demo_scene_baker.h"
#include "demo_monster_case.h"
#include "visibility_query_result.h"
#include "visibility_split_tree.h"
#include "math_gmp_float.h"
#include "math_mpfr.h"
#include "math_arithmetic.h"
using namespace visilib;
using namespace std;
using namespace visilibDemo;

namespace visilibDemo
{
    class VisilibDemoMain;

    class VisilibDemoMain
    {
    public:
       bool show_demo_window;
       /* The folder browsers (modal: one frame asks for one, its popup then stays up until a choice is made or it is
       cancelled), one per use so that each keeps its own last folder: the test cases (Save case, Open case), and the
       configurations of the File menu. */
       DemoFileBrowser mCaseBrowser{ "cases", DemoHelper::testCaseFolder() };
       DemoFileBrowser mConfigBrowser{ "configs", std::filesystem::current_path().string() };
       bool mCaseBrowserSaves = false;     // mCaseBrowser was opened to save (else to open)
       bool mConfigBrowserSaves = false;   // mConfigBrowser was opened to save (else to open)
       std::string mConfigFileName = "config.json";   // the last name the File menu saved under
       std::string mStatusMessage;
        
        VisilibDemoMain()
        {
            show_demo_window = false;
        }
        ~VisilibDemoMain()
        {
            stopQuery(true);
            stopRender();
            mBaker.stop();
        }
        bool init()
        {
//            _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
//            _MM_SET_DENORMALS_ZERO_MODE(_MM_DENORMALS_ZERO_ON);
            readConfig("config.json");
            // a configuration naming no occluders (written before the scenes became files) starts on the default ones
            if (mDemoConfiguration.occluders.empty())
                mDemoConfiguration.occluders = DemoConfiguration::cDefaultOccluders;
            forceDisplay = true;
            initScene();
            return true;
        }

        /* The view of both layouts: from the side and a little above, with z up. In the lighting layout the light is
        at the top and the receiver at the bottom. The camera mode is kept: in walk mode, the eye goes where the
        perspective orbit camera would see that view from. */
        void resetView()
        {
#ifdef USE_GLUT
            glMatrixMode(GL_MODELVIEW);
            glLoadIdentity();
            gluLookAt(1, -1, 0.5,
                0, 0, 0,
                0, 0, 1);
            getMatrix();
            if (zprGetCameraMode() == DemoCamera::WALK)
            {
                zprSetCamera(DemoCamera::PERSPECTIVE, zprGetFov());
                zprChangeCamera(DemoCamera::WALK);
            }
#endif
        }

        /* The camera of the configuration given to the view (after the Reset of the display section). */
        void applyCameraSettings()
        {
#ifdef USE_GLUT
            zprChangeCamera(mDemoConfiguration.cameraMode);
            zprSetFov(mDemoConfiguration.cameraFov);
            zprSetWalkSpeed(mDemoConfiguration.walkSpeed);
            mRenderNextView = true;
#endif
        }

        /* The camera mode changed from the interface (the combo or the key c), keeping the view. */
        void changeCamera(int aMode)
        {
#ifdef USE_GLUT
            zprChangeCamera(aMode);
            mDemoConfiguration.cameraMode = zprGetCameraMode();
            mRenderNextView = true;
#endif
        }

        /* The saved cameras (see DemoSceneCameras) are those of the occluders of the Geometry combo: none without them,
        nor for a monster case, whose occluders are in a file of its own. */
        std::string getCameraStem() const
        {
            return mDemoConfiguration.occluderFile.empty() ? mDemoConfiguration.occluders : std::string();
        }

#ifdef USE_GLUT
        /* The view fitted to the occluders as they are drawn: neither the ground, nor the light and the query polygons. The
        direction of the view and the camera mode are kept. */
        void fitView()
        {
            std::vector<MathVector3d> points;
            if (meshContainer != nullptr)
            {
                for (const HelperTriangleMesh* mesh : meshContainer->getMeshArray())
                {
                    for (const MathVector3f& v : mesh->getVertices())
                    {
                        // while their transform is edited, they are drawn through its preview
                        const MathVector3f p = mEditingOccluders ? mOccluderPreview.multiply(v) : v;
                        points.push_back(convert<MathVector3d>(p));
                    }
                }
            }
            if (zprFit(points))
                mRenderNextView = true;
        }

        /* The view of a saved camera. It stays the selected one until the view moves (see trackSavedCamera). */
        void applySavedCamera(const DemoSceneCamera& aCamera)
        {
            zprLoadPose(aCamera.mode, aCamera.fov, aCamera.pose);
            mDemoConfiguration.cameraMode = zprGetCameraMode();
            mDemoConfiguration.cameraFov = zprGetFov();
            selectSavedCamera(aCamera.name);
            mRenderNextView = true;
        }

        /* The current view is that of the saved camera of this name. */
        void selectSavedCamera(const std::string& aName)
        {
            mSavedCamera = aName;
            mSavedCameraMatrix = _matrix;
            mSavedCameraMode = zprGetCameraMode();
            mSavedCameraFov = zprGetFov();
            mSavedCameraScaling = zprGetScaling();
            mSavedCameraView[0] = _viewport[2];
            mSavedCameraView[1] = _viewport[3];
        }

        /* Once per frame, the viewport of the interactive view set: the list follows the scene, and the selected camera
        the view. A view that moved, or of another mode or field of view, is no longer that of the camera. In a view of
        another size, or a scene of another scale, the camera is applied again: its eye stays where it was saved. */
        void trackSavedCamera()
        {
            const std::string stem = getCameraStem();
            if (!mSceneCamerasListed || stem != mSceneCamerasStem)
            {
                std::string error;
                mSceneCameras.clear();
                if (!stem.empty() && !mSceneCameras.read(DemoSceneCameras::path(stem), error))
                    setStatus("cameras of " + stem + ": " + error);
                if (stem != mSceneCamerasStem)
                    mSavedCamera.clear();
                mSceneCamerasStem = stem;
                mSceneCamerasListed = true;
            }
            if (mSavedCamera.empty())
                return;
            const DemoSceneCamera* camera = mSceneCameras.find(mSavedCamera);
            if (camera == nullptr || mSavedCameraMode != zprGetCameraMode() || mSavedCameraFov != zprGetFov()
                || !std::equal(_matrix.data(), _matrix.data() + 16, mSavedCameraMatrix.data()))
            {
                mSavedCamera.clear();
                return;
            }
            if (mSavedCameraScaling != zprGetScaling() || mSavedCameraView[0] != _viewport[2] || mSavedCameraView[1] != _viewport[3])
            {
                applySavedCamera(*camera);
                // the clipping planes follow the modelview
                zprSetViewport(_viewport[0], _viewport[1], _viewport[2], _viewport[3]);
            }
        }
#endif
        /* The longest side of the box of the occluders in the horizontal plane (x, y), 0 without occluders: the unit
        of the divisions of the split of the large polygons. Computed when the scene is built (mHorizontalExtent). */
        double computeHorizontalExtent() const
        {
            if (meshContainer == nullptr)
                return 0.0;
            float minimum[2] = { std::numeric_limits<float>::max(), std::numeric_limits<float>::max() };
            float maximum[2] = { -std::numeric_limits<float>::max(), -std::numeric_limits<float>::max() };
            for (const HelperTriangleMesh* mesh : meshContainer->getMeshArray())
            {
                for (const MathVector3f& p : mesh->getVertices())
                {
                    minimum[0] = std::min(minimum[0], p.x); maximum[0] = std::max(maximum[0], p.x);
                    minimum[1] = std::min(minimum[1], p.y); maximum[1] = std::max(maximum[1], p.y);
                }
            }
            if (minimum[0] > maximum[0])
                return 0.0;
            return double(std::max(maximum[0] - minimum[0], maximum[1] - minimum[1]));
        }

        /* The faces of the occluder set filled with one color per leaf of its face BVH, built at the first frame that
        shows them after the set changed (mBvhLeavesValid); null without an occluder set. */
        const DemoColoredTriangles* getBvhLeafTriangles()
        {
            if (occluderSet == nullptr)
                return nullptr;
            if (!mBvhLeavesValid)
            {
                mBvhLeaves.vertices.clear();
                mBvhLeaves.colors.clear();
                size_t leaf = 0;
                occluderSet->getFaceBvh().forEachLeaf([&](const GeometryFaceBvh::Face* someFaces, size_t aCount)
                {
                    // a color of the leaf index, its channels hashed apart and kept away from black
                    uint32_t h = uint32_t(leaf++) * 2654435761u;
                    float color[3];
                    for (int c = 0; c < 3; c++)
                    {
                        h ^= h >> 15;
                        h *= 2246822519u;
                        h ^= h >> 13;
                        color[c] = 0.2f + 0.8f * float(h & 0xffff) / 65535.0f;
                    }
                    for (size_t i = 0; i < aCount; i++)
                    {
                        const SilhouetteMeshFace& face = (*occluderSet->getOccluderConnectedFaces(someFaces[i].geometryId))[someFaces[i].face];
                        // a fan of the face
                        for (size_t v = 1; v + 1 < face.getVertexCount(); v++)
                        {
                            for (size_t k : { size_t(0), v, v + 1 })
                            {
                                const MathVector3f& p = face.getVertex(k);
                                mBvhLeaves.vertices.insert(mBvhLeaves.vertices.end(), { p.x, p.y, p.z });
                                mBvhLeaves.colors.insert(mBvhLeaves.colors.end(), color, color + 3);
                            }
                        }
                    }
                });
                mBvhLeavesValid = true;
            }
            return &mBvhLeaves;
        }

        /* The edit mode of the occluder transform: the values the scene was built with are kept, and the results,
        which the occluders moved would no longer match, withdrawn (a query in progress stopped). */
        void beginOccluderEdit()
        {
            mEditingOccluders = true;
            mCommittedOccluders = mDemoConfiguration;
            mOccluderPreview = MathMatrix4f::identity();
            forceDisplay = true;
        }

        /* The end of the edit mode: the transform applied to the vertices of the occluders, the scene rebuilt as a
        change of a slider did before the edit mode, when a value changed. */
        void endOccluderEdit()
        {
            const DemoConfiguration& c = mDemoConfiguration;
            const DemoConfiguration& old = mCommittedOccluders;
            mEditingOccluders = false;
            mOccluderPreview = MathMatrix4f::identity();
            if (c.occluderScaling != old.occluderScaling || c.occluderRotationX != old.occluderRotationX || c.occluderRotationY != old.occluderRotationY
                || c.occluderRotationZ != old.occluderRotationZ || c.occluderHeight != old.occluderHeight)
            {
                initScene();
                forceDisplay = true;
            }
        }

        /* The occluders of a description of the occluder folder, with the Size and Rotations it starts them with. */
        void selectOccluders(const std::string& aStem)
        {
            mDemoConfiguration.occluders = aStem;
            DemoHelper::resetOccluderTransform(mDemoConfiguration);
            initScene();
            forceDisplay = true;
        }

        std::vector<DemoOccludersScene> mOccluderScenes;   // the Geometry combo, in the order of the names
        bool mOccluderScenesListed = false;

        /* The box of what the view draws, for the perspective clipping planes (zprSetSceneBounds): the occluders
        (their box kept until the scene changes), the light and the receiver as drawn, the baked ground (enlarged by the
        bake), and the grid and the axes when shown. */
        void updateSceneBounds(const std::vector<float>& aSource, const std::vector<float>& aReceiver)
        {
#ifdef USE_GLUT
            if (!mSceneBoundsValid)
            {
                mSceneBox = GeometryAABBd();
                if (meshContainer != nullptr)
                    for (const HelperTriangleMesh* mesh : meshContainer->getMeshArray())
                        for (const MathVector3f& p : mesh->getVertices())
                            mSceneBox.grow(convert<MathVector3d>(p));
                mSceneBoundsValid = true;
            }
            GeometryAABBd bounds = mSceneBox;
            auto add = [&bounds](double x, double y, double z)
            {
                bounds.grow(MathVector3d(x, y, z));
            };
            const std::vector<float>* polygons[] = { &aSource, &aReceiver, &v0, &v1 };
            for (const std::vector<float>* polygon : polygons)
                for (size_t i = 0; i + 2 < polygon->size(); i += 3)
                    add((*polygon)[i], (*polygon)[i + 1], (*polygon)[i + 2]);
            if (mDemoConfiguration.isSceneRendering() && mBake != nullptr && !mBake->getGroundPatches().empty())
                for (const MathVector3d& p : mBake->getGroundPolygon(0))
                    add(p.x, p.y, p.z);
            const DemoDisplayOptions& d = mDemoConfiguration.display;
            if (d.grid || d.axes)
            {
                float floor = 0.0f, cell = 1.0f;
                DemoDebugVisualisationGl::getGrid(mSceneBoundsValid && !mSceneBox.isEmpty() ? float(mSceneBox.getMin().z) : std::numeric_limits<float>::max(), aSource, aReceiver, floor, cell);
                const double side = DemoDebugVisualisationGl::cGridHalfCells * double(cell);
                if (d.grid)
                {
                    add(-side, -side, floor);
                    add(side, side, floor);
                }
                if (d.axes)
                {
                    add(0.0, 0.0, 0.0);
                    add(side, side, side);
                }
            }
            zprSetSceneBounds(&bounds.getMin(), &bounds.getMax());
#endif
        }

        bool initScene()
        {
            /* A scene built while the occluder transform is edited (another case, another geometry, the global scale)
            is built with the values of the sliders: the edit ends there, its preview with it. */
            mEditingOccluders = false;
            mOccluderPreview = MathMatrix4f::identity();
            mOccluderLift = 0.0f;
            mSceneBoundsValid = false;
            /* The query in progress reads the occluder set and writes to the debugger of its result, both rebuilt
            here: it is stopped first, and waited for (it ends at the next check of its solver). */
            stopQuery(true);
            // the bake is of the former scene: stopped (what it wrote stays in its file)
            mBaker.stop();
            mBake = nullptr;
            mBakeName.clear();
            srand(0);

            newQueryResult();

            delete meshContainer;
            meshContainer = mDemoConfiguration.isLightingLayout()
                ? DemoHelper::createLightingScene(mDemoConfiguration, &mOccluderLift)
                : DemoHelper::createRegionScene(mDemoConfiguration);
            // the scene rendering mode with its geometry split: every view, the occluders and the bake see the split triangles
            if (meshContainer != nullptr && mDemoConfiguration.isSceneRendering() && mDemoConfiguration.splitsGeometry())
            {
                size_t before = 0, after = 0;
                for (const HelperTriangleMesh* mesh : meshContainer->getMeshArray())
                    before += mesh->getIndiceCount() / 3;
                const bool complete = HelperSyntheticMeshBuilder::splitLongEdges(meshContainer, float(mDemoConfiguration.sceneSplitSize));
                for (const HelperTriangleMesh* mesh : meshContainer->getMeshArray())
                    after += mesh->getIndiceCount() / 3;
                mSplitMessage = "geometry split: " + std::to_string(before) + " -> " + std::to_string(after) + " triangles"
                    + (complete ? "" : " (stopped early: too many triangles, raise the maximum edge)");
                std::cout << mSplitMessage << std::endl;
            }
            else
                mSplitMessage.clear();
            mSplitGeometryScene = mDemoConfiguration.isSceneRendering() && mDemoConfiguration.splitsGeometry();
            mSplitGeometrySize = mDemoConfiguration.sceneSplitSize;
            /* No occluders read (a file naming none, as those of before the scenes became files, or a description
            gone from the folder): the scene goes on with no occluder rather than with no container. */
            const bool loaded = meshContainer != nullptr;
            if (!loaded)
            {
                std::cerr << "no occluders read for '" << mDemoConfiguration.occluders << "': the scene is empty" << std::endl;
                meshContainer = new HelperTriangleMeshContainer();
            }

            mHorizontalExtent = computeHorizontalExtent();
            delete occluderSet;
            occluderSet = DemoHelper::createOccluderSet(meshContainer, size_t(mDemoConfiguration.faceBvhLeafSize));
            mBvhLeavesValid = false;
            // the split tree was of the old scene (a render in progress keeps its own copy)
            mSplitTree = nullptr;

            return loaded;
        }

        /* What a query reads and writes, owned by its worker thread while it runs: the interface edits its own v0,
        v1 and configuration meanwhile, and reads the outputs only once the worker is joined (see publishQuery). */
        struct QueryJob
        {
            std::vector<float> v0;
            std::vector<float> v1;
            VisibilityExactQueryConfiguration config;
            bool shadowDiscontinuities = false;
            bool splitTreeOnly = false;   // the exact shadow query without its arcs: only the split tree, as the scene bake records it
            VisibilityResult result = UNKNOWN;
            /* What the query computes (Phase 1), and its debug data, read live by the interface: the cells, the split
            tree for the soft shadow image (shared, so that a render can go on reading the tree of a query once another
            starts). */
            std::shared_ptr<visilib::VisibilityQueryResult> queryResult;
            // Phase 2, run by the worker once the query is done (see runQuery)
            std::vector<visilib::ShadowDiscontinuityArc> arcs;
            bool computeFormFactor = true;   // with the shadow discontinuities: the exact form factor too
            double formFactor = -1.0;
            double formFactorUndecided = -1.0;
            std::vector<float> receiver;
        };

        /* A new result, with its debugger, for the next query (the last one is dropped with its debug data). */
        void newQueryResult()
        {
            mQueryResult = std::make_shared<visilib::VisibilityQueryResult>();
            mQueryResult->enableDebugger();
            mDebugSnapshotFinal = false;   // the copy drawn is of the former result: taken again at the next frame
            mDebugSnapshotTime = std::chrono::steady_clock::time_point();
        }

        /* The debug data the 3D view draws: a copy of the debugger of the result (HelperVisualDebugger::copyTo),
        taken at most once per second while the query runs, and once when it is over. The solver takes the
        debugger's lock for every line it records: drawing under that lock, a whole frame at a time and up to 60
        times a second, made it wait at each line (40 times slower than the same query in the bake). */
        HelperVisualDebugger* getDrawnDebugger()
        {
            HelperVisualDebugger* live = getDebugger();
            if (live == nullptr)
                return nullptr;
            const bool running = isQueryRunning();
            const std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
            if ((running && now - mDebugSnapshotTime >= std::chrono::seconds(1)) || (!running && !mDebugSnapshotFinal))
            {
                live->copyTo(mDebugSnapshot);
                mDebugSnapshotTime = now;
                mDebugSnapshotFinal = !running;
            }
            return &mDebugSnapshot;
        }

        /* The debugger of the result shown: the debug data of the last query, or of the query in progress. */
        HelperVisualDebugger* getDebugger() const
        {
            return mQueryResult != nullptr ? mQueryResult->getDebugger() : nullptr;
        }

        VisibilityExactQueryConfiguration makeQueryConfiguration() const
        {
            // a monster case: its own configuration, and the few settings of the interface it was read into on top
            if (mDemoConfiguration.replayConfiguration != nullptr)
            {
                VisibilityExactQueryConfiguration config(*mDemoConfiguration.replayConfiguration);
                DemoMonsterCase::applySettings(mDemoConfiguration, config);
                // the receiver of the case is the one its query had, enlarged already when it was: not again
                config.enlargedReceiver = false;
                return config;
            }
            VisibilityExactQueryConfiguration config;
            config.silhouetteOptimization = mDemoConfiguration.silhouetteOptimisation;
            config.normalization = mDemoConfiguration.normalization;
            config.lightType = mDemoConfiguration.getLightType();
            config.precision = mDemoConfiguration.precisionType;
            config.solverType = mDemoConfiguration.getSolverType();
            config.occluderOrdering = mDemoConfiguration.occluderOrdering;
            config.silent = mDemoConfiguration.silent;
            config.orderingRayCount = size_t(std::max(0, mDemoConfiguration.orderingRayCount));
            config.largeOccluders = mDemoConfiguration.largeOccluders;
            config.detectApertureOnly = mDemoConfiguration.isDetectApertureOnly();
            config.tolerance = mDemoConfiguration.tolerance;
            config.edgeChainTolerance = mDemoConfiguration.edgeChainTolerance;
            config.confidenceValue = mDemoConfiguration.confidenceValue;
            config.enlargedReceiver = mDemoConfiguration.isReceiverEnlarged();
            config.minimumNormalizedApertureSize = mDemoConfiguration.getNormalizedMinimumApertureSize();
            // the exact solvers drop the cells smaller than the aperture when it is checked (Monte Carlo always reads it)
            config.exactMinimumAperture = mDemoConfiguration.minimumApertureEnabled && !mDemoConfiguration.monteCarlo;
            // shadow mode: the visible share of the lines from the light to the receiver, measured on the cells
            config.computeVisibilityMeasure = mDemoConfiguration.isShadowDiscontinuity() && !mDemoConfiguration.monteCarlo
                && mDemoConfiguration.shadowArcs && mDemoConfiguration.formFactor;
            config.visibilityMeasureSamples = size_t(std::max(1, mDemoConfiguration.measureSamples));
#if EMBREE 
            config.useEmbree = mDemoConfiguration.embree;
#endif
            config.monsterCaseFolder = mDemoConfiguration.monsterCaseSeconds > 0.0 || mDemoConfiguration.monsterCaseDepth > 0
                ? mDemoConfiguration.getMonsterCaseFolder() : std::string();
            config.monsterCaseSeconds = mDemoConfiguration.monsterCaseSeconds;
            config.monsterCaseDepth = size_t(std::max(0, mDemoConfiguration.monsterCaseDepth));
            return config;
        }

        /* The body of the worker thread: the query (Phase 1), then what is drawn of its result (Phase 2). */
        static void runQuery(QueryJob& job, GeometryOccluderSet* occluderSet)
        {
            // the default precisions are set in the thread that computes (that of MPFR is per thread)
#if ENABLE_MPFR
            MathMpfr::set_default_precision(MathArithmetic<MathMpfr>::bitsCount());
#endif
#if ENABLE_GMP
            MathGmpFloat::set_default_precision(MathArithmetic<MathGmpFloat>::bitsCount());
#endif
            const std::vector<float>& v0 = job.v0;
            visilib::VisibilityQueryResult& queryResult = *job.queryResult;
            VisibilityExactQueryConfiguration config(job.config);
            if (job.shadowDiscontinuities)
            {
                /* Every visible cell holds a part of the discontinuities: the exact solvers without early stop (the
                aperture finder, unless the sequential solver is asked for). The receiver they are traced on was computed
                by startQuery, before the worker started. */
                config.detectApertureOnly = false;
                if (config.solverType != VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER)
                    config.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
                config.postProcessing = VisibilityExactQueryConfiguration::SHADOW_DISCONTINUITIES | VisibilityExactQueryConfiguration::LIGHTING
                    | (job.computeFormFactor ? VisibilityExactQueryConfiguration::FORM_FACTOR : 0);
                if (config.shadowMonitor != nullptr)
                    config.shadowMonitor->clear();
            }
            else if (job.splitTreeOnly)
            {
                // the query the scene bake runs for a receiver (startQuery set it): the split tree, nothing else
            }
            else
            {
                // the from-region query is answered by the aperture finder (or sampled by Monte Carlo)
                if (config.solverType == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER)
                    config.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
                config.shadowMonitor = nullptr;
            }
            // the receiver of the shadow mode (enlarged or not) when startQuery computed it, else the polygon as given
            if (job.receiver.empty())
                job.receiver = job.v1;
            const std::vector<float>& receiver = job.receiver;
            job.result = visilib::computeVisibility(occluderSet, &v0[0], v0.size() / 3, &receiver[0], receiver.size() / 3, config, queryResult);

            job.arcs.clear();
            if (job.shadowDiscontinuities)
            {
                // the arcs of the visible cells (those found so far, when the query was stopped), drawn in the debugger too
                queryResult.computeShadowDiscontinuities(job.arcs);
                queryResult.addToDebugger(job.arcs);
                if (job.computeFormFactor)
                    queryResult.computeFormFactor(job.formFactor, job.formFactorUndecided);
            }
        }

        /* Start the query of the current v0 and v1 in the worker thread. The last answer is withdrawn: what is drawn
        meanwhile is the debug data of the query as it grows. */
        void startQuery()
        {
            mJob = QueryJob();
            mJob.v0 = v0;
            mJob.v1 = v1;
            // the pencil is built around the first polygon: R goes first when it is the single point
            if (mDemoConfiguration.isSourceSwapped())
                std::swap(mJob.v0, mJob.v1);
            mJob.config = makeQueryConfiguration();
            startTrace(mJob.config, "query");
            // Monte Carlo samples the visibility of the light: the shadow arcs are only traced by the exact search
            const bool exactShadow = mDemoConfiguration.isShadowDiscontinuity() && !mDemoConfiguration.monteCarlo;
            mJob.shadowDiscontinuities = exactShadow && mDemoConfiguration.shadowArcs;
            mJob.computeFormFactor = mJob.shadowDiscontinuities && mDemoConfiguration.formFactor;
            /* Without the arcs, the query of the scene bake for this receiver: the lighting only (the split tree), no
            measure, the occluders clipped to the slab between the light and the receiver. It is set before the enlarged
            receiver below, which then reads the clip as the bake does. */
            mJob.splitTreeOnly = exactShadow && !mDemoConfiguration.shadowArcs;
            if (mJob.splitTreeOnly)
                mJob.config = DemoSceneBaker::makeConfiguration(mJob.config);
            // the arcs found so far are read from the monitor while the query runs (see pollShadowArcs)
            mJob.config.shadowMonitor = mJob.shadowDiscontinuities ? &mShadowMonitor : nullptr;
            mLastArcPoll = std::chrono::steady_clock::time_point();
            /* The receiver the shadows are traced on, computed before the query starts: with the enlarged receiver, the
            polygon of the receiver plane holding every shadow, the same one the query computes. It is drawn with the arcs
            read during the query (see pollShadowArcs), which can leave the receiver as given. Monte Carlo, which traces
            no arc, samples the lines towards that same receiver. */
            const bool shadowMode = mDemoConfiguration.isShadowDiscontinuity();
            if (shadowMode)
                visilib::computeShadowReceiver(occluderSet, &mJob.v0[0], mJob.v0.size() / 3, &mJob.v1[0], mJob.v1.size() / 3, mJob.receiver, mJob.config);
            // the exact shadow query records its splits, for the soft shadow image
            newQueryResult();
            mJob.queryResult = mQueryResult;

            result = UNKNOWN;
            mSplitTree = nullptr;
            mFormFactorHistory.clear();
            mProofTime = -1.0f;
            mProofVisible = false;
            mFormFactorExact = !mDemoConfiguration.monteCarlo;
            // the traces and counts of the previous query went with its result: those shown are of this one (see captureQueryCounts)
            mShadowTraces.clear();
            mFormFactor = -1.0;
            mFormFactorUndecided = -1.0;
            mDisplayedReceiver = shadowMode ? mJob.receiver : v1;
            mInterrupted = false;

            mQueryStart = std::chrono::steady_clock::now();
            mRunning = true;
            GeometryOccluderSet* occluders = occluderSet;
            mWorker = std::thread([this, occluders]()
            {
                runQuery(mJob, occluders);
                mRunning = false;
            });
        }

        /* Join a finished worker and show its answer. */
        /* The counts of the last query shown beside its time: the splits of the cells, the occluder triangles the
        silhouettes were taken from, and the occluder edges the cells were split with, each once (the debugger gives
        each edge its id, and counts the times it was touched). */
        void captureQueryCounts()
        {
            std::map<std::string, int>& counts = getDebugger()->getCounters();
            mLastSplitCount = counts.count("Splits") ? counts["Splits"] : 0;
            mLastOccluderCount = counts.count("Occluders") ? counts["Occluders"] : 0;
            mLastEdgeCount = getDebugger()->getRemovedEdgeTouchCounts().size();
            mLastSmallCellCount = (counts.count("Small cells (diameter)") ? counts["Small cells (diameter)"] : 0)
                + (counts.count("Small cells (inradius)") ? counts["Small cells (inradius)"] : 0);
        }

        /* The counts of captureQueryCounts, as shown beside the time of the query. */
        std::string queryCountsText() const
        {
            return std::to_string(mLastSplitCount) + " splits, " + std::to_string(mLastOccluderCount) + " occluder triangles, "
                + std::to_string(mLastEdgeCount) + " edges"
                + (mLastSmallCellCount > 0 ? ", " + std::to_string(mLastSmallCellCount) + " small cells dropped" : std::string());
        }

        void publishQuery()
        {
            if (!mWorker.joinable() || mRunning)
                return;
            mWorker.join();
            mLastQuerySeconds = getQueryElapsed();
            result = mJob.result;
            // the final arcs, drawn by their traces (computed once here)
            mShadowTraces.clear();
            for (const visilib::ShadowDiscontinuityArc& arc : mJob.arcs)
                mShadowTraces.push_back(visilib::ShadowDiscontinuityTrace(arc));
            mDisplayedReceiver = mJob.receiver;
            mInterrupted = mJob.queryResult->getTimeout().isStopRequested();
            // the tree of a complete query replaces that of the last one (an interrupted query has none)
            std::shared_ptr<const visilib::VisibilitySplitTree> tree = mJob.queryResult->getSplitTree();
            mSplitTree = tree != nullptr && tree->isValid() ? tree : nullptr;
            requestRender();
            // the form factor of the cells of the result, once the query is done (the debugger had the running one)
            mFormFactor = mJob.formFactor;
            mFormFactorUndecided = mJob.formFactorUndecided;
            captureQueryCounts();
            if (mJob.shadowDiscontinuities)
                std::cout << "Shadow discontinuities: " << mJob.arcs.size() << " arcs" << std::endl;
            if (mInterrupted)
                std::cout << "Query interrupted" << std::endl;
            if (!mJob.queryResult->getMonsterCasePath().empty())
                setStatus("monster case written: " + mJob.queryResult->getMonsterCasePath());
        }

        /* Ask the query in progress to stop at the next check of its solver; with wait, until it has, and publish
        what it answered (FAILURE when it was cut short). */
        void stopQuery(bool wait)
        {
            if (!mWorker.joinable())
                return;
            mJob.queryResult->getTimeout().requestStop();
            if (wait)
            {
                while (mRunning)
                    std::this_thread::sleep_for(std::chrono::milliseconds(1));
                publishQuery();
            }
        }

        bool isQueryRunning() const
        {
            return mWorker.joinable();
        }

        /* The bake file of the current settings: the case file name, in the bake folder of the test cases. */
        std::string getBakePath() const
        {
            std::string name = mDemoConfiguration.caseFileName();
            const size_t dot = name.rfind(".json");
            if (dot != std::string::npos)
                name = name.substr(0, dot);
            return DemoHelper::testCaseFolder() + "/bake/" + name + ".vbake";
        }

        /* The light of the scene rendering mode, as the bake queries take it: v0, over the ground v1 (no occluder set
        read: the bake may be running). A directional light is the same for every receiver: its rays and its plane
        (each query projects its own receiver onto that plane). */
        bool getSceneLightGeometry(visilib::VisibilityLightGeometry& aLight) const
        {
            auto toPoints = [](const std::vector<float>& someCoordinates)
            {
                std::vector<MathVector3d> points;
                for (size_t i = 0; i + 2 < someCoordinates.size(); i += 3)
                    points.push_back(MathVector3d(someCoordinates[i], someCoordinates[i + 1], someCoordinates[i + 2]));
                return points;
            };
            const std::vector<MathVector3d> source = toPoints(v0), receiver = toPoints(v1);
            if (source.empty() || receiver.size() < 3)
                return false;
            aLight = makeLight(source, receiver);
            return true;
        }

        /* The light of the current settings over aReceiver, as the query takes it: an area light, the point light at the
        center of aSource, or the directional light from that center toward the origin, its polygon aReceiver projected
        along its rays (see visilib::VisibilityLightGeometry). */
        visilib::VisibilityLightGeometry makeLight(const std::vector<MathVector3d>& aSource, const std::vector<MathVector3d>& aReceiver) const
        {
            visilib::VisibilityLightGeometry light;
            switch (mDemoConfiguration.getLightType())
            {
            case VisibilityLightType::DIRECTIONAL:
                return visilib::VisibilityLightGeometry::makeDirectional(visilib::VisibilityLightGeometry::getCenter(aSource), aReceiver);
            case VisibilityLightType::POINT:
                light.reset(VisibilityLightType::POINT, aSource, aReceiver, MathVector3d(0, 0, 0));
                return light;
            default:
                light.reset(VisibilityLightType::AREA, aSource, aReceiver, MathVector3d(0, 0, 0));
                return light;
            }
        }

        /* The ground enlarged to hold every shadow of the occluders, as the baker enlarges an unsplit ground (see
        DemoSceneBaker::bakeSide): computed once per case and kept, since prepareBake runs on every change of the
        settings and the enlargement may take long. Counterclockwise about the ground's normal; the ground as given when
        it cannot be enlarged. */
        std::vector<MathVector3d> getEnlargedGround(const DemoSceneTriangles& someTriangles, const DemoReceiverPatch& aGround,
            const VisibilityExactQueryConfiguration& aConfiguration)
        {
            const std::string key = mDemoConfiguration.caseFileName();
            if (key == mEnlargedGroundKey)
                return mEnlargedGround;
            std::vector<float> given;
            for (const MathVector3d& p : aGround.polygon)
            {
                given.push_back(float(p.x));
                given.push_back(float(p.y));
                given.push_back(float(p.z));
            }
            // the occluders of the bake, as its queries see them
            std::unique_ptr<HelperTriangleMeshContainer> occluders(DemoSceneBaker::createOccluders(someTriangles));
            std::unique_ptr<GeometryOccluderSet> occluderSet(DemoHelper::createOccluderSet(occluders.get(), size_t(mDemoConfiguration.faceBvhLeafSize)));
            std::vector<float> receiver;
            visilib::computeShadowReceiver(occluderSet.get(), &v0[0], v0.size() / 3, &given[0], given.size() / 3, receiver, aConfiguration);
            std::vector<MathVector3d> polygon;
            for (size_t i = 0; i + 2 < receiver.size(); i += 3)
                polygon.push_back(MathVector3d(receiver[i], receiver[i + 1], receiver[i + 2]));
            DemoReceiverPatch enlarged;
            if (polygon.size() < 3 || !DemoReceiverGrouping::makePatch(polygon, enlarged))
                polygon = aGround.polygon;
            else if (enlarged.normal.dot(aGround.normal) < 0.0)
                std::reverse(polygon.begin(), polygon.end());
            mEnlargedGroundKey = key;
            mEnlargedGround = polygon;
            return polygon;
        }
        /* The ground enlarged as prepareBake enlarges it (getEnlargedGround, kept per case), for an image that reads no
        bake; aGiven, the ground of the light, when it cannot be. */
        std::vector<MathVector3d> getImageGround(const std::vector<MathVector3d>& aGiven)
        {
            const DemoConfiguration& c = mDemoConfiguration;
            // the ground of the bake: the receiver polygon, as prepareBake takes it
            std::vector<MathVector3d> given;
            for (size_t i = 0; i + 2 < v1.size(); i += 3)
                given.push_back(MathVector3d(v1[i], v1[i + 1], v1[i + 2]));
            DemoReceiverPatch patch;
            if (meshContainer == nullptr || v0.empty() || !DemoReceiverGrouping::makePatch(given, patch))
                return aGiven;
            if (mEnlargedGroundKey == c.caseFileName())
                return mEnlargedGround;
            DemoSceneTriangles triangles;
            triangles.build(*meshContainer);
            const VisibilityExactQueryConfiguration config = DemoSceneBaker::makeConfiguration(makeQueryConfiguration(), c.extractsShadow(), c.extractsDiscontinuities());
            return getEnlargedGround(triangles, patch, config);
        }

        std::string mSplitMessage;          /* what the geometry split did, shown under its combo */
        bool mSplitGeometryScene = false;   /* the scene was built with its geometry split, at mSplitGeometrySize */
        double mSplitGeometrySize = 0.0;
        std::string mEnlargedGroundKey;
        std::vector<MathVector3d> mEnlargedGround;

        /* The receivers of the current settings (the scene triangles grouped, and the ground) and their bake file, read
        into mBake: created when missing and aCreate. aJob gets what the baker needs. False when
        the bake cannot be run on these settings (the message says why). */
        bool prepareBake(bool aCreate, DemoSceneBaker::Job& aJob)
        {
            const DemoConfiguration& c = mDemoConfiguration;
            mBake = nullptr;
            mBakeName.clear();
            mBakeStale = false;
            if (meshContainer == nullptr || v0.empty() || v1.empty())
                return false;
            DemoSceneTriangles triangles;
            triangles.build(*meshContainer);
            std::vector<DemoReceiverPatch> patches;
            const VisibilityExactQueryConfiguration config = DemoSceneBaker::makeConfiguration(makeQueryConfiguration(), c.extractsShadow(), c.extractsDiscontinuities());
            // the receivers asked for: the scene triangles grouped, the ground, or both; a split scene keeps its
            // patches under the split size
            if (c.hasSceneGeometry())
                DemoReceiverGrouping::create(DemoReceiverGrouping::Type(c.sceneGrouping), c.splitsGeometry() ? c.sceneSplitSize : 0.0)->build(triangles, patches);
            if (c.hasSceneGround())
            {
                std::vector<MathVector3d> ground;
                for (size_t i = 0; i + 2 < v1.size(); i += 3)
                    ground.push_back(MathVector3d(v1[i], v1[i + 1], v1[i + 2]));
                DemoReceiverPatch patch;
                if (DemoReceiverGrouping::makePatch(ground, patch))
                {
                    patch.ground = true;
                    patch.oneSided = true;   // lit from above: the occluders stand on it
                    if (!c.splitsGround())
                        patches.push_back(patch);
                    else
                    {
                        /* The ground cut into tiles, each a receiver of its own: enlarged first when asked (the baker
                        enlarges no tile, see DemoSceneBaker::Job::groundSplit). */
                        const std::vector<MathVector3d> polygon = config.enlargedReceiver ? getEnlargedGround(triangles, patch, config) : patch.polygon;
                        std::vector<std::vector<MathVector3d>> tiles;
                        if (!DemoReceiverGrouping::splitPolygon(polygon, patch.normal, c.sceneSplitSize, tiles))
                        {
                            mBakeMessage = "the ground split would make too many tiles: raise the maximum edge";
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
                    mBakeMessage = "the hemisphere split would make too many queries: raise its maximum edge";
                    return false;
                }
                bake->setPatches(std::move(patches), triangles.size(), tiles);
            }
            else
            {
                bake->setPatches(std::move(patches), triangles.size(), 1);
                aJob.light = v0;
            }
            aJob.config = config;
            aJob.groundSplit = c.hasSceneGround() && c.splitsGround();
            aJob.hash = DemoSceneBaker::computeHash(triangles, *bake, aJob);
            aJob.path = getBakePath();
            aJob.maximumSeconds = c.sceneMaxSeconds;
            aJob.retryFailed = mBakeRetryFailed;
            aJob.frontOnly = c.sceneBackfaceCulling;
            aJob.bvhLeafSize = size_t(c.faceBvhLeafSize);
            aJob.threads = size_t(std::max(0, c.sceneThreads));
            aJob.triangles = std::make_shared<const DemoSceneTriangles>(triangles);

            std::error_code error;
            if (!aCreate && !std::filesystem::exists(aJob.path, error))
            {
                mBakeMessage = "not baked yet";
                mBake = bake;
                mBakeName = c.caseFileName();
                return true;
            }
            const DemoBakeFile::OpenResult opened = DemoBakeFile::open(aJob.path, aJob.hash, *bake, false, mBakeMessage);
            if (opened == DemoBakeFile::STALE || opened == DemoBakeFile::DAMAGED)
            {
                mBakeStale = true;
                return false;
            }
            mBake = bake;
            mBakeName = c.caseFileName();
            return true;
        }

        /* Delete the bake of the current settings, its file included: nothing is baked again until Bake. Refused while a
        bake runs: Stop bake first. */
        void clearBake()
        {
            // a bake in progress is stopped first (its workers append to the file)
            if (mBaker.isRunning())
                return;
            std::error_code error;
            std::filesystem::remove(getBakePath(), error);
            mBake = nullptr;
            mBakeName.clear();
            mBakeStale = false;
            mBakeMessage = error ? "the bake file could not be deleted: " + error.message() : "bake cleared";
            refreshBakeOnDisk();
        }

        /* Whether the current settings have a bake file (scene rendering mode): read once per frame (see refreshBakeOnDisk). */
        void refreshBakeOnDisk()
        {
            std::error_code error;
            mBakeOnDisk = mDemoConfiguration.usesBake() && std::filesystem::exists(getBakePath(), error);
        }

        /* A bake on disk freezes every setting of its name and hash (DemoConfiguration::caseFileName,
        DemoSceneBaker::computeHash): the occluder transform, the light, the aperture and Monte Carlo, the receivers,
        split and extract, the solver and its arithmetic. Clear bake deletes it and frees them. What only shapes a run
        (threads, budget, retry, backface culling), the display, the ray tracing and the mode stay free, and so does the
        geometry, frozen only while a bake runs: another geometry is another bake. */
        bool isBakeLocked() const
        {
            return mDemoConfiguration.usesBake() && mBakeOnDisk;
        }

        /* Bake the receivers of the current settings, resuming from their file. */
        void startBake()
        {
            // during the edit of the occluders, the occluder set is still the one of before
            if (mBaker.isRunning() || mEditingOccluders)
                return;
            DemoSceneBaker::Job job;
            const bool prepared = prepareBake(true, job);
            refreshBakeOnDisk();
            if (!prepared)
                return;
            /* The receivers in the view are baked first, front to back: the frustum of the image (else of the 3D view) as it is now. A
            move of the camera does not reorder a bake that runs: stopped and started again, it takes the new view. */
            DemoCamera camera;
            const bool image = getImageCamera(camera);
            if (!image && mHasCamera)
                camera = mCamera;
            if (image || mHasCamera)
            {
                camera.getFrustum(job.frustum);
                job.depth = camera.getDepthPlane();
                job.hasFrustum = true;
            }
            mLastBakeRender = std::chrono::steady_clock::now();
            mBakeRenderRevision = mBake->getRevision();
            startTrace(job.config, "bake");
            mBaker.start(mBake, job);
        }

        /* With the trace option, the calls to the library made with aConfig go to a new file of the traces folder,
        named from aKind (query: one per Compute, or bake), then the time, so that the files of each kind sort together. makeQueryConfiguration leaves the trace off:
        only a Compute or a bake starts one, not the queries of the display, nor the hash of a bake. */
        void startTrace(VisibilityExactQueryConfiguration& aConfig, const char* aKind) const
        {
            if (!mDemoConfiguration.trace)
                return;
            aConfig.trace = true;
            aConfig.traceFile = DemoHelper::traceFolder() + "/" + aKind + "_" + DemoHelper::getTimestamp(true) + ".jsonl";
            std::cout << "trace: " << aConfig.traceFile << std::endl;
        }

        /* The bake in progress, its counts, and what its file said. */
        void drawBakeStatus()
        {
            const std::string name = mDemoConfiguration.caseFileName();
            if (mBake == nullptr)
            {
                ImGui::TextDisabled("%s", mBakeMessage.empty() ? "bake: not loaded (Bake to start or resume, Compute to render)" : mBakeMessage.c_str());
                if (mBakeStale)
                    ImGui::TextDisabled("Clear bake to bake again");
                return;
            }
            // the ambient occlusion counts its queries, one per tile of each side, the scene rendering its sides
            const bool ambient = mDemoConfiguration.isAmbientOcclusion();
            const char* unit = ambient ? "queries" : "receiver sides";
            const DemoBakedScene::Counts counts = mBake->getCounts(ambient ? DemoBakedScene::cAllLights : 0, mDemoConfiguration.sceneBackfaceCulling);
            if (mBaker.isRunning())
            {
                char text[200];
                const std::vector<DemoSceneBaker::Query> queries = mBaker.getCurrentQueries();
                double longest = 0.0;
                size_t longestPatch = 0;
                for (const DemoSceneBaker::Query& query : queries)
                {
                    if (query.seconds >= longest)
                    {
                        longest = query.seconds;
                        longestPatch = query.patch;
                    }
                }
                if (!queries.empty())
                    snprintf(text, sizeof(text), "%zu / %zu %s (%zu receivers in view first), %zu queries on %zu threads, the longest receiver %zu for %.1f s",
                        counts.getDone(), counts.total, unit, mBaker.getInsideCount(), queries.size(), mBaker.getThreadCount(), longestPatch, longest);
                else
                    snprintf(text, sizeof(text), "%zu / %zu %s (%zu receivers in view first)", counts.getDone(), counts.total, unit, mBaker.getInsideCount());
                ImGui::ProgressBar(counts.total > 0 ? float(counts.getDone()) / float(counts.total) : 0.0f, ImVec2(-FLT_MIN, 0), text);
            }
            ImGui::Text("%zu receivers, %zu / %zu %s baked (%zu done, %zu unlit, %zu timed out, %zu failed), %.1f s of queries",
                mBake->getPatches().size(), counts.getDone(), counts.total, ambient ? "queries" : "sides", counts.trees, counts.unlit, counts.timedOut, counts.failed, counts.seconds);
            if (mBaker.getMonsterCaseCount() > 0)
                ImGui::Text("%zu monster cases written to %s", mBaker.getMonsterCaseCount(), mDemoConfiguration.getMonsterCaseFolder().c_str());
            if (mDemoConfiguration.extractsDiscontinuities())
                ImGui::Text("%zu shadow discontinuities", counts.arcs);
            if (mBakeName != name)
                ImGui::TextDisabled("the settings changed since: the bake shown is of the former ones");
            else if (!mBakeMessage.empty())
                ImGui::TextDisabled("%s", mBakeMessage.c_str());
        }

        /* The settings of the scene rendering mode, and its bake. */
        void drawSceneRenderingSection()
        {
            DemoConfiguration& c = mDemoConfiguration;
            if (!sectionHeader("Scene rendering", DemoConfiguration::SECTION_SCENE_RENDERING, true))
                return;
            const bool bakes = c.usesBake();   // else the lazy or the Monte Carlo ambient occlusion: no query, nothing to bake
            if (!bakes)
                ImGui::TextDisabled("no bake: the image is computed from the scene");
            else if (c.isAmbientOcclusion())
                ImGui::TextDisabled("exact queries from each receiver to the box around it, baked to disk, then ray traced");
            else
                ImGui::TextDisabled("one exact query per receiver, baked to disk, then ray traced (see complete_scene.md)");
            const bool baking = mBaker.isRunning();
            ImGui::BeginDisabled(baking);
            // the choices that make the bake: frozen while it is on disk (see isBakeLocked)
            ImGui::BeginDisabled(isBakeLocked());
            const char* groupings[] = { DemoReceiverGrouping::typeName(DemoReceiverGrouping::PER_TRIANGLE), DemoReceiverGrouping::typeName(DemoReceiverGrouping::PLANAR_PATCHES) };
            if (bakes && ImGui::Combo("Receivers", &c.sceneGrouping, groupings, IM_ARRAYSIZE(groupings)))
                forceDisplay = true;
            /* The receivers baked: the geometry and the ground, the geometry, or the ground only (the geometry then gets
            the flat shading, as in the shadow mode). */
            const char* receivers[] = { "Geometry + ground", "Geometry", "Ground only" };
            if (ImGui::BeginCombo("Receivers baked", receivers[std::max(0, std::min(2, c.sceneReceivers))]))
            {
                for (int i = 0; i < DemoConfiguration::SCENE_RECEIVERS_COUNT; i++)
                {
                    if (ImGui::Selectable(receivers[i], c.sceneReceivers == i) && c.sceneReceivers != i)
                    {
                        c.sceneReceivers = i;
                        forceDisplay = true;
                        // the bake of the new settings, when there is one
                        DemoSceneBaker::Job job;
                        prepareBake(false, job);
                    }
                }
                ImGui::EndCombo();
            }
            /* Split large polygons: the scene triangles (the scene is built again with them split), the ground (cut into
            tiles), and, for the ambient occlusion, the hemisphere (the faces of the box of each receiver), so that no
            query is too large. Each split has a bake of its own. */
            if (bakes)
            {
                const bool geometryBefore = c.splitsGeometry();
                const int splitBefore = c.sceneSplit;
                std::string preview;
                auto addName = [&preview](bool aSplit, const char* aName)
                {
                    if (aSplit)
                        preview += (preview.empty() ? "" : " + ") + std::string(aName);
                };
                addName(c.splitsGeometry(), "Geometry");
                addName(c.splitsGround(), "Ground");
                addName(c.splitsHemisphere(), "Hemisphere");
                if (ImGui::BeginCombo("Split large polygons", preview.empty() ? "None" : preview.c_str()))
                {
                    ImGui::CheckboxFlags("Geometry##split", &c.sceneSplit, DemoConfiguration::SPLIT_GEOMETRY);
                    ImGui::CheckboxFlags("Ground##split", &c.sceneSplit, DemoConfiguration::SPLIT_GROUND);
                    if (c.isAmbientOcclusion())
                        ImGui::CheckboxFlags("Hemisphere##split", &c.sceneSplit, DemoConfiguration::SPLIT_HEMISPHERE);
                    ImGui::EndCombo();
                }
                if (c.sceneSplit != splitBefore)
                {
                    forceDisplay = true;
                    if (c.splitsGeometry() != geometryBefore)
                        initScene();
                    DemoSceneBaker::Job job;
                    prepareBake(false, job);
                }
                if (c.splitsHemisphere())
                {
                    float size = float(c.sceneHemisphereSize);
                    if (ImGui::SliderFloat("Hemisphere maximum edge", &size, 0.005f, 10.0f, "%.3f", ImGuiSliderFlags_Logarithmic))
                        c.sceneHemisphereSize = std::max(1e-4, double(size));
                    if (ImGui::IsItemDeactivatedAfterEdit())
                    {
                        forceDisplay = true;
                        DemoSceneBaker::Job job;
                        prepareBake(false, job);
                    }
                    if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                        ImGui::SetTooltip("The longest edge of the tiles of the five faces around each receiver, in scene units:\n"
                                          "each tile has its own query. The ambient occlusion is the same for any size.");
                }
                if ((c.sceneSplit & (DemoConfiguration::SPLIT_GEOMETRY | DemoConfiguration::SPLIT_GROUND)) != 0)
                {
                    /* The maximum edge, from the longest side of the box of the occluders in the horizontal plane (the
                    end of the slider: no division, the receivers left whole) down to that side over cMaximumDivisions.
                    The edge stays in scene units in the configuration (the case files, the bakes). */
                    static constexpr double cMaximumDivisions = 250.0;
                    const double extent = mHorizontalExtent;
                    if (extent > 0.0)
                    {
                        const float smallest = float(extent / cMaximumDivisions);
                        float size = c.sceneSplitSize > 0.0 ? std::max(smallest, std::min(float(extent), float(c.sceneSplitSize))) : float(extent);
                        const bool none = !(c.sceneSplitSize > 0.0) || size >= float(extent);
                        if (ImGui::SliderFloat("Maximum edge", &size, smallest, float(extent), none ? "none" : "%.4g"))
                            c.sceneSplitSize = size >= float(extent) ? 0.0 : double(size);
                    }
                    else
                        ImGui::TextDisabled("Maximum edge: no occluders");
                    // the scene is split again once the slider is let go, not at every step of the drag
                    if (ImGui::IsItemDeactivatedAfterEdit())
                    {
                        forceDisplay = true;
                        if ((c.sceneSplit & DemoConfiguration::SPLIT_GEOMETRY) != 0)
                            initScene();
                        DemoSceneBaker::Job job;
                        prepareBake(false, job);
                    }
                    if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                        ImGui::SetTooltip("The longest edge of a receiver, in scene units, from the longest side of the occluders in\n"
                                          "the horizontal plane (no division) down to that side over 250. The geometry's edges are\n"
                                          "halved until none is longer, the ground is cut into tiles of this side.");
                    if (!mSplitMessage.empty() && c.splitsGeometry())
                        ImGui::TextDisabled("%s", mSplitMessage.c_str());
                    if (c.splitsGround() && mBake != nullptr && mBake->getGroundPatches().size() > 1)
                        ImGui::TextDisabled("ground split: %zu tiles", mBake->getGroundPatches().size());
                }
            }
            /* What the query of each receiver extracts: the split tree that lights the ray-traced image (the shadow), the
            shadow discontinuities drawn in the 3D view, or both. Each choice has a bake of its own. */
            const char* extracts[] = { "shadow", "discontinuity", "shadow+discontinuity" };
            if (!c.isAmbientOcclusion() && ImGui::Combo("Extract", &c.sceneExtract, extracts, IM_ARRAYSIZE(extracts)))
            {
                forceDisplay = true;
                // the bake of the new settings, when there is one
                DemoSceneBaker::Job job;
                prepareBake(false, job);
            }
            ImGui::EndDisabled();
            /* Backface culling: the FRONT side of each receiver alone is baked and shown. The bake file is the same: once
            the culling is off, a bake resumes it with the BACK sides. */
            if (ImGui::Checkbox("Backface culling", &c.sceneBackfaceCulling))
            {
                forceDisplay = true;
                requestRender();
            }
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                ImGui::SetTooltip("Only the front side of each receiver (the winding of its triangles) is baked and shown,\n"
                                  "in the 3D view and in the ray-traced image. Off, a bake adds the back sides to the same file.");
            if (!bakes)
            {
                ImGui::EndDisabled();
                return;
            }
            if (ImGui::InputDouble(c.isAmbientOcclusion() ? "Max seconds per query" : "Max seconds per receiver", &c.sceneMaxSeconds, 1.0, 10.0, "%.1f"))
                c.sceneMaxSeconds = std::max(0.0, c.sceneMaxSeconds);
            ImGui::SameLine();
            ImGui::TextDisabled("(0: none)");
            ImGui::Checkbox("Retry the receivers timed out or failed", &mBakeRetryFailed);
            const int cores = int(std::max(1u, std::thread::hardware_concurrency()));
            int threads = c.sceneThreads > 0 ? c.sceneThreads : cores;
            if (ImGui::SliderInt("Threads", &threads, 1, cores))
                c.sceneThreads = threads == cores ? 0 : threads;
            ImGui::SameLine();
            ImGui::TextDisabled("(queries at once; LEDA: one)");
            ImGui::EndDisabled();
        }

        /* The soft shadow image: traced in a thread of its own from the split tree of the last complete exact shadow
        query, through the view as it was drawn last, at the size of the right view (see getImageCamera). The renderer
        holds copies of what it reads (the occluder triangles, the tree, the camera), so that the scene and the query
        can change while it runs. False when there is nothing to trace. */
        bool startRender()
        {
            /* Without the shadows the light alone is read, as by Monte Carlo (no tree, no bake, no shadow ray): the
            image needs no query. */
            const bool shadows = mDemoConfiguration.hasImageShadows();
            const bool monteCarlo = !shadows || mDemoConfiguration.getImageMethod() != DemoRayTracer::SPLIT_TREE;   // or lazy: no bake either
            const bool scene = mDemoConfiguration.isSceneRendering();
            visilib::VisibilityLightGeometry light;
            std::shared_ptr<const DemoBakedScene> bake;
            if (scene)
            {
                if (isRendering() || !mHasCamera || meshContainer == nullptr || !getSceneLightGeometry(light))
                    return false;
                if (!monteCarlo && !mDemoConfiguration.extractsShadow())
                {
                    setStatus("no shadow extracted (Extract: discontinuity): choose Monte Carlo, or extract the shadow");
                    return false;
                }
                if (!monteCarlo)
                {
                    // the bake of the current settings: the one in memory, or read from its file
                    if (mBake == nullptr || mBakeName != mDemoConfiguration.caseFileName())
                    {
                        DemoSceneBaker::Job job;
                        prepareBake(false, job);
                    }
                    if (mBake == nullptr)
                        return false;
                    bake = std::make_shared<const DemoBakedScene>(*mBake);
                }
            }
            else if (isRendering() || !mHasCamera || meshContainer == nullptr || (monteCarlo ? !getLightGeometry(light) : mSplitTree == nullptr))
                return false;
            DemoCamera camera;
            if (!getImageCamera(camera))
                return false;
            std::vector<MathVector3d> triangles;
            for (size_t id : meshContainer->getGeometryIds())
            {
                GeometryDiscreteMeshDescription* mesh = meshContainer->createTriangleMeshDescription(id);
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
            mRenderer = std::make_unique<DemoRayTracer>();
            // before the triangles: they are built once
            mRenderer->setEmbree(mDemoConfiguration.display.rayTracing == DemoDisplayOptions::RAY_TRACING_EMBREE);
            mRenderer->setTriangles(std::move(triangles));
            mRenderer->setSupersampling(std::max(1, std::min(8, mDemoConfiguration.display.softShadowSupersampling)));
            mRenderer->setShadows(shadows);
            mRenderer->setBvhLeafSize(size_t(mDemoConfiguration.faceBvhLeafSize));
            mRenderer->setBackfaceCulling(scene && mDemoConfiguration.sceneBackfaceCulling);
            if (scene)
            {
                /* The ground as baked (enlarged when the bake enlarged it), Monte Carlo included when a bake of these
                settings is loaded; else enlarged as the bake would enlarge it (Monte Carlo, Lazy and Soft shadow volume
                need no bake, split ground or not); the ambient occlusion takes it as given. */
                std::vector<MathVector3d> ground;
                if (mDemoConfiguration.hasSceneGround())
                {
                    const bool ambient = mDemoConfiguration.isAmbientOcclusion();
                    const bool loaded = mBake != nullptr && mBakeName == mDemoConfiguration.caseFileName() && !ambient;
                    if (loaded)
                        ground = mBake->getGroundPolygon(0);
                    else if (!ambient && mDemoConfiguration.isReceiverEnlarged())
                        ground = getImageGround(light.getReceiver());
                    if (ground.size() < 3)
                        ground = light.getReceiver();
                }
                mRenderer->setScene(light, ground, bake, mDemoConfiguration.display.softShadowSamples, mDemoConfiguration.hasSceneGeometry());
                if (shadows && mDemoConfiguration.getImageMethod() == DemoRayTracer::LAZY)
                    mRenderer->setLazy();
                else if (shadows && mDemoConfiguration.getImageMethod() == DemoRayTracer::SOFT_SHADOW_VOLUME)
                    mRenderer->setSoftShadowVolume();
                if (mDemoConfiguration.isAmbientOcclusion())
                    mRenderer->setAmbientOcclusion(mDemoConfiguration.getAmbientRadius(), mDemoConfiguration.display.ambientFalloff);
            }
            else if (monteCarlo)
                mRenderer->setLight(light, mDemoConfiguration.display.softShadowSamples);
            else
                mRenderer->setTree(mSplitTree);
            mRenderStop = false;
            mRenderProgress = 0.0f;
            mRenderRunning = true;
            mRenderStart = std::chrono::steady_clock::now();
            const int width = camera.viewport[2];
            DemoRayTracer* renderer = mRenderer.get();
            mRenderThread = std::thread([this, renderer, camera, width]()
            {
                renderer->render(camera, width, mRenderProgress, mRenderStop);
                mRenderRunning = false;
            });
            return true;
        }

        /* The camera of the image: that of the interactive view (its modelview), at the same scale and center,
        framing the right view: the projection of the camera mode rebuilt for the size of the right view, one pixel of
        the image per pixel of the view (zprGetProjection, the one the view is drawn with). */
        bool getImageCamera(DemoCamera& aCamera) const
        {
            int x0, x1, height;
            getImageRect(x0, x1, height);
            const int width = x1 - x0;
            const int viewWidth = mCamera.viewport[2];
            if (!mHasCamera || width < 16 || height < 16 || viewWidth <= 0)
                return false;
            aCamera = mCamera;
            zprGetProjection(width, height, viewWidth, mCamera.viewport[3], mCamera.modelview, aCamera.projection);
            aCamera.viewport[0] = 0;
            aCamera.viewport[1] = 0;
            aCamera.viewport[2] = width;
            aCamera.viewport[3] = height;
            return true;
        }

        /* Stop the render in progress and wait for it (its image is then incomplete). */
        void stopRender()
        {
            if (!mRenderThread.joinable())
                return;
            mRenderStop = true;
            mRenderThread.join();
            mRenderRunning = false;
            mImageDirty = true;
        }

        bool isRendering() const
        {
            return mRenderThread.joinable();
        }

        /* Join a finished render, and compose its image into the texture when it is new or the shading changed (in
        the thread of the GL context). */
        void updateRenderImage()
        {
            if (mRenderThread.joinable() && !mRenderRunning)
            {
                mRenderThread.join();
                mImageDirty = true;
                const DemoRayTracer::Statistics& statistics = mRenderer->getStatistics();
                std::cout << "Soft shadow image: " << mRenderer->getWidth() << "x" << mRenderer->getHeight() << " in " << statistics.seconds
                    << " s, " << statistics.receiverPixels << " receiver pixels, " << statistics.meanVisited << " nodes visited per pixel"
                    << (statistics.embree ? ", Embree x" + std::to_string(statistics.packetWidth) : std::string(", BVH")) << std::endl;
            }
            if (!mImageDirty || mRenderer == nullptr || isRendering() || mRenderer->getWidth() <= 0)
                return;
            mImageDirty = false;
            mRenderer->compose(DemoRayTracer::Shading(mDemoConfiguration.display.softShadowShading), float(mDemoConfiguration.display.lightIntensity), mImageRgba);
#ifdef USE_GLUT
            if (mImageTexture == 0)
                glGenTextures(1, &mImageTexture);
            glBindTexture(GL_TEXTURE_2D, mImageTexture);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
            glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
            glPixelStorei(GL_UNPACK_ROW_LENGTH, 0);
            glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, mRenderer->getWidth(), mRenderer->getHeight(), 0, GL_RGBA, GL_UNSIGNED_BYTE, mImageRgba.data());
            glBindTexture(GL_TEXTURE_2D, 0);
#endif
            mImageWidth = mRenderer->getWidth();
            mImageHeight = mRenderer->getHeight();
        }

        /* The shadows of the image, and their method: the shadow mode has no lazy one. */
        void drawSoftShadowMethod()
        {
            DemoDisplayOptions& d = mDemoConfiguration.display;
            ImGui::TextDisabled("the receiver lit through the split tree of the exact query (lazy visibility, Mora et al. 2012)");
            // off: the surfaces lit by the whole light, without the split tree or shadow rays (no query or bake needed)
            if (ImGui::Checkbox("Shadows", &d.softShadowShadows))
                requestRender();
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Off: every surface gets the whole light in front of it; the split tree and the shadow rays are not used");
            ImGui::BeginDisabled(!d.softShadowShadows);
            // the order of DemoRayTracer::Method
            const char* methods[] = { "Split tree (exact)", "Monte Carlo", "Lazy", "Soft shadow volume" };
            int method = mDemoConfiguration.getImageMethod();
            if (ImGui::Combo("Method", &method, methods, mDemoConfiguration.isSceneRendering() ? 4 : 2))
            {
                d.softShadowMethod = method;
                requestRender();
            }
            if (mDemoConfiguration.isSceneRendering() && ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                ImGui::SetTooltip("Split tree: from the bake of one exact query per receiver.\n"
                                  "Monte Carlo: shadow rays to samples of the light, no bake.\n"
                                  "Lazy: exact, no bake: each point grows the part of the tree it needs (Mora et al. 2012).\n"
                                  "Soft shadow volume: the Monte Carlo image, from the same samples, with one shadow ray per point:\n"
                                  "the silhouette edges over the light tell the other samples (Laine et al. 2005).");
            ImGui::EndDisabled();
        }

        /* The method of the ambient occlusion, its radius and its falloff. */
        void drawAmbientOcclusionMethod()
        {
            DemoDisplayOptions& d = mDemoConfiguration.display;
            const char* methods[] = { "Lazy", "Split tree (exact)", "Monte Carlo" };
            const int values[] = { DemoRayTracer::LAZY, DemoRayTracer::SPLIT_TREE, DemoRayTracer::MONTE_CARLO };
            int method = d.softShadowMethod == DemoRayTracer::LAZY ? 0 : d.softShadowMethod == DemoRayTracer::SPLIT_TREE ? 1 : 2;
            if (ImGui::Combo("Method", &method, methods, IM_ARRAYSIZE(methods)))
            {
                d.softShadowMethod = values[method];
                requestRender();
            }
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Lazy: exact within the radius, no bake: each point grows the part of the tree it needs.\n"
                                  "Split tree: exact queries from each receiver to the box around it, baked to disk; the box holds\n"
                                  "the points within the radius of the receiver, so it reaches a little farther than the two others.\n"
                                  "Monte Carlo: rays over the hemisphere, no bake.");
            const bool splitTree = d.softShadowMethod == DemoRayTracer::SPLIT_TREE;
            // the radius is in the name of the bake: frozen while it is on disk
            ImGui::BeginDisabled(isBakeLocked());
            float radius = float(mDemoConfiguration.ambientRadius);
            if (ImGui::SliderFloat("Radius##ambient", &radius, 0.01f, 2.0f, "%.3f", ImGuiSliderFlags_Logarithmic))
            {
                mDemoConfiguration.ambientRadius = std::max(1e-4, double(radius));
                if (!splitTree)
                    requestRender();
            }
            if (ImGui::IsItemDeactivatedAfterEdit() && splitTree)
                forceDisplay = true;
            ImGui::EndDisabled();
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                ImGui::SetTooltip("The occluders farther than it do not count, in units of the global scaling");
            // the leaves of the split trees are open or blocked, without a distance
            ImGui::BeginDisabled(splitTree);
            bool falloff = d.ambientFalloff && !splitTree;
            if (ImGui::Checkbox("Falloff", &falloff))
            {
                d.ambientFalloff = falloff;
                requestRender();
            }
            ImGui::EndDisabled();
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                ImGui::SetTooltip("An occluder at the distance t weighs 1 - sqrt(t / radius) instead of 1.\nNot through the split trees, which do not know the distance.");
        }

        /* The settings of the soft shadow image, its progress and the split tree it is lit with. */
        void drawSoftShadowSection()
        {
            DemoDisplayOptions& d = mDemoConfiguration.display;
            const bool ambient = mDemoConfiguration.isAmbientOcclusion();
            if (!sectionHeader(ambient ? "Ambient occlusion" : "Soft shadow image", DemoConfiguration::SECTION_SOFT_SHADOW, ambient))
                return;
            if (ambient)
                drawAmbientOcclusionMethod();
            else
                drawSoftShadowMethod();
            // each change traces the image again (see the Ray tracing menu)
            const bool monteCarlo = mDemoConfiguration.hasImageShadows()
                && (mDemoConfiguration.getImageMethod() == DemoRayTracer::MONTE_CARLO || mDemoConfiguration.getImageMethod() == DemoRayTracer::SOFT_SHADOW_VOLUME);
            if (monteCarlo && ImGui::InputInt("Samples per point", &d.softShadowSamples, 16, 64))
            {
                d.softShadowSamples = std::max(1, std::min(4096, d.softShadowSamples));
                requestRender();
            }
            // the view rays per pixel, on a grid: n x n
            const char* supersampling[] = { "1", "4 (2x2)", "9 (3x3)", "16 (4x4)", "25 (5x5)", "36 (6x6)", "49 (7x7)", "64 (8x8)" };
            int side = std::max(1, std::min(8, d.softShadowSupersampling)) - 1;
            if (ImGui::Combo("Rays per pixel", &side, supersampling, IM_ARRAYSIZE(supersampling)))
            {
                d.softShadowSupersampling = side + 1;
                requestRender();
            }
            const char* shadings[] = { "Irradiance", "Visibility ratio" };
            if (!ambient && ImGui::Combo("Shading", &d.softShadowShading, shadings, IM_ARRAYSIZE(shadings)))
                mImageDirty = true;
            // a factor of the receiver's light: composes the image again, without tracing it
            if (ImGui::InputDouble("Light intensity", &d.lightIntensity, 0.1, 1.0, "%.3g"))
            {
                d.lightIntensity = std::max(0.0, std::min(1e6, d.lightIntensity));
                mImageDirty = true;
            }

            const bool scene = mDemoConfiguration.isSceneRendering();
            if (isRendering())
            {
                if (ImGui::Button("Stop"))
                    stopRender();
                ImGui::SameLine();
                char text[64];
                snprintf(text, sizeof(text), "%.0f%%, %.1f s", 100.0f * mRenderProgress.load(),
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - mRenderStart).count());
                ImGui::ProgressBar(mRenderProgress.load(), ImVec2(-FLT_MIN, 0), text);
            }
            if (mSplitTree != nullptr && !scene)
            {
                const visilib::VisibilitySplitTree::Statistics t = mSplitTree->getStatistics();
                ImGui::Text("Split tree: %zu nodes, depth %d", t.nodes, t.depth);
                ImGui::Text("leaves: %zu visible, %zu hidden, %zu undecided", t.visible, t.hidden, t.undecided);
            }
            if (mRenderer != nullptr && !isRendering())
            {
                const DemoRayTracer::Statistics& r = mRenderer->getStatistics();
                if (mRenderer->getMethod() == DemoRayTracer::LAZY)
                {
                    ImGui::Text("Image %dx%d, %d rays per pixel (lazy) in %.2f s, %.1f nodes visited per receiver ray", mRenderer->getWidth(), mRenderer->getHeight(),
                        mRenderer->getSupersampling() * mRenderer->getSupersampling(), r.seconds, r.meanVisited);
                    if (r.lazyTrees > 0)
                        ImGui::Text("%zu trees, of %.1f occluders and %.0f nodes on average", r.lazyTrees, double(r.lazyOccluders) / double(r.lazyTrees), double(r.lazyNodes) / double(r.lazyTrees));
                }
                else if (mRenderer->getMethod() == DemoRayTracer::SOFT_SHADOW_VOLUME && r.volumePoints > 0)
                {
                    const double points = double(r.volumePoints);
                    ImGui::Text("Image %dx%d, %d rays per pixel (soft shadow volume, %d samples) in %.2f s, %.3f shadow rays per point", mRenderer->getWidth(), mRenderer->getHeight(),
                        mRenderer->getSupersampling() * mRenderer->getSupersampling(), mRenderer->getSamples(), r.seconds, double(r.volumeRays) / points);
                    ImGui::Text("%zu groups, of %.1f faces; %.1f edges tested and %.1f projected per point", r.lazyTrees, double(r.lazyOccluders) / double(std::max<size_t>(1, r.lazyTrees)),
                        double(r.volumeTested) / points, double(r.volumeProjected) / points);
                }
                else if (mRenderer->getMethod() == DemoRayTracer::MONTE_CARLO || mRenderer->getMethod() == DemoRayTracer::SOFT_SHADOW_VOLUME)
                    ImGui::Text("Image %dx%d, %d rays per pixel (Monte Carlo, %d samples) in %.2f s, %zu shadow rays (%.1f M/s)", mRenderer->getWidth(), mRenderer->getHeight(),
                        mRenderer->getSupersampling() * mRenderer->getSupersampling(), mRenderer->getSamples(), r.seconds, r.shadowRays,
                        r.seconds > 0.0 ? 1e-6 * double(r.shadowRays) / r.seconds : 0.0);
                else
                    ImGui::Text("Image %dx%d, %d rays per pixel (split tree) in %.2f s, %.1f nodes visited per receiver ray", mRenderer->getWidth(), mRenderer->getHeight(),
                        mRenderer->getSupersampling() * mRenderer->getSupersampling(), r.seconds, r.meanVisited);
                // the ray casts: Embree packets when the demo is built with it, else the BVH of the demo
                if (r.embree)
                    ImGui::TextDisabled("rays cast with Embree, %d at once", r.packetWidth);
                else
                    ImGui::TextDisabled("rays cast with the BVH of the demo");
                if (r.undecidedPixels > 0)
                    ImGui::Text("%zu of %zu receiver pixels with undecided light", r.undecidedPixels, r.receiverPixels);
                if (r.unresolvedPixels > 0)
                    ImGui::Text("%zu pixels of receivers whose query timed out or failed (magenta)", r.unresolvedPixels);
            }
        }

        double getQueryElapsed() const
        {
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - mQueryStart).count();
        }

        /* One step of the animation: the light turns about the vertical axis, at its height and its distance to the
        axis, in the shadow mode; the polygons turn in the region mode. */
        void stepAnimation()
        {
            if (mDemoConfiguration.isLightingLayout())
            {
                mDemoConfiguration.sourceTheta += 0.005f;
                if (mDemoConfiguration.sourceTheta > 2.0f * (float)M_PI)
                    mDemoConfiguration.sourceTheta -= 2.0f * (float)M_PI;
            }
            else
            {
                // both polygons turn about the axis, and tilt slowly up and down
                const float twoPi = 2.0f * (float)M_PI;
                mDemoConfiguration.phi0 = fmodf(mDemoConfiguration.phi0 + 0.005f, twoPi);
                mDemoConfiguration.phi1 = fmodf(mDemoConfiguration.phi1 + 0.005f, twoPi);
                mEtaAnimation += 0.001f;
                mDemoConfiguration.eta0 = mDemoConfiguration.eta1 = 0.5f * sinf(mEtaAnimation);
            }
            forceDisplay = true;
        }

        /* The query polygons of the current settings, in the layout of the mode. */
        void generateQueryPolygons()
        {
            // a monster case: its polygons as its query had them (the region and the shadow modes, see DemoMonsterCase)
            if (mDemoConfiguration.hasExplicitPolygons() && !mDemoConfiguration.isSceneRendering())
            {
                v0 = mDemoConfiguration.polygon0;
                v1 = mDemoConfiguration.polygon1;
                return;
            }
            if (mDemoConfiguration.isLightingLayout())
            {
                // the sphere of the light is centred on the occluders
                float zMin = 0.0f, zMax = 0.0f;
                DemoHelper::getHeightRange(meshContainer, zMin, zMax);
                DemoHelper::generateLightingQuery(mDemoConfiguration, v0, v1, 0.5f * (zMin + zMax));
            }
            else
            {
                DemoHelper::generateRegionQuery(mDemoConfiguration, v0, v1);
            }
        }

        /* Withdraw the answer and the debug data of the last query (no query runs meanwhile). */
        void clearResults()
        {
            newQueryResult();
            result = UNKNOWN;
            mFormFactor = -1.0;
            mFormFactorUndecided = -1.0;
            mSplitTree = nullptr;
            mShadowTraces.clear();
            mTracesBake = nullptr;   // the scene mode reads the arcs of its bake again (see pollBakeTraces)
            mDisplayedReceiver = computeDisplayedReceiver();
            mInterrupted = false;
        }

        /* The receiver as the next query will trace the shadows on it, shown before it runs: with the enlarged receiver,
        the polygon of the receiver plane holding every shadow (the convex hull of the VV events on it, see
        computeShadowReceiver), else the receiver as given. The polygons are those startQuery hands the query. */
        std::vector<float> computeDisplayedReceiver()
        {
            // the scene mode enlarges the ground only, when it is baked
            const DemoConfiguration& c = mDemoConfiguration;
            const bool enlarged = c.isShadowDiscontinuity() || (c.isSceneRendering() && c.hasSceneGround() && !c.isAmbientOcclusion());
            if (!enlarged || occluderSet == nullptr || v0.empty() || v1.empty())
                return v1;
            std::vector<float> source, displayed;
            getShadowPolygons(source, displayed);
            return displayed;
        }

        /* The light and the receiver of the shadow query of the current settings, as startQuery hands them: the
        polygons in the order of the query, the receiver enlarged when asked (computeShadowReceiver). */
        void getShadowPolygons(std::vector<float>& aSource, std::vector<float>& aReceiver)
        {
            aSource = v0;
            std::vector<float> receiver = v1;
            if (mDemoConfiguration.isSourceSwapped())
                std::swap(aSource, receiver);
            visilib::computeShadowReceiver(occluderSet, &aSource[0], aSource.size() / 3, &receiver[0], receiver.size() / 3, aReceiver, makeReceiverConfiguration());
        }

        /* The configuration the receiver is enlarged with: that of the query of the shadow mode, or the bake's (the
        occluders clipped to the slab between the light and the receiver) when the query is the one of the scene bake:
        the scene mode, and the shadow mode without the arcs (see startQuery). */
        VisibilityExactQueryConfiguration makeReceiverConfiguration() const
        {
            const DemoConfiguration& c = mDemoConfiguration;
            const VisibilityExactQueryConfiguration config = makeQueryConfiguration();
            if (c.isSceneRendering() || (c.isShadowDiscontinuity() && !c.monteCarlo && !c.shadowArcs))
                return DemoSceneBaker::makeConfiguration(config);
            return config;
        }

        /* The light of the current settings for the Monte Carlo image, as the query takes it (see makeLight), over the
        receiver the query traces (enlarged when asked). */
        bool getLightGeometry(visilib::VisibilityLightGeometry& aLight)
        {
            if (occluderSet == nullptr || v0.empty() || v1.empty())
                return false;
            std::vector<float> source, receiver;
            getShadowPolygons(source, receiver);
            auto toPoints = [](const std::vector<float>& someCoordinates)
            {
                std::vector<MathVector3d> points;
                for (size_t i = 0; i + 2 < someCoordinates.size(); i += 3)
                    points.push_back(MathVector3d(someCoordinates[i], someCoordinates[i + 1], someCoordinates[i + 2]));
                return points;
            };
            const std::vector<MathVector3d> sourcePoints = toPoints(source), receiverPoints = toPoints(receiver);
            // an area light is a polygon; a point or a directional light, its center (one vertex)
            const bool area = mDemoConfiguration.getLightType() == VisibilityLightType::AREA;
            if (sourcePoints.size() < (area ? 3u : 1u) || receiverPoints.size() < 3)
                return false;
            aLight = makeLight(sourcePoints, receiverPoints);
            return true;
        }

        /* Compute the current settings: at the next frame, once the polygons are up to date. */
        /* Whether the exact queries of the settings cannot run: the solver was not compiled for their arithmetic. The
        ambient occlusion runs none. */
        bool isPrecisionMissing() const
        {
            return !mDemoConfiguration.isAmbientOcclusion() && !VisibilityExactQueryConfiguration::isAvailable(mDemoConfiguration.precisionType);
        }

        void requestCompute()
        {
            mComputeRequested = true;
            setStatus("");
        }

        /* While a shadow query runs, show the discontinuities of the visible cells it has found so far, a few times a
        second: each cell traced its own once (see ShadowDiscontinuityMonitor), a reading only copies them. Off (Display: "update during the computation"), the arcs appear only when the
        query ends or is interrupted (see publishQuery). */
        void pollShadowArcs()
        {
            if (!isQueryRunning() || !mJob.shadowDiscontinuities || !mDemoConfiguration.display.liveShadowArcs)
                return;
            const auto now = std::chrono::steady_clock::now();
            if (now - mLastArcPoll < std::chrono::milliseconds(250))
                return;
            mLastArcPoll = now;
            // the traces the cells computed once: copied, not traced again
            mShadowMonitor.getTraces(mShadowTraces);
            // the arcs are drawn on the receiver they are traced on: the enlarged one, when asked for
            mDisplayedReceiver = mJob.receiver;
        }

        /* The scene mode with the shadow discontinuities: the arcs of every receiver side baked, drawn in the 3D view, read
        again whenever the bake recorded a side (a few times a second at most while it runs). */
        void pollBakeTraces()
        {
            const DemoConfiguration& c = mDemoConfiguration;
            const bool shown = c.isSceneRendering() && c.extractsDiscontinuities() && mBake != nullptr
                && mBakeName == c.caseFileName();
            if (!shown)
            {
                if (mTracesBake != nullptr)
                {
                    mShadowTraces.clear();
                    mTracesBake = nullptr;
                }
                return;
            }
            const size_t revision = mBake->getRevision();
            if (mTracesBake == mBake.get() && revision == mTracesRevision)
                return;
            const auto now = std::chrono::steady_clock::now();
            if (mTracesBake == mBake.get() && now - mLastTracesPoll < std::chrono::milliseconds(250))
                return;
            mLastTracesPoll = now;
            mTracesBake = mBake.get();
            mTracesRevision = revision;
            mShadowTraces.clear();
            mBake->getTraces(0, mShadowTraces);
        }

        /* While a bake runs, the image traced again every cBakeRenderPeriod when the bake recorded sides since: the
        patches fill in as they are baked. Only when the image reads the bake (shadows, not Monte Carlo), and never
        over a render in progress (serveRenderRequest would drop it: a render longer than the period would never end),
        a slow render delaying the next one. */
        void pollBakeRender()
        {
            const DemoConfiguration& c = mDemoConfiguration;
            if (!mBaker.isRunning() || !c.isSceneRendering() || mBake == nullptr || mBakeName != c.caseFileName()
                || !c.hasImageShadows() || c.getImageMethod() != DemoRayTracer::SPLIT_TREE)
            {
                return;
            }
            const size_t revision = mBake->getRevision();
            const auto now = std::chrono::steady_clock::now();
            if (revision == mBakeRenderRevision || now - mLastBakeRender < cBakeRenderPeriod || isRendering() || mRenderRequested)
                return;
            mLastBakeRender = now;
            mBakeRenderRevision = revision;
            requestRender();
        }

        void animate()
        {
#ifdef USE_GLUT
            // the walk camera moves by the keys held, at its speed per second of the frame (the keys let go when the
            // interface takes the keyboard)
            const std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
            const double dt = std::chrono::duration<double>(now - mLastFrame).count();
            mLastFrame = now;
            if (ImGui::GetCurrentContext() != nullptr && ImGui::GetIO().WantCaptureKeyboard)
                zprWalkClearKeys();
            zprWalkStep(dt);
#endif
            publishQuery();
            pollShadowArcs();
            pollBakeTraces();
            pollBakeRender();

            /* The animation moves the light once the query of its last position is answered, and computes the new
            position: each step is computed in full, but the interface is not frozen meanwhile. */
            if (animated && !mDemoConfiguration.isAmbientOcclusion() && !isQueryRunning() && !mComputeRequested && !isBakeLocked() && !isPrecisionMissing())
            {
                stepAnimation();
                mComputeRequested = true;
            }

            /* A change of the settings redraws the query polygons, and withdraws the results, which describe the
            settings of before: nothing is computed until Compute is pressed. A query in progress is stopped first,
            and the change is applied once its worker is done (a later frame). */
            if (forceDisplay)
            {
                if (isQueryRunning())
                {
                    mJob.queryResult->getTimeout().requestStop();
                }
                else
                {
                    generateQueryPolygons();
                    clearResults();
                    mStale = true;
                    forceDisplay = false;
                    requestRender();
                }
            }

            if (mBaker.poll())
            {
                const std::string error = mBaker.getError();
                const DemoBakedScene::Counts counts = mBake != nullptr ? mBake->getCounts(DemoBakedScene::cAllLights, mDemoConfiguration.sceneBackfaceCulling) : DemoBakedScene::Counts();
                std::cout << "Bake: " << counts.getDone() << " of " << counts.total << " receivers" << (error.empty() ? "" : ", ") << error << std::endl;
                if (!error.empty())
                    mBakeMessage = error;
                requestRender();
            }

            // a computation asked during the edit of the occluders (a key, the animation) waits for the edit to end
            if (mComputeRequested && !forceDisplay && !isQueryRunning() && !mEditingOccluders)
            {
                mComputeRequested = false;
                mStale = false;
                // the scene rendering mode has no query: its image is traced again (the bake is a button of its own)
                if (mDemoConfiguration.isSceneRendering())
                    requestRender();
                else
                    startQuery();
            }
            // the view released after a move, then the image traced again when asked and possible
            if (zprTakeViewReleased())
                requestRender();
            serveRenderRequest();
#ifdef USE_GLUT
            glutPostRedisplay();
#endif
        }

        /* Ask for the image to be traced again (see serveRenderRequest). */
        void requestRender()
        {
            mRenderRequested = true;
        }

        /* The image traced again when asked: with the split view and ray tracing on, once no mouse button is held over
        the view or its border and no query runs (the request waits meanwhile). A render in progress is dropped for
        the new one; when nothing can be traced (no split tree yet), the image of before is withdrawn. */
        void serveRenderRequest()
        {
            if (!mRenderRequested || !isSplitView())
                return;
            if (mDemoConfiguration.display.rayTracing == DemoDisplayOptions::RAY_TRACING_OFF)
            {
                mRenderRequested = false;
                return;
            }
            if (zprIsDragging() || mSplitDragging || isQueryRunning())
                return;
            mRenderRequested = false;
            stopRender();
            if (!startRender())
                clearImage();
        }

        /* Withdraw the image (the right view is then empty). */
        void clearImage()
        {
            stopRender();
            mRenderer = nullptr;
            mImageWidth = 0;
            mImageHeight = 0;
            mImageDirty = false;
        }

        /* The Ray tracing menu of the split view: Embree (when the demo is built with it), the BVH of the demo, or
        no image. */
        void drawRayTracingMenu()
        {
            int& mode = mDemoConfiguration.display.rayTracing;
            const char* names[] = { "embree", "default", "off" };
            const std::string preview = std::string("Ray tracing: ") + names[std::max(0, std::min(2, mode))];
            ImGui::SetNextItemWidth(-FLT_MIN);
            if (ImGui::BeginCombo("##raytracing", preview.c_str()))
            {
                for (int i = 0; i < DemoDisplayOptions::RAY_TRACING_COUNT; i++)
                {
#ifndef EMBREE
                    ImGui::BeginDisabled(i == DemoDisplayOptions::RAY_TRACING_EMBREE);
#endif
                    if (ImGui::Selectable(names[i], mode == i) && mode != i)
                    {
                        mode = i;
                        if (mode == DemoDisplayOptions::RAY_TRACING_OFF)
                            clearImage();
                        else
                            requestRender();
                    }
#ifndef EMBREE
                    ImGui::EndDisabled();
#endif
                }
                ImGui::EndCombo();
            }
        }

        /* The split view: the shadow and the scene rendering modes show the interactive view on the left and the
        ray-traced image on the right, a border between them. */
        bool isSplitView() const
        {
            return mDemoConfiguration.isLightingLayout();
        }

        /* The window size, in pixels. */
        void getWindowSize(int& aWidth, int& aHeight) const
        {
            const ImGuiIO& io = ImGui::GetIO();
            aWidth = std::max(1, int(io.DisplaySize.x));
            aHeight = std::max(1, int(io.DisplaySize.y));
        }

        /* The x of the border between the two views (the window width without the split view). */
        int getSplitX() const
        {
            int width, height;
            getWindowSize(width, height);
            return isSplitView() ? int(std::lround(mSplit * width)) : width;
        }

        /* The right view: from x0 to x1, the height of the window. */
        void getImageRect(int& x0, int& x1, int& aHeight) const
        {
            int width;
            getWindowSize(width, aHeight);
            x0 = std::min(width, getSplitX() + cBorderHalfWidth);
            x1 = width;
        }

        /* The mouse on the border of the split view: a press there drags it, a press in the right view does nothing;
        else the event goes to the camera of the interactive view. */
        void mouse(int button, int state, int x, int y)
        {
            ImGui_ImplGLUT_MouseFunc(button, state, x, y);
            const bool imgui = ImGui::GetIO().WantCaptureMouse;
            if (state == GLUT_UP && mSplitDragging)
            {
                mSplitDragging = false;
                requestRender();   // the right view has its new size
            }
            else if (state == GLUT_DOWN && !imgui && isSplitView() && x >= getSplitX() - cBorderHalfWidth)
            {
                // the border, or the image: not the camera
                if (button == GLUT_LEFT_BUTTON && x <= getSplitX() + cBorderHalfWidth)
                    mSplitDragging = true;
                return;
            }
            // a release always reaches the camera: a drag ended over a window would otherwise leave its button held
            if (!imgui || state == GLUT_UP)
                zprMouseView(button, state, x, y);
        }

        void motion(int x, int y)
        {
            if (mSplitDragging)
            {
                ImGui_ImplGLUT_MotionFunc(x, y);
                int width, height;
                getWindowSize(width, height);
                mSplit = std::max(0.15f, std::min(0.85f, float(x) / float(width)));
                glutPostRedisplay();
                return;
            }
            zprMotion(x, y);
        }

        void reshape(int aWidth, int aHeight)
        {
            zprReshape(aWidth, aHeight);
            requestRender();
        }

        /* The right view, drawn after the interactive one: the image at one texel per pixel, at the top left, on a
        dark background. */
        void drawImagePane()
        {
#ifdef USE_GLUT
            if (!isSplitView())
                return;
            int x0, x1, height;
            getImageRect(x0, x1, height);
            const int width = x1 - x0;
            if (width <= 0)
                return;
            glPushAttrib(GL_ALL_ATTRIB_BITS);
            glViewport(x0, 0, width, height);
            glMatrixMode(GL_PROJECTION);
            glPushMatrix();
            glLoadIdentity();
            glOrtho(0, width, 0, height, -1, 1);
            glMatrixMode(GL_MODELVIEW);
            glPushMatrix();
            glLoadIdentity();
            // the scene leaves the polygons drawn as lines (see DemoDebugVisualisationGl)
            glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
            glDisable(GL_LIGHTING);
            glDisable(GL_DEPTH_TEST);
            glDisable(GL_CULL_FACE);
            glDisable(GL_BLEND);
            glDisable(GL_TEXTURE_2D);
            glColor3f(0.12f, 0.12f, 0.12f);
            glBegin(GL_QUADS);
            glVertex2f(0.0f, 0.0f); glVertex2f(float(width), 0.0f); glVertex2f(float(width), float(height)); glVertex2f(0.0f, float(height));
            glEnd();
            if (mImageTexture != 0 && mImageWidth > 0 && mDemoConfiguration.display.rayTracing != DemoDisplayOptions::RAY_TRACING_OFF)
            {
                // the rows of the image top first: its first row at the top of the view
                const float w = float(mImageWidth), h = float(mImageHeight), top = float(height);
                glEnable(GL_TEXTURE_2D);
                glBindTexture(GL_TEXTURE_2D, mImageTexture);
                glTexEnvi(GL_TEXTURE_ENV, GL_TEXTURE_ENV_MODE, GL_REPLACE);
                glColor3f(1.0f, 1.0f, 1.0f);
                glBegin(GL_QUADS);
                glTexCoord2f(0.0f, 0.0f); glVertex2f(0.0f, top);
                glTexCoord2f(1.0f, 0.0f); glVertex2f(w, top);
                glTexCoord2f(1.0f, 1.0f); glVertex2f(w, top - h);
                glTexCoord2f(0.0f, 1.0f); glVertex2f(0.0f, top - h);
                glEnd();
                glBindTexture(GL_TEXTURE_2D, 0);
            }
            glPopMatrix();
            glMatrixMode(GL_PROJECTION);
            glPopMatrix();
            glMatrixMode(GL_MODELVIEW);
            glPopAttrib();
#endif
        }

        /* Over the views (ImGui's background): the border of the split view, and in the right view the progress of the
        render, or why there is no image. */
        void drawViewOverlay()
        {
            if (!isSplitView())
                return;
            ImDrawList* draw = ImGui::GetBackgroundDrawList();
            int width, height;
            getWindowSize(width, height);
            const float x = float(getSplitX());
            const ImVec2 mousePosition = ImGui::GetIO().MousePos;
            const bool hover = mSplitDragging || (!ImGui::GetIO().WantCaptureMouse && std::fabs(mousePosition.x - x) <= cBorderHalfWidth);
            draw->AddRectFilled(ImVec2(x - cBorderHalfWidth, 0.0f), ImVec2(x + cBorderHalfWidth, float(height)),
                hover ? IM_COL32(200, 200, 90, 255) : IM_COL32(90, 90, 90, 255));
            if (hover)
                ImGui::SetMouseCursor(ImGuiMouseCursor_ResizeEW);

            std::string text;
            const bool split = mDemoConfiguration.hasImageShadows() && mDemoConfiguration.getImageMethod() == DemoRayTracer::SPLIT_TREE;
            if (mDemoConfiguration.display.rayTracing == DemoDisplayOptions::RAY_TRACING_OFF)
                text = "Ray tracing is off";
            else if (isRendering())
            {
                char buffer[96];
                snprintf(buffer, sizeof(buffer), "ray tracing %.0f%%, %.1f s", 100.0f * mRenderProgress.load(),
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - mRenderStart).count());
                text = buffer;
            }
            else if (mImageWidth <= 0)
            {
                if (isQueryRunning())
                    text = "the query runs";
                else if (!mDemoConfiguration.isSceneRendering() && split && mSplitTree == nullptr)
                    text = mDemoConfiguration.monteCarlo ? "an exact solver is needed" : "compute a complete query first";
            }
            if (!text.empty())
                draw->AddText(ImVec2(x + cBorderHalfWidth + 10.0f, float(height) - 24.0f), IM_COL32(230, 230, 230, 255), text.c_str());
        }

        void writeConfig(const std::string & filename)
        {
            captureView();
            mDemoConfiguration.writeConfig(filename);
        }

        /* Reads the settings and shows them as they were written: the display, the edit mode, the camera, and the
        zoom of the global scaling. The animation stops, so that the situation stays the one of the file. */
        void readConfig(const std::string & filename)
        {
            mDemoConfiguration.readConfig(filename);
            animated = false;
            applyView();
        }

        /* The view of the interface into the configuration, before it is written: the edit mode and the camera (the
        display options live in the configuration itself). */
        void captureView()
        {
            mDemoConfiguration.editMode = active_source;
#ifdef USE_GLUT
            mDemoConfiguration.hasViewMatrix = true;
            std::copy(_matrix.data(), _matrix.data() + 16, mDemoConfiguration.viewMatrix.begin());
            mDemoConfiguration.cameraMode = zprGetCameraMode();
            mDemoConfiguration.cameraFov = zprGetFov();
            mDemoConfiguration.walkSpeed = zprGetWalkSpeed();
#endif
        }

        /* The view of the configuration into the interface, after it is read. A file without a camera resets it. */
        void applyView()
        {
            active_source = mDemoConfiguration.editMode;
            mSavedCamera.clear();
#ifdef USE_GLUT
            setViewPortScaling(mDemoConfiguration.globalScaling);
            // the camera mode first: the matrix is read as a view of that mode
            zprSetCamera(mDemoConfiguration.cameraMode, mDemoConfiguration.cameraFov);
            zprSetWalkSpeed(mDemoConfiguration.walkSpeed);
            if (mDemoConfiguration.hasViewMatrix)
            {
                zprLoadView(MathMatrix4d(mDemoConfiguration.viewMatrix.data()));
            }
            else
            {
                resetView();
            }
#endif
        }

        void setStatus(const std::string& message)
        {
            mStatusMessage = message;
            std::cout << message << std::endl;
        }

        /* One file per configuration, in the folder chosen (the test case folder or any other), named after what it
        holds. An existing file is never overwritten, which is what lets the folder be curated by hand without the
        demo quietly rewriting part of it. */
        void saveTestCase(const std::string& aFolder)
        {
            std::string message;
            captureView();
            mDemoConfiguration.writeTestCase(aFolder, message);
            setStatus(message + " (" + describePath(aFolder) + ")");
        }

        /* A case file read from its full path, anywhere. Its bake, if any, is still found: bake files live in
        test/test_cases/bake/, keyed on the case name, not on where the case file is (see getBakePath). */
        void openTestCase(const std::string& aPath)
        {
            // a monster case written by the library: its polygons, its occluders and its configuration (see DemoMonsterCase)
            if (DemoMonsterCase::isMonsterCase(aPath))
            {
                std::string error;
                if (!DemoMonsterCase::read(aPath, mDemoConfiguration, error))
                {
                    setStatus("cannot open the monster case " + describePath(aPath) + ": " + error);
                    return;
                }
                animated = false;
                initScene();
                setStatus("loaded the monster case " + describePath(aPath));
                forceDisplay = true;
                return;
            }
            readConfig(aPath);
            initScene();
            setStatus("loaded " + describePath(aPath));
            forceDisplay = true;
        }

        /* A path as the status line shows it: relative to the test case folder when it is under it, else whole. */
        static std::string describePath(const std::string& aPath)
        {
            std::error_code error;
            const std::filesystem::path root = std::filesystem::weakly_canonical(DemoHelper::testCaseFolder(), error);
            const std::filesystem::path path = std::filesystem::weakly_canonical(aPath, error);
            const std::filesystem::path relative = path.lexically_relative(root);
            if (!relative.empty() && *relative.begin() != "..")
                return relative.string();
            return aPath;
        }

        /* The case browsers: Save case asks for the folder (the name is the case's), Open case for the file. */
        void browseSaveCase()
        {
            mCaseBrowserSaves = true;
            mCaseBrowser.open(DemoFileBrowser::SAVE, "Save case in a folder", mDemoConfiguration.caseFileName());
        }
        void browseOpenCase()
        {
            mCaseBrowserSaves = false;
            mCaseBrowser.open(DemoFileBrowser::OPEN, "Open case");
        }

        /* The header of a section with its Reset on the same line: the button puts the fields of the section back to
        their defaults (DemoConfiguration::resetSection). Returns whether the section is open. A section of the scene
        rebuilds the occluders, the others restart the query. */
        bool sectionHeader(const char* label, DemoConfiguration::Section section, bool openByDefault, bool rebuildsScene = false)
        {
            ImGui::PushID(label);
            ImGui::SetNextItemOpen(openByDefault, ImGuiCond_Once);
            const bool open = ImGui::CollapsingHeader(label, ImGuiTreeNodeFlags_AllowOverlap);
            ImGui::SameLine(ImGui::GetContentRegionAvail().x + ImGui::GetCursorPosX() - 50.0f);
            if (ImGui::SmallButton("Reset"))
            {
                mDemoConfiguration.resetSection(section);
                if (rebuildsScene)
                    initScene();
                if (section == DemoConfiguration::SECTION_DISPLAY)
                    applyCameraSettings();
                forceDisplay = true;
            }
            ImGui::PopID();
            return open;
        }

        /* The status of the query, first in the window: in progress, interrupted, or answered. */
        void drawStatus()
        {
            if (isQueryRunning())
            {
                // Monte Carlo knows how many of its lines it has cast; the exact search does not tell
                const double progress = getDebugger()->getProgress();
                if (progress >= 0.0)
                {
                    char text[64];
                    snprintf(text, sizeof(text), "%.0f%%, %.1f s", 100.0 * progress, getQueryElapsed());
                    ImGui::ProgressBar(float(progress), ImVec2(-FLT_MIN, 0), text);
                }
                else
                {
                    ImGui::Text("computing... %.1f s", getQueryElapsed());
                }
            }
            else if (mInterrupted)
            {
                ImGui::Text("interrupted after %.2f s | %s", mLastQuerySeconds, queryCountsText().c_str());
            }
            else if (result != UNKNOWN)
            {
                ImGui::Text("result: %s, in %.2f s | %s", DemoConfiguration::toStr(result).c_str(), mLastQuerySeconds, queryCountsText().c_str());
            }
            else if (mStale)
            {
                ImGui::TextDisabled("settings changed: press Compute");
            }
            else
            {
                ImGui::Text("no result");
            }
            drawFormFactor();
        }

        /* Below the status, the main figure of the query: the share of the lines from the light to the receiver no
        occluder blocks. Monte Carlo gives it from its sampling lines; the exact solvers of the shadow mode from their
        cells (see VisibilityExactQueryConfiguration::computeVisibilityMeasure), updated during the query. */
        void drawFormFactor()
        {
            if (getDebugger() == nullptr)
            {
                return;
            }
            recordProof();
            if (mDemoConfiguration.monteCarlo)
            {
                const size_t freeLines = getDebugger()->getSamplingLines().vertexCount / 2;
                const size_t blocked = getDebugger()->getBlockedSamplingLines().vertexCount / 2;
                if (freeLines + blocked > 0)
                {
                    const double ratio = 100.0 * double(freeLines) / double(freeLines + blocked);
                    recordFormFactor(ratio);
                    ImGui::Text("approximated form-factor (monte-carlo) %.1f%%", ratio);
                }
                return;
            }
            if (mDemoConfiguration.isShadowDiscontinuity() && !mDemoConfiguration.formFactor)
            {
                ImGui::TextDisabled("form-factor not computed");
                return;
            }
            // the running measure while the query runs (debug), that of the cells of the result once it is done
            const bool done = !isQueryRunning() && mFormFactor >= 0.0;
            const double measured = done ? mFormFactor : getDebugger()->getVisibleMeasure();
            if (mDemoConfiguration.isShadowDiscontinuity() && measured >= 0.0)
            {
                recordFormFactor(measured);
                const double undecided = done ? mFormFactorUndecided : getDebugger()->getUndecidedMeasure();
                if (undecided > 0.0005)
                    ImGui::Text("analytical form-factor %.1f%% (undecided %.1f%%)", measured, undecided);
                else
                    ImGui::Text("analytical form-factor %.1f%%", measured);
            }
        }

        /* The form factor against the time of the query, a point per frame while it runs, and the final value. */
        void recordFormFactor(double aValue)
        {
            const bool running = isQueryRunning();
            if (!running && mFormFactorHistory.empty())
            {
                return; // a query of before the history (or none): nothing to plot
            }
            const float time = float(running ? getQueryElapsed() : mLastQuerySeconds);
            if (!mFormFactorHistory.empty())
            {
                const ImVec2& last = mFormFactorHistory.back();
                if (last.y == float(aValue) && (!running || time - last.x < 0.1f))
                {
                    return;
                }
                if (time < last.x)
                {
                    return;
                }
            }
            mFormFactorHistory.push_back(ImVec2(time, float(aValue)));
        }

        /* When the visibility is proven, and how: a line no occluder blocks proves the polygons visible as soon as the
        query finds it (a free sampling line, a visible cell); hidden is proven by the answer of the query only. */
        void recordProof()
        {
            if (mProofTime >= 0.0f)
            {
                return;
            }
            const bool running = isQueryRunning();
            if (running && (getDebugger()->isVisibilityProven() || getDebugger()->getSamplingLines().vertexCount > 0))
            {
                mProofTime = float(getQueryElapsed());
                mProofVisible = true;
            }
            else if (!running && !mInterrupted && (result == VISIBLE || result == HIDDEN))
            {
                mProofTime = float(mLastQuerySeconds);
                mProofVisible = result == VISIBLE;
            }
        }

        /* The margin of error of each value of the form factor: the standard deviation of the values in the moving window
        of the cFormFactorWindow points that end with it (0 for the first one). */
        std::vector<float> getFormFactorMargins() const
        {
            const size_t cFormFactorWindow = 10;
            std::vector<float> margins(mFormFactorHistory.size(), 0.0f);
            for (size_t i = 0; i < mFormFactorHistory.size(); i++)
            {
                const size_t first = i + 1 > cFormFactorWindow ? i + 1 - cFormFactorWindow : 0;
                const double count = double(i + 1 - first);
                double sum = 0.0, squares = 0.0;
                for (size_t k = first; k <= i; k++)
                {
                    sum += mFormFactorHistory[k].y;
                    squares += double(mFormFactorHistory[k].y) * mFormFactorHistory[k].y;
                }
                const double mean = sum / count;
                margins[i] = float(std::sqrt(std::max(0.0, squares / count - mean * mean)));
            }
            // the analytical value, once its query has ended, is exact: no margin
            if (mFormFactorExact && !isQueryRunning() && !mInterrupted && !margins.empty())
            {
                margins.back() = 0.0f;
            }
            return margins;
        }

        /* The cartesian plot of the form factor against the time of the query, from 0 to 100%: how it converges. The
        moment the visibility is proven is a vertical line, green for visible, red for hidden. */
        void drawConvergence()
        {
            const ImVec2 origin = ImGui::GetCursorScreenPos();
            const ImVec2 size = ImGui::GetContentRegionAvail();
            if (size.x < 20.0f || size.y < 20.0f)
            {
                return;
            }
            ImGui::InvisibleButton("##formFactorConvergence", size);
            ImDrawList* draw = ImGui::GetWindowDrawList();
            const ImVec2 corner(origin.x + size.x, origin.y + size.y);
            draw->AddRectFilled(origin, corner, IM_COL32(30, 30, 30, 255));

            // the frame of the values: room on the left for the percentages, written right aligned against the axis
            const float textHeight = ImGui::GetTextLineHeight();
            const float left = origin.x + ImGui::CalcTextSize("100.0%").x + 8.0f;
            const float top = origin.y + 0.5f * textHeight;
            const float bottom = corner.y - 0.5f * textHeight;
            const float right = corner.x - 4.0f;
            const ImU32 axisColor = IM_COL32(150, 150, 150, 255);
            draw->AddLine(ImVec2(left, bottom), ImVec2(right, bottom), axisColor);
            draw->AddLine(ImVec2(left, top), ImVec2(left, bottom), axisColor);
            draw->AddLine(ImVec2(left, top), ImVec2(right, top), IM_COL32(70, 70, 70, 255));
            auto yLabel = [&](float aY, const char* aText, ImU32 aColor)
            {
                draw->AddLine(ImVec2(left - 4.0f, aY), ImVec2(left, aY), aColor);
                draw->AddText(ImVec2(left - 6.0f - ImGui::CalcTextSize(aText).x, aY - 0.5f * textHeight), aColor, aText);
            };

            /* The current value, the converged one once the query has ended: a dashed line across, and its tick on the
            axis with its margin of error.*/
            const std::vector<float> margins = getFormFactorMargins();
            const bool converged = !mFormFactorHistory.empty();
            const float convergedValue = converged ? std::max(0.0f, std::min(100.0f, mFormFactorHistory.back().y)) : 0.0f;
            const float convergedY = bottom - (bottom - top) * convergedValue / 100.0f;
            // the fixed labels give way to the converged one when they would overlap
            if (!converged || convergedY - top > textHeight)
                yLabel(top, "100%", axisColor);
            if (!converged || bottom - convergedY > textHeight)
                yLabel(bottom, "0%", axisColor);

            float tMax = mFormFactorHistory.empty() ? 0.0f : mFormFactorHistory.back().x;
            if (isQueryRunning())
                tMax = std::max(tMax, float(getQueryElapsed()));
            if (mProofTime >= 0.0f)
                tMax = std::max(tMax, mProofTime);
            if (!(tMax > 0.0f))
                tMax = 1.0f;
            auto toScreen = [&](float aTime, float aValue)
            {
                return ImVec2(left + (right - left) * aTime / tMax, bottom - (bottom - top) * std::max(0.0f, std::min(100.0f, aValue)) / 100.0f);
            };

            if (converged)
            {
                const ImU32 dashColor = IM_COL32(230, 200, 80, 255);
                const float dash = 5.0f, gap = 4.0f;
                for (float x = left; x < right; x += dash + gap)
                    draw->AddLine(ImVec2(x, convergedY), ImVec2(std::min(right, x + dash), convergedY), dashColor);
                char text[32];
                snprintf(text, sizeof(text), "%.1f%%", mFormFactorHistory.back().y);
                yLabel(convergedY, text, dashColor);
                // the margin beside the axis, over the dashed line (under it near the top)
                snprintf(text, sizeof(text), "+- %.2f%%", margins.back());
                const float textY = convergedY - top > textHeight ? convergedY - textHeight : convergedY + 1.0f;
                draw->AddText(ImVec2(left + 4.0f, textY), dashColor, text);
            }
            if (mProofTime >= 0.0f)
            {
                // the line at the moment of the proof, with the running time of the query then
                const ImU32 proofColor = mProofVisible ? IM_COL32(60, 200, 60, 255) : IM_COL32(230, 60, 60, 255);
                const float x = toScreen(mProofTime, 0.0f).x;
                draw->AddLine(ImVec2(x, top), ImVec2(x, bottom), proofColor, 2.0f);
                char text[64];
                snprintf(text, sizeof(text), "Proven %s in %.2f s", mProofVisible ? "visible" : "hidden", mProofTime);
                const float width = ImGui::CalcTextSize(text).x;
                const float textX = x + 4.0f + width <= right ? x + 4.0f : x - 4.0f - width;
                draw->AddText(ImVec2(textX, top), proofColor, text);
            }
            /* The margin of error: the standard deviation of the values in a moving window of the last points, drawn
            as a band around the curve. It shrinks as the value settles. */
            if (mFormFactorHistory.size() >= 2)
            {
                const ImU32 bandColor = IM_COL32(100, 200, 255, 60);
                for (size_t i = 1; i < mFormFactorHistory.size(); i++)
                {
                    const ImVec2& a = mFormFactorHistory[i - 1];
                    const ImVec2& b = mFormFactorHistory[i];
                    draw->AddQuadFilled(toScreen(a.x, a.y + margins[i - 1]), toScreen(b.x, b.y + margins[i]),
                        toScreen(b.x, b.y - margins[i]), toScreen(a.x, a.y - margins[i - 1]), bandColor);
                }
            }
            if (mFormFactorHistory.size() >= 2)
            {
                std::vector<ImVec2> points;
                points.reserve(mFormFactorHistory.size());
                for (const ImVec2& p : mFormFactorHistory)
                    points.push_back(toScreen(p.x, p.y));
                draw->AddPolyline(points.data(), int(points.size()), IM_COL32(100, 200, 255, 255), 0, 1.5f);
            }
            if (ImGui::IsItemHovered())
            {
                if (mFormFactorHistory.empty())
                    ImGui::SetTooltip("form factor against time: no value yet");
                else if (mProofTime >= 0.0f)
                    ImGui::SetTooltip("form factor against time: %.2f%% +- %.2f%% at %.2f s\nproven %s in %.2f s", mFormFactorHistory.back().y, margins.back(),
                        mFormFactorHistory.back().x, mProofVisible ? "visible" : "hidden", mProofTime);
                else
                    ImGui::SetTooltip("form factor against time: %.2f%% +- %.2f%% at %.2f s", mFormFactorHistory.back().y, margins.back(), mFormFactorHistory.back().x);
            }
        }

        /* Why the button drawn last is disabled, when it is for its arithmetic. */
        void showPrecisionMissing()
        {
            if (isPrecisionMissing() && ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                ImGui::SetTooltip("This build has no solver in %s: choose another Precision, or add it to VISILIB_ARITHMETICS (CMake).",
                    VisibilityExactQueryConfiguration::getPrecisionName(mDemoConfiguration.precisionType));
        }

        /* The top pane of the window, always visible: the Compute button and the status. A splitter below it sets
        its height; the settings scroll in the pane beneath. */
        void drawComputePane()
        {
            ImGui::BeginChild("compute", ImVec2(0, mComputePaneHeight), ImGuiChildFlags_Borders);
            /* Two panes side by side: the controls and the status on the left, the convergence of the form factor on
            the right, with a vertical splitter between them. */
            const float available = ImGui::GetContentRegionAvail().x;
            mComputeLeftWidth = std::max(120.0f, std::min(available - 60.0f, mComputeLeftWidth));
            ImGui::BeginChild("computeLeft", ImVec2(mComputeLeftWidth, 0));
            /* The main button: Bake (or Stop bake) in the scene rendering mode, else Compute (or Interrupt while a query
            runs). With the split view, the Ray tracing menu beside it: the image is traced again on its own. */
            const bool split = isSplitView();
            // a bake in progress keeps its Stop button, whatever the method chosen meanwhile
            const bool scene = mDemoConfiguration.usesBake() || (mDemoConfiguration.isSceneRendering() && mBaker.isRunning());
            refreshBakeOnDisk();
            // the row: the main button, Clear bake in the scene mode, the Ray tracing menu with the split view
            const int columns = 1 + (scene ? 1 : 0) + (split ? 1 : 0);
            const float spacing = ImGui::GetStyle().ItemSpacing.x;
            const float column = (ImGui::GetContentRegionAvail().x - float(columns - 1) * spacing) / float(columns);
            const ImVec2 buttonSize(columns > 1 ? column : -FLT_MIN, 0);
            if (scene)
            {
                if (mBaker.isRunning())
                {
                    if (ImGui::Button("Stop bake##bake", buttonSize))
                        mBaker.requestStop();
                }
                else
                {
                    // the occluder set is still the one of before the edit: the edit is applied first
                    ImGui::BeginDisabled(mEditingOccluders || isPrecisionMissing());
                    if (ImGui::Button("Bake##bake", buttonSize))
                        startBake();
                    ImGui::EndDisabled();
                    showPrecisionMissing();
                }
                ImGui::SameLine();
                ImGui::BeginDisabled(!mBakeOnDisk || mBaker.isRunning());
                if (ImGui::Button("Clear bake##bake", ImVec2(split ? column : -FLT_MIN, 0)))
                    clearBake();
                ImGui::EndDisabled();
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                    ImGui::SetTooltip(mBaker.isRunning() ? "Stop the bake first: a bake in progress cannot be deleted."
                        : "Deletes the bake file of these settings: the settings it froze become editable.");
            }
            else if (isQueryRunning())
            {
                if (ImGui::Button("Interrupt##compute", buttonSize))
                {
                    // the animation stops too, or it would start the next query at once
                    animated = false;
                    stopQuery(false);
                }
            }
            else
            {
                // the occluder set is still the one of before the edit: the edit is applied first
                ImGui::BeginDisabled(mEditingOccluders || isPrecisionMissing());
                if (ImGui::Button(mDemoConfiguration.isAmbientOcclusion() ? "Render##compute" : "Compute##compute", buttonSize))
                    requestCompute();
                ImGui::EndDisabled();
                if (mEditingOccluders && ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                    ImGui::SetTooltip("Uncheck Edit in Occluders first: the transform is applied to the scene.");
                else
                    showPrecisionMissing();
            }
            if (split)
            {
                ImGui::SameLine();
                drawRayTracingMenu();
            }
            drawModeChoice();
            if (isBakeLocked() && !mBaker.isRunning())
                ImGui::TextDisabled("settings frozen by the bake on disk: Clear bake to change them");
            if (scene)
                drawBakeStatus();
            else if (!mDemoConfiguration.isSceneRendering())
                drawStatus();
            if (!mStatusMessage.empty())
                ImGui::TextWrapped("%s", mStatusMessage.c_str());
            ImGui::EndChild();

            ImGui::SameLine(0.0f, 0.0f);
            ImGui::InvisibleButton("verticalSplitter", ImVec2(6.0f, ImGui::GetContentRegionAvail().y));
            if (ImGui::IsItemHovered() || ImGui::IsItemActive())
                ImGui::SetMouseCursor(ImGuiMouseCursor_ResizeEW);
            if (ImGui::IsItemActive())
                mComputeLeftWidth += ImGui::GetIO().MouseDelta.x;
            {
                const ImVec2 a = ImGui::GetItemRectMin(), b = ImGui::GetItemRectMax();
                const float x = (a.x + b.x) * 0.5f;
                ImGui::GetWindowDrawList()->AddLine(ImVec2(x, a.y), ImVec2(x, b.y), ImGui::GetColorU32(ImGui::IsItemActive() ? ImGuiCol_SeparatorActive : ImGuiCol_Separator), 2.0f);
            }
            ImGui::SameLine(0.0f, 0.0f);
            ImGui::BeginChild("computeRight", ImVec2(0, 0));
            drawConvergence();
            ImGui::EndChild();
            ImGui::EndChild();

            // the splitter: drag it to give the top pane more or less room
            ImGui::InvisibleButton("splitter", ImVec2(-FLT_MIN, 6.0f));
            if (ImGui::IsItemHovered() || ImGui::IsItemActive())
                ImGui::SetMouseCursor(ImGuiMouseCursor_ResizeNS);
            if (ImGui::IsItemActive())
                mComputePaneHeight = std::max(40.0f, std::min(400.0f, mComputePaneHeight + ImGui::GetIO().MouseDelta.y));
            const ImVec2 a = ImGui::GetItemRectMin(), b = ImGui::GetItemRectMax();
            const float y = (a.y + b.y) * 0.5f;
            ImGui::GetWindowDrawList()->AddLine(ImVec2(a.x, y), ImVec2(b.x, y), ImGui::GetColorU32(ImGui::IsItemActive() ? ImGuiCol_SeparatorActive : ImGuiCol_Separator), 2.0f);
        }

        /* The choice of the mode, in the top pane below Compute. */
        void drawModeChoice()
        {
            DemoConfiguration& c = mDemoConfiguration;
            int mode = int(c.mode);
            bool modeChanged = false;
            const char* names[] = { "From-region visibility", "Shadow discontinuity", "Scene rendering", "Ambient occlusion" };
            static_assert(IM_ARRAYSIZE(names) == DemoConfiguration::MODE_COUNT, "one name per mode");
            const ImGuiStyle& style = ImGui::GetStyle();
            const float right = ImGui::GetCursorScreenPos().x + ImGui::GetContentRegionAvail().x;
            for (int i = 0; i < DemoConfiguration::MODE_COUNT; i++)
            {
                // on the line of the previous one, unless the pane is too narrow for it
                const float width = ImGui::GetFrameHeight() + style.ItemInnerSpacing.x + ImGui::CalcTextSize(names[i]).x;
                if (i > 0 && ImGui::GetItemRectMax().x + style.ItemSpacing.x + width <= right)
                    ImGui::SameLine();
                modeChanged |= ImGui::RadioButton(names[i], &mode, i);
            }
            if (modeChanged && mode != int(c.mode))
            {
                c.setMode(DemoConfiguration::Mode(mode));
                active_source = 0;
                resetView();
                initScene();
                forceDisplay = true;
            }
        }

        /* The minimum aperture, and Monte Carlo with its confidence. */
        void drawMode()
        {
            DemoConfiguration& c = mDemoConfiguration;
            // in the name of the bake: frozen while it is on disk
            ImGui::BeginDisabled(isBakeLocked());
            // Monte Carlo cannot run without an aperture: the checkbox is ticked and locked meanwhile
            ImGui::BeginDisabled(c.monteCarlo);
            bool apertureEnabled = c.minimumApertureEnabled || c.monteCarlo;
            if (ImGui::Checkbox("##aperture", &apertureEnabled))
            {
                c.minimumApertureEnabled = apertureEnabled;
                forceDisplay = true;
            }
            ImGui::EndDisabled();
            ImGui::SameLine();
            ImGui::BeginDisabled(!(c.minimumApertureEnabled || c.monteCarlo));
            float aperture = float(c.minimumApertureSize);
            if (ImGui::SliderFloat("Minimum aperture size", &aperture, 0.00001f, 0.1f, "%.5f", ImGuiSliderFlags_Logarithmic))
            {
                c.minimumApertureSize = aperture;
                forceDisplay = true;
            }
            ImGui::EndDisabled();

            if (ImGui::Checkbox("Monte Carlo", &c.monteCarlo))
            {
                if (c.monteCarlo && !(c.minimumApertureSize > 0.0))
                    c.minimumApertureSize = 0.01;
                // the lines Monte Carlo casts are its sampling lines: shown while it is on, then back to the mode's default
                c.display.samplingLines = c.monteCarlo || DemoConfiguration::defaultsFor(c.mode).display.samplingLines;
                forceDisplay = true;
            }
            if (c.monteCarlo)
            {
                ImGui::Indent();
                float confidence = float(c.confidenceValue);
                if (ImGui::SliderFloat("Confidence", &confidence, 0.5f, 0.999f, "%.3f"))
                {
                    c.confidenceValue = confidence;
                    forceDisplay = true;
                }
                // the count follows from the confidence and the minimum aperture size, normalised as the query does
                ImGui::TextDisabled("%zu rays will be cast", c.getMonteCarloRayCount());
                ImGui::Unindent();
            }
            ImGui::EndDisabled();
        }

        /* The geometry and the occluder transform, the same in both modes. A change rebuilds the occluders. */
        void drawSceneSection()
        {
            DemoConfiguration& c = mDemoConfiguration;
            if (!sectionHeader("Scene", DemoConfiguration::SECTION_SCENE, true, true))
                return;
            /* The geometry is part of the name of the bake: another one is another bake, which leaves the one on disk as
            it is. Frozen only while a bake runs; the transform below stays frozen by the bake on disk (the headers
            still fold). */
            const bool locked = isBakeLocked();
            ImGui::BeginDisabled(mBaker.isRunning());

            /* The descriptions of the occluder folder, listed once and again on demand: a scene written to the
            folder while the demo runs shows up on Rescan. */
            if (!mOccluderScenesListed)
            {
                mOccluderScenes = DemoOccludersScene::list(DemoOccludersScene::folder());
                mOccluderScenesListed = true;
            }
            std::vector<const char*> names;
            int current = -1;
            for (size_t i = 0; i < mOccluderScenes.size(); ++i)
            {
                names.push_back(mOccluderScenes[i].name.c_str());
                if (mOccluderScenes[i].stem == c.occluders)
                    current = int(i);
            }
            const char* preview = current >= 0 ? names[current] : (c.occluders.empty() ? "(none)" : c.occluders.c_str());
            if (ImGui::BeginCombo("Geometry", preview))
            {
                for (int i = 0; i < int(names.size()); ++i)
                {
                    if (ImGui::Selectable(names[i], i == current) && i != current)
                        selectOccluders(mOccluderScenes[i].stem);
                    if (i == current)
                        ImGui::SetItemDefaultFocus();
                }
                ImGui::EndCombo();
            }
            ImGui::SameLine();
            if (ImGui::SmallButton("Rescan"))
            {
                mOccluderScenesListed = false;
                mSceneCamerasListed = false;
            }
            ImGui::EndDisabled();

            ImGui::Indent();
            if (sectionHeader("Occluders", DemoConfiguration::SECTION_OCCLUDERS, true, true))
            {
                /* The sliders move the occluders only in the edit mode: there they are drawn through a matrix
                (DemoHelper::computeOccluderPreview), at once, and the transform is applied to their vertices (the
                scene rebuilt) when the edit mode is left. */
                ImGui::BeginDisabled(locked);
                bool editing = mEditingOccluders;
                if (ImGui::Checkbox("Edit##occluders", &editing))
                {
                    if (editing)
                        beginOccluderEdit();
                    else
                        endOccluderEdit();
                }
                if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                    ImGui::SetTooltip("Check to move the occluders with the sliders (drawn at once, nothing computed);\nuncheck to apply the transform to the scene.");
                ImGui::BeginDisabled(!mEditingOccluders);
                bool changed = false;
                changed |= ImGui::SliderFloat("Size##occluders", &c.occluderScaling, 0.1f, 3.0f);
                // the rotations go by steps of 45 degrees (pi/4), from -180 to 180
                auto rotationSlider = [](const char* label, float& angle)
                {
                    const float step = (float)M_PI_4;
                    int steps = (int)std::lround(angle / step);
                    if (!ImGui::SliderInt(label, &steps, -4, 4, "%d x 45 deg"))
                        return false;
                    angle = steps * step;
                    return true;
                };
                changed |= rotationSlider("Rotation X##occluders", c.occluderRotationX);
                changed |= rotationSlider("Rotation Y##occluders", c.occluderRotationY);
                changed |= rotationSlider("Rotation Z##occluders", c.occluderRotationZ);
                // the shadow mode sets the occluders on the ground: they can be raised, not lowered under it
                if (c.isLightingLayout())
                    changed |= ImGui::SliderFloat("Height##occluders", &c.occluderHeight, 0.0f, 3.0f);
                if (changed)
                {
                    mOccluderPreview = DemoHelper::computeOccluderPreview(mCommittedOccluders, c, mOccluderLift, meshContainer);
                }
                ImGui::EndDisabled();
                ImGui::EndDisabled();
            }
            ImGui::Unindent();
        }

        /* The region mode: the size and vertex count of the two query polygons of the x layout, and their
        orientation. */
        void drawQueryPolygons()
        {
            DemoConfiguration& c = mDemoConfiguration;
            if (!sectionHeader("Query: polygons", DemoConfiguration::SECTION_QUERY_POLYGONS, true))
                return;

            ImGui::RadioButton("S", &active_source, 0); ImGui::SameLine();
            ImGui::RadioButton("R", &active_source, 1); ImGui::SameLine();
            ImGui::RadioButton("S & R", &active_source, 2);

            int vertexCount = int(active_source == 1 ? c.vertexCount1 : c.vertexCount0);
            float scaling = active_source == 1 ? c.scaling1 : c.scaling0;
            const bool countChanged = ImGui::SliderInt("Vertices##polygons", &vertexCount, 1, 12);
            const bool sizeChanged = ImGui::SliderFloat("Size##polygons", &scaling, 0.01f, 1.0f);
            if (countChanged)
            {
                if (active_source != 1) c.vertexCount0 = size_t(vertexCount);
                if (active_source != 0) c.vertexCount1 = size_t(vertexCount);
            }
            if (sizeChanged)
            {
                if (active_source != 1) c.scaling0 = scaling;
                if (active_source != 0) c.scaling1 = scaling;
            }
            forceDisplay |= countChanged || sizeChanged;

            // the azimuth about z and the elevation above the xy plane, of S, R or both
            const float twoPi = 2.0f * (float)M_PI;
            float phi = active_source == 1 ? c.phi1 : c.phi0;
            float eta = active_source == 1 ? c.eta1 : c.eta0;
            const bool phiChanged = ImGui::SliderFloat("Phi##polygons", &phi, 0.0f, twoPi);
            const bool etaChanged = ImGui::SliderFloat("Eta##polygons", &eta, -(float)M_PI_2, (float)M_PI_2);
            if (phiChanged)
            {
                if (active_source != 1) c.phi0 = phi;
                if (active_source != 0) c.phi1 = phi;
            }
            if (etaChanged)
            {
                if (active_source != 1) c.eta0 = eta;
                if (active_source != 0) c.eta1 = eta;
            }
            forceDisplay |= phiChanged || etaChanged;
        }

        /* The shadow mode: the light on its sphere, and the horizontal receiver. */
        void drawQueryLight()
        {
            DemoConfiguration& c = mDemoConfiguration;
            const bool lit = !c.isAmbientOcclusion();   // no light: the ground alone
            if (!sectionHeader(lit ? "Query: light" : "Ground", DemoConfiguration::SECTION_QUERY_LIGHT, true))
                return;

            const float twoPi = 2.0f * (float)M_PI;
            if (active_source > 1)
                active_source = 0;
            if (lit)
            {
                ImGui::RadioButton("Light", &active_source, 0); ImGui::SameLine();
                ImGui::RadioButton("Receiver", &active_source, 1);
            }
            // the light and the receiver of the bake: frozen while it is on disk
            ImGui::BeginDisabled(isBakeLocked());

            if (active_source == 0 && lit)
            {
                const char* light_items[] = { "Area", "Point", "Directional" };
                int light = int(c.lightKind);
                if (ImGui::Combo("Light type", &light, light_items, IM_ARRAYSIZE(light_items)))
                {
                    c.lightKind = VisibilityLightType(light);
                    forceDisplay = true;
                }

                /* A point or a directional light is a single vertex, which the slider shows without letting it change:
                the directional light shines from it toward the origin, the library taking as its polygon the receiver
                projected along its rays (see DemoConfiguration::getSourceVertexCount). */
                const bool area = c.lightKind == VisibilityLightType::AREA;
                const int minimumCount = area ? 2 : 1;
                int vertexCount = int(c.getSourceVertexCount());
                ImGui::BeginDisabled(!area);
                if (ImGui::SliderInt("Vertices##light", &vertexCount, minimumCount, 12) && area)
                {
                    c.areaLightVertexCount = size_t(vertexCount);
                    forceDisplay = true;
                }
                forceDisplay |= ImGui::SliderFloat("Size##light", &c.scaling0, 0.01f, 1.0f) && area;
                ImGui::EndDisabled();
                forceDisplay |= ImGui::SliderFloat("Theta", &c.sourceTheta, 0.0f, twoPi);
                forceDisplay |= ImGui::SliderFloat("Phi##light", &c.sourcePhi, 0.0f, (float)M_PI);
                forceDisplay |= ImGui::SliderFloat("Radius", &c.sourceRadius, 0.2f, 3.0f);
            }
            else
            {
                int vertexCount = int(c.vertexCount1);
                if (ImGui::SliderInt("Vertices##receiver", &vertexCount, 1, 12))
                {
                    c.vertexCount1 = size_t(vertexCount);
                    forceDisplay = true;
                }
                forceDisplay |= ImGui::SliderFloat("Size##receiver", &c.scaling1, 0.01f, 1.0f);
                forceDisplay |= ImGui::SliderFloat("Rotation", &c.receiverRotation, 0.0f, twoPi);
                // the scene mode always enlarges its ground (see DemoConfiguration::isReceiverEnlarged): no choice there
                if (!c.isSceneRendering() && ImGui::Checkbox("enlarged receiver", &c.enlargedReceiver))
                    forceDisplay = true;
                if (c.isShadowDiscontinuity())
                {
                    // off: only the split tree of the soft shadow image, the query the scene mode bakes for a receiver
                    forceDisplay |= ImGui::Checkbox("shadow discontinuities", &c.shadowArcs);
                    // the measure needs the cells of the full query: none without the discontinuities
                    ImGui::BeginDisabled(!c.shadowArcs);
                    forceDisplay |= ImGui::Checkbox("compute exact form-factor", &c.formFactor);
                    ImGui::EndDisabled();
                }
            }
            ImGui::EndDisabled();
        }

        /* The traces the solver leaves in the debugger. */
        void drawSolverTraces()
        {
            DemoDisplayOptions& d = mDemoConfiguration.display;
            // each item with its number: the segments of a line array, the triangles of a triangle array
            auto label = [](const char* aName, size_t aCount) { return std::string(aName) + " (" + std::to_string(aCount) + ")"; };
            auto count = [this](const GeometryTriangleMeshDescription& (HelperVisualDebugger::*aGetter)() const, size_t aVertices)
            {
                const HelperVisualDebugger* debugger = getDrawnDebugger();
                return debugger != nullptr ? (debugger->*aGetter)().vertexCount / aVertices : size_t(0);
            };
            const size_t edges = count(&HelperVisualDebugger::getRemovedEdges, 2);
            const size_t triangles = count(&HelperVisualDebugger::getRemovedTriangles, 3);
            const size_t freeLines = count(&HelperVisualDebugger::getSamplingLines, 2);
            const size_t blocked = count(&HelperVisualDebugger::getBlockedSamplingLines, 2);
            const size_t stabbing = count(&HelperVisualDebugger::getStabbingLines, 2);
            const size_t extremal = count(&HelperVisualDebugger::getExtremalStabbingLines, 2);
            ImGui::Checkbox(label("removed edges", edges).c_str(), &d.removedEdges);
            ImGui::Checkbox(label("removed triangles", triangles).c_str(), &d.removedTriangles);
            ImGui::Checkbox(label("sampling lines", freeLines + blocked).c_str(), &d.samplingLines);
            if (freeLines + blocked > 0)
            {
                // the share of the sampling lines no occluder blocks
                ImGui::SameLine();
                ImGui::Text("approximated form-factor (monte-carlo) %.1f%%", 100.0 * double(freeLines) / double(freeLines + blocked));
            }
            // which of them: those hitting no occluder, those hitting one
            ImGui::Indent();
            ImGui::BeginDisabled(!d.samplingLines);
            ImGui::Checkbox(label("free", freeLines).c_str(), &d.samplingLinesFree);
            ImGui::SameLine();
            ImGui::Checkbox(label("blocked", blocked).c_str(), &d.samplingLinesBlocked);
            ImGui::EndDisabled();
            ImGui::Unindent();
            ImGui::Checkbox(label("stabbing lines", stabbing).c_str(), &d.stabbingLines);
            ImGui::Checkbox(label("extremal stabbing lines", extremal).c_str(), &d.extremalStabbingLines);
        }

#ifdef USE_GLUT
        /* The saved cameras of the scene: the combo applies one, Add saves the current view under a name, Delete removes
        the selected one. They stay enabled during a bake, which does not depend on the camera. */
        void drawSavedCameras()
        {
            const std::string stem = getCameraStem();
            ImGui::BeginDisabled(stem.empty());
            if (ImGui::BeginCombo("Saved cameras", mSavedCamera.empty() ? "(free view)" : mSavedCamera.c_str()))
            {
                const DemoSceneCamera* chosen = nullptr;
                int id = 0;
                for (const DemoSceneCamera& camera : mSceneCameras.getCameras())
                {
                    const bool selected = camera.name == mSavedCamera;
                    ImGui::PushID(id++);
                    if (ImGui::Selectable("##camera", selected, ImGuiSelectableFlags_AllowOverlap))
                        chosen = &camera;
                    if (selected)
                        ImGui::SetItemDefaultFocus();
                    // the name apart: "##" in it is no identifier
                    ImGui::SameLine(0.0f, 0.0f);
                    ImGui::TextUnformatted(camera.name.c_str());
                    ImGui::PopID();
                }
                if (mSceneCameras.getCameras().empty())
                    ImGui::TextDisabled("no camera saved for this scene");
                ImGui::EndCombo();
                if (chosen != nullptr)
                    applySavedCamera(*chosen);
            }
            if (ImGui::Button("Add..."))
            {
                mNewCameraName = mSceneCameras.defaultName();
                ImGui::OpenPopup("Save the camera");
            }
            ImGui::SameLine();
            ImGui::BeginDisabled(mSavedCamera.empty());
            if (ImGui::Button("Delete"))
                ImGui::OpenPopup("Delete the camera");
            ImGui::EndDisabled();
            ImGui::EndDisabled();

            const std::string path = DemoSceneCameras::path(stem);
            if (ImGui::BeginPopupModal("Save the camera", NULL, ImGuiWindowFlags_AlwaysAutoResize))
            {
                if (ImGui::IsWindowAppearing())
                    ImGui::SetKeyboardFocusHere();
                const bool enter = ImGui::InputText("Name", &mNewCameraName, ImGuiInputTextFlags_EnterReturnsTrue | ImGuiInputTextFlags_AutoSelectAll);
                const size_t first = mNewCameraName.find_first_not_of(" \t");
                const std::string name = first == std::string::npos ? "" : mNewCameraName.substr(first, mNewCameraName.find_last_not_of(" \t") - first + 1);
                const bool used = mSceneCameras.find(name) != nullptr;
                ImGui::TextDisabled("%s", name.empty() ? "the name is empty" : (used ? "this name is already used" : " "));
                ImGui::BeginDisabled(name.empty() || used);
                const bool save = ImGui::Button("Save");
                ImGui::EndDisabled();
                if ((save || enter) && !name.empty() && !used)
                {
                    addSavedCamera(path, name);
                    ImGui::CloseCurrentPopup();
                }
                ImGui::SameLine();
                if (ImGui::Button("Cancel") || ImGui::IsKeyPressed(ImGuiKey_Escape))
                    ImGui::CloseCurrentPopup();
                ImGui::EndPopup();
            }
            if (ImGui::BeginPopupModal("Delete the camera", NULL, ImGuiWindowFlags_AlwaysAutoResize))
            {
                ImGui::Text("Delete '%s'?", mSavedCamera.c_str());
                if (ImGui::Button("Delete"))
                {
                    const std::string name = mSavedCamera;
                    std::string error;
                    if (mSceneCameras.removeFromFile(path, name, error))
                    {
                        mSavedCamera.clear();
                        setStatus("camera '" + name + "' deleted");
                    }
                    else
                    {
                        setStatus("camera '" + name + "' not deleted: " + error + " (" + path + ")");
                    }
                    ImGui::CloseCurrentPopup();
                }
                ImGui::SameLine();
                if (ImGui::Button("Cancel") || ImGui::IsKeyPressed(ImGuiKey_Escape))
                    ImGui::CloseCurrentPopup();
                ImGui::EndPopup();
            }
        }

        /* The current view saved in the file of the scene, and selected. */
        void addSavedCamera(const std::string& aPath, const std::string& aName)
        {
            DemoSceneCamera camera;
            camera.name = aName;
            camera.mode = DemoCamera::Mode(zprGetCameraMode());
            camera.fov = zprGetFov();
            std::string error = "the view is singular";
            if (zprGetPose(camera.pose) && mSceneCameras.addToFile(aPath, camera, error))
            {
                selectSavedCamera(aName);
                setStatus("camera '" + aName + "' saved in " + aPath);
            }
            else
            {
                setStatus("camera '" + aName + "' not saved: " + error + " (" + aPath + ")");
            }
        }
#endif

        /* What is drawn. Nothing here is computed: no change restarts the query. */
        /* The camera combo (key c), the field of view in perspective and walk, the walk speed in walk. A change
        keeps the view and traces the image again; the results stay. */
        void drawCameraSettings()
        {
#ifdef USE_GLUT
            DemoConfiguration& c = mDemoConfiguration;
            const char* cameraItems[] = { "Orbit ortho", "Orbit perspective", "Walk" };
            int camera = zprGetCameraMode();
            if (ImGui::Combo("Camera", &camera, cameraItems, IM_ARRAYSIZE(cameraItems)))
                changeCamera(camera);
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Key c cycles the modes");
            // nothing to fit when the occluders are not drawn
            ImGui::SameLine();
            ImGui::BeginDisabled(!c.display.scene || meshContainer == nullptr || meshContainer->getMeshArray().empty());
            if (ImGui::SmallButton("Fit"))
                fitView();
            ImGui::EndDisabled();
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                ImGui::SetTooltip("Show all the occluders (not the ground), in the current direction");
            if (camera != DemoCamera::ORTHO)
            {
                ImGui::Indent();
                float fov = float(zprGetFov());
                if (ImGui::SliderFloat("Field of view", &fov, 20.0f, 100.0f, "%.0f deg"))
                {
                    zprSetFov(fov);
                    c.cameraFov = zprGetFov();
                }
                if (ImGui::IsItemDeactivatedAfterEdit())
                    mRenderNextView = true;
                if (camera == DemoCamera::WALK)
                {
                    float speed = float(zprGetWalkSpeed());
                    if (ImGui::SliderFloat("Walk speed", &speed, 0.01f, 10.0f, "%.3f", ImGuiSliderFlags_Logarithmic))
                    {
                        zprSetWalkSpeed(speed);
                        c.walkSpeed = zprGetWalkSpeed();
                    }
                    ImGui::TextDisabled("WASD/arrows move, R/F up/down, drag to look, wheel: speed (Shift: x4)");
                }
                ImGui::Unindent();
            }
            drawSavedCameras();
#endif
        }

        void drawDisplaySection()
        {
            DemoConfiguration& c = mDemoConfiguration;
            DemoDisplayOptions& d = c.display;
            if (!sectionHeader("Display", DemoConfiguration::SECTION_DISPLAY, true))
                return;

            size_t triangles = 0;
            const size_t occluders = occluderSet != nullptr ? occluderSet->getOccluderCount() : 0;
            for (size_t o = 0; o < occluders; o++)
                triangles += occluderSet->getOccluderConnectedFaces(o)->size();
            const std::string occludersLabel = "occluders (" + std::to_string(occluders) + " objects, " + std::to_string(triangles) + " triangles)";
            ImGui::Checkbox(occludersLabel.c_str(), &d.scene);
            ImGui::Indent();
            ImGui::BeginDisabled(!d.scene);
            const size_t leaves = occluderSet != nullptr ? occluderSet->getFaceBvh().getLeafCount() : 0;
            ImGui::Checkbox(("BVH leaves (" + std::to_string(leaves) + ")").c_str(), &d.bvhLeaves);
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                ImGui::SetTooltip("The occluders filled with one random color per leaf of the BVH of their faces");
            ImGui::EndDisabled();
            ImGui::Unindent();
            ImGui::Checkbox("grid", &d.grid);
            ImGui::SameLine();
            ImGui::Checkbox("axes", &d.axes);
            ImGui::Checkbox("cull source back faces", &d.cullSourceBackFaces);
            drawCameraSettings();
            if (c.isShadowDiscontinuity() || (c.isSceneRendering() && c.extractsDiscontinuities()))
            {
                // the number of arcs of each kind, those of a directional or a point light counted as VE
                size_t eee = 0, ve = 0, internal = 0;
                // while the query runs, the pieces of the cells found so far; once it is over, the joined arcs
                for (const visilib::ShadowDiscontinuityTrace& trace : mShadowTraces)
                {
                    (trace.mEvent == visilib::ShadowDiscontinuityArc::EEE || trace.mEvent == visilib::ShadowDiscontinuityArc::EE_COPLANAR ? eee : ve)++;
                    internal += trace.mContainment == visilib::ShadowDiscontinuityArc::INTERNAL ? 1 : 0;
                }
                ImGui::Text("Shadow arcs");
                ImGui::Indent();
                const std::string eeeLabel = "EEE (" + std::to_string(eee) + ")";
                const std::string veLabel = "VE (" + std::to_string(ve) + ")";
                const std::string internalLabel = "internal to the penumbra, EEE and VE (" + std::to_string(internal) + ")";
                ImGui::Checkbox(eeeLabel.c_str(), &d.shadowEEE);
                ImGui::Checkbox(veLabel.c_str(), &d.shadowVE);
                ImGui::Checkbox(internalLabel.c_str(), &d.shadowInternal);
                // the arcs of the query are always drawn once it ends or is interrupted
                ImGui::Checkbox("update during the computation", &d.liveShadowArcs);
                ImGui::Unindent();

                ImGui::Indent();
                if (sectionHeader("Solver traces", DemoConfiguration::SECTION_SOLVER_TRACES, false))
                    drawSolverTraces();
                ImGui::Unindent();
            }
            else
            {
                ImGui::Text("Solver traces");
                ImGui::Indent();
                drawSolverTraces();
                ImGui::Unindent();
                if (c.getMinimumApertureSize() > 0.0)
                    ImGui::Checkbox("minimum aperture", &d.apertures);
            }
        }

        /* The solver, the arithmetic and the optimisations: closed at the start of each session. */
        void drawAdvancedSection()
        {
            DemoConfiguration& c = mDemoConfiguration;
            if (!sectionHeader("Advanced", DemoConfiguration::SECTION_ADVANCED, false, true))
                return;
            // the solver and its arithmetic are in the name and the hash of the bake: frozen while it is on disk
            ImGui::BeginDisabled(isBakeLocked());

            // the solver choice belongs to the lighting layout; the region mode runs the aperture finder
            if (c.isLightingLayout())
            {
                ImGui::BeginDisabled(c.monteCarlo);
                const char* solver_items[] = { "Aperture finder", "Sequential" };
                int solver = c.solverType == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER ? 1 : 0;
                if (ImGui::Combo("Solver", &solver, solver_items, IM_ARRAYSIZE(solver_items)))
                {
                    c.solverType = solver == 1 ? VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER : VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
                    forceDisplay = true;
                }
                if (c.solverType == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER)
                {
                    ImGui::Indent();
                    // the large occluders are of the sequential solver only (the aperture finder ignores them)
                    forceDisplay |= ImGui::Checkbox("Apply large occluders sorting", &c.largeOccluders);
                    ImGui::Unindent();
                }
                ImGui::EndDisabled();
            }

            /* The order the occluders are taken in, by both exact solvers: the sequential solver subtracts them and their
            faces in that order, the aperture finder tries their edges in it. Monte Carlo does not read it. */
            ImGui::BeginDisabled(c.monteCarlo);
            {
                const char* ordering_items[] = { "Geometry id", "Closest to the light", "Closest to the beam axis", "Largest apparent size", "Random", "Ray sampling" };
                int ordering = int(c.occluderOrdering);
                if (ImGui::Combo("Occluder ordering", &ordering, ordering_items, IM_ARRAYSIZE(ordering_items)))
                {
                    c.occluderOrdering = VisibilityExactQueryConfiguration::OccluderOrderingType(ordering);
                    forceDisplay = true;
                }
                if (c.occluderOrdering == VisibilityExactQueryConfiguration::RAY_SAMPLING_ORDERING)
                {
                    // the sample rays cast before the query, to count the occluders they hit
                    if (ImGui::InputInt("Ordering rays", &c.orderingRayCount))
                    {
                        c.orderingRayCount = std::max(1, c.orderingRayCount);
                        forceDisplay = true;
                    }
                }
            }
            ImGui::EndDisabled();

            if (c.isShadowDiscontinuity())
            {
                // the quadrature points of the visibility measure, on the smaller of the light and the receiver
                ImGui::BeginDisabled(c.monteCarlo);
                if (ImGui::InputInt("Measure samples", &c.measureSamples))
                {
                    c.measureSamples = std::max(1, c.measureSamples);
                    forceDisplay = true;
                }
                ImGui::EndDisabled();
            }

            ImGui::Text("Arithmetic");
            ImGui::Indent();
            // the arithmetics the solver was compiled for; the one of a case file may be another
            const std::string precisionName = std::string(VisibilityExactQueryConfiguration::getPrecisionName(c.precisionType))
                + (VisibilityExactQueryConfiguration::isAvailable(c.precisionType) ? "" : " (not compiled)");
            if (ImGui::BeginCombo("Precision", precisionName.c_str()))
            {
                for (int i = 0; i < VisibilityExactQueryConfiguration::PRECISION_COUNT; i++)
                {
                    const VisibilityExactQueryConfiguration::PrecisionType precision = VisibilityExactQueryConfiguration::PrecisionType(i);
                    if (VisibilityExactQueryConfiguration::isAvailable(precision)
                        && ImGui::Selectable(VisibilityExactQueryConfiguration::getPrecisionName(precision), c.precisionType == precision))
                    {
                        c.precisionType = precision;
                        forceDisplay = true;
                    }
                }
                ImGui::EndCombo();
            }
            ImGui::TextDisabled("%s", DemoConfiguration::toStr(c.precisionType).c_str());

            const char* normalization_items[] = { "None", "Hypersphere", "Chart" };
            int normalization = int(c.normalization);
            if (ImGui::Combo("Normalization", &normalization, normalization_items, IM_ARRAYSIZE(normalization_items)))
            {
                c.normalization = NormalizationType(normalization);
                forceDisplay = true;
            }
            forceDisplay |= ImGui::InputDouble("Tolerance (-1: default)", &c.tolerance, 0.0, 0.0, "%g", ImGuiInputTextFlags_EnterReturnsTrue);
            if (ImGui::InputDouble("Edge chain tolerance (-1: default, 0: off)", &c.edgeChainTolerance, 0.0, 0.0, "%g", ImGuiInputTextFlags_EnterReturnsTrue))
            {
                c.edgeChainTolerance = c.edgeChainTolerance < 0.0 ? -1.0 : c.edgeChainTolerance;
                forceDisplay = true;
            }
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("The silhouette edges following each other through a vertex, all within this tolerance times the scene radius\n"
                    "of one line, share the hyperplane through the ends of the chain. -1: 8 float epsilons in DOUBLE, none in the other\n"
                    "precisions. Not exact: the inner vertices of a chain may be that far off its line.");

            ImGui::Text("Global scale %i%%", (int)round(c.globalScaling * 100.0f)); ImGui::SameLine();
            if (ImGui::Button("-"))
            {
                c.globalScaling /= 2;
                forceDisplay = true;
                setViewPortScaling(c.globalScaling);
                initScene();
            }
            ImGui::SameLine();
            if (ImGui::Button("+"))
            {
                c.globalScaling *= 2;
                forceDisplay = true;
                setViewPortScaling(c.globalScaling);
                initScene();
            }
            ImGui::Unindent();

            ImGui::Text("Optimisations");
            ImGui::Indent();
            forceDisplay |= ImGui::Checkbox("silhouette optimisation", &c.silhouetteOptimisation);
            // the leaf size of the face BVH, a power of 2: the occluder set is built again once the slider is released
            int leafExponent = 2;
            while (leafExponent < 10 && (1 << leafExponent) < c.faceBvhLeafSize)
                leafExponent++;
            const std::string leafLabel = std::to_string(1 << leafExponent);
            if (ImGui::SliderInt("BVH leaf size", &leafExponent, 2, 10, leafLabel.c_str()))
                c.faceBvhLeafSize = 1 << leafExponent;
            if (ImGui::IsItemDeactivatedAfterEdit())
            {
                initScene();
                forceDisplay = true;
            }
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("The largest number of faces of a leaf of the BVH over the occluder faces");
            if (c.isPencilChoiceAvailable())
                forceDisplay |= ImGui::Checkbox("use pencil coordinates when possible", &c.pencilCoordinates);
#if EMBREE
            if (ImGui::Checkbox("embree ray tracing", &c.embree))
            {
                initScene();
                forceDisplay = true;
            }
#endif
            ImGui::EndDisabled();
            ImGui::Checkbox("Trace library calls", &c.trace);
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Each Compute and each Bake logs every call to visilib, with its settings, to a new file of %s",
                    DemoHelper::traceFolder().c_str());
            ImGui::SameLine();
            ImGui::Checkbox("Silent", &c.silent);
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("The library prints nothing to the console (split counts, notes, statistics)");

            // monster cases: a query past these limits writes its case and stops (see DemoMonsterCase)
            ImGui::Text("Monster cases");
            ImGui::Indent();
            if (ImGui::InputDouble("Seconds (0: no limit)", &c.monsterCaseSeconds, 0.0, 0.0, "%g", ImGuiInputTextFlags_EnterReturnsTrue))
                c.monsterCaseSeconds = std::max(0.0, c.monsterCaseSeconds);
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("A query running longer writes its case (polygons, settings, the occluder faces of its shaft) and stops");
            if (ImGui::InputInt("Split depth (0: no limit)", &c.monsterCaseDepth, 0, 0, ImGuiInputTextFlags_EnterReturnsTrue))
                c.monsterCaseDepth = std::max(0, c.monsterCaseDepth);
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("A query splitting a cell more times writes its case and stops");
            ImGui::InputText("Folder (empty: monster/ of the test cases)", &c.monsterCaseFolder);
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("%s", c.getMonsterCaseFolder().c_str());
            if (c.replayConfiguration != nullptr || c.hasExplicitPolygons() || !c.occluderFile.empty())
            {
                ImGui::TextDisabled("a monster case is open: its polygons, occluders and settings");
                if (ImGui::Button("Leave the monster case"))
                {
                    c.clearMonsterCase();
                    initScene();
                    forceDisplay = true;
                }
            }
            ImGui::Unindent();
            ImGui::Unindent();
        }

        /* The browsers, drawn each frame: a choice is acted on once. */
        void drawBrowsers()
        {
            std::string chosen;
            if (mCaseBrowser.draw(chosen))
            {
                if (mCaseBrowserSaves)
                    saveTestCase(chosen);
                else
                    openTestCase(chosen);
            }
            if (mConfigBrowser.draw(chosen))
            {
                if (mConfigBrowserSaves)
                {
                    mConfigFileName = mConfigBrowser.getFileName();
                    const std::string path = (std::filesystem::path(chosen) / mConfigFileName).string();
                    writeConfig(path);
                    setStatus("saved " + path);
                }
                else
                {
                    readConfig(chosen);
                    initScene();
                    forceDisplay = true;
                    setStatus("loaded " + chosen);
                }
            }
        }
        
        void showGUI()
        {
            updateRenderImage();
            drawViewOverlay();
            drawExportButton();
           if (show_demo_window)
            {
                ImGui::ShowDemoWindow(&show_demo_window);
            }

            if (ImGui::BeginMainMenuBar()) {
                if (ImGui::BeginMenu("File")) {
                    if (ImGui::MenuItem("Open...", NULL, false, true)) {
                        mConfigBrowserSaves = false;
                        mConfigBrowser.open(DemoFileBrowser::OPEN, "Open configuration");
                    }
                    if (ImGui::MenuItem("Save...", NULL, false, true)) {
                        mConfigBrowserSaves = true;
                        mConfigBrowser.open(DemoFileBrowser::SAVE, "Save configuration", mConfigFileName, true, true);
                    }
                    if (ImGui::MenuItem("Quit", NULL, false, true)) {
                        exit(0);
                    }
                  
                    ImGui::EndMenu();
                }
                ImGui::EndMainMenuBar();
            }
            drawBrowsers();

           

            {
                ImGui::Begin("Visilib 1.0. Demo application");

                drawComputePane();
                ImGui::BeginChild("settings", ImVec2(0, 0));
                drawMode();
                drawSceneSection();
                if (mDemoConfiguration.isLightingLayout())
                    drawQueryLight();
                else
                    drawQueryPolygons();
                if (mDemoConfiguration.isSceneRendering())
                    drawSceneRenderingSection();
                drawDisplaySection();
                if (mDemoConfiguration.isLightingLayout())
                    drawSoftShadowSection();
                drawAdvancedSection();

                ImGui::Separator();
                // they move the light: not while a bake on disk freezes it
                ImGui::BeginDisabled(isQueryRunning() || isBakeLocked() || mDemoConfiguration.isAmbientOcclusion() || isPrecisionMissing());
                if (ImGui::Button("step")) {
                    // one step of the animation, computed
                    animated = false;
                    stepAnimation();
                    requestCompute();
                }
                ImGui::EndDisabled();
                ImGui::SameLine();
                ImGui::BeginDisabled(isBakeLocked());
                ImGui::Checkbox("animate", &animated);
                ImGui::EndDisabled();

                ImGui::Separator();
                if (ImGui::Button("Save case...")) {
                    browseSaveCase();
                }
                ImGui::SameLine();
                if (ImGui::Button("Open case...")) {
                    browseOpenCase();
                }

                ImGui::TextDisabled("%.3f ms/frame (%.1f FPS)", 1000.0f / ImGui::GetIO().Framerate, ImGui::GetIO().Framerate);
                ImGui::EndChild();
                ImGui::End();
            }

            { 
                std::map<std::string, double> timings = getDebugger()->getTimings();
                std::map<std::string, int> counters = getDebugger()->getCounters();
                std::map<std::string, double> measures = getDebugger()->getMeasures();
                ImGui::Begin("Stats");                
                for (const auto& timing : timings)
                {
                    ImGui::Text("%s : %.2f%%", timing.first.c_str(), timing.second);
                }
                for (const auto& counter : counters)
                { 
                    ImGui::Text("%s : %i", counter.first.c_str(), counter.second);
                }
                /* The margin of the thinnest cell the search certified a line through is a distance in the
                Plucker space of the query, not a share of the time, so it is said in its own units. */
                for (const auto& measure : measures)
                {
                    ImGui::Text("%s : %.3e", measure.first.c_str(), measure.second);
                }
           
                ImGui::End();
            }
        }

        void display()
        {
            /* The point light is the center of the source polygon (the query takes its gravity center): it is
            drawn as that one point, as a source of a single vertex would be, rather than as the polygon it
            stands for. The query itself still receives the polygon. */
            std::vector<float> source = v0;
            if (mDemoConfiguration.isAmbientOcclusion())
                source.clear();   // no light
            if (mDemoConfiguration.getLightType() == VisibilityLightType::POINT && v0.size() > 3)
            {
                const size_t count = v0.size() / 3;
                source.assign(3, 0.0f);
                for (size_t i = 0; i < v0.size(); i++)
                {
                    source[i % 3] += v0[i] / float(count);
                }
            }
            /* The directional light is the polygon the query takes: the receiver drawn (the enlarged one when it is
            on, the ground in the scene mode) projected along the rays onto the light plane (see
            visilib::VisibilityLightGeometry). Its center alone, when there is no receiver. */
            if (mDemoConfiguration.getLightType() == VisibilityLightType::DIRECTIONAL && !v0.empty())
            {
                const std::vector<float>& receiver = mDisplayedReceiver.empty() ? v1 : mDisplayedReceiver;
                std::vector<MathVector3d> lightPoints, receiverPoints;
                for (size_t i = 0; i + 2 < v0.size(); i += 3)
                    lightPoints.push_back(MathVector3d(v0[i], v0[i + 1], v0[i + 2]));
                for (size_t i = 0; i + 2 < receiver.size(); i += 3)
                    receiverPoints.push_back(MathVector3d(receiver[i], receiver[i + 1], receiver[i + 2]));
                const visilib::VisibilityLightGeometry light =
                    visilib::VisibilityLightGeometry::makeDirectional(visilib::VisibilityLightGeometry::getCenter(lightPoints), receiverPoints);
                if (light.getSource().size() >= 3)
                {
                    source.clear();
                    for (const MathVector3d& p : light.getSource())
                    {
                        source.push_back(float(p.x));
                        source.push_back(float(p.y));
                        source.push_back(float(p.z));
                    }
                }
            }
#ifdef USE_GLUT
            // the interactive view: the left part of the window with the split view, else all of it
            int windowWidth, windowHeight;
            getWindowSize(windowWidth, windowHeight);
            updateSceneBounds(source, mDisplayedReceiver.empty() ? v1 : mDisplayedReceiver);
            zprSetViewport(0, 0, isSplitView() ? std::max(1, getSplitX() - cBorderHalfWidth) : windowWidth, windowHeight);
            trackSavedCamera();
            // the view the soft shadow image is traced from: that of the last frame
            glGetDoublev(GL_MODELVIEW_MATRIX, mCamera.modelview.data());
            glGetDoublev(GL_PROJECTION_MATRIX, mCamera.projection.data());
            glGetIntegerv(GL_VIEWPORT, mCamera.viewport);
            mHasCamera = mCamera.viewport[2] > 0 && mCamera.viewport[3] > 0;
            if (mRenderNextView)
            {
                mRenderNextView = false;
                requestRender();
            }
#endif
            // the worker adds to the debug data as it goes: the view draws a copy of it, without its lock
            HelperVisualDebugger* debugger = getDrawnDebugger();
            DemoDebugVisualisationGl::display(debugger, *meshContainer, source, mDisplayedReceiver.empty() ? v1 : mDisplayedReceiver, result, mDemoConfiguration.display, mDemoConfiguration.getMinimumApertureSize() * mDemoConfiguration.globalScaling, mShadowTraces,
                mDemoConfiguration.isSceneRendering() && mDemoConfiguration.sceneBackfaceCulling, !mDemoConfiguration.isSceneRendering(),
                mEditingOccluders ? &mOccluderPreview : nullptr, mDemoConfiguration.display.bvhLeaves ? getBvhLeafTriangles() : nullptr);
            if (mDemoConfiguration.isSceneRendering())
                drawBakeOverlay();
            if (mExportRequested)
                exportViews();
            drawImagePane();
        }

        /* The export of the views, asked by the button: the interactive view as it was just drawn (the back buffer,
        before ImGui draws over it: the scene alone), and the ray-traced image at its own resolution, each into a PNG
        of the pictures folder named from the time of the click. */
        void exportViews()
        {
            mExportRequested = false;
            mExportStatus.clear();
#ifdef USE_GLUT
            int windowWidth, windowHeight;
            getWindowSize(windowWidth, windowHeight);
            const int width = isSplitView() ? std::max(1, getSplitX() - cBorderHalfWidth) : windowWidth;
            std::vector<unsigned char> bottomUp(size_t(width) * windowHeight * 3);
            glReadBuffer(GL_BACK);
            glPixelStorei(GL_PACK_ALIGNMENT, 1);
            glReadPixels(0, 0, width, windowHeight, GL_RGB, GL_UNSIGNED_BYTE, bottomUp.data());
            // GL reads the bottom row first, PNG writes the top one first
            const size_t rowSize = size_t(width) * 3;
            std::vector<unsigned char> pixels(bottomUp.size());
            for (int y = 0; y < windowHeight; y++)
                std::copy(bottomUp.begin() + (windowHeight - 1 - y) * rowSize, bottomUp.begin() + (windowHeight - y) * rowSize, pixels.begin() + y * rowSize);
            writePicture("3d", width, windowHeight, 3, pixels);
#endif
            if (isSplitView() && mImageWidth > 0 && !mImageRgba.empty() && mDemoConfiguration.display.rayTracing != DemoDisplayOptions::RAY_TRACING_OFF)
                writePicture("raytraced", mImageWidth, mImageHeight, 4, mImageRgba);
            else
                mExportStatus += "no ray-traced image\n";
            mExportStatusTime = std::chrono::steady_clock::now();
        }

        void writePicture(const std::string& aSuffix, int aWidth, int aHeight, int aChannels, const std::vector<unsigned char>& aPixels)
        {
            const std::string path = DemoImageFile::getPicturePath(mExportStamp, aSuffix);
            const bool written = DemoImageFile::writePng(path, aWidth, aHeight, aChannels, aPixels);
            const std::string line = (written ? "saved " : "cannot write ") + path;
            std::cout << line << std::endl;
            mExportStatus += line + "\n";
        }

        /* The button of the export, at the bottom right corner of the window, over the views; the files of the last
        export are listed beside it for a few seconds. */
        void drawExportButton()
        {
            const ImGuiIO& io = ImGui::GetIO();
            ImGui::SetNextWindowPos(ImVec2(io.DisplaySize.x - 8.0f, io.DisplaySize.y - 8.0f), ImGuiCond_Always, ImVec2(1.0f, 1.0f));
            const ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoMove
                | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav;
            if (ImGui::Begin("##export", nullptr, flags))
            {
                const bool recent = !mExportStatus.empty() && std::chrono::steady_clock::now() - mExportStatusTime < std::chrono::seconds(4);
                if (recent)
                {
                    ImGui::TextUnformatted(mExportStatus.c_str());
                    ImGui::SameLine();
                }
                if (ImGui::Button("Export images"))
                {
                    // one time for the files of the export: they pair up
                    mExportStamp = DemoHelper::getTimestamp();
                    mExportRequested = true;
                    glutPostRedisplay();
                }
                if (ImGui::IsItemHovered())
                    ImGui::SetTooltip("Save the views as PNG files in %s", DemoImageFile::picturesFolder().c_str());
            }
            ImGui::End();
        }

        /* The scene rendering mode: the receivers over the scene, by what the bake found (green: a tree, blue: unlit,
        magenta: timed out or failed, none: pending), and the receivers of the queries in progress in yellow. The ground
        is the receiver of the 3D view (DemoDebugVisualisationGl::display does not draw it in this mode): drawn once,
        grey while it is pending, its edges (its tiles' when it is split) in the grey of the occluders' wireframe. */
        void drawBakeOverlay()
        {
#ifdef USE_GLUT
            glPushAttrib(GL_ENABLE_BIT | GL_POLYGON_BIT | GL_DEPTH_BUFFER_BIT | GL_CURRENT_BIT | GL_LINE_BIT);
            glDisable(GL_LIGHTING);
            glDisable(GL_CULL_FACE);
            glEnable(GL_BLEND);
            glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
            glEnable(GL_POLYGON_OFFSET_FILL);
            glPolygonOffset(-1.0f, -2.0f);
            glDepthMask(GL_FALSE);
            auto drawPolygon = [](const std::vector<MathVector3d>& aPolygon, GLenum aMode)
            {
                glBegin(aMode);
                for (const MathVector3d& v : aPolygon)
                    glVertex3d(v.x, v.y, v.z);
                glEnd();
            };
            const float cPending[4] = { 0.5f, 0.5f, 0.5f, 0.35f };
            const float cEdges[3] = { 0.6f, 0.6f, 0.6f };
            // the ground of each patch drawn, to outline them once the fills are done
            std::vector<std::vector<MathVector3d>> grounds;
            if (mBake != nullptr)
            {
                std::vector<char> current(mBake->getPatches().size(), 0);
                if (mBaker.isRunning())
                    for (const DemoSceneBaker::Query& query : mBaker.getCurrentQueries())
                        if (query.patch < current.size())
                            current[query.patch] = 1;
                const std::vector<DemoReceiverPatch>& patches = mBake->getPatches();
                // backface culling: the front side alone, its polygon wound counterclockwise around the patch normal
                const bool culling = mDemoConfiguration.sceneBackfaceCulling;
                glCullFace(GL_BACK);
                glFrontFace(GL_CCW);
                for (size_t p = 0; p < patches.size(); p++)
                {
                    // the side most baked: a tree on either side shows as a tree (with the culling, the front side alone)
                    const DemoBakeStatus front = mBake->getStatus(p, DemoBakedScene::FRONT);
                    const DemoBakeStatus back = culling ? front : mBake->getStatus(p, DemoBakedScene::BACK);
                    const DemoBakeStatus status = front == DemoBakeStatus::TREE || back == DemoBakeStatus::TREE ? DemoBakeStatus::TREE
                        : front == DemoBakeStatus::PENDING || back == DemoBakeStatus::PENDING ? DemoBakeStatus::PENDING
                        : front == DemoBakeStatus::UNLIT && back == DemoBakeStatus::UNLIT ? DemoBakeStatus::UNLIT : DemoBakeStatus::FAILED;
                    const bool ground = mBake->isGroundPatch(p);
                    if (current[p])
                        glColor4f(1.0f, 0.9f, 0.1f, 0.8f);
                    else if (status == DemoBakeStatus::TREE)
                        glColor4f(0.2f, 0.8f, 0.3f, 0.3f);
                    else if (status == DemoBakeStatus::UNLIT)
                        glColor4f(0.2f, 0.3f, 0.8f, 0.3f);
                    else if (status == DemoBakeStatus::TIMED_OUT || status == DemoBakeStatus::FAILED)
                        glColor4f(0.85f, 0.2f, 0.75f, 0.6f);
                    else if (ground)
                        glColor4fv(cPending);
                    else
                        continue;
                    if (culling && !ground)
                        glEnable(GL_CULL_FACE);
                    else
                        glDisable(GL_CULL_FACE);
                    /* The single ground as baked (enlarged by the bake), or, pending, as it will be (the enlarged receiver
                    shown before the query, see computeDisplayedReceiver); a tile of a split ground as it is (cut from
                    the enlarged ground, see prepareBake). */
                    std::vector<MathVector3d> polygon = patches[p].polygon;
                    if (ground && mBake->getGroundPatches().size() == 1)
                    {
                        polygon = mBake->getGroundPolygon(0);
                        if (status == DemoBakeStatus::PENDING && mDisplayedReceiver.size() >= 9)
                        {
                            polygon.clear();
                            for (size_t i = 0; i + 2 < mDisplayedReceiver.size(); i += 3)
                                polygon.push_back(MathVector3d(mDisplayedReceiver[i], mDisplayedReceiver[i + 1], mDisplayedReceiver[i + 2]));
                        }
                    }
                    drawPolygon(polygon, GL_POLYGON);
                    if (ground)
                        grounds.push_back(polygon);
                }
            }
            // no ground baked (no bake yet, or the geometry alone baked): the ground as the queries would take it
            if (mBake == nullptr || mBake->getGroundPatches().empty())
            {
                const std::vector<float>& receiver = mDisplayedReceiver.size() >= 9 ? mDisplayedReceiver : v1;
                std::vector<MathVector3d> polygon;
                for (size_t i = 0; i + 2 < receiver.size(); i += 3)
                    polygon.push_back(MathVector3d(receiver[i], receiver[i + 1], receiver[i + 2]));
                if (polygon.size() >= 3)
                {
                    glDisable(GL_CULL_FACE);
                    glColor4fv(cPending);
                    drawPolygon(polygon, GL_POLYGON);
                    grounds.push_back(polygon);
                }
            }
            // the edges of the ground: its outline, and the edges inside it when it is split into tiles
            glDisable(GL_CULL_FACE);
            glDepthMask(GL_TRUE);
            glLineWidth(2);
            glColor3fv(cEdges);
            for (const std::vector<MathVector3d>& polygon : grounds)
                drawPolygon(polygon, GL_LINE_LOOP);
            glPopAttrib();
#endif
        }

        void displaySettings()
        {
            mDemoConfiguration.displaySettings();
        }

        void writeHelp()
        {
            std::cout << "Visilib 1.0. Demo application " << std::endl;

            std::cout << "  s: enable/disable silhouette optimisation" << std::endl;
            std::cout << "  l: enable/disable the directional light (the exact solvers only)" << std::endl;
            std::cout << "  n: enable/disable nomalization" << std::endl;
            std::cout << "  e: enable/disable exact arithmetic" << std::endl;

#if EMBREE
            std::cout << "  g: enable/disable embree ray tracing" << std::endl;
#endif
            std::cout << "  a: switch the exact solver (aperture finder, sequential)" << std::endl;
            std::cout << "  l: cycle the light of the shadow mode (area, point, directional)" << std::endl;

            std::cout << "  n: cycle the Plucker normalization (none, hypersphere, chart)" << std::endl;

            std::cout << "  x: change scene " << std::endl;
            std::cout << "  +/-: increase/decrease scaling of query polygons" << std::endl;
            std::cout << "  1/2: increase/decrease number of vertices of query polygons" << std::endl;
            std::cout << "  /-*: increase/decrease global scaling" << std::endl;
            std::cout << "  [/]: increase/decrease scaling" << std::endl;

            std::cout << "  w: save case | choose a folder (the test cases or any other) for the case file, never overwriting a different case" << std::endl;
            std::cout << "  o: open case | browse the folders for a case file" << std::endl;

            std::cout << "  space: start/pause animation" << std::endl;
            std::cout << "  c: cycle the camera (orbit ortho, orbit perspective, walk)" << std::endl;
            std::cout << "  walk camera: W/S or up/down forward/back, A/D or left/right strafe, R/F up/down, Shift x4," << std::endl;
            std::cout << "    left drag looks around, the wheel or a middle drag sets the speed (W, S, A and E move, not their commands)" << std::endl;

            std::cout << "  h: write this help" << std::endl;
        }

        void keyboard(unsigned char key, int, int)
        {           
            int current = 0;
            switch (key)
            {
            case 27:  // The escape key
            case 'Q':
            case 'q':
                exit(0);   // Simply exit
                break;

            case '>':
                if (mDemoConfiguration.vertexCount1 < 12)
                    mDemoConfiguration.vertexCount1++;

                forceDisplay = true;
                break;
            case '<':
                if (mDemoConfiguration.vertexCount1 > 1)
                    mDemoConfiguration.vertexCount1--;

                forceDisplay = true;
                break;

            case '+':
                /* The pair at once, as the key did before the sizes were split: the interface
                edits them one at a time, the keyboard moves both. */
                if (mDemoConfiguration.scaling0 < 1.00f)
                    mDemoConfiguration.scaling0 += 0.01f;
                if (mDemoConfiguration.scaling1 < 1.00f)
                    mDemoConfiguration.scaling1 += 0.01f;
                forceDisplay = true;
                break;

            case '-':
                if (mDemoConfiguration.scaling0 > 0.02f)
                    mDemoConfiguration.scaling0 -= 0.01f;
                if (mDemoConfiguration.scaling1 > 0.02f)
                    mDemoConfiguration.scaling1 -= 0.01f;

                forceDisplay = true;
                break;

            case '*':
                mDemoConfiguration.globalScaling *= 2;
                forceDisplay = true;
                setViewPortScaling(mDemoConfiguration.globalScaling);
                initScene();

                break;

            case '/':
                mDemoConfiguration.globalScaling /= 2;

                forceDisplay = true;
                setViewPortScaling(mDemoConfiguration.globalScaling);
                initScene();

                break;

            case ']':                
               if (mDemoConfiguration.minimumApertureSize < 0.1f)
                    mDemoConfiguration.minimumApertureSize *= 1.3;
                forceDisplay = true;                                

                break;

            case '[':
                if (mDemoConfiguration.minimumApertureSize > 0.00001f)
                    mDemoConfiguration.minimumApertureSize /= 1.3;
                forceDisplay = true;                
                break;

            case 'h':
                writeHelp();

                displaySettings();
                break;
            case 's':
                mDemoConfiguration.silhouetteOptimisation = !mDemoConfiguration.silhouetteOptimisation;
                forceDisplay = true;
                break;
            case 'l':
                // the light of the shadow mode: area, point, directional
                mDemoConfiguration.lightKind = VisibilityLightType((int(mDemoConfiguration.lightKind) + 1) % int(VisibilityLightType::COUNT));
                displaySettings();
                forceDisplay = true;
                break;
            case 'a':
                // the exact solvers: Monte Carlo is a checkbox of its own
                mDemoConfiguration.solverType = mDemoConfiguration.solverType == VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER
                    ? VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER
                    : VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
                displaySettings();
                forceDisplay = true;
               break;

            case '0': selectOccluders("single_triangle_01"); break;
            case '1': selectOccluders("single_triangle_02"); break;
            case '2': selectOccluders("single_triangle_03"); break;
            case '3': selectOccluders("single_triangle_04"); break;
            case '4': selectOccluders("slot_off_axis_05"); break;
            case '5': selectOccluders("slot_on_axis_01"); break;
            case '6': selectOccluders("sphere_with_holes"); break;
            case '7': selectOccluders("noisy_sphere"); break;
            case '8': selectOccluders("simple_cube"); break;
            case '9': selectOccluders("noisy_cube"); break;

            case 'e':
                // the next arithmetic the solver was compiled for (DOUBLE always is)
                current = static_cast<int>(mDemoConfiguration.precisionType);
                do
                {
                    current = (current + 1) % static_cast<int>(VisibilityExactQueryConfiguration::PRECISION_COUNT);
                } while (!VisibilityExactQueryConfiguration::isAvailable(static_cast<VisibilityExactQueryConfiguration::PrecisionType>(current)));
                mDemoConfiguration.precisionType = static_cast<VisibilityExactQueryConfiguration::PrecisionType>(current);
                displaySettings();
                forceDisplay = true;
                break;
#if EMBREE
            case 'g':
                mDemoConfiguration.embree = !mDemoConfiguration.embree;

                initScene();
                forceDisplay = true;

                break;
#endif

            case 'w':
                browseSaveCase();
                break;

            case 'o':
                /* The browser is drawn by the interface, which owns the popup state. */
                browseOpenCase();
                break;

            case 'c':
#ifdef USE_GLUT
                changeCamera((zprGetCameraMode() + 1) % int(DemoCamera::MODE_COUNT));
#endif
                break;

            case 'n':
                mDemoConfiguration.normalization = NormalizationType((int(mDemoConfiguration.normalization) + 1) % 3);

                forceDisplay = true;
                break;

            case 32:
                show_demo_window = !show_demo_window;
                break;
            }
        }
    private:
        std::vector<float> v0;
        std::vector<float> v1;

        GeometryOccluderSet* occluderSet = nullptr;
        DemoColoredTriangles mBvhLeaves;      // the faces of occluderSet colored by the leaf of its face BVH (getBvhLeafTriangles)
        bool mBvhLeavesValid = false;         // whether mBvhLeaves is of the current occluderSet
        HelperTriangleMeshContainer* meshContainer = nullptr;
        std::shared_ptr<visilib::VisibilityQueryResult> mQueryResult; // the result of the last query, or of the query in progress, with its debugger
        VisibilityResult result = UNKNOWN;
        std::vector<visilib::ShadowDiscontinuityTrace> mShadowTraces; // the traces of the shadow discontinuities drawn, by kind: those found so far, or the final arcs
        std::vector<float> mDisplayedReceiver; // the receiver of the last query: v1, or the enlarged receiver

        std::thread mWorker;                  // the thread of the query in progress, joinable until published
        std::atomic<bool> mRunning{ false };  // whether the worker is still computing
        QueryJob mJob;                        // the inputs and outputs of the worker
        bool mInterrupted = false;            // whether the last query was stopped before it answered
        std::chrono::steady_clock::time_point mQueryStart; // when the query in progress started
        visilib::ShadowDiscontinuityMonitor mShadowMonitor; // the arcs of the shadow query in progress, read by pollShadowArcs
        std::chrono::steady_clock::time_point mLastArcPoll; // when pollShadowArcs last read the monitor
        std::vector<ImVec2> mFormFactorHistory; // the form factor against the time of the query (see recordFormFactor)
        float mProofTime = -1.0f;              // when the visibility was proven in the query, negative before (see recordProof)
        bool mProofVisible = false;            // proven visible, else hidden
        bool mFormFactorExact = false;         // the form factor plotted is the analytical one (else Monte Carlo's)
        float mComputeLeftWidth = 420.0f;      // the width of the left part of the top pane, set by its splitter
        double mLastQuerySeconds = 0.0;       // how long the last published query took
        int mLastSmallCellCount = 0;          // the cells dropped as smaller than the minimum aperture (exact solvers)
        int mLastSplitCount = 0;              // the counts of the last published query (see captureQueryCounts)
        int mLastOccluderCount = 0;
        size_t mLastEdgeCount = 0;
        bool mComputeRequested = false;       // Compute was asked for: the query starts at the next frame it can
        bool mStale = false;                  // the settings changed since the last query: its results are withdrawn
        float mComputePaneHeight = 118.0f;    // the height of the top pane, set by its splitter
        float mEtaAnimation = 0.0f;           // the phase of the tilt of the polygons in the region animation

        std::shared_ptr<const visilib::VisibilitySplitTree> mSplitTree; // the split tree of the last complete exact shadow query
        double mFormFactor = -1.0;            // the form factor of the last exact shadow query, from the cells of its result (negative when none)
        double mFormFactorUndecided = -1.0;   // the share of its undecided cells
        DemoCamera mCamera;        // the view of the last frame (see display)
        bool mHasCamera = false;
        bool mRenderNextView = false;         // the image is to be traced once mCamera is the view just changed by the interface (see display)
        DemoSceneCameras mSceneCameras;       // the saved cameras of mSceneCamerasStem (see trackSavedCamera)
        std::string mSceneCamerasStem;
        bool mSceneCamerasListed = false;
        std::string mNewCameraName;           // the name typed for the camera to add
        std::string mSavedCamera;             // the name of the saved camera the view is of, empty: a free view
        MathMatrix4d mSavedCameraMatrix;      // the view when it was applied (see selectSavedCamera)
        int mSavedCameraMode = 0;
        double mSavedCameraFov = 0.0;
        double mSavedCameraScaling = 0.0;
        int mSavedCameraView[2] = { 0, 0 };
        std::unique_ptr<DemoRayTracer> mRenderer; // the soft shadow image: in progress, or the last one
        std::thread mRenderThread;            // the thread of the render in progress, joinable until updateRenderImage
        std::atomic<bool> mRenderRunning{ false };
        std::atomic<bool> mRenderStop{ false };
        std::atomic<float> mRenderProgress{ 0.0f };
        std::chrono::steady_clock::time_point mRenderStart;
        GLuint mImageTexture = 0;             // the image, composed in the current shading
        int mImageWidth = 0, mImageHeight = 0; // the size of the texture
        std::vector<unsigned char> mImageRgba; // the image of the texture, its rows top first
        bool mExportRequested = false;        // the views are saved at the next frame, after the scene is drawn
        std::string mExportStamp;             // the time of the export, in the names of its files
        std::string mExportStatus;            // the files the last export wrote
        std::chrono::steady_clock::time_point mExportStatusTime; // when it wrote them
        bool mImageDirty = false;             // the texture is to be composed again
        bool mRenderRequested = false;        // the image is to be traced again (see serveRenderRequest)
        float mSplit = 0.5f;                  // the split view: the share of the window width of the interactive view
        bool mSplitDragging = false;          // the border of the split view is being dragged
        static constexpr int cBorderHalfWidth = 3;   // the border of the split view: this many pixels on each side

        DemoSceneBaker mBaker;                // the bake of the scene rendering mode, in a thread of its own
        std::shared_ptr<DemoBakedScene> mBake; // the receivers and the bake of mBakeName (null when none is loaded)
        std::string mBakeName;                // the case file name of the settings mBake is of
        std::string mBakeMessage;             // what the bake file said when opened
        bool mBakeStale = false;              // the bake file is of other settings (or damaged): Clear bake, then Bake
        bool mBakeOnDisk = false;             // the current settings have a bake file (see refreshBakeOnDisk, isBakeLocked)
        const DemoBakedScene* mTracesBake = nullptr;   // the bake whose arcs mShadowTraces holds (scene mode), or null
        size_t mTracesRevision = 0;                    // its revision then
        std::chrono::steady_clock::time_point mLastTracesPoll;
        std::chrono::steady_clock::time_point mLastBakeRender;   // when the bake last asked for the image (see pollBakeRender)
        size_t mBakeRenderRevision = 0;                          // the revision of the bake then
        static constexpr std::chrono::seconds cBakeRenderPeriod{ 5 };   // the image traced again this often while a bake runs
        bool mBakeRetryFailed = false;        // a resumed bake queries again the receivers timed out or failed

        DemoConfiguration mDemoConfiguration;
        bool forceDisplay = true;
        bool animated = false;
        int active_source = 0;
        std::chrono::steady_clock::time_point mLastFrame = std::chrono::steady_clock::now();   // the walk camera's clock
        HelperVisualDebugger mDebugSnapshot;  // the debug data drawn (see getDrawnDebugger)
        std::chrono::steady_clock::time_point mDebugSnapshotTime;   // when it was copied
        bool mDebugSnapshotFinal = false;     // copied once the query was over: up to date until the next result
        bool mSceneBoundsValid = false;       // mSceneBox holds the box of the occluders (see updateSceneBounds)
        bool mEditingOccluders = false;       // the occluder transform is edited: the occluders drawn through mOccluderPreview
        MathMatrix4f mOccluderPreview = MathMatrix4f::identity();   // from the occluders built to those the sliders give (edit mode)
        DemoConfiguration mCommittedOccluders;   // the settings the occluders were built with, when the edit began
        double mHorizontalExtent = 0.0;       // the longest side of the occluders in the horizontal plane (see computeHorizontalExtent)
        float mOccluderLift = 0.0f;           // the lift of the occluders of the lighting layout (see createLightingScene)
        GeometryAABBd mSceneBox;
    };
}

static VisilibDemoMain* demo = nullptr;

void display()
{
    ImGui_ImplOpenGL2_NewFrame();
    ImGui_ImplGLUT_NewFrame();
    demo->display();

    ImGui::NewFrame();
    ImGuiIO& io = ImGui::GetIO();
    demo->showGUI();

    ImGui::Render();
    glViewport(0, 0, (GLsizei)io.DisplaySize.x, (GLsizei)io.DisplaySize.y);
    ImGui_ImplOpenGL2_RenderDrawData(ImGui::GetDrawData());
#ifdef USE_GLUT
    glutSwapBuffers();
#endif
}

void mouse(int button, int state, int x, int y)
{
    demo->mouse(button, state, x, y);
}

void motion(int x, int y)
{
    demo->motion(x, y);
}

void reshape(int width, int height)
{
    demo->reshape(width, height);
}

void keyboard(unsigned char key, int x, int y)
{
#if 1
    ImGui_ImplGLUT_KeyboardFunc(key, x, y);

    ImGuiIO& io = ImGui::GetIO();
    if (!io.WantCaptureKeyboard)
#endif
    {
        // in walk mode the camera keys move it, instead of their commands
        if (!zprWalkKey(key, true))
            demo->keyboard(key, x, y);
    }
}

/* The releases always reach the walk camera: a key let go over the interface would otherwise stay held. */
void keyboardUp(unsigned char key, int x, int y)
{
    ImGui_ImplGLUT_KeyboardUpFunc(key, x, y);
    zprWalkKey(key, false);
}

void special(int key, int x, int y)
{
    ImGui_ImplGLUT_SpecialFunc(key, x, y);
    if (!ImGui::GetIO().WantCaptureKeyboard)
        zprWalkSpecial(key, true);
}

void specialUp(int key, int x, int y)
{
    ImGui_ImplGLUT_SpecialUpFunc(key, x, y);
    zprWalkSpecial(key, false);
}

void wheel(int button, int direction, int x, int y)
{
    ImGui_ImplGLUT_MouseWheelFunc(button, direction, x, y);
    if (!ImGui::GetIO().WantCaptureMouse)
        zprWheel(direction);
}

void animate()
{
    demo->animate();
}

void handler(int sig) {
  void *array[20];
  size_t size;

  // get void*'s for all entries on the stack
  size = backtrace(array, 20);

  // print out all the frames to stderr
  fprintf(stderr, "Error: signal %d:\n", sig);
  backtrace_symbols_fd(array, size, STDERR_FILENO);
  exit(1);
}
int main(int argc, char** argv)
{
    signal(SIGSEGV, handler);  
    signal(SIGABRT, handler);  
    demo = new VisilibDemoMain();
    // glutMainLoop does not return: the query in progress is stopped when the process exits
    atexit([]() { if (demo != nullptr) demo->stopQuery(true); });

    demo->writeHelp();

#ifdef USE_GLUT
    glutInit(&argc, argv);

    glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGB | GLUT_DEPTH);

    // the shadow and the scene modes split it in two views
    glutInitWindowSize(1400, 800);

    glutInitWindowPosition(100, 100);

    glutCreateWindow("Visilib demo");

    // Setup Dear ImGui context
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO(); (void)io;
    //io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;     // Enable Keyboard Controls

    // Setup Dear ImGui style
    //ImGui::StyleColorsDark();
    ImGui::StyleColorsClassic();

    // Setup Platform/Renderer bindings
    ImGui_ImplGLUT_Init();
    ImGui_ImplGLUT_InstallFuncs();
    ImGui_ImplOpenGL2_Init();

    glutDisplayFunc(display);

    glutKeyboardFunc(keyboard);
    glutKeyboardUpFunc(keyboardUp);
    glutSpecialFunc(special);
    glutSpecialUpFunc(specialUp);
    glutMouseWheelFunc(wheel);

    glutIdleFunc(animate);

    glutReshapeFunc(reshape);

    glutMouseFunc(mouse);

    glutMotionFunc(motion);
#endif
    if (!demo->init())
    {
        std::cout << "Error reading geometry files. Exit" << std::endl;
        return 1;
    }
#ifdef USE_GLUT
    glutMainLoop();
#else
    animate();
#endif
    delete demo;
#if 1
    ImGui_ImplOpenGL2_Shutdown();
    ImGui_ImplGLUT_Shutdown();
    ImGui::DestroyContext();
#endif
    return 0;
}

