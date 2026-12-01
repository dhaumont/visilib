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
#endif
#endif

#include <imgui.h>
#include <backends/imgui_impl_glut.h>
#include <backends/imgui_impl_opengl2.h>

#include <string>
#include <atomic>
#include <chrono>
#include <mutex>
#include <thread>
#include <iostream>
#include <fstream>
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
#include "silhouette_container_embree.h"
#include "helper_synthetic_mesh_builder.h"
#include "helper_geometry_scene_reader.h"
#include "demo_viewer_glut.h"
#include "demo_debug_visualisation_gl.h"
#include "demo_helper.h"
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
       /* The test case browser is modal: one frame asks for it, the popup then stays up
       until a case is picked or it is cancelled. */
       bool browseTestCases = false;
       std::vector<std::string> mTestCaseFiles;
       size_t mSelectedTestCase = 0;
       std::string mStatusMessage;
        
        VisilibDemoMain()
        {
            show_demo_window = false;
        }
        ~VisilibDemoMain()
        {
            stopQuery(true);
        }
        bool init()
        {
//            _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
//            _MM_SET_DENORMALS_ZERO_MODE(_MM_DENORMALS_ZERO_ON);
            readConfig("config.json");
            forceDisplay = true;
            resetView();
            return initScene(mDemoConfiguration.sceneIndex);
        }

        /* The view of the layout: the x layout looks along the diagonal with x up, the lighting layout from the
        side and a little above, with z up, so that the light is at the top and the receiver at the bottom. */
        void resetView()
        {
#ifdef USE_GLUT
            glMatrixMode(GL_MODELVIEW);
            glLoadIdentity();
            if (mDemoConfiguration.lightingLayout)
                gluLookAt(1, -1, 0.5,
                    0, 0, 0,
                    0, 0, 1);
            else
                gluLookAt(1, 1, 1,
                    0, 0, 0,
                    1, 0, 0);
            getMatrix();
#endif
        }
        bool initScene(DemoConfiguration::SCENE_TYPE s)
        {
            /* The query in progress reads the occluder set and writes to the debugger, both rebuilt here: it is
            stopped first, and waited for (it ends at the next check of its solver). */
            stopQuery(true);
            srand(0);

            delete debugger;
            debugger = new HelperVisualDebugger();

            delete meshContainer;
            meshContainer = mDemoConfiguration.lightingLayout
                ? DemoHelper::createLightingScene(mDemoConfiguration)
                : DemoHelper::createScene(s, mDemoConfiguration.globalScaling);

            delete occluderSet;
            occluderSet = DemoHelper::createOccluderSet(meshContainer);

            return true;
        }

        /* What a query reads and writes, owned by its worker thread while it runs: the interface edits its own v0,
        v1 and configuration meanwhile, and reads the outputs only once the worker is joined (see publishQuery). */
        struct QueryJob
        {
            std::vector<float> v0;
            std::vector<float> v1;
            VisibilityExactQueryConfiguration config;
            bool shadowDiscontinuities = false;
            VisibilityResult result = UNKNOWN;
            std::vector<visilib::ShadowDiscontinuityArc> arcs;
            std::vector<float> receiver;
        };

        VisibilityExactQueryConfiguration makeQueryConfiguration() const
        {
            VisibilityExactQueryConfiguration config;
            config.silhouetteOptimization = mDemoConfiguration.silhouetteOptimisation;
            config.normalization = mDemoConfiguration.normalization;
            config.optimisedRepresentativeLine = mDemoConfiguration.optimisedRepresentativeLine;
            config.lightType = mDemoConfiguration.lightType;
            config.precision = mDemoConfiguration.precisionType;
            config.solverType = mDemoConfiguration.solverType;
            config.occluderOrdering = mDemoConfiguration.occluderOrdering;
            config.largeOccluders = mDemoConfiguration.largeOccluders;
            config.detectApertureOnly = mDemoConfiguration.detectApertureOnly;
            config.tolerance = mDemoConfiguration.tolerance;
            config.confidenceValue = mDemoConfiguration.confidenceValue;
            config.enlargedReceiver = mDemoConfiguration.enlargedReceiver;
            /* The aperture is normalised by the area of the sources, and there are two of them
            now: the larger rules, so that the threshold does not tighten when the smaller
            alone is moved. */
            double areaSources = 2 * (mDemoConfiguration.scaling0 > mDemoConfiguration.scaling1
                ? mDemoConfiguration.scaling0 : mDemoConfiguration.scaling1);
            areaSources *= areaSources;
            double minimumAreAperture =  mDemoConfiguration.minimumApertureSize;
            minimumAreAperture *= minimumAreAperture;
            config.minimumNormalizedApertureSize = minimumAreAperture/ areaSources;
#if EMBREE 
            config.useEmbree = mDemoConfiguration.embree;
#endif
            return config;
        }

        /* The body of the worker thread. */
        static void runQuery(QueryJob& job, GeometryOccluderSet* occluderSet, HelperVisualDebugger* debugger)
        {
            // the default precisions are set in the thread that computes (that of MPFR is per thread)
#if ENABLE_MPFR
            MathMpfr::set_default_precision(MathArithmetic<MathMpfr>::bitsCount());
#endif
#if ENABLE_GMP
            MathGmpFloat::set_default_precision(MathArithmetic<MathGmpFloat>::bitsCount());
#endif
            const std::vector<float>& v0 = job.v0;
            const std::vector<float>& v1 = job.v1;
            if (job.shadowDiscontinuities)
            {
                job.result = visilib::computeShadowDiscontinuities(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, job.arcs, job.config, debugger);
                // the receiver the shadows were traced on: the enlarged polygon of the receiver plane, with the enlarged receiver
                visilib::computeShadowReceiver(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, job.receiver, job.config);
            }
            else
            {
                job.arcs.clear();
                job.receiver = v1;
                job.result = visilib::areVisible(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, job.config, debugger);
            }
        }

        /* Start the query of the current v0 and v1 in the worker thread. The last answer is withdrawn: what is drawn
        meanwhile is the debug data of the query as it grows. */
        void startQuery()
        {
            mJob = QueryJob();
            mJob.v0 = v0;
            mJob.v1 = v1;
            mJob.config = makeQueryConfiguration();
            mJob.shadowDiscontinuities = mDemoConfiguration.shadowDiscontinuities;

            result = UNKNOWN;
            mShadowArcs.clear();
            mDisplayedReceiver = v1;
            mInterrupted = false;

            debugger->getTimeout().clearStopRequest();
            mQueryStart = std::chrono::steady_clock::now();
            mRunning = true;
            GeometryOccluderSet* occluders = occluderSet;
            HelperVisualDebugger* myDebugger = debugger;
            mWorker = std::thread([this, occluders, myDebugger]()
            {
                runQuery(mJob, occluders, myDebugger);
                mRunning = false;
            });
        }

        /* Join a finished worker and show its answer. */
        void publishQuery()
        {
            if (!mWorker.joinable() || mRunning)
                return;
            mWorker.join();
            result = mJob.result;
            mShadowArcs = mJob.arcs;
            mDisplayedReceiver = mJob.receiver;
            mInterrupted = debugger->getTimeout().isStopRequested();
            if (mJob.shadowDiscontinuities)
                std::cout << "Shadow discontinuities: " << mShadowArcs.size() << " arcs" << std::endl;
            if (mInterrupted)
                std::cout << "Query interrupted" << std::endl;
        }

        /* Ask the query in progress to stop at the next check of its solver; with wait, until it has, and publish
        what it answered (FAILURE when it was cut short). */
        void stopQuery(bool wait)
        {
            if (!mWorker.joinable())
                return;
            debugger->getTimeout().requestStop();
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

        double getQueryElapsed() const
        {
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - mQueryStart).count();
        }

        void animate()
        {
            publishQuery();

            /* The animation moves the light once the query of its last position is answered: each step is computed
            in full, as when the query ran in this thread, but the interface is not frozen meanwhile. */
            if (animated && !isQueryRunning())
            {
                if (mDemoConfiguration.lightingLayout)
                {
                    // the light turns about the vertical axis, at its height and its distance to the axis
                    mDemoConfiguration.sourceTheta += 0.005f;
                    if (mDemoConfiguration.sourceTheta > 2.0f * (float)M_PI)
                        mDemoConfiguration.sourceTheta -= 2.0f * (float)M_PI;
                }
                else
                {
                    mDemoConfiguration.phi += 0.005f;
                    mDemoConfiguration.eta += 0.001f;
                }
                forceDisplay = true;
            }

            /* A change while a query runs stops it; the new query starts once the worker is done (a later frame),
            with the settings as they are then. */
            if (forceDisplay && isQueryRunning())
            {
                debugger->getTimeout().requestStop();
            }
            else if (forceDisplay)
            {
                if (mDemoConfiguration.lightingLayout)
                {
                    DemoHelper::generateLightingQuery(mDemoConfiguration, v0, v1);
                }
                else
                {
                    DemoHelper::generatePolygon(v0, mDemoConfiguration.vertexCount0, mDemoConfiguration.scaling0, mDemoConfiguration.phi - (float)M_PI, mDemoConfiguration.globalScaling);
                    DemoHelper::generatePolygon(v1, mDemoConfiguration.vertexCount1, mDemoConfiguration.scaling1, mDemoConfiguration.phi, mDemoConfiguration.globalScaling);
                }

                startQuery();

                forceDisplay = false;
            }
#ifdef USE_GLUT
            glutPostRedisplay();
#endif
        }

        void writeConfig(const std::string & filename)
        {
            mDemoConfiguration.writeConfig(filename);
        }

        void readConfig(const std::string & filename)
        {
            mDemoConfiguration.readConfig(filename);
        }

        void setStatus(const std::string& message)
        {
            mStatusMessage = message;
            std::cout << message << std::endl;
        }

        /* One file per configuration, in the test case folder, named after what it holds.
        An existing file is never overwritten, which is what lets the folder be curated by
        hand without the demo quietly rewriting part of it. */
        void saveTestCase()
        {
            std::string message;
            mDemoConfiguration.writeTestCase(DemoHelper::testCaseFolder(), message);
            setStatus(message);
        }

        void openTestCase(const std::string& filename)
        {
            readConfig(DemoHelper::testCaseFolder() + "/" + filename);
            resetView();
            initScene(mDemoConfiguration.sceneIndex);
            setStatus("loaded " + filename);
            forceDisplay = true;
        }

        /* The size and vertex count of the two query polygons of the x layout. */
        void drawQueryControls()
        {
            forceDisplay |= ImGui::RadioButton("Edit S", &active_source, 0);
            forceDisplay |= ImGui::RadioButton("Edit R", &active_source, 1);
            forceDisplay |= ImGui::RadioButton("Edit R & S", &active_source, 2);

            int vertexCount0 = mDemoConfiguration.vertexCount0;
            int vertexCount1 = mDemoConfiguration.vertexCount1;
            int vertexCount2 = mDemoConfiguration.vertexCount1;

            float scaling0 = mDemoConfiguration.scaling0;
            float scaling1 = mDemoConfiguration.scaling1;
            float scaling2 = mDemoConfiguration.scaling1;

            if (active_source == 0)
            {
                forceDisplay |= ImGui::SliderInt("Vertices S", &vertexCount0, 1, 12);
                forceDisplay |= ImGui::SliderFloat("Size S", &scaling0, 0.01, 1.0);
                mDemoConfiguration.vertexCount0 = vertexCount0;
                mDemoConfiguration.scaling0 = scaling0;
            }
            else if (active_source == 1)
            {
                forceDisplay |= ImGui::SliderInt("Vertices R", &vertexCount1, 1, 12);
                forceDisplay |= ImGui::SliderFloat("Size R", &scaling1, 0.01, 1.0);
                mDemoConfiguration.vertexCount1 = vertexCount1;
                mDemoConfiguration.scaling1 = scaling1;
            }
            else if (active_source == 2)
            {
                forceDisplay |= ImGui::SliderInt("Vertices R & S", &vertexCount2, 1, 12);
                forceDisplay |= ImGui::SliderFloat("Size R & S", &scaling2, 0.01, 1.0);
                mDemoConfiguration.vertexCount0 = vertexCount2;
                mDemoConfiguration.vertexCount1 = vertexCount2;
                mDemoConfiguration.scaling0 = scaling2;
                mDemoConfiguration.scaling1 = scaling2;
            }
        }

        /* The lighting layout: the source on its sphere, the horizontal receiver, the occluders. A change of the
        occluders rebuilds the scene and its occluder set. */
        void drawLightingControls()
        {
            DemoConfiguration& c = mDemoConfiguration;
            const float twoPi = 2.0f * (float)M_PI;

            forceDisplay |= ImGui::RadioButton("Source", &active_source, 0); ImGui::SameLine();
            forceDisplay |= ImGui::RadioButton("Receiver", &active_source, 1); ImGui::SameLine();
            forceDisplay |= ImGui::RadioButton("Occluders", &active_source, 2);

            if (active_source == 0)
            {
                int vertexCount = int(c.vertexCount0);
                forceDisplay |= ImGui::SliderInt("Vertices", &vertexCount, 1, 12);
                c.vertexCount0 = size_t(vertexCount);
                forceDisplay |= ImGui::SliderFloat("Size", &c.scaling0, 0.01f, 1.0f);
                forceDisplay |= ImGui::SliderFloat("Theta", &c.sourceTheta, 0.0f, twoPi);
                forceDisplay |= ImGui::SliderFloat("Phi", &c.sourcePhi, 0.0f, (float)M_PI);
                forceDisplay |= ImGui::SliderFloat("Radius", &c.sourceRadius, 0.2f, 3.0f);
            }
            else if (active_source == 1)
            {
                int vertexCount = int(c.vertexCount1);
                forceDisplay |= ImGui::SliderInt("Vertices", &vertexCount, 1, 12);
                c.vertexCount1 = size_t(vertexCount);
                forceDisplay |= ImGui::SliderFloat("Size", &c.scaling1, 0.01f, 1.0f);
                forceDisplay |= ImGui::SliderFloat("Rotation", &c.receiverRotation, 0.0f, twoPi);
                forceDisplay |= ImGui::SliderFloat("Height", &c.receiverHeight, -3.0f, 0.0f);
            }
            else
            {
                bool changed = false;
                changed |= ImGui::SliderFloat("Size", &c.occluderScaling, 0.1f, 3.0f);
                changed |= ImGui::SliderFloat("Rotation X", &c.occluderRotationX, -(float)M_PI, (float)M_PI);
                changed |= ImGui::SliderFloat("Rotation Y", &c.occluderRotationY, -(float)M_PI, (float)M_PI);
                changed |= ImGui::SliderFloat("Rotation Z", &c.occluderRotationZ, -(float)M_PI, (float)M_PI);
                if (changed)
                {
                    initScene(c.sceneIndex);
                    forceDisplay = true;
                }
            }
        }

        void drawTestCaseBrowser()
        {
            if (browseTestCases)
            {
                mTestCaseFiles = DemoHelper::listTestCaseFiles(DemoHelper::testCaseFolder());
                if (mSelectedTestCase >= mTestCaseFiles.size())
                    mSelectedTestCase = 0;

                ImGui::OpenPopup("Test cases");
                browseTestCases = false;
            }

            if (ImGui::BeginPopupModal("Test cases", NULL, ImGuiWindowFlags_AlwaysAutoResize))
            {
                ImGui::Text("test cases in %s", DemoHelper::testCaseFolder().c_str());

                size_t opened = static_cast<size_t>(-1);

                if (mTestCaseFiles.empty())
                {
                    ImGui::Text("(none yet: 'write config' stores the current settings here)");
                }
                else if (ImGui::BeginListBox("##cases", ImVec2(640, 300)))
                {
                    for (size_t i = 0; i < mTestCaseFiles.size(); ++i)
                    {
                        if (ImGui::Selectable(mTestCaseFiles[i].c_str(), mSelectedTestCase == i))
                            mSelectedTestCase = i;

                        if (mSelectedTestCase == i)
                            ImGui::SetItemDefaultFocus();

                        if (ImGui::IsItemHovered() && ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left))
                            opened = i;
                    }
                    ImGui::EndListBox();
                }

                const bool hasSelection = mSelectedTestCase < mTestCaseFiles.size();
                ImGui::BeginDisabled(!hasSelection);
                if (ImGui::Button("Open"))
                    opened = mSelectedTestCase;
                ImGui::EndDisabled();

                ImGui::SameLine();
                if (ImGui::Button("Cancel"))
                    ImGui::CloseCurrentPopup();

                if (ImGui::IsKeyPressed(ImGuiKey_Escape))
                    ImGui::CloseCurrentPopup();

                if (opened != static_cast<size_t>(-1))
                {
                    openTestCase(mTestCaseFiles[opened]);
                    ImGui::CloseCurrentPopup();
                }

                ImGui::EndPopup();
            }
        }
        
        void showGUI()
        {
           if (show_demo_window)
            {
                ImGui::ShowDemoWindow(&show_demo_window);
            }

            if (ImGui::BeginMainMenuBar()) {
                if (ImGui::BeginMenu("File")) {
                    if (ImGui::MenuItem("Open...", NULL, false, true)) {
                        readConfig("config.json");
                        initScene(mDemoConfiguration.sceneIndex);
                        forceDisplay = true;
                    }
                    if (ImGui::MenuItem("Save...", NULL, false, true)) {
                        writeConfig("config.json");
                    }
                    if (ImGui::MenuItem("Quit", NULL, false, true)) {
                        exit(0);
                    }
                  
                    ImGui::EndMenu();
                }
                ImGui::EndMainMenuBar();
            }

           

            {
                ImGui::Begin("Visilib 1.0. Demo application");

                forceDisplay |= ImGui::Checkbox("silhouette optimisation", &mDemoConfiguration.silhouetteOptimisation);
                {
                    const char* normalization_items[] = { "None", "Hypersphere", "Chart" };
                    int normalization = int(mDemoConfiguration.normalization);
                    if (ImGui::Combo("Normalization", &normalization, normalization_items, IM_ARRAYSIZE(normalization_items)))
                    {
                        mDemoConfiguration.normalization = NormalizationType(normalization);
                        forceDisplay = true;
                    }
                }
                {
                    const char* light_items[] = { "Area", "Directional", "Point" };
                    int light = int(mDemoConfiguration.lightType);
                    if (ImGui::Combo("Light", &light, light_items, IM_ARRAYSIZE(light_items)))
                    {
                        mDemoConfiguration.lightType = VisibilityExactQueryConfiguration::LightType(light);
                        forceDisplay = true;
                    }
                }
                forceDisplay |= ImGui::Checkbox("shadow discontinuities", &mDemoConfiguration.shadowDiscontinuities);
                if (mDemoConfiguration.shadowDiscontinuities)
                {
                    forceDisplay |= ImGui::Checkbox("enlarged receiver", &mDemoConfiguration.enlargedReceiver);
                }
                forceDisplay |= ImGui::Checkbox("optimised representative line", &mDemoConfiguration.optimisedRepresentativeLine);

                const char* solver_type[] = { "Aperture", "Sequential", "MontCarlo" };
               
                int solverType = mDemoConfiguration.solverType;
                forceDisplay |= ImGui::Combo("Solver type", &solverType, solver_type, IM_ARRAYSIZE(solver_type));
                mDemoConfiguration.solverType = (VisibilityExactQueryConfiguration::SolverType)solverType;

                // the order the sequential solver subtracts the occluders and their faces in
                const char* ordering_items[] = { "Geometry id", "Closest to the light", "Closest to the beam axis", "Largest apparent size", "Random" };
                int ordering = int(mDemoConfiguration.occluderOrdering);
                forceDisplay |= ImGui::Combo("Occluder ordering", &ordering, ordering_items, IM_ARRAYSIZE(ordering_items));
                mDemoConfiguration.occluderOrdering = (VisibilityExactQueryConfiguration::OccluderOrderingType)ordering;
                forceDisplay |= ImGui::Checkbox("large occluders", &mDemoConfiguration.largeOccluders);
#if EMBREE
                if (ImGui::Checkbox("embree ray tracing", mDemoConfiguration.embree)) {
                    initScene(mDemoConfiguration.sceneIndex);
                    forceDisplay = true;
                }
#endif
                //forceDisplay |= ImGui::Checkbox("representative line sampling strategy", &mDemoConfiguration.representativeLineSampling);
                forceDisplay |= ImGui::Checkbox("detect aperture only", &mDemoConfiguration.detectApertureOnly);

            
                const char* precision_items[] = { 
                    "FLOAT",     
                    "DOUBLE"  
            #ifdef ENABLE_LEDA
                    , "LEDA_REAL" 
        #endif
        #ifdef ENABLE_GMP
                    , "GMP_FLOAT"    
                    , "GMP_RATIONAL"
        #endif
        #ifdef ENABLE_MPFR
                    , "MPFR"
        #endif
        #if defined(ENABLE_GMP)
                    , "LAZY_RATIONAL"
        #endif
                };
                int precisionType = mDemoConfiguration.precisionType;
                forceDisplay |= ImGui::Combo("Precision", &precisionType, precision_items, IM_ARRAYSIZE(precision_items));
                mDemoConfiguration.precisionType = (VisibilityExactQueryConfiguration::PrecisionType)precisionType;

                ImGui::SameLine();
                ImGui::Text(DemoConfiguration::toStr(mDemoConfiguration.precisionType).c_str()); // validate that the enum and the string list match up...

            
                ImGui::Text("%i", mDemoConfiguration.sceneIndex);
                ImGui::SameLine();
                const char* scene_items[] = { 
                     "SINGLE_TRIANGLE_01",
                    "SINGLE_TRIANGLE_02",
                    "SINGLE_TRIANGLE_03",
                    "SINGLE_TRIANGLE_04",
                    "SLOT_OFF_AXIS_01",
                    "SLOT_OFF_AXIS_02",
                    "SLOT_OFF_AXIS_03",
                    "SLOT_OFF_AXIS_04",
                    "SLOT_OFF_AXIS_05",
                    "SLOT_ON_AXIS_01",
                    "SPHERE_WITH_HOLES",
                    "REGULAR_GRID",
                    "NOISY_SPHERE",
                    "SIMPLE_CUBE",
                    "NOISY_CUBE",
                    "CUBES_AND_GRID",
                    "CUBES_AND_GRID_100",
                    "DEGENERATE_FAN_PLATE",
                    "DEGENERATE_HAIRLINE_SLOT",
                    "DEGENERATE_ALIGNED_STACK",
                    "DEGENERATE_REGULUS_FRAME",
                    "DEGENERATE_CUBE_ON_GRID",
                    "DEGENERATE_TRIANGLE_FAN_DISK",
                    "DEGENERATE_CUBE_GRID",
                    "DEGENERATE_CRACKED_CUBES",
                    "DEGENERATE_OCCLUSION_FUSION",
                    "DEGENERATE_SPIKE",
                    "DEGENERATE_SPIRAL",
                    "DEGENERATE_OCCLUSION_FUSION_BLOCKED",
                    "MODEL_ABACUS",
                    "MODEL_BIRCH01",
                    "MODEL_CAVATAP2",
                    "MODEL_CENTERPLANT",
                    "MODEL_CENTERPLANT3",
                    "MODEL_CERCLE",
                    "MODEL_CHAINLNK",
                    "MODEL_CONE",
                    "MODEL_DNA",
                    "MODEL_GLASSES",
                    "MODEL_HAND",
                    "MODEL_SMALL",
                    "MODEL_SPHERE_WITH_HOLES",
                    "MODEL_SPHERE_WITH_HOLES2",
                    "MODEL_TENNIS_RACKET",
                    "DEGENERATE_FOUR_PILLARS",
                    "DEGENERATE_COMMON_TRANSVERSAL",
                    "DEGENERATE_DIAGONAL_CUBES",
                    "DEGENERATE_COPLANAR_CHECKERBOARD",
                    "DEGENERATE_LIGHT_ON_EDGE_LINE",
                    "DEGENERATE_HOMOTHETIC_CUBES",
                    "DEGENERATE_EXACT_REGULUS"
                };
                int sceneIndex = mDemoConfiguration.sceneIndex;
                if (ImGui::Combo("Scene", &sceneIndex, scene_items, IM_ARRAYSIZE(scene_items)))
                {
                    mDemoConfiguration.sceneIndex = DemoConfiguration::SCENE_TYPE(sceneIndex);
                    initScene(mDemoConfiguration.sceneIndex);
                    forceDisplay = true;
                }
               
                if (ImGui::Checkbox("lighting layout", &mDemoConfiguration.lightingLayout))
                {
                    resetView();
                    initScene(mDemoConfiguration.sceneIndex);
                    forceDisplay = true;
                }

                if (mDemoConfiguration.lightingLayout)
                {
                    drawLightingControls();
                }
                else
                {
                    drawQueryControls();
                }

                ImGui::Text("adjust global scaling %i%%", (int)round(mDemoConfiguration.globalScaling * 100.0f)); ImGui::SameLine();
                if (ImGui::Button("+")) {
                    mDemoConfiguration.globalScaling *= 2;
                    forceDisplay = true;
                    setViewPortScaling(mDemoConfiguration.globalScaling);
                    initScene(mDemoConfiguration.sceneIndex);
                }
                ImGui::SameLine();
                if (ImGui::Button("-")) {
                    mDemoConfiguration.globalScaling /= 2;
                    forceDisplay = true;
                    setViewPortScaling(mDemoConfiguration.globalScaling);
                    initScene(mDemoConfiguration.sceneIndex);
                }

                if (ImGui::CollapsingHeader("Display", ImGuiTreeNodeFlags_DefaultOpen))
                {
                    ImGui::Checkbox("scene", &mDisplayOptions.scene);
                    ImGui::Checkbox("removed edges", &mDisplayOptions.removedEdges);
                    ImGui::Checkbox("removed triangles", &mDisplayOptions.removedTriangles);
                    ImGui::Checkbox("stabbing lines", &mDisplayOptions.stabbingLines);
                    ImGui::Checkbox("extremal stabbing lines", &mDisplayOptions.extremalStabbingLines);
                    ImGui::Checkbox("sampling lines", &mDisplayOptions.samplingLines);
                    ImGui::Checkbox("show shadow discontinuities", &mDisplayOptions.shadowDiscontinuities);
                    if (mDisplayOptions.shadowDiscontinuities)
                    {
                        // the number of arcs of each kind, those of a directional or a point light counted as VE
                        size_t eee = 0, ve = 0, internal = 0;
                        for (const visilib::ShadowDiscontinuityArc& arc : mShadowArcs)
                        {
                            (arc.mEvent == visilib::ShadowDiscontinuityArc::EEE ? eee : ve)++;
                            internal += arc.mContainment == visilib::ShadowDiscontinuityArc::INTERNAL ? 1 : 0;
                        }
                        ImGui::Indent();
                        const std::string eeeLabel = "EEE (" + std::to_string(eee) + ")";
                        const std::string veLabel = "VE (" + std::to_string(ve) + ")";
                        const std::string internalLabel = "internal, EEE and VE (" + std::to_string(internal) + ")";
                        ImGui::Checkbox(eeeLabel.c_str(), &mDisplayOptions.shadowEEE);
                        ImGui::Checkbox(veLabel.c_str(), &mDisplayOptions.shadowVE);
                        ImGui::Checkbox(internalLabel.c_str(), &mDisplayOptions.shadowInternal);
                        ImGui::Unindent();
                    }
                    ImGui::Checkbox("apertures", &mDisplayOptions.apertures);
                    ImGui::Checkbox("cull source back faces", &mDisplayOptions.cullSourceBackFaces);
                }

                if (ImGui::Button("step")) {
                //    step = true;
                    animated = false;
                    forceDisplay = true;
                }
                ImGui::SameLine();
                forceDisplay |= ImGui::Checkbox("animation", &animated);

                if (ImGui::Button("write config")) {
                    saveTestCase();
                }
                ImGui::SameLine();
                if (ImGui::Button("open config")) {
                    browseTestCases = true;
                }
                drawTestCaseBrowser();

                if (isQueryRunning())
                {
                    ImGui::Text("computing... %.1f s", getQueryElapsed());
                    ImGui::SameLine();
                    if (ImGui::Button("Interrupt"))
                    {
                        // the animation stops too, or it would start the next query at once
                        animated = false;
                        stopQuery(false);
                    }
                }
                else if (mInterrupted)
                {
                    ImGui::Text("interrupted");
                    ImGui::SameLine();
                    if (ImGui::Button("recompute"))
                    {
                        // the same query again, from the start, with the settings as they are now
                        forceDisplay = true;
                    }
                }

                if (!mStatusMessage.empty())
                    ImGui::Text("%s", mStatusMessage.c_str());

                ImGui::Text("Application average %.3f ms/frame (%.1f FPS)", 1000.0f / ImGui::GetIO().Framerate, ImGui::GetIO().Framerate);
                ImGui::End();
            }

            {
                ImGui::Begin("Output");
               // ImGui::Text(output.c_str());
                ImGui::End();
            }

            { 
                std::map<std::string, double> timings = debugger->getTimings();
                std::map<std::string, int> counters = debugger->getCounters();
                std::map<std::string, double> measures = debugger->getMeasures();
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
            if (mDemoConfiguration.lightType == VisibilityExactQueryConfiguration::POINT_LIGHT && v0.size() > 3)
            {
                const size_t count = v0.size() / 3;
                source.assign(3, 0.0f);
                for (size_t i = 0; i < v0.size(); i++)
                {
                    source[i % 3] += v0[i] / float(count);
                }
            }
            // the worker adds to the debug data as it goes: it is read under its lock
            std::lock_guard<std::mutex> myLock(debugger->getMutex());
            DemoDebugVisualisationGl::display(debugger, *meshContainer, source, mDisplayedReceiver.empty() ? v1 : mDisplayedReceiver, result, mDisplayOptions, mDemoConfiguration.minimumApertureSize * mDemoConfiguration.globalScaling, mShadowArcs);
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
            std::cout << "  f: enable/disable detect aperture only" << std::endl;

            std::cout << "  a: enable/disable aggressive" << std::endl;

            std::cout << "  n: cycle the Plucker normalization (none, hypersphere, chart)" << std::endl;

            std::cout << "  r: enable/disable the optimised representative line" << std::endl;
            
            std::cout << "  x: change scene " << std::endl;
            std::cout << "  +/-: increase/decrease scaling of query polygons" << std::endl;
            std::cout << "  1/2: increase/decrease number of vertices of query polygons" << std::endl;
            std::cout << "  /-*: increase/decrease global scaling" << std::endl;
            std::cout << "  [/]: increase/decrease scaling" << std::endl;

            std::cout << "  w: write config | store the settings in the test case folder, refusing to overwrite" << std::endl;
            std::cout << "  o: open config | pick one of the files of the test case folder" << std::endl;

            std::cout << "  space: start/pause animation" << std::endl;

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
                initScene(mDemoConfiguration.sceneIndex);

                break;

            case '/':
                mDemoConfiguration.globalScaling /= 2;

                forceDisplay = true;
                setViewPortScaling(mDemoConfiguration.globalScaling);
                initScene(mDemoConfiguration.sceneIndex);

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
                mDemoConfiguration.lightType = VisibilityExactQueryConfiguration::LightType((int(mDemoConfiguration.lightType) + 1) % int(VisibilityExactQueryConfiguration::LIGHT_TYPE_COUNT));
                displaySettings();
                forceDisplay = true;
                break;
            case 'a':
                current = static_cast<int>(mDemoConfiguration.solverType);
                current++;
                if (current >= static_cast<int>(VisibilityExactQueryConfiguration::SOLVER_COUNT)) current = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
                mDemoConfiguration.solverType = static_cast<VisibilityExactQueryConfiguration::SolverType>(current);
                displaySettings();
                forceDisplay = true;
               break;
            case 'f':
                mDemoConfiguration.detectApertureOnly = !mDemoConfiguration.detectApertureOnly;
                forceDisplay = true;

                break;

            case '0': mDemoConfiguration.sceneIndex = DemoConfiguration::SINGLE_TRIANGLE_01; forceDisplay = true; initScene(mDemoConfiguration.sceneIndex); break;
            case '1': mDemoConfiguration.sceneIndex = DemoConfiguration::SINGLE_TRIANGLE_02; forceDisplay = true;  initScene(mDemoConfiguration.sceneIndex);break;
            case '2': mDemoConfiguration.sceneIndex = DemoConfiguration::SINGLE_TRIANGLE_03; forceDisplay = true;  initScene(mDemoConfiguration.sceneIndex);break;
            case '3': mDemoConfiguration.sceneIndex = DemoConfiguration::SINGLE_TRIANGLE_04; forceDisplay = true; initScene(mDemoConfiguration.sceneIndex); break;
            case '4': mDemoConfiguration.sceneIndex = DemoConfiguration::SLOT_OFF_AXIS_05; forceDisplay = true; initScene(mDemoConfiguration.sceneIndex); break;
            case '5': mDemoConfiguration.sceneIndex = DemoConfiguration::SLOT_ON_AXIS_01; forceDisplay = true;  initScene(mDemoConfiguration.sceneIndex);break;
            case '6': mDemoConfiguration.sceneIndex = DemoConfiguration::SPHERE_WITH_HOLES; forceDisplay = true; initScene(mDemoConfiguration.sceneIndex); break;
            case '7': mDemoConfiguration.sceneIndex = DemoConfiguration::NOISY_SPHERE; forceDisplay = true; initScene(mDemoConfiguration.sceneIndex); break;
            case '8': mDemoConfiguration.sceneIndex = DemoConfiguration::SIMPLE_CUBE; forceDisplay = true; initScene(mDemoConfiguration.sceneIndex); break;
            case '9': mDemoConfiguration.sceneIndex = DemoConfiguration::NOISY_CUBE; forceDisplay = true; initScene(mDemoConfiguration.sceneIndex); break;

            case 'e':
                current = static_cast<int>(mDemoConfiguration.precisionType);
                current++;
                if (current >= static_cast<int>(VisibilityExactQueryConfiguration::PRECISION_COUNT)) current = VisibilityExactQueryConfiguration::FLOAT;
                mDemoConfiguration.precisionType = static_cast<VisibilityExactQueryConfiguration::PrecisionType>(current);
                displaySettings();
                forceDisplay = true;
                break;
#if EMBREE
            case 'g':
                mDemoConfiguration.embree = !mDemoConfiguration.embree;

                initScene(mDemoConfiguration.sceneIndex);
                forceDisplay = true;

                break;
#endif

            case 'w':
                saveTestCase();
                break;

            case 'o':
                /* The browser is drawn by the interface, which owns the popup state. */
                browseTestCases = true;
                forceDisplay = true;
                break;

            case 'n':
                mDemoConfiguration.normalization = NormalizationType((int(mDemoConfiguration.normalization) + 1) % 3);

                forceDisplay = true;
                break;

            case 'r':
                mDemoConfiguration.optimisedRepresentativeLine = !mDemoConfiguration.optimisedRepresentativeLine;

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
        HelperTriangleMeshContainer* meshContainer = nullptr;
        HelperVisualDebugger* debugger = nullptr;
        VisibilityResult result = UNKNOWN;
        std::vector<visilib::ShadowDiscontinuityArc> mShadowArcs; // the shadow discontinuities of the last query, drawn by kind
        std::vector<float> mDisplayedReceiver; // the receiver of the last query: v1, or the enlarged receiver

        std::thread mWorker;                  // the thread of the query in progress, joinable until published
        std::atomic<bool> mRunning{ false };  // whether the worker is still computing
        QueryJob mJob;                        // the inputs and outputs of the worker
        bool mInterrupted = false;            // whether the last query was stopped before it answered
        std::chrono::steady_clock::time_point mQueryStart; // when the query in progress started

        DemoConfiguration mDemoConfiguration;
        bool forceDisplay = true;
        bool animated = false;
        DemoDisplayOptions mDisplayOptions;
        int active_source = 0;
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

void keyboard(unsigned char key, int x, int y)
{
#if 1
    ImGui_ImplGLUT_KeyboardFunc(key, x, y);

    ImGuiIO& io = ImGui::GetIO();
    if (!io.WantCaptureKeyboard)
#endif
    {
        demo->keyboard(key, x, y);
    }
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

    glutInitWindowSize(800, 800);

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

    glutIdleFunc(animate);

    glutReshapeFunc(zprReshape);

    glutMouseFunc(zprMouse);

    glutMotionFunc(zprMotion);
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

