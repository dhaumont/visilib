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

#include <vector>
#include "visilib.h"
#include "helper_triangle_mesh_container.h"

namespace visilibDemo
{
    struct DemoConfiguration
    {
        enum SCENE_TYPE
        {
            SINGLE_TRIANGLE_01,
            SINGLE_TRIANGLE_02,
            SINGLE_TRIANGLE_03,
            SINGLE_TRIANGLE_04,
            SLOT_OFF_AXIS_01,
            SLOT_OFF_AXIS_02,
            SLOT_OFF_AXIS_03,
            SLOT_OFF_AXIS_04,
            SLOT_OFF_AXIS_05,
            SLOT_ON_AXIS_01,
            SPHERE_WITH_HOLES,
            REGULAR_GRID,
            NOISY_SPHERE,
            SIMPLE_CUBE,
            NOISY_CUBE,
            CUBES_AND_GRID,
            CUBES_AND_GRID_100,

            /* The aligned geometries the degenerate suite runs. Each one puts a splitting
            hyperplane close to a facet the polytope already has, which is where the exact
            search stops being able to tell two answers apart: see the comment of the matching
            branch of DemoHelper::createScene for what is aligned with what. */
            DEGENERATE_FAN_PLATE,
            DEGENERATE_HAIRLINE_SLOT,
            DEGENERATE_ALIGNED_STACK,
            DEGENERATE_REGULUS_FRAME,
            DEGENERATE_CUBE_ON_GRID,
            DEGENERATE_TRIANGLE_FAN_DISK,
            DEGENERATE_CUBE_GRID,
            DEGENERATE_CRACKED_CUBES,
            DEGENERATE_OCCLUSION_FUSION,
            DEGENERATE_SPIKE,
            DEGENERATE_SPIRAL,
            DEGENERATE_OCCLUSION_FUSION_BLOCKED,

            /* The models shipped in demo/data, the suite SolverModelTests runs. Each one is read as
            it stands and brought to the unit box, so that the blocker between the two query polygons
            is of one size whatever units the file itself uses. Same order as the names of
            DemoConfiguration::sceneName, the files of DemoConfiguration::modelName, and the Scene
            combo of the interface. */
            MODEL_ABACUS,
            MODEL_BIRCH01,
            MODEL_CAVATAP2,
            MODEL_CENTERPLANT,
            MODEL_CENTERPLANT3,
            MODEL_CERCLE,
            MODEL_CHAINLNK,
            MODEL_CONE,
            MODEL_DNA,
            MODEL_GLASSES,
            MODEL_HAND,
            MODEL_SMALL,
            MODEL_SPHERE_WITH_HOLES,
            MODEL_SPHERE_WITH_HOLES2,
            MODEL_TENNIS_RACKET,

            /* Exact degeneracies made by the relative position of simple objects that do not touch
            and are not degenerate themselves: the alignment holds to the float rounding, not to a few
            thousandths as the DEGENERATE_ scenes above. They come after the models because the case
            files store the scene as its index. See the matching branches of DemoHelper::createScene. */
            DEGENERATE_FOUR_PILLARS,
            DEGENERATE_COMMON_TRANSVERSAL,
            DEGENERATE_DIAGONAL_CUBES,
            DEGENERATE_COPLANAR_CHECKERBOARD,
            DEGENERATE_LIGHT_ON_EDGE_LINE,
            DEGENERATE_HOMOTHETIC_CUBES,
            DEGENERATE_EXACT_REGULUS,
            COUNT
        };

        std::string getStatusString(bool enable)
        {
            return enable ? "ON" : "OFF";
        }
        size_t vertexCount0 = 3;
        size_t vertexCount1 = 3;
        bool silhouetteOptimisation = true;
        VisibilityExactQueryConfiguration::PrecisionType precisionType = VisibilityExactQueryConfiguration::DOUBLE;
        bool detectApertureOnly = false;
        NormalizationType normalization = NO_NORMALIZATION;
        VisibilityExactQueryConfiguration::OccluderOrderingType occluderOrdering = VisibilityExactQueryConfiguration::GEOMETRY_ID_ORDERING; // the sequential solver
        bool largeOccluders = false; // the sequential solver: the occluders hiding the most silhouette edges first

        static const char* normalizationName(NormalizationType aType)
        {
            switch (aType)
            {
            case HYPERSPHERE_NORMALIZATION: return "HYPERSPHERE";
            case CHART_NORMALIZATION: return "CHART";
            default: return "NONE";
            }
        }
        /* The light. The directional light: the rays all run parallel to the line joining
        the centers of the two query polygons, and the solver works on the screen of that
        family rather than the full six dimensional space. The point light: the rays all
        leave the center of the first polygon, and the solver works on the screen of their
        pencil. It is a light of the configuration, not of the scene: the same walls, the
        same squares, and the query answers for the sun or the bulb instead of the lamp. */
        VisibilityExactQueryConfiguration::LightType lightType = VisibilityExactQueryConfiguration::AREA_LIGHT;

        static const char* lightName(VisibilityExactQueryConfiguration::LightType aType)
        {
            switch (aType)
            {
            case VisibilityExactQueryConfiguration::DIRECTIONAL_LIGHT: return "DIRECTIONAL";
            case VisibilityExactQueryConfiguration::POINT_LIGHT: return "POINT";
            default: return "AREA";
            }
        }
        /* Trace the shadow discontinuities of the light (the first source) on the receiver (the second one), and
        whether on the whole plane of the receiver. Interface switches only, not part of a test case file. */
        bool shadowDiscontinuities = false;
        bool enlargedReceiver = false;
        /* Which of the two procedures finds the representative line of a cell. It is deliberately not part of a
        test case file, and so not in its name either: it is there to be switched in the interface and watched,
        not to be pinned down as the data of a case. The tests run the optimised one, which the library default
        already is. */
        bool optimisedRepresentativeLine = true;
        /* The size of each query polygon, S then R, in the order of the vertex
        counts. The interface edits them independently, as it does the counts; a
        case file written before the split carries one "scaling" for both. */
        float scaling0 = 0.1f;
        float scaling1 = 0.1f;
        float phi = 0;
        float eta = 0;
        DemoConfiguration::SCENE_TYPE sceneIndex = DemoConfiguration::SINGLE_TRIANGLE_01;

        /* The lighting layout: the scene stands on the vertical axis z, instead of the x axis of the test cases.
        The source (the light) is above, on the sphere of radius sourceRadius centred on the origin, at the polar
        angle sourcePhi from +z and the azimuth sourceTheta, tangent to the sphere. The occluders are in the middle,
        centred on the origin. The receiver is below, horizontal, centred on the axis at the height receiverHeight.
        The lengths are in units of globalScaling, as in the x layout. phi and eta play no part in it. See
        DemoHelper::generateLightingQuery and DemoHelper::createLightingScene. */
        bool lightingLayout = false;
        float sourceTheta = 0;
        float sourcePhi = 0.5f;
        float sourceRadius = 1;
        float receiverRotation = 0;
        float receiverHeight = -1;
        float occluderRotationX = 0;
        float occluderRotationY = 0;
        float occluderRotationZ = 0;
        float occluderScaling = 1;
        float globalScaling = 1;
        double tolerance = -1;
        double minimumApertureSize = 0.01;
        double confidenceValue = 0.99;
        VisibilityExactQueryConfiguration::SolverType solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
        bool exactArithmetic = false;

        /* What the solver consistency test expects the solvers to answer, "VISIBLE" or
        "HIDDEN", empty when the case carries no expectation. Test data living with the
        configuration it pins: the result of a hand check travels with the case file into
        the test, instead of a table that has to be kept in sync with the folder. */
        std::string expected;
#if EMBREE
        bool embree = false;
#endif
        void displaySettings();
        void readConfig(const std::string& filename);
        void writeConfig(const std::string& filename);

        /* The settings as a JSON document, without touching the disk. */
        std::string jsonString() const;

        /* The name these settings give themselves: the scene and every parameter that
        changes what is computed, so that two different setups never land on the same
        file. Used for the test case files. */
        std::string caseFileName() const;

        /* Stores the settings in the test case folder under caseFileName(). Never
        overwrites: a file of that name already holds these settings, or it was edited
        since and must not be destroyed. The reason ends up in message. */
        bool writeTestCase(const std::string& folder, std::string& message) const;

        static const char* sceneName(SCENE_TYPE scene);

        /* The file of a MODEL_* scene in the data folder, empty for every other scene. */
        static const char* modelName(SCENE_TYPE scene);

        void displaySummary();
        static const std::string toStr(VisibilityExactQueryConfiguration::PrecisionType p);
        static const std::string toStr(VisibilityExactQueryConfiguration::SolverType p);
        static const std::string toStr(visilib::VisibilityResult result);
        static visilib::VisibilityResult resultFromName(const std::string& name);
    };

    class DemoHelper
    {
    public:
        static void generatePolygon(std::vector<float>& v, size_t vertexCount, float size, float phi, float scaling);
        static bool load(visilib::HelperTriangleMeshContainer* scene, const std::string& fileName, bool removeDegeneratedTriangles = false);
        static double getApertureSize(DemoConfiguration::SCENE_TYPE s);
        static int getSubdivision(DemoConfiguration::SCENE_TYPE s);
        static visilib::HelperTriangleMeshContainer* createScene(DemoConfiguration::SCENE_TYPE s, float globalScalingFactor);

        /* The lighting layout (see DemoConfiguration::lightingLayout). The default orientation of a scene in it: the
        rotation by phi about y then by theta about z that stands the scene on the vertical axis. Every scene starts
        at phi = pi/2, theta = 0, which turns the x axis of the test cases into -z: the side of the scene the source
        faced at -x faces the light above. */
        static void getDefaultOrientation(DemoConfiguration::SCENE_TYPE s, float& theta, float& phi);

        /* The occluders of the lighting layout: the scene scaled by occluderScaling, turned by its default
        orientation, then by the occluder rotations about x, y and z, centred on the origin. */
        static visilib::HelperTriangleMeshContainer* createLightingScene(const DemoConfiguration& configuration);

        /* The two query polygons of the lighting layout: the source v0 on its sphere, facing the origin, and the
        horizontal receiver v1 below, each a regular polygon of its vertex count and size. */
        static void generateLightingQuery(const DemoConfiguration& configuration, std::vector<float>& v0, std::vector<float>& v1);
        static visilib::GeometryOccluderSet* createOccluderSet(visilib::HelperTriangleMeshContainer* aContainer);
        static void configureDemoConfiguration(const std::string& name, DemoConfiguration& configuration);
        static void exportQueryToObj(const std::string& filename, const std::vector<float>& v0, const std::vector<float>& v1, const visilib::HelperTriangleMeshContainer& aContainer, float aScaling = 1.);
        static void appendPolygonRepresentationToFileObj(std::ofstream& stream, int& anOffset, const std::vector<float>& v, float aScaling = 1);

        /* The folder the test cases live in, handed to the demo at configure time, and
        the .json files it holds, sorted by name. Listing a missing folder is not an
        error: it simply has no cases yet. */
        static std::string testCaseFolder();

        /* The folder holding the .obj models the MODEL_* scenes read, known at configure
        time for the same reason. */
        static std::string dataFolder();
        static std::vector<std::string> listTestCaseFiles(const std::string& folder, bool withLightingLayout = true);

        /* The tag of the cases written in the lighting layout, in their file names: the tests, which replay the x
        layout, leave them out. */
        static constexpr const char* cLightingTag = "__lit";

        /* The short code a precision goes by in file names and result lines. */
        static std::string precisionTag(VisibilityExactQueryConfiguration::PrecisionType precision);
    };
}

