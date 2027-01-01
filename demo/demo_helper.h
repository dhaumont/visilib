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

#include <array>
#include <memory>
#include <string>
#include <vector>
#include "visilib.h"
#include "demo_camera.h"
#include "helper_triangle_mesh_container.h"
#include "math_matrix_4.h"
#include "demo_occluders_scene.h"

using namespace visilib;

namespace visilibDemo
{
    /* Which of the data a query collected are drawn, each one switched on its own in the interface. */
    struct DemoDisplayOptions
    {
        bool scene = true;                    /* the occluders, wireframe and filled ("occluders" in the interface) */
        bool bvhLeaves = false;               /* the occluders filled with one random color per leaf of the face BVH of the occluder set */
        bool grid = true;                     /* a horizontal checkerboard at the lowest height of the scene, to read the depth */
        bool axes = true;                     /* the x, y and z axes from the origin, in red, green and blue */
        bool removedEdges = true;             /* the occluder edges the solver split with */
        bool removedTriangles = true;         /* the occluder triangles the solver processed */
        bool stabbingLines = true;            /* the stabbing lines of the visible cells (off by default in the shadow mode, see DemoConfiguration::defaultsFor) */
        bool extremalStabbingLines = false;   /* the extremal stabbing lines of the visible cells */
        bool samplingLines = false;           /* the lines cast to collect the occluders */
        bool samplingLinesFree = true;        /* among them, those that hit no occluder (in blue) */
        bool samplingLinesBlocked = false;    /* among them, those that hit an occluder (in very light gray) */
        /* Which of the shadow discontinuities are drawn, by their event and by what they separate: an arc is drawn
        when its kind is on (the arcs of a directional or a point light are VE arcs, the edge seen from the light),
        and, if it lies inside the penumbra (INTERNAL, see ShadowContainment), when the internal ones are on too. */
        bool shadowEEE = true;                /* the EEE arcs, three edges */
        bool shadowVE = true;                 /* the VE arcs, a vertex and an edge */
        bool shadowInternal = false;          /* the arcs inside the penumbra, EEE and VE */
        bool liveShadowArcs = true;           /* draw the arcs found so far while the query runs; off, they appear when it ends or is interrupted */

        /* Whether a discontinuity of this event and containment is drawn with these options. */
        bool isShown(visilib::ShadowDiscontinuityArc::Event anEvent, visilib::ShadowDiscontinuityArc::Containment aContainment) const
        {
            // the coplanar pencil is a degenerate EEE event, shown with them
            const bool eee = anEvent == visilib::ShadowDiscontinuityArc::EEE || anEvent == visilib::ShadowDiscontinuityArc::EE_COPLANAR;
            if (eee ? !shadowEEE : !shadowVE)
            {
                return false;
            }
            return shadowInternal || aContainment != visilib::ShadowDiscontinuityArc::INTERNAL;
        }
        bool isShown(const visilib::ShadowDiscontinuityArc& anArc) const { return isShown(anArc.mEvent, anArc.mContainment); }
        bool isShown(const visilib::ShadowDiscontinuityTrace& aTrace) const { return isShown(aTrace.mEvent, aTrace.mContainment); }
        bool apertures = false;               /* the minimum aperture size, around each source, while it is on */
        bool cullSourceBackFaces = false;     /* draw the query polygons from their front side only */
        /* The ray-traced image of the shadow mode, lit through the split tree of the query (see DemoRayTracer). */
        int softShadowShading = 0;            /* 0: irradiance, 1: visibility ratio (DemoRayTracer::Shading) */
        double lightIntensity = 1.0;          /* the factor of the receiver's light in the image, before the clamp to white (DemoRayTracer::compose) */
        int softShadowMethod = 0;             /* 0: the split tree of the query (exact), 1: Monte Carlo, 2: lazy, 3: soft shadow volume; 2 and 3 not in the shadow mode (DemoRayTracer::Method, see getImageMethod) */
        bool ambientFalloff = false;          /* the ambient occlusion mode: the occluders weigh less with their distance (not through the split trees) */
        int softShadowSamples = 64;           /* Monte Carlo: the points of the light per receiver point */
        int softShadowSupersampling = 1;      /* the view rays per pixel: this many squared, on a grid (1 to 8) */
        bool softShadowShadows = true;        /* off: the surfaces lit by the whole light, no split tree nor shadow ray read (DemoRayTracer::setShadows) */
        /* The ray-traced image of the shadow and the scene modes, in the right view (see DemoRayTracer): its rays cast
        with Embree (when the demo is built with it) or with the BVH of the demo, or no image. The order of the
        "Ray tracing" menu. */
        enum RayTracing { RAY_TRACING_EMBREE, RAY_TRACING_DEFAULT, RAY_TRACING_OFF, RAY_TRACING_COUNT };
#ifdef EMBREE
        int rayTracing = RAY_TRACING_EMBREE;
#else
        int rayTracing = RAY_TRACING_DEFAULT;
#endif
    };

    struct DemoConfiguration
    {
        std::string getStatusString(bool enable)
        {
            return enable ? "ON" : "OFF";
        }
        size_t vertexCount0 = 3;
        size_t vertexCount1 = 4;   /* the receiver: a quad by default, in every mode */
        bool silhouetteOptimisation = true;
        int faceBvhLeafSize = int(visilib::GeometryFaceBvh::cDefaultLeafSize); /* the largest number of faces of a leaf of the face BVH of the occluder set, a power of 2 from 4 to 1024 */
        VisibilityExactQueryConfiguration::PrecisionType precisionType = VisibilityExactQueryConfiguration::DOUBLE;
        NormalizationType normalization = NO_NORMALIZATION;
        VisibilityExactQueryConfiguration::OccluderOrderingType occluderOrdering = VisibilityExactQueryConfiguration::RANDOM_ORDERING; // both exact solvers (the library's default is GEOMETRY_ID_ORDERING)
        bool largeOccluders = false; // the sequential solver: the occluders hiding the most silhouette edges first
        int orderingRayCount = 200; // RAY_SAMPLING_ORDERING: the sample rays cast before the query
        int measureSamples = 256; // shadow mode: the quadrature points of the visibility measure (see VisibilityLineMeasure)

        static const char* normalizationName(NormalizationType aType)
        {
            switch (aType)
            {
            case HYPERSPHERE_NORMALIZATION: return "HYPERSPHERE";
            case CHART_NORMALIZATION: return "CHART";
            default: return "NONE";
            }
        }
        /* The four modes of the demo (see gui.md). From-region visibility: is any line from the source polygon S to
        the receiver polygon R left unblocked, in the x layout of the test cases, the query stopping at the first
        aperture. Shadow discontinuity: the arcs of the shadow of the occluders on the receiver, in the lighting
        layout, every visible cell searched. Scene rendering: the direct light on every polygon of the scene of the
        lighting layout, one exact query per receiver baked to disk, then ray traced (see complete_scene.md). Ambient
        occlusion: the same scene without a light, each point by the part of its hemisphere the occluders within a radius
        leave open; a scene mode too (isSceneRendering), with a bake of its own. */
        enum Mode
        {
            REGION_VISIBILITY,
            SHADOW_DISCONTINUITY,
            SCENE_RENDERING,
            AMBIENT_OCCLUSION,
            MODE_COUNT
        };
        Mode mode = REGION_VISIBILITY;

        /* The light of the shadow mode. The point and the directional lights are a source of one vertex: the rays
        all leave the point, or all run parallel, from it toward the origin (the library then takes as the light the
        receiver projected along them: see visilib::VisibilityLightGeometry). The choice of the user: the light of the
        query is getLightType (a point light without pencil coordinates is queried as an area one). Saved as its int. */
        VisibilityLightType lightKind = VisibilityLightType::AREA;

        /* The vertex count of an area light, kept while the light is a point or a direction, so that switching back
        to the area restores it. At least 2: an area light of 1 vertex is the point light. */
        size_t areaLightVertexCount = 3;

        /* Whether a query with a single point at one end works in the pencil of lines through that point
        (MathPluckerPerspective6) rather than in the whole space (MathPlucker6). The directional light has no such
        choice: it always works in its parallel lines (MathPluckerParallel6). */
        bool pencilCoordinates = true;

        /* Monte Carlo replaces the exact solvers in both modes. solverType then plays no part. */
        bool monteCarlo = false;

        /* The minimum aperture size is optional for the exact solvers, which read 0 when it is off, and mandatory for
        Monte Carlo, which turns it on. */
        bool minimumApertureEnabled = false;

        static const char* lightName(VisibilityLightType aType)
        {
            switch (aType)
            {
            case VisibilityLightType::DIRECTIONAL: return "DIRECTIONAL";
            case VisibilityLightType::POINT: return "POINT";
            default: return "AREA";
            }
        }
        /* The shadow mode traces the arcs on the receiver polygon, or on the whole plane of the receiver. */
        bool enlargedReceiver = false;
        /* Whether the receiver is enlarged: always in the scene rendering mode (its ground holds every shadow), never in
        the ambient occlusion mode (no light, no shadow to hold), else as enlargedReceiver says. */
        bool isReceiverEnlarged() const { return mode == SCENE_RENDERING || (mode != AMBIENT_OCCLUSION && enlargedReceiver); }

        /* The shadow mode traces the shadow discontinuities (with the form factor), or, off, records only the split
        tree of the query, from which the soft shadow image is lit: the very query the scene rendering mode bakes for
        a receiver (see DemoSceneBaker::makeConfiguration). */
        bool shadowArcs = true;
        /* With the shadow discontinuities, the exact form factor too: the visibility measure during the query, then
        that of the cells of the result (VisibilityExactQueryConfiguration::FORM_FACTOR). Off, the measure is skipped. */
        bool formFactor = true;

        /* The scene rendering mode: how the triangles are grouped into receivers (DemoReceiverGrouping::Type), which
        receivers are baked (SceneReceivers: the geometry, the ground, the receiver polygon of the lighting layout, or
        both), and the budget of the query of one receiver in seconds (0: none; a receiver whose query runs out of it
        is drawn unresolved). */
        enum SceneReceivers { SCENE_GEOMETRY_AND_GROUND, SCENE_GEOMETRY, SCENE_GROUND_ONLY, SCENE_RECEIVERS_COUNT };
        int sceneGrouping = 1;
        int sceneReceivers = SCENE_GEOMETRY_AND_GROUND;
        bool hasSceneGeometry() const { return sceneReceivers != SCENE_GROUND_ONLY; }
        bool hasSceneGround() const { return sceneReceivers != SCENE_GEOMETRY; }
        /* What the query of each receiver extracts: its split tree (the shadow, lighting the ray-traced image), its
        shadow discontinuities (drawn in the 3D view, as in the shadow mode), or both. The order of the "Extract" combo. */
        enum SceneExtract { EXTRACT_SHADOW, EXTRACT_DISCONTINUITY, EXTRACT_SHADOW_AND_DISCONTINUITY, SCENE_EXTRACT_COUNT };
        int sceneExtract = EXTRACT_SHADOW;
        bool extractsShadow() const { return isAmbientOcclusion() || sceneExtract != EXTRACT_DISCONTINUITY; }
        bool extractsDiscontinuities() const { return !isAmbientOcclusion() && sceneExtract != EXTRACT_SHADOW; }
        /* Backface culling: only the front side of each receiver (along its normal, the winding of its triangles) is
        baked and shown, in the 3D view and in the ray-traced image. Not part of the case name: the same bake file holds
        both sides, the back sides baked once the culling is off. */
        bool sceneBackfaceCulling = true;
        /* Split large polygons: the scene triangles (their edges halved until none is longer than sceneSplitSize, the
        planar patches kept under it too), the ground (cut into tiles of that side), or both, so that no receiver query
        is too large; in the ambient occlusion mode, the hemisphere too: the five faces of the box around each receiver,
        the sources of its queries, cut into tiles of their own size. Bits, those of the "Split large polygons" boxes. */
        enum SceneSplit { SPLIT_NONE = 0, SPLIT_GEOMETRY = 1, SPLIT_GROUND = 2, SPLIT_HEMISPHERE = 4, SCENE_SPLIT_COUNT = 8 };
        int sceneSplit = SPLIT_GROUND;      /* the ground split by default: no query on the whole of it */
        double sceneSplitSize = 0.1;        /* the longest edge, in scene units; 0: no division (the boxes checked split nothing) */
        double sceneHemisphereSize = 0.2;   /* that of the hemisphere */
        bool splitsGeometry() const { return (sceneSplit & SPLIT_GEOMETRY) != 0 && sceneSplitSize > 0.0; }
        bool splitsGround() const { return (sceneSplit & SPLIT_GROUND) != 0 && sceneSplitSize > 0.0; }
        bool splitsHemisphere() const { return isAmbientOcclusion() && (sceneSplit & SPLIT_HEMISPHERE) != 0; }
        /* The radius of the ambient occlusion, in units of globalScaling: the occluders farther than it do not count. */
        double ambientRadius = 0.2;
        double getAmbientRadius() const { return ambientRadius * globalScaling; }
        double sceneMaxSeconds = 0.0;
        int sceneThreads = 0;   /* the worker threads of the bake (0: one per core); not part of the case name (the trees do not depend on it) */
        bool sceneSimplifyTrees = true;   /* the useless splits of each tree removed before it is written; not part of the case name (the verdicts are the same) */

        /* What the interface shows, so that a case file opens on the very view it was written from: the drawn
        data, the edit mode of the sliders (active_source of the demo), and the model view matrix of the camera,
        column major as OpenGL keeps it. None of it changes what is computed, so none of it is in the file name.
        hasViewMatrix is false for a file written before the camera was saved: the demo then resets the view. */
        DemoDisplayOptions display;
        int editMode = 0;
        bool hasViewMatrix = false;
        std::array<double, 16> viewMatrix = {};
        /* The camera of the view (DemoCamera::Mode): orbit ortho, orbit perspective or walk, the vertical field of
        view in degrees (perspective and walk), and the walk speed in global scaling per second. A file without them
        opens in ortho. */
        int cameraMode = DemoCamera::ORTHO;
        double cameraFov = 45.0;
        double walkSpeed = 0.5;
        /* The size of each query polygon, S then R, in the order of the vertex
        counts. */
        float scaling0 = 0.1f;
        float scaling1 = 0.1f;
        /* Where each query polygon of the region mode sits, S then R: on the sphere of radius globalScaling, at the
        azimuth phi about z (S on the opposite side, phi0 + pi) and the elevation eta above the xy plane, facing the
        origin. The S, R and S & R choice of the interface edits one or both. */
        float phi0 = 0;
        float eta0 = 0;
        float phi1 = 0;
        float eta1 = 0;
        /* The occluders: the stem of their description in the occluder folder (see DemoOccludersScene). Empty
        when a case file names none, as the files of before the scenes became files: no geometry is read then. */
        std::string occluders = cDefaultOccluders;
        static constexpr const char* cDefaultOccluders = "single_triangle_01";

        /* The lighting layout of the shadow mode: the scene stands on the vertical axis z, instead of the x axis of
        the test cases. The receiver is the ground: horizontal at the height 0, centred on the axis. The occluders
        stand above it, lifted so that their lowest point is at the height occluderHeight (0 by default: they touch the
        ground; positive only). The source (the light) is above, on the sphere of radius sourceRadius centred on the
        occluders (the middle of their bounding box, on the axis), at the polar angle sourcePhi from +z and the
        azimuth sourceTheta, tangent to the sphere. The lengths are in units of globalScaling, as in the x layout. phi and eta play no part in
        it. See DemoHelper::generateLightingQuery and DemoHelper::createLightingScene. The occluder size and
        rotations apply in both modes (see DemoHelper::transformOccluders). */
        float sourceTheta = 0;
        float sourcePhi = 0.5f;
        float sourceRadius = 1;
        float receiverRotation = 0;
        float occluderHeight = 0;   /* the height of the lowest point of the occluders above the receiver (shadow mode) */
        float occluderRotationX = 0;
        float occluderRotationY = 0;
        float occluderRotationZ = 0;
        float occluderScaling = 1;
        float globalScaling = 1;
        double tolerance = -1;
        double edgeChainTolerance = -1;   /* VisibilityExactQueryConfiguration::edgeChainTolerance: -1 its default, 0 no chain of nearly collinear silhouette edges */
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
        bool embree = true;   /* the library's ray casts through Embree, on whenever the demo is built with it */
#endif
        /* Debug: the calls to the library of each Compute, and of each bake, logged to a new file of the traces
        folder (VisibilityExactQueryConfiguration::trace, see DemoHelper::traceFolder). */
        bool trace = false;
        /* The library prints nothing to the console (VisibilityExactQueryConfiguration::silent): no split counts, notes or
        statistics from the queries, the bake's many workers included. On by default. */
        bool silent = true;
        /* Debug, monster cases (VisibilityExactQueryConfiguration::monsterCaseFolder): a query that runs longer than
        monsterCaseSeconds, or splits a cell deeper than monsterCaseDepth, writes its case (polygons, settings, the
        occluder faces of its shaft) to monsterCaseFolder, and stops. 0: no limit; an empty folder is the monster folder
        of the test cases (getMonsterCaseFolder). */
        std::string monsterCaseFolder;
        double monsterCaseSeconds = 0.0;
        int monsterCaseDepth = 0;
        std::string getMonsterCaseFolder() const;
        /* A monster case opened (see DemoMonsterCase): the two polygons as the query had them, given instead of the
        generated ones in the region and the shadow modes (generateQueryPolygons), and the OBJ of its occluders, read
        as it stands in both layouts (createRegionScene, createLightingScene).
        Saved with the case (polygon0, polygon1, occluderFile); empty: none. */
        std::vector<float> polygon0;
        std::vector<float> polygon1;
        std::string occluderFile;
        /* The configuration of the query of the monster case: the query starts from it, the settings of the interface
        on top (makeQueryConfiguration), so that the flags without a setting stay as they were. Not saved; null: none. */
        std::shared_ptr<const visilib::VisibilityExactQueryConfiguration> replayConfiguration;
        bool hasExplicitPolygons() const { return polygon0.size() >= 3 && polygon1.size() >= 3; }
        /* Leave the monster case: the generated polygons and the occluders of the Occluders section again. */
        void clearMonsterCase()
        {
            polygon0.clear();
            polygon1.clear();
            occluderFile.clear();
            replayConfiguration = nullptr;
        }
        /* What the mode and the settings make of the query. */
        bool isLightingLayout() const { return mode == SHADOW_DISCONTINUITY || isSceneRendering(); }
        /* The modes that show the whole scene, through a bake or without: the scene rendering and the ambient occlusion. */
        bool isSceneRendering() const { return mode == SCENE_RENDERING || mode == AMBIENT_OCCLUSION; }
        bool isAmbientOcclusion() const { return mode == AMBIENT_OCCLUSION; }
        /* The method of the image, as DemoRayTracer::Method: the shadow mode has no lazy one, and takes its split tree. */
        /* The method of the image (DemoRayTracer::Method): the shadow mode reads lazy and soft shadow volume as the split
        tree, the ambient occlusion soft shadow volume as Monte Carlo (it has no light to sample). */
        int getImageMethod() const
        {
            const int method = display.softShadowMethod;
            if (!isSceneRendering())
                return method >= 2 ? 0 : method;
            return isAmbientOcclusion() && method == 3 ? 1 : method;
        }
        /* Whether the image has shadows: the ambient occlusion always has its own. */
        bool hasImageShadows() const { return isAmbientOcclusion() || display.softShadowShadows; }
        /* Whether the settings may have a bake: the scene rendering mode, and the ambient occlusion through its split trees. */
        bool usesBake() const { return mode == SCENE_RENDERING || (isAmbientOcclusion() && getImageMethod() == 0); }
        bool isShadowDiscontinuity() const { return mode == SHADOW_DISCONTINUITY; }
        bool isDetectApertureOnly() const { return mode == REGION_VISIBILITY; }

        /* The library light: in the region mode, the point light when exactly one end is a single point and the
        pencil coordinates are on; in the shadow mode, the light kind, the point light falling back to an area light
        of one vertex without the pencil coordinates. */
        VisibilityLightType getLightType() const;

        /* Whether the region query takes R as its source: R is the single point and S is not. The query is
        symmetric, and the pencil is built around the first polygon. */
        bool isSourceSwapped() const;

        /* The vertex count of the source: 1 for a point or a directional light of the shadow mode. */
        size_t getSourceVertexCount() const;

        /* Monte Carlo, or the exact solver chosen. */
        VisibilityExactQueryConfiguration::SolverType getSolverType() const;

        /* The minimum aperture size the solvers read: 0 when it is off. */
        double getMinimumApertureSize() const;

        /* The minimum aperture size as the query takes it: its square divided by the squared size of the larger
        query polygon (twice its scaling), so that the threshold does not tighten when the smaller alone is moved. */
        double getNormalizedMinimumApertureSize() const;

        /* The number of lines Monte Carlo casts, for this aperture size and confidence (0 without an aperture). It
        stops earlier in the region mode, at the first line the occluders leave free. */
        size_t getMonteCarloRayCount() const;

        /* Whether the pencil coordinates checkbox applies to the settings. */
        bool isPencilChoiceAvailable() const;

        /* The sections of the interface, each with its Reset: resetSection puts the fields of one section back to
        their defaults and leaves the others as they are. */
        enum Section
        {
            SECTION_SCENE,
            SECTION_OCCLUDERS,
            SECTION_QUERY_POLYGONS,
            SECTION_QUERY_LIGHT,
            SECTION_DISPLAY,
            SECTION_SOLVER_TRACES,
            SECTION_ADVANCED,
            SECTION_SOFT_SHADOW,
            SECTION_SCENE_RENDERING
        };
        void resetSection(Section section);

        /* The defaults of a mode: those of the members, which are the region mode's, except that the shadow mode runs
        the sequential solver on the enlarged receiver, and hides the stabbing lines.
        Reset, the case file names and the switch of the mode read them. */
        static DemoConfiguration defaultsFor(Mode aMode);

        /* Switch to aMode, with its defaults for the solver, the receiver and the solver traces shown. */
        void setMode(Mode aMode);

        static const char* modeName(Mode aMode);

        void displaySettings();
        void readConfig(const std::string& filename);
        void writeConfig(const std::string& filename);

        /* The settings as a JSON document, without touching the disk. */
        std::string jsonString() const;

        /* The name these settings give themselves: the mode, the scene, then a segment for
        each setting that changes what is computed and differs from its default, so that
        two different setups never land on the same file. Used for the test case files. */
        std::string caseFileName() const;

        /* Stores the settings in the test case folder under caseFileName(). Never
        overwrites what is computed: a file of that name already holds these settings, or
        it was edited since and must not be destroyed. Only its "view" (what is shown, see
        display) is brought up to date when that is all that differs. The reason ends up
        in message. */
        bool writeTestCase(const std::string& folder, std::string& message) const;

        void displaySummary();
        static const std::string toStr(VisibilityExactQueryConfiguration::PrecisionType p);
        static const std::string toStr(VisibilityExactQueryConfiguration::SolverType p);
        static const std::string toStr(visilib::VisibilityResult result);
        static visilib::VisibilityResult resultFromName(const std::string& name);
    };

    class DemoHelper
    {
    public:
        /* A regular polygon of the region mode: of the given size, on the sphere of radius scaling at the azimuth phi
        about z and the elevation eta above the xy plane, facing the origin. */
        static void generatePolygon(std::vector<float>& v, size_t vertexCount, float size, float phi, float scaling, float eta = 0.0f);

        /* The two query polygons of the region mode: S at phi0 + pi, eta0, and R at phi1, eta1. */
        static void generateRegionQuery(const DemoConfiguration& configuration, std::vector<float>& v0, std::vector<float>& v1);
        static bool load(visilib::HelperTriangleMeshContainer* scene, const std::string& fileName, bool removeDegeneratedTriangles = false);

        /* The occluders a description imports, in the x layout of the test cases: the geometry file as it stands,
        or brought to the unit box with its degenerate faces dropped (fitToUnitBox), then scaled by
        aGlobalScaling. nullptr when the file does not read. The Size and Rotations of the description are the
        starting values of the Occluders section, applied by transformOccluders, not here. */
        static visilib::HelperTriangleMeshContainer* loadOccluders(const DemoOccludersScene& aScene, float aGlobalScaling);

        /* The same, from the stem of a description in the occluder folder. nullptr when there is none. */
        static visilib::HelperTriangleMeshContainer* loadOccluders(const std::string& aStem, float aGlobalScaling);

        /* Puts the Size and Rotations of the Occluders section back to the values of the description of the
        occluders of the configuration (1 and 0 without one). */
        static void resetOccluderTransform(DemoConfiguration& aConfiguration);

        /* The lighting layout of the shadow mode (see DemoConfiguration::isLightingLayout). The default orientation of a scene in it: the
        rotation by phi about y then by theta about z that stands the scene on the vertical axis. Every scene starts
        at phi = pi/2, theta = 0, which turns the x axis of the test cases into -z: the side of the scene the source
        faced at -x faces the light above. */
        static void getDefaultOrientation(float& theta, float& phi);

        /* The occluders of the lighting layout: the scene turned by its default
        orientation, then by the occluder transform (transformOccluders), centred on the origin, then lifted along z so
        that their lowest point is at occluderHeight: that lift in aLift when given. */
        static visilib::HelperTriangleMeshContainer* createLightingScene(const DemoConfiguration& configuration, float* aLift = nullptr);

        /* The occluders of the region mode: the scene, then the occluder transform, in the x layout. */
        static visilib::HelperTriangleMeshContainer* createRegionScene(const DemoConfiguration& configuration);

        /* The occluder transform of both modes: the scale by occluderScaling, then the rotations about x, y and z,
        about the origin. */
        static void transformOccluders(visilib::HelperTriangleMeshContainer* container, const DemoConfiguration& configuration);

        /* The linear part of the occluder transform of aConfiguration: the scale by occluderScaling, then the
        rotations about x, y and z, as transformOccluders applies them. */
        static visilib::MathMatrix4f getOccluderMatrix(const DemoConfiguration& aConfiguration);

        /* The matrix that takes the occluders of aContainer, built with the occluder transform of aCommitted (and,
        in the lighting layout, lifted by aLift, see createLightingScene), to those anEdited would build: the
        occluder transform of aCommitted undone, that of anEdited applied, and in the lighting layout the lowest
        point set at the height of anEdited. The preview of the edit mode of the interface, drawn without touching
        the vertices. */
        static visilib::MathMatrix4f computeOccluderPreview(const DemoConfiguration& aCommitted, const DemoConfiguration& anEdited, float aLift,
                                                            const visilib::HelperTriangleMeshContainer* aContainer);

        /* The two query polygons of the lighting layout: the source v0 on its sphere, centred on the axis at the height
        aLightCenterHeight (the middle of the occluders) and facing its center, and the horizontal receiver v1 on the
        ground (z = 0), each a regular polygon of its vertex count and size. */
        static void generateLightingQuery(const DemoConfiguration& configuration, std::vector<float>& v0, std::vector<float>& v1, float aLightCenterHeight = 0.0f);

        /* The lowest and the highest z of the vertices of the meshes of a container (0 and 0 when it holds none). */
        static void getHeightRange(const visilib::HelperTriangleMeshContainer* container, float& zMin, float& zMax);
        static visilib::GeometryOccluderSet* createOccluderSet(visilib::HelperTriangleMeshContainer* aContainer, size_t aBvhLeafSize = visilib::GeometryFaceBvh::cDefaultLeafSize);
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
        /* The folder of the traces of the library calls: demo/traces, next to the data folder, created when missing. */
        static std::string traceFolder();
        /* The local time: YYYY-MM-DD_HH-MM-SS, then -mmm with aMilliseconds (the name of a file of each Compute). */
        static std::string getTimestamp(bool aMilliseconds = false);
        static std::vector<std::string> listTestCaseFiles(const std::string& folder, bool withLightingLayout = true);

        /* The names of the .json files of a folder, sorted (none for a missing folder). */
        static std::vector<std::string> listJsonFiles(const std::string& folder);

        /* The tag of the cases written in the lighting layout, in their file names: the tests, which replay the x
        layout, leave them out. */
        static constexpr const char* cLightingTag = "__lit";

        /* The short code a precision goes by in file names and result lines. */
        static std::string precisionTag(VisibilityExactQueryConfiguration::PrecisionType precision);
    };
}

