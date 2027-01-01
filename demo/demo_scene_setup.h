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

#include <memory>
#include <string>
#include <vector>

#include "visilib.h"
#include "demo_helper.h"
#include "demo_bake_file.h"
#include "demo_raytracer.h"
#include "demo_scene_baker.h"
#include "demo_scene_receivers.h"

namespace visilibDemo
{
    /* What the settings of a case (DemoConfiguration) make of the scene, of the light, of the bake and of the ray tracer,
    without a window: the demo and the benchmark program (bench/) set theirs up with it, so that they run the same thing. */
    class DemoSceneSetup
    {
    public:
        /* The points of a list of coordinates. */
        static std::vector<visilib::MathVector3d> toPoints(const std::vector<float>& someCoordinates);

        /* The configuration of the queries of the settings. */
        static visilib::VisibilityExactQueryConfiguration makeQueryConfiguration(const DemoConfiguration& aConfiguration);

        /* The occluders in the layout of the mode, their long edges split when the scene rendering asks for it
        (aSplitMessage says what that did, empty otherwise). aLift, when given, gets the lift of the occluders over the
        ground, left as it is out of the lighting layout. Null when no occluders were read. */
        static visilib::HelperTriangleMeshContainer* createScene(const DemoConfiguration& aConfiguration, float* aLift, std::string& aSplitMessage);

        /* The light and the ground of the lighting layout over the occluders aContainer. */
        static void generateLightingPolygons(const DemoConfiguration& aConfiguration, const visilib::HelperTriangleMeshContainer* aContainer,
            std::vector<float>& aLight, std::vector<float>& aGround);

        /* The light of the settings over aReceiver, as the query takes it: an area light, the point light at the
        center of aSource, or the directional light from that center toward the origin, its polygon aReceiver projected
        along its rays (see visilib::VisibilityLightGeometry). */
        static visilib::VisibilityLightGeometry makeLight(const DemoConfiguration& aConfiguration, const std::vector<visilib::MathVector3d>& aSource,
            const std::vector<visilib::MathVector3d>& aReceiver);

        /* The light of the scene rendering mode, as the bake queries take it, over the ground. A directional light is the
        same for every receiver: its rays and its plane (each query projects its own receiver onto that plane). False
        without a light or a ground. */
        static bool getSceneLight(const DemoConfiguration& aConfiguration, const std::vector<float>& aLight, const std::vector<float>& aGround,
            visilib::VisibilityLightGeometry& aGeometry);

        /* The ground enlarged to hold every shadow of the occluders, as the baker enlarges an unsplit ground (see
        DemoSceneBaker::bakeSide): computed once per case and kept, since the demo asks for it at every change of the
        settings and the enlargement may take long. */
        class EnlargedGround
        {
        public:
            /* Counterclockwise about the normal of aGround; the ground as given when it cannot be enlarged. someOccluders
            gets the occluders of someTriangles when they had to be made: null when the ground was known. */
            std::vector<visilib::MathVector3d> get(const DemoConfiguration& aConfiguration, const std::vector<float>& aLight,
                const DemoSceneTriangles& someTriangles, const DemoReceiverPatch& aGround, const visilib::VisibilityExactQueryConfiguration& aQuery,
                std::shared_ptr<DemoSceneBaker::Occluders>& someOccluders);

            /* The ground of an image that reads no bake, enlarged as makeJob enlarges it, aGround being that of
            generateLightingPolygons; aGiven when it cannot be. */
            std::vector<visilib::MathVector3d> get(const DemoConfiguration& aConfiguration, const visilib::HelperTriangleMeshContainer* aContainer,
                const std::vector<float>& aLight, const std::vector<float>& aGround, const visilib::VisibilityExactQueryConfiguration& aQuery,
                const std::vector<visilib::MathVector3d>& aGiven);

        private:
            std::string mKey;
            std::vector<visilib::MathVector3d> mPolygon;
        };

        /* The receivers of the settings (the scene triangles grouped, and the ground), all pending in aBake, and what the
        baker needs to bake them into the file aPath, but for the view it starts from. aQuery is that of
        makeQueryConfiguration. False when these settings make too many receivers or queries (aMessage says so). */
        static bool makeJob(const DemoConfiguration& aConfiguration, const visilib::VisibilityExactQueryConfiguration& aQuery,
            const visilib::HelperTriangleMeshContainer& aContainer, const std::vector<float>& aLight, const std::vector<float>& aGround, const std::string& aPath,
            EnlargedGround& anEnlargedGround, std::shared_ptr<DemoBakedScene>& aBake, DemoSceneBaker::Job& aJob, std::string& aMessage);

        /* The triangles of the occluders, as consecutive triples of points (see DemoRayTracer::setTriangles). */
        static std::vector<visilib::MathVector3d> getTriangles(visilib::HelperTriangleMeshContainer& aContainer);

        /* The settings of the ray tracer that do not depend on its method, and the occluders. */
        static void setRayTracer(DemoRayTracer& aRayTracer, const DemoConfiguration& aConfiguration, visilib::HelperTriangleMeshContainer& aContainer);

        /* The scene rendering modes, after setRayTracer: the light, the ground (none when empty), the method of the
        settings, and the bake it reads (null when it reads none). */
        static void setRayTracerScene(DemoRayTracer& aRayTracer, const DemoConfiguration& aConfiguration, const visilib::VisibilityLightGeometry& aLight,
            const std::vector<visilib::MathVector3d>& aGround, std::shared_ptr<const DemoBakedScene> aBake);

        /* Whether the image of the settings reads the split trees of a bake: not without its shadows, nor by the other methods. */
        static bool readsTrees(const DemoConfiguration& aConfiguration);
    };
}
