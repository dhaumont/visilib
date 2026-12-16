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

#ifdef _WIN32
#include <windows.h>
#include <direct.h>
#else
#include <dirent.h>
#include <sys/stat.h>
#include <sys/types.h>
#endif
#include "demo_helper.h"
#include "math_vector_3.h"
#include "math_arithmetic.h"
#include "helper_triangle_mesh_container.h"
#include "helper_geometry_scene_reader.h"
#include "helper_synthetic_mesh_builder.h"
#include "visilib_core.h"
#include "visibility_aggressive_solver.h"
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

int DemoHelper::getSubdivision(DemoConfiguration::SCENE_TYPE s)
{
    const double size = 0.07;
    switch(s)
    {
        case DemoConfiguration::SINGLE_TRIANGLE_01: return 0;
        case DemoConfiguration::SINGLE_TRIANGLE_02: return 1;
        case DemoConfiguration::SINGLE_TRIANGLE_03: return 2;
        case DemoConfiguration::SINGLE_TRIANGLE_04: return 3;        
    }

    return 1.0;
}

double DemoHelper::getApertureSize(DemoConfiguration::SCENE_TYPE s)
{
    const double size = 0.07;
    switch(s)
    {
        case DemoConfiguration::SLOT_OFF_AXIS_01: return size;
        case DemoConfiguration::SLOT_OFF_AXIS_02: return size/2;
        case DemoConfiguration::SLOT_OFF_AXIS_03: return size/4;
        case DemoConfiguration::SLOT_OFF_AXIS_04: return size/8;
        case DemoConfiguration::SLOT_OFF_AXIS_05: return size/16;
    }

    return 1.0;
}

namespace
{
    /* An axis aligned cube of the given center and side. With a side that is a power of two, half of it is
    exact in float, and a face set on a coordinate by its center lands on that coordinate exactly. */
    HelperTriangleMesh* addCube(HelperTriangleMeshContainer* container, const MathVector3f& center, float side)
    {
        HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateCube(0);
        HelperSyntheticMeshBuilder::scale(mesh, side);
        HelperSyntheticMeshBuilder::translate(mesh, center);
        container->add(mesh);
        return mesh;
    }

    /* The six slats of the regulus frame (see DEGENERATE_REGULUS_FRAME), each one lifted off the saddle by
    lift, alternately up and down: nought leaves their long axes on the saddle exactly. */
    void addRegulusSlats(HelperTriangleMeshContainer* container, float lift)
    {
        const float slat[6] = { -0.5f, -0.3f, -0.1f, 0.1f, 0.3f, 0.5f };

        for (int i = 0; i < 6; i++)
        {
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateBar(1.6f, 0.16f);
            /* The same turn the other facing plates use, which puts the bar in a plane
            x = constant with its long side horizontal, and then a spin about that plane's
            normal, atan(t) for the slat at depth t, tilting its long axis to (0, 1, t). */
            HelperSyntheticMeshBuilder::rotate(mesh, 0, (float)M_PI_2, (float)M_PI);
            HelperSyntheticMeshBuilder::rotate(mesh, atanf(slat[i]), 0.0f, 0.0f);
            HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(slat[i], 0.0f, (i % 2 == 0 ? lift : -lift)));
            container->add(mesh);
        }
    }

    void addFusionLayers(HelperTriangleMeshContainer* container, float width, float height, float slit,
                         float stagger, float slide)
    {
        const int layerCount = 10;
        const float pitch = height + slit;
        const float firstDepth = -0.45f;
        const float depthStep = 0.1f;

        for (int i = 0; i < layerCount; i++)
        {
            /* The alternating half pitch puts the plates of one layer opposite the slits of the
            layer turned a quarter of a turn from it; the stagger does the same for the layers of
            the one orientation, which are four turns apart. */
            const float base = 0.5f * pitch * (i % 2 == 0 ? -1.0f : 1.0f)
                + stagger * ((i / 2) % 2);
            const float turn = (float)M_PI_2 * (float)i;
            const float along = slide * ((float)i - 0.5f * (float)(layerCount - 1));

            for (int k = 0; k < 5; k++)
            {
                /* The bar runs along y with its thickness along x, and the turn the other facing
                plates use puts it in a plane x = constant: width across, height up. The plate is set
                in its row along that height, the whole row is slipped along its own length and swung
                about the view axis, and only then is it moved out to the depth of its layer. */
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateBar(width, height);
                HelperSyntheticMeshBuilder::rotate(mesh, 0, (float)M_PI_2, (float)M_PI);
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(0.0f, along, base + ((float)k - 2.0f) * pitch));
                HelperSyntheticMeshBuilder::rotate(mesh, turn, 0.0f, 0.0f);
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(firstDepth + (float)i * depthStep, 0.0f, 0.0f));

                container->add(mesh);
            }
        }
    }
}

HelperTriangleMeshContainer* DemoHelper::createScene(DemoConfiguration::SCENE_TYPE s, float globalScalingFactor)
{
    HelperTriangleMeshContainer* myMeshContainer = new HelperTriangleMeshContainer();

    bool rescale = false;

    V_TRACE("INIT:" << s);
    switch(s)
    {
     //   case DemoConfiguration::SPHERE_WITH_HOLES:
       // {
         //   if (!DemoHelper::load(myMeshContainer, "..//..//demo//data//sphereWithHoles.obj"))
           //     return nullptr;
           // rescale = true;
        //}break;

        case DemoConfiguration::SLOT_OFF_AXIS_01:
        case DemoConfiguration::SLOT_OFF_AXIS_02:
        case DemoConfiguration::SLOT_OFF_AXIS_03:
        case DemoConfiguration::SLOT_OFF_AXIS_04:
        case DemoConfiguration::SLOT_OFF_AXIS_05:
        {
            for (int i = 0; i < 2; i++)
            {
                double apertureSize = getApertureSize(s);
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateSlot(0.0f, 0.0f, apertureSize, apertureSize);
                HelperSyntheticMeshBuilder::scale(mesh, 2.0);
                HelperSyntheticMeshBuilder::rotate(mesh, 0, (float)M_PI_2, (float)M_PI);
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f((float)i / 3.0f, 0.0f, 0.0f));
                myMeshContainer->add(mesh);
                rescale = false;
            }
        }break;
       case  DemoConfiguration::SLOT_ON_AXIS_01:
        {
            const size_t count = 2;
            for (int i = 0; i < count; i++)
            {
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateSlot(0.0f, 0.0f, 0.03f, 0.03f);
                HelperSyntheticMeshBuilder::scale(mesh, 2.0);
                HelperSyntheticMeshBuilder::rotate(mesh, 0.0, (float)M_PI_2, (float)M_PI);

                if (count > 1)
                    HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(-0.5f + (float)i / (float)(count + 1), 0, 0));
                myMeshContainer->add(mesh);
                rescale = false;
            }
        }break;
       case  DemoConfiguration::REGULAR_GRID:
        {
            const size_t count = 1;
            for (int i = 0; i < count; i++)
            {
                //   GeometryMesh* mesh = HelperSyntheticMeshBuilder::generateSlot(0.0,0.0,0.8,0.02);
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateRegularGrid(0);

                HelperSyntheticMeshBuilder::rotate(mesh, 0.0, (float)M_PI_2, (float)M_PI);
                HelperSyntheticMeshBuilder::rotate(mesh, (float)i * (float)M_PI / (5.f * (float)count), 0.0, 0.0);
                HelperSyntheticMeshBuilder::scale(mesh, 2.0);

                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(0.0f, 0.0f, -1.0f));
                if (count > 1)
                    HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(-0.5f + (float)i / (float)(count + 1), 0.0f, 0.0f));
                myMeshContainer->add(mesh);
                rescale = false;
            }
        }break;
       case DemoConfiguration::SPHERE_WITH_HOLES:
        {
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateSphere(4);
            HelperSyntheticMeshBuilder::scale(mesh, 0.3f);
            HelperSyntheticMeshBuilder::removeFaces(mesh, 100);

            myMeshContainer->add(mesh);
            rescale = true;
        }break;
       case DemoConfiguration::NOISY_SPHERE:
        {
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateSphere(4);
            HelperSyntheticMeshBuilder::addRandomness(mesh, 0.03f);
            HelperSyntheticMeshBuilder::scale(mesh, 0.05f);
            HelperSyntheticMeshBuilder::removeFaces(mesh, 100);

            myMeshContainer->add(mesh);
            rescale = true;
        }break;
       case  DemoConfiguration::SINGLE_TRIANGLE_01:
       case  DemoConfiguration::SINGLE_TRIANGLE_02:
       case  DemoConfiguration::SINGLE_TRIANGLE_03:
       case  DemoConfiguration::SINGLE_TRIANGLE_04:
        {
            int subdivision = getSubdivision(s);
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateRegularPolygon(3., subdivision);
            HelperSyntheticMeshBuilder::rotate(mesh, 0, (float)M_PI_2, (float)M_PI);
     
            HelperSyntheticMeshBuilder::scale(mesh, 0.1);
        
            myMeshContainer->add(mesh);
            rescale = false;
        }break;

       case  DemoConfiguration::SIMPLE_CUBE:
        {
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateCube(1);
            HelperSyntheticMeshBuilder::scale(mesh, 0.3f);
        //   HelperSyntheticMeshBuilder::removeFaces(mesh, 100);

            myMeshContainer->add(mesh);
            rescale = true;
        }break;
       case  DemoConfiguration::NOISY_CUBE:
        {
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateCube(4);
            HelperSyntheticMeshBuilder::addRandomness(mesh, 0.03f);
            HelperSyntheticMeshBuilder::removeFaces(mesh, 100);

            HelperSyntheticMeshBuilder::scale(mesh, 0.05f);

            myMeshContainer->add(mesh);
            rescale = true;
        }break;
       case  DemoConfiguration::CUBES_AND_GRID:
       case DemoConfiguration::CUBES_AND_GRID_100:
        {
            const size_t count = s == DemoConfiguration::CUBES_AND_GRID ? 0 : 100;

            for (int i = 0; i < count; i++)
            {
                //   GeometryMesh* mesh = HelperSyntheticMeshBuilder::generateSlot(0.0,0.0,0.8,0.02);
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateCube(2);
                HelperSyntheticMeshBuilder::scale(mesh, 0.1f);

                HelperSyntheticMeshBuilder::addRandomness(mesh, 0.012f);
                //         HelperSyntheticMeshBuilder::removeFaces(mesh, 100);

                HelperSyntheticMeshBuilder::rotate(mesh, 0.0, (float)M_PI_2, (float)M_PI);
                MathVector3f random(-0.5f + (float)rand() / (float)(RAND_MAX), -0.5f + (float)rand() / (float)(RAND_MAX), -0.5f + (float)rand() / (float)(RAND_MAX));
                //   random *= 0.3;
                HelperSyntheticMeshBuilder::translate(mesh, random);

                myMeshContainer->add(mesh);

            }
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateRegularGrid(6);

            HelperSyntheticMeshBuilder::rotate(mesh, 0.0, (float)M_PI_2, (float)M_PI);
            //         HelperSyntheticMeshBuilder::addRandomness(mesh, 0.02);
        //   HelperSyntheticMeshBuilder::removeFaces(mesh, 100);
            HelperSyntheticMeshBuilder::removeFaces(mesh, 100);

            myMeshContainer->add(mesh);


            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_FAN_PLATE:
        {
            /* A facing plate cut as a fan, so every spoke ends on the apex, and the ring edges
            come in pairs parallel to each other and lying in the one plane of the plate. The apex
            is set at the centre of the view axis: any sight line through it satisfies all the
            spoke constraints at once, which is the plane of the lines through a point, a plane
            lying on the Klein quadric itself. The facets of the polytope are then not in general
            position, and the cut applied near the apex has to be read against a facet that is
            already there. */
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateRegularPolygon(6, 2);
            HelperSyntheticMeshBuilder::scale(mesh, 0.3f);
            HelperSyntheticMeshBuilder::rotate(mesh, 0, (float)M_PI_2, (float)M_PI);

            const MathVector3f apex = mesh->getVertices()[0];
            HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(-apex.x, -apex.y, -apex.z));

            myMeshContainer->add(mesh);
            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_HAIRLINE_SLOT:
        {
            /* Two facing plates, each pierced by a crack two thousandths across, the second slid
            sideways by half a crack so that the two cracks only partly line up. The two edges
            bounding one crack are parallel lines a hair apart in the same plane, so their
            hyperplanes are as close to duplicates as the arrangement allows without being equal,
            and the aperture they leave is far below the minimum aperture size: the tolerance alone
            decides what the answer is. */
            const float crack = 0.002f;

            for (int i = 0; i < 2; i++)
            {
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateSlot(0.0f, 0.0f, crack, crack);
                HelperSyntheticMeshBuilder::scale(mesh, 2.0f);
                HelperSyntheticMeshBuilder::rotate(mesh, 0, (float)M_PI_2, (float)M_PI);
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(0.33f * (float)i, 0.5f * crack * (float)i, 0.0f));
                myMeshContainer->add(mesh);
            }

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_ALIGNED_STACK:
        {
            /* Two plates hinged on the view axis itself, one a hair behind the other, opened like
            a partly shut book across the way the two query polygons face each other. The edges
            they present to the sight are the same line to within two thousandths, so the second
            plate cuts the polytope by a hyperplane repeating a facet it already carries, and the
            sight line down the middle of the axis is on the boundary of the answer rather than
            inside it. */
            const float offset = 0.002f;
            const float hinge[2] = { 0.35f, (float)M_PI - 0.35f };

            for (int i = 0; i < 2; i++)
            {
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateRegularGrid(0);
                HelperSyntheticMeshBuilder::scale(mesh, 0.5f);
                /* One edge of the plate is laid along the local x axis, so that the rotation
                about x hinges the plate on that edge and the edge stays on the view axis. */
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(0.0f, 0.25f, 0.0f));
                HelperSyntheticMeshBuilder::rotate(mesh, hinge[i], 0.0f, 0.0f);
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(0.15f * (float)i, 0.0f, offset * (float)i));
                myMeshContainer->add(mesh);
            }

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_REGULUS_FRAME:
        {
            /* Six slats, each of them a plate parallel to the two query polygons, set at six
            depths across the way between them and turned in their own plane by an angle that grows
            with the depth, so that the six stripes they cast run in six slightly different
            directions across the sight region. Their long axes are six generators of one ruling of
            the saddle z = x * y, and the lines of one ruling have the whole other ruling common to
            them, every one of those transversals running along the view axis, so the six
            constraints leave the search a flat lying on the quadric instead of pinning down a
            vertex. Lifting each slat two thousandths off the saddle, alternately up and down, takes
            the flat away and leaves the splitter a pair of extremal stabbing lines to tell apart.
            Being plates rather than blades seen edge on, they are wide enough to cover the sight
            region and block most of what goes through. */
            addRegulusSlats(myMeshContainer, 0.002f);

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_CUBE_ON_GRID:
        {
            /* A grid plate, whose interior edges are coplanar with the plate and parallel two by
            two, and a cube standing on it with one edge a thousandth aside one of those interior
            lines. Two occluders therefore contribute facets whose hyperplanes nearly coincide,
            which is the seam a real scene has wherever two meshes meet, and the silhouette filter
            keeps both because they belong to different meshes. */
            HelperTriangleMesh* plate = HelperSyntheticMeshBuilder::generateRegularGrid(1);
            HelperSyntheticMeshBuilder::scale(plate, 0.6f);
            HelperSyntheticMeshBuilder::rotate(plate, 0, (float)M_PI_2, (float)M_PI);
            myMeshContainer->add(plate);

            HelperTriangleMesh* cube = HelperSyntheticMeshBuilder::generateCube(0);
            HelperSyntheticMeshBuilder::scale(cube, 0.3f);
            /* The edges along z then lie at x and y of -0.15 and 0.15, so half a side brings two
            of them into the plane of the plate; the odd thousandth keeps one of them just off the
            plate's own interior edge instead of exactly on it, which is the near miss the search
            cannot resolve. */
            HelperSyntheticMeshBuilder::translate(cube, MathVector3f(0.15f, 0.151f, 0.0f));
            myMeshContainer->add(cube);

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_TRIANGLE_FAN_DISK:
        {
            /* A disk cut as a fan whose shared vertex is its center, one layer of elongated
            triangles, each a slender wedge from the center out to the rim. Twenty four of them all
            meet at the one point, and that point sits on the view axis where the sight lines are
            densest: any sight line through the center answers all the spoke constraints at once,
            which is the plane of the lines through a point, a plane lying on the Klein quadric
            itself. The rim edges face each other across the center, parallel and in the one plane
            of the disk. */
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateTriangleFan(24, 0);
            HelperSyntheticMeshBuilder::scale(mesh, 0.35f);
            HelperSyntheticMeshBuilder::rotate(mesh, 0, (float)M_PI_2, (float)M_PI);

            myMeshContainer->add(mesh);
            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_CUBE_GRID:
        {
            /* Five by five by five cubes on a regular lattice, every face axis aligned, two
            hundredths apart, so that the only way through is the lattice of gaps in three
            dimensions. Each face is parallel to twenty of its neighbours and its edges are collinear
            with theirs, so the arrangement carries whole families of facets whose hyperplanes agree
            to within the width of a gap, and a sight line threaded through one gap passes faces that
            cannot be told apart. */
            const int count = 5;
            const float side = 0.1f;
            const float pitch = 0.12f;

            for (int i = 0; i < count; i++)
            {
                for (int j = 0; j < count; j++)
                {
                    for (int k = 0; k < count; k++)
                    {
                        HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateCube(0);
                        HelperSyntheticMeshBuilder::scale(mesh, side);
                        HelperSyntheticMeshBuilder::translate(mesh,
                            MathVector3f(((float)i - (float)(count - 1) * 0.5f) * pitch,
                                         ((float)j - (float)(count - 1) * 0.5f) * pitch,
                                         ((float)k - (float)(count - 1) * 0.5f) * pitch));

                        myMeshContainer->add(mesh);
                    }
                }
            }

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_CRACKED_CUBES:
        {
            /* Two cubes of one size, all faces parallel to each other, four thousandths apart so
            that the two faces they turn to each other open a crack through the middle of the sight.
            Unlike a hole in a plate this is a slit with depth: a sight line has to hold its two
            thousandths of y across the whole width of the cubes to get through, and the two faces
            are the same plane to within the crack, so the second cube cuts the polytope with a
            hyperplane repeating a facet the first one already supplied. */
            const float crack = 0.004f;
            const float side = 0.4f;

            for (int i = 0; i < 2; i++)
            {
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateCube(0);
                HelperSyntheticMeshBuilder::scale(mesh, side);
                HelperSyntheticMeshBuilder::translate(mesh,
                    MathVector3f(0.0f, (i == 0 ? -1.0f : 1.0f) * (side * 0.5f + crack * 0.5f), 0.0f));

                myMeshContainer->add(mesh);
            }

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_OCCLUSION_FUSION:
        {
            /* Ten layers of five small plates each, every plate parallel to the two query polygons:
            each of the fifty plates blocks some lines, no single layer blocks the query, and it is
            the fusion of them that comes close to leaving nothing through, which is the answer no
            occluder can be asked for on its own. Being parallel plates stacked in rows, their edges
            run in families of parallel lines whose hyperplanes stay close to one another over the
            whole search. */
            addFusionLayers(myMeshContainer, 0.5f, 0.048f, 0.04f, 0.0f, 0.02f);

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_OCCLUSION_FUSION_BLOCKED:
        {
            /* The same ten turned layers, with the plates widened from half to nine tenths across
            and from a fiftyth to a seventh and a half high, the slits between them narrowed from
            four hundredths to two, and every second layer of an orientation given half a pitch of
            stagger. The rows then reach past the sight region in every direction they are turned
            to, and a ray that holds a slit at one depth has to jump six hundredths of height to
            hold one two tenths of depth further on, which is more than the two query polygons a
            fifth apart and four tenths of height wide allow it. The fusion closes, and the query is
            hidden by the pile rather than by any one plate in it. */
            addFusionLayers(myMeshContainer, 0.9f, 0.14f, 0.02f, 0.08f, 0.025f);

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_SPIKE:
        {
            /* A ball with thirty spikes standing out of it, a virus or a small cactus, centered on the
            view axis. Every spike is a thin tetrahedron whose apex is the center of the ball, so the
            three long edges of all of them run through that one point and the point is where the sight
            lines are densest: the facets they cut are the facets of the lines through a point, a plane
            lying on the Klein quadric, and the sight line down the axis itself, which goes through
            that point, answers all of them at once. The spikes stand out in five rings of six, two
            rings about each pole and one about the equator, so that the polar ones point almost down
            the axis, and each ring is turned half a step from the one before. A spike reaches twice the
            radius of the ball: the half inside it is hidden, the half outside widens from one hundredth
            at the surface to two at the tip, the club of a virus spike. Its three edges are a cluster
            of nearly identical facets, and the ninety of them a family that no tolerance sets apart
            from another. */
            const float ballRadius = 0.15f;
            const float needleLength = 0.30f;
            const float needleRadius = 0.02f;
            const float rings[5] = { 0.3f, 0.75f, (float)M_PI_2, (float)M_PI - 0.75f, (float)M_PI - 0.3f };

            HelperTriangleMesh* ball = HelperSyntheticMeshBuilder::generateSphere(1);
            HelperSyntheticMeshBuilder::scale(ball, ballRadius);
            myMeshContainer->add(ball);

            for (int ring = 0; ring < 5; ring++)
            {
                for (int j = 0; j < 6; j++)
                {
                    const float azimuth = 2.f * (float)M_PI * (float)j / 6.f
                        + (ring % 2 == 0 ? 0.0f : (float)M_PI / 6.f);

                    /* Turning the needle about x by the polar angle tips its axis out of z, and the
                    roll afterwards swings that axis around the view axis, which is how the ring is
                    completed. */
                    HelperTriangleMesh* needle = HelperSyntheticMeshBuilder::generateSpike(needleLength, needleRadius);
                    HelperSyntheticMeshBuilder::rotate(needle, rings[ring], 0.0f, azimuth);

                    myMeshContainer->add(needle);
                }
            }

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_SPIRAL:
        {
            /* The regulus frame carried all the way round: twelve plates parallel to the two query
            polygons, at twelve depths across the corridor, each one turned in its own plane a
            thirtieth of a full turn further than the last, so that the stripe it casts has swept
            thirty degrees on from the previous and the twelve together have gone the whole way
            round. Their long axes are twelve generators of one ruling of the saddle z = x * y,
            lifted two thousandths off it one plate up and two down, so the flat of common
            transversals the ruling leaves is only just taken away, and the stripes cover the sight
            region in every direction at once. */
            const float plate[12] = { -0.55f, -0.45f, -0.35f, -0.25f, -0.15f, -0.05f,
                                       0.05f,  0.15f,  0.25f,  0.35f,  0.45f,  0.55f };
            const float lift = 0.002f;

            for (int i = 0; i < 12; i++)
            {
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateBar(1.6f, 0.16f);
                HelperSyntheticMeshBuilder::rotate(mesh, 0, (float)M_PI_2, (float)M_PI);
                HelperSyntheticMeshBuilder::rotate(mesh, 2.f * (float)M_PI * (float)i / 12.f, 0.0f, 0.0f);
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(plate[i], 0.0f, (i % 2 == 0 ? lift : -lift)));

                myMeshContainer->add(mesh);
            }

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_FOUR_PILLARS:
        {
            /* Four cubes at mid depth, one at each corner of the two query squares (four vertices, a
            size of two tenths: the case files of this scene), each with its outer edge along the view
            axis on the line that joins a corner of the source to the same corner of the receiver. That
            line is an extremal stabbing line on far more than four hyperplanes: two edges of each square
            meet at its ends, the cube edge lies on it, and the two cube edges at each end of that one
            cross it. The corners are read from DemoHelper::generatePolygon itself, so the alignment is
            the float rounding of the two squares, and the side is a power of two, so the outer faces of a
            cube fall on the corner exactly. */
            const float side = 0.0625f;
            const float half = 0.5f * side;
            std::vector<float> corners;
            DemoHelper::generatePolygon(corners, 4, 0.2f, 0.0f, 1.0f);

            for (size_t i = 0; i + 2 < corners.size(); i += 3)
            {
                const float y = corners[i + 1];
                const float z = corners[i + 2];
                addCube(myMeshContainer, MathVector3f(0.0f, y - (y > 0 ? half : -half), z - (z > 0 ? half : -half)), side);
            }

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_COMMON_TRANSVERSAL:
        {
            /* Five thin plates facing the query polygons at five depths, each with one of its long edges
            through the view axis, and turned about it a fifth of a half turn further than the last. The
            view axis meets the five edge lines: four lines in general position have at most two common
            transversals, so a fifth one through such a line is the degeneracy, a vertex on five
            hyperplanes and the quadric. The plates are a fifth of a unit apart and two hundredths thick:
            they never meet. With the directional light the axis is the direction of the rays itself. */
            const float depth[5] = { -0.6f, -0.3f, 0.0f, 0.3f, 0.6f };
            const float thickness = 0.02f;

            for (int i = 0; i < 5; i++)
            {
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateBar(0.3f, thickness);
                /* Half a thickness across puts one long edge on the local y axis, through the origin,
                which the turns keep in place: the edge then crosses the view axis at the depth of the
                plate. */
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(0.5f * thickness, 0.0f, 0.0f));
                HelperSyntheticMeshBuilder::rotate(mesh, 0, (float)M_PI_2, (float)M_PI);
                HelperSyntheticMeshBuilder::rotate(mesh, (float)M_PI * (float)i / 5.0f, 0.0f, 0.0f);
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(depth[i], 0.0f, 0.0f));
                myMeshContainer->add(mesh);
            }

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_DIAGONAL_CUBES:
        {
            /* Three cubes threaded on the view axis by a body diagonal, apart from each other. The axis
            goes through two opposite vertices of each, six vertices, and so meets eighteen edge lines.
            All three are turned the same way, and seen along the axis each one is the same regular
            hexagon: with the directional light, the three silhouettes give the same constraints three
            times over. The turn is written as the frame of the diagonal rather than as angles, so that
            the two vertices on the diagonal land on the axis to the rounding. */
            const float side = 0.15f;
            const float centers[3] = { -0.4f, 0.0f, 0.4f };
            const float a = 1.0f / sqrtf(3.0f);
            const float b = 1.0f / sqrtf(2.0f);
            const float c = 1.0f / sqrtf(6.0f);

            for (int i = 0; i < 3; i++)
            {
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateCube(0);
                HelperSyntheticMeshBuilder::scale(mesh, side);
                for (MathVector3f& v : mesh->getVertices())
                {
                    /* The rows: the diagonal (1, 1, 1), then two directions across it. */
                    v = MathVector3f(a * (v.x + v.y + v.z), b * (v.x - v.y), c * (v.x + v.y - 2.0f * v.z));
                }
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(centers[i], 0.0f, 0.0f));
                myMeshContainer->add(mesh);
            }

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_COPLANAR_CHECKERBOARD:
        {
            /* Five rows of four cubes across the view axis, the cubes of a row two hundredths apart and
            the rows a fifth apart, each cube set on the plane z = 0 from above or hung under it from
            below, in a checkerboard. Every edge of a face on that plane meets every line in the plane,
            so the lines of z = 0, a plane lying on the Klein quadric, answer all these constraints at
            once, and the sight lines in it graze twenty cubes from both sides. The side is a power of two
            and the faces fall on z = 0 exactly. */
            const float side = 0.125f;
            const float half = 0.5f * side;
            const float rows[5] = { -0.6f, -0.3f, 0.0f, 0.3f, 0.6f };
            const float columns[4] = { -0.2109375f, -0.0703125f, 0.0703125f, 0.2109375f };

            for (int i = 0; i < 5; i++)
            {
                for (int j = 0; j < 4; j++)
                {
                    addCube(myMeshContainer, MathVector3f(rows[i], columns[j], (i + j) % 2 == 0 ? half : -half), side);
                }
            }

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_LIGHT_ON_EDGE_LINE:
        {
            /* For the point light at the center of the source, on the view axis. One cube has an edge on
            the view axis, and so on a line through the light: every ray of the light meets that line,
            and the whole pencil lies in its hyperplane. The two faces along that edge are seen edge on.
            The other cube, on the other side of the axis and further, has its top face in the plane
            z = 0, which holds the light: a face seen edge on with no edge through the light. Sides of a
            power of two: the edge and the face are on the axis and the plane exactly. With the area light
            the same scene is the control, with nothing special about the source. */
            const float side = 0.125f;
            const float half = 0.5f * side;
            addCube(myMeshContainer, MathVector3f(-0.25f, half, half), side);
            addCube(myMeshContainer, MathVector3f(0.25f, -0.125f, -half), side);

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_HOMOTHETIC_CUBES:
        {
            /* Two cubes, the second the image of the first by the homothety of ratio two about the point
            light (the center of the source, at (-1, 0, 0)). Seen from the light, every silhouette edge of
            the far cube lies in the plane of an edge of the near one: the shadow edges coincide, and the
            far cube is hidden exactly, its whole outline grazing. The near cube spans x from -0.44 to
            -0.36, the far one from 0.12 to 0.28: they are far apart. With the area light the same scene
            is the control. */
            const MathVector3f light(-1.0f, 0.0f, 0.0f);
            HelperTriangleMesh* nearCube = addCube(myMeshContainer, light + MathVector3f(0.6f, 0.05f, 0.03f), 0.08f);

            HelperTriangleMesh* farCube = HelperSyntheticMeshBuilder::generateCube(0);
            farCube->getVertices() = nearCube->getVertices();
            for (MathVector3f& v : farCube->getVertices())
            {
                v = light + (v - light) * 2.0f;
            }
            myMeshContainer->add(farCube);

            rescale = false;
        }break;

        case DemoConfiguration::DEGENERATE_EXACT_REGULUS:
        {
            /* The regulus frame without its lift: the long axes of the six slats are six generators of
            one ruling of the saddle z = x * y, and the lines meeting three of them are the whole other
            ruling, which meets the other three as well. The intersection of the hyperplanes is a line
            lying on the Klein quadric, a continuum of common transversals where the lifted frame has a
            pair of extremal stabbing lines. The slats are a fifth apart and do not touch. */
            addRegulusSlats(myMeshContainer, 0.0f);

            rescale = false;
        }break;

        case DemoConfiguration::MODEL_ABACUS:
        case DemoConfiguration::MODEL_BIRCH01:
        case DemoConfiguration::MODEL_CAVATAP2:
        case DemoConfiguration::MODEL_CENTERPLANT:
        case DemoConfiguration::MODEL_CENTERPLANT3:
        case DemoConfiguration::MODEL_CERCLE:
        case DemoConfiguration::MODEL_CHAINLNK:
        case DemoConfiguration::MODEL_CONE:
        case DemoConfiguration::MODEL_DNA:
        case DemoConfiguration::MODEL_GLASSES:
        case DemoConfiguration::MODEL_HAND:
        case DemoConfiguration::MODEL_SMALL:
        case DemoConfiguration::MODEL_SPHERE_WITH_HOLES:
        case DemoConfiguration::MODEL_SPHERE_WITH_HOLES2:
        case DemoConfiguration::MODEL_TENNIS_RACKET:
        case DemoConfiguration::MODEL_CACTUS:
        {
            /* The models shipped in demo/data, each one read as it stands and brought to the unit
            box by the rescale below, so that whatever units a file was written in, the thing set
            between the two query polygons is one box wide. Faces left degenerate by the reading are
            dropped on the way in, which is what the hand built scenes never need and real data
            often does. A file that is not there gives no scene at all rather than an empty box. */
            if (!DemoHelper::load(myMeshContainer, DemoHelper::dataFolder() + "/" + DemoConfiguration::modelName(s), true))
                return nullptr;

            rescale = true;
        }break;
        }
    if (rescale)
    {
        HelperSyntheticMeshBuilder::rescaleToUnitBox(myMeshContainer);
    }
    HelperSyntheticMeshBuilder::scale(myMeshContainer, globalScalingFactor);

    return myMeshContainer;
}

GeometryOccluderSet* DemoHelper::createOccluderSet(HelperTriangleMeshContainer* aContainer)
{
    GeometryOccluderSet* occluderSet = new GeometryOccluderSet();
    for (size_t index = 0; index < aContainer->getGeometryCount(); index++)
    {
        GeometryDiscreteMeshDescription* info = aContainer->createTriangleMeshDescription(index);
        occluderSet->addOccluder(info);
    }
    occluderSet->prepare();

    return occluderSet;
}

void DemoHelper::getDefaultOrientation(DemoConfiguration::SCENE_TYPE s, float& theta, float& phi)
{
    /* One entry per scene, to be tuned scene by scene: all start standing the x axis of the test cases on z. */
    theta = 0.0f;
    phi = (float)M_PI_2;
    switch (s)
    {
    default:
        break;
    }
}

void DemoHelper::transformOccluders(HelperTriangleMeshContainer* container, const DemoConfiguration& configuration)
{
    HelperSyntheticMeshBuilder::scale(container, configuration.occluderScaling);
    HelperSyntheticMeshBuilder::rotate(container, configuration.occluderRotationX, configuration.occluderRotationY, configuration.occluderRotationZ);
}

HelperTriangleMeshContainer* DemoHelper::createRegionScene(const DemoConfiguration& configuration)
{
    HelperTriangleMeshContainer* container = createScene(configuration.sceneIndex, configuration.globalScaling);
    if (container != nullptr)
    {
        transformOccluders(container, configuration);
    }
    return container;
}

HelperTriangleMeshContainer* DemoHelper::createLightingScene(const DemoConfiguration& configuration)
{
    HelperTriangleMeshContainer* container = createScene(configuration.sceneIndex, configuration.globalScaling);
    if (container == nullptr)
    {
        return nullptr;
    }

    float theta = 0.0f, phi = 0.0f;
    getDefaultOrientation(configuration.sceneIndex, theta, phi);

    /* The scale commutes with the rotations: the default orientation, then the occluder transform, as in the region
    scene. */
    HelperSyntheticMeshBuilder::rotate(container, 0.0f, phi, theta);
    transformOccluders(container, configuration);

    // set on the ground: the lowest point of the occluders at the height occluderHeight above the receiver (z = 0)
    float zMin = 0.0f, zMax = 0.0f;
    getHeightRange(container, zMin, zMax);
    HelperSyntheticMeshBuilder::translate(container, MathVector3f(0.0f, 0.0f, configuration.occluderHeight * configuration.globalScaling - zMin));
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
    return aMode == SHADOW_DISCONTINUITY ? "SHADOW DISCONTINUITY" : aMode == SCENE_RENDERING ? "SCENE RENDERING" : "REGION VISIBILITY";
}

VisibilityExactQueryConfiguration::LightType DemoConfiguration::getLightType() const
{
    if (isLightingLayout())
    {
        switch (lightKind)
        {
        case DIRECTIONAL: return VisibilityExactQueryConfiguration::DIRECTIONAL_LIGHT;
        case POINT: return pencilCoordinates ? VisibilityExactQueryConfiguration::POINT_LIGHT : VisibilityExactQueryConfiguration::AREA_LIGHT;
        default: return VisibilityExactQueryConfiguration::AREA_LIGHT;
        }
    }
    return isPencilChoiceAvailable() && pencilCoordinates ? VisibilityExactQueryConfiguration::POINT_LIGHT : VisibilityExactQueryConfiguration::AREA_LIGHT;
}

bool DemoConfiguration::isSourceSwapped() const
{
    return getLightType() == VisibilityExactQueryConfiguration::POINT_LIGHT && mode == REGION_VISIBILITY && vertexCount1 == 1 && vertexCount0 != 1;
}

size_t DemoConfiguration::getSourceVertexCount() const
{
    if (isLightingLayout())
    {
        /* A point light is its single vertex. The directional light keeps a polygon: its rays run parallel to the
        line from its center to the receiver's, and the screen of the query is cut from both polygons, which needs
        3 vertices each (PluckerPolytopeBuilder::addDirectionalScreenCell). */
        switch (lightKind)
        {
        case POINT: return 1;
        case DIRECTIONAL: return std::max<size_t>(areaLightVertexCount, 3);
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
        return lightKind == POINT;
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
    return d;
}

void DemoConfiguration::setMode(Mode aMode)
{
    const DemoConfiguration d = defaultsFor(aMode);
    mode = aMode;
    solverType = d.solverType;
    enlargedReceiver = d.enlargedReceiver;
    display.samplingLines = d.display.samplingLines;
    display.stabbingLines = d.display.stabbingLines;
}

void DemoConfiguration::resetSection(Section section)
{
    const DemoConfiguration d = defaultsFor(mode);
    switch (section)
    {
    case SECTION_SCENE:
        sceneIndex = d.sceneIndex;
        resetSection(SECTION_OCCLUDERS);
        break;
    case SECTION_OCCLUDERS:
        occluderScaling = d.occluderScaling;
        occluderRotationX = d.occluderRotationX;
        occluderRotationY = d.occluderRotationY;
        occluderRotationZ = d.occluderRotationZ;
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
        break;
    case SECTION_DISPLAY:
        display = d.display;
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
        display.softShadowMethod = d.display.softShadowMethod;
        display.softShadowSamples = d.display.softShadowSamples;
        display.softShadowSupersampling = d.display.softShadowSupersampling;
        display.rayTracing = d.display.rayTracing;
        break;
    case SECTION_SCENE_RENDERING:
        sceneGrouping = d.sceneGrouping;
        sceneGround = d.sceneGround;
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
        globalScaling = d.globalScaling;
        silhouetteOptimisation = d.silhouetteOptimisation;
        pencilCoordinates = d.pencilCoordinates;
#if EMBREE
        embree = d.embree;
#endif
        break;
    }
}

void DemoConfiguration::displaySettings()
{
    std::cout << std::endl << "Current Demo Settings: " << std::endl;

    std::cout << "  [OccluderSet index:" << sceneIndex << "]";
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
        "mode", "vertexCount0", "vertexCount1", "silhouetteOptimisation",
        "normalizationType", "scaling0", "scaling1", "phi0", "eta0", "phi1", "eta1", "sceneIndex", "globalScaling",
        "precisionType", "solverType", "monteCarlo", "tolerance", "minimumApertureEnabled", "minimumApertureSize", "confidenceValue",
        "expected", "occluderOrdering", "orderingRayCount", "measureSamples", "largeOccluders",
        "lightKind", "areaLightVertexCount", "pencilCoordinates",
        "sourceTheta", "sourcePhi", "sourceRadius", "receiverRotation", "occluderHeight",
        "occluderRotationX", "occluderRotationY", "occluderRotationZ", "occluderScaling",
        "enlargedReceiver", "shadowArcs", "view",
        /* The keys of the case files of before the two modes, still in the test case folder until the tests are
        refactored: "scaling" and "normalization" are read, the others are known and ignored. */
        "scaling", "normalization", "phi", "eta", "detectApertureOnly", "directionalLight", "lightType", "lightingLayout",
        "shadowDiscontinuities", "optimisedRepresentativeLine",
        // the receiver of the shadow mode is now on the ground, the occluders take the height (occluderHeight)
        "receiverHeight"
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

    /* Enum fields are stored as their numeric value, as in the previous text format, and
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
    root["sceneIndex"] = sceneIndex;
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
    root["sceneRendering"] = { { "grouping", sceneGrouping }, { "ground", sceneGround }, { "maxSeconds", sceneMaxSeconds }, { "threads", sceneThreads } };

    root["monteCarlo"] = monteCarlo;
    root["minimumApertureEnabled"] = minimumApertureEnabled;
    root["minimumApertureSize"] = minimumApertureSize;
    root["confidenceValue"] = confidenceValue;

    root["solverType"] = solverType;
    root["occluderOrdering"] = int(occluderOrdering);
    root["orderingRayCount"] = orderingRayCount;
    root["measureSamples"] = measureSamples;
    root["largeOccluders"] = largeOccluders;
    root["precisionType"] = precisionType;
    root["normalizationType"] = int(normalization);
    root["tolerance"] = tolerance;
    root["globalScaling"] = asJsonNumber(globalScaling);
    root["silhouetteOptimisation"] = silhouetteOptimisation;
    root["pencilCoordinates"] = pencilCoordinates;
#if EMBREE
    root["embree"] = embree;
#endif

    /* Only written when set: a file exported straight from the interface carries no
    expectation, and its absence must not show up as an empty key. */
    if (!expected.empty())
        root["expected"] = expected;

    nlohmann::json view;
    view["editMode"] = editMode;
    nlohmann::json flags;
    forEachDisplayFlag(display, [&flags](const char* key, const bool& value) { flags[key] = value; });
    view["display"] = flags;
    view["softShadow"] = { { "shading", display.softShadowShading },
        { "method", display.softShadowMethod }, { "samples", display.softShadowSamples },
        { "supersampling", display.softShadowSupersampling }, { "rayTracing", display.rayTracing } };
    if (hasViewMatrix)
    {
        view["matrix"] = viewMatrix;
    }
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

const char* DemoConfiguration::sceneName(SCENE_TYPE scene)
{
    /* Same order as the SCENE_TYPE enumerators and as the Scene combo of the interface. */
    static const char* names[] =
    {
        "SINGLE_TRIANGLE_01", "SINGLE_TRIANGLE_02", "SINGLE_TRIANGLE_03", "SINGLE_TRIANGLE_04",
        "SLOT_OFF_AXIS_01", "SLOT_OFF_AXIS_02", "SLOT_OFF_AXIS_03", "SLOT_OFF_AXIS_04", "SLOT_OFF_AXIS_05",
        "SLOT_ON_AXIS_01", "SPHERE_WITH_HOLES", "REGULAR_GRID", "NOISY_SPHERE", "SIMPLE_CUBE",
        "NOISY_CUBE", "CUBES_AND_GRID", "CUBES_AND_GRID_100",
        "DEGENERATE_FAN_PLATE", "DEGENERATE_HAIRLINE_SLOT", "DEGENERATE_ALIGNED_STACK",
        "DEGENERATE_REGULUS_FRAME", "DEGENERATE_CUBE_ON_GRID",
        "DEGENERATE_TRIANGLE_FAN_DISK", "DEGENERATE_CUBE_GRID", "DEGENERATE_CRACKED_CUBES",
        "DEGENERATE_OCCLUSION_FUSION", "DEGENERATE_SPIKE", "DEGENERATE_SPIRAL",
        "DEGENERATE_OCCLUSION_FUSION_BLOCKED",
        "MODEL_ABACUS", "MODEL_BIRCH01", "MODEL_CAVATAP2", "MODEL_CENTERPLANT", "MODEL_CENTERPLANT3",
        "MODEL_CERCLE", "MODEL_CHAINLNK", "MODEL_CONE", "MODEL_DNA", "MODEL_GLASSES", "MODEL_HAND",
        "MODEL_SMALL", "MODEL_SPHERE_WITH_HOLES", "MODEL_SPHERE_WITH_HOLES2", "MODEL_TENNIS_RACKET",
        "DEGENERATE_FOUR_PILLARS", "DEGENERATE_COMMON_TRANSVERSAL", "DEGENERATE_DIAGONAL_CUBES",
        "DEGENERATE_COPLANAR_CHECKERBOARD", "DEGENERATE_LIGHT_ON_EDGE_LINE", "DEGENERATE_HOMOTHETIC_CUBES",
        "DEGENERATE_EXACT_REGULUS", "MODEL_CACTUS"
    };

    const size_t count = sizeof(names) / sizeof(names[0]);
    static_assert(count == DemoConfiguration::COUNT, "one name per scene, in the order of SCENE_TYPE");
    return scene >= 0 && static_cast<size_t>(scene) < count ? names[scene] : "UNKNOWN_SCENE";
}

const char* DemoConfiguration::modelName(SCENE_TYPE scene)
{
    /* The files of demo/data, from the first MODEL_* scene on, in the order of that block. The
    names are the ones the folder holds, capitalisation and all, so that a scene can be matched to
    its file at a glance. */
    static const char* files[] =
    {
        "abacus.obj", "BIRCH01.obj", "CAVATAP2.obj", "centerplant.obj", "centerplant3.obj",
        "cercle.obj", "CHAINLNK.obj", "cone.obj", "DNA.obj", "GLASSES.obj", "hand.obj",
        "small.obj", "sphereWithHoles.obj", "sphereWithHoles2.obj", "tennis-racket.obj"
    };

    const size_t first = MODEL_ABACUS;
    const size_t count = sizeof(files) / sizeof(files[0]);
    static_assert(static_cast<size_t>(MODEL_TENNIS_RACKET - MODEL_ABACUS) + 1 == count, "one file per model scene");

    // the model added after the block, at the end of SCENE_TYPE
    if (scene == MODEL_CACTUS)
        return "cactus.obj";

    return scene >= 0 && static_cast<size_t>(scene) >= first
        && static_cast<size_t>(scene) < first + count ? files[static_cast<size_t>(scene) - first] : "";
}

std::string DemoConfiguration::caseFileName() const
{
    /* The mode and the scene, then one segment per setting that differs from the default of a configuration of the
    same mode: the name stays short, and two different setups still never share it. */
    const DemoConfiguration d = defaultsFor(mode);

    std::ostringstream file;
    file << (mode == SHADOW_DISCONTINUITY ? "shadow" : mode == SCENE_RENDERING ? "scene" : "region") << "__" << tolowerCopy(sceneName(sceneIndex));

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
        segment(lightKind != d.lightKind, "", lights[lightKind]);
        segment(lightKind != POINT && (areaLightVertexCount != d.areaLightVertexCount || scaling0 != d.scaling0),
            "l", pair(std::to_string(areaLightVertexCount), fileNameTag(scaling0)));
        segment(sourceTheta != d.sourceTheta || sourcePhi != d.sourcePhi || sourceRadius != d.sourceRadius,
            "st", pair(pair(fileNameTag(sourceTheta), fileNameTag(sourcePhi)), fileNameTag(sourceRadius)));
        segment(vertexCount1 != d.vertexCount1 || scaling1 != d.scaling1 || receiverRotation != d.receiverRotation,
            "rc", pair(pair(std::to_string(vertexCount1), fileNameTag(scaling1)), fileNameTag(receiverRotation)));
        segment(occluderHeight != d.occluderHeight, "oh", fileNameTag(occluderHeight));
        if (mode == SCENE_RENDERING)
        {
            segment(sceneGrouping != d.sceneGrouping, "grp", std::to_string(sceneGrouping));
            segment(sceneGround != d.sceneGround, "gnd", sceneGround ? "1" : "0");
        }
        // the scene mode enlarges only the ground: without it, the flag changes nothing
        segment(enlargedReceiver != d.enlargedReceiver && (mode != SCENE_RENDERING || sceneGround), "enl", enlargedReceiver ? "1" : "0");
        if (mode == SHADOW_DISCONTINUITY)
            segment(shadowArcs != d.shadowArcs, "arc", shadowArcs ? "1" : "0");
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
    segment(globalScaling != d.globalScaling, "gs", fileNameTag(globalScaling));
    segment(silhouetteOptimisation != d.silhouetteOptimisation, "sil", "0");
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
    readEnum(root, "lightKind", lightKind, LIGHT_KIND_COUNT);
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
    readEnum(root, "sceneIndex", sceneIndex, DemoConfiguration::COUNT);
    readNumber(root, "globalScaling", globalScaling);
    readEnum(root, "precisionType", precisionType, VisibilityExactQueryConfiguration::PRECISION_COUNT);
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
    readBool(root, "shadowArcs", shadowArcs);
    if (root.contains("sceneRendering") && root["sceneRendering"].is_object())
    {
        const nlohmann::json& scene = root["sceneRendering"];
        readNumber(scene, "grouping", sceneGrouping);
        sceneGrouping = std::max(0, std::min(1, sceneGrouping));
        readBool(scene, "ground", sceneGround);
        readNumber(scene, "maxSeconds", sceneMaxSeconds);
        sceneMaxSeconds = std::max(0.0, sceneMaxSeconds);
        readNumber(scene, "threads", sceneThreads);
        sceneThreads = std::max(0, sceneThreads);
    }

    /* The view: without it, or without its matrix, the demo keeps its display and resets the camera. */
    hasViewMatrix = false;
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
            readNumber(image, "method", display.softShadowMethod);
            readNumber(image, "samples", display.softShadowSamples);
            readNumber(image, "supersampling", display.softShadowSupersampling);
            readNumber(image, "rayTracing", display.rayTracing);
            display.rayTracing = std::max(0, std::min(int(DemoDisplayOptions::RAY_TRACING_COUNT) - 1, display.rayTracing));
#ifndef EMBREE
            if (display.rayTracing == DemoDisplayOptions::RAY_TRACING_EMBREE)
                display.rayTracing = DemoDisplayOptions::RAY_TRACING_DEFAULT;
#endif
            display.softShadowSupersampling = std::max(1, std::min(8, display.softShadowSupersampling));
            display.softShadowMethod = std::max(0, std::min(1, display.softShadowMethod));
            display.softShadowSamples = std::max(1, std::min(4096, display.softShadowSamples));
            display.softShadowShading = std::max(0, std::min(1, display.softShadowShading));
        }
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

#endif
#ifdef ENABLE_MPFR
    case VisibilityExactQueryConfiguration::MPFR:
        stream << "MPFR " << MathArithmetic<MathMpfr>::bitsCount() << " bits; tol = " << MathArithmetic<MathMpfr>::Tolerance();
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
    std::cout << method << " [SceneIndex : " << sceneIndex << ", scaling: " << globalScaling << std::endl;
    std::cout << ", v0: " << vertexCount0 << ", vv1: " << vertexCount1 << "; phi: " << phi0 << ", " << phi1 << "; eta: " << eta0 << ", " << eta1;
    std::cout << "; precision: "<< toStr(precisionType) <<"; tolerance:" << tolerance << "; normalization: " << normalizationName(normalization) << "] ";
}

/* toStr spells the enums out for the console ("double 64 bits; tol = 1e-11"), which
makes unreadable and space ridden file names, so the names use short codes. */
std::string DemoHelper::precisionTag(VisibilityExactQueryConfiguration::PrecisionType precision)
{
    const std::string name = tolowerCopy(DemoConfiguration::toStr(precision));

    if (name.find("leda") != std::string::npos) return "LEDA";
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

std::vector<std::string> DemoHelper::listTestCaseFiles(const std::string& folder, bool withLightingLayout)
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

    if (!withLightingLayout)
    {
        files.erase(std::remove_if(files.begin(), files.end(),
            [](const std::string& name) { return name.find(cLightingTag) != std::string::npos || name.compare(0, 8, "shadow__") == 0; }), files.end());
    }

    /* The list is what the interface shows, so it must come out in the same order every
    time; readdir has no ordering promise. */
    std::sort(files.begin(), files.end());
    return files;
}
