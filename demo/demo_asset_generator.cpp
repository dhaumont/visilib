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
#include <algorithm>
#include <cmath>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <vector>

#ifdef _WIN32
#include <direct.h>
#else
#include <sys/stat.h>
#include <sys/types.h>
#endif

#include "demo_asset_generator.h"
#include "demo_helper.h"
#include "demo_occluders_scene.h"
#include "math_vector_3.h"
#include "helper_triangle_mesh_container.h"
#include "helper_geometry_scene_reader.h"
#include "helper_synthetic_mesh_builder.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
    /* The generated scenes, in the order of the scene enum of the demo before the scenes became files. Each one is
    written as an .obj and a .json of the same stem, its name in lower case. */
    enum Scene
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
        DEGENERATE_FOUR_PILLARS,
        DEGENERATE_COMMON_TRANSVERSAL,
        DEGENERATE_DIAGONAL_CUBES,
        DEGENERATE_COPLANAR_CHECKERBOARD,
        DEGENERATE_LIGHT_ON_EDGE_LINE,
        DEGENERATE_HOMOTHETIC_CUBES,
        DEGENERATE_EXACT_REGULUS,
        ANTIPENUMBRA_DC2,
        ANTIPENUMBRA_GOOD4
    };

    struct GeneratedScene
    {
        Scene scene;
        const char* name;
    };

    const GeneratedScene cGeneratedScenes[] =
    {
        { SINGLE_TRIANGLE_01, "SINGLE_TRIANGLE_01" },
        { SINGLE_TRIANGLE_02, "SINGLE_TRIANGLE_02" },
        { SINGLE_TRIANGLE_03, "SINGLE_TRIANGLE_03" },
        { SINGLE_TRIANGLE_04, "SINGLE_TRIANGLE_04" },
        { SLOT_OFF_AXIS_01, "SLOT_OFF_AXIS_01" },
        { SLOT_OFF_AXIS_02, "SLOT_OFF_AXIS_02" },
        { SLOT_OFF_AXIS_03, "SLOT_OFF_AXIS_03" },
        { SLOT_OFF_AXIS_04, "SLOT_OFF_AXIS_04" },
        { SLOT_OFF_AXIS_05, "SLOT_OFF_AXIS_05" },
        { SLOT_ON_AXIS_01, "SLOT_ON_AXIS_01" },
        { SPHERE_WITH_HOLES, "SPHERE_WITH_HOLES" },
        { REGULAR_GRID, "REGULAR_GRID" },
        { NOISY_SPHERE, "NOISY_SPHERE" },
        { SIMPLE_CUBE, "SIMPLE_CUBE" },
        { NOISY_CUBE, "NOISY_CUBE" },
        { CUBES_AND_GRID, "CUBES_AND_GRID" },
        { CUBES_AND_GRID_100, "CUBES_AND_GRID_100" },
        { DEGENERATE_FAN_PLATE, "DEGENERATE_FAN_PLATE" },
        { DEGENERATE_HAIRLINE_SLOT, "DEGENERATE_HAIRLINE_SLOT" },
        { DEGENERATE_ALIGNED_STACK, "DEGENERATE_ALIGNED_STACK" },
        { DEGENERATE_REGULUS_FRAME, "DEGENERATE_REGULUS_FRAME" },
        { DEGENERATE_CUBE_ON_GRID, "DEGENERATE_CUBE_ON_GRID" },
        { DEGENERATE_TRIANGLE_FAN_DISK, "DEGENERATE_TRIANGLE_FAN_DISK" },
        { DEGENERATE_CUBE_GRID, "DEGENERATE_CUBE_GRID" },
        { DEGENERATE_CRACKED_CUBES, "DEGENERATE_CRACKED_CUBES" },
        { DEGENERATE_OCCLUSION_FUSION, "DEGENERATE_OCCLUSION_FUSION" },
        { DEGENERATE_SPIKE, "DEGENERATE_SPIKE" },
        { DEGENERATE_SPIRAL, "DEGENERATE_SPIRAL" },
        { DEGENERATE_OCCLUSION_FUSION_BLOCKED, "DEGENERATE_OCCLUSION_FUSION_BLOCKED" },
        { DEGENERATE_FOUR_PILLARS, "DEGENERATE_FOUR_PILLARS" },
        { DEGENERATE_COMMON_TRANSVERSAL, "DEGENERATE_COMMON_TRANSVERSAL" },
        { DEGENERATE_DIAGONAL_CUBES, "DEGENERATE_DIAGONAL_CUBES" },
        { DEGENERATE_COPLANAR_CHECKERBOARD, "DEGENERATE_COPLANAR_CHECKERBOARD" },
        { DEGENERATE_LIGHT_ON_EDGE_LINE, "DEGENERATE_LIGHT_ON_EDGE_LINE" },
        { DEGENERATE_HOMOTHETIC_CUBES, "DEGENERATE_HOMOTHETIC_CUBES" },
        { DEGENERATE_EXACT_REGULUS, "DEGENERATE_EXACT_REGULUS" },
        { ANTIPENUMBRA_DC2, "ANTIPENUMBRA_DC2" },
        { ANTIPENUMBRA_GOOD4, "ANTIPENUMBRA_GOOD4" }
    };

    /* The models of the data folder, read as they stand and brought to the unit box: only a description is written
    for them, pointing at the file one folder up. */
    struct ImportedModel
    {
        const char* name;
        const char* file;
    };

    const ImportedModel cImportedModels[] =
    {
        { "MODEL_ABACUS", "abacus.obj" },
        { "MODEL_BIRCH01", "BIRCH01.obj" },
        { "MODEL_CAVATAP2", "CAVATAP2.obj" },
        { "MODEL_CENTERPLANT", "centerplant.obj" },
        { "MODEL_CENTERPLANT3", "centerplant3.obj" },
        { "MODEL_CERCLE", "cercle.obj" },
        { "MODEL_CHAINLNK", "CHAINLNK.obj" },
        { "MODEL_CONE", "cone.obj" },
        { "MODEL_DNA", "DNA.obj" },
        { "MODEL_GLASSES", "GLASSES.obj" },
        { "MODEL_HAND", "hand.obj" },
        { "MODEL_SMALL", "small.obj" },
        { "MODEL_SPHERE_WITH_HOLES", "sphereWithHoles.obj" },
        { "MODEL_SPHERE_WITH_HOLES2", "sphereWithHoles2.obj" },
        { "MODEL_TENNIS_RACKET", "tennis-racket.obj" },
        { "MODEL_CACTUS", "cactus.obj" }
    };

    std::string lowerCase(const std::string& aText)
    {
        std::string result = aText;
        for (char& c : result)
        {
            if (c >= 'A' && c <= 'Z') c = char(c - 'A' + 'a');
        }
        return result;
    }

    /* A seed of its own for each scene, from its name: the scenes drawing on rand() (noise, removed faces, random
    positions) come out the same on every run whatever was generated before, and adding a scene changes no other. */
    unsigned seedOf(const std::string& aStem)
    {
        unsigned hash = 2166136261u;
        for (char c : aStem)
        {
            hash = (hash ^ (unsigned char)c) * 16777619u;
        }
        return hash;
    }

    void ensureFolder(const std::string& aFolder)
    {
#ifdef _WIN32
        _mkdir(aFolder.c_str());
#else
        mkdir(aFolder.c_str(), 0777);
#endif
    }

    int getSubdivision(Scene s)
    {
        switch (s)
        {
        case SINGLE_TRIANGLE_01: return 0;
        case SINGLE_TRIANGLE_02: return 1;
        case SINGLE_TRIANGLE_03: return 2;
        case SINGLE_TRIANGLE_04: return 3;
        default: break;
        }
        return 1;
    }

    double getApertureSize(Scene s)
    {
        const double size = 0.07;
        switch (s)
        {
        case SLOT_OFF_AXIS_01: return size;
        case SLOT_OFF_AXIS_02: return size / 2;
        case SLOT_OFF_AXIS_03: return size / 4;
        case SLOT_OFF_AXIS_04: return size / 8;
        case SLOT_OFF_AXIS_05: return size / 16;
        default: break;
        }
        return 1.0;
    }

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

    /* The geometry of a scene, in the x layout of the test cases. rescale is set for the scenes brought to the unit
    box, which the writer bakes into the file. */
    /* The portal sequences of figure 4 of Teller's antipenumbra paper, as the files dc2.contours and good.4contours
    of the original PLUCKER_TELLER/data (1995) give them: per contour, its vertices. The first contour is the light. */
    const std::vector<std::vector<MathVector3d>> cContoursDc2 =
    {
        { { 1.05504656, -2.03527236, 1.00000000 }, { 0.02837551, 1.45591688, 1.00000000 },
          { -0.00919616, 1.44899547, 1.00000024 }, { 1.00633442, -2.02716088, 1.00000024 } },
        { { -0.01027381, -1.63731635, -0.02746487 }, { 0.04828739, -1.63317060, -0.02663541 },
          { 0.12250987, 1.05519891, 0.51104331 }, { 0.09019324, 1.07540262, 0.51508403 } },
        { { -1.29075682, -1.14649427, -1.24960542 }, { -1.28034890, -1.19806623, -1.27158284 },
          { 0.50488985, -0.02607495, -0.82311296 }, { 0.47063923, 0.01985263, -0.80291009 } },
        { { 2.00238585, -1.56095707, -2.22911978 }, { 1.99860215, -1.29936171, -2.12736011 },
          { -3.63823462, 0.03262061, -2.58984017 }, { -3.54271698, -0.35755730, -2.72592735 } }
    };

    const std::vector<std::vector<MathVector3d>> cContoursGood4 =
    {
        { { 0.7951145172, 0.6573766470, -0.0688693523 }, { 1.0000000000, -0.0000000596, -0.5000000000 },
          { 0.0000000373, 0.0000000186, -0.0000000112 } },
        { { 0.3180451095, 0.5222053528, 0.6229434013 }, { 0.6008433104, 0.7241749763, 0.8636590242 },
          { 1.0056433678, 0.4489159584, 0.9667419195 }, { 1.0665657520, 0.0520786643, 0.8301813006 } },
        { { 0.9367171526, 1.0367627144, 2.0500226021 }, { 0.9367171526, 0.3063630760, 1.6848226786 },
          { 0.2063175738, 0.3063631356, 2.0500226021 } },
        { { 1.1742382050, 1.0735719204, 2.3760938644 }, { 1.4721390009, 0.4819895029, 2.5229351521 },
          { 0.9655906558, 0.0510017872, 2.9917039871 }, { 0.0801762342, 0.3296759725, 3.2950749397 },
          { 0.0843142942, 0.9479457140, 2.9838705063 } }
    };

    typedef std::vector<MathVector3d> Polygon3d;

    MathVector3d centroidOf(const Polygon3d& aPolygon)
    {
        MathVector3d sum = MathVector3d::Zero();
        for (const MathVector3d& v : aPolygon)
            sum += v;
        return sum * (1.0 / (double)aPolygon.size());
    }

    /* Newell's normal, unit length: the data's contours are planar to about 1e-7 only. */
    MathVector3d normalOf(const Polygon3d& aPolygon)
    {
        MathVector3d normal = MathVector3d::Zero();
        for (size_t i = 0; i < aPolygon.size(); i++)
            normal += MathVector3d::cross(aPolygon[i], aPolygon[(i + 1) % aPolygon.size()]);
        normal.normalize();
        return normal;
    }

    double areaOf(const Polygon3d& aPolygon, const MathVector3d& aNormal)
    {
        MathVector3d sum = MathVector3d::Zero();
        for (size_t i = 0; i < aPolygon.size(); i++)
            sum += MathVector3d::cross(aPolygon[i], aPolygon[(i + 1) % aPolygon.size()]);
        return 0.5 * std::fabs(sum.dot(aNormal));
    }

    /* Sutherland-Hodgman: the part of aPolygon where aNormal.p + aD >= 0. */
    Polygon3d clipPolygon(const Polygon3d& aPolygon, const MathVector3d& aNormal, double aD)
    {
        Polygon3d result;
        for (size_t i = 0; i < aPolygon.size(); i++)
        {
            const MathVector3d& a = aPolygon[i];
            const MathVector3d& b = aPolygon[(i + 1) % aPolygon.size()];
            const double da = aNormal.dot(a) + aD;
            const double db = aNormal.dot(b) + aD;
            if (da >= 0)
                result.push_back(a);
            if ((da >= 0) != (db >= 0))
                result.push_back(a + (b - a) * (da / (da - db)));
        }
        return result;
    }

    /* The similarity moving aContours so that the first lands on the demo's default light: its centroid on
    (-1, 0, 0), its normal on +x (toward the other contours), its circumradius 0.1, its first vertex in the xy
    plane at y > 0. */
    std::vector<Polygon3d> moveOntoDemoLight(const std::vector<Polygon3d>& aContours)
    {
        const Polygon3d& light = aContours[0];
        const MathVector3d center = centroidOf(light);
        MathVector3d normal = normalOf(light);
        MathVector3d others = MathVector3d::Zero();
        for (size_t i = 1; i < aContours.size(); i++)
            others += centroidOf(aContours[i]);
        if ((others * (1.0 / (double)(aContours.size() - 1)) - center).dot(normal) < 0)
            normal = normal * -1.0;
        double radius = 0;
        for (const MathVector3d& v : light)
            radius = std::max(radius, (v - center).getNorm());
        const double scale = 0.1 / radius;
        MathVector3d u = light[0] - center;
        u = u - normal * u.dot(normal);
        u.normalize();
        const MathVector3d w = MathVector3d::cross(normal, u);

        std::vector<Polygon3d> result;
        for (const Polygon3d& contour : aContours)
        {
            Polygon3d moved;
            for (const MathVector3d& v : contour)
            {
                const MathVector3d d = v - center;
                moved.push_back(MathVector3d(d.dot(normal) * scale - 1.0, d.dot(u) * scale, d.dot(w) * scale));
            }
            result.push_back(moved);
        }
        return result;
    }

    /* The ring between a convex wall and the convex hole inside it, coplanar, as triangles facing aNormal. A bridge
    from a wall vertex to a hole vertex it sees turns the ring into one simple polygon (the wall counterclockwise about
    aNormal, the hole clockwise), cut into triangles by ear clipping. False when no bridge or no ear is found. */
    bool triangulateRing(const Polygon3d& aWall, const Polygon3d& aHole, const MathVector3d& aNormal,
        std::vector<MathVector3d>& aTriangles)
    {
        auto turn = [&](const MathVector3d& a, const MathVector3d& b, const MathVector3d& c)
        {
            return MathVector3d::cross(b - a, c - a).dot(aNormal);
        };
        auto oriented = [&](Polygon3d aLoop, bool aCounterclockwise)
        {
            MathVector3d sum = MathVector3d::Zero();
            for (size_t i = 0; i < aLoop.size(); i++)
                sum += MathVector3d::cross(aLoop[i], aLoop[(i + 1) % aLoop.size()]);
            if ((sum.dot(aNormal) > 0) != aCounterclockwise)
                std::reverse(aLoop.begin(), aLoop.end());
            return aLoop;
        };
        const Polygon3d wall = oriented(aWall, true);
        const Polygon3d hole = oriented(aHole, false);

        /* The bridge: the first wall vertex and the nearest hole vertex whose segment to it crosses no hole edge. */
        auto crosses = [&](const MathVector3d& p, const MathVector3d& q, const MathVector3d& a, const MathVector3d& b)
        {
            return turn(p, q, a) * turn(p, q, b) < 0 && turn(a, b, p) * turn(a, b, q) < 0;
        };
        size_t bridge = hole.size();
        double nearest = 0;
        for (size_t k = 0; k < hole.size(); k++)
        {
            bool seen = true;
            for (size_t e = 0; e < hole.size() && seen; e++)
                seen = !crosses(wall[0], hole[k], hole[e], hole[(e + 1) % hole.size()]);
            const double distance = (hole[k] - wall[0]).getNorm();
            if (seen && (bridge == hole.size() || distance < nearest))
            {
                bridge = k;
                nearest = distance;
            }
        }
        if (bridge == hole.size())
            return false;

        Polygon3d polygon = wall;
        polygon.push_back(wall[0]);
        for (size_t k = 0; k <= hole.size(); k++)
            polygon.push_back(hole[(bridge + k) % hole.size()]);

        /* Ear clipping: a convex corner with no other vertex of the polygon inside its triangle. */
        std::vector<size_t> remaining(polygon.size());
        for (size_t i = 0; i < polygon.size(); i++)
            remaining[i] = i;
        while (remaining.size() > 3)
        {
            bool clipped = false;
            for (size_t i = 0; i < remaining.size() && !clipped; i++)
            {
                const MathVector3d& a = polygon[remaining[(i + remaining.size() - 1) % remaining.size()]];
                const MathVector3d& b = polygon[remaining[i]];
                const MathVector3d& c = polygon[remaining[(i + 1) % remaining.size()]];
                if (turn(a, b, c) <= 0)
                    continue;
                bool empty = true;
                for (size_t k = 0; k < remaining.size() && empty; k++)
                {
                    const MathVector3d& p = polygon[remaining[k]];
                    if (p == a || p == b || p == c)
                        continue;
                    empty = !(turn(a, b, p) >= 0 && turn(b, c, p) >= 0 && turn(c, a, p) >= 0);
                }
                if (!empty)
                    continue;
                aTriangles.push_back(a);
                aTriangles.push_back(b);
                aTriangles.push_back(c);
                remaining.erase(remaining.begin() + i);
                clipped = true;
            }
            if (!clipped)
                return false;
        }
        const MathVector3d& a = polygon[remaining[0]];
        const MathVector3d& b = polygon[remaining[1]];
        const MathVector3d& c = polygon[remaining[2]];
        if (turn(a, b, c) <= 0)
            return false;
        aTriangles.push_back(a);
        aTriangles.push_back(b);
        aTriangles.push_back(c);
        return true;
    }

    /* The portal scene of a contour sequence: see DemoAssetGenerator::buildPortalScene. */
    bool buildPortalSceneFrom(const std::vector<Polygon3d>& aContours, DemoAssetGenerator::PortalScene& aScene,
        std::string& aReason)
    {
        const std::vector<Polygon3d> contours = moveOntoDemoLight(aContours);
        aScene = DemoAssetGenerator::PortalScene();
        aScene.light = contours[0];

        /* Each portal projected onto its plane (Newell's normal through its centroid), the normal turned away from
        the light, toward +x. */
        std::vector<MathVector3d> normals;
        std::vector<double> offsets;
        for (size_t i = 0; i < contours.size(); i++)
        {
            MathVector3d normal = normalOf(contours[i]);
            if (normal.x < 0)
                normal = normal * -1.0;
            const MathVector3d center = centroidOf(contours[i]);
            normals.push_back(normal);
            offsets.push_back(-normal.dot(center));
            if (i == 0)
                continue;
            Polygon3d hole;
            for (const MathVector3d& v : contours[i])
                hole.push_back(v - normal * (v - center).dot(normal));
            aScene.holes.push_back(hole);
        }

        /* The box: from the light's plane x = -1 to a quarter of the sequence's length past its last vertex in x;
        in y and z, the bounding box of the light and the portals widened by half about its center. */
        MathVector3d low = contours[0][0], high = contours[0][0];
        for (const Polygon3d& contour : contours)
        {
            for (const MathVector3d& v : contour)
            {
                low = MathVector3d(std::min(low.x, v.x), std::min(low.y, v.y), std::min(low.z, v.z));
                high = MathVector3d(std::max(high.x, v.x), std::max(high.y, v.y), std::max(high.z, v.z));
            }
        }
        const MathVector3d middle = (low + high) * 0.5;
        const MathVector3d half = (high - low) * 0.75;
        low = MathVector3d(-1.0, middle.y - half.y, middle.z - half.z);
        high = MathVector3d(high.x + 0.25 * (high.x + 1.0), middle.y + half.y, middle.z + half.z);
        const double extent = (high - low).getNorm();

        /* The wall of a portal: its plane cut by the box, then by the planes of the portals before and after it, so
        that the walls bound a sequence of cells as in figure 3 and do not cross (tilted portals would). */
        for (size_t i = 1; i < contours.size(); i++)
        {
            const MathVector3d& normal = normals[i];
            const Polygon3d& hole = aScene.holes[i - 1];
            const MathVector3d center = centroidOf(hole);
            MathVector3d a = MathVector3d::cross(normal, std::fabs(normal.z) < 0.9 ? MathVector3d::Z() : MathVector3d::X());
            a.normalize();
            const MathVector3d b = MathVector3d::cross(normal, a);
            Polygon3d wall = { center + (a * -1.0 + b * -1.0) * extent, center + (a - b) * extent,
                center + (a + b) * extent, center + (b - a) * extent };
            for (int k = 0; k < 3; k++)
            {
                const MathVector3d axis(k == 0 ? 1.0 : 0.0, k == 1 ? 1.0 : 0.0, k == 2 ? 1.0 : 0.0);
                wall = clipPolygon(wall, axis, -low[k]);
                wall = clipPolygon(wall, axis * -1.0, high[k]);
            }
            if (i > 1)
                wall = clipPolygon(wall, normals[i - 1], offsets[i - 1]);
            if (i + 1 < contours.size())
                wall = clipPolygon(wall, normals[i + 1] * -1.0, -offsets[i + 1]);
            const std::string name = "portal " + std::to_string(i);
            if (wall.size() < 3)
            {
                aReason = name + ": its wall is empty";
                return false;
            }

            /* The hole strictly inside the wall: on the inner side of each of its edges. */
            const double winding = MathVector3d::cross(wall[1] - wall[0], wall[2] - wall[0]).dot(normal) > 0 ? 1.0 : -1.0;
            for (size_t e = 0; e < wall.size(); e++)
            {
                const MathVector3d edge = wall[(e + 1) % wall.size()] - wall[e];
                for (const MathVector3d& v : hole)
                {
                    if (MathVector3d::cross(edge, v - wall[e]).dot(normal) * winding <= 0)
                    {
                        aReason = name + ": the hole leaves its wall";
                        return false;
                    }
                }
            }

            std::vector<MathVector3d> triangles;
            if (!triangulateRing(wall, hole, normal * -1.0, triangles))
            {
                aReason = name + ": the ring between the wall and the hole could not be triangulated";
                return false;
            }
            double area = 0;
            for (size_t t = 0; t < triangles.size(); t += 3)
                area += 0.5 * MathVector3d::cross(triangles[t + 1] - triangles[t], triangles[t + 2] - triangles[t]).getNorm();
            const double expected = areaOf(wall, normal) - areaOf(hole, normal);
            if (std::fabs(area - expected) > 1e-9 * areaOf(wall, normal))
            {
                aReason = name + ": the triangles cover " + std::to_string(area) + " instead of " + std::to_string(expected);
                return false;
            }
            aScene.walls.push_back(wall);
            aScene.triangles.push_back(triangles);
        }
        return true;
    }

    /* The walls of a portal scene, one mesh each. */
    void addPortalWalls(HelperTriangleMeshContainer* aContainer, const std::vector<Polygon3d>& aContours)
    {
        DemoAssetGenerator::PortalScene scene;
        std::string reason;
        if (!buildPortalSceneFrom(aContours, scene, reason))
        {
            std::cerr << "portal scene: " << reason << std::endl;
            return;
        }
        for (const std::vector<MathVector3d>& triangles : scene.triangles)
        {
            std::vector<MathVector3f> vertices;
            std::vector<int> indices;
            /* The triangles share the vertices of the wall and the hole. */
            for (const MathVector3d& v : triangles)
            {
                const MathVector3f vertex((float)v.x, (float)v.y, (float)v.z);
                const auto found = std::find(vertices.begin(), vertices.end(), vertex);
                indices.push_back((int)(found - vertices.begin()));
                if (found == vertices.end())
                    vertices.push_back(vertex);
            }
            aContainer->add(new HelperTriangleMesh(vertices, indices));
        }
    }

    void generateScene(Scene aScene, HelperTriangleMeshContainer* myMeshContainer, bool& rescale)
    {
        rescale = false;
        switch (aScene)
        {
        case SLOT_OFF_AXIS_01:
        case SLOT_OFF_AXIS_02:
        case SLOT_OFF_AXIS_03:
        case SLOT_OFF_AXIS_04:
        case SLOT_OFF_AXIS_05:
        {
            for (int i = 0; i < 2; i++)
            {
                double apertureSize = getApertureSize(aScene);
                HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateSlot(0.0f, 0.0f, apertureSize, apertureSize);
                HelperSyntheticMeshBuilder::scale(mesh, 2.0);
                HelperSyntheticMeshBuilder::rotate(mesh, 0, (float)M_PI_2, (float)M_PI);
                HelperSyntheticMeshBuilder::translate(mesh, MathVector3f((float)i / 3.0f, 0.0f, 0.0f));
                myMeshContainer->add(mesh);
                rescale = false;
            }
        }break;
       case  SLOT_ON_AXIS_01:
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
       case  REGULAR_GRID:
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
       case SPHERE_WITH_HOLES:
        {
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateSphere(4);
            HelperSyntheticMeshBuilder::scale(mesh, 0.3f);
            HelperSyntheticMeshBuilder::removeFaces(mesh, 100);

            myMeshContainer->add(mesh);
            rescale = true;
        }break;
       case NOISY_SPHERE:
        {
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateSphere(4);
            HelperSyntheticMeshBuilder::addRandomness(mesh, 0.03f);
            HelperSyntheticMeshBuilder::scale(mesh, 0.05f);
            HelperSyntheticMeshBuilder::removeFaces(mesh, 100);

            myMeshContainer->add(mesh);
            rescale = true;
        }break;
       case  SINGLE_TRIANGLE_01:
       case  SINGLE_TRIANGLE_02:
       case  SINGLE_TRIANGLE_03:
       case  SINGLE_TRIANGLE_04:
        {
            int subdivision = getSubdivision(aScene);
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateRegularPolygon(3., subdivision);
            HelperSyntheticMeshBuilder::rotate(mesh, 0, (float)M_PI_2, (float)M_PI);
     
            HelperSyntheticMeshBuilder::scale(mesh, 0.1);
        
            myMeshContainer->add(mesh);
            rescale = false;
        }break;

       case  SIMPLE_CUBE:
        {
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateCube(1);
            HelperSyntheticMeshBuilder::scale(mesh, 0.3f);
        //   HelperSyntheticMeshBuilder::removeFaces(mesh, 100);

            myMeshContainer->add(mesh);
            rescale = true;
        }break;
       case  NOISY_CUBE:
        {
            HelperTriangleMesh* mesh = HelperSyntheticMeshBuilder::generateCube(4);
            HelperSyntheticMeshBuilder::addRandomness(mesh, 0.03f);
            HelperSyntheticMeshBuilder::removeFaces(mesh, 100);

            HelperSyntheticMeshBuilder::scale(mesh, 0.05f);

            myMeshContainer->add(mesh);
            rescale = true;
        }break;
       case  CUBES_AND_GRID:
       case CUBES_AND_GRID_100:
        {
            const size_t count = aScene == CUBES_AND_GRID ? 0 : 100;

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

        case DEGENERATE_FAN_PLATE:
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

        case DEGENERATE_HAIRLINE_SLOT:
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

        case DEGENERATE_ALIGNED_STACK:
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

        case DEGENERATE_REGULUS_FRAME:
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

        case DEGENERATE_CUBE_ON_GRID:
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

        case DEGENERATE_TRIANGLE_FAN_DISK:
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

        case DEGENERATE_CUBE_GRID:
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

        case DEGENERATE_CRACKED_CUBES:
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

        case DEGENERATE_OCCLUSION_FUSION:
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

        case DEGENERATE_OCCLUSION_FUSION_BLOCKED:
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

        case DEGENERATE_SPIKE:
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

        case DEGENERATE_SPIRAL:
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

        case DEGENERATE_FOUR_PILLARS:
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

        case DEGENERATE_COMMON_TRANSVERSAL:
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

        case DEGENERATE_DIAGONAL_CUBES:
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

        case DEGENERATE_COPLANAR_CHECKERBOARD:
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

        case DEGENERATE_LIGHT_ON_EDGE_LINE:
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

        case DEGENERATE_HOMOTHETIC_CUBES:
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

        case DEGENERATE_EXACT_REGULUS:
        {
            /* The regulus frame without its lift: the long axes of the six slats are six generators of
            one ruling of the saddle z = x * y, and the lines meeting three of them are the whole other
            ruling, which meets the other three as well. The intersection of the hyperplanes is a line
            lying on the Klein quadric, a continuum of common transversals where the lifted frame has a
            pair of extremal stabbing lines. The slats are a fifth apart and do not touch. */
            addRegulusSlats(myMeshContainer, 0.0f);

            rescale = false;
        }break;

        case ANTIPENUMBRA_DC2:
        case ANTIPENUMBRA_GOOD4:
        {
            /* The portal sequences of figure 4 of Teller's antipenumbra paper, the portals holes in walls slicing a
            box as in figure 3, the light (the first contour) left out and moved onto the demo's default light. */
            addPortalWalls(myMeshContainer, aScene == ANTIPENUMBRA_DC2 ? cContoursDc2 : cContoursGood4);
            rescale = false;
        }break;
        }
    }

    /* One mesh per object ("o"), with every digit a float needs, so that the reader gives back the very meshes. */
    bool writeObj(const std::string& aPath, const HelperTriangleMeshContainer& aContainer)
    {
        std::ofstream stream(aPath.c_str());
        if (!stream.is_open())
            return false;
        stream << "# generated by DemoAssetGenerator::createAssets, do not edit" << std::endl;
        int offset = 1;
        const auto& meshes = aContainer.getMeshArray();
        for (size_t i = 0; i < meshes.size(); i++)
        {
            stream << "o mesh_" << i << std::endl;
            HelperGeometrySceneReader::appendMeshToFileObj(stream, offset, meshes[i]->getVertices(), meshes[i]->getIndices());
        }
        return stream.good();
    }
}

std::vector<std::string> DemoAssetGenerator::generatedStems()
{
    std::vector<std::string> stems;
    for (const GeneratedScene& s : cGeneratedScenes)
        stems.push_back(lowerCase(s.name));
    return stems;
}

bool DemoAssetGenerator::buildPortalScene(const std::string& aStem, PortalScene& aScene, std::string& aReason)
{
    if (aStem == "antipenumbra_dc2")
        return buildPortalSceneFrom(cContoursDc2, aScene, aReason);
    if (aStem == "antipenumbra_good4")
        return buildPortalSceneFrom(cContoursGood4, aScene, aReason);
    aReason = aStem + " is not a portal scene";
    return false;
}

std::vector<std::string> DemoAssetGenerator::importedStems()
{
    std::vector<std::string> stems;
    for (const ImportedModel& m : cImportedModels)
        stems.push_back(lowerCase(m.name));
    return stems;
}

HelperTriangleMeshContainer* DemoAssetGenerator::generate(const std::string& aStem)
{
    for (const GeneratedScene& s : cGeneratedScenes)
    {
        if (lowerCase(s.name) != aStem)
            continue;
        HelperTriangleMeshContainer* container = new HelperTriangleMeshContainer();
        bool rescale = false;
        srand(seedOf(aStem));
        generateScene(s.scene, container, rescale);
        if (rescale)
        {
            HelperSyntheticMeshBuilder::rescaleToUnitBox(container);
        }
        return container;
    }
    return nullptr;
}

bool DemoAssetGenerator::createAssets(const std::string& aFolder, std::string& aMessage)
{
    ensureFolder(aFolder);
    size_t written = 0;

    for (const GeneratedScene& s : cGeneratedScenes)
    {
        const std::string stem = lowerCase(s.name);
        HelperTriangleMeshContainer* container = generate(stem);
        const bool objWritten = container != nullptr && writeObj(aFolder + "/" + stem + ".obj", *container);
        delete container;
        if (!objWritten)
        {
            aMessage = "could not write " + aFolder + "/" + stem + ".obj";
            return false;
        }

        DemoOccludersScene description;
        description.name = s.name;
        description.filename = stem + ".obj";
        if (!description.write(aFolder + "/" + stem + ".json"))
        {
            aMessage = "could not write " + aFolder + "/" + stem + ".json";
            return false;
        }
        written++;
    }

    for (const ImportedModel& m : cImportedModels)
    {
        const std::string stem = lowerCase(m.name);
        DemoOccludersScene description;
        description.name = m.name;
        description.filename = std::string("../") + m.file;
        description.fitToUnitBox = true;
        if (!description.write(aFolder + "/" + stem + ".json"))
        {
            aMessage = "could not write " + aFolder + "/" + stem + ".json";
            return false;
        }
        written++;
    }

    aMessage = "wrote " + std::to_string(written) + " occluder scenes in " + aFolder;
    return true;
}
