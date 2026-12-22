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

/* The soft shadow volumes (VisibilitySoftShadowVolume, Laine et al. 2005) against a shadow ray to every light sample:
the samples it calls visible, with the rays it asks for answered by the same test, must be exactly those. */

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "../demo/demo_helper.h"
#include "test_definition.h"
#include "helper_synthetic_mesh_builder.h"
#include "visibility_soft_shadow_volume.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
#define SSV_CHECK(condition) if (!(condition)) { errorMessage = std::string("line ") + std::to_string(__LINE__) + ": " #condition; return false; }

    typedef std::vector<MathVector3d> Points;

    /* A scene: its meshes, the prepared set, and its triangles as triples of points. */
    struct SsvScene
    {
        std::unique_ptr<HelperTriangleMeshContainer> container;
        std::unique_ptr<GeometryOccluderSet> set;
        Points triangles;

        void prepare()
        {
            set.reset(DemoHelper::createOccluderSet(container.get()));
            for (size_t id : container->getGeometryIds())
            {
                std::unique_ptr<GeometryDiscreteMeshDescription> mesh(container->createTriangleMeshDescription(id));
                for (size_t f = 0; f < mesh->faceCount; f++)
                    for (int i : mesh->getIndices(f))
                        triangles.push_back(MathVector3d(mesh->vertexArray[3 * i], mesh->vertexArray[3 * i + 1], mesh->vertexArray[3 * i + 2]));
            }
        }

        /* The triangles of someVertices, each with its own vertices unless someIndices are given. */
        void setTriangles(const std::vector<float>& someVertices, std::vector<int> someIndices = {})
        {
            if (someIndices.empty())
                for (size_t i = 0; i < someVertices.size() / 3; i++)
                    someIndices.push_back(int(i));
            container.reset(new HelperTriangleMeshContainer());
            container->add(new HelperTriangleMesh(someVertices, someIndices));
            prepare();
        }
    };

    /* The number of triangles that cross the segment from x to s (open at both ends), up to aLimit. */
    int countCrossings(const SsvScene& aScene, const MathVector3d& x, const MathVector3d& s, int aLimit)
    {
        int crossings = 0;
        const MathVector3d d = s - x;
        for (size_t t = 0; t + 2 < aScene.triangles.size(); t += 3)
        {
            const MathVector3d* v = aScene.triangles.data() + t;
            const MathVector3d normal = MathVector3d::cross(v[1] - v[0], v[2] - v[0]);
            const double along = normal.dot(d);
            if (along == 0.0)
                continue;
            const double k = normal.dot(v[0] - x) / along;
            if (!(k > 1e-12) || !(k < 1.0 - 1e-12))
                continue;
            const MathVector3d p = x + d * k;
            bool inside = true;
            for (int e = 0; e < 3 && inside; e++)
                inside = MathVector3d::cross(v[(e + 1) % 3] - v[e], p - v[e]).dot(normal) >= 0.0;
            if (inside && ++crossings >= aLimit)
                return crossings;
        }
        return crossings;
    }

    bool isSegmentBlocked(const SsvScene& aScene, const MathVector3d& x, const MathVector3d& s)
    {
        return countCrossings(aScene, x, s, 1) > 0;
    }

    /* N stratified samples on a convex polygon (a fan), or along a segment. */
    Points getSamples(const Points& aLight, int aCount, std::mt19937& aGenerator)
    {
        std::uniform_real_distribution<double> uniform(0.0, 1.0);
        Points samples;
        if (aLight.size() == 2)
        {
            for (int i = 0; i < aCount; i++)
                samples.push_back(aLight[0] + (aLight[1] - aLight[0]) * ((i + uniform(aGenerator)) / aCount));
            return samples;
        }
        std::vector<double> cumulative;
        double total = 0.0;
        for (size_t i = 1; i + 1 < aLight.size(); i++)
        {
            total += MathVector3d::cross(aLight[i] - aLight[0], aLight[i + 1] - aLight[0]).getNorm();
            cumulative.push_back(total);
        }
        const int side = std::max(1, int(std::lround(std::sqrt(double(aCount)))));
        for (int i = 0; i < side; i++)
        {
            for (int j = 0; j < side; j++)
            {
                double u = (i + uniform(aGenerator)) / side * total;
                double v = (j + uniform(aGenerator)) / side;
                size_t t = 0;
                while (t + 1 < cumulative.size() && cumulative[t] < u)
                    t++;
                const double begin = t == 0 ? 0.0 : cumulative[t - 1];
                u = (u - begin) / (cumulative[t] - begin);
                if (u + v > 1.0)
                {
                    u = 1.0 - u;
                    v = 1.0 - v;
                }
                samples.push_back(aLight[0] + (aLight[t + 1] - aLight[0]) * u + (aLight[t + 2] - aLight[0]) * v);
            }
        }
        return samples;
    }

    /* Points of the square of half side aSize at z = 0, lit from above: every sample of every point against its shadow
    ray. Half the points share the shaft of the whole square, the others have a small square of their own. With
    anOnEdges, half the samples of an area light are moved within 1e-11 of edges of the triangles as seen from the point,
    where the integration cannot be trusted. */
    bool checkScene(const std::string& aName, SsvScene& aScene, const Points& aLight, double aSize, int aPoints, int aSamples, std::string& errorMessage, bool anOnEdges = false)
    {
        const MathVector3d up(0, 0, 1);
        const Points square{ MathVector3d(-aSize, -aSize, 0), MathVector3d(aSize, -aSize, 0), MathVector3d(aSize, aSize, 0), MathVector3d(-aSize, aSize, 0) };
        VisibilitySoftShadowVolume whole, own;
        whole.reset(*aScene.set, aLight, square, up);
        std::mt19937 generator(5);
        std::uniform_real_distribution<double> uniform(-1.0, 1.0);
        VisibilitySoftShadowVolume::Classification classification;
        std::vector<char> blocked, visible;
        size_t samples = 0, unsafe = 0, rays = 0, mismatches = 0, penumbra = 0, tested = 0, projected = 0, faces = 0;
        double seconds = 0.0;
        for (int k = 0; k < aPoints; k++)
        {
            const MathVector3d x(aSize * uniform(generator), aSize * uniform(generator), 0.0);
            VisibilitySoftShadowVolume* volume = &whole;
            if (k % 2 == 1)
            {
                const double h = 0.02 * aSize;
                own.reset(*aScene.set, aLight, { x + MathVector3d(-h, -h, 0), x + MathVector3d(h, -h, 0), x + MathVector3d(h, h, 0), x + MathVector3d(-h, h, 0) }, up);
                volume = &own;
            }
            faces += volume->getFaceCount();
            if (volume->getLight().empty())
                continue;
            Points points = getSamples(volume->getLight(), aSamples, generator);
            if (anOnEdges && points.size() > 2 && !aScene.triangles.empty())
            {
                const Points& front = volume->getLight();
                MathVector3d normal = MathVector3d::cross(front[1] - front[0], front[2] - front[0]);
                std::uniform_int_distribution<size_t> pick(0, aScene.triangles.size() - 1);
                std::uniform_real_distribution<double> along(0.0, 1.0);
                for (size_t s = 0, tries = 0; s < points.size() && tries < 200 * points.size(); tries++)
                {
                    // a point of an edge (or a vertex), projected from x onto the plane of the light, if it falls inside
                    const size_t t = pick(generator);
                    const MathVector3d& a = aScene.triangles[t];
                    const MathVector3d& b = aScene.triangles[t - t % 3 + (t % 3 + 1) % 3];
                    const MathVector3d q = tries % 5 == 0 ? a : a + (b - a) * along(generator);
                    const double height = normal.dot(front[0] - x), d = normal.dot(q - x);
                    if (!(d / height > 0.0 && d / height < 1.0))
                        continue;
                    // a hair off it: exactly on an edge two faces share, the ray itself is undefined (it meets both, or slips between)
                    const double angle = 6.283185307179586 * along(generator);
                    const MathVector3d side0 = (front[1] - front[0]) * (1.0 / (front[1] - front[0]).getNorm());
                    const MathVector3d side1 = MathVector3d::cross(normal, side0) * (1.0 / normal.getNorm());
                    const MathVector3d p = x + (q - x) * (height / d) + (side0 * std::cos(angle) + side1 * std::sin(angle)) * (1e-11 * (front[1] - front[0]).getNorm());
                    bool inside = true;
                    for (size_t e = 0; e < front.size() && inside; e++)
                        inside = MathVector3d::cross(front[(e + 1) % front.size()] - front[e], p - front[e]).dot(normal) > 0.0;
                    if (inside)
                    {
                        points[s] = p;
                        s += 2;
                    }
                }
            }
            const auto start = std::chrono::steady_clock::now();
            volume->classify(x, points, classification);
            seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            blocked.clear();
            for (size_t s : classification.rays)
                blocked.push_back(isSegmentBlocked(aScene, x, points[s]) ? 1 : 0);
            VisibilitySoftShadowVolume::resolve(classification, blocked, visible);
            size_t seen = 0;
            for (size_t s = 0; s < points.size(); s++)
            {
                const bool expected = !isSegmentBlocked(aScene, x, points[s]);
                seen += expected ? 1 : 0;
                if (expected != bool(visible[s]))
                {
                    if (mismatches == 0)
                        std::cout << "  " << aName << ": point " << k << " (" << x.x << ", " << x.y << "), sample " << s << " (" << points[s].x << ", " << points[s].y << ", " << points[s].z
                                  << "): expected " << expected << ", count " << classification.counts[s] << " (lowest " << classification.lowest << "), unsafe " << classification.unsafe[s] << std::endl;
                    if (mismatches == 0)
                    {
                        // the samples whose count does not follow the depth complexity, against the most common offset
                        std::vector<int> offsets;
                        for (size_t t = 0; t < points.size(); t++)
                            offsets.push_back(classification.counts[t] - countCrossings(aScene, x, points[t], 1000));
                        std::vector<int> sorted = offsets;
                        std::sort(sorted.begin(), sorted.end());
                        const int common = sorted[sorted.size() / 2];
                        for (size_t t = 0; t < points.size(); t++)
                            if (offsets[t] != common)
                                std::cout << "    sample " << t << " (" << points[t].x << ", " << points[t].y << ", " << points[t].z << "): count " << classification.counts[t] << ", depth "
                                          << countCrossings(aScene, x, points[t], 1000) << ", unsafe " << classification.unsafe[t] << " (common offset " << common << ")" << std::endl;
                    }
                    mismatches++;
                }
                unsafe += classification.unsafe[s] ? 1 : 0;
            }
            samples += points.size();
            rays += classification.rays.size();
            penumbra += seen > 0 && seen < points.size() ? 1 : 0;
            tested += classification.tested;
            projected += classification.projected;
        }
        std::cout << "  " << aName << ": " << mismatches << " of " << samples << " samples wrong; " << penumbra << " of " << aPoints << " points in the penumbra, "
                  << double(rays) / aPoints << " rays a point, " << double(unsafe) / std::max<size_t>(1, samples) << " of the samples unsafe, " << double(faces) / aPoints << " faces a shaft, "
                  << double(tested) / aPoints << " edges tested and " << double(projected) / aPoints << " projected a point, " << 1e6 * seconds / aPoints << " us a point" << std::endl;
        SSV_CHECK(mismatches == 0);
        return true;
    }

    SsvScene createLightingScene(const char* aName, float& aTop)
    {
        DemoConfiguration c = DemoConfiguration::defaultsFor(DemoConfiguration::SCENE_RENDERING);
        c.occluders = aName;
        c.occluderHeight = 0.05f;
        SsvScene scene;
        scene.container.reset(DemoHelper::createLightingScene(c));
        if (scene.container == nullptr)
            return scene;
        // the layout centers the scene: put its lowest point above the ground
        float lowest = 0, highest = 0;
        DemoHelper::getHeightRange(scene.container.get(), lowest, highest);
        for (HelperTriangleMesh* mesh : scene.container->getMeshArray())
            HelperSyntheticMeshBuilder::translate(mesh, MathVector3f(0, 0, 0.05f - lowest));
        scene.prepare();
        aTop = 0.05f + (highest - lowest);
        return scene;
    }

    std::vector<float> createRandomTriangles(int aCount, unsigned aSeed, double aSize, double aHeight)
    {
        std::mt19937 generator(aSeed);
        std::uniform_real_distribution<double> uniform(-1.0, 1.0);
        std::vector<float> vertices;
        for (int t = 0; t < aCount; t++)
        {
            const MathVector3d center(uniform(generator), uniform(generator), 0.05 + 0.5 * aHeight * (1.0 + uniform(generator)));
            for (int k = 0; k < 3; k++)
                for (double c : { center.x, center.y, center.z })
                    vertices.push_back(float(c + aSize * uniform(generator)));
        }
        return vertices;
    }

    bool run(std::string& errorMessage)
    {
        const Points light{ MathVector3d(-0.3, -0.3, 1.5), MathVector3d(-0.3, 0.3, 1.5), MathVector3d(0.3, 0.3, 1.5), MathVector3d(0.3, -0.3, 1.5) };
        for (const char* name : { "single_triangle_01", "degenerate_occlusion_fusion", "degenerate_cracked_cubes", "degenerate_cube_grid", "noisy_cube", "sphere_with_holes", "model_hand" })
        {
            float top = 0;
            SsvScene scene = createLightingScene(name, top);
            SSV_CHECK(scene.container != nullptr);
            Points above = light;
            for (MathVector3d& p : above)
                p.z = top + 0.8;
            const bool big = scene.triangles.size() > 3000;
            if (!checkScene(name, scene, above, name == std::string("single_triangle_01") ? 0.35 : 1.0, big ? 60 : 200, 256, errorMessage))
                return false;
        }
        {
            SsvScene scene;   // touching the ground, through it, on it, through the light plane, and above it
            scene.setTriangles({ 0, -0.5f, 0, 0.1f, 0.5f, 0, 0, 0, 0.8f, -0.5f, -0.5f, -0.4f, -0.2f, 0.4f, -0.3f, -0.4f, 0.1f, 0.7f, 0.2f, 0.2f, 0, 0.6f, 0.2f, 0, 0.4f, 0.6f, 0,
                0.1f, 0.1f, 1.0f, 0.4f, 0.2f, 2.0f, 0.3f, -0.4f, 1.9f, -0.5f, -0.5f, 1.7f, 0.5f, -0.5f, 1.7f, 0, 0.5f, 1.7f });
            if (!checkScene("across the ground and the light plane", scene, light, 1.0, 200, 256, errorMessage))
                return false;
        }
        {
            // an open strip; an edge of three faces; a triangle twice; one just above the ground
            const std::vector<float> vertices{ -0.6f, -0.2f, 0.5f, -0.2f, -0.2f, 0.6f, -0.6f, 0.2f, 0.5f, -0.2f, 0.2f, 0.6f, 0.2f, -0.2f, 0.5f, 0.2f, 0.2f, 0.5f,
                0.3f, -0.1f, 0.9f, 0.3f, 0.1f, 0.9f, 0.6f, 0.0f, 0.7f, 0.5f, 0.3f, 1.1f, 0.1f, 0.2f, 0.7f,
                -0.5f, 0.4f, 0.004f, 0.0f, 0.5f, 0.004f, -0.3f, 0.8f, 0.004f };
            const std::vector<int> indices{ 0, 1, 2, 2, 1, 3, 1, 4, 3, 3, 4, 5,
                6, 7, 8, 7, 6, 9, 6, 7, 10, 6, 7, 10,
                11, 12, 13 };
            SsvScene scene;
            scene.setTriangles(vertices, indices);
            if (!checkScene("open, non-manifold, doubled, near the ground", scene, light, 1.0, 300, 256, errorMessage)
                || !checkScene("open, non-manifold, doubled, samples on the edges", scene, light, 1.0, 300, 256, errorMessage, true))
                return false;
        }
        {
            // one large triangle: its only edge across the scene, the light wholly behind it or wholly free elsewhere
            SsvScene scene;
            scene.setTriangles({ -20, -20, 0.7f, 20, -20, 0.7f, -20, 20.3f, 0.7f });
            if (!checkScene("a large plane", scene, light, 1.0, 300, 256, errorMessage))
                return false;
        }
        SsvScene scene;
        scene.setTriangles(createRandomTriangles(150, 11, 0.25, 1.2));
        if (!checkScene("150 random triangles", scene, light, 1.0, 200, 256, errorMessage)
            || !checkScene("150 random triangles, samples on the edges", scene, light, 1.0, 200, 256, errorMessage, true)
            || !checkScene("150 random triangles, 1024 samples", scene, light, 1.0, 50, 1024, errorMessage)
            || !checkScene("segment light", scene, { MathVector3d(-0.4, 0.1, 1.5), MathVector3d(0.4, -0.2, 1.8) }, 1.0, 200, 256, errorMessage)
            || !checkScene("light through the ground", scene, { MathVector3d(1.6, -0.5, -0.5), MathVector3d(1.6, 0.5, -0.5), MathVector3d(1.8, 0.5, 1.0), MathVector3d(1.8, -0.5, 1.0) }, 1.0, 200, 256, errorMessage))
            return false;
        return true;
    }
}

bool SoftShadowVolumeTest(std::string& errorMessage)
{
    return run(errorMessage);
}
