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

#define _USE_MATH_DEFINES
#include <math.h>
#include <vector>
#include <stdlib.h>
#include <unordered_map>
#include <cstdint>
#include <algorithm>

#include "math_vector_3.h"
#include "helper_triangle_mesh.h"
#include "helper_triangle_mesh_container.h"
#include "math_matrix_4.h"
#include "math_vector_2.h"

namespace visilib
{
    class HelperTriangleMesh;

    /** @brief An helper class allowing to generate procedural triangle mesh such as grid, cube, sphere, etc.

    This class is mainly used when writing test or demo code, to generate different occluders
    */
    class HelperSyntheticMeshBuilder
    {
    public:
        inline static size_t getKey(size_t myFaceNumber, size_t v0, size_t v1)
        {
            return v0 < v1 ? v0 * myFaceNumber + v1 : v1 * myFaceNumber + v0;
        }
        enum SubdivisionPatternType
        {
            Regular,
            OneInside,
            ThreeOutside
        };


        /** @brief Generate a regular grid of edge size 1 in the xy plane centered around the origin*/
        static HelperTriangleMesh* generateRegularGrid(int subdivision);

        /** @brief Generate a unit cube centered around the origin*/
        static HelperTriangleMesh* generateCube(int subdivision);

        /** @brief Generate a unit sphere centered around the origin*/
        static HelperTriangleMesh* generateSphere(int subdivision);

        /** @brief Generate a checkboard grid of edge size 1 in the xy plane centered around the origin*/
        static HelperTriangleMesh* generateCheckBoard(int subdivision, bool even);

        /** @brief Generate a slot in the xy plane centered around the origin*/
        static HelperTriangleMesh* generateSlot(float x0, float y0, float xSize, float ySize);

        /** @brief Generate a slot in the xy plane centered around the origin*/
        static HelperTriangleMesh* generateRegularPolygon(size_t vertexCount, int subdivision);

        /** @brief Generate a thin rectangular bar in the xy plane, centered around the origin, long side along y*/
        static HelperTriangleMesh* generateBar(float length, float thickness);

        /** @brief Generate a disk as a triangle fan, the shared apex being the center*/
        static HelperTriangleMesh* generateTriangleFan(size_t vertexCount, int subdivision);

        /** @brief Generate a cone with its apex at the origin and its base at z = height*/
        static HelperTriangleMesh* generateCone(float height, float baseRadius, int sides);

        /** @brief Generate a thin tetrahedral spike, apex at the origin, base at z = height*/
        static HelperTriangleMesh* generateSpike(float height, float baseRadius);

        /** @brief Generate the vertices of a tetrahedral spike, apex at the origin*/
        static void generateSpike(std::vector<int>& indices, std::vector<MathVector3f>& vertices, float height, float baseRadius);

        /** @brief Generate the vertices of a cone, apex at the origin*/
        static void generateCone(std::vector<int>& indices, std::vector<MathVector3f>& vertices, float height, float baseRadius, int sides);

        /** @brief Generate the vertices of a disk fan around its center*/
        static void generateTriangleFan(std::vector<int>& indices, std::vector<MathVector3f>& vertices, size_t vertexCount);

        /** @brief Generate the vertex table and index table of a thin bar along y*/
        static void generateBar(std::vector<int>& indices, std::vector<MathVector3f>& vertices, float length, float thickness);

        
        /** @brief Generate the vertices of a regular polygon*/
        static void generateRegularPolygon(std::vector<int>& indices, std::vector<MathVector3f>& vertices, size_t vertexCount);

        /** @brief Generate the vertices of a slot*/
        static void generateSlot(std::vector<int>& indices, std::vector<MathVector3f>& vertices, float x0, float y0,float xSize, float ySize);

        /** @brief Generate the vertex table and index table of a unit cube*/
        static void generateCube(std::vector<int>& indices, std::vector<MathVector3f>& vertices);

        /** @brief Generate the vertex table and index table of a unit sphere*/
        static void generateSphere(int subdivision, std::vector<int>& indices, std::vector<MathVector3f>& vertices);

        /** @brief Removes in a random way a given number of faces*/
        static void removeFaces(HelperTriangleMesh* mesh, size_t count);

        /** @brief Add a random perturbation to a given mesh*/
        static void addRandomness(HelperTriangleMesh* mesh, float randomness);

        /** @brief Scales the input scene*/
        static void scale(HelperTriangleMeshContainer* scene, float scale);

        /** @brief Rotates the input scene*/
        static void rotate(HelperTriangleMeshContainer* scene, float pitch, float yaw, float roll);

        /** @brief Translated the input scene*/
        static void translate(HelperTriangleMeshContainer* scene, const MathVector3f& translation);

        /** @brief  Scales the input mesh*/
        static void scale(HelperTriangleMesh* mesh, float scale);

        /** @brief Rotates the input mesh*/
        static void rotate(HelperTriangleMesh* mesh, float pitch, float yaw, float roll);

        /** @brief Translates the input mesh*/
        static void translate(HelperTriangleMesh* mesh, const MathVector3f& translation);

        /** @brief Add a random perturbation to a given vertex table*/
        static void addRandomness(std::vector<MathVector3f>& vertices, float randomness);

        /** @brief  Scales the input vertex table*/
        static void scale(std::vector<MathVector3f>& vertices, float scale);

        /** @brief  Rotates the input vertex table*/
        static void rotate(std::vector<MathVector3f>& vertices, float pitch, float yaw, float roll);

        /** @brief  Translates the input vertex table*/
        static void translate(std::vector<MathVector3f>& vertices, const MathVector3f& translation);

        /** @brief Scale the input scene such that it fits in a unit cube*/
        static void rescaleToUnitBox(HelperTriangleMeshContainer* scene);

        /** @brief Split the triangles of a mesh until no edge is longer than aMaximumEdge: each pass halves every edge
        longer than it at its midpoint, shared by the two triangles of the edge (conforming red/green refinement: the
        mesh stays connected as it was, a closed mesh stays closed), each triangle split by the count of its halved
        edges (3: into 4, the Regular pattern of subdivide; 1: into 2, from the midpoint to the opposite vertex; 2: into
        3, the two midpoints joined, the quad left cut along its shorter diagonal), each child wound as its parent.
        @return false when stopped before the end: aMaximumTriangles reached, or the passes exhausted (the mesh is then
        valid, only less split)*/
        static bool splitLongEdges(std::vector<int>& indices, std::vector<MathVector3f>& vertices, float aMaximumEdge, size_t aMaximumTriangles = 50000000);

        /** @brief splitLongEdges on each mesh of the scene, the meshes prepared again*/
        static bool splitLongEdges(HelperTriangleMeshContainer* scene, float aMaximumEdge, size_t aMaximumTriangles = 50000000);
    private:

        /** @brief Subdivide a mesh given by its vertex table and index table following a given pattern*/
        static void subdivide(std::vector<int>& indices, std::vector<MathVector3f>& vertices, SubdivisionPatternType pattern = Regular);
    };

    inline bool HelperSyntheticMeshBuilder::splitLongEdges(std::vector<int>& indices, std::vector<MathVector3f>& vertices, float aMaximumEdge, size_t aMaximumTriangles)
    {
        if (!(aMaximumEdge > 0.0f))
        {
            return false;
        }
        const double limit2 = double(aMaximumEdge) * double(aMaximumEdge);
        auto isLong = [&vertices, limit2](int a, int b)
        {
            const MathVector3f d = vertices[size_t(b)] - vertices[size_t(a)];
            return double(d.x) * d.x + double(d.y) * d.y + double(d.z) * d.z > limit2;
        };
        auto length2 = [&vertices](int a, int b)
        {
            const MathVector3f d = vertices[size_t(b)] - vertices[size_t(a)];
            return double(d.x) * d.x + double(d.y) * d.y + double(d.z) * d.z;
        };

        const int cMaximumPasses = 32;
        for (int pass = 0; pass < cMaximumPasses; pass++)
        {
            // the midpoint of each long edge, shared by its triangles
            const uint64_t count = vertices.size();
            std::unordered_map<uint64_t, int> midpoints;
            auto midpoint = [&](int a, int b)
            {
                const uint64_t key = a < b ? uint64_t(a) * count + uint64_t(b) : uint64_t(b) * count + uint64_t(a);
                auto found = midpoints.find(key);
                if (found != midpoints.end())
                {
                    return found->second;
                }
                const int m = int(vertices.size());
                vertices.push_back((vertices[size_t(a)] + vertices[size_t(b)]) * 0.5f);
                midpoints.emplace(key, m);
                return m;
            };

            std::vector<int> result;
            result.reserve(indices.size());
            bool split = false;
            for (size_t t = 0; t + 2 < indices.size(); t += 3)
            {
                const int v[3] = { indices[t], indices[t + 1], indices[t + 2] };
                // edge k runs from v[k] to v[k + 1]
                bool marked[3];
                int markedCount = 0;
                for (int k = 0; k < 3; k++)
                {
                    marked[k] = isLong(v[k], v[(k + 1) % 3]);
                    markedCount += marked[k] ? 1 : 0;
                }
                if (markedCount == 0)
                {
                    result.insert(result.end(), v, v + 3);
                    continue;
                }
                split = true;
                if (markedCount == 3)
                {
                    const int m01 = midpoint(v[0], v[1]), m12 = midpoint(v[1], v[2]), m20 = midpoint(v[2], v[0]);
                    const int children[12] = { v[0], m01, m20, m01, v[1], m12, m20, m12, v[2], m01, m12, m20 };
                    result.insert(result.end(), children, children + 12);
                }
                else if (markedCount == 1)
                {
                    // rotated so that the halved edge is a-b
                    const int k = marked[0] ? 0 : (marked[1] ? 1 : 2);
                    const int a = v[k], b = v[(k + 1) % 3], c = v[(k + 2) % 3];
                    const int m = midpoint(a, b);
                    const int children[6] = { a, m, c, m, b, c };
                    result.insert(result.end(), children, children + 6);
                }
                else
                {
                    // rotated so that the edge kept is c-a: a-b and b-c are halved
                    const int k = !marked[0] ? 1 : (!marked[1] ? 2 : 0);
                    const int a = v[k], b = v[(k + 1) % 3], c = v[(k + 2) % 3];
                    const int mab = midpoint(a, b), mbc = midpoint(b, c);
                    // the corner at b, then the quad a, mab, mbc, c cut along its shorter diagonal
                    int children[9] = { mab, b, mbc, 0, 0, 0, 0, 0, 0 };
                    if (length2(a, mbc) <= length2(mab, c))
                    {
                        const int quad[6] = { a, mab, mbc, a, mbc, c };
                        std::copy(quad, quad + 6, children + 3);
                    }
                    else
                    {
                        const int quad[6] = { a, mab, c, mab, mbc, c };
                        std::copy(quad, quad + 6, children + 3);
                    }
                    result.insert(result.end(), children, children + 9);
                }
            }
            if (!split)
            {
                return true;
            }
            indices.swap(result);
            if (indices.size() / 3 >= aMaximumTriangles)
            {
                return false;
            }
        }
        return false;
    }

    inline bool HelperSyntheticMeshBuilder::splitLongEdges(HelperTriangleMeshContainer* scene, float aMaximumEdge, size_t aMaximumTriangles)
    {
        bool complete = true;
        for (HelperTriangleMesh* mesh : scene->getMeshArray())
        {
            complete = splitLongEdges(mesh->getIndices(), mesh->getVertices(), aMaximumEdge, aMaximumTriangles) && complete;
            mesh->prepare();
        }
        return complete;
    }

    inline void HelperSyntheticMeshBuilder::subdivide(std::vector<int>& indices, std::vector<MathVector3f>& vertices, SubdivisionPatternType pattern)
    {
        size_t size = indices.size();

        std::vector<std::pair<size_t, size_t>> s;
        s.push_back(std::pair<size_t, size_t>(0, 1));
        s.push_back(std::pair<size_t, size_t>(1, 2));
        s.push_back(std::pair<size_t, size_t>(0, 2));

        std::unordered_map<size_t, size_t> myEdgesMap;

        size_t i[6];
        indices.resize(size * 4);
        size_t lastIndex = size * 4 - 1;

        for (int index = (int)size - 3; index >= 0; index -= 3)
        {
            i[0] = indices[index + 0];
            i[1] = indices[index + 1];
            i[2] = indices[index + 2];
            i[3] = 0;
            i[4] = 0;
            i[5] = 0;

            for (size_t split = 0; split < 3; split++)
            {
                size_t a = s[split].first;
                size_t b = s[split].second;
                size_t key = getKey(size, i[a], i[b]);
                auto iter = myEdgesMap.find(key);
                if (iter != myEdgesMap.end())
                {
                    i[split + 3] = iter->second;
                }
                else
                {
                    i[split + 3] = vertices.size();
                    MathVector3f newVertex = (vertices[i[a]] + vertices[i[b]]) * 0.5;
                    vertices.push_back(newVertex);
                    myEdgesMap.insert(std::pair<size_t, size_t>(key, i[split + 3]));
                }
            }

            if (pattern == Regular)
            {
                indices[lastIndex--] = (int)i[5]; indices[lastIndex--] = (int)i[3];	indices[lastIndex--] = (int)i[0];
                indices[lastIndex--] = (int)i[4]; indices[lastIndex--] = (int)i[1];	indices[lastIndex--] = (int)i[3];
                indices[lastIndex--] = (int)i[2]; indices[lastIndex--] = (int)i[4];	indices[lastIndex--] = (int)i[5];
                indices[lastIndex--] = (int)i[5]; indices[lastIndex--] = (int)i[4];	indices[lastIndex--] = (int)i[3];
            }
            /*	else if (pattern == OneInside)
            {
            indices[index + 0] = i[3]; indices[index + 1] = i[4];	indices[index + 2] = i[5];
            }
            else if (pattern == ThreeOutside)
            {
            indices[index + 0] = i[0]; indices[index + 1] = i[3];	indices[index + 2] = i[5];
            indices.push_back(i[3]);   indices.push_back(i[1]);     indices.push_back(i[4]);
            indices.push_back(i[5]);   indices.push_back(i[4]);     indices.push_back(i[2]);
            }*/
        }
    }

    inline void HelperSyntheticMeshBuilder::generateCube(std::vector<int> & indices, std::vector<MathVector3f> & vertices)
    {
        float s = 0.5f;

        vertices.push_back(MathVector3f(-s, -s, -s));
        vertices.push_back(MathVector3f(-s, s, -s));
        vertices.push_back(MathVector3f(s, s, -s));
        vertices.push_back(MathVector3f(s, -s, -s));
        vertices.push_back(MathVector3f(-s, -s, s));
        vertices.push_back(MathVector3f(-s, s, s));
        vertices.push_back(MathVector3f(s, s, s));
        vertices.push_back(MathVector3f(s, -s, s));

        indices.push_back(0);   indices.push_back(1);   indices.push_back(2);
        indices.push_back(0);   indices.push_back(2);   indices.push_back(3);
        indices.push_back(4);   indices.push_back(6);   indices.push_back(5);
        indices.push_back(4);   indices.push_back(7);   indices.push_back(6);
        indices.push_back(4);   indices.push_back(5);   indices.push_back(1);
        indices.push_back(4);   indices.push_back(1);   indices.push_back(0);
        indices.push_back(3);   indices.push_back(2);   indices.push_back(6);
        indices.push_back(3);   indices.push_back(6);   indices.push_back(7);
        indices.push_back(1);   indices.push_back(5);   indices.push_back(6);
        indices.push_back(1);   indices.push_back(6);   indices.push_back(2);
        indices.push_back(4);   indices.push_back(0);   indices.push_back(3);
        indices.push_back(4);   indices.push_back(3);   indices.push_back(7);
    }

    inline HelperTriangleMesh * HelperSyntheticMeshBuilder::generateRegularGrid(int subdivision)
    {
        std::vector<MathVector3f> vertices;
        std::vector<int> indices;

        float s = 0.5f;

        vertices.push_back(MathVector3f(-s, -s, 0));
        vertices.push_back(MathVector3f(-s, s, 0));
        vertices.push_back(MathVector3f(s, s, 0));
        vertices.push_back(MathVector3f(s, -s, 0));

        indices.push_back(0); indices.push_back(1); indices.push_back(2);
        indices.push_back(0); indices.push_back(2); indices.push_back(3);

        for (size_t i = 0; i < subdivision; i++)
        {
            subdivide(indices, vertices);
        }

        return new HelperTriangleMesh(vertices, indices);
    }

    inline HelperTriangleMesh* HelperSyntheticMeshBuilder::generateCheckBoard(int subdivision, bool even)
    {
        auto result = generateRegularGrid(subdivision - 1);

        subdivide(result->getIndices(), result->getVertices(), even ? OneInside : ThreeOutside);

        return result;
    }

    inline HelperTriangleMesh * HelperSyntheticMeshBuilder::generateCube(int subdivision)
    {
        std::vector<MathVector3f> vertices;
        std::vector<int> indices;

        generateCube(indices, vertices);

        for (size_t i = 0; i < subdivision; i++)
        {
            subdivide(indices, vertices);
        }

        return new HelperTriangleMesh(vertices, indices);
    }


    inline void HelperSyntheticMeshBuilder::generateSphere(int subdivision, std::vector<int>& indices, std::vector<MathVector3f>& vertices)
    {
        generateCube(indices, vertices);

        for (size_t i = 0; i < subdivision; i++)
        {
            subdivide(indices, vertices);
        }

        for (size_t i = 0; i < vertices.size(); i++)
        {
            vertices[i].normalize();
        }        
    }

    inline HelperTriangleMesh* HelperSyntheticMeshBuilder::generateRegularPolygon(size_t vertexCount, int subdivision)
    {
        std::vector<MathVector3f> vertices;
        std::vector<int> indices;

        generateRegularPolygon(indices, vertices, vertexCount);

        for (size_t i = 0; i < subdivision; i++)
        {
            subdivide(indices, vertices);
        }

        return new HelperTriangleMesh(vertices, indices);
    }
    inline HelperTriangleMesh* HelperSyntheticMeshBuilder::generateSphere(int subdivision)
    {
        std::vector<MathVector3f> vertices;
        std::vector<int> indices;

        generateSphere(subdivision, indices, vertices);

        return new HelperTriangleMesh(vertices, indices);
    }

    inline HelperTriangleMesh* HelperSyntheticMeshBuilder::generateSlot(float x0, float y0, float xSize, float ySize)
    {
        std::vector<MathVector3f> vertices;
        std::vector<int> indices;

        generateSlot(indices, vertices, x0, y0,xSize, ySize);

        return new HelperTriangleMesh(vertices, indices);
    }

    inline void HelperSyntheticMeshBuilder::generateSlot(std::vector<int>& indices, std::vector<MathVector3f>& vertices, float x0, float y0, float xSize, float ySize)
    {
        float s = 0.5f;
        float x = 0.5f * xSize;
        float y = 0.5f * ySize;

        vertices.push_back(MathVector3f(-s,  s, 0));
        vertices.push_back(MathVector3f( 0,  s, 0));
        vertices.push_back(MathVector3f( s,  s, 0));
        vertices.push_back(MathVector3f( s,  0, 0));
        vertices.push_back(MathVector3f( s, -s, 0));
        vertices.push_back(MathVector3f( 0, -s, 0));
        vertices.push_back(MathVector3f(-s, -s, 0));
        vertices.push_back(MathVector3f(-s,  0, 0));

        vertices.push_back(MathVector3f(x0-x, y0+y, 0));
        vertices.push_back(MathVector3f(x0+x, y0+y, 0));
        vertices.push_back(MathVector3f(x0+x, y0-y, 0));
        vertices.push_back(MathVector3f(x0-x, y0-y, 0));

        indices.push_back(0); indices.push_back(1);     indices.push_back(8);
        indices.push_back(1); indices.push_back(9);     indices.push_back(8);
        indices.push_back(1); indices.push_back(2);     indices.push_back(9);
        indices.push_back(9); indices.push_back(2);     indices.push_back(3);
        indices.push_back(9); indices.push_back(3);     indices.push_back(10);
        indices.push_back(10); indices.push_back(3);     indices.push_back(4);
        indices.push_back(10); indices.push_back(4);     indices.push_back(5);
        indices.push_back(11); indices.push_back(10);     indices.push_back(5);
        indices.push_back(6); indices.push_back(11);     indices.push_back(5);
        indices.push_back(7); indices.push_back(11);     indices.push_back(6);
        indices.push_back(7); indices.push_back(8);     indices.push_back(11);
        indices.push_back(7); indices.push_back(0);     indices.push_back(8);


    }

    inline void HelperSyntheticMeshBuilder::generateBar(std::vector<int>& indices, std::vector<MathVector3f>& vertices, float length, float thickness)
    {
        const float x = 0.5f * thickness;
        const float y = 0.5f * length;

        vertices.push_back(MathVector3f(-x, -y, 0));
        vertices.push_back(MathVector3f(-x, y, 0));
        vertices.push_back(MathVector3f(x, y, 0));
        vertices.push_back(MathVector3f(x, -y, 0));

        indices.push_back(0); indices.push_back(1); indices.push_back(2);
        indices.push_back(0); indices.push_back(2); indices.push_back(3);
    }

    inline HelperTriangleMesh* HelperSyntheticMeshBuilder::generateBar(float length, float thickness)
    {
        std::vector<MathVector3f> vertices;
        std::vector<int> indices;

        generateBar(indices, vertices, length, thickness);

        return new HelperTriangleMesh(vertices, indices);
    }

    inline void HelperSyntheticMeshBuilder::generateTriangleFan(std::vector<int>& indices, std::vector<MathVector3f>& vertices, size_t vertexCount)
    {
        /* The apex first, and it is the center: every triangle of the disk then holds the center
        among its vertices, which is what puts all the spokes through one point. */
        vertices.push_back(MathVector3f::Zero());

        const float dt = -2.f * (float)M_PI / (float)vertexCount;
        float theta = dt / 2.;

        for (size_t i = 0; i < vertexCount; i++)
        {
            vertices.push_back(MathVector3f(cos(theta), sin(theta), 0));
            theta += dt;
        }

        for (size_t i = 0; i < vertexCount; i++)
        {
            indices.push_back(0);
            indices.push_back(1 + (int)i);
            indices.push_back(1 + (int)((i + 1) % vertexCount));
        }
    }

    inline HelperTriangleMesh* HelperSyntheticMeshBuilder::generateTriangleFan(size_t vertexCount, int subdivision)
    {
        std::vector<MathVector3f> vertices;
        std::vector<int> indices;

        generateTriangleFan(indices, vertices, vertexCount);

        for (size_t i = 0; i < subdivision; i++)
        {
            subdivide(indices, vertices);
        }

        return new HelperTriangleMesh(vertices, indices);
    }

    inline void HelperSyntheticMeshBuilder::generateCone(std::vector<int>& indices, std::vector<MathVector3f>& vertices, float height, float baseRadius, int sides)
    {
        /* The apex is the origin, so that a cone placed by rotation alone has its tip wherever the
        scene puts the center, and every edge of its wall runs through that one point. */
        vertices.push_back(MathVector3f::Zero());
        vertices.push_back(MathVector3f(0, 0, height));

        for (int i = 0; i < sides; i++)
        {
            const float theta = 2.f * (float)M_PI * (float)i / (float)sides;
            vertices.push_back(MathVector3f(baseRadius * cos(theta), baseRadius * sin(theta), height));
        }

        for (int i = 0; i < sides; i++)
        {
            const int current = 2 + i;
            const int next = 2 + (i + 1) % sides;

            indices.push_back(0); indices.push_back(next); indices.push_back(current);
            indices.push_back(1); indices.push_back(current); indices.push_back(next);
        }
    }

    inline HelperTriangleMesh* HelperSyntheticMeshBuilder::generateCone(float height, float baseRadius, int sides)
    {
        std::vector<MathVector3f> vertices;
        std::vector<int> indices;

        generateCone(indices, vertices, height, baseRadius, sides);

        return new HelperTriangleMesh(vertices, indices);
    }

    inline void HelperSyntheticMeshBuilder::generateSpike(std::vector<int>& indices, std::vector<MathVector3f>& vertices, float height, float baseRadius)
    {
        /* Four vertices and four triangles, the apex at the origin: a spike thin enough to be a
        cactus needle, and closed, so that the three faces that run out from the apex are the whole
        of it. Being four rather than many, the edges of a spike are few and each of them is a long
        one, which is what a search has to resolve when it splits a polytope by the facet of one. */
        vertices.push_back(MathVector3f::Zero());

        for (int i = 0; i < 3; i++)
        {
            const float theta = 2.f * (float)M_PI * (float)i / 3.f;
            vertices.push_back(MathVector3f(baseRadius * cos(theta), baseRadius * sin(theta), height));
        }

        indices.push_back(0); indices.push_back(2); indices.push_back(1);
        indices.push_back(0); indices.push_back(3); indices.push_back(2);
        indices.push_back(0); indices.push_back(1); indices.push_back(3);
        indices.push_back(1); indices.push_back(2); indices.push_back(3);
    }

    inline HelperTriangleMesh* HelperSyntheticMeshBuilder::generateSpike(float height, float baseRadius)
    {
        std::vector<MathVector3f> vertices;
        std::vector<int> indices;

        generateSpike(indices, vertices, height, baseRadius);

        return new HelperTriangleMesh(vertices, indices);
    }

    inline void HelperSyntheticMeshBuilder::generateRegularPolygon(std::vector<int>& indices, std::vector<MathVector3f> & vertices, size_t vertexCount)
    {
        if (vertexCount == 1)
        {
            vertices.push_back(MathVector3f::Zero());
            indices.push_back(0);
        }
        else if (vertexCount == 2)
        {
            vertices.push_back(MathVector3f(-1, 0, 0));
            vertices.push_back(MathVector3f(1, 0, 0));
            indices.push_back(0);
            indices.push_back(1);
        }
        else
        {               
            float dt = - 2.f * (float) M_PI / (float)vertexCount;
            float theta = dt / 2.;
            for (size_t i = 0; i < vertexCount; i++)
            {
                vertices.push_back(MathVector3f(cos(theta), sin(theta), 0));

                theta += dt;      
                if (i >= 2)
                {
                    indices.push_back(0);
                    indices.push_back(i - 1);
                    indices.push_back(i);
                }         
            }           
        }
    }

    inline void HelperSyntheticMeshBuilder::removeFaces(HelperTriangleMesh * mesh, size_t count)
    {
        std::vector<int>& indices = mesh->getIndices();

        for (size_t i = 0; i < count; i++)
        {
            size_t face = rand() % (indices.size() / 3);

            indices[face * 3 + 0] = indices[indices.size() - 3];
            indices[face * 3 + 1] = indices[indices.size() - 2];
            indices[face * 3 + 2] = indices[indices.size() - 1];
            indices.resize(indices.size() - 3);
        }
    }

    inline void HelperSyntheticMeshBuilder::addRandomness(std::vector<MathVector3f> & vertices, float randomness)
    {
        if (randomness == 0.0)
            return;

        for (size_t i = 0; i < vertices.size(); i++)
        {
            MathVector3f random((float)rand() / (float)(RAND_MAX), (float)rand() / (float)(RAND_MAX), (float)rand() / (float)(RAND_MAX));
            random.normalize();
            random *= randomness;
            vertices[i] += random;
        }
    }

    inline void HelperSyntheticMeshBuilder::rescaleToUnitBox(HelperTriangleMeshContainer * scene)
    {
        auto myMeshArray = scene->getMeshArray();

        std::vector<MathVector3f> myPoints;
        for (auto iter = myMeshArray.begin(); iter != myMeshArray.end(); iter++)
        {
            MathVector3f myMin, myMax;
            MathArithmetic<float>::getMinMax((*iter)->getVertices(), myMin, myMax);

            myPoints.push_back(myMin);
            myPoints.push_back(myMax);
        }

        MathVector3f myMin;
        MathVector3f myMax;

        MathArithmetic<float>::getMinMax(myPoints, myMin, myMax);

        MathVector3f myMiddle = (myMin + myMax) * (-0.5);
        MathVector3f myExtent = myMax - myMin;
        float m = myExtent.x;
        m = m > myExtent.y ? m : myExtent.y;
        m = m > myExtent.z ? m : myExtent.z;
        m = 1.0f / m;

        for (auto iter = myMeshArray.begin(); iter != myMeshArray.end(); iter++)
        {
            translate((*iter), myMiddle);
            scale((*iter), m);
        }
    }

    inline void HelperSyntheticMeshBuilder::scale(std::vector<MathVector3f> & vertices, float scale)
    {
        for (size_t i = 0; i < vertices.size(); i++)
        {
            vertices[i] *= scale;
        }
    }

    inline void HelperSyntheticMeshBuilder::scale(HelperTriangleMeshContainer * scene, float aScale)
    {
        auto myMeshArray = scene->getMeshArray();

        for (auto iter = myMeshArray.begin(); iter != myMeshArray.end(); iter++)
        {
            scale((*iter), aScale);
        }
    }

    inline void HelperSyntheticMeshBuilder::rotate(HelperTriangleMeshContainer * scene, float pitch, float yaw, float roll)
    {
        auto myMeshArray = scene->getMeshArray();

        for (auto iter = myMeshArray.begin(); iter != myMeshArray.end(); iter++)
        {
            rotate((*iter), pitch, yaw, roll);
        }
    }

    inline void HelperSyntheticMeshBuilder::translate(HelperTriangleMeshContainer * scene, const MathVector3f & translation)
    {
        auto myMeshArray = scene->getMeshArray();

        for (auto iter = myMeshArray.begin(); iter != myMeshArray.end(); iter++)
        {
            translate((*iter), translation);
        }
    }

    inline void HelperSyntheticMeshBuilder::rotate(std::vector<MathVector3f> & vertices, float pitch, float yaw, float roll)
    {
        MathMatrixf pitchMatrix;
        pitchMatrix.setRotateX(pitch);

        MathMatrixf yawMatrix;
        yawMatrix.setRotateY(yaw);

        MathMatrixf rollMatrix;
        rollMatrix.setRotateZ(roll);

        for (size_t i = 0; i < vertices.size(); i++)
        {
            //TODO replace this by a single matrix concatenation
            vertices[i] = pitchMatrix.multiply(vertices[i]);
            vertices[i] = yawMatrix.multiply(vertices[i]);
            vertices[i] = rollMatrix.multiply(vertices[i]);
        }
    }

    inline void HelperSyntheticMeshBuilder::translate(std::vector<MathVector3f> & vertices, const MathVector3f & translation)
    {
        for (size_t i = 0; i < vertices.size(); i++)
        {
            vertices[i] += translation;
        }
    }

    inline void HelperSyntheticMeshBuilder::addRandomness(HelperTriangleMesh * mesh, float randomness)
    {
        addRandomness(mesh->getVertices(), randomness);
    }

    inline void HelperSyntheticMeshBuilder::scale(HelperTriangleMesh * mesh, float s)
    {
        scale(mesh->getVertices(), s);
    }

    inline void HelperSyntheticMeshBuilder::rotate(HelperTriangleMesh * mesh, float pitch, float yaw, float roll)
    {
        rotate(mesh->getVertices(), pitch, yaw, roll);
    }

    inline void HelperSyntheticMeshBuilder::translate(HelperTriangleMesh * mesh, const MathVector3f & translation)
    {
        translate(mesh->getVertices(), translation);
    }
}
