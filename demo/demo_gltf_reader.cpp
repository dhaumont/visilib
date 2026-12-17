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

#include "demo_gltf_reader.h"

#include <array>
#include <cctype>
#include <cstring>
#include <iostream>
#include <limits>
#include <memory>
#include <set>
#include <vector>

#include "helper_triangle_mesh.h"
#include "helper_triangle_mesh_container.h"

/* tinygltf, with the json of the demo (one copy in the build) and without any image decoder: the occluders need the
geometry only. This file holds its implementation. */
#include "external/json/json.hpp"
#define TINYGLTF_NO_INCLUDE_JSON
#define TINYGLTF_NO_STB_IMAGE
#define TINYGLTF_NO_STB_IMAGE_WRITE
#define TINYGLTF_NO_EXTERNAL_IMAGE
#define TINYGLTF_IMPLEMENTATION
#include "external/tinygltf/tiny_gltf.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
    /* A 4x4 transform, column-major as glTF writes it: element (row r, column c) at [4 * c + r]. */
    typedef std::array<double, 16> Matrix;

    Matrix identity()
    {
        Matrix m{};
        m[0] = m[5] = m[10] = m[15] = 1.0;
        return m;
    }

    Matrix multiply(const Matrix& a, const Matrix& b)
    {
        Matrix m{};
        for (int c = 0; c < 4; c++)
            for (int r = 0; r < 4; r++)
            {
                double sum = 0.0;
                for (int k = 0; k < 4; k++)
                    sum += a[4 * k + r] * b[4 * c + k];
                m[4 * c + r] = sum;
            }
        return m;
    }

    /* The local transform of a node: its matrix, else T * R * S. */
    Matrix getLocalTransform(const tinygltf::Node& aNode)
    {
        if (aNode.matrix.size() == 16)
        {
            Matrix m{};
            std::copy(aNode.matrix.begin(), aNode.matrix.end(), m.begin());
            return m;
        }
        Matrix m = identity();
        if (aNode.scale.size() == 3)
        {
            Matrix s = identity();
            s[0] = aNode.scale[0];
            s[5] = aNode.scale[1];
            s[10] = aNode.scale[2];
            m = multiply(s, m);
        }
        if (aNode.rotation.size() == 4)
        {
            // the unit quaternion (x, y, z, w) as a rotation matrix
            const double x = aNode.rotation[0], y = aNode.rotation[1], z = aNode.rotation[2], w = aNode.rotation[3];
            Matrix r = identity();
            r[0] = 1.0 - 2.0 * (y * y + z * z); r[4] = 2.0 * (x * y - z * w);       r[8] = 2.0 * (x * z + y * w);
            r[1] = 2.0 * (x * y + z * w);       r[5] = 1.0 - 2.0 * (x * x + z * z); r[9] = 2.0 * (y * z - x * w);
            r[2] = 2.0 * (x * z - y * w);       r[6] = 2.0 * (y * z + x * w);       r[10] = 1.0 - 2.0 * (x * x + y * y);
            m = multiply(r, m);
        }
        if (aNode.translation.size() == 3)
        {
            Matrix t = identity();
            t[12] = aNode.translation[0];
            t[13] = aNode.translation[1];
            t[14] = aNode.translation[2];
            m = multiply(t, m);
        }
        return m;
    }

    /* The bytes of the element anIndex of an accessor, after the checks of getAccessorData. */
    struct AccessorData
    {
        const unsigned char* first = nullptr;
        size_t stride = 0;
        size_t count = 0;
    };

    /* Where the elements of an accessor are, checked against its buffer view and its buffer: false when it has no
    buffer view (sparse, or all zeros) or reaches out of them. */
    bool getAccessorData(const tinygltf::Model& aModel, const tinygltf::Accessor& anAccessor, AccessorData& aData, std::string& anError)
    {
        if (anAccessor.bufferView < 0 || anAccessor.bufferView >= int(aModel.bufferViews.size()))
        {
            anError = "an accessor without a buffer view";
            return false;
        }
        const tinygltf::BufferView& view = aModel.bufferViews[anAccessor.bufferView];
        if (view.buffer < 0 || view.buffer >= int(aModel.buffers.size()))
        {
            anError = "a buffer view without a buffer";
            return false;
        }
        const std::vector<unsigned char>& buffer = aModel.buffers[view.buffer].data;
        const int componentSize = tinygltf::GetComponentSizeInBytes(uint32_t(anAccessor.componentType));
        const int components = tinygltf::GetNumComponentsInType(uint32_t(anAccessor.type));
        if (componentSize <= 0 || components <= 0)
        {
            anError = "an accessor of an unknown type";
            return false;
        }
        const size_t elementSize = size_t(componentSize) * size_t(components);
        const size_t stride = view.byteStride != 0 ? size_t(view.byteStride) : elementSize;
        const size_t count = anAccessor.count;
        if (count == 0)
        {
            aData = AccessorData();
            return true;
        }
        // the last element must end within the view, and the view within the buffer (the sums cannot overflow)
        const size_t limit = std::numeric_limits<size_t>::max() / 4;
        if (stride < elementSize || count > limit / stride || anAccessor.byteOffset > limit || view.byteOffset > limit || view.byteLength > limit
            || anAccessor.byteOffset + stride * (count - 1) + elementSize > view.byteLength || view.byteOffset + view.byteLength > buffer.size())
        {
            anError = "an accessor reaches out of its buffer";
            return false;
        }
        aData.first = buffer.data() + view.byteOffset + anAccessor.byteOffset;
        aData.stride = stride;
        aData.count = count;
        return true;
    }

    /* The triangles of a primitive, as indices of its vertices: its indices, or 0..n-1, grouped by its mode. */
    bool getTriangles(const tinygltf::Model& aModel, const tinygltf::Primitive& aPrimitive, size_t aVertexCount,
        std::vector<uint32_t>& someTriangles, std::string& anError)
    {
        std::vector<uint32_t> indices;
        if (aPrimitive.indices >= 0)
        {
            if (aPrimitive.indices >= int(aModel.accessors.size()))
            {
                anError = "a primitive with indices out of the accessors";
                return false;
            }
            const tinygltf::Accessor& accessor = aModel.accessors[aPrimitive.indices];
            AccessorData data;
            if (accessor.type != TINYGLTF_TYPE_SCALAR || !getAccessorData(aModel, accessor, data, anError))
            {
                if (anError.empty())
                    anError = "indices that are not scalars";
                return false;
            }
            indices.resize(data.count);
            for (size_t i = 0; i < data.count; i++)
            {
                const unsigned char* p = data.first + i * data.stride;
                switch (accessor.componentType)
                {
                case TINYGLTF_COMPONENT_TYPE_UNSIGNED_BYTE: indices[i] = *p; break;
                case TINYGLTF_COMPONENT_TYPE_UNSIGNED_SHORT: { uint16_t v; std::memcpy(&v, p, 2); indices[i] = v; break; }
                case TINYGLTF_COMPONENT_TYPE_UNSIGNED_INT: { uint32_t v; std::memcpy(&v, p, 4); indices[i] = v; break; }
                default:
                    anError = "indices of an unsupported component type";
                    return false;
                }
                if (indices[i] >= aVertexCount)
                {
                    anError = "an index beyond the vertices of its primitive";
                    return false;
                }
            }
        }
        else
        {
            indices.resize(aVertexCount);
            for (size_t i = 0; i < aVertexCount; i++)
                indices[i] = uint32_t(i);
        }

        switch (aPrimitive.mode)
        {
        case TINYGLTF_MODE_TRIANGLES:
            for (size_t i = 0; i + 2 < indices.size(); i += 3)
                someTriangles.insert(someTriangles.end(), { indices[i], indices[i + 1], indices[i + 2] });
            break;
        case TINYGLTF_MODE_TRIANGLE_STRIP:
            // every other triangle turned over, so that they all keep the orientation of the first
            for (size_t i = 0; i + 2 < indices.size(); i++)
            {
                if (i % 2 == 0)
                    someTriangles.insert(someTriangles.end(), { indices[i], indices[i + 1], indices[i + 2] });
                else
                    someTriangles.insert(someTriangles.end(), { indices[i + 1], indices[i], indices[i + 2] });
            }
            break;
        case TINYGLTF_MODE_TRIANGLE_FAN:
            for (size_t i = 1; i + 1 < indices.size(); i++)
                someTriangles.insert(someTriangles.end(), { indices[0], indices[i], indices[i + 1] });
            break;
        default:
            break;
        }
        return true;
    }

    bool isTriangleMode(int aMode)
    {
        return aMode == TINYGLTF_MODE_TRIANGLES || aMode == TINYGLTF_MODE_TRIANGLE_STRIP || aMode == TINYGLTF_MODE_TRIANGLE_FAN;
    }

    /* The walk of the node tree: each node with a mesh adds its mesh, in world coordinates, to someMeshes. */
    class SceneWalker
    {
    public:
        SceneWalker(const tinygltf::Model& aModel, DemoGltfReader::Statistics& aStatistics)
            : mModel(aModel), mStatistics(aStatistics)
        {
        }

        bool visit(int aNode, const Matrix& aParent, std::vector<std::unique_ptr<HelperTriangleMesh>>& someMeshes, std::string& anError)
        {
            if (aNode < 0 || aNode >= int(mModel.nodes.size()))
            {
                anError = "a node out of the nodes";
                return false;
            }
            // a damaged file may loop: a node is not entered again below itself
            if (!mPath.insert(aNode).second)
            {
                anError = "a node is its own ancestor";
                return false;
            }
            mStatistics.nodes++;
            const tinygltf::Node& node = mModel.nodes[aNode];
            const Matrix world = multiply(aParent, getLocalTransform(node));
            if (node.mesh >= 0)
            {
                if (node.mesh >= int(mModel.meshes.size()))
                {
                    anError = "a node with a mesh out of the meshes";
                    return false;
                }
                if (!addMesh(mModel.meshes[node.mesh], world, someMeshes, anError))
                    return false;
            }
            for (int child : node.children)
            {
                if (!visit(child, world, someMeshes, anError))
                    return false;
            }
            mPath.erase(aNode);
            return true;
        }

    private:
        bool addMesh(const tinygltf::Mesh& aMesh, const Matrix& aWorld, std::vector<std::unique_ptr<HelperTriangleMesh>>& someMeshes, std::string& anError)
        {
            std::vector<float> vertices;
            std::vector<int> triangles;
            for (const tinygltf::Primitive& primitive : aMesh.primitives)
            {
                const auto position = primitive.attributes.find("POSITION");
                if (!isTriangleMode(primitive.mode) || position == primitive.attributes.end()
                    || position->second < 0 || position->second >= int(mModel.accessors.size()))
                {
                    mStatistics.skippedPrimitives++;
                    continue;
                }
                const tinygltf::Accessor& accessor = mModel.accessors[position->second];
                if (accessor.type != TINYGLTF_TYPE_VEC3 || accessor.componentType != TINYGLTF_COMPONENT_TYPE_FLOAT
                    || accessor.normalized || accessor.sparse.isSparse || accessor.bufferView < 0)
                {
                    // quantized, normalized or sparse positions: none of the models of the demo has them
                    mStatistics.skippedPrimitives++;
                    continue;
                }
                AccessorData data;
                if (!getAccessorData(mModel, accessor, data, anError))
                    return false;
                std::vector<uint32_t> primitiveTriangles;
                if (!getTriangles(mModel, primitive, data.count, primitiveTriangles, anError))
                    return false;
                if (vertices.size() / 3 + data.count > size_t(std::numeric_limits<int>::max()))
                {
                    anError = "a mesh with more vertices than an int counts";
                    return false;
                }
                const int first = int(vertices.size() / 3);
                for (size_t i = 0; i < data.count; i++)
                {
                    float p[3];
                    std::memcpy(p, data.first + i * data.stride, sizeof(p));
                    for (int r = 0; r < 3; r++)
                        vertices.push_back(float(aWorld[r] * p[0] + aWorld[4 + r] * p[1] + aWorld[8 + r] * p[2] + aWorld[12 + r]));
                }
                for (uint32_t index : primitiveTriangles)
                    triangles.push_back(first + int(index));
            }
            if (triangles.empty())
                return true;
            mStatistics.meshInstances++;
            mStatistics.triangles += triangles.size() / 3;
            someMeshes.emplace_back(new HelperTriangleMesh(vertices, triangles));
            return true;
        }

        const tinygltf::Model& mModel;
        DemoGltfReader::Statistics& mStatistics;
        std::set<int> mPath;    /* the nodes from the root to the one visited */
    };

    bool hasExtension(const std::string& aPath, const char* anExtension)
    {
        const size_t length = std::strlen(anExtension);
        if (aPath.size() < length)
            return false;
        for (size_t i = 0; i < length; i++)
        {
            if (std::tolower((unsigned char)aPath[aPath.size() - length + i]) != anExtension[i])
                return false;
        }
        return true;
    }
}

bool DemoGltfReader::read(const std::string& aPath, HelperTriangleMeshContainer* aContainer, std::string& anError, Statistics* aStatistics)
{
    anError.clear();
    Statistics statistics;
    tinygltf::Model model;
    tinygltf::TinyGLTF loader;
    // no image is decoded: an embedded texture is accepted as it is, and left aside
    loader.SetImageLoader([](tinygltf::Image*, const int, std::string*, std::string*, int, int, const unsigned char*, int, void*) { return true; }, nullptr);
    std::string error, warning;
    const bool loaded = hasExtension(aPath, ".gltf") ? loader.LoadASCIIFromFile(&model, &error, &warning, aPath)
                                                     : loader.LoadBinaryFromFile(&model, &error, &warning, aPath);
    if (!warning.empty())
        std::cerr << "glTF '" << aPath << "': " << warning << std::endl;
    if (!loaded)
    {
        anError = error.empty() ? "cannot read the file" : error;
        return false;
    }

    // the roots: those of the default scene, else of the first one, else every node no other node holds
    std::vector<int> roots;
    if (!model.scenes.empty())
    {
        const int scene = model.defaultScene >= 0 && model.defaultScene < int(model.scenes.size()) ? model.defaultScene : 0;
        roots = model.scenes[scene].nodes;
    }
    else
    {
        std::vector<char> held(model.nodes.size(), 0);
        for (const tinygltf::Node& node : model.nodes)
            for (int child : node.children)
                if (child >= 0 && child < int(held.size()))
                    held[child] = 1;
        for (size_t i = 0; i < model.nodes.size(); i++)
            if (!held[i])
                roots.push_back(int(i));
    }

    std::vector<std::unique_ptr<HelperTriangleMesh>> meshes;
    SceneWalker walker(model, statistics);
    for (int root : roots)
    {
        if (!walker.visit(root, identity(), meshes, anError))
        {
            anError = "'" + aPath + "': " + anError;
            return false;
        }
    }
    if (statistics.skippedPrimitives > 0)
        std::cerr << "glTF '" << aPath << "': " << statistics.skippedPrimitives << " primitive(s) left out (points, lines, or positions not in floats)" << std::endl;
    // the container is filled once the whole file has read
    for (std::unique_ptr<HelperTriangleMesh>& mesh : meshes)
        aContainer->add(mesh.release());
    if (aStatistics != nullptr)
        *aStatistics = statistics;
    return true;
}
