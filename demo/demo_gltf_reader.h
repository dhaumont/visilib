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

#include <string>

namespace visilib
{
    class HelperTriangleMeshContainer;
}

namespace visilibDemo
{
    /* The triangles of a glTF model, binary (.glb) or text (.gltf), read with tinygltf: the occluders of a scene
    description of the GLB format (see DemoOccludersScene).

    The default scene is walked (the first one without a default, every root node without any scene), each node with
    its world transform: its matrix, or its translation, rotation and scale. Every node holding a mesh adds one
    triangle mesh to the container, its primitives merged and its positions in world coordinates, as an object of an
    .obj file does: a mesh used by several nodes is added once per node. Triangle strips and fans are turned into
    triangles; points and lines are left out. Materials, images, skins, morph targets and animations are not read:
    the meshes are taken in their rest pose. */
    class DemoGltfReader
    {
    public:
        /* What a read found. */
        struct Statistics
        {
            size_t nodes = 0;               /* the nodes visited */
            size_t meshInstances = 0;       /* the meshes added to the container */
            size_t triangles = 0;           /* their triangles */
            size_t skippedPrimitives = 0;   /* points, lines, and the primitives whose positions cannot be read */
        };

        /* Adds the meshes of the file at aPath to aContainer. False, with anError, when the file cannot be read or is
        damaged (an accessor out of its buffer, an index out of its vertices): the container is then left as it was.
        The warnings go to std::cerr. */
        static bool read(const std::string& aPath, visilib::HelperTriangleMeshContainer* aContainer, std::string& anError,
            Statistics* aStatistics = nullptr);
    };
}
