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

#include <atomic>
#include <memory>
#include <vector>

#include "math_vector_3.h"
#include "visibility_split_tree.h"

namespace visilibDemo
{
    /* A ray tracer of the demo view, lighting the receiver with the split tree of a shadow query (see
    visilib::VisibilitySplitTree): each pixel whose camera ray first meets the receiver is lit by the exact visible part
    of the light seen from the hit point, which makes noise-free soft shadows. The other surfaces get a flat shading.

    The renderer owns everything it reads (the triangles, the tree, the camera), so that the scene can change while it
    runs; it keeps per pixel the lighting it found, and the image is composed from it in either shading without
    tracing again. */
    class DemoRayTracer
    {
    public:
        enum Shading
        {
            IRRADIANCE,        /* the visible form factor, over the largest unoccluded one of the image's receiver */
            VISIBILITY_RATIO   /* the visible form factor over the unoccluded one, at each point */
        };

        /* The view the image is traced from: the matrices and the viewport of the 3D view (OpenGL conventions). */
        struct Camera
        {
            double modelview[16];
            double projection[16];
            int viewport[4];
        };

        struct Statistics
        {
            size_t receiverPixels = 0;
            size_t undecidedPixels = 0;     /* receiver pixels some of whose light was left undecided */
            double meanVisited = 0.0;       /* tree nodes per receiver pixel */
            double seconds = 0.0;
        };

        /* The scene: triangles as consecutive triples of points. */
        void setTriangles(std::vector<visilib::MathVector3d> someTriangles);

        void setTree(std::shared_ptr<const visilib::VisibilitySplitTree> aTree) { mTree = aTree; }

        /* Trace a width x height image of aCamera (height from the aspect of the viewport); progress goes from 0 to 1,
        and stop ends the work early (the image is then incomplete). Several threads share the rows. */
        void render(const Camera& aCamera, int aWidth, std::atomic<float>& aProgress, const std::atomic<bool>& aStop);

        /* The image in RGBA, composed in aShading from the last render. */
        void compose(Shading aShading, std::vector<unsigned char>& someRGBA) const;

        int getWidth() const { return mWidth; }
        int getHeight() const { return mHeight; }
        const Statistics& getStatistics() const { return mStatistics; }

    private:
        struct Box
        {
            visilib::MathVector3d lower, upper;
        };
        struct BvhNode
        {
            Box box;
            int left = -1, right = -1;    /* children, -1 for a leaf */
            int first = 0, count = 0;     /* triangles of a leaf */
        };
        enum PixelKind : unsigned char { BACKGROUND, SURFACE, RECEIVER };
        struct Pixel
        {
            PixelKind kind = BACKGROUND;
            float shade = 0.0f;           /* the flat shading of a surface */
            float visible = 0.0f;         /* the receiver: form factors (see VisibilitySplitTree::Lighting) */
            float undecided = 0.0f;
            float unoccluded = 0.0f;
        };

        void build();
        int buildNode(int aFirst, int aCount, int aDepth);
        /* The closest hit along origin + t direction, t in (0, aMaximum): the triangle (-1 for none, -2 for the receiver) */
        int intersect(const visilib::MathVector3d& anOrigin, const visilib::MathVector3d& aDirection, double& t) const;
        void tracePixel(const Camera& aCamera, int x, int y, Pixel& aPixel, size_t& aVisited) const;

        std::vector<visilib::MathVector3d> mTriangles;
        std::vector<int> mOrder;          /* the triangles in the order of the leaves */
        std::vector<BvhNode> mNodes;
        std::shared_ptr<const visilib::VisibilitySplitTree> mTree;
        std::vector<Pixel> mPixels;
        int mWidth = 0, mHeight = 0;
        Statistics mStatistics;
    };
}
