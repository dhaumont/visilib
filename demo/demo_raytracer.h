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
#include "visibility_light_geometry.h"
#include "visibility_split_tree.h"

namespace visilibDemo
{
    /* A ray tracer of the demo view, lighting the receiver of a shadow query: each pixel whose camera ray first meets
    the receiver is lit by the part of the light seen from the hit point. The other surfaces get a flat shading.
    - SPLIT_TREE: the exact visible part, from the split tree of the query (see visilib::VisibilitySplitTree): noise-free
      soft shadows, once the query has ended.
    - MONTE_CARLO: shadow rays from the point to samples of the light, without a query: the reference, noisy.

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

        enum Method
        {
            SPLIT_TREE,
            MONTE_CARLO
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
            size_t receiverPixels = 0;      /* pixels some view ray of which meets the receiver */
            size_t undecidedPixels = 0;     /* receiver pixels some of whose light was left undecided */
            size_t viewRays = 0;
            double meanVisited = 0.0;       /* tree nodes per view ray meeting the receiver (split tree) */
            size_t shadowRays = 0;          /* the rays cast to the light (Monte Carlo) */
            double seconds = 0.0;
        };

        /* The scene: triangles as consecutive triples of points. */
        void setTriangles(std::vector<visilib::MathVector3d> someTriangles);

        /* The split tree method: the tree, and its light and receiver. */
        void setTree(std::shared_ptr<const visilib::VisibilitySplitTree> aTree);

        /* The Monte Carlo method: the light and the receiver, sampled with aSamples points of the light per receiver
        point (a point or a directional light casts a single ray). */
        void setLight(const visilib::VisibilityLightGeometry& aLight, int aSamples);

        /* Supersampling: aSide x aSide view rays per pixel, on a regular grid of the pixel, averaged. */
        void setSupersampling(int aSide) { mSupersampling = std::max(1, aSide); }

        Method getMethod() const { return mMethod; }
        int getSamples() const { return mSamples; }
        int getSupersampling() const { return mSupersampling; }

        /* Trace a width x height image of aCamera (height from the aspect of the viewport); progress goes from 0 to 1,
        and stop ends the work early (the image is then incomplete). Several threads share the rows. */
        void render(const Camera& aCamera, int aWidth, std::atomic<float>& aProgress, const std::atomic<bool>& aStop);

        /* The image in RGBA, composed in aShading from the last render. */
        void compose(Shading aShading, std::vector<unsigned char>& someRGBA) const;

        /* The visible share of the light at each pixel (row by row, top first), negative off the receiver: to compare
        two renders of one view. */
        void getVisibilityRatios(std::vector<float>& someRatios) const;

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
        enum SampleKind : unsigned char { BACKGROUND, SURFACE, RECEIVER };
        /* What one view ray meets. */
        struct Sample
        {
            SampleKind kind = BACKGROUND;
            float shade = 0.0f;           /* the flat shading of a surface */
            float visible = 0.0f;         /* the receiver: form factors (see VisibilitySplitTree::Lighting) */
            float undecided = 0.0f;
            float unoccluded = 0.0f;
        };
        /* The view rays of a pixel, summed by what they met: the image is composed from these in either shading. */
        struct Pixel
        {
            unsigned short samples = 0;
            unsigned short surface = 0;   /* the rays meeting a surface of the scene */
            unsigned short receiver = 0;  /* the rays meeting the receiver */
            float shade = 0.0f;           /* the sum of the shading of the surfaces met */
            float visible = 0.0f;         /* sums over the receiver rays */
            float ratio = 0.0f;           /* visible / unoccluded */
            float undecided = 0.0f;
            float unoccluded = 0.0f;      /* the largest */
        };

        void build();
        int buildNode(int aFirst, int aCount, int aDepth);
        /* The closest hit along origin + t direction, t in (0, aMaximum): the triangle (-1 for none, -2 for the receiver) */
        int intersect(const visilib::MathVector3d& anOrigin, const visilib::MathVector3d& aDirection, double& t) const;
        /* Whether an occluder triangle cuts the segment from anOrigin to anOrigin + aDirection (its ends excluded). */
        bool isOccluded(const visilib::MathVector3d& anOrigin, const visilib::MathVector3d& aDirection) const;
        /* Monte Carlo: the visible form factor at x of normal n (see Pixel), and the rays cast. */
        double sampleLight(const visilib::MathVector3d& x, const visilib::MathVector3d& n, double anUnoccluded, unsigned aSeed, size_t& aRays) const;
        /* The view ray through the window point (wx, wy). */
        void traceSample(const Camera& aCamera, double wx, double wy, unsigned aSeed, Sample& aSample, size_t& aVisited, size_t& aRays) const;
        void tracePixel(const Camera& aCamera, int x, int y, Pixel& aPixel, size_t& aVisited, size_t& aRays) const;

        std::vector<visilib::MathVector3d> mTriangles;
        std::vector<int> mOrder;          /* the triangles in the order of the leaves */
        std::vector<BvhNode> mNodes;
        Method mMethod = SPLIT_TREE;
        std::shared_ptr<const visilib::VisibilitySplitTree> mTree;
        visilib::VisibilityLightGeometry mLight;  /* the light and the receiver, of the tree or as given */
        int mSamples = 64;
        int mSupersampling = 1;
        std::vector<Pixel> mPixels;
        int mWidth = 0, mHeight = 0;
        Statistics mStatistics;
    };
}
