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

#include "visilib.h"
#include "geometry_occluder_set.h"
#include "helper_triangle_mesh_container.h"
#include "math_vector_3.h"
#include "demo_camera.h"
#include "visibility_light_geometry.h"
#include "visibility_split_tree.h"
#include "demo_bake_file.h"
#include "demo_ray_caster.h"

namespace visilibDemo
{
    /* A ray tracer of the demo view, lighting the receiver of a shadow query: each pixel whose camera ray first meets
    the receiver is lit by the part of the light seen from the hit point. The other surfaces get a flat shading.
    - SPLIT_TREE: the exact visible part, from the split tree of the query (see visilib::VisibilitySplitTree): noise-free
      soft shadows, once the query has ended.
    - MONTE_CARLO: shadow rays from the point to samples of the light, without a query: the reference, noisy.

    The renderer owns everything it reads (the triangles, the tree, the camera), so that the scene can change while it
    runs; it keeps per pixel the lighting it found, and the image is composed from it in either shading without
    tracing again.

    The image is traced by tiles of pixels, in phases, so that the rays of neighbour pixels are cast together (see
    DemoRayCaster: Embree packets when the demo is built with it): the view rays of the tile, then the shadow rays of
    their points (Monte Carlo), then the lighting.

    The scene rendering mode (setScene) lights every triangle of the scene, and the ground: through the split trees of
    a bake (DemoBakedScene), or by Monte Carlo. A surface is lit on the side the view ray meets it, by the part of the
    light in front of that side. A directional light (see visilib::VisibilityLightGeometry) lights every surface past
    its plane that faces its rays: each patch of the bake has its own light, the patch projected onto that plane.

    LAZY, in the scene mode: the exact visible part again, without a query. The points of the view rays are gathered
    first, a band of rows of tiles at a time, in groups of neighbours on one triangle; each group then grows a tree of
    its own (see visilib::VisibilityLazyShadow), and drops it. A point or a directional light has a single line per
    point: its shadow ray, as in Monte Carlo.

    SOFT_SHADOW_VOLUME, in the scene mode: the Monte Carlo image, from the same samples of the light, with one shadow ray
    per point instead of one per sample (see visilib::VisibilitySoftShadowVolume, Laine et al. 2005): the silhouette edges
    of the faces in the shaft of the group of the point tell which samples are hidden by as many faces as the one the
    reference ray is cast to. The groups are those of LAZY; a point or a directional light casts its single shadow ray.

    The ambient occlusion (setAmbientOcclusion, in the scene mode) shows the openness of the surfaces in the place of
    their light: LAZY by visilib::VisibilityLazyAmbientOcclusion, MONTE_CARLO by cosine weighted rays, SPLIT_TREE through
    the trees of a bake of its own, to the tiles of a box around each patch (see DemoSceneBaker). */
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
            MONTE_CARLO,
            LAZY,
            SOFT_SHADOW_VOLUME
        };

        /* A cost over the pixels of the image that show the receiver: what each pixel took, all its view rays together. */
        struct PixelCost
        {
            size_t total = 0;               /* over every pixel */
            double mean = 0.0;
            size_t median = 0;
            size_t p95 = 0;                 /* the smallest value 95% of the pixels do not exceed */
            size_t max = 0;
            int worstX = -1, worstY = -1;   /* the first pixel of that cost, from the top left (-1: no pixel shows the receiver) */
        };

        struct Statistics
        {
            size_t receiverPixels = 0;      /* pixels some view ray of which meets the receiver (a lit surface in the scene mode) */
            size_t unresolvedPixels = 0;    /* scene mode: pixels some view ray of which meets a patch whose query timed out or failed */
            size_t undecidedPixels = 0;     /* receiver pixels some of whose light was left undecided */
            size_t viewRays = 0;
            double meanVisited = 0.0;       /* tree nodes per view ray meeting the receiver (split tree) */
            size_t shadowRays = 0;          /* the rays cast to the light, or for the ambient occlusion (Monte Carlo) */
            size_t lazyTrees = 0;           /* lazy: the groups of points, each with its tree */
            size_t lazyOccluders = 0;       /* the occluders of these trees, summed */
            size_t lazyNodes = 0;           /* the nodes they grew, summed */
            size_t volumePoints = 0;        /* soft shadow volume: the points classified */
            size_t volumeTested = 0;        /* the edges tested, summed over the points */
            size_t volumeProjected = 0;     /* the edges that overlapped the light, summed */
            size_t volumeRays = 0;          /* the shadow rays cast, summed (one reference, plus one per unsafe sample) */
            double volumeSeconds[4] = {};   /* the time of the threads: collecting the faces of the groups, drawing the samples, classifying them, casting the rays */
            double viewSeconds = 0.0;       /* lazy: the part of the time before the trees (the view rays, the groups) */
            double occluderSeconds = 0.0;   /* lazy, soft shadow volume: the part of the time taken by their occluder set, made by the first render */
            double seconds = 0.0;
            bool embree = false;            /* the rays were cast with Embree (else the BVH of the demo) */
            int packetWidth = 1;            /* the rays cast at once (see DemoRayCaster) */
            PixelCost visitedPerPixel;      /* the tree nodes visited (split tree, lazy) */
            PixelCost shadowRaysPerPixel;   /* the shadow rays (Monte Carlo, soft shadow volume, and any point or directional light without a tree) */
        };

        /* The scene: triangles as consecutive triples of points. */
        void setTriangles(std::vector<visilib::MathVector3d> someTriangles);

        /* The split tree method: the tree, and its light and receiver. */
        void setTree(std::shared_ptr<const visilib::VisibilitySplitTree> aTree);

        /* The Monte Carlo method: the light and the receiver, sampled with aSamples points of the light per receiver
        point (a point or a directional light casts a single ray). */
        void setLight(const visilib::VisibilityLightGeometry& aLight, int aSamples);

        /* The scene rendering mode: every triangle is lit, and the ground polygon aGround (none when empty; the enlarged
        receiver of the bake when it enlarged it, see DemoBakedScene::getGroundPolygon). With a bake, each surface by
        the split tree of its patch (SPLIT_TREE: a patch not baked yet gets the flat shading, a patch whose query timed
        out or failed is drawn unresolved); without, by Monte Carlo with aSamples. */
        void setScene(const visilib::VisibilityLightGeometry& aLight, std::vector<visilib::MathVector3d> aGround, std::shared_ptr<const DemoBakedScene> aBake, int aSamples,
            bool aLightGeometry = true);

        /* The lazy method, in the place of that of setScene, called before (see LAZY). */
        void setLazy() { mMethod = LAZY; }

        /* The soft shadow volume method, in the place of that of setScene, called before (see SOFT_SHADOW_VOLUME): the
        samples of setScene. Monte Carlo for the ambient occlusion. */
        void setSoftShadowVolume() { mMethod = SOFT_SHADOW_VOLUME; }

        /* The ambient occlusion in the place of the light, after setScene: the occluders nearer than aRadius count,
        weighted by 1 - sqrt(distance / aRadius) with aFalloff. The image is the openness, in both shadings. Neither is
        read with a bake, which must be one of the ambient occlusion: its trees tell no distance. */
        void setAmbientOcclusion(double aRadius, bool aFalloff);

        /* The rays cast with Embree when the demo is built with it (the default), else with the BVH of the demo; aPacketWidth
        forces the width of the Embree packets (0: the native one). Before setTriangles, or it builds again. */
        void setEmbree(bool anEmbree, int aPacketWidth = 0);

        /* Shadows off: every lit point gets the whole light in front of it (its unoccluded form factor), neither the
        split tree nor shadow rays are read; a tree or a bake is then not needed, the light alone (setLight, or
        setScene without a bake). On by default. */
        void setShadows(bool aShadows) { mShadows = aShadows; }
        /* The largest number of faces of a leaf of the face BVH of the occluders of the lazy methods. */
        void setBvhLeafSize(size_t aLeafSize) { mBvhLeafSize = aLeafSize; }
        bool getShadows() const { return mShadows; }

        /* Backface culling (scene mode): a view ray meeting the back of a triangle (its winding clockwise as seen from
        the eye) goes through it, to the surface behind. The shadow rays still meet both sides. Off by default. */
        void setBackfaceCulling(bool aCulling) { mBackfaceCulling = aCulling; }
        bool getBackfaceCulling() const { return mBackfaceCulling; }

        /* Supersampling: aSide x aSide view rays per pixel, on a regular grid of the pixel, averaged. */
        void setSupersampling(int aSide) { mSupersampling = std::max(1, aSide); }

        /* The random samples of the light, and of the ambient occlusion: another seed, other samples. 0 by default. */
        void setSeed(unsigned aSeed) { mSeed = aSeed; }

        Method getMethod() const { return mMethod; }
        int getSamples() const { return mSamples; }
        int getSupersampling() const { return mSupersampling; }

        /* Trace a width x height image of aCamera (height from the aspect of the viewport); progress goes from 0 to 1,
        and stop ends the work early (the image is then incomplete). Several threads share the rows. */
        void render(const visilib::DemoCamera& aCamera, int aWidth, std::atomic<float>& aProgress, const std::atomic<bool>& aStop);

        /* The image in RGBA, composed in aShading from the last render; anIntensity multiplies the light of the receiver
        before the clamp to white. */
        void compose(Shading aShading, float anIntensity, std::vector<unsigned char>& someRGBA) const;

        /* The visible share of the light at each pixel (row by row, top first), negative off the receiver: to compare
        two renders of one view. */
        void getVisibilityRatios(std::vector<float>& someRatios) const;

        /* The surface the first view ray of each pixel met (row by row, top first): the triangle, -2 the ground or
        the receiver, -1 none. To find what a pixel shows. */
        void getHits(std::vector<int>& someHits) const;

        int getWidth() const { return mWidth; }
        int getHeight() const { return mHeight; }
        const Statistics& getStatistics() const { return mStatistics; }

    private:
        enum SampleKind : unsigned char { BACKGROUND, SURFACE, RECEIVER, UNRESOLVED };
        /* What one view ray meets. */
        struct Sample
        {
            SampleKind kind = BACKGROUND;
            int hit = -1;                 /* the triangle met, -2 the receiver */
            float shade = 0.0f;           /* the flat shading of a surface */
            float visible = 0.0f;         /* the receiver: form factors (see VisibilitySplitTree::Lighting) */
            float undecided = 0.0f;
            float unoccluded = 0.0f;
            unsigned visited = 0;         /* the cost of its lighting: tree nodes, shadow rays */
            unsigned shadowRays = 0;
        };
        /* The view rays of a pixel, summed by what they met: the image is composed from these in either shading. */
        struct Pixel
        {
            unsigned short samples = 0;
            int hit = -1;                 /* what the first ray met (see getHits) */
            unsigned short surface = 0;   /* the rays meeting a surface of the scene */
            unsigned short receiver = 0;  /* the rays meeting the receiver */
            unsigned short unresolved = 0; /* the rays meeting a patch whose query timed out or failed (scene mode) */
            float shade = 0.0f;           /* the sum of the shading of the surfaces met */
            float visible = 0.0f;         /* sums over the receiver rays */
            float ratio = 0.0f;           /* visible / unoccluded */
            float undecided = 0.0f;
            float unoccluded = 0.0f;      /* the largest */
        };
        /* The work of a pixel, summed over its rays (see Statistics::visitedPerPixel). Without initial values, and apart
        from Pixel: the array is allocated by one thread within the time of the image, and set by those of the tiles. */
        struct PixelWork
        {
            unsigned visited;
            unsigned shadowRays;
        };
        /* Monte Carlo at the point of one view ray: the visible form factor is unoccluded x free / weights, the
        weights of its shadow rays summed in the order they were drawn, those of the free ones once they are cast. */
        struct LightEstimate
        {
            bool sampled = false;
            double unoccluded = 0.0;
            double weights = 0.0;
            double free = 0.0;
        };
        /* A point the lazy method lights after its view ray: it waits for the others of its group. */
        struct LazyPoint
        {
            visilib::MathVector3d position;
            int hit = -1;                 /* the triangle, -2 the ground */
            unsigned char side = 0;       /* bit 0: the side of the normal of the triangle the view ray meets; bit 1: that of the plane of the light it is on */
            int pixel = 0;
            unsigned seed = 0;            /* soft shadow volume: that of the view ray, for the samples of the light */
            float unoccluded = 0.0f;
            float visible = 0.0f;         /* the result */
        };
        /* The work of one thread on one tile: its view rays and their samples, and the shadow rays of their points
        (each with its view ray and its weight). Kept from tile to tile, so that it is allocated once. */
        struct Tile
        {
            DemoRayBatch viewRays;
            std::vector<double> groundEnds;     /* the t of the receiver along each view ray, negative when it misses it */
            std::vector<unsigned> seeds;
            std::vector<int> pixels;            /* the pixel of each view ray */
            std::vector<Sample> samples;
            std::vector<LightEstimate> estimates;
            DemoRayBatch shadowRays;
            std::vector<size_t> shadowViews;
            std::vector<double> shadowWeights;
            std::vector<visilib::MathVector3d> lightDirections;   /* the samples of the light of one point (see getLightSamples) */
            std::vector<double> lightWeights;
            DemoRayBatch passRays;              /* backface culling: the view rays cast again beyond a back face */
            std::vector<size_t> passing, passingNext;
            std::vector<LazyPoint> lazyPoints;  /* lazy: the points of all the tiles of the thread in the band, not of this one only */
        };

        /* The tile of pixels [x0, x1) x [y0, y1): the view rays, cast, their shadow rays, cast, then the pixels. */
        /* The normal of the triangle aHit (-2: the ground), of unit length, by its winding; null when it is degenerate. */
        visilib::MathVector3d getSurfaceNormal(int aHit) const;
        /* Lazy: light the points, by groups (see LAZY); aProgress goes from aBegin to anEnd. */
        void shadeLazyPoints(std::vector<LazyPoint>& somePoints, std::atomic<float>& aProgress, float aBegin, float anEnd, const std::atomic<bool>& aStop);
        /* Monte Carlo: the rays of the ambient occlusion from x of normal n. */
        void addAmbientSamples(const visilib::MathVector3d& x, const visilib::MathVector3d& n, size_t aView, Tile& aTile) const;
        /* aClipToWorld: that of the camera (see DemoCamera::getClipToWorld), the same for all the tiles. */
        void traceTile(const visilib::DemoCamera& aCamera, const visilib::MathMatrix4d& aClipToWorld, int x0, int y0, int x1, int y1, Tile& aTile, size_t& aVisited, size_t& aRays);
        /* The view rays of the tile cast: the closest triangle of each in its hits (-1 for none) and its t in its ends
        (the end given, for none), checked in double; with backface culling, the first front face. */
        void castViewRays(Tile& aTile) const;
        /* Whether a ray of aDirection meets the back of triangle aHit. */
        bool isBackFace(int aHit, const visilib::MathVector3d& aDirection) const;
        /* The receiver polygon along a view ray (its t, negative when it misses it), tested before the triangles. */
        double hitReceiver(const visilib::MathVector3d& anOrigin, const visilib::MathVector3d& aDirection) const;
        /* What the view ray of direction aUnit meets at aPoint (aHit: the triangle, -2 the receiver): the sample, or,
        Monte Carlo, the shadow rays of the point, added to aTile (see LightEstimate). */
        void shadeSample(const visilib::MathVector3d& aPoint, int aHit, const visilib::MathVector3d& aUnit, size_t aView, Tile& aTile, size_t& aVisited) const;
        /* The scene mode part of shadeSample. */
        void shadeSceneSample(const visilib::MathVector3d& aPoint, int aHit, const visilib::MathVector3d& aUnit, size_t aView, Tile& aTile, size_t& aVisited) const;
        /* An area or a segment light: the directions from x of normal n to its samples (to the points themselves: a ray
        of end 1 reaches them), and their weights, drawn from aSeed. Those of Monte Carlo and of the soft shadow volume. */
        void getLightSamples(const visilib::MathVector3d& x, const visilib::MathVector3d& n, unsigned aSeed, std::vector<visilib::MathVector3d>& someDirections,
            std::vector<double>& someWeights) const;
        /* Monte Carlo: the shadow rays from x of normal n to the light, drawn from the seed of the view ray aView. */
        void addLightSamples(const visilib::MathVector3d& x, const visilib::MathVector3d& n, double anUnoccluded, size_t aView, Tile& aTile) const;
        /* The form factor of the part of the light in front of the side n of x (unoccluded), and that of the
        fragments of the light the split tree finds visible and undecided from x. */
        double getUnoccluded(const visilib::MathVector3d& x, const visilib::MathVector3d& n) const;
        void lightFromTree(const visilib::VisibilitySplitTree& aTree, const visilib::MathVector3d& x, const visilib::MathVector3d& n, Sample& aSample, size_t& aVisited) const;

        /* The distribution of the costs of the pixels, read by aCost, over those that show the receiver. */
        PixelCost getPixelCost(unsigned PixelWork::* aCost) const;

        std::vector<visilib::MathVector3d> mTriangles;
        DemoRayCaster mCaster;
        bool mEmbree = true;
        int mPacketWidth = 0;
        Method mMethod = SPLIT_TREE;
        std::shared_ptr<const visilib::VisibilitySplitTree> mTree;
        visilib::VisibilityLightGeometry mLight;  /* the light and the receiver, of the tree or as given */
        int mSamples = 64;
        bool mSceneMode = false;
        std::vector<visilib::MathVector3d> mGround;              /* scene mode: the ground polygon (empty without) */
        std::vector<std::vector<DemoBakeEntry>> mEntries;         /* scene mode, SPLIT_TREE: the bake, per patch and side, for each of its lights (copied: no lock) */
        /* The ambient occlusion at x of normal n through the trees of a side of a patch. */
        void openFromTrees(const std::vector<DemoBakeEntry>& someEntries, const visilib::MathVector3d& x, const visilib::MathVector3d& n, float aFlatShade, Sample& aSample, size_t& aVisited) const;
        std::vector<visilib::MathVector3d> mPatchNormals;         /* the normal of each patch: its FRONT side */
        std::vector<int> mTrianglePatches;                        /* the patch of each triangle */
        int mGroundPatch = -1;                                    /* scene mode: the ground patch, when it is a single one */
        /* A split ground: its tiles in the plane of the ground (u, v), binned on a grid, to find the tile of a point. */
        struct GroundTiles
        {
            visilib::MathVector3d u, v;                           /* the basis of the ground plane */
            std::vector<int> patches;                             /* the patch of each tile */
            std::vector<std::vector<std::pair<double, double>>> polygons;   /* each tile, counterclockwise in (u, v) */
            double u0 = 0.0, v0 = 0.0, cell = 1.0;
            int columns = 0, rows = 0;
            std::vector<std::vector<int>> bins;                   /* the tiles meeting each cell, as indices of polygons */
            double tolerance = 0.0;
        };
        GroundTiles mGroundTiles;
        /* The patch of the ground at aPoint, a point of the ground plane: the single ground patch, or the tile holding
        it (-1 in none). */
        int findGroundPatch(const visilib::MathVector3d& aPoint) const;
        bool mShadows = true;                                     /* see setShadows */
        size_t mBvhLeafSize = visilib::GeometryFaceBvh::cDefaultLeafSize; /* see setBvhLeafSize */
        bool mBackfaceCulling = false;                            /* see setBackfaceCulling */
        bool mLightGeometry = true;                               /* scene mode: the triangles are lit too (else only the ground; the triangles get the flat shading) */
        double mOffset = 0.0;                                     /* scene mode, Monte Carlo: the shadow rays leave the surface this far */
        int mSupersampling = 1;
        unsigned mSeed = 0;                                       /* see setSeed */
        bool mAmbient = false;                                    /* see setAmbientOcclusion */
        double mRadius = 0.0;
        bool mFalloff = false;
        /* Lazy: the occluder set of the triangles, made by the first render that needs it (the meshes outlive the set). */
        std::unique_ptr<visilib::HelperTriangleMeshContainer> mLazyMeshes;
        std::unique_ptr<visilib::GeometryOccluderSet> mLazyOccluders;
        std::vector<Pixel> mPixels;
        std::unique_ptr<PixelWork[]> mPixelWork; /* that of the pixels of samples > 0 */
        int mWidth = 0, mHeight = 0;
        Statistics mStatistics;
    };
}
