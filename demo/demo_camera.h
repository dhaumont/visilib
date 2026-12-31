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

#include <cmath>
#include <cstring>
#include <algorithm>
#include <limits>
#include <vector>

#include "visilib.h"   // first: the library headers below need its include order
#include "math_vector_3.h"
#include "math_matrix_4.h"
#include "math_plane_3.h"
#include "geometry_convex_hull.h"

namespace visilib
{
    /** @brief A camera of the demo (its modelview, projection and viewport, as OpenGL keeps them) and its view frustum;
    and, static, the math of the demo's cameras, free of OpenGL: the projections of the three modes and the conversions
    between the orbit and the walk views. Matrices are MathMatrix4d, column major, as OpenGL keeps them.

    - Orbit ortho: the orthographic window 2 x scaling wide at the view's width, as the demo always had.
    - Orbit perspective: the same modelview, the eye set back by D on the projection stack. D is chosen so that the
      plane z = 0 of eye space shows the same window as the orthographic projection: switching keeps the framing, and
      the pan and the zoom about the pivot keep their meaning.
    - Walk: the modelview is the eye itself (a position, a yaw about +z and a pitch), the projection a plain
      perspective.

    The field of view is vertical, that of the interactive view. */
    class DemoCamera
    {
    public:
        enum Mode
        {
            ORTHO,          /**< orbit, orthographic projection */
            PERSPECTIVE,    /**< orbit, perspective projection, the eye set back on the projection stack */
            WALK,           /**< free fly */
            MODE_COUNT
        };

        static constexpr double cPi = 3.14159265358979323846;
        static constexpr double cMaximumPitch = 89.0 * cPi / 180.0;   /**< the walk pitch is clamped to +-89 degrees */

        MathMatrix4d modelview;         /**< world to eye space */
        MathMatrix4d projection;        /**< eye to clip space */
        int viewport[4] = { 0, 0, 0, 0 };   /**< x, y, width, height, in pixels */

        /** @brief The view frustum: its six planes, normalized, a point p in it when each plane's dot is >= 0 (the
        convention of the shaft planes, see GeometryConvexHullBuilder). Gribb and Hartmann: the rows of projection x
        modelview, the clip space -w <= x, y, z <= w. */
        void getFrustum(GeometryConvexHull& aFrustum) const
        {
            aFrustum = GeometryConvexHull();
            const MathMatrix4d m = projection * modelview;
            double w[4];
            m.getRow(3, w);
            for (int axis = 0; axis < 3; axis++)
            {
                double a[4];
                m.getRow(axis, a);
                for (int sign = 0; sign < 2; sign++)
                {
                    const double s = sign == 0 ? 1.0 : -1.0;
                    MathVector3d normal(w[0] + s * a[0], w[1] + s * a[1], w[2] + s * a[2]);
                    double d = w[3] + s * a[3];
                    const double length = normal.getNorm();
                    if (length > 0.0)
                    {
                        normal = normal * (1.0 / length);
                        d /= length;
                    }
                    aFrustum.addFace(MathPlane3d(normal, d));
                }
            }
        }

        /** @brief From clip space back to the world, for unproject(): the inverse of projection x modelview. False, and the
        zero matrix, when there is none. */
        bool getClipToWorld(MathMatrix4d& anOut) const
        {
            anOut = MathMatrix4d();
            return (projection * modelview).invert(anOut);
        }

        /** @brief The point of the world seen at (aWindowX, aWindowY), in pixels of the viewport from its bottom left, at
        aDepth: 0 on the near plane, 1 on the far one. What gluUnProject gives, which inverts the camera at each call:
        here the caller keeps aClipToWorld (see getClipToWorld) from one point to the next. False when there is none. */
        bool unproject(const MathMatrix4d& aClipToWorld, double aWindowX, double aWindowY, double aDepth, MathVector3d& anOut) const
        {
            const double clip[4] = {
                (aWindowX - viewport[0]) / viewport[2] * 2.0 - 1.0,
                (aWindowY - viewport[1]) / viewport[3] * 2.0 - 1.0,
                aDepth * 2.0 - 1.0,
                1.0 };
            double world[4];
            aClipToWorld.transform(clip, world);
            if (world[3] == 0.0)
                return false;
            anOut = MathVector3d(world[0] / world[3], world[1] / world[3], world[2] / world[3]);
            return true;
        }

        /** @brief The depth along the view, the plane's dot with a point: minus its z in eye space (growing away from the
        camera, perspective or orthographic). */
        MathPlane3d getDepthPlane() const
        {
            double row[4];
            modelview.getRow(2, row);
            return MathPlane3d(-row[0], -row[1], -row[2], -row[3]);
        }

        /** @brief Whether a polygon may be seen in a frustum (see getFrustum): its bounding box tested as the face
        hierarchy tests its boxes against the shaft (GeometryConvexHull::isBoxPotentiallyInside, no radius). False only
        when the whole box lies behind one plane: conservative, a polygon near an edge of the frustum may count as in. */
        static bool isInFrustum(const GeometryConvexHull& aFrustum, const std::vector<MathVector3d>& aPolygon)
        {
            if (aPolygon.empty())
                return true;
            double lower[3], upper[3];
            for (int c = 0; c < 3; c++)
            {
                lower[c] = aPolygon[0][c];
                upper[c] = aPolygon[0][c];
            }
            for (const MathVector3d& v : aPolygon)
                for (int c = 0; c < 3; c++)
                {
                    lower[c] = std::min(lower[c], v[c]);
                    upper[c] = std::max(upper[c], v[c]);
                }
            // in floats, rounded outward
            const float inf = std::numeric_limits<float>::infinity();
            const MathVector3f lowerF(std::nextafter(float(lower[0]), -inf), std::nextafter(float(lower[1]), -inf), std::nextafter(float(lower[2]), -inf));
            const MathVector3f upperF(std::nextafter(float(upper[0]), inf), std::nextafter(float(upper[1]), inf), std::nextafter(float(upper[2]), inf));
            return aFrustum.isBoxPotentiallyInside(lowerF, upperF, 0.0f);
        }

        /** @brief The depth of the nearest vertex of a polygon along the view (see getDepthPlane), 0 when the polygon
        reaches the plane of the camera or behind it. */
        static double getViewDepth(const MathPlane3d& aDepth, const std::vector<MathVector3d>& aPolygon)
        {
            if (aPolygon.empty())
                return 0.0;
            double nearest = std::numeric_limits<double>::infinity();
            for (const MathVector3d& v : aPolygon)
                nearest = std::min(nearest, aDepth.dot(v));
            return std::max(0.0, nearest);
        }

        /** @brief The distance D the perspective orbit sets the eye back by: the plane at D shows the orthographic
        window, scaling wide on each side at the view's width, under the vertical field of view aFov (degrees). */
        static double getEyeDistance(double aScaling, double aFov, int aViewWidth, int aViewHeight)
        {
            const double tanHalf = std::tan(clampFov(aFov) * cPi / 360.0);
            return aScaling * double(std::max(1, aViewHeight)) / (double(std::max(1, aViewWidth)) * tanHalf);
        }

        /** @brief The near and far planes of the walk projection without a scene box (see getDepthRange). */
        static double getWalkNear(double aScaling) { return 0.005 * aScaling; }
        static double getWalkFar(double aScaling) { return 200.0 * aScaling; }

        static constexpr double cNearFraction = 1e-3;   /**< the near plane is never closer than this fraction of the far one */

        /** @brief The near and far planes of a perspective projection that hold the box aMin-aMax seen through
        aModelview, the eye set back by aDistance (D in the perspective orbit, 0 in walk). Its eight corners give the
        nearest and farthest depths, widened by 2%. The near plane is kept above cNearFraction of the far one, which
        holds the depth precision when the eye is inside the box (the part closer than that is clipped). False, the
        planes untouched, when the whole box is behind the eye or the box is empty. */
        static bool getDepthRange(const MathMatrix4d& aModelview, double aDistance, const double aMin[3], const double aMax[3], double& aNear, double& aFar)
        {
            if (!(aMin[0] <= aMax[0] && aMin[1] <= aMax[1] && aMin[2] <= aMax[2]))
                return false;
            double nearest = std::numeric_limits<double>::max(), farthest = -std::numeric_limits<double>::max();
            for (int corner = 0; corner < 8; corner++)
            {
                const double p[4] = { (corner & 1) ? aMax[0] : aMin[0], (corner & 2) ? aMax[1] : aMin[1], (corner & 4) ? aMax[2] : aMin[2], 1.0 };
                double e[4];
                aModelview.transform(p, e);
                const double depth = aDistance - e[2] / e[3];
                nearest = std::min(nearest, depth);
                farthest = std::max(farthest, depth);
            }
            if (!(farthest > 0.0) || !std::isfinite(farthest) || !std::isfinite(nearest))
                return false;
            const double margin = 0.02 * (farthest - std::max(0.0, nearest)) + 1e-9 * farthest;
            aFar = farthest + margin;
            aNear = std::max(nearest - margin, cNearFraction * aFar);
            return true;
        }

        /** @brief The projection of a rectangle aWidth x aHeight pixels seen with the pixels of the interactive view
        (aViewWidth x aViewHeight, which sets the scale): with the rectangle the view itself, the projection of the
        view; with the right view of the demo, one image pixel per view pixel, centered (see getImageCamera). In
        perspective and walk, aNear < aFar sets the clipping planes (see getDepthRange); else they hold 100 x scaling
        around the pivot (perspective) or the walk defaults. */
        static void getProjection(Mode aMode, double aFov, double aScaling, int aViewWidth, int aViewHeight, int aWidth, int aHeight, MathMatrix4d& anOut,
            double aNear = 0.0, double aFar = 0.0)
        {
            const double viewWidth = double(std::max(1, aViewWidth));
            const double viewHeight = double(std::max(1, aViewHeight));
            anOut = MathMatrix4d();
            if (aMode == ORTHO)
            {
                // glOrtho(-right, right, -top, top, -100 scaling, 100 scaling)
                const double right = aScaling * double(aWidth) / viewWidth, top = aScaling * double(aHeight) / viewWidth;
                const double zNear = -100.0 * aScaling, zFar = 100.0 * aScaling;
                anOut[0] = 1.0 / right;
                anOut[5] = 1.0 / top;
                anOut[10] = -2.0 / (zFar - zNear);
                anOut[14] = -(zFar + zNear) / (zFar - zNear);
                anOut[15] = 1.0;
                return;
            }
            // the half extents of the rectangle at depth 1: a view pixel spans 2 tan(fov / 2) / viewHeight there
            const double tanHalf = std::tan(clampFov(aFov) * cPi / 360.0);
            const double right1 = tanHalf * double(aWidth) / viewHeight, top1 = tanHalf * double(aHeight) / viewHeight;
            double zNear, zFar, distance = 0.0;
            if (aMode == PERSPECTIVE)
            {
                distance = getEyeDistance(aScaling, aFov, aViewWidth, aViewHeight);
                zNear = 0.01 * distance;
                zFar = distance + 100.0 * aScaling;
            }
            else
            {
                zNear = getWalkNear(aScaling);
                zFar = getWalkFar(aScaling);
            }
            if (aNear > 0.0 && aNear < aFar)
            {
                zNear = aNear;
                zFar = aFar;
            }
            // glFrustum(-right1 n, right1 n, -top1 n, top1 n, n, f)
            anOut[0] = 1.0 / right1;
            anOut[5] = 1.0 / top1;
            anOut[10] = -(zFar + zNear) / (zFar - zNear);
            anOut[11] = -1.0;
            anOut[14] = -2.0 * zFar * zNear / (zFar - zNear);
            if (distance != 0.0)
            {
                // followed by translate(0, 0, -D)
                MathMatrix4d back = MathMatrix4d::identity();
                back[14] = -distance;
                anOut = anOut * back;
            }
        }

        /** @brief The walk view direction (forward) and its right, in world space, z up: yaw 0 looks along +y, a
        positive yaw turns left, a positive pitch looks up. */
        static void getWalkForward(double aYaw, double aPitch, double anOut[3])
        {
            anOut[0] = -std::sin(aYaw) * std::cos(aPitch);
            anOut[1] = std::cos(aYaw) * std::cos(aPitch);
            anOut[2] = std::sin(aPitch);
        }
        static void getWalkRight(double aYaw, double anOut[3])
        {
            anOut[0] = std::cos(aYaw);
            anOut[1] = std::sin(aYaw);
            anOut[2] = 0.0;
        }

        /** @brief The walk modelview: rotateX(-90 - pitch) x rotateZ(-yaw) x translate(-eye). */
        static void getWalkModelview(const double anEye[3], double aYaw, double aPitch, MathMatrix4d& anOut)
        {
            // the rows of the rotation are the right, up and backward axes of the eye, in world space
            double f[3], r[3];
            getWalkForward(aYaw, aPitch, f);
            getWalkRight(aYaw, r);
            const MathVector3d u = MathVector3d::cross(MathVector3d(r), MathVector3d(f));
            anOut.setIdentity();
            for (int k = 0; k < 3; k++)
            {
                anOut[k * 4 + 0] = r[k];
                anOut[k * 4 + 1] = u[k];
                anOut[k * 4 + 2] = -f[k];
            }
            for (int row = 0; row < 3; row++)
                anOut[12 + row] = -MathVector3d(anOut[row], anOut[4 + row], anOut[8 + row]).dot(MathVector3d(anEye));
        }

        /** @brief The walk eye of a modelview: the world point at (0, 0, aDistance) of its eye space (the orbit eye
        of the perspective projection with aDistance = D; 0 for a walk modelview), and the yaw and pitch of its view
        direction (its roll and scale are dropped). False when the modelview is singular. */
        static bool toWalk(const MathMatrix4d& aModelview, double aDistance, double anEye[3], double& aYaw, double& aPitch)
        {
            MathMatrix4d inverse;
            if (!aModelview.invert(inverse))
                return false;
            const double eye[4] = { 0.0, 0.0, aDistance, 1.0 };
            const double back[4] = { 0.0, 0.0, -1.0, 0.0 };
            double p[4], d[4];
            inverse.transform(eye, p);
            inverse.transform(back, d);
            const double length = MathVector3d(d).getNorm();
            if (!(length > 0.0) || p[3] == 0.0)
                return false;
            for (int k = 0; k < 3; k++)
                anEye[k] = p[k] / p[3];
            const double z = std::max(-1.0, std::min(1.0, d[2] / length));
            aPitch = std::max(-cMaximumPitch, std::min(cMaximumPitch, std::asin(z)));
            // looking straight up or down, the yaw follows the eye's up axis instead
            if (std::fabs(d[0]) + std::fabs(d[1]) < 1e-12 * length)
            {
                const double up[4] = { 0.0, 1.0, 0.0, 0.0 };
                double v[4];
                inverse.transform(up, v);
                aYaw = z > 0.0 ? std::atan2(v[0], -v[1]) : std::atan2(-v[0], v[1]);
            }
            else
            {
                aYaw = std::atan2(-d[0], d[1]);
            }
            return true;
        }

        /** @brief The orbit modelview showing a walk view under the perspective orbit projection of eye distance
        aDistance: translate(0, 0, aDistance) x the walk modelview. */
        static void toOrbit(const double anEye[3], double aYaw, double aPitch, double aDistance, MathMatrix4d& anOut)
        {
            MathMatrix4d walk;
            getWalkModelview(anEye, aYaw, aPitch, walk);
            MathMatrix4d forward = MathMatrix4d::identity();
            forward[14] = aDistance;
            anOut = forward * walk;
        }

        /** @brief A view free of the window it is shown in: what a saved camera holds (see DemoSceneCameras). Its lengths are in
        units of the scale of the view (globalScaling), so that it follows the scene when that is rescaled. */
        struct Pose
        {
            double position[3] = { 0.0, 0.0, 0.0 };     /**< the eye; in ortho, the center of the window */
            double direction[3] = { 0.0, 1.0, 0.0 };    /**< the view direction, of length 1 */
            double up[3] = { 0.0, 0.0, 1.0 };           /**< the up axis of the view, of length 1: it keeps the roll of an orbit */
            double zoom = 1.0;                          /**< the uniform scale of the modelview, 1 in walk */
        };

        /** @brief The distance from the origin of eye space to the eye (see getPose): D in the perspective orbit, else 0. */
        static double getPoseDistance(Mode aMode, double aScaling, double aFov, int aViewWidth, int aViewHeight)
        {
            return aMode == PERSPECTIVE ? getEyeDistance(aScaling, aFov, aViewWidth, aViewHeight) : 0.0;
        }

        /** @brief The pose of a modelview, its eye at (0, 0, aDistance) in eye space (see getPoseDistance). The modelview is
        not saved itself: D follows the shape of the window, and the same matrix would show another eye in another window.
        False, the pose untouched, when the modelview is singular. */
        static bool getPose(const MathMatrix4d& aModelview, double aDistance, double aScaling, Pose& aPose)
        {
            MathMatrix4d inverse;
            if (!(aScaling > 0.0) || !aModelview.invert(inverse))
                return false;
            const double eye[4] = { 0.0, 0.0, aDistance, 1.0 };
            const double forward[4] = { 0.0, 0.0, -1.0, 0.0 };
            const double up[4] = { 0.0, 1.0, 0.0, 0.0 };
            double p[4], d[4], u[4];
            inverse.transform(eye, p);
            inverse.transform(forward, d);
            inverse.transform(up, u);
            const double lengthD = MathVector3d(d).getNorm(), lengthU = MathVector3d(u).getNorm();
            if (!(lengthD > 0.0) || !(lengthU > 0.0) || p[3] == 0.0)
                return false;
            for (int k = 0; k < 3; k++)
            {
                aPose.position[k] = p[k] / (p[3] * aScaling);
                aPose.direction[k] = d[k] / lengthD;
                aPose.up[k] = u[k] / lengthU;
            }
            aPose.zoom = 1.0 / lengthD;
            return true;
        }

        /** @brief The modelview of a pose: translate(0, 0, aDistance) x scale(zoom) x the look at of the pose. The direction and
        the up axis may have any length and any angle between them; along the direction, the up axis is replaced. */
        static void getPoseModelview(const Pose& aPose, double aDistance, double aScaling, MathMatrix4d& anOut)
        {
            MathVector3d f(aPose.direction);
            f = f * (1.0 / f.getNorm());
            MathVector3d r = MathVector3d::cross(f, MathVector3d(aPose.up));
            if (!(r.getNorm() > 1e-9 * MathVector3d(aPose.up).getNorm()))
                r = MathVector3d::cross(f, std::fabs(f.z) < 0.9 ? MathVector3d(0.0, 0.0, 1.0) : MathVector3d(0.0, 1.0, 0.0));
            r = r * (1.0 / r.getNorm());
            const MathVector3d u = MathVector3d::cross(r, f);
            const MathVector3d eye = MathVector3d(aPose.position) * aScaling;
            anOut.setIdentity();
            for (int k = 0; k < 3; k++)
            {
                anOut[k * 4 + 0] = aPose.zoom * r[k];
                anOut[k * 4 + 1] = aPose.zoom * u[k];
                anOut[k * 4 + 2] = -aPose.zoom * f[k];
            }
            anOut[12] = -aPose.zoom * r.dot(eye);
            anOut[13] = -aPose.zoom * u.dot(eye);
            anOut[14] = aPose.zoom * f.dot(eye) + aDistance;
        }

        static constexpr double cFitMargin = 1.05;   /**< the window of a fit, over the extent of the points */

        /** @brief The pose from which the view just holds the points, in the direction and with the roll of aPose (see getPose): the
        points centered, cFitMargin around them on the tightest side of the view. In ortho, the zoom makes the window; in perspective
        and walk, the eye moves to where the pyramid of the view touches the points (the perspective orbit has its plane z = 0,
        where the pan follows the mouse, in the middle of them). False, the pose untouched, without points. */
        static bool getFitPose(Mode aMode, double aFov, double aScaling, int aViewWidth, int aViewHeight, const std::vector<MathVector3d>& aPoints, Pose& aPose)
        {
            if (aPoints.empty() || !(aScaling > 0.0))
                return false;
            // the axes of the view, in world space
            MathMatrix4d axes;
            Pose turned = aPose;
            turned.zoom = 1.0;
            turned.position[0] = turned.position[1] = turned.position[2] = 0.0;
            getPoseModelview(turned, 0.0, 1.0, axes);
            const MathVector3d r(axes[0], axes[4], axes[8]), u(axes[1], axes[5], axes[9]), f(-axes[2], -axes[6], -axes[10]);

            // the slopes of the sides of the view, 0 in ortho
            const double aspect = double(std::max(1, aViewWidth)) / double(std::max(1, aViewHeight));
            const double slopeY = aMode == ORTHO ? 0.0 : std::tan(clampFov(aFov) * cPi / 360.0) / cFitMargin;
            const double slopeX = slopeY * aspect;

            // the points against the four sides, and their depths
            const double highest = std::numeric_limits<double>::max();
            double right = -highest, left = -highest, top = -highest, bottom = -highest, nearest = highest, farthest = -highest;
            for (const MathVector3d& p : aPoints)
            {
                const double x = r.dot(p), y = u.dot(p), z = f.dot(p);
                right = std::max(right, x - slopeX * z);
                left = std::max(left, -x - slopeX * z);
                top = std::max(top, y - slopeY * z);
                bottom = std::max(bottom, -y - slopeY * z);
                nearest = std::min(nearest, z);
                farthest = std::max(farthest, z);
            }
            const double x = 0.5 * (right - left), y = 0.5 * (top - bottom), middle = 0.5 * (nearest + farthest);
            const double smallest = 1e-6 * aScaling;    // a single point has no extent
            double z = middle, zoom = 1.0;
            if (aMode == ORTHO)
            {
                const double halfWidth = std::max(smallest, std::max(0.5 * (right + left), 0.5 * (top + bottom) * aspect));
                zoom = aScaling / (cFitMargin * halfWidth);
            }
            else
            {
                z = std::min(-0.5 * (right + left) / slopeX, -0.5 * (top + bottom) / slopeY);
                z = std::min(z, nearest - std::max(smallest, 1e-3 * (farthest - nearest)));
                if (aMode == PERSPECTIVE)
                    zoom = getEyeDistance(aScaling, aFov, aViewWidth, aViewHeight) / (middle - z);
            }
            const MathVector3d position = (r * x + u * y + f * z) * (1.0 / aScaling);
            for (int k = 0; k < 3; k++)
                aPose.position[k] = position[k];
            aPose.zoom = zoom;
            return true;
        }

        static double clampFov(double aFov)
        {
            return std::max(1.0, std::min(170.0, aFov));
        }
    };
}
