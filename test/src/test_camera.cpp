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


/* DemoCamera, the math of the demo's cameras: the perspective orbit shows the plane z = 0 of eye space as the
orthographic projection does (switching keeps the framing), for the view and for the ray-traced image's rectangle; the
walk modelview puts the eye at the origin, looking down -z; the orbit and walk conversions keep the eye, the view
direction and the picture; a saved camera gives its view back, in a window of another shape too, and its file is read as
it was written; a fit holds its points; a point of the window gives back the point of the world drawn there. */

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>

#include "../demo/demo_camera.h"
#include "../demo/demo_scene_cameras.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
    bool near(double a, double b, double aTolerance)
    {
        return std::fabs(a - b) <= aTolerance * std::max(1.0, std::max(std::fabs(a), std::fabs(b)));
    }

    /* The normalized device coordinates (x, y) of a point. */
    void project(const MathMatrix4d& aProjection, const MathMatrix4d& aModelview, const double aPoint[3], double& anX, double& anY)
    {
        const double p[4] = { aPoint[0], aPoint[1], aPoint[2], 1.0 };
        double e[4], c[4];
        aModelview.transform(p, e);
        aProjection.transform(e, c);
        anX = c[0] / c[3];
        anY = c[1] / c[3];
    }

    void lookAt(const double anEye[3], const double aCenter[3], MathMatrix4d& anOut)
    {
        // the gluLookAt matrix, up +z
        MathVector3d f = MathVector3d(aCenter) - MathVector3d(anEye);
        f /= f.getNorm();
        MathVector3d s(f.y, -f.x, 0.0);   // f x (0, 0, 1)
        s /= s.getNorm();
        const MathVector3d u = MathVector3d::cross(s, f);
        anOut.setIdentity();
        for (int k = 0; k < 3; k++)
        {
            anOut[k * 4 + 0] = s[k];
            anOut[k * 4 + 1] = u[k];
            anOut[k * 4 + 2] = -f[k];
        }
        for (int r = 0; r < 3; r++)
            anOut[12 + r] = -MathVector3d(anOut[r], anOut[4 + r], anOut[8 + r]).dot(MathVector3d(anEye));
    }

    /* The perspective orbit against the orthographic one on the plane z = 0 of eye space: the view (800 x 600) and
    an image rectangle of another size seen with the view's pixels. */
    bool checkFraming(std::string& aReason)
    {
        const double scaling = 1.7, fov = 45.0;
        const int sizes[2][2] = { { 800, 600 }, { 513, 600 } };
        for (const auto& size : sizes)
        {
            MathMatrix4d ortho, perspective, identity;
            DemoCamera::getProjection(DemoCamera::ORTHO, fov, scaling, 800, 600, size[0], size[1], ortho);
            DemoCamera::getProjection(DemoCamera::PERSPECTIVE, fov, scaling, 800, 600, size[0], size[1], perspective);
            identity.setIdentity();
            for (double x = -2.0; x <= 2.0; x += 0.5)
                for (double y = -1.5; y <= 1.5; y += 0.5)
                {
                    const double p[3] = { x, y, 0.0 };
                    double ox, oy, px, py;
                    project(ortho, identity, p, ox, oy);
                    project(perspective, identity, p, px, py);
                    if (!near(ox, px, 1e-12) || !near(oy, py, 1e-12))
                    {
                        std::ostringstream s;
                        s << "framing " << size[0] << "x" << size[1] << ": (" << x << ", " << y << ") ortho (" << ox << ", " << oy
                          << ") perspective (" << px << ", " << py << ")";
                        aReason = s.str();
                        return false;
                    }
                }
        }
        // the view's own projection spans 2 x scaling across its width at z = 0
        MathMatrix4d ortho, identity;
        DemoCamera::getProjection(DemoCamera::PERSPECTIVE, fov, scaling, 800, 600, 800, 600, ortho);
        identity.setIdentity();
        const double edge[3] = { scaling, 0.0, 0.0 };
        double ex, ey;
        project(ortho, identity, edge, ex, ey);
        if (!near(ex, 1.0, 1e-12))
        {
            aReason = "the perspective view does not span 2 x scaling at the pivot: " + std::to_string(ex);
            return false;
        }
        // the walk projection has the vertical field of view: a point at 45/2 degrees up is on the top edge
        MathMatrix4d walk;
        DemoCamera::getProjection(DemoCamera::WALK, fov, scaling, 800, 600, 800, 600, walk);
        const double t = std::tan(fov * DemoCamera::cPi / 360.0);
        const double top[3] = { 0.0, 3.0 * t, -3.0 };
        double tx, ty;
        project(walk, identity, top, tx, ty);
        if (!near(ty, 1.0, 1e-12) || !near(tx, 0.0, 1e-12))
        {
            aReason = "the walk field of view is not vertical: " + std::to_string(ty);
            return false;
        }
        return true;
    }

    bool checkWalkModelview(std::string& aReason)
    {
        const double eye[3] = { 0.3, -2.0, 1.1 };
        for (double yaw = -3.0; yaw <= 3.0; yaw += 0.7)
            for (double pitch = -1.5; pitch <= 1.5; pitch += 0.5)
            {
                MathMatrix4d m;
                double f[3];
                DemoCamera::getWalkModelview(eye, yaw, pitch, m);
                DemoCamera::getWalkForward(yaw, pitch, f);
                const double p[4] = { eye[0], eye[1], eye[2], 1.0 };
                const double q[4] = { eye[0] + f[0], eye[1] + f[1], eye[2] + f[2], 1.0 };
                const double up[4] = { 0.0, 0.0, 1.0, 0.0 };
                double e[4], g[4], u[4];
                m.transform(p, e);
                m.transform(q, g);
                m.transform(up, u);
                if (std::fabs(e[0]) + std::fabs(e[1]) + std::fabs(e[2]) > 1e-12
                    || std::fabs(g[0]) + std::fabs(g[1]) + std::fabs(g[2] + 1.0) > 1e-12
                    || std::fabs(u[0]) > 1e-12 || u[1] < 0.0)
                {
                    std::ostringstream s;
                    s << "walk modelview at yaw " << yaw << ", pitch " << pitch << ": eye (" << e[0] << ", " << e[1] << ", " << e[2]
                      << "), forward (" << g[0] << ", " << g[1] << ", " << g[2] << "), up (" << u[0] << ", " << u[1] << ")";
                    aReason = s.str();
                    return false;
                }
                // and back: the eye, the yaw and the pitch read from the modelview
                double eye2[3], yaw2, pitch2;
                if (!DemoCamera::toWalk(m, 0.0, eye2, yaw2, pitch2) || !near(eye2[0], eye[0], 1e-12) || !near(eye2[1], eye[1], 1e-12)
                    || !near(eye2[2], eye[2], 1e-12) || !near(std::cos(yaw2), std::cos(yaw), 1e-12) || !near(std::sin(yaw2), std::sin(yaw), 1e-12)
                    || !near(pitch2, pitch, 1e-12))
                {
                    std::ostringstream s;
                    s << "walk modelview read back at yaw " << yaw << ", pitch " << pitch << ": yaw " << yaw2 << ", pitch " << pitch2;
                    aReason = s.str();
                    return false;
                }
            }
        return true;
    }

    /* An orbit view (the demo's default look at, zoomed by a scale about the pivot) turned into a walk view and back:
    the walk view under its projection shows each world point where the perspective orbit showed it, and the orbit
    view of the walk gives the same eye and direction. */
    bool checkConversions(std::string& aReason)
    {
        const double scaling = 1.0, fov = 50.0;
        const int width = 900, height = 700;
        const double eye[3] = { 1.0, -1.0, 0.5 }, center[3] = { 0.0, 0.0, 0.0 };
        MathMatrix4d perspective, walkProjection;
        DemoCamera::getProjection(DemoCamera::PERSPECTIVE, fov, scaling, width, height, width, height, perspective);
        DemoCamera::getProjection(DemoCamera::WALK, fov, scaling, width, height, width, height, walkProjection);
        const double distance = DemoCamera::getEyeDistance(scaling, fov, width, height);
        for (double zoom : { 1.0, 2.5, 0.3 })
        {
            MathMatrix4d orbit, scale;
            lookAt(eye, center, orbit);
            scale.setIdentity();
            scale[0] = scale[5] = scale[10] = zoom;
            orbit = orbit * scale;   // glScaled about the pivot, the world origin

            double walkEye[3], yaw, pitch;
            if (!DemoCamera::toWalk(orbit, distance, walkEye, yaw, pitch))
            {
                aReason = "toWalk failed";
                return false;
            }
            MathMatrix4d walk;
            DemoCamera::getWalkModelview(walkEye, yaw, pitch, walk);
            for (double x = -0.5; x <= 0.5; x += 0.25)
                for (double y = -0.5; y <= 0.5; y += 0.25)
                    for (double z = -0.3; z <= 0.3; z += 0.3)
                    {
                        const double p[3] = { x, y, z };
                        double ox, oy, wx, wy;
                        project(perspective, orbit, p, ox, oy);
                        project(walkProjection, walk, p, wx, wy);
                        if (!near(ox, wx, 1e-9) || !near(oy, wy, 1e-9))
                        {
                            std::ostringstream s;
                            s << "orbit to walk, zoom " << zoom << ": (" << x << ", " << y << ", " << z << ") orbit (" << ox << ", " << oy
                              << ") walk (" << wx << ", " << wy << ")";
                            aReason = s.str();
                            return false;
                        }
                    }
            // back to the orbit: the same eye and direction, the scale dropped
            MathMatrix4d back;
            double eye2[3], yaw2, pitch2;
            DemoCamera::toOrbit(walkEye, yaw, pitch, distance, back);
            if (!DemoCamera::toWalk(back, distance, eye2, yaw2, pitch2) || !near(eye2[0], walkEye[0], 1e-12) || !near(eye2[1], walkEye[1], 1e-12)
                || !near(eye2[2], walkEye[2], 1e-12) || !near(yaw2, yaw, 1e-12) || !near(pitch2, pitch, 1e-12))
            {
                aReason = "orbit -> walk -> orbit changed the eye or the direction, zoom " + std::to_string(zoom);
                return false;
            }
            for (double x = -0.5; x <= 0.5; x += 0.5)
                for (double y = -0.5; y <= 0.5; y += 0.5)
                {
                    const double p[3] = { x, y, 0.1 };
                    double ox, oy, bx, by;
                    project(perspective, orbit, p, ox, oy);
                    project(perspective, back, p, bx, by);
                    if (!near(ox, bx, 1e-9) || !near(oy, by, 1e-9))
                    {
                        aReason = "orbit -> walk -> orbit changed the picture, zoom " + std::to_string(zoom);
                        return false;
                    }
                }
        }
        return true;
    }

    /* The clipping planes from a scene box: every corner of the box between them (NDC depth in [-1, 1]) and the
    planes tight around it, in the perspective orbit (zoomed) and in walk; with the eye inside the box, the near plane
    at its floor fraction of the far one; with the box behind the eye, no planes. */
    bool checkDepthRange(std::string& aReason)
    {
        const double scaling = 1.0, fov = 45.0;
        const int width = 800, height = 600;
        const double minimum[3] = { -0.7, -0.4, -0.2 }, maximum[3] = { 0.5, 0.9, 1.3 };
        const double eye[3] = { 1.0, -1.0, 0.5 }, center[3] = { 0.0, 0.0, 0.0 };
        for (int mode : { int(DemoCamera::PERSPECTIVE), int(DemoCamera::WALK) })
            for (double zoom : { 1.0, 3.0, 0.2 })
            {
                MathMatrix4d modelview, scale;
                lookAt(eye, center, modelview);
                scale.setIdentity();
                scale[0] = scale[5] = scale[10] = zoom;
                modelview = modelview * scale;
                if (mode == DemoCamera::WALK)
                {
                    // the walk eye 4 units back along the view direction
                    double f[3];
                    DemoCamera::getWalkForward(0.6, -0.3, f);
                    const double walkEye[3] = { -4.0 * f[0], -4.0 * f[1], -4.0 * f[2] };
                    DemoCamera::getWalkModelview(walkEye, 0.6, -0.3, modelview);
                }
                const double distance = mode == DemoCamera::PERSPECTIVE ? DemoCamera::getEyeDistance(scaling, fov, width, height) : 0.0;
                double zNear = 0.0, zFar = 0.0;
                MathMatrix4d projection;
                if (!DemoCamera::getDepthRange(modelview, distance, minimum, maximum, zNear, zFar))
                {
                    aReason = "no depth range for a box in front of the eye";
                    return false;
                }
                DemoCamera::getProjection(DemoCamera::Mode(mode), fov, scaling, width, height, width, height, projection, zNear, zFar);
                double lowest = 2.0, highest = -2.0, nearest = 1e300, farthest = -1e300;
                for (int corner = 0; corner < 8; corner++)
                {
                    const double p[4] = { (corner & 1) ? maximum[0] : minimum[0], (corner & 2) ? maximum[1] : minimum[1], (corner & 4) ? maximum[2] : minimum[2], 1.0 };
                    double e[4], c[4];
                    modelview.transform(p, e);
                    projection.transform(e, c);
                    lowest = std::min(lowest, c[2] / c[3]);
                    highest = std::max(highest, c[2] / c[3]);
                    nearest = std::min(nearest, distance - e[2]);
                    farthest = std::max(farthest, distance - e[2]);
                }
                // every corner inside the planes, and the planes within 5% of the box's depth span from it
                const double slack = 0.05 * (farthest - nearest);
                if (lowest < -1.0 || highest > 1.0 || zFar > farthest + slack || zNear < nearest - slack)
                {
                    std::ostringstream s;
                    s << "depth range, mode " << mode << ", zoom " << zoom << ": near " << zNear << ", far " << zFar << ", box depths ["
                      << nearest << ", " << farthest << "], NDC [" << lowest << ", " << highest << "]";
                    aReason = s.str();
                    return false;
                }
            }
        // the eye inside the box: the near plane at its floor
        const double inside[3] = { 0.0, 0.2, 0.5 };
        MathMatrix4d walk;
        double zNear = 0.0, zFar = 0.0;
        DemoCamera::getWalkModelview(inside, 0.3, 0.1, walk);
        if (!DemoCamera::getDepthRange(walk, 0.0, minimum, maximum, zNear, zFar) || !near(zNear, DemoCamera::cNearFraction * zFar, 1e-12))
        {
            aReason = "depth range from inside the box: near " + std::to_string(zNear) + ", far " + std::to_string(zFar);
            return false;
        }
        // the box behind the eye
        const double ahead[3] = { 0.0, 5.0, 0.5 };
        DemoCamera::getWalkModelview(ahead, 0.0, 0.0, walk);
        if (DemoCamera::getDepthRange(walk, 0.0, minimum, maximum, zNear, zFar))
        {
            aReason = "a depth range for a box behind the eye";
            return false;
        }
        return true;
    }

    /* A modelview, its pose and back: the same modelview, in the three modes, with a roll, a pan, a zoom and a scale.
    Then the pose of a perspective orbit loaded in a view of another shape: the same eye and direction. */
    bool checkPose(std::string& aReason)
    {
        const double fov = 50.0;
        const double eye[3] = { 1.0, -1.3, 0.5 }, center[3] = { 0.1, 0.2, -0.1 };
        for (int mode = 0; mode < int(DemoCamera::MODE_COUNT); mode++)
            for (double scaling : { 1.0, 4.0, 0.25 })
                for (double zoom : { 1.0, 2.5, 0.3 })
                {
                    MathMatrix4d modelview;
                    if (mode == DemoCamera::WALK)
                    {
                        DemoCamera::getWalkModelview(eye, 0.7, -0.4, modelview);
                    }
                    else
                    {
                        MathMatrix4d look, roll = MathMatrix4d::identity();
                        lookAt(eye, center, look);
                        roll[0] = roll[5] = zoom * std::cos(0.6);
                        roll[1] = zoom * std::sin(0.6);
                        roll[4] = -roll[1];
                        roll[10] = zoom;
                        roll[12] = 0.3;
                        roll[13] = -0.2;
                        roll[14] = 0.7;
                        modelview = roll * look;
                    }
                    const double distance = DemoCamera::getPoseDistance(DemoCamera::Mode(mode), scaling, fov, 900, 700);
                    DemoCamera::Pose pose;
                    MathMatrix4d back;
                    if (!DemoCamera::getPose(modelview, distance, scaling, pose))
                    {
                        aReason = "no pose for a regular modelview";
                        return false;
                    }
                    DemoCamera::getPoseModelview(pose, distance, scaling, back);
                    for (int k = 0; k < 16; k++)
                    {
                        if (std::fabs(back[k] - modelview[k]) > 1e-12 * std::max(1.0, std::fabs(modelview[k])) * std::max(1.0, distance))
                        {
                            std::ostringstream s;
                            s << "pose, mode " << mode << ", scaling " << scaling << ", zoom " << zoom << ": element " << k << " " << back[k] << " for " << modelview[k];
                            aReason = s.str();
                            return false;
                        }
                    }
                    if (mode != DemoCamera::PERSPECTIVE)
                        continue;

                    const double other = DemoCamera::getPoseDistance(DemoCamera::PERSPECTIVE, scaling, fov, 400, 1000);
                    MathMatrix4d elsewhere;
                    DemoCamera::getPoseModelview(pose, other, scaling, elsewhere);
                    double eye1[3], eye2[3], yaw1, yaw2, pitch1, pitch2;
                    if (near(other, distance, 0.1) || !DemoCamera::toWalk(modelview, distance, eye1, yaw1, pitch1) || !DemoCamera::toWalk(elsewhere, other, eye2, yaw2, pitch2)
                        || !near(eye1[0], eye2[0], 1e-11) || !near(eye1[1], eye2[1], 1e-11) || !near(eye1[2], eye2[2], 1e-11)
                        || !near(yaw1, yaw2, 1e-11) || !near(pitch1, pitch2, 1e-11))
                    {
                        aReason = "a pose shows another eye or direction in a view of another shape";
                        return false;
                    }
                }
        // the up axis along the direction: replaced
        DemoCamera::Pose down;
        down.direction[1] = 0.0;
        down.direction[2] = -2.0;
        MathMatrix4d m, inverse;
        DemoCamera::getPoseModelview(down, 0.0, 1.0, m);
        if (!m.invert(inverse) || !near(m[10], 1.0, 1e-12))
        {
            aReason = "no view for a pose looking along its up axis";
            return false;
        }
        return true;
    }

    /* A fit: every point in the view, the one closest to its border at 1 / cFitMargin of it, the direction kept. */
    bool checkFit(std::string& aReason)
    {
        const double fov = 50.0, eye[3] = { 1.0, -1.3, 0.5 }, center[3] = { 0.1, 0.2, -0.1 };
        std::vector<MathVector3d> points;
        for (int i = 0; i < 40; i++)
            points.push_back(MathVector3d(5.0 + 2.0 * std::sin(3.0 * i), 0.7 * std::cos(5.0 * i), -3.0 + 0.4 * std::sin(7.0 * i)));
        for (int mode = 0; mode < int(DemoCamera::MODE_COUNT); mode++)
            for (double scaling : { 1.0, 0.25 })
                for (int width : { 300, 900, 2500 })
                {
                    const int height = 700;
                    MathMatrix4d modelview, projection;
                    lookAt(eye, center, modelview);
                    const double distance = DemoCamera::getPoseDistance(DemoCamera::Mode(mode), scaling, fov, width, height);
                    DemoCamera::Pose pose, fitted;
                    if (!DemoCamera::getPose(modelview, distance, scaling, pose) || DemoCamera::getFitPose(DemoCamera::Mode(mode), fov, scaling, width, height, {}, pose))
                    {
                        aReason = "a fit without points";
                        return false;
                    }
                    fitted = pose;
                    DemoCamera::getFitPose(DemoCamera::Mode(mode), fov, scaling, width, height, points, fitted);
                    DemoCamera::getPoseModelview(fitted, distance, scaling, modelview);
                    DemoCamera::getProjection(DemoCamera::Mode(mode), fov, scaling, width, height, width, height, projection);
                    double largest = 0.0, nearest = 1e300;
                    for (const MathVector3d& p : points)
                    {
                        double x, y, e[4];
                        const double q[4] = { p.x, p.y, p.z, 1.0 };
                        project(projection, modelview, q, x, y);
                        modelview.transform(q, e);
                        largest = std::max(largest, std::max(std::fabs(x), std::fabs(y)));
                        nearest = std::min(nearest, distance - e[2]);
                    }
                    if (!near(largest, 1.0 / DemoCamera::cFitMargin, 1e-9) || (mode != DemoCamera::ORTHO && nearest <= 0.0)
                        || (mode == DemoCamera::WALK && fitted.zoom != 1.0) || !std::equal(pose.direction, pose.direction + 3, fitted.direction))
                    {
                        std::ostringstream s;
                        s << "fit, mode " << mode << ", scaling " << scaling << ", width " << width << ": the points reach " << largest << ", nearest depth " << nearest;
                        aReason = s.str();
                        return false;
                    }
                    // a single point: a finite view, the point in front of it
                    fitted = pose;
                    if (!DemoCamera::getFitPose(DemoCamera::Mode(mode), fov, scaling, width, height, { points[0] }, fitted) || !std::isfinite(fitted.zoom) || !(fitted.zoom > 0.0))
                    {
                        aReason = "fit of a single point";
                        return false;
                    }
                }
        return true;
    }

    std::string readText(const std::string& aPath)
    {
        std::ifstream input(aPath.c_str());
        return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
    }

    bool isSame(const DemoSceneCamera& a, const DemoSceneCamera& b)
    {
        return a.name == b.name && a.mode == b.mode && a.fov == b.fov && a.pose.zoom == b.pose.zoom && std::equal(a.pose.position, a.pose.position + 3, b.pose.position)
            && std::equal(a.pose.direction, a.pose.direction + 3, b.pose.direction) && std::equal(a.pose.up, a.pose.up + 3, b.pose.up);
    }

#define CAMERA_CHECK(condition) do { if (!(condition)) { aReason = std::string("saved cameras: ") + #condition; return false; } } while (0)

    bool checkCameraFile(const std::string& aFolder, std::string& aReason)
    {
        const std::string path = aFolder + "/cameras/scene.json";
        std::string error;
        DemoSceneCameras cameras;
        CAMERA_CHECK(cameras.read(path, error) && error.empty() && cameras.getCameras().empty());
        CAMERA_CHECK(cameras.defaultName() == "camera 1");

        // three cameras, one per mode, of values that have no short decimal
        for (int i = 0; i < 3; i++)
        {
            DemoSceneCamera camera;
            camera.name = "camera " + std::to_string(i + 1);
            camera.mode = DemoCamera::Mode(i);
            camera.fov = 45.0 + i / 3.0;
            camera.pose.zoom = 1.0 / (i + 3.0);
            for (int k = 0; k < 3; k++)
            {
                camera.pose.position[k] = std::sin(1.0 + i + 3.0 * k);
                camera.pose.direction[k] = std::cos(2.0 + i + k);
                camera.pose.up[k] = std::cos(4.0 + i - k);
            }
            CAMERA_CHECK(cameras.addToFile(path, camera, error));
            CAMERA_CHECK(!cameras.addToFile(path, camera, error) && !error.empty() && cameras.getCameras().size() == size_t(i + 1));
        }
        CAMERA_CHECK(!cameras.add(DemoSceneCamera()));
        DemoSceneCameras read;
        CAMERA_CHECK(read.read(path, error) && read.getCameras().size() == 3);
        for (size_t i = 0; i < 3; i++)
            CAMERA_CHECK(isSame(read.getCameras()[i], cameras.getCameras()[i]));
        CAMERA_CHECK(!std::filesystem::exists(path + ".tmp"));

        // the first free number, and a camera another program added kept by the next edit
        CAMERA_CHECK(cameras.defaultName() == "camera 4" && cameras.removeFromFile(path, "camera 2", error) && cameras.defaultName() == "camera 2");
        CAMERA_CHECK(!cameras.removeFromFile(path, "camera 2", error));
        DemoSceneCamera extra;
        extra.name = "by hand";
        CAMERA_CHECK(read.addToFile(path, extra, error) && cameras.find("by hand") == nullptr);
        CAMERA_CHECK(cameras.removeFromFile(path, "camera 1", error) && cameras.find("by hand") != nullptr && cameras.getCameras().size() == 2);

        // the optional keys left out take their defaults
        std::ofstream(path.c_str()) << "{\"cameras\": [{\"name\": \"a\", \"position\": [1, 2, 3], \"direction\": [0, 0, -1]}]}";
        CAMERA_CHECK(cameras.read(path, error) && cameras.getCameras().size() == 1 && cameras.getCameras()[0].mode == DemoCamera::PERSPECTIVE);

        // files not understood, in whole or in part: what is valid is read, and nothing is written
        const std::string valid = "{\"name\": \"valid\", \"position\": [1, 2, 3], \"direction\": [0, 1, 0]}";
        const std::pair<std::string, size_t> files[] =
        {
            { "{\"cameras\": [", 0 },
            { "[]", 0 },
            { "{\"cameras\": [" + valid + ", {\"name\": \"b\", \"direction\": [0, 1, 0]}]}", 1 },
            { "{\"cameras\": [" + valid + ", {\"name\": \"b\", \"position\": [1, \"x\", 3], \"direction\": [0, 1, 0]}]}", 1 },
            { "{\"cameras\": [" + valid + ", {\"name\": \"b\", \"position\": [1, 2, 3], \"direction\": [0, 0, 0]}]}", 1 },
            { "{\"cameras\": [" + valid + ", {\"position\": [1, 2, 3], \"direction\": [0, 1, 0]}]}", 1 },
            { "{\"cameras\": [" + valid + ", " + valid + "]}", 1 },
            { "{\"cameras\": [{\"name\": \"valid\", \"position\": [1, 2, 3], \"direction\": [0, 1, 0], \"type\": \"fisheye\"}]}", 1 },
            { "{\"cameras\": [{\"name\": \"valid\", \"position\": [1, 2, 3], \"direction\": [0, 1, 0], \"fov\": \"wide\", \"zoom\": 0}]}", 1 },
        };
        for (const auto& file : files)
        {
            std::ofstream(path.c_str()) << file.first;
            CAMERA_CHECK(!cameras.read(path, error) && !error.empty() && cameras.getCameras().size() == file.second);
            CAMERA_CHECK(!cameras.addToFile(path, extra, error) && !cameras.removeFromFile(path, "valid", error));
            CAMERA_CHECK(readText(path) == file.first);
        }
        return true;
    }

    /* DemoCamera::unproject against the projection, in the three modes and a viewport that does not start at 0. */
    bool checkUnproject(std::string& aReason)
    {
        const double eye[3] = { 2.0, -3.0, 1.5 }, center[3] = { 0.1, 0.2, 0.3 };
        for (int mode = 0; mode < DemoCamera::MODE_COUNT; mode++)
        {
            DemoCamera camera;
            lookAt(eye, center, camera.modelview);
            const int viewport[4] = { 30, 20, 800, 600 };
            std::copy(viewport, viewport + 4, camera.viewport);
            DemoCamera::getProjection(DemoCamera::Mode(mode), 45.0, 1.7, 800, 600, 800, 600, camera.projection);
            MathMatrix4d clipToWorld;
            if (!camera.getClipToWorld(clipToWorld))
            {
                aReason = "unproject: no inverse in mode " + std::to_string(mode);
                return false;
            }
            for (double x = 30.0; x <= 830.0; x += 160.0)
                for (double y = 20.0; y <= 620.0; y += 120.0)
                    for (double depth = 0.0; depth <= 1.0; depth += 0.5)
                    {
                        MathVector3d p;
                        double nx = 0.0, ny = 0.0;
                        const bool found = camera.unproject(clipToWorld, x, y, depth, p);
                        const double point[3] = { p.x, p.y, p.z };
                        project(camera.projection, camera.modelview, point, nx, ny);
                        if (!found || !near(30.0 + (nx + 1.0) * 400.0, x, 1e-8) || !near(20.0 + (ny + 1.0) * 300.0, y, 1e-8))
                        {
                            std::ostringstream s;
                            s << "unproject, mode " << mode << ": (" << x << ", " << y << ") at the depth " << depth << " is drawn at ("
                              << 30.0 + (nx + 1.0) * 400.0 << ", " << 20.0 + (ny + 1.0) * 300.0 << ")";
                            aReason = s.str();
                            return false;
                        }
                    }
        }
        // a camera without an inverse sees no point
        DemoCamera flat;
        flat.viewport[2] = flat.viewport[3] = 100;
        MathMatrix4d clipToWorld;
        MathVector3d p;
        if (flat.getClipToWorld(clipToWorld) || flat.unproject(clipToWorld, 50.0, 50.0, 0.0, p))
        {
            aReason = "unproject: a singular camera gives a point";
            return false;
        }
        return true;
    }

    bool checkCameraFiles(std::string& aReason)
    {
        const std::filesystem::path folder = std::filesystem::temp_directory_path() / "visilib_camera_test";
        std::error_code code;
        std::filesystem::remove_all(folder, code);
        const bool ok = checkCameraFile(folder.string(), aReason);
        std::filesystem::remove_all(folder, code);
        return ok;
    }
}

bool DemoCameraTest(std::string& aReason)
{
    return checkFraming(aReason) && checkWalkModelview(aReason) && checkConversions(aReason) && checkDepthRange(aReason) && checkPose(aReason) && checkFit(aReason)
        && checkUnproject(aReason) && checkCameraFiles(aReason);
}
