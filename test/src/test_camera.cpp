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
direction and the picture. */

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>

#include "../demo/demo_camera.h"

using namespace visilib;

namespace
{
    bool near(double a, double b, double aTolerance)
    {
        return std::fabs(a - b) <= aTolerance * std::max(1.0, std::max(std::fabs(a), std::fabs(b)));
    }

    /* The normalized device coordinates (x, y) of a point. */
    void project(const double aProjection[16], const double aModelview[16], const double aPoint[3], double& anX, double& anY)
    {
        const double p[4] = { aPoint[0], aPoint[1], aPoint[2], 1.0 };
        double e[4], c[4];
        DemoCamera::transform(aModelview, p, e);
        DemoCamera::transform(aProjection, e, c);
        anX = c[0] / c[3];
        anY = c[1] / c[3];
    }

    void lookAt(const double anEye[3], const double aCenter[3], double anOut[16])
    {
        // the gluLookAt matrix, up +z
        double f[3] = { aCenter[0] - anEye[0], aCenter[1] - anEye[1], aCenter[2] - anEye[2] };
        const double lf = std::sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]);
        for (double& v : f) v /= lf;
        double s[3] = { f[1], -f[0], 0.0 };   // f x (0, 0, 1)
        const double ls = std::sqrt(s[0] * s[0] + s[1] * s[1]);
        for (double& v : s) v /= ls;
        const double u[3] = { s[1] * f[2] - s[2] * f[1], s[2] * f[0] - s[0] * f[2], s[0] * f[1] - s[1] * f[0] };
        DemoCamera::identity(anOut);
        for (int k = 0; k < 3; k++)
        {
            anOut[k * 4 + 0] = s[k];
            anOut[k * 4 + 1] = u[k];
            anOut[k * 4 + 2] = -f[k];
        }
        for (int r = 0; r < 3; r++)
            anOut[12 + r] = -(anOut[r] * anEye[0] + anOut[4 + r] * anEye[1] + anOut[8 + r] * anEye[2]);
    }

    /* The perspective orbit against the orthographic one on the plane z = 0 of eye space: the view (800 x 600) and
    an image rectangle of another size seen with the view's pixels. */
    bool checkFraming(std::string& aReason)
    {
        const double scaling = 1.7, fov = 45.0;
        const int sizes[2][2] = { { 800, 600 }, { 513, 600 } };
        for (const auto& size : sizes)
        {
            double ortho[16], perspective[16], identity[16];
            DemoCamera::getProjection(DemoCamera::ORTHO, fov, scaling, 800, 600, size[0], size[1], ortho);
            DemoCamera::getProjection(DemoCamera::PERSPECTIVE, fov, scaling, 800, 600, size[0], size[1], perspective);
            DemoCamera::identity(identity);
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
        double ortho[16], identity[16];
        DemoCamera::getProjection(DemoCamera::PERSPECTIVE, fov, scaling, 800, 600, 800, 600, ortho);
        DemoCamera::identity(identity);
        const double edge[3] = { scaling, 0.0, 0.0 };
        double ex, ey;
        project(ortho, identity, edge, ex, ey);
        if (!near(ex, 1.0, 1e-12))
        {
            aReason = "the perspective view does not span 2 x scaling at the pivot: " + std::to_string(ex);
            return false;
        }
        // the walk projection has the vertical field of view: a point at 45/2 degrees up is on the top edge
        double walk[16];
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
                double m[16], f[3];
                DemoCamera::getWalkModelview(eye, yaw, pitch, m);
                DemoCamera::getWalkForward(yaw, pitch, f);
                const double p[4] = { eye[0], eye[1], eye[2], 1.0 };
                const double q[4] = { eye[0] + f[0], eye[1] + f[1], eye[2] + f[2], 1.0 };
                const double up[4] = { 0.0, 0.0, 1.0, 0.0 };
                double e[4], g[4], u[4];
                DemoCamera::transform(m, p, e);
                DemoCamera::transform(m, q, g);
                DemoCamera::transform(m, up, u);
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
        double perspective[16], walkProjection[16];
        DemoCamera::getProjection(DemoCamera::PERSPECTIVE, fov, scaling, width, height, width, height, perspective);
        DemoCamera::getProjection(DemoCamera::WALK, fov, scaling, width, height, width, height, walkProjection);
        const double distance = DemoCamera::getEyeDistance(scaling, fov, width, height);
        for (double zoom : { 1.0, 2.5, 0.3 })
        {
            double orbit[16], scale[16];
            lookAt(eye, center, orbit);
            DemoCamera::identity(scale);
            scale[0] = scale[5] = scale[10] = zoom;
            DemoCamera::multiply(orbit, scale, orbit);   // glScaled about the pivot, the world origin

            double walkEye[3], yaw, pitch;
            if (!DemoCamera::toWalk(orbit, distance, walkEye, yaw, pitch))
            {
                aReason = "toWalk failed";
                return false;
            }
            double walk[16];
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
            double back[16], eye2[3], yaw2, pitch2;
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
                double modelview[16], scale[16];
                lookAt(eye, center, modelview);
                DemoCamera::identity(scale);
                scale[0] = scale[5] = scale[10] = zoom;
                DemoCamera::multiply(modelview, scale, modelview);
                if (mode == DemoCamera::WALK)
                {
                    // the walk eye 4 units back along the view direction
                    double f[3];
                    DemoCamera::getWalkForward(0.6, -0.3, f);
                    const double walkEye[3] = { -4.0 * f[0], -4.0 * f[1], -4.0 * f[2] };
                    DemoCamera::getWalkModelview(walkEye, 0.6, -0.3, modelview);
                }
                const double distance = mode == DemoCamera::PERSPECTIVE ? DemoCamera::getEyeDistance(scaling, fov, width, height) : 0.0;
                double zNear = 0.0, zFar = 0.0, projection[16];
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
                    DemoCamera::transform(modelview, p, e);
                    DemoCamera::transform(projection, e, c);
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
        double walk[16], zNear = 0.0, zFar = 0.0;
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
}

bool DemoCameraTest(std::string& aReason)
{
    return checkFraming(aReason) && checkWalkModelview(aReason) && checkConversions(aReason) && checkDepthRange(aReason);
}
