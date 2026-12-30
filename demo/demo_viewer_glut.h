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

#include <math.h>
#include <string.h>
#include <ctype.h>

#include "demo_camera.h"

static double _left = 0.0;
static double _right = 0.0;
static double _bottom = 0.0;
static double _top = 0.0;
static double _zNear = -10.0;
static double _zFar = 10.0;
static double _scaling = 1.0;
static int  _mouseX = 0;
static int  _mouseY = 0;
static bool _mouseLeft = false;
static bool _mouseMiddle = false;
static bool _mouseRight = false;
static double _dragPosX = 0.0;
static double _dragPosY = 0.0;
static double _dragPosZ = 0.0;
/* The rectangle of the interactive view in the window (OpenGL viewport: x, y from the bottom, width, height): the
whole window, or its left part when the demo splits it (see zprSetViewport). The mouse callbacks read it, not the
GL viewport, which is ImGui's (the whole window) between two frames. */
static int _viewport[4] = { 0, 0, 1, 1 };
static bool _viewMoved = false;      /* the view moved since a button was pressed */
static bool _viewReleased = false;   /* a button was released after the view moved (see zprTakeViewReleased) */

/* The camera mode (visilib::DemoCamera::Mode) and its vertical field of view in degrees (perspective and walk). */
static int _cameraMode = visilib::DemoCamera::ORTHO;
static double _cameraFov = 45.0;
/* The walk camera: the eye in world space, the yaw about +z and the pitch (radians, see DemoCamera), the speed in
_scaling per second, the keys held (cWalk* bits) and Shift. The modelview is rebuilt from them (zprApplyWalk). */
static double _walkEye[3] = { 0.0, 0.0, 0.0 };
static double _walkYaw = 0.0;
static double _walkPitch = 0.0;
static double _walkSpeed = 0.5;
static unsigned _walkKeys = 0;
static bool _walkFast = false;
static bool _walkMoving = false;     /* the eye moved since the keys were last all up */
/* The box of what the view draws, in world space (zprSetSceneBounds): the perspective clipping planes follow it. */
static bool _hasSceneBounds = false;
static double _sceneMin[3] = { 0.0, 0.0, 0.0 };
static double _sceneMax[3] = { 0.0, 0.0, 0.0 };
static const unsigned cWalkForward = 1, cWalkBack = 2, cWalkLeft = 4, cWalkRight = 8, cWalkUp = 16, cWalkDown = 32;

static double vlen(double x, double y, double z);
#ifdef USE_GLUT
GLfloat zprReferencePoint[4] = { 0, 0, 0, 0 };
#endif
static visilib::MathMatrix4d _matrix;          /* the modelview of the view */
static visilib::MathMatrix4d _matrixInverse;   /* its inverse (kept when the modelview is singular) */

static void setViewPortScaling(double s);
static void   pos(double *px, double *py, double *pz, int x, int y, const int *viewport);
#ifdef USE_GLUT
static void zprApplyWalk();
#endif

#ifdef USE_GLUT
static void
getMatrix()
{
    glGetDoublev(GL_MODELVIEW_MATRIX, _matrix.data());
    _matrix.invert(_matrixInverse);   // a singular modelview keeps the inverse of before
}

static double
vlen(double x, double y, double z)
{
    return sqrt(x*x + y*y + z*z);
}

static void
pos(double *px, double *py, double *pz, int x, int y, const int *viewport)
{
    /*
      Use the ortho projection and viewport information
      to map from mouse co-ordinates back into world
      co-ordinates
      */

    *px = (double)(x - viewport[0]) / (double)(viewport[2]);
    *py = (double)(y - viewport[1]) / (double)(viewport[3]);

    *px = _left + (*px)*(_right - _left);
    *py = _top + (*py)*(_bottom - _top);
    *pz = _zNear;
}

/* The camera's part of a mouse button event (the demo hands it on, see zprMouse). */
static void
zprMouseView(int button, int state, int x, int y)
{
    {
    _mouseX = x;
    _mouseY = y;

    if (state == GLUT_UP)
    {
        switch (button)
        {
        case GLUT_LEFT_BUTTON:   _mouseLeft = false; break;
        case GLUT_MIDDLE_BUTTON: _mouseMiddle = false; break;
        case GLUT_RIGHT_BUTTON:  _mouseRight = false; break;
        }
        // the view is settled once every button is up
        if (_viewMoved && !_mouseLeft && !_mouseMiddle && !_mouseRight)
        {
            _viewReleased = true;
            _viewMoved = false;
        }
    }
    else
        switch (button)
    {
        case GLUT_LEFT_BUTTON:   _mouseLeft = true; break;
        case GLUT_MIDDLE_BUTTON: _mouseMiddle = true; break;
        case GLUT_RIGHT_BUTTON:  _mouseRight = true; break;
    }

    pos(&_dragPosX, &_dragPosY, &_dragPosZ, x, y, _viewport);
    glutPostRedisplay();
}
}

static void
zprMouse(int button, int state, int x, int y)
{
    ImGui_ImplGLUT_MouseFunc(button, state, x, y);
    ImGuiIO& io = ImGui::GetIO();
    // a release always reaches the view: a drag ended over a window would otherwise leave its button held
    if (!io.WantCaptureMouse || state == GLUT_UP)
        zprMouseView(button, state, x, y);
}

/* The camera's part of a mouse motion (the demo hands it on, see zprMotion). */
static void
zprMotionView(int x, int y)
{
    {
    bool changed = false;

    int dx = x - _mouseX;
    int dy = y - _mouseY;

    const int* viewport = _viewport;

    if (dx == 0 && dy == 0)
        return;

    if (_cameraMode == visilib::DemoCamera::WALK)
    {
        // look around with the left button, the speed with the middle one; the right one is free
        if (_mouseLeft)
        {
            const double k = 0.004;
            _walkYaw -= dx * k;
            _walkPitch = std::max(-visilib::DemoCamera::cMaximumPitch, std::min(visilib::DemoCamera::cMaximumPitch, _walkPitch - dy * k));
            zprApplyWalk();
            changed = true;
        }
        else if (_mouseMiddle)
        {
            _walkSpeed = std::max(1e-3, std::min(100.0, _walkSpeed * exp(-(double)dy * 0.01)));
        }
        _mouseX = x;
        _mouseY = y;
        if (changed)
        {
            _viewMoved = true;
            glutPostRedisplay();
        }
        return;
    }

    if (_mouseMiddle || (_mouseLeft && _mouseRight))
    {
        double s = exp((double)dy*0.01);

        glTranslatef(zprReferencePoint[0], zprReferencePoint[1], zprReferencePoint[2]);
        glScaled(s, s, s);
        glTranslated(-zprReferencePoint[0], -zprReferencePoint[1], -zprReferencePoint[2]);

        changed = true;
    }
    else
        if (_mouseLeft)
        {
            double ax, ay, az;
            double bx, by, bz;
            double angle;

            ax = dy;
            ay = dx;
            az = 0.0;
            angle = vlen(ax, ay, az) / (double)(viewport[2] + 1)*180.0;

            /* Use inverse matrix to determine local axis of rotation */

            bx = _matrixInverse[0] * ax + _matrixInverse[4] * ay + _matrixInverse[8] * az;
            by = _matrixInverse[1] * ax + _matrixInverse[5] * ay + _matrixInverse[9] * az;
            bz = _matrixInverse[2] * ax + _matrixInverse[6] * ay + _matrixInverse[10] * az;

            glTranslatef(zprReferencePoint[0], zprReferencePoint[1], zprReferencePoint[2]);
            glRotated(angle, bx, by, bz);
            glTranslatef(-zprReferencePoint[0], -zprReferencePoint[1], -zprReferencePoint[2]);

            changed = true;
        }
        else
            if (_mouseRight)
            {
                double px, py, pz;

                pos(&px, &py, &pz, x, y, viewport);

                glLoadIdentity();
                glTranslated(px - _dragPosX, py - _dragPosY, pz - _dragPosZ);
                glMultMatrixd(_matrix.data());

                _dragPosX = px;
                _dragPosY = py;
                _dragPosZ = pz;

                changed = true;
            }

    _mouseX = x;
    _mouseY = y;

    if (changed)
    {
        _viewMoved = true;
        getMatrix();
        glutPostRedisplay();
    }
}
}

static void
zprMotion(int x, int y)
{
    ImGui_ImplGLUT_MotionFunc(x, y);
    ImGuiIO& io = ImGui::GetIO();
    if (!io.WantCaptureMouse)
        zprMotionView(x, y);
}

/* Whether the view is being moved: a mouse button held over it, or a walk key held. */
static bool
zprIsDragging()
{
    return _mouseLeft || _mouseMiddle || _mouseRight || (_cameraMode == visilib::DemoCamera::WALK && _walkKeys != 0);
}

/* True once after the buttons are released on a view that moved. */
static bool
zprTakeViewReleased()
{
    const bool released = _viewReleased;
    _viewReleased = false;
    return released;
}

/* The half width of the view in world units (its scale: see setViewPortScaling). */
static double
zprGetScaling()
{
    return _scaling;
}

/* The box of what the view draws, in world space; the perspective clipping planes hold it (see zprGetProjection). */
static void
zprSetSceneBounds(const double minimum[3], const double maximum[3])
{
    _hasSceneBounds = minimum[0] <= maximum[0] && minimum[1] <= maximum[1] && minimum[2] <= maximum[2];
    memcpy(_sceneMin, minimum, sizeof(_sceneMin));
    memcpy(_sceneMax, maximum, sizeof(_sceneMax));
}

/* The projection of a rectangle width x height pixels seen with the pixels of the interactive view, in the current
camera mode (see DemoCamera::getProjection): that of the view itself, or of the ray-traced image. In perspective and
walk, the near and far planes hold the scene box seen through modelview (DemoCamera::getDepthRange). */
static void
zprGetProjection(int width, int height, int viewWidth, int viewHeight, const visilib::MathMatrix4d& modelview, visilib::MathMatrix4d& out)
{
    const visilib::DemoCamera::Mode mode = visilib::DemoCamera::Mode(_cameraMode);
    double zNear = 0.0, zFar = 0.0;
    if (mode != visilib::DemoCamera::ORTHO && _hasSceneBounds)
    {
        const double distance = mode == visilib::DemoCamera::PERSPECTIVE ? visilib::DemoCamera::getEyeDistance(_scaling, _cameraFov, viewWidth, viewHeight) : 0.0;
        if (!visilib::DemoCamera::getDepthRange(modelview, distance, _sceneMin, _sceneMax, zNear, zFar))
            zNear = zFar = 0.0;
    }
    visilib::DemoCamera::getProjection(mode, _cameraFov, _scaling, viewWidth, viewHeight, width, height, out, zNear, zFar);
}

/* The interactive view in the rectangle (x, y, w, h) of the window: its viewport, and the projection of the camera
mode. The orthographic window is _scaling wide on each side of the center, the height following the aspect of the
rectangle; the perspective orbit shows the same window at the pivot's depth (see DemoCamera), so that the pan, which
maps the mouse onto it (pos), keeps its meaning. */
static void
zprSetViewport(int x, int y, int w, int h)
{
    if (w <= 0) w = 1;
    if (h <= 0) h = 1;
    _viewport[0] = x; _viewport[1] = y; _viewport[2] = w; _viewport[3] = h;
    glViewport(x, y, w, h);
    const double aspect = (double)h / (double)w;
    _top = _scaling * aspect;
    _bottom = -_scaling * aspect;
    _left = -_scaling;
    _right = _scaling;
    visilib::MathMatrix4d projection;
    zprGetProjection(w, h, w, h, _matrix, projection);
    glMatrixMode(GL_PROJECTION);
    glLoadMatrixd(projection.data());
    glMatrixMode(GL_MODELVIEW);
}

/* The walk modelview loaded from the eye, the yaw and the pitch. */
static void
zprApplyWalk()
{
    visilib::MathMatrix4d m;
    visilib::DemoCamera::getWalkModelview(_walkEye, _walkYaw, _walkPitch, m);
    glMatrixMode(GL_MODELVIEW);
    glLoadMatrixd(m.data());
    getMatrix();
}

static int
zprGetCameraMode()
{
    return _cameraMode;
}

static double
zprGetFov()
{
    return _cameraFov;
}

static void
zprSetFov(double fov)
{
    _cameraFov = visilib::DemoCamera::clampFov(fov);
    zprSetViewport(_viewport[0], _viewport[1], _viewport[2], _viewport[3]);
}

static double
zprGetWalkSpeed()
{
    return _walkSpeed;
}

static void
zprSetWalkSpeed(double speed)
{
    _walkSpeed = std::max(1e-3, std::min(100.0, speed));
}

static void
zprWalkClearKeys()
{
    _walkKeys = 0;
    _walkFast = false;
}

/* A modelview loaded as the view of the current mode: in walk mode the eye, the yaw and the pitch are read from it
(its roll and scale dropped). */
static void
zprLoadView(const visilib::MathMatrix4d& m)
{
    glMatrixMode(GL_MODELVIEW);
    glLoadMatrixd(m.data());
    getMatrix();
    if (_cameraMode == visilib::DemoCamera::WALK && visilib::DemoCamera::toWalk(_matrix, 0.0, _walkEye, _walkYaw, _walkPitch))
        zprApplyWalk();
}

/* The camera mode set, without changing the view (a case file read: its matrix follows, see zprLoadView). */
static void
zprSetCamera(int mode, double fov)
{
    _cameraMode = std::max(0, std::min(int(visilib::DemoCamera::MODE_COUNT) - 1, mode));
    _cameraFov = visilib::DemoCamera::clampFov(fov);
    zprWalkClearKeys();
    glutIgnoreKeyRepeat(_cameraMode == visilib::DemoCamera::WALK ? 1 : 0);
    zprSetViewport(_viewport[0], _viewport[1], _viewport[2], _viewport[3]);
}

/* The pose of the current view (see DemoCamera::getPose). False when its modelview is singular. */
static bool
zprGetPose(visilib::DemoCamera::Pose& pose)
{
    const double distance = visilib::DemoCamera::getPoseDistance(visilib::DemoCamera::Mode(_cameraMode), _scaling, _cameraFov, _viewport[2], _viewport[3]);
    return visilib::DemoCamera::getPose(_matrix, distance, _scaling, pose);
}

/* The view of a pose, in the camera mode and field of view given: the modelview is rebuilt for the current window. */
static void
zprLoadPose(int mode, double fov, const visilib::DemoCamera::Pose& pose)
{
    zprSetCamera(mode, fov);
    const double distance = visilib::DemoCamera::getPoseDistance(visilib::DemoCamera::Mode(_cameraMode), _scaling, _cameraFov, _viewport[2], _viewport[3]);
    visilib::MathMatrix4d m;
    visilib::DemoCamera::getPoseModelview(pose, distance, _scaling, m);
    zprLoadView(m);
}

/* The view moved so that it just holds the points, looking the same way (see DemoCamera::getFitPose). False without points. */
static bool
zprFit(const std::vector<visilib::MathVector3d>& points)
{
    visilib::DemoCamera::Pose pose;
    if (!zprGetPose(pose) || !visilib::DemoCamera::getFitPose(visilib::DemoCamera::Mode(_cameraMode), _cameraFov, _scaling, _viewport[2], _viewport[3], points, pose))
        return false;
    zprLoadPose(_cameraMode, _cameraFov, pose);
    return true;
}

/* The camera mode changed, keeping what the view shows. Orbit to walk: the eye is the orbit eye (the perspective one,
set back by D; from ortho, D of the current field of view), looking the same way. Walk to orbit: the modelview that
shows the same view under the perspective orbit, its pivot the world origin. Ortho and perspective share the
modelview. */
static void
zprChangeCamera(int mode)
{
    mode = std::max(0, std::min(int(visilib::DemoCamera::MODE_COUNT) - 1, mode));
    const int previous = _cameraMode;
    if (mode == previous)
        return;
    const double distance = visilib::DemoCamera::getEyeDistance(_scaling, _cameraFov, _viewport[2], _viewport[3]);
    if (mode == visilib::DemoCamera::WALK)
    {
        double eye[3], yaw, pitch;
        if (visilib::DemoCamera::toWalk(_matrix, distance, eye, yaw, pitch))
        {
            memcpy(_walkEye, eye, sizeof(eye));
            _walkYaw = yaw;
            _walkPitch = pitch;
        }
        zprSetCamera(mode, _cameraFov);
        zprApplyWalk();
    }
    else if (previous == visilib::DemoCamera::WALK)
    {
        visilib::MathMatrix4d m;
        visilib::DemoCamera::toOrbit(_walkEye, _walkYaw, _walkPitch, distance, m);
        zprSetCamera(mode, _cameraFov);
        zprLoadView(m);
    }
    else
    {
        zprSetCamera(mode, _cameraFov);
    }
    _viewReleased = true;   // the image is traced again
    glutPostRedisplay();
}

/* A key of the walk camera pressed or released: W/S forward and back, A/D strafe, R/F up and down (Shift: x4).
True when it is one, in walk mode: the demo's own binding of the key is then skipped. A release is always taken. */
static bool
zprWalkKey(unsigned char key, bool down)
{
    unsigned bit = 0;
    switch (tolower(key))
    {
    case 'w': bit = cWalkForward; break;
    case 's': bit = cWalkBack; break;
    case 'a': bit = cWalkLeft; break;
    case 'd': bit = cWalkRight; break;
    case 'r': bit = cWalkUp; break;
    case 'f': bit = cWalkDown; break;
    default: return false;
    }
    if (_cameraMode != visilib::DemoCamera::WALK)
        return false;
    _walkFast = (glutGetModifiers() & GLUT_ACTIVE_SHIFT) != 0;
    if (down)
        _walkKeys |= bit;
    else
        _walkKeys &= ~bit;
    return true;
}

/* The arrows of the walk camera (as W/A/S/D), and Shift. */
static bool
zprWalkSpecial(int key, bool down)
{
    if (_cameraMode != visilib::DemoCamera::WALK)
        return false;
    unsigned bit = 0;
    switch (key)
    {
    case GLUT_KEY_UP: bit = cWalkForward; break;
    case GLUT_KEY_DOWN: bit = cWalkBack; break;
    case GLUT_KEY_LEFT: bit = cWalkLeft; break;
    case GLUT_KEY_RIGHT: bit = cWalkRight; break;
#ifdef GLUT_KEY_SHIFT_L
    case GLUT_KEY_SHIFT_L:
    case GLUT_KEY_SHIFT_R:
        _walkFast = down;
        return true;
#endif
    default: return false;
    }
    _walkFast = (glutGetModifiers() & GLUT_ACTIVE_SHIFT) != 0;
    if (down)
        _walkKeys |= bit;
    else
        _walkKeys &= ~bit;
    return true;
}

/* The wheel: in walk mode, the speed (x1.25 a notch). True when it was used. */
static bool
zprWheel(int direction)
{
    if (_cameraMode != visilib::DemoCamera::WALK || direction == 0)
        return false;
    zprSetWalkSpeed(_walkSpeed * pow(1.25, direction > 0 ? 1.0 : -1.0));
    return true;
}

/* The walk eye moved by the keys held, for dt seconds (capped at 0.1 s). Once they are all up after a move, the view
counts as released (see zprTakeViewReleased). True when it moved. */
static bool
zprWalkStep(double dt)
{
    if (_cameraMode != visilib::DemoCamera::WALK || _walkKeys == 0)
    {
        if (_walkMoving)
        {
            _walkMoving = false;
            _viewReleased = true;
        }
        return false;
    }
    dt = std::max(0.0, std::min(0.1, dt));
    const double step = _walkSpeed * _scaling * dt * (_walkFast ? 4.0 : 1.0);
    double forward[3], right[3];
    visilib::DemoCamera::getWalkForward(_walkYaw, _walkPitch, forward);
    visilib::DemoCamera::getWalkRight(_walkYaw, right);
    const double f = ((_walkKeys & cWalkForward) ? 1.0 : 0.0) - ((_walkKeys & cWalkBack) ? 1.0 : 0.0);
    const double r = ((_walkKeys & cWalkRight) ? 1.0 : 0.0) - ((_walkKeys & cWalkLeft) ? 1.0 : 0.0);
    const double u = ((_walkKeys & cWalkUp) ? 1.0 : 0.0) - ((_walkKeys & cWalkDown) ? 1.0 : 0.0);
    if (f == 0.0 && r == 0.0 && u == 0.0)
        return false;
    for (int k = 0; k < 3; k++)
        _walkEye[k] += step * (f * forward[k] + r * right[k]);
    _walkEye[2] += step * u;
    zprApplyWalk();
    _walkMoving = true;
    glutPostRedisplay();
    return true;
}

static void
zprReshape(int w, int h)
{
    if (h == 0) h = 1; // Prevent divide by zero

    // the whole window until the demo lays its views out at the next frame
    zprSetViewport(0, 0, w, h);

#if 1
    ImGui_ImplGLUT_ReshapeFunc(w,h);
#endif
}
#endif

static void setViewPortScaling(double s)
{
    _scaling = s;
 #ifdef USE_GLUT
    zprSetViewport(_viewport[0], _viewport[1], _viewport[2], _viewport[3]);
#endif
}

