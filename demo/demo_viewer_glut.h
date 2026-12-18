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
static double _matrix[16];
static double _matrixInverse[16];

static void setViewPortScaling(double s);
static void   pos(double *px, double *py, double *pz, int x, int y, const int *viewport);
#ifdef USE_GLUT
static void zprApplyWalk();
#endif

#ifdef USE_GLUT
static void
invertMatrix(const GLdouble *m, GLdouble *out)
{
    /* NB. OpenGL Matrices are COLUMN major. */
#define MAT(m,r,c) (m)[(c)*4+(r)]

    /* Here's some shorthand converting standard (row,column) to index. */
#define m11 MAT(m,0,0)
#define m12 MAT(m,0,1)
#define m13 MAT(m,0,2)
#define m14 MAT(m,0,3)
#define m21 MAT(m,1,0)
#define m22 MAT(m,1,1)
#define m23 MAT(m,1,2)
#define m24 MAT(m,1,3)
#define m31 MAT(m,2,0)
#define m32 MAT(m,2,1)
#define m33 MAT(m,2,2)
#define m34 MAT(m,2,3)
#define m41 MAT(m,3,0)
#define m42 MAT(m,3,1)
#define m43 MAT(m,3,2)
#define m44 MAT(m,3,3)

    GLdouble det;
    GLdouble d12, d13, d23, d24, d34, d41;
    GLdouble tmp[16]; /* Allow out == in. */

    /* Inverse = adjoint / det. (See linear algebra texts.)*/

    /* pre-compute 2x2 dets for last two rows when computing */
    /* cofactors of first two rows. */
    d12 = (m31*m42 - m41*m32);
    d13 = (m31*m43 - m41*m33);
    d23 = (m32*m43 - m42*m33);
    d24 = (m32*m44 - m42*m34);
    d34 = (m33*m44 - m43*m34);
    d41 = (m34*m41 - m44*m31);

    tmp[0] = (m22 * d34 - m23 * d24 + m24 * d23);
    tmp[1] = -(m21 * d34 + m23 * d41 + m24 * d13);
    tmp[2] = (m21 * d24 + m22 * d41 + m24 * d12);
    tmp[3] = -(m21 * d23 - m22 * d13 + m23 * d12);

    /* Compute determinant as early as possible using these cofactors. */
    det = m11 * tmp[0] + m12 * tmp[1] + m13 * tmp[2] + m14 * tmp[3];

    /* Run singularity test. */
    if (det == 0.0) {
        /* printf("invert_matrix: Warning: Singular matrix.\n"); */
        /*    memcpy(out,_identity,16*sizeof(double)); */
    }
    else {
        GLdouble invDet = 1.0 / det;
        /* Compute rest of inverse. */
        tmp[0] *= invDet;
        tmp[1] *= invDet;
        tmp[2] *= invDet;
        tmp[3] *= invDet;

        tmp[4] = -(m12 * d34 - m13 * d24 + m14 * d23) * invDet;
        tmp[5] = (m11 * d34 + m13 * d41 + m14 * d13) * invDet;
        tmp[6] = -(m11 * d24 + m12 * d41 + m14 * d12) * invDet;
        tmp[7] = (m11 * d23 - m12 * d13 + m13 * d12) * invDet;

        /* Pre-compute 2x2 dets for first two rows when computing */
        /* cofactors of last two rows. */
        d12 = m11*m22 - m21*m12;
        d13 = m11*m23 - m21*m13;
        d23 = m12*m23 - m22*m13;
        d24 = m12*m24 - m22*m14;
        d34 = m13*m24 - m23*m14;
        d41 = m14*m21 - m24*m11;

        tmp[8] = (m42 * d34 - m43 * d24 + m44 * d23) * invDet;
        tmp[9] = -(m41 * d34 + m43 * d41 + m44 * d13) * invDet;
        tmp[10] = (m41 * d24 + m42 * d41 + m44 * d12) * invDet;
        tmp[11] = -(m41 * d23 - m42 * d13 + m43 * d12) * invDet;
        tmp[12] = -(m32 * d34 - m33 * d24 + m34 * d23) * invDet;
        tmp[13] = (m31 * d34 + m33 * d41 + m34 * d13) * invDet;
        tmp[14] = -(m31 * d24 + m32 * d41 + m34 * d12) * invDet;
        tmp[15] = (m31 * d23 - m32 * d13 + m33 * d12) * invDet;

        memcpy(out, tmp, 16 * sizeof(GLdouble));
    }

#undef m11
#undef m12
#undef m13
#undef m14
#undef m21
#undef m22
#undef m23
#undef m24
#undef m31
#undef m32
#undef m33
#undef m34
#undef m41
#undef m42
#undef m43
#undef m44
#undef MAT
}

static void
getMatrix()
{
    glGetDoublev(GL_MODELVIEW_MATRIX, _matrix);
    invertMatrix(_matrix, _matrixInverse);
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
                glMultMatrixd(_matrix);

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
zprGetProjection(int width, int height, int viewWidth, int viewHeight, const double modelview[16], double out[16])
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
    double projection[16];
    zprGetProjection(w, h, w, h, _matrix, projection);
    glMatrixMode(GL_PROJECTION);
    glLoadMatrixd(projection);
    glMatrixMode(GL_MODELVIEW);
}

/* The walk modelview loaded from the eye, the yaw and the pitch. */
static void
zprApplyWalk()
{
    double m[16];
    visilib::DemoCamera::getWalkModelview(_walkEye, _walkYaw, _walkPitch, m);
    glMatrixMode(GL_MODELVIEW);
    glLoadMatrixd(m);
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
zprLoadView(const double* m)
{
    glMatrixMode(GL_MODELVIEW);
    glLoadMatrixd(m);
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
        double m[16];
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

