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

#include <algorithm>
#include <cmath>
#include <limits>

#ifdef _WIN32
#include <windows.h>
#endif

#ifdef USE_GLUT
#ifdef __APPLE__
#define GL_SILENCE_DEPRECATION \
#include <OpenGL/gl.h>
#include <GLUT/glut.h>
#else
#include <GL/gl.h>
#include <GL/glut.h>
#endif
#endif
#include "demo_debug_visualisation_gl.h"
#include <iostream>

using namespace visilib;
using namespace visilibDemo;

size_t DemoDebugVisualisationGl::drawPolygon(const std::vector<float>& vertices)
{
#ifdef USE_GLUT
    glBegin(GL_POLYGON);

    for (size_t i = 0; i < vertices.size(); i += 3)
    {
        glVertex3f(vertices[i], vertices[i + 1], vertices[i + 2]);
    }
    glEnd();
#endif
    return vertices.size() / 3;
}

size_t DemoDebugVisualisationGl::drawPolygonEdges(const std::vector<float> & vertices)
{
    const size_t n = vertices.size();
#ifdef USE_GLUT

    glBegin(GL_POLYGON);

    for (size_t i = 0; i < n; i += 3)
    {
        glVertex3f(vertices[i], vertices[i + 1], vertices[i + 2]);
        glVertex3f(vertices[(i + 3) % n], vertices[(i + 4) % n], vertices[(i + 5) % n]);
    }
    glEnd();
#endif
    return vertices.size() / 3;
}

size_t DemoDebugVisualisationGl::drawPolygonPoints(const std::vector<float> & vertices)
{
    const size_t n = vertices.size();
#ifdef USE_GLUT

    glBegin(GL_POINTS);

    for (size_t i = 0; i < n; i += 3)
    {
        glVertex3f(vertices[i], vertices[i + 1], vertices[i + 2]);
    }
    glEnd();
#endif
    return vertices.size() / 3;
}

size_t DemoDebugVisualisationGl::drawTriangles(const GeometryTriangleMeshDescription & aMesh)
{
#ifdef USE_GLUT

    glBegin(GL_TRIANGLES);

    for (size_t i = 0; i < aMesh.vertexCount * 3; i += 3)
    {
        glVertex3fv(&aMesh.vertexArray[i]);
    }

    glEnd();
#endif
    return aMesh.vertexCount / 3;
}

size_t DemoDebugVisualisationGl::drawLines(const GeometryTriangleMeshDescription & aMesh)
{
#ifdef USE_GLUT

    glBegin(GL_LINES);

    for (size_t i = 0; i < aMesh.vertexCount * 3; i += 3)
    {
        glVertex3fv(&aMesh.vertexArray[i]);
    }

    glEnd();
#endif
    return aMesh.vertexCount / 2;
}

/* The occluder edges the solver split the cells with, coloured by the number of times it touched each, with the "cool"
colormap of Matlab: from cyan (0, 1, 1), touched once, to magenta (1, 0, 1), touched the most. */
size_t DemoDebugVisualisationGl::drawRemovedEdges(const HelperVisualDebugger* debugger)
{
    const GeometryTriangleMeshDescription& edges = debugger->getRemovedEdges();
    const std::vector<size_t>& counts = debugger->getRemovedEdgeTouchCounts();
    const size_t maximum = debugger->getRemovedEdgeMaximumTouchCount();
    const size_t edgeCount = std::min(edges.vertexCount / 2, counts.size());
#ifdef USE_GLUT
    glBegin(GL_LINES);
    for (size_t i = 0; i < edgeCount; i++)
    {
        const float t = maximum > 1 ? float(counts[i] - 1) / float(maximum - 1) : 0.0f;
        glColor3f(t, 1.0f - t, 1.0f);
        glVertex3fv(&edges.vertexArray[6 * i]);
        glVertex3fv(&edges.vertexArray[6 * i + 3]);
    }
    glEnd();
#endif
    return edgeCount;
}

size_t DemoDebugVisualisationGl::drawColoredTriangles(const DemoColoredTriangles& someTriangles)
{
#ifdef USE_GLUT
    if (someTriangles.vertices.empty())
    {
        return 0;
    }
    glEnableClientState(GL_VERTEX_ARRAY);
    glEnableClientState(GL_COLOR_ARRAY);
    glVertexPointer(3, GL_FLOAT, 0, someTriangles.vertices.data());
    glColorPointer(3, GL_FLOAT, 0, someTriangles.colors.data());
    glDrawArrays(GL_TRIANGLES, 0, GLsizei(someTriangles.vertices.size() / 3));
    glDisableClientState(GL_COLOR_ARRAY);
    glDisableClientState(GL_VERTEX_ARRAY);
#endif
    return someTriangles.vertices.size() / 9;
}

size_t DemoDebugVisualisationGl::drawScene(const HelperTriangleMeshContainer & aScene)
{
    size_t count = 0;

    const std::vector<size_t>& ids = aScene.getGeometryIds();

    for (size_t i = 0; i < ids.size(); i++)
    {
        GeometryDiscreteMeshDescription* mesh = aScene.createTriangleMeshDescription(ids[i]);
        GeometryTriangleMeshDescription* triangleMeshDescription = dynamic_cast<GeometryTriangleMeshDescription*>(mesh);
        if (triangleMeshDescription)
            count += drawMesh(*triangleMeshDescription);
        delete mesh;
    }
    return count;
}

size_t DemoDebugVisualisationGl::drawAperture(const float size, const visilib::MathVector3f& position)
{
    const double s2 = size / 2;
#ifdef USE_GLUT
    glBegin(GL_LINES);
        
        glVertex3f(position.x - s2, position.y - s2, position.z);
        glVertex3f(position.x - s2, position.y + s2, position.z);
        
        glVertex3f(position.x - s2, position.y + s2, position.z);
        glVertex3f(position.x + s2, position.y + s2, position.z);
        
        glVertex3f(position.x + s2, position.y + s2, position.z);
        glVertex3f(position.x + s2, position.y - s2, position.z);
        
        glVertex3f(position.x + s2, position.y - s2, position.z);
        glVertex3f(position.x - s2, position.y - s2, position.z);
        
        // -- 
        glVertex3f(position.x - s2, position.y, position.z - s2);
        glVertex3f(position.x - s2, position.y, position.z + s2);

        glVertex3f(position.x - s2, position.y, position.z + s2);
        glVertex3f(position.x + s2, position.y, position.z + s2);

        glVertex3f(position.x + s2, position.y, position.z + s2);
        glVertex3f(position.x + s2, position.y, position.z - s2);

        glVertex3f(position.x + s2, position.y, position.z - s2);
        glVertex3f(position.x - s2, position.y, position.z - s2);

        // -- 

        glVertex3f(position.x, position.y - s2, position.z - s2);
        glVertex3f(position.x, position.y - s2, position.z + s2);

        glVertex3f(position.x, position.y - s2, position.z + s2);
        glVertex3f(position.x, position.y + s2, position.z + s2);

        glVertex3f(position.x, position.y + s2, position.z + s2);
        glVertex3f(position.x, position.y + s2, position.z - s2);

        glVertex3f(position.x, position.y + s2, position.z - s2);
        glVertex3f(position.x, position.y - s2, position.z - s2);
    glEnd();
#endif
        return 12;
}

size_t DemoDebugVisualisationGl::drawMesh(const GeometryTriangleMeshDescription & aMesh)
{
#ifdef USE_GLUT

    glEnableClientState(GL_VERTEX_ARRAY);
    glEnableClientState(GL_NORMAL_ARRAY);

    if (aMesh.normalArray != nullptr)
    {
        glNormalPointer(GL_FLOAT, 0, &aMesh.normalArray[0]);
    }

    glVertexPointer(3, GL_FLOAT, 0, &aMesh.vertexArray[0]);

    glDrawElements(GL_TRIANGLES, (int)aMesh.getIndexCount(), GL_UNSIGNED_INT, &aMesh.indexArray[0]);

    glDisableClientState(GL_VERTEX_ARRAY);
    glDisableClientState(GL_NORMAL_ARRAY);
#endif
    return aMesh.faceCount;
}

void DemoDebugVisualisationGl::drawShadowDiscontinuities(const std::vector<ShadowDiscontinuityTrace>& someTraces, const std::vector<float>& v0, const std::vector<float>& v1, const DemoDisplayOptions& options)
{
#ifdef USE_GLUT
    if (v0.empty() || v1.size() < 3)
    {
        return;
    }
    // lifted a little off the receiver, towards the light, so that the receiver does not hide them
    MathVector3d light = MathVector3d::Zero();
    for (size_t i = 0; i < v0.size(); i += 3)
    {
        light += MathVector3d(v0[i], v0[i + 1], v0[i + 2]) * (3.0 / double(v0.size()));
    }
    MathVector3d receiver = MathVector3d::Zero();
    for (size_t i = 0; i < v1.size(); i += 3)
    {
        receiver += MathVector3d(v1[i], v1[i + 1], v1[i + 2]) * (3.0 / double(v1.size()));
    }
    const double lift = 1e-3 * (MathVector3d(v1[0], v1[1], v1[2]) - receiver).getNorm();

    // the arcs inside the penumbra and the unclassified ones first, the umbra boundaries thicker and in their own colour
    for (int pass = 0; pass < 2; pass++)
    {
        const bool umbra = pass == 1;
        glLineWidth(umbra ? 3.0f : 2.0f);
        if (umbra)
        {
            glColor3f(1.0f, 0.2f, 0.0f);
        }
        else
        {
            glColor3f(1.0f, 0.0f, 1.0f);
        }
        glBegin(GL_LINES);
        for (const ShadowDiscontinuityTrace& trace : someTraces)
        {
            if ((trace.mContainment == ShadowDiscontinuityArc::UMBRA_BOUNDARY) != umbra || !options.isShown(trace) || trace.mPoints.empty())
            {
                continue;
            }
            // the polyline was computed once (see ShadowDiscontinuityTrace): it is only lifted towards the light here
            MathVector3d offset = trace.mNormal * lift;
            if ((light - trace.mPoints[0]).dot(trace.mNormal) < 0.0)
            {
                offset *= -1.0;
            }
            for (size_t i = 1; i < trace.mPoints.size(); i++)
            {
                const MathVector3d a = trace.mPoints[i - 1] + offset;
                const MathVector3d b = trace.mPoints[i] + offset;
                glVertex3d(a.x, a.y, a.z);
                glVertex3d(b.x, b.y, b.z);
            }
        }
        glEnd();
    }
    glLineWidth(1);
#endif
}

/* The horizontal checkerboard under the scene, at the lowest height of the occluders and of the query polygons, and the
axes from the origin, sized to hold the query polygons: a square of 10 by 10 cells, each a round size (1, 2 or 5 times a
power of ten). The checkerboard is translucent and leaves the depth buffer as it is, so that it hides nothing drawn after
it. */
void DemoDebugVisualisationGl::getGrid(float aSceneFloor, const std::vector<float>& v0, const std::vector<float>& v1, float& aFloor, float& aCell)
{
    float extent = 1.0f;
    for (const std::vector<float>* v : { &v0, &v1 })
    {
        for (size_t i = 0; i + 2 < v->size(); i += 3)
        {
            extent = std::max(extent, std::max(std::fabs((*v)[i]), std::fabs((*v)[i + 1])));
        }
    }
    extent *= 1.25f;

    // the floor: the lowest point of the occluders and of the query polygons
    float floor = aSceneFloor;
    for (const std::vector<float>* v : { &v0, &v1 })
    {
        for (size_t i = 2; i < v->size(); i += 3)
        {
            floor = std::min(floor, (*v)[i]);
        }
    }
    if (floor == std::numeric_limits<float>::max())
    {
        floor = 0.0f;
    }
    const float magnitude = std::pow(10.0f, std::floor(std::log10(extent / 5.0f)));
    float cell = magnitude;
    for (float factor : { 1.0f, 2.0f, 5.0f, 10.0f })
    {
        cell = factor * magnitude;
        if (5.0f * cell >= extent)
        {
            break;
        }
    }
    aFloor = floor;
    aCell = cell;
}

void DemoDebugVisualisationGl::drawGridAndAxes(const visilib::HelperTriangleMeshContainer& aScene, const std::vector<float>& v0, const std::vector<float>& v1, const DemoDisplayOptions& options)
{
#ifdef USE_GLUT
    if (!options.grid && !options.axes)
    {
        return;
    }
    float sceneFloor = std::numeric_limits<float>::max();
    for (const HelperTriangleMesh* mesh : aScene.getMeshArray())
    {
        for (const MathVector3f& p : mesh->getVertices())
        {
            sceneFloor = std::min(sceneFloor, p.z);
        }
    }
    float floor = 0.0f, cell = 1.0f;
    getGrid(sceneFloor, v0, v1, floor, cell);
    const int half = cGridHalfCells;
    const float side = half * cell;

    glDisable(GL_LIGHTING);
    glDisable(GL_CULL_FACE);
    if (options.grid)
    {
        glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
        glDepthMask(GL_FALSE);
        glBegin(GL_QUADS);
        for (int i = -half; i < half; i++)
        {
            for (int j = -half; j < half; j++)
            {
                const float shade = ((i + j) & 1) ? 0.55f : 0.3f;
                glColor4f(shade, shade, shade, 0.35f);
                const float x = i * cell, y = j * cell;
                glVertex3f(x, y, floor);
                glVertex3f(x + cell, y, floor);
                glVertex3f(x + cell, y + cell, floor);
                glVertex3f(x, y + cell, floor);
            }
        }
        glEnd();
        glDepthMask(GL_TRUE);
        // the drawing after this one is in wireframe, as before the grid
        glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);
    }
    if (options.axes)
    {
        glLineWidth(3);
        glBegin(GL_LINES);
        glColor3f(1.0f, 0.2f, 0.2f); glVertex3f(0.0f, 0.0f, 0.0f); glVertex3f(side, 0.0f, 0.0f);
        glColor3f(0.2f, 1.0f, 0.2f); glVertex3f(0.0f, 0.0f, 0.0f); glVertex3f(0.0f, side, 0.0f);
        glColor3f(0.3f, 0.5f, 1.0f); glVertex3f(0.0f, 0.0f, 0.0f); glVertex3f(0.0f, 0.0f, side);
        glEnd();
        glLineWidth(1);
    }
#endif
}

size_t DemoDebugVisualisationGl::display(HelperVisualDebugger * debugger, const visilib::HelperTriangleMeshContainer & scene, const std::vector<float> & v0, const std::vector<float> & v1, VisibilityResult result, const DemoDisplayOptions& options, float aApertureSize, const std::vector<ShadowDiscontinuityTrace>& someTraces, bool aCullSceneBackFaces, bool aDrawReceiver,
                                         const MathMatrix4f* aSceneTransform, const DemoColoredTriangles* aSceneColors)
{
#ifdef USE_GLUT

    glEnable(GL_LIGHTING);

    glEnable(GL_LIGHT0);

    glEnable(GL_DEPTH_TEST);

    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);

    glEnable(GL_BLEND);

    glEnable(GL_COLOR_MATERIAL);

    glClearColor(0.1f, 0.0f, 0.0f, 0.0f);

    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    glDisable(GL_LIGHTING);

    glDisable(GL_CULL_FACE);

    glLineWidth(3);

    if (options.removedEdges)
    {
        DemoDebugVisualisationGl::drawRemovedEdges(debugger);
    }

    glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);

    glColor3f(0.9f, 0.9f, 0.9f);

    if (options.removedTriangles)
    {
        DemoDebugVisualisationGl::drawTriangles(debugger->getRemovedTriangles());
    }

    if (options.scene)
    {
        // the scene rendering mode with backface culling: the front side of the triangles alone (counterclockwise)
        if (aCullSceneBackFaces)
        {
            glEnable(GL_CULL_FACE);
            glCullFace(GL_BACK);
            glFrontFace(GL_CCW);
        }

        glLineWidth(2);

        // the occluders as an edit of their transform shows them, before it is applied to their vertices
        if (aSceneTransform != nullptr)
        {
            glPushMatrix();
            glMultMatrixf(aSceneTransform->data());
        }

        glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);

        glColor3f(0.6f, 0.6f, 0.6f);

        DemoDebugVisualisationGl::drawScene(scene);

        glDisable(GL_LIGHTING);

        glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);

        // filled in gray, or in the colors given (the leaves of the BVH)
        if (aSceneColors != nullptr)
        {
            DemoDebugVisualisationGl::drawColoredTriangles(*aSceneColors);
        }
        else
        {
            glColor3f(0.4f, 0.4f, 0.4f);
            DemoDebugVisualisationGl::drawScene(scene);
        }

        if (aSceneTransform != nullptr)
        {
            glPopMatrix();
        }

        glDisable(GL_CULL_FACE);
    }

    switch (result)
    {
    case UNKNOWN:glColor3f(1.0f, 1.0f, 1.0f); break;
    case FAILURE:glColor3f(1.0f, 0.0f, 0.0f); break;
    case VISIBLE:glColor3f(0.0f, 0.9f, 0.7f); break;
    case HIDDEN:glColor3f(0.2f, 0.2f, 0.8f); break;
    }

    if (options.cullSourceBackFaces)
    {
        glEnable(GL_CULL_FACE);
    }
    else
    {
        glDisable(GL_CULL_FACE);
    }
    DemoDebugVisualisationGl::drawPolygon(v0);
    // the scene rendering mode draws its receiver itself, by what the bake found (see VisilibDemoMain::drawBakeOverlay)
    if (aDrawReceiver)
        DemoDebugVisualisationGl::drawPolygon(v1);

    glPolygonMode(GL_FRONT_AND_BACK, GL_LINE);

    glLineWidth(3);

    glColor3f(0.9f, 0.9f, 0.9f);

    DemoDebugVisualisationGl::drawPolygonEdges(v0);
    if (aDrawReceiver)
        DemoDebugVisualisationGl::drawPolygonEdges(v1);

    glColor3f(255.0f, 255.0f, 0.0f);

    glPointSize(3);
    DemoDebugVisualisationGl::drawPolygonPoints(v0);
    if (aDrawReceiver)
        DemoDebugVisualisationGl::drawPolygonPoints(v1);

    glLineWidth(1);
    if (options.stabbingLines)
    {
        glColor3f(0.0f, 255.0f, 255.0f);
        DemoDebugVisualisationGl::drawLines(debugger->getStabbingLines());
    }

    if (options.extremalStabbingLines)
    {
        glColor3f(0.0f, 255.0f, 0.0f);
        DemoDebugVisualisationGl::drawLines(debugger->getExtremalStabbingLines());
    }

    // the arcs of the shadow mode, by their kind (see DemoDisplayOptions::isShown): none in the region mode
    DemoDebugVisualisationGl::drawShadowDiscontinuities(someTraces, v0, v1, options);

    if (options.samplingLines && options.samplingLinesBlocked)
    {
        glColor3f(0.9f, 0.9f, 0.9f);
        DemoDebugVisualisationGl::drawLines(debugger->getBlockedSamplingLines());
    }
    if (options.samplingLines && options.samplingLinesFree)
    {
        glColor3f(0.0f, 0.0f, 255.0f);
        DemoDebugVisualisationGl::drawLines(debugger->getSamplingLines());
    }

    // last of the solids: the checkerboard is translucent, and must not hide what is behind it
    DemoDebugVisualisationGl::drawGridAndAxes(scene, v0, v1, options);

    if (!options.apertures)
    {
        return 0;
    }

    glColor3f(255.0f, 0.0f, 0.0f);
    {
        visilib::MathVector3f center;
        for (size_t i = 0; i < v0.size(); i += 3)
        {
            center += MathVector3f(v0[i], v0[i + 1], v0[i + 2]);
        }
        center /= float(v0.size()/3);
        drawAperture(aApertureSize, center);
    }
    {
        visilib::MathVector3f center;
        for (size_t i = 0; i < v1.size(); i += 3)
        {
            
            center += MathVector3f(v1[i], v1[i + 1], v1[i + 2]);
        }
        center /= float(v1.size()/3);
        drawAperture(aApertureSize, center);
    }
#endif
    return 0;
}
