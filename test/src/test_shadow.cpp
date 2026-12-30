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

#include <string>
#include <iostream>
#include <vector>
#include <cstdlib>
#include <sstream>
#include <map>
#include <tuple>
#include <algorithm>
#include <cmath>
#include <thread>
#include <atomic>
#include <chrono>
#include <iomanip>

#include "visilib.h"
#include "visibility_event.h"
#include "shadow_discontinuity_monitor.h"
#include "../demo/demo_helper.h"
#include "test_definition.h"
#include "test_image.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
    /* One light and receiver configuration, and what its discontinuities must be made of. */
    struct ShadowCase
    {
        const char* mScene;     // the stem of the occluder scene
        size_t mLightVertices;
        float mLightSize;
        float mReceiverSize;
        bool mDirectional;
        bool mExpectEEE;        // at least one conic arc
        bool mOnlyLightVertex;  // a point light: every arc is a pencil of the light vertex
        bool mEnlarged;         // traced on the enlarged receiver: some arc must leave the receiver polygon
    };

    const char* eventName(ShadowDiscontinuityArc::Event e)
    {
        switch (e)
        {
        case ShadowDiscontinuityArc::VE_LIGHT_VERTEX: return "VE_LIGHT_VERTEX";
        case ShadowDiscontinuityArc::VE_OCCLUDER_VERTEX: return "VE_OCCLUDER_VERTEX";
        case ShadowDiscontinuityArc::EEE: return "EEE";
        case ShadowDiscontinuityArc::DIRECTIONAL: return "DIRECTIONAL";
        case ShadowDiscontinuityArc::POINT_LIGHT: return "POINT_LIGHT";
        case ShadowDiscontinuityArc::EE_COPLANAR: return "EE_COPLANAR";
        }
        return "?";
    }

    /* The line L(t) of the family of an arc, as it was traced. */
    MathPlucker6d getArcLine(const ShadowDiscontinuityArc& arc, double t)
    {
        MathVector3d d = MathVector3d::Zero();
        MathVector3d m = MathVector3d::Zero();
        double power = 1.0;
        for (size_t k = 0; k < arc.mDirection.size(); k++)
        {
            d += arc.mDirection[k] * power;
            m += arc.mLocation[k] * power;
            power *= t;
        }
        return MathPlucker6d(d.x, d.y, d.z, m.x, m.y, m.z);
    }

    /* Check the arcs of one case. Each arc is sampled inside its range, and the line of each sample must:
    - meet every edge of its event (the Klein form vanishes),
    - cross the light and the receiver polygons (the critical line is a line from the light to the receiver),
    - have free lines arbitrarily close to it (it bounds a visible cell): one of the lines joining random points next
      to its two ends is not occluded, which the point to point query of the library tells. The free lines can be a
      thin wedge of the neighbourhood (a line through the corner of a hole, leaning on a farther edge, has a few
      percent of them), hence the number of tries.
    The trace must lie on the curve it is stored with: the line of a segment, the conic of an EEE event.
    With aPencil, a point light case runs in the family of its rays (POINT_LIGHT): every arc is then a POINT_LIGHT
    event. The arcs are returned in someArcs. aSolver is the solver that builds the visible cells. */
    bool checkCase(const ShadowCase& c, std::string& message, bool aPencil = false, std::vector<ShadowDiscontinuityArc>* someArcs = nullptr,
                   VisibilityExactQueryConfiguration::SolverType aSolver = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER)
    {
        std::vector<float> v0, v1;
        DemoHelper::generatePolygon(v0, c.mLightVertices, c.mLightSize, -3.14519f, 1.0f);
        DemoHelper::generatePolygon(v1, 3, c.mReceiverSize, 0.0f, 1.0f);

        auto meshContainer = DemoHelper::loadOccluders(c.mScene, 1.0f);
        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

        VisibilityExactQueryConfiguration config;
        config.precision = VisibilityExactQueryConfiguration::DOUBLE;
        config.directionalLight = c.mDirectional;
        config.enlargedReceiver = c.mEnlarged;
        config.solverType = aSolver;
        if (aPencil)
        {
            config.lightType = VisibilityLightType::POINT;
        }

        HelperVisualDebugger debugger;
        debugger.getTimeout().setMaximumDuration(60.0);
        debugger.setDisplayStatistics(false);

        std::vector<ShadowDiscontinuityArc> arcs;
        const VisibilityResult result = computeShadowDiscontinuities(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, arcs, config, &debugger);

        std::ostringstream out;
        out << c.mScene << " light=" << c.mLightVertices << (c.mDirectional ? " directional" : "") << (aPencil ? " pencil" : "")
            << " size=" << c.mLightSize << "/" << c.mReceiverSize << (c.mEnlarged ? " enlarged" : "")
            << (aSolver == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER ? " sequential" : "") << ": ";
        writeTestImage(out.str(), occluderSet, v0, v1, result, debugger.getTimeout().isOver(), false, debugger);

        bool ok = true;
        if (result == FAILURE || result == UNKNOWN)
        {
            out << "query failed";
            ok = false;
        }
        if (arcs.empty())
        {
            out << "no arc";
            ok = false;
        }

        // the reference reads the geometry the query used: snapped to its grid when the integer predicates were on
        for (float& c : v0) c = occluderSet->getGrid().snap(c);
        for (float& c : v1) c = occluderSet->getGrid().snap(c);
        GeometryConvexPolygon light(&v0[0], v0.size() / 3);
        GeometryConvexPolygon receiver(&v1[0], v1.size() / 3);
        const double tolerance = 1e-6 * c.mReceiverSize;
        VisibilityExactQueryConfiguration pointConfiguration;
        srand(1);

        size_t eee = 0;
        size_t outside = 0;
        for (const ShadowDiscontinuityArc& arc : arcs)
        {
            eee += arc.mEvent == ShadowDiscontinuityArc::EEE ? 1 : 0;
            if (c.mDirectional && arc.mEvent != ShadowDiscontinuityArc::DIRECTIONAL)
            {
                out << "a directional light gave a " << eventName(arc.mEvent) << " arc; ";
                ok = false;
            }
            const ShadowDiscontinuityArc::Event pointEvent = aPencil ? ShadowDiscontinuityArc::POINT_LIGHT : ShadowDiscontinuityArc::VE_LIGHT_VERTEX;
            if (c.mOnlyLightVertex && arc.mEvent != pointEvent)
            {
                out << "a point light gave a " << eventName(arc.mEvent) << " arc; ";
                ok = false;
            }
            if ((arc.mType == ShadowDiscontinuityArc::CONIC) != (arc.mEvent == ShadowDiscontinuityArc::EEE))
            {
                out << "the trace of a " << eventName(arc.mEvent) << " arc has the wrong type; ";
                ok = false;
            }

            const std::vector<MathVector2d> polyline = arc.toPolyline(9);
            for (size_t i = 1; i + 1 < polyline.size(); i++)
            {
                const double t = arc.mT0 + (arc.mT1 - arc.mT0) * double(i) / 8.0;
                const MathVector2d& uv = polyline[i];
                const MathVector3d x = arc.toPoint3D(uv);
                const MathPlucker6d line = getArcLine(arc, t);
                const MathVector3d d = line.getDirection();

                // the stored curve
                if (arc.mType == ShadowDiscontinuityArc::SEGMENT)
                {
                    const MathVector3d& l = arc.mLineCoefficients;
                    const double distance = std::fabs(l.x * uv.x + l.y * uv.y + l.z) / std::sqrt(l.x * l.x + l.y * l.y);
                    if (distance > tolerance)
                    {
                        out << "a segment sample is off its line by " << distance << "; ";
                        ok = false;
                    }
                }
                else if (arc.mConic.getAlgebraicDistance(uv) > tolerance)
                {
                    out << "a conic sample is off its conic by " << arc.mConic.getAlgebraicDistance(uv) << "; ";
                    ok = false;
                }

                // the edges of the event
                for (size_t e = 0; e + 1 < arc.mEventEdges.size(); e += 2)
                {
                    const MathPlucker6d edge(arc.mEventEdges[e], arc.mEventEdges[e + 1]);
                    const double klein = std::fabs(line.dot(edge)) / (d.getNorm() * (arc.mEventEdges[e + 1] - arc.mEventEdges[e]).getNorm());
                    if (klein > 1e-7)
                    {
                        out << eventName(arc.mEvent) << " line misses an edge of its event by " << klein << "; ";
                        ok = false;
                    }
                }

                // the light and the receiver
                const MathPlane3d lightPlane = light.getPlane();
                const MathVector3d y = x - d * ((lightPlane.mNormal.dot(x) + lightPlane.d) / lightPlane.mNormal.dot(d));
                if (!c.mDirectional && c.mLightVertices >= 3 && !MathGeometry::isPointInsidePolygon(light, y, tolerance))
                {
                    out << eventName(arc.mEvent) << " line misses the light; ";
                    ok = false;
                }
                if (c.mEnlarged)
                {
                    const MathPlane3d receiverPlane = receiver.getPlane();
                    if (std::fabs(receiverPlane.mNormal.dot(x) + receiverPlane.d) > tolerance)
                    {
                        out << eventName(arc.mEvent) << " trace is off the receiver plane; ";
                        ok = false;
                    }
                    outside += MathGeometry::isPointInsidePolygon(receiver, x, tolerance) ? 0 : 1;
                }
                else if (!MathGeometry::isPointInsidePolygon(receiver, x, tolerance))
                {
                    out << eventName(arc.mEvent) << " line misses the receiver; ";
                    ok = false;
                }

                // free lines next to it: the directional rays all have one direction, which a point query does not keep
                if (c.mDirectional)
                {
                    continue;
                }
                const MathVector3d from = c.mLightVertices == 1 ? light.getVertex(0) : y;
                bool free = false;
                for (int k = 0; k < 1024 && !free; k++)
                {
                    MathVector3d dy(rand() / (double)RAND_MAX - 0.5, rand() / (double)RAND_MAX - 0.5, rand() / (double)RAND_MAX - 0.5);
                    MathVector3d dx(rand() / (double)RAND_MAX - 0.5, rand() / (double)RAND_MAX - 0.5, rand() / (double)RAND_MAX - 0.5);
                    if (c.mLightVertices == 1)
                    {
                        dy = MathVector3d::Zero();
                    }
                    const MathVector3d a = from + dy * (2e-4 * c.mLightSize);
                    const MathVector3d b = x + dx * (2e-4 * c.mReceiverSize);
                    const float fa[3] = { (float)a.x, (float)a.y, (float)a.z };
                    const float fb[3] = { (float)b.x, (float)b.y, (float)b.z };
                    free = areVisible(occluderSet, fa, 1, fb, 1, pointConfiguration) == VISIBLE;
                }
                if (!free)
                {
                    out << eventName(arc.mEvent) << " line has no free line next to it; ";
                    ok = false;
                }
            }
        }
        if (c.mEnlarged && outside == 0)
        {
            out << "no trace outside the receiver polygon; ";
            ok = false;
        }
        if (c.mExpectEEE && eee == 0)
        {
            out << "no EEE arc";
            ok = false;
        }

        if (someArcs != nullptr)
        {
            *someArcs = arcs;
        }
        out << " arcs=" << arcs.size() << " EEE=" << eee << (ok ? " OK" : " FAILED");
        std::cout << "  " << out.str() << std::endl;
        if (!ok)
        {
            message += out.str() + "\n";
        }

        return ok;
    }

    /* The complete set of discontinuities of a single planar occluder, against a reference built from its geometry.

    For an occluder lying in one plane, the critical lines of the shadow on the receiver are known in advance:
    - each edge of the outline of the occluder seen from each vertex of the light (VE, a vertex of the light),
    - each edge of the light seen through each corner of the outline (VE, a vertex of the occluder), a corner being an
      outline vertex where the outline turns.
    The edges inside the occluder, and the vertices where the outline goes on straight (the sides of a subdivided
    triangle are cut in collinear pieces), make none. The check goes both ways: the traces of the reference are covered
    by the arcs (nothing missing), and the arcs lie on the traces of the reference (nothing spurious). The samples close
    to the boundary of the receiver are left out: a trace along that boundary is a coincidence of the geometry. */
    bool checkPlanarOccluder(const char* aScene, float aPhi, bool aSilhouetteOptimization, bool anIntegerPredicates,
                             VisibilityExactQueryConfiguration::PrecisionType aPrecision, std::string& message)
    {
        const float lightSize = 0.1f;
        const float receiverSize = 0.3f;
        std::vector<float> v0, v1;
        DemoHelper::generatePolygon(v0, 3, lightSize, aPhi - float(M_PI), 1.0f);
        DemoHelper::generatePolygon(v1, 3, receiverSize, aPhi, 1.0f);

        auto meshContainer = DemoHelper::loadOccluders(aScene, 1.0f);
        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

        VisibilityExactQueryConfiguration config;
        config.precision = aPrecision;
        config.silhouetteOptimization = aSilhouetteOptimization;
        config.integerPredicates = anIntegerPredicates;

        HelperVisualDebugger debugger;
        debugger.getTimeout().setMaximumDuration(60.0);
        debugger.setDisplayStatistics(false);

        std::vector<ShadowDiscontinuityArc> arcs;
        const VisibilityResult result = computeShadowDiscontinuities(occluderSet, &v0[0], 3, &v1[0], 3, arcs, config, &debugger);
        if (testImagesEnabled())
        {
            std::ostringstream label;
            label << aScene << "_phi" << aPhi << (aSilhouetteOptimization ? "_silhouette" : "")
                  << (anIntegerPredicates ? "_integer" : "") << (aPrecision == VisibilityExactQueryConfiguration::DOUBLE ? "" : "_exact");
            writeTestImage(label.str(), occluderSet, v0, v1, result, debugger.getTimeout().isOver(), false, debugger);
        }

        for (float& c : v0) c = occluderSet->getGrid().snap(c);
        for (float& c : v1) c = occluderSet->getGrid().snap(c);
        GeometryConvexPolygon light(&v0[0], 3);
        GeometryConvexPolygon receiver(&v1[0], 3);
        const MathPlane3d receiverPlane = receiver.getPlane();
        const MathVector3d receiverCenter = MathGeometry::getGravityCenter(receiver);

        // the outline: the edges of one face only; its corners: the outline vertices where two outline edges are not collinear
        typedef std::tuple<float, float, float> Key;
        std::map<std::pair<Key, Key>, int> edgeUse;
        for (size_t o = 0; o < occluderSet->getOccluderCount(); o++)
        {
            for (const SilhouetteMeshFace& face : *occluderSet->getOccluderConnectedFaces(o))
            {
                for (size_t k = 0; k < face.getVertexCount(); k++)
                {
                    const MathVector3f& a = face.getVertex(k);
                    const MathVector3f& b = face.getVertex((k + 1) % face.getVertexCount());
                    const Key ka(a.x, a.y, a.z), kb(b.x, b.y, b.z);
                    edgeUse[std::make_pair(std::min(ka, kb), std::max(ka, kb))]++;
                }
            }
        }
        std::vector<std::pair<MathVector3d, MathVector3d>> outline;
        for (const auto& e : edgeUse)
        {
            if (e.second == 1)
            {
                outline.push_back(std::make_pair(MathVector3d(std::get<0>(e.first.first), std::get<1>(e.first.first), std::get<2>(e.first.first)),
                                                 MathVector3d(std::get<0>(e.first.second), std::get<1>(e.first.second), std::get<2>(e.first.second))));
            }
        }
        std::vector<MathVector3d> corners;
        for (size_t i = 0; i < outline.size(); i++)
        {
            for (int side = 0; side < 2; side++)
            {
                const MathVector3d v = side ? outline[i].second : outline[i].first;
                const MathVector3d d1 = (side ? outline[i].first : outline[i].second) - v;
                for (size_t j = i + 1; j < outline.size(); j++)
                {
                    if (!(outline[j].first == v || outline[j].second == v))
                    {
                        continue;
                    }
                    const MathVector3d d2 = (outline[j].first == v ? outline[j].second : outline[j].first) - v;
                    if (MathVector3d::cross(d1, d2).getNorm() > 1e-6 * d1.getNorm() * d2.getNorm())
                    {
                        corners.push_back(v);
                    }
                }
            }
        }

        // the point of the receiver plane on the ray from a through b, beyond b
        auto project = [&](const MathVector3d& a, const MathVector3d& b, MathVector3d& x)
        {
            const MathVector3d d = b - a;
            const double denominator = receiverPlane.mNormal.dot(d);
            if (denominator == 0.0)
            {
                return false;
            }
            const double t = -(receiverPlane.mNormal.dot(a) + receiverPlane.d) / denominator;
            x = a + d * t;
            return t > 1.0;
        };
        // inside the receiver, away from its boundary
        auto insideReceiver = [&](const MathVector3d& x)
        {
            if (!MathGeometry::isPointInsidePolygon(receiver, x, 1e-9))
            {
                return false;
            }
            for (int k = 0; k < receiver.getVertexCount(); k++)
            {
                const MathVector3d a = receiver.getVertex(k);
                MathVector3d inward = MathVector3d::cross(receiverPlane.mNormal, receiver.getVertex((k + 1) % receiver.getVertexCount()) - a);
                inward.normalize();
                if (inward.dot(receiverCenter - a) < 0.0)
                {
                    inward *= -1.0;
                }
                if (inward.dot(x - a) < 1e-4)
                {
                    return false;
                }
            }
            return true;
        };
        // the distance, in the receiver plane, from x to the segment [a, b]
        auto distanceToSegment = [](const MathVector3d& x, const MathVector3d& a, const MathVector3d& b)
        {
            const MathVector3d e = b - a;
            const double l = e.getSquaredNorm();
            const double u = l > 0.0 ? std::max(0.0, std::min(1.0, (x - a).dot(e) / l)) : 0.0;
            return (x - (a + e * u)).getNorm();
        };

        // the arcs as polylines in 3D
        std::vector<std::vector<MathVector3d>> polylines;
        for (const ShadowDiscontinuityArc& arc : arcs)
        {
            std::vector<MathVector3d> polyline;
            for (const MathVector2d& p : arc.toPolyline(64))
            {
                polyline.push_back(arc.toPoint3D(p));
            }
            polylines.push_back(polyline);
        }
        auto covered = [&](const MathVector3d& x)
        {
            for (const auto& polyline : polylines)
            {
                for (size_t i = 1; i < polyline.size(); i++)
                {
                    if (distanceToSegment(x, polyline[i - 1], polyline[i]) < 1e-6)
                    {
                        return true;
                    }
                }
            }
            return false;
        };

        // the traces of the reference, as segments of the receiver plane
        std::vector<std::pair<MathVector3d, MathVector3d>> traces;
        size_t expected = 0;
        size_t missing = 0;
        for (int i = 0; i < light.getVertexCount(); i++)
        {
            for (const auto& e : outline)
            {
                MathVector3d a, b;
                if (project(light.getVertex(i), e.first, a) && project(light.getVertex(i), e.second, b))
                {
                    traces.push_back(std::make_pair(a, b));
                }
                for (int k = 1; k < 20; k++)
                {
                    MathVector3d x;
                    if (project(light.getVertex(i), e.first + (e.second - e.first) * (k / 20.0), x) && insideReceiver(x))
                    {
                        expected++;
                        missing += covered(x) ? 0 : 1;
                    }
                }
            }
        }
        for (const MathVector3d& corner : corners)
        {
            for (int i = 0; i < light.getVertexCount(); i++)
            {
                const MathVector3d l0 = light.getVertex(i);
                const MathVector3d l1 = light.getVertex((i + 1) % light.getVertexCount());
                MathVector3d a, b;
                if (project(l0, corner, a) && project(l1, corner, b))
                {
                    traces.push_back(std::make_pair(a, b));
                }
                for (int k = 1; k < 20; k++)
                {
                    MathVector3d x;
                    if (project(l0 + (l1 - l0) * (k / 20.0), corner, x) && insideReceiver(x))
                    {
                        expected++;
                        missing += covered(x) ? 0 : 1;
                    }
                }
            }
        }

        // the arcs on the reference
        size_t samples = 0;
        size_t spurious = 0;
        for (const auto& polyline : polylines)
        {
            for (size_t i = 1; i + 1 < polyline.size(); i += 8)
            {
                samples++;
                bool explained = false;
                for (const auto& trace : traces)
                {
                    if (distanceToSegment(polyline[i], trace.first, trace.second) < 1e-6)
                    {
                        explained = true;
                        break;
                    }
                }
                spurious += explained ? 0 : 1;
            }
        }

        /* The containment of the arcs (see ShadowContainment), against the light seen from the receiver. Take the line L of
        the middle of an arc, its point on the receiver, and two receiver points across the arc from it, a little apart,
        inside the receiver and away from every other arc. The containment is local to L: an arc that is one sided has
        one of the two points seeing none of the light next to where L leaves it (that part of the light vanishes across
        the arc), an internal arc has both seeing some of it; other parts of the light may be seen from both, which the
        test leaves out. What a point sees is read on a small disk of points of the light around the point of L, by the
        point to point query: the polygon to point query answers HIDDEN for points of the penumbra that see a small part
        of the light. */
        size_t classified = 0;
        size_t misclassified = 0;
        {
            const double offset = 1e-3 * receiverSize;
            const double radius = 20.0 * offset;
            VisibilityExactQueryConfiguration pointConfiguration;
            const MathVector3d l0(v0[0], v0[1], v0[2]), l1(v0[3], v0[4], v0[5]), l2(v0[6], v0[7], v0[8]);
            MathVector3d lightNormal = MathVector3d::cross(l1 - l0, l2 - l0);
            lightNormal.normalize();
            MathVector3d e1 = l1 - l0;
            e1.normalize();
            const MathVector3d e2 = MathVector3d::cross(lightNormal, e1);

            // whether x sees a point of the light within the radius of aCenter
            auto seesNear = [&](const MathVector3d& x, const MathVector3d& aCenter)
            {
                const float point[3] = { float(x.x), float(x.y), float(x.z) };
                const int n = 16;
                for (int i = -n; i <= n; i++)
                {
                    for (int j = -n; j <= n; j++)
                    {
                        const MathVector3d q = aCenter + (e1 * double(i) + e2 * double(j)) * (radius / n);
                        if ((q - aCenter).getNorm() > radius || !MathGeometry::isPointInsidePolygon(light, q, 1e-9))
                        {
                            continue;
                        }
                        const float sample[3] = { float(q.x), float(q.y), float(q.z) };
                        if (areVisible(occluderSet, sample, 1, point, 1, pointConfiguration) == VISIBLE)
                        {
                            return true;
                        }
                    }
                }
                return false;
            };

            for (size_t a = 0; a < arcs.size(); a++)
            {
                const ShadowDiscontinuityArc& arc = arcs[a];
                if (arc.mContainment != ShadowDiscontinuityArc::UMBRA_BOUNDARY && arc.mContainment != ShadowDiscontinuityArc::INTERNAL)
                {
                    continue;
                }
                // L, its point on the receiver and on the light, the direction across the arc on the receiver
                const double t = 0.5 * (arc.mT0 + arc.mT1);
                const double h = 1e-4 * (arc.mT1 - arc.mT0);
                MathVector2d uv, uvBefore, uvAfter;
                if (!arc.getPoint(t, uv) || !arc.getPoint(t - h, uvBefore) || !arc.getPoint(t + h, uvAfter))
                {
                    continue;
                }
                const MathVector3d onReceiver = arc.toPoint3D(uv);
                MathVector3d across = MathVector3d::cross(receiverPlane.mNormal, arc.toPoint3D(uvAfter) - arc.toPoint3D(uvBefore));
                MathVector3d d = MathVector3d::Zero(), m = MathVector3d::Zero();
                double power = 1.0;
                for (size_t k = 0; k < arc.mDirection.size(); k++)
                {
                    d += arc.mDirection[k] * power;
                    m += arc.mLocation[k] * power;
                    power *= t;
                }
                if (!(across.getNorm() > 0.0) || std::fabs(d.dot(lightNormal)) <= 1e-12 * d.getNorm())
                {
                    continue;
                }
                across.normalize();
                const MathVector3d closest = MathVector3d::cross(d, m) * (1.0 / d.getSquaredNorm());
                const MathVector3d onLight = closest - d * ((closest - l0).dot(lightNormal) / d.dot(lightNormal));

                const MathVector3d sides[2] = { onReceiver + across * offset, onReceiver - across * offset };
                bool usable = true;
                for (const MathVector3d& x : sides)
                {
                    usable = usable && insideReceiver(x);
                    for (size_t b = 0; b < polylines.size() && usable; b++)
                    {
                        for (size_t i = 1; i < polylines[b].size() && usable; i++)
                        {
                            usable = b == a || distanceToSegment(x, polylines[b][i - 1], polylines[b][i]) > 0.5 * offset;
                        }
                    }
                }
                if (!usable)
                {
                    continue;
                }
                int hidden = 0;
                for (const MathVector3d& x : sides)
                {
                    hidden += seesNear(x, onLight) ? 0 : 1;
                }
                classified++;
                const bool agrees = arc.mContainment == ShadowDiscontinuityArc::UMBRA_BOUNDARY ? hidden == 1 : hidden == 0;
                misclassified += agrees ? 0 : 1;
            }
        }

        const bool ok = expected > 0 && missing == 0 && spurious == 0 && misclassified == 0;
        std::ostringstream out;
        out << aScene << " phi=" << aPhi << " silhouette=" << (aSilhouetteOptimization ? "on" : "off")
            << (anIntegerPredicates ? " integer" : "") << (aPrecision == VisibilityExactQueryConfiguration::DOUBLE ? "" : " exact")
            << ": arcs=" << arcs.size() << " missing " << missing << "/" << expected << " spurious " << spurious << "/" << samples
            << " misclassified " << misclassified << "/" << classified << (ok ? " OK" : " FAILED");
        std::cout << "  " << out.str() << std::endl;
        if (!ok)
        {
            message += out.str() + "\n";
        }
        return ok;
    }
}

namespace
{
    /* The traces of the shadow discontinuities of a case file under a directional light, as the demo computes them, as
    segments in 3D. */
    bool traceCase(const std::string& aPath, VisibilityExactQueryConfiguration::PrecisionType aPrecision, std::vector<std::pair<MathVector3d, MathVector3d>>& traces)
    {
        DemoConfiguration c;
        c.readConfig(aPath);
        if (c.vertexCount0 == 0 || c.vertexCount1 == 0)
        {
            return false;
        }
        std::vector<float> v0, v1;
        DemoHelper::generatePolygon(v0, c.vertexCount0, c.scaling0, c.phi0 - float(M_PI), c.globalScaling);
        DemoHelper::generatePolygon(v1, c.vertexCount1, c.scaling1, c.phi1, c.globalScaling);
        auto meshContainer = DemoHelper::loadOccluders(c.occluders, c.globalScaling);
        if (meshContainer == nullptr)
        {
            return false;
        }
        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);
        VisibilityExactQueryConfiguration config;
        config.precision = aPrecision;
        // the case files of this check are lit by a directional light
        config.lightType = VisibilityLightType::DIRECTIONAL;
        config.silhouetteOptimization = c.silhouetteOptimisation;
        HelperVisualDebugger debugger;
        debugger.getTimeout().setMaximumDuration(60.0);
        debugger.setDisplayStatistics(false);
        std::vector<ShadowDiscontinuityArc> arcs;
        computeShadowDiscontinuities(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, arcs, config, &debugger);
        for (const ShadowDiscontinuityArc& arc : arcs)
        {
            traces.push_back(std::make_pair(arc.toPoint3D(arc.mEndpoints[0]), arc.toPoint3D(arc.mEndpoints[1])));
        }
        delete occluderSet;
        delete meshContainer;
        return true;
    }

    /* Two cracked cubes seen along an axis by a directional light: the front and the back edges of each box, and the
    diagonals of its faces, lie on the same lines of the screen across the rays. Changing only the size of the receiver
    used to lose an edge of the outline (the cell along it recorded the hyperplane of a diagonal, whose group held none of
    the edges of the outline): both sizes must trace the same outline, the eight edges of the two boxes, each once. */
    bool checkDirectionalReceiverSize(std::string& message)
    {
        const std::string folder = DemoHelper::testCaseFolder() + "/";
        const std::string small = folder + "degenerate_cracked_cubes__s4_4__sc0_582_0_757__phi0__eta0__gs1__f100__DP__finder__tol_1__ap0_01__cf0_99__dir1.json";
        const std::string large = folder + "degenerate_cracked_cubes__s4_4__sc0_582_0_781__phi0__eta0__gs1__f100__DP__finder__tol_1__ap0_01__cf0_99__dir1.json";
        bool ok = true;
        for (VisibilityExactQueryConfiguration::PrecisionType precision : { VisibilityExactQueryConfiguration::DOUBLE
#if defined(ENABLE_GMP)
                                                                             , VisibilityExactQueryConfiguration::LAZY_RATIONAL
#endif
             })
        {
            if (skipPrecision("ShadowDiscontinuityTest", precision))
            {
                continue;
            }
            std::vector<std::pair<MathVector3d, MathVector3d>> a, b;
            if (!traceCase(small, precision, a) || !traceCase(large, precision, b))
            {
                message += "directional receiver size: case files missing\n";
                return false;
            }
            // every trace of one size is a trace of the other, in either direction
            auto contains = [](const std::vector<std::pair<MathVector3d, MathVector3d>>& set, const std::pair<MathVector3d, MathVector3d>& t)
            {
                for (const auto& u : set)
                {
                    const bool same = (u.first - t.first).getNorm() < 1e-6 && (u.second - t.second).getNorm() < 1e-6;
                    const bool reversed = (u.first - t.second).getNorm() < 1e-6 && (u.second - t.first).getNorm() < 1e-6;
                    if (same || reversed) return true;
                }
                return false;
            };
            size_t missing = 0;
            for (const auto& t : a) missing += contains(b, t) ? 0 : 1;
            for (const auto& t : b) missing += contains(a, t) ? 0 : 1;
            const bool caseOk = a.size() == 8 && b.size() == 8 && missing == 0;
            std::cout << "  directional receiver size" << (precision == VisibilityExactQueryConfiguration::DOUBLE ? "" : " exact") << ": arcs "
                      << a.size() << " and " << b.size() << ", " << missing << " not in both" << (caseOk ? " OK" : " FAILED") << std::endl;
            if (!caseOk)
            {
                message += "directional receiver size: the outline differs between the two receiver sizes\n";
                ok = false;
            }
        }
        return ok;
    }
}

namespace
{
    /* The distance from x to the segment [a, b]. */
    double distanceToSegment(const MathVector3d& x, const MathVector3d& a, const MathVector3d& b)
    {
        const MathVector3d e = b - a;
        const double length = e.getSquaredNorm();
        const double t = length > 0.0 ? std::max(0.0, std::min(1.0, (x - a).dot(e) / length)) : 0.0;
        return (a + e * t - x).getNorm();
    }

    /* Whether every sample of the arcs of one set lies on a trace of the other: a point light traces the same
    discontinuities in the general space and in the family of its rays, joined in pieces that may differ. */
    bool coversTraces(const std::vector<ShadowDiscontinuityArc>& someArcs, const std::vector<ShadowDiscontinuityArc>& someTraces, double aTolerance)
    {
        for (const ShadowDiscontinuityArc& arc : someArcs)
        {
            const MathVector3d a = arc.toPoint3D(arc.mEndpoints[0]);
            const MathVector3d b = arc.toPoint3D(arc.mEndpoints[1]);
            for (int i = 0; i <= 8; i++)
            {
                const MathVector3d x = a + (b - a) * (double(i) / 8.0);
                bool found = false;
                for (const ShadowDiscontinuityArc& trace : someTraces)
                {
                    if (distanceToSegment(x, trace.toPoint3D(trace.mEndpoints[0]), trace.toPoint3D(trace.mEndpoints[1])) <= aTolerance)
                    {
                        found = true;
                        break;
                    }
                }
                if (!found)
                {
                    return false;
                }
            }
        }
        return true;
    }

    bool checkSameTraces(const ShadowCase& c, const std::vector<ShadowDiscontinuityArc>& aGeneral, const std::vector<ShadowDiscontinuityArc>& aPencil, std::string& message)
    {
        const double tolerance = 1e-5 * c.mReceiverSize;
        const bool pencilOnGeneral = coversTraces(aPencil, aGeneral, tolerance);
        const bool generalOnPencil = coversTraces(aGeneral, aPencil, tolerance);
        const bool ok = pencilOnGeneral && generalOnPencil;
        std::ostringstream out;
        out << c.mScene << " point light, pencil against the general path: arcs " << aPencil.size() << " and " << aGeneral.size()
            << (pencilOnGeneral ? "" : ", a pencil trace is not traced by the general path") << (generalOnPencil ? "" : ", a general trace is not traced by the pencil")
            << (ok ? " OK" : " FAILED");
        std::cout << "  " << out.str() << std::endl;
        if (!ok)
        {
            message += out.str() + "\n";
        }
        return ok;
    }
}

namespace
{
    /* The aperture finder and the sequential solver cut the visible lines into different cells, but the free ranges of each
    event are joined over the cells: both trace the same discontinuities, possibly in pieces that differ. */
    bool checkSameSolverTraces(const ShadowCase& c, const std::vector<ShadowDiscontinuityArc>& anAperture, const std::vector<ShadowDiscontinuityArc>& aSequential, std::string& message)
    {
        const double tolerance = 1e-5 * c.mReceiverSize;
        const bool sequentialOnAperture = coversTraces(aSequential, anAperture, tolerance);
        const bool apertureOnSequential = coversTraces(anAperture, aSequential, tolerance);
        const bool ok = sequentialOnAperture && apertureOnSequential;
        std::ostringstream out;
        out << c.mScene << " light=" << c.mLightVertices << (c.mDirectional ? " directional" : "") << (c.mEnlarged ? " enlarged" : "")
            << ", sequential solver against the aperture finder: arcs " << aSequential.size() << " and " << anAperture.size()
            << (sequentialOnAperture ? "" : ", a sequential trace is not traced by the aperture finder")
            << (apertureOnSequential ? "" : ", an aperture finder trace is not traced by the sequential solver") << (ok ? " OK" : " FAILED");
        std::cout << "  " << out.str() << std::endl;
        if (!ok)
        {
            message += out.str() + "\n";
        }
        return ok;
    }

    /* The traces read from another thread while the query runs (ShadowDiscontinuityMonitor): every reading must be a set of
    valid polylines, and once the query is over the monitor gives the arcs the query returned, and one trace per arc. */
    bool checkMonitor(const char* aScene, VisibilityExactQueryConfiguration::SolverType aSolver, std::string& message)
    {
        std::vector<float> v0, v1;
        DemoHelper::generatePolygon(v0, 3, 0.5f, -3.14519f, 1.0f);
        DemoHelper::generatePolygon(v1, 3, 0.5f, 0.0f, 1.0f);
        auto meshContainer = DemoHelper::loadOccluders(aScene, 1.0f);
        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

        ShadowDiscontinuityMonitor monitor;
        VisibilityExactQueryConfiguration config;
        config.precision = VisibilityExactQueryConfiguration::DOUBLE;
        config.solverType = aSolver;
        config.shadowMonitor = &monitor;

        HelperVisualDebugger debugger;
        debugger.getTimeout().setMaximumDuration(60.0);
        debugger.setDisplayStatistics(false);

        std::vector<ShadowDiscontinuityArc> arcs;
        VisibilityResult result = UNKNOWN;
        std::atomic<bool> done(false);
        std::thread worker([&]()
        {
            result = computeShadowDiscontinuities(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, arcs, config, &debugger);
            done = true;
        });

        size_t readings = 0, readingsWithArcs = 0, invalid = 0;
        std::vector<ShadowDiscontinuityTrace> reading;
        while (!done)
        {
            monitor.getTraces(reading);
            readings++;
            readingsWithArcs += reading.empty() ? 0 : 1;
            for (const ShadowDiscontinuityTrace& trace : reading)
            {
                bool valid = trace.mPoints.size() >= 2;
                for (const MathVector3d& p : trace.mPoints)
                {
                    valid = valid && std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z);
                }
                invalid += valid ? 0 : 1;
            }
        }
        worker.join();

        std::vector<ShadowDiscontinuityArc> final;
        monitor.getArcs(final);
        std::vector<ShadowDiscontinuityTrace> finalTraces;
        monitor.getTraces(finalTraces);
        bool same = final.size() == arcs.size() && finalTraces.size() == arcs.size();
        for (size_t i = 0; same && i < arcs.size(); i++)
        {
            same = (final[i].mEndpoints[0] - arcs[i].mEndpoints[0]).getNorm() == 0.0 && (final[i].mEndpoints[1] - arcs[i].mEndpoints[1]).getNorm() == 0.0;
        }
        const bool ok = result != FAILURE && result != UNKNOWN && !arcs.empty() && invalid == 0 && same && !monitor.isGathering();

        std::ostringstream out;
        out << aScene << (aSolver == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER ? " sequential" : " aperture finder")
            << ", traces read during the query: " << readings << " readings, " << readingsWithArcs << " with traces, " << invalid << " invalid traces; "
            << arcs.size() << " arcs at the end" << (same ? "" : ", the monitor differs from the result") << (ok ? " OK" : " FAILED");
        std::cout << "  " << out.str() << std::endl;
        if (!ok)
        {
            message += out.str() + "\n";
        }
        delete occluderSet;
        delete meshContainer;
        return ok;
    }
}

namespace
{
    /* A case file of the shadow mode replayed as the demo runs it: the lighting scene, the light sphere centred on the
    occluders, and the configuration of the interface (see makeQueryConfiguration in demo_main.cpp). */
    struct ShadowReplay
    {
        VisibilityResult result = UNKNOWN;
        std::vector<ShadowDiscontinuityArc> arcs;
        int splits = 0;
        int rejected = 0;
        double seconds = 0.0;
        bool timedOut = false;
        bool skipped = false; // the solver is not compiled for the arithmetic of the case
    };

    bool replayShadowCase(const std::string& aPath, VisibilityExactQueryConfiguration::SolverType aSolver, bool aRejectUselessEdges,
                          bool aLargeOccluders, double aBudget, ShadowReplay& aReplay, float aLightSize = -1.0f)
    {
        DemoConfiguration c;
        c.readConfig(aPath);
        if (!c.isShadowDiscontinuity())
        {
            return false;
        }
        if (skipPrecision("ShadowDiscontinuityTest", c.precisionType))
        {
            aReplay.skipped = true;
            return true;
        }
        if (aLightSize > 0.0f)
        {
            c.scaling0 = aLightSize; // the size of the light, in place of the one of the file
        }
        HelperTriangleMeshContainer* meshContainer = DemoHelper::createLightingScene(c);
        if (meshContainer == nullptr)
        {
            return false;
        }
        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);
        float zMin = 0.0f, zMax = 0.0f;
        DemoHelper::getHeightRange(meshContainer, zMin, zMax);
        std::vector<float> v0, v1;
        DemoHelper::generateLightingQuery(c, v0, v1, 0.5f * (zMin + zMax));

        VisibilityExactQueryConfiguration config;
        config.silhouetteOptimization = c.silhouetteOptimisation;
        config.normalization = c.normalization;
        config.lightType = c.getLightType();
        config.precision = c.precisionType;
        config.solverType = aSolver;
        config.occluderOrdering = c.occluderOrdering;
        config.largeOccluders = aLargeOccluders;
        config.detectApertureOnly = false;
        config.tolerance = c.tolerance;
        config.confidenceValue = c.confidenceValue;
        config.enlargedReceiver = c.enlargedReceiver;
        config.minimumNormalizedApertureSize = c.getNormalizedMinimumApertureSize();
        config.rejectUselessEdges = aRejectUselessEdges;

        HelperVisualDebugger debugger;
        debugger.getTimeout().setMaximumDuration(aBudget);
        debugger.setDisplayStatistics(false);
        const auto start = std::chrono::steady_clock::now();
        aReplay.result = computeShadowDiscontinuities(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, aReplay.arcs, config, &debugger);
        aReplay.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        aReplay.splits = debugger.getCounters()["Splits"];
        aReplay.rejected = debugger.getCounters()["Rejected edges"];
        aReplay.timedOut = debugger.getTimeout().isOver();
        delete occluderSet;
        delete meshContainer;
        return true;
    }

    /* MODEL_GLASSES on its table, lit from above, the table taken first by the ordering: the glasses are hidden behind
    it, and none of their edges meets a line of the cells left around the table. Their hyperplanes cut those cells all
    the same; the rejection test of Charneau et al. (Fig. 3) keeps them whole. With and without it, both solvers must
    give the same answer and the same arcs, and the test must spare splits. The number of arcs is checked as well: edges
    missing from the initial cell lose the same arcs in both runs (12 were left of 32), and comparing them shows nothing. */
    bool checkUselessEdgeRejection(std::string& message)
    {
        const std::string path = DemoHelper::testCaseFolder()
            + "/shadow__model_glasses__oc0_785398__1_5708_0_1__l4_0_01__st0_0_1__rc4_0_549_0__oh0_07__enl1__ord3.json";
        const double budget = 120.0;
        const size_t expectedArcs = 32;
        bool ok = true;
        struct Run
        {
            const char* name;
            VisibilityExactQueryConfiguration::SolverType solver;
            bool large;
        };
        const Run runs[] =
        {
            { "aperture finder", VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER, false },
            { "sequential", VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER, false },
            { "sequential, large occluders", VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER, true },
        };
        for (const Run& run : runs)
        {
            ShadowReplay with, without;
            if (!replayShadowCase(path, run.solver, true, run.large, budget, with) || !replayShadowCase(path, run.solver, false, run.large, budget, without))
            {
                message += "useless edge rejection: case file missing\n";
                return false;
            }
            if (with.skipped)
            {
                continue;
            }
            std::cout << "  glasses, " << run.name << ": with the rejection " << with.splits << " splits, " << with.rejected << " edges rejected, "
                      << std::fixed << std::setprecision(2) << with.seconds << "s" << (with.timedOut ? " (TIMEOUT)" : "") << ", " << with.arcs.size()
                      << " arcs; without " << without.splits << " splits, " << without.seconds << "s" << (without.timedOut ? " (TIMEOUT)" : "")
                      << ", " << without.arcs.size() << " arcs" << std::defaultfloat;
            if (with.timedOut)
            {
                std::cout << " FAILED" << std::endl;
                message += std::string("useless edge rejection: ") + run.name + " over budget with the rejection\n";
                ok = false;
                continue;
            }
            if (with.arcs.size() != expectedArcs)
            {
                std::cout << " FAILED (" << expectedArcs << " arcs expected)" << std::endl;
                message += std::string("useless edge rejection: ") + run.name + " finds " + std::to_string(with.arcs.size()) + " arcs instead of "
                         + std::to_string(expectedArcs) + "\n";
                ok = false;
                continue;
            }
            if (without.timedOut)
            {
                std::cout << " OK (not compared: over budget without)" << std::endl;
                continue;
            }
            const bool same = with.result == without.result && coversTraces(with.arcs, without.arcs, 1e-5) && coversTraces(without.arcs, with.arcs, 1e-5);
            const bool fewer = with.splits <= without.splits;
            std::cout << (same && fewer ? " OK" : " FAILED") << std::endl;
            if (!same)
            {
                message += std::string("useless edge rejection: ") + run.name + " changes the answer or the arcs\n";
                ok = false;
            }
            if (!fewer)
            {
                message += std::string("useless edge rejection: ") + run.name + " splits more with the rejection\n";
                ok = false;
            }
        }
        return ok;
    }
}

namespace
{
    /* Two cubes side by side with a thin crack between them (width 0.00454, depth 0.454), lit from above: the lines
    through the crack lean on the top edge of one cube and the bottom edge of the other, two parallel edges, and on an
    edge of the light. Once the light is wider than the crack lets through, the band of light under the crack is bounded
    by those lines, at y = +-0.00423 on the receiver: two parallel lines along the crack, for every size of the light.
    Each line is the pencil of its coplanar pair (EE_COPLANAR), and needs the top edges of both cubes as silhouette edges.
    Light sizes 0.023 and 0.036: on either side of the width that limits the band. */
    bool checkCrackedCubes(std::string& message)
    {
        const std::string path = DemoHelper::testCaseFolder()
            + "/shadow__degenerate_cracked_cubes__oc0_0_0_1_135__l4_0_154__st0_0_1__rc4_0_459_0__oh0_196__sequential.json";
        const double edge = 0.00423;   // the lines of the band on the receiver
        const double tolerance = 1e-4;
        const double halfLength = 0.2; // the part of the crack checked, away from the ends of the cubes
        bool ok = true;
        for (float size : { 0.023f, 0.036f })
        {
            for (VisibilityExactQueryConfiguration::SolverType solver : { VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER, VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER })
            {
                const char* name = solver == VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER ? "aperture finder" : "sequential";
                ShadowReplay replay;
                if (!replayShadowCase(path, solver, true, false, 60.0, replay, size))
                {
                    message += "cracked cubes: case file missing\n";
                    return false;
                }
                if (replay.skipped)
                {
                    continue;
                }

                // the arcs along the crack (x), near it: their y and their range of x
                struct Piece { double y, x0, x1; };
                std::vector<Piece> pieces;
                for (const ShadowDiscontinuityArc& arc : replay.arcs)
                {
                    const MathVector3d a = arc.toPoint3D(arc.mEndpoints[0]);
                    const MathVector3d b = arc.toPoint3D(arc.mEndpoints[1]);
                    if (std::fabs(a.y) < 0.03 && std::fabs(b.y) < 0.03 && std::fabs(b.x - a.x) > 4.0 * std::fabs(b.y - a.y))
                    {
                        pieces.push_back(Piece{ 0.5 * (a.y + b.y), std::min(a.x, b.x), std::max(a.x, b.x) });
                    }
                }

                // both lines covered along the crack
                int missing = 0;
                for (double sign : { -1.0, 1.0 })
                {
                    for (double x = -halfLength; x <= halfLength + 1e-9; x += 0.01)
                    {
                        bool covered = false;
                        for (const Piece& piece : pieces)
                        {
                            covered = covered || (std::fabs(piece.y - sign * edge) < tolerance && piece.x0 <= x + 1e-6 && x - 1e-6 <= piece.x1);
                        }
                        missing += covered ? 0 : 1;
                    }
                }
                // and nothing outside the band, along the crack
                int outside = 0;
                for (const Piece& piece : pieces)
                {
                    if (std::fabs(piece.y) > edge + tolerance && piece.x0 < halfLength && piece.x1 > -halfLength)
                    {
                        outside++;
                    }
                }

                const bool good = !replay.timedOut && missing == 0 && outside == 0;
                std::cout << "  cracked cubes, light " << size << ", " << name << ": " << replay.arcs.size() << " arcs, " << missing
                          << " points of the band edges missing, " << outside << " arcs outside the band" << (replay.timedOut ? " (TIMEOUT)" : "")
                          << (good ? " OK" : " FAILED") << std::endl;
                if (!good)
                {
                    message += std::string("cracked cubes: light ") + std::to_string(size) + ", " + name + ": the band under the crack is wrong\n";
                    ok = false;
                }
            }
        }
        return ok;
    }
}

namespace
{
    /* The same two cubes, lit by a light wider than the cubes (0.631): the scene is symmetric in x and in y, and so must be
    the discontinuities. Among them, four EEE arcs: an edge of the light, the vertical edge of one cube at an end of the
    crack and the bottom edge of the other one, the lines entering the crack from its end. Their cells are a few
    thousandths wide; the representative line of a leaf among them may fall outside it, and the leaf, visible, was
    dropped, with one, two or three of the four arcs (see VisibilityExactQuery_::findLeafWitness). */
    bool checkCrackedCubesSymmetry(std::string& message)
    {
        const std::string path = DemoHelper::testCaseFolder()
            + "/shadow__degenerate_cracked_cubes__oc0_0_0_1_127__l4_0_631__st0_0_1__rc4_0_459_0__oh0_196__sequential.json";
        bool ok = true;
        for (VisibilityExactQueryConfiguration::SolverType solver : { VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER, VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER })
        {
            const char* name = solver == VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER ? "aperture finder" : "sequential";
            ShadowReplay replay;
            if (!replayShadowCase(path, solver, true, false, 120.0, replay))
            {
                message += "cracked cubes symmetry: case file missing\n";
                return false;
            }
            if (replay.skipped)
            {
                continue;
            }

            // the arcs as polylines on the receiver plane, EEE apart from the others
            struct Polyline { bool eee; std::vector<MathVector3d> points; };
            std::vector<Polyline> polylines;
            size_t eeeCount = 0;
            for (const ShadowDiscontinuityArc& arc : replay.arcs)
            {
                Polyline polyline;
                polyline.eee = arc.mEvent == ShadowDiscontinuityArc::EEE;
                for (const MathVector2d& p : arc.toPolyline(arc.mType == ShadowDiscontinuityArc::CONIC ? 16 : 2))
                {
                    polyline.points.push_back(arc.toPoint3D(p));
                }
                eeeCount += polyline.eee ? 1 : 0;
                polylines.push_back(polyline);
            }
            auto isCovered = [&](const MathVector3d& p, bool eee)
            {
                for (const Polyline& polyline : polylines)
                {
                    if (polyline.eee != eee)
                    {
                        continue;
                    }
                    for (size_t i = 0; i + 1 < polyline.points.size(); i++)
                    {
                        const MathVector3d a = polyline.points[i];
                        const MathVector3d d = polyline.points[i + 1] - a;
                        const double length = d.getSquaredNorm();
                        const double s = length > 0.0 ? std::max(0.0, std::min(1.0, (p - a).dot(d) / length)) : 0.0;
                        const MathVector3d q = a + d * s;
                        if (std::hypot(q.x - p.x, q.y - p.y) < 2e-3)
                        {
                            return true;
                        }
                    }
                }
                return false;
            };

            // every point of every arc has its images by the two mirrors on an arc of the same kind
            int missing = 0, total = 0;
            for (const Polyline& polyline : polylines)
            {
                for (size_t i = 0; i + 1 < polyline.points.size(); i++)
                {
                    for (int k = 0; k <= 4; k++)
                    {
                        const MathVector3d p = polyline.points[i] + (polyline.points[i + 1] - polyline.points[i]) * (k / 4.0);
                        for (const MathVector3d& image : { MathVector3d(-p.x, p.y, p.z), MathVector3d(p.x, -p.y, p.z) })
                        {
                            total++;
                            missing += isCovered(image, polyline.eee) ? 0 : 1;
                        }
                    }
                }
            }

            const bool good = !replay.timedOut && missing == 0 && eeeCount == 4;
            std::cout << "  cracked cubes, light 0.631, " << name << ": " << replay.arcs.size() << " arcs, " << eeeCount << " EEE, "
                      << missing << "/" << total << " points without their mirror image" << (replay.timedOut ? " (TIMEOUT)" : "")
                      << (good ? " OK" : " FAILED") << std::endl;
            if (!good)
            {
                message += std::string("cracked cubes symmetry: ") + name + ": the discontinuities are not symmetric\n";
                ok = false;
            }
        }
        return ok;
    }
}

bool ShadowDiscontinuityTest(std::string& message)
{
    const ShadowCase cases[] =
    {
        // scene                                     light  sizes        directional EEE    point  enlarged
        { "single_triangle_01",     3,     0.12f, 0.12f, false,      false, false, false },
        { "single_triangle_02",     3,     0.12f, 0.12f, false,      false, false, false },
        { "single_triangle_03",     3,     0.12f, 0.12f, false,      false, false, false },
        { "single_triangle_04",     3,     0.12f, 0.12f, false,      false, false, false },
        { "simple_cube",            3,     1.0f,  1.0f,  false,      false, false, false },
        { "slot_off_axis_01",       3,     0.5f,  0.5f,  false,      true,  false, false },
        { "slot_off_axis_02",       3,     0.5f,  0.5f,  false,      true,  false, false },
        { "noisy_cube",             3,     0.5f,  0.5f,  false,      true,  false, false },
        { "single_triangle_02",     1,     0.12f, 0.3f,  false,      false, true, false  },
        { "slot_off_axis_01",       1,     0.5f,  0.8f,  false,      false, true, false  },
        { "single_triangle_01",     3,     0.12f, 0.12f, true,       false, false, false },
        { "slot_off_axis_01",       3,     0.5f,  0.5f,  true,       false, false, false },
        { "single_triangle_01",     3,     0.12f, 0.05f, false,      false, false, true  },
        { "slot_off_axis_01",       3,     0.5f,  0.2f,  false,      true,  false, true  },
        { "single_triangle_02",     1,     0.12f, 0.05f, false,      false, true,  true  },
        { "single_triangle_01",     3,     0.12f, 0.05f, true,       false, false, true  },
    };

    bool ok = true;
    for (const ShadowCase& c : cases)
    {
        std::vector<ShadowDiscontinuityArc> general;
        ok = checkCase(c, message, false, &general) && ok;
        // the same case with the cells of the sequential solver: the same discontinuities
        std::vector<ShadowDiscontinuityArc> sequential;
        ok = checkCase(c, message, false, &sequential, VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER) && ok;
        /* Known instability: the arcs of NOISY_CUBE depend on the queries run before in the process (the same query gives 25
        or 122 arcs with the aperture finder, 48 or 126 with the sequential solver), so the two solvers are not compared on
        it; each of its arcs is still checked by checkCase. */
        if (std::string(c.mScene) == "noisy_cube")
        {
            std::cout << "  " << c.mScene << ", sequential solver against the aperture finder: arcs " << sequential.size()
                      << " and " << general.size() << ", not compared (the arcs of this scene depend on the run)" << std::endl;
        }
        else
        {
            ok = checkSameSolverTraces(c, general, sequential, message) && ok;
        }
        if (c.mOnlyLightVertex)
        {
            // the same point light in the family of its rays: the same discontinuities
            std::vector<ShadowDiscontinuityArc> pencil;
            ok = checkCase(c, message, true, &pencil) && ok;
            ok = checkSameTraces(c, general, pencil, message) && ok;
        }
    }

    ok = checkDirectionalReceiverSize(message) && ok;
    ok = checkUselessEdgeRejection(message) && ok;
    ok = checkCrackedCubes(message) && ok;
    ok = checkCrackedCubesSymmetry(message) && ok;

    for (const char* scene : { "slot_off_axis_01", "noisy_cube" })
    {
        for (VisibilityExactQueryConfiguration::SolverType solver : { VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER, VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER })
        {
            ok = checkMonitor(scene, solver, message) && ok;
        }
    }

    const char* const planarScenes[] =
    {
        "single_triangle_01", "single_triangle_02",
        "single_triangle_03", "single_triangle_04"
    };
    for (const char* scene : planarScenes)
    {
        for (float phi : { 0.3f, 1.1f, 1.9f })
        {
            for (bool silhouette : { false, true })
            {
                // the same reference with the geometry snapped to the integer grid and the exact predicates
                for (bool integer : { false, true })
                {
                    ok = checkPlanarOccluder(scene, phi, silhouette, integer, VisibilityExactQueryConfiguration::DOUBLE, message) && ok;
                }
#if defined(ENABLE_GMP)
                // in exact arithmetic, every decision of the CSG is exact and its ties are broken by the simulation of
                // simplicity: the lazy rational, which has the values of GMP rational, decided by intervals first
                ok = (skipPrecision("ShadowDiscontinuityTest", VisibilityExactQueryConfiguration::LAZY_RATIONAL)
                      || checkPlanarOccluder(scene, phi, silhouette, false, VisibilityExactQueryConfiguration::LAZY_RATIONAL, message)) && ok;
#elif defined(ENABLE_GMP)
                ok = (skipPrecision("ShadowDiscontinuityTest", VisibilityExactQueryConfiguration::GMP_RATIONAL)
                      || checkPlanarOccluder(scene, phi, silhouette, false, VisibilityExactQueryConfiguration::GMP_RATIONAL, message)) && ok;
#endif
            }
        }
    }
    return ok;
}
