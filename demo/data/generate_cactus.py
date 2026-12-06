"""Generate demo/data/cactus.obj, the mesh of the MODEL_CACTUS scene: a saguaro.

- a trunk: a ribbed column (a star shaped cross section, RIBS crests), a dome on top, a flat base;
- two arms: the same ribbed section swept along a path that leaves the trunk sideways, bends upwards and ends in a
  dome; the start of each arm is capped inside the trunk;
- spines: thin tetrahedra standing out of the rib crests at regular steps, a few per areole.

Every part is a closed mesh with its triangles counterclockwise seen from outside (outward normals), and is written as
a group of its own (one occluder each). z is up. Run: python3 generate_cactus.py [output path]
"""

import math
import sys

RIBS = 10              # crests around a stem
RIB_DEPTH = 0.12       # the depth of the valleys between the crests, relative to the radius
SECTION = 2 * RIBS     # points of a ring: a crest and a valley per rib

TRUNK_RADIUS = 0.12
TRUNK_HEIGHT = 1.0
TRUNK_RINGS = 24
DOME_RINGS = 6

ARM_RADIUS = 0.075
SPINE_LENGTH = 0.035
SPINE_RADIUS = 0.004
SPINE_STEP = 3         # an areole every SPINE_STEP rings, on every crest


class Mesh:
    def __init__(self, name):
        self.name = name
        self.vertices = []
        self.faces = []

    def vertex(self, p):
        self.vertices.append(p)
        return len(self.vertices) - 1

    def triangle(self, a, b, c):
        self.faces.append((a, b, c))

    def quad(self, a, b, c, d):
        # a b c d counterclockwise seen from outside
        self.triangle(a, b, c)
        self.triangle(a, c, d)


def add(u, v):
    return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def sub(u, v):
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def mul(u, s):
    return (u[0] * s, u[1] * s, u[2] * s)


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def normalize(u):
    n = math.sqrt(dot(u, u))
    return mul(u, 1.0 / n)


def section_radius(k, radius):
    """The radius of point k of a ring: the crests (even k) at radius, the valleys (odd k) deeper."""
    return radius if k % 2 == 0 else radius * (1.0 - RIB_DEPTH)


def ring(center, x, y, radius):
    """The points of a ring around center in the plane of the axes x and y (counterclockwise around x cross y)."""
    points = []
    for k in range(SECTION):
        a = 2.0 * math.pi * k / SECTION
        r = section_radius(k, radius)
        points.append(add(center, add(mul(x, r * math.cos(a)), mul(y, r * math.sin(a)))))
    return points


def sweep(mesh, frames, crests=None):
    """A closed ribbed tube along frames, a list of (center, x, y, t, radius) with t the direction of the path: flat cap
    at the start, dome at the end. The crest points (center, outward direction) are added to crests."""
    rings = []
    for center, x, y, t, radius in frames:
        rings.append([mesh.vertex(p) for p in ring(center, x, y, radius)])
        if crests is not None:
            crests.append([(add(center, mul(add(mul(x, math.cos(2 * math.pi * k / SECTION)), mul(y, math.sin(2 * math.pi * k / SECTION))), radius)),
                            normalize(add(mul(x, math.cos(2 * math.pi * k / SECTION)), mul(y, math.sin(2 * math.pi * k / SECTION)))))
                           for k in range(0, SECTION, 2)])

    # the dome: rings shrinking on a quarter circle past the last frame, then the apex
    center, x, y, t, radius = frames[-1]
    for i in range(1, DOME_RINGS):
        a = 0.5 * math.pi * i / DOME_RINGS
        rings.append([mesh.vertex(p) for p in ring(add(center, mul(t, radius * math.sin(a))), x, y, radius * math.cos(a))])
    apex = mesh.vertex(add(center, mul(t, radius)))

    # the side: the rings run counterclockwise around t, so (i, k) (i, k+1) (i+1, k+1) (i+1, k) faces outwards
    for i in range(len(rings) - 1):
        for k in range(SECTION):
            k1 = (k + 1) % SECTION
            mesh.quad(rings[i][k], rings[i][k1], rings[i + 1][k1], rings[i + 1][k])
    last = rings[-1]
    for k in range(SECTION):
        mesh.triangle(last[k], last[(k + 1) % SECTION], apex)

    # the start cap, facing backwards along the path
    start = mesh.vertex(frames[0][0])
    first = rings[0]
    for k in range(SECTION):
        mesh.triangle(first[(k + 1) % SECTION], first[k], start)


def trunk_frames():
    frames = []
    for i in range(TRUNK_RINGS + 1):
        z = TRUNK_HEIGHT * i / TRUNK_RINGS
        frames.append(((0.0, 0.0, z), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), TRUNK_RADIUS))
    return frames


def arm_path(side, height, reach, rise):
    """The center line of an arm leaving the trunk at height towards side (+1 or -1 along x): out from inside the
    trunk, a quarter circle bending upwards, then straight up by rise."""
    points = []
    bend = 0.12  # the radius of the elbow
    start_x = 0.0
    out_x = reach - bend
    n = 6
    for i in range(n + 1):
        points.append((side * (start_x + (out_x - start_x) * i / n), 0.0, height))
    n = 8
    for i in range(1, n + 1):
        a = 0.5 * math.pi * i / n
        points.append((side * (out_x + bend * math.sin(a)), 0.0, height + bend * (1.0 - math.cos(a))))
    n = 10
    for i in range(1, n + 1):
        points.append((side * reach, 0.0, height + bend + rise * i / n))
    return points


def frames_along(points, radius):
    """Frames along a polyline, the x axis carried along without twist (parallel transport)."""
    frames = []
    x = None
    for i, p in enumerate(points):
        if i == 0:
            t = normalize(sub(points[1], points[0]))
        elif i == len(points) - 1:
            t = normalize(sub(points[-1], points[-2]))
        else:
            t = normalize(sub(points[i + 1], points[i - 1]))
        if x is None:
            x = (0.0, 0.0, 1.0) if abs(t[2]) < 0.9 else (1.0, 0.0, 0.0)
        x = normalize(sub(x, mul(t, dot(x, t))))
        y = cross(t, x)
        frames.append((p, x, y, t, radius))
    return frames


def spines(mesh, crests):
    """A tetrahedron standing out of every crest point of every SPINE_STEP-th ring: base on the stem, tip outwards."""
    for i, crest_ring in enumerate(crests):
        if i == 0 or i % SPINE_STEP != 0:
            continue
        for base, out in crest_ring:
            # two axes across the spine
            u = normalize(cross(out, (0.0, 0.0, 1.0) if abs(out[2]) < 0.9 else (1.0, 0.0, 0.0)))
            v = cross(out, u)
            b = [mesh.vertex(add(base, add(mul(u, SPINE_RADIUS * math.cos(a)), mul(v, SPINE_RADIUS * math.sin(a)))))
                 for a in (0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0)]
            tip = mesh.vertex(add(base, mul(out, SPINE_LENGTH)))
            # the base points run counterclockwise around out: the base faces inwards, the sides outwards
            mesh.triangle(b[0], b[2], b[1])
            for k in range(3):
                mesh.triangle(b[k], b[(k + 1) % 3], tip)


def signed_volume(mesh):
    return sum(dot(mesh.vertices[a], cross(mesh.vertices[b], mesh.vertices[c])) for a, b, c in mesh.faces) / 6.0


def main():
    output = sys.argv[1] if len(sys.argv) > 1 else "cactus.obj"

    meshes = []
    crests = []

    trunk = Mesh("trunk")
    sweep(trunk, trunk_frames(), crests)
    meshes.append(trunk)

    for name, side, height, reach, rise in (("arm_left", -1.0, 0.42, 0.34, 0.26), ("arm_right", 1.0, 0.55, 0.30, 0.20)):
        arm = Mesh(name)
        arm_crests = []
        sweep(arm, frames_along(arm_path(side, height, reach, rise), ARM_RADIUS), arm_crests)
        meshes.append(arm)
        # the spines of the part of the arm outside the trunk
        crests.extend(arm_crests[4:])

    thorns = Mesh("spines")
    spines(thorns, crests)
    meshes.append(thorns)

    for mesh in meshes:
        assert signed_volume(mesh) > 0.0, mesh.name + " is not oriented outwards"

    with open(output, "w") as f:
        f.write("# MODEL_CACTUS: a saguaro, written by generate_cactus.py\n")
        offset = 1
        for mesh in meshes:
            f.write("g %s\n" % mesh.name)
            for p in mesh.vertices:
                f.write("v %.6f %.6f %.6f\n" % p)
            for a, b, c in mesh.faces:
                f.write("f %d %d %d\n" % (a + offset, b + offset, c + offset))
            offset += len(mesh.vertices)
    print("%s: %s" % (output, ", ".join("%s %d triangles" % (m.name, len(m.faces)) for m in meshes)))


if __name__ == "__main__":
    main()
