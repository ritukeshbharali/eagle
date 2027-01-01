#!/usr/bin/env python3
"""Sector of NASA Rotor 67, a transonic fan rotor with 22 blades (design speed
16043 rpm): one blade on a sector of a disc. Geometry and mesh (Hex20) with
gmsh.

Blade: the surfaces are B-splines through the coordinates of NASA TP-2879
(1989), Table I (sections.csv), from the hub to the running tip, at 1.016 mm
from the casing. The edge circles (radius 0.2 to 0.5 mm) are replaced by flat
faces, and the fillet at the hub (radius 1.78 mm) is left out.

Disc: the report does not give it. Here it is a plain ring, from the hub down
to a bore with a radius of 50 mm, that extends 5 mm before and after the
blade. The sector faces follow the camber line of the blade root and are equal
up to a rotation of 360/22 degrees, and so are their meshes.

Coordinates (mm): z is the rotation axis, x = r cos(theta) points along the
blade and y = r sin(theta).

Usage:  python3 rotor67.py [--chord 10] [--span 12] [--thick 1] [--side 3]
                           [--ends 1] [--radial 4] [--out problem]

Needs the Python module of gmsh, and ../gmsh2jive (run `make` there). With the
gmsh of Homebrew: PYTHONPATH=/opt/homebrew/lib python3 rotor67.py

Writes <out>.msh and <out>.mesh, with the element groups DomainElems,
BladeElems and DiscElems, and the node groups of the same names, BoreNodes,
LowerNodes and UpperNodes (sector faces), and TipNode (leading edge at the tip,
on surface 2). Writes ties.data, with one tie per pair of nodes on the sector
faces, which keep the pairs on one process in a parallel run.
"""

import argparse
import math
import os
import subprocess

import gmsh

GAP    = 1.016    # tip clearance
BLADES = 22
BORE   = 50.0     # radius of the bore
OVER   = 5.0      # length of the disc before and after the blade

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# Splines
# ---------------------------------------------------------------------------


def solve(a, rhs):
    """Solve a x = b for each b, a list of vectors (Gauss elimination)."""

    n = len(a)
    a = [row[:] for row in a]
    x = [[list(p) for p in b] for b in rhs]

    for i in range(n):
        p = max(range(i, n), key=lambda j: abs(a[j][i]))
        a[i], a[p] = a[p], a[i]
        for b in x:
            b[i], b[p] = b[p], b[i]
        for j in range(n):
            f = a[j][i] / a[i][i] if j != i else 0.0
            if f:
                a[j] = [u - f * v for u, v in zip(a[j], a[i])]
                for b in x:
                    b[j] = [u - f * v for u, v in zip(b[j], b[i])]

    return [[[u / a[i][i] for u in b[i]] for i in range(n)] for b in x]


class Spline:
    """Cubic B-splines through n points at equal steps of the parameter."""

    cache = {}

    def __init__(self, n):
        u = [i / (n - 1.0) for i in range(n)]

        # The knots are averages of the parameters (de Boor)

        inner      = [sum(u[i:i + 3]) / 3.0 for i in range(1, n - 3)]
        self.knots = [0.0] + inner + [1.0]
        self.mults = [4] + [1] * len(inner) + [4]
        full       = [0.0] * 4 + inner + [1.0] * 4
        self.a     = [self.basis(full, n, t) for t in u]

    @staticmethod
    def basis(k, n, t):
        if t >= 1.0:
            return [0.0] * (n - 1) + [1.0]
        b = [1.0 if k[i] <= t < k[i + 1] else 0.0 for i in range(len(k) - 1)]
        for d in range(1, 4):
            c = []
            for i in range(len(b) - 1):
                v = 0.0
                if k[i + d] > k[i]:
                    v += (t - k[i]) / (k[i + d] - k[i]) * b[i]
                if k[i + d + 1] > k[i + 1]:
                    v += (k[i + d + 1] - t) / (k[i + d + 1] - k[i + 1]) * b[i + 1]
                c.append(v)
            b = c
        return b

    @classmethod
    def get(cls, n):
        if n not in cls.cache:
            cls.cache[n] = cls(n)
        return cls.cache[n]

    def poles(self, rows):
        """Control points of the splines through the points of each row."""
        return solve(self.a, rows)


def transpose(rows):
    return [list(c) for c in zip(*rows)]


def evaluate(points, t):
    """Value at t of the spline through the points."""

    s    = Spline.get(len(points))
    full = [k for k, m in zip(s.knots, s.mults) for _ in range(m)]
    b    = s.basis(full, len(points), t)
    p    = s.poles([points])[0]
    return [sum(w * q[d] for w, q in zip(b, p)) for d in range(len(p[0]))]


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------


def readSections():
    """t[section][point] = (z, r, th1, th2), in mm and rad."""

    t = [[None] * 35 for _ in range(14)]

    for line in open(os.path.join(HERE, "sections.csv")):
        if line[0] not in "#s":
            v = line.split(",")
            z, r, th1, th2 = map(float, v[2:])
            t[int(v[0]) - 1][int(v[1]) - 1] = (10.0 * z, 10.0 * r, th1, th2)

    # Move the last section from the casing to the running tip

    tip = []

    for k in range(35):
        column = [t[a][k] for a in range(14)]
        p, q   = t[13][max(k - 1, 0)], t[13][min(k + 1, 34)]
        slope  = (q[1] - p[1]) / (q[0] - p[0])
        r      = column[13][1] - GAP * math.sqrt(1.0 + slope ** 2)
        lo, hi = 0.5, 1.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if evaluate(column, mid)[1] < r:
                lo = mid
            else:
                hi = mid
        tip.append(tuple(evaluate(column, lo)))

    t[13] = tip
    return t


class Sector:
    """The geometry, made of blocks with six faces. A vertex is (i, j, k):

      i = 0..3  front face, leading edge, trailing edge, back face
      j = 0..2  bore, hub, tip
      k = 0..3  lower sector face, surface 2, surface 1, upper sector face

    A block has the name of its first vertex; the blade is (1, 1, 1). A grid
    parameter is (n, f, m): the fraction f between n and n + 1, point m.
    """

    COUNT = {0: (5, 35, 5), 1: (5, 14), 2: (5, 5, 5)}

    def __init__(self):
        self.t        = readSections()
        self.points   = {}    # tag of each vertex
        self.curves   = {}    # (first vertex, axis)
        self.surfaces = {}    # (first vertex, axis, axis)

    def sample(self, axis, lo):
        n = self.COUNT[axis][lo]
        return [(lo, m / (n - 1.0), m) for m in range(n)]

    def hub(self, i):
        """z, r, th1 and th2 of the hub, also before and after the blade."""

        lo, f, m = i
        s        = self.t[0]

        if lo == 1:
            return s[m]

        a, b = (s[0], s[1]) if lo == 0 else (s[34], s[33])
        d    = OVER * (f - 1.0 if lo == 0 else f)
        r    = a[1] + d * (b[1] - a[1]) / (b[0] - a[0])
        return (a[0] + d, r, a[2], a[3])

    def position(self, i, j, k):
        if j[0] == 1:                           # blade
            z, r, th1, th2 = self.t[j[2]][i[2]]
        else:
            z, r, th1, th2 = self.hub(i)
            r = BORE + (r - BORE) * j[1]

        mid  = 0.5 * (th1 + th2)
        half = math.pi / BLADES
        th   = (mid - half, th2, th1, mid + half)
        th   = th[k[0]] + (th[k[0] + 1] - th[k[0]]) * k[1]

        return (r * math.cos(th), r * math.sin(th), z)

    # Grid parameters of the vertices

    ENDS = (((0, 0.0, 0), (1, 0.0, 0), (1, 1.0, 34), (2, 1.0, 4)),
            ((0, 0.0, 0), (0, 1.0, 4), (1, 1.0, 13)),
            ((0, 0.0, 0), (1, 0.0, 0), (1, 1.0, 4), (2, 1.0, 4)))

    def at(self, v, varied={}):
        return self.position(*[varied.get(axis, self.ENDS[axis][v[axis]])
                               for axis in range(3)])

    def surface(self, v, a, b):
        key = (v, a, b)
        if key not in self.surfaces:
            pts   = [[self.at(v, {a: p, b: q}) for p in self.sample(a, v[a])]
                     for q in self.sample(b, v[b])]
            su    = Spline.get(len(pts[0]))
            sv    = Spline.get(len(pts))
            poles = transpose(sv.poles(transpose(su.poles(pts))))
            tags  = [gmsh.model.occ.addPoint(*p) for row in poles for p in row]
            self.surfaces[key] = gmsh.model.occ.addBSplineSurface(
                tags, len(pts[0]), degreeU=3, degreeV=3,
                knotsU=su.knots, knotsV=sv.knots,
                multiplicitiesU=su.mults, multiplicitiesV=sv.mults)
            gmsh.model.occ.remove([(0, t) for t in tags])
        return self.surfaces[key]

    def faces(self, v):
        """The keys of the six faces of a block, given its first vertex."""

        keys = []
        for a, b, c in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
            keys += [(v, a, b), (tuple(x + (d == c) for d, x in enumerate(v)), a, b)]
        return keys

    def build(self, blocks):
        """Make the blocks, and return their volumes."""

        for v in blocks:
            for key in self.faces(v):
                self.surface(*key)

        # The surfaces have the same edges: merge these

        keys   = list(self.surfaces)
        parts  = gmsh.model.occ.fragment([(2, self.surfaces[k]) for k in keys], [])[1]
        if any(len(p) != 1 for p in parts):
            raise SystemExit("the surfaces of the blocks do not match")
        self.surfaces = {k: p[0][1] for k, p in zip(keys, parts)}

        volumes = [gmsh.model.occ.addVolume([gmsh.model.occ.addSurfaceLoop(
                       [self.surfaces[k] for k in self.faces(v)])]) for v in blocks]
        gmsh.model.occ.synchronize()

        # Find the points and the curves

        for _, tag in gmsh.model.getEntities(0):
            x = gmsh.model.getValue(0, tag, [])
            v = min(self.vertices(blocks), key=lambda v: math.dist(self.at(v), x))
            if v in self.points or math.dist(self.at(v), x) > 1.0e-5:
                raise SystemExit("the surfaces of the blocks do not match")
            self.points[v] = tag

        name = {t: v for v, t in self.points.items()}

        for _, tag in gmsh.model.getEntities(1):
            v, w = sorted(name[t] for _, t in gmsh.model.getBoundary([(1, tag)], oriented=False))
            axis = [m for m in range(3) if v[m] != w[m]]
            if len(axis) != 1 or (v, axis[0]) in self.curves:
                raise SystemExit("the surfaces of the blocks do not match")
            self.curves[v, axis[0]] = tag

        return volumes

    def vertices(self, blocks):
        return {(i + a, j + b, k + c) for i, j, k in blocks
                for a in (0, 1) for b in (0, 1) for c in (0, 1)}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--chord",  type=int, default=10, help="elements along the chord")
    p.add_argument("--span",   type=int, default=12, help="elements along the span")
    p.add_argument("--thick",  type=int, default=1,  help="elements in the thickness")
    p.add_argument("--side",   type=int, default=3,  help="elements beside the blade")
    p.add_argument("--ends",   type=int, default=1,  help="elements before and after it")
    p.add_argument("--radial", type=int, default=4,  help="elements from bore to hub")
    p.add_argument("--out",    default="problem",    help="name of the files")
    args = p.parse_args()

    gmsh.initialize(["gmsh"], readConfigFiles=False)
    gmsh.option.setNumber("General.Verbosity", 2)
    gmsh.model.add("rotor67")

    s       = Sector()
    volumes = s.build([(1, 1, 1)] + [(i, 0, k) for i in range(3) for k in range(3)])
    blade   = volumes[0]
    disc    = volumes[1:]
    tip     = s.points[1, 2, 1]

    # Structured mesh of 20-node hexahedra

    count = {0: (args.ends, args.chord, args.ends), 1: (args.radial, args.span),
             2: (args.side, args.thick, args.side)}

    for (v, axis), tag in s.curves.items():
        gmsh.model.mesh.setTransfiniteCurve(tag, count[axis][v[axis]] + 1)
    for tag in s.surfaces.values():
        gmsh.model.mesh.setTransfiniteSurface(tag)
        gmsh.model.mesh.setRecombine(2, tag)
    for tag in disc + [blade]:
        gmsh.model.mesh.setTransfiniteVolume(tag)

    pick = lambda f: [t for (v, a, b), t in s.surfaces.items() if f(v, a, b)]

    for dim, tags, name in (
            (3, disc + [blade], "Domain"), (3, [blade], "Blade"), (3, disc, "Disc"),
            (2, pick(lambda v, a, b: (a, b) == (0, 2) and v[1] == 0), "Bore"),
            (2, pick(lambda v, a, b: (a, b) == (0, 1) and v[2] == 0), "Lower"),
            (2, pick(lambda v, a, b: (a, b) == (0, 1) and v[2] == 3), "Upper")):
        gmsh.model.addPhysicalGroup(dim, tags, name=name)

    gmsh.option.setNumber("Mesh.ElementOrder", 2)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.model.mesh.generate(3)

    tags = gmsh.model.mesh.getElements(3)[1][0]
    qual = gmsh.model.mesh.getElementQualities(tags, "minDetJac")
    if min(qual) <= 0.0:
        raise SystemExit("the mesh has inverted elements")

    # Pairs of nodes on the sector faces, and the node at the tip

    def nodes(k):
        found = {}
        for f in pick(lambda v, a, b: (a, b) == (0, 1) and v[2] == k):
            n, x, _ = gmsh.model.mesh.getNodes(2, f, includeBoundary=True)
            found.update((int(t), x[3 * m:3 * m + 3]) for m, t in enumerate(n))
        return found

    lower, upper = nodes(0), nodes(3)
    c, d  = math.cos(2.0 * math.pi / BLADES), math.sin(2.0 * math.pi / BLADES)
    pairs = []

    for n, (x, y, z) in lower.items():
        q = (c * x - d * y, d * x + c * y, z)
        m = min(upper, key=lambda t: math.dist(upper[t], q))
        if math.dist(upper[m], q) > 1.0e-6:
            raise SystemExit("the sector faces do not match")
        pairs.append((m, n))

    if len(set(m for m, n in pairs)) != len(upper):
        raise SystemExit("the sector faces do not match")

    tipNode = int(gmsh.model.mesh.getNodes(0, tip)[0][0])
    volume  = [sum(gmsh.model.occ.getMass(3, t) for t in v) for v in ([blade], disc)]

    gmsh.write(args.out + ".msh")
    gmsh.finalize()

    subprocess.run([os.path.join(HERE, "..", "gmsh2jive", "gmsh2jive"),
                    "--file", args.out + ".msh", "--meshDim", "3"], check=True)

    with open(args.out + ".mesh", "a") as f:
        f.write("<NodeGroup name=TipNode>\n{%d}\n</NodeGroup>\n" % tipNode)

    with open(os.path.join(os.path.dirname(args.out), "ties.data"), "w") as f:
        f.write("<NodeConstraints>\n")
        for m, n in sorted(pairs):
            f.write("  ux[%d] = ux[%d];\n" % (m, n))
        f.write("</NodeConstraints>\n")

    print("%d elements, %d pairs of nodes, smallest Jacobian %.3g\n"
          "volume of the blade %.6g, of the disc %.6g mm^3"
          % (len(tags), len(pairs), min(qual), volume[0], volume[1]))


main()
