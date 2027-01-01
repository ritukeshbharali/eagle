#!/usr/bin/env python3
"""Sector of a blisk (disc and blades in one piece), based on the high-pressure
turbine of the NASA/Pratt & Whitney Energy Efficient Engine (E3): one of 54
blades on a sector of the disc. Geometry and mesh (Tet10) with gmsh.

Blade: NASA CR-165608 (1984), Appendix A (sections.csv): sections at the root,
the mean radius and the tip, with a parabola through the three along the span.
It is solid; the real blade is hollow, for the cooling air.

Disc: the symmetric profile of P. Wehrel et al., Knowledge-based turbine disk
modeling, ICAS 2024-0272, Table 6 and Figure 13.

Between the rim of the disc and the blade the real turbine has the roots of the
blades, in slots of the disc. Here it is a solid ring, with a fillet at the
blade. The hub is a cylinder; in the report it is slightly conical.

Coordinates (mm): z is the rotation axis and points downstream, with z = 0 at
the middle of the disc; x is radial. The blade is wider than the pitch at the
hub, so the sector faces follow its camber line.

Usage:  python3 e3blisk.py [--disc 12] [--blade 4] [--fillet 2] [--out problem]

Needs the Python module of gmsh, and ../gmsh2jive (run `make` there). With the
gmsh of Homebrew: PYTHONPATH=/opt/homebrew/lib python3 e3blisk.py

Writes <out>.msh and <out>.mesh, with the element groups DomainElems,
BladeElems and DiscElems; the node groups LowerNodes and UpperNodes (sector
faces), FrontNodes (front face of the hub), BoreNode (at y = 0 on the bore) and
TipNode (leading edge). Writes also ties.data, with one
tie per pair of nodes on the sector faces, which keep the pairs on one process
in a parallel run; mount.data, which lets the nodes on the front face move only
along the radius (and the axis); and temps.data, with the nodal temperatures `cold' and `hot'.
"""

import argparse
import math
import os
import subprocess

import gmsh

BLADES = 54
INCH   = 25.4
HUB    = 13.678 * INCH      # radius of the root and the tip section
TIP    = 16.149 * INCH
PITCH  = 2.0 * math.pi / BLADES

# Half of the disc profile: (r, z)

RIM   = 41.0
BORE  = 73.0
DISC  = [(BORE, 60.0), (127.0, 60.0), (180.5, 20.4), (281.6, 12.7),
         (281.6, 0.5 * RIM), (HUB, 0.5 * RIM)]

# Takeoff temperatures (degrees Celsius) against the radius. Disc: ICAS paper,
# Figure 10, on a bore at 500 degrees (NASA CR-165608, Figure 6.4-2). Blade: 954
# at mid-span (report, Section 5.3.1), the rest is an estimate.

HOT = [(73.0, 500.0), (95.0, 515.0), (114.0, 525.0), (135.0, 540.0),
       (165.0, 550.0), (188.0, 550.0), (207.0, 538.0), (232.0, 521.0),
       (259.0, 535.0), (277.0, 557.0), (291.0, 555.0), (HUB, 700.0),
       (HUB + 16.0, 880.0), (0.5 * (HUB + TIP), 954.0), (TIP - 20.0, 965.0),
       (TIP, 920.0)]
COLD = 20.0

HERE = os.path.dirname(os.path.abspath(__file__))
occ  = gmsh.model.occ


def linear(table, x):
    if x <= table[0][0]:
        return table[0][1]
    for (a, u), (b, v) in zip(table, table[1:]):
        if x <= b:
            return u + (v - u) * (x - a) / (b - a)
    return table[-1][1]


def readSections():
    """Three sections (r, [(z, ys, yp)]), in mm."""

    t = {}
    for line in open(os.path.join(HERE, "sections.csv")):
        if line[0] != "#" and not line.startswith("section"):
            v = line.split(",")
            r, x, ys, yp = (INCH * float(u) for u in v[1:])
            t.setdefault(r, []).append((x, ys, yp))

    chord = t[min(t)][-1][0]
    return [(r, [(x - 0.5 * chord, a, b) for x, a, b in t[r]]) for r in sorted(t)]


def sectionAt(t, r):
    """Parabola along the span."""

    (a, p), (b, q), (c, s) = t
    u = (r - b) * (r - c) / ((a - b) * (a - c))
    v = (r - a) * (r - c) / ((b - a) * (b - c))
    w = (r - a) * (r - b) / ((c - a) * (c - b))
    return [tuple(u * x + v * y + w * z for x, y, z in zip(*k))
            for k in zip(p, q, s)]


def widen(loop, d):
    """Move the points (z, y) of a closed clockwise loop outwards by d."""

    out = []
    for i, (z, y) in enumerate(loop):
        (a, b), (c, e) = loop[i - 1], loop[(i + 1) % len(loop)]
        n = math.hypot(c - a, e - b)
        out.append((z - d * (e - b) / n, y + d * (c - a) / n))
    return out


def sectorLine(root):
    """Angle of the middle of the sector against z: the camber line of the
    root, smoothed."""

    camber = [(z, math.atan2(0.5 * (a + b), HUB)) for z, a, b in root]
    width  = 3.0
    line   = []
    for i in range(-35, 36):
        z = 2.0 * i
        w = [(math.exp(-0.5 * (0.5 * j / width) ** 2), z + 0.5 * j)
             for j in range(-24, 25)]
        line.append((z, sum(u * linear(camber, x) for u, x in w)
                     / sum(u for u, x in w)))
    return line


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--disc",   type=float, default=12.0, help="element size in the disc")
    p.add_argument("--blade",  type=float, default=4.0,  help="element size in the blade")
    p.add_argument("--fillet", type=float, default=2.0,  help="size of the fillet at the hub")
    p.add_argument("--out",    default="problem",        help="name of the files")
    args = p.parse_args()

    gmsh.initialize(["gmsh"], readConfigFiles=False)
    gmsh.option.setNumber("General.Verbosity", 2)
    gmsh.model.add("e3blisk")

    sections = readSections()
    line     = sectorLine(sections[0][1])
    turn     = line[0][1]           # the front part is turned to y = 0

    # Blade: through sections on cylinders, except the first and the last, which
    # are outside the blisk and must be plane. The fillet is a widening of the
    # lowest sections.

    def flare(h):
        return args.fillet * max(0.0, 1.0 - max(h, 0.0) / (1.5 * args.fillet)) ** 2 \
               if args.fillet > 0.0 else 0.0

    steps  = [0.25, 0.5, 1.0, 1.5, 2.5] if args.fillet > 0.0 else []
    span   = TIP - HUB
    levels = ([-8.0, -3.0, 0.0] + [args.fillet * f for f in steps]
              + [span * f for f in (0.2, 0.35, 0.5, 0.65, 0.8, 0.95)] + [span + 4.0])
    wires  = []
    for h in levels:
        plane = h in (levels[0], levels[-1])
        s     = sectionAt(sections, HUB + h)
        xy    = [(z, a) for z, a, b in s] + [(z, b) for z, a, b in s[-2:0:-1]]
        xy    = widen(xy, flare(h))
        pts   = [occ.addPoint(HUB + h if plane else math.sqrt((HUB + h) ** 2 - y * y), y, z)
                 for z, y in xy]
        k     = 25                  # start on the smooth suction side
        pts   = pts[k:] + pts[:k]
        wires.append(occ.addWire([occ.addSpline(pts + pts[:1])]))
    blade = occ.addThruSections(wires, makeSolid=True)
    blade = [e for e in blade if e[0] == 3]
    tip   = occ.addCylinder(0, 0, -50, 0, 0, 100, TIP)
    blade = occ.intersect(blade, [(3, tip)])[0]

    # Disc: cut by the two sector faces out of a wider one

    wide  = 1.5 * PITCH + max(abs(a - b) for _, a in line for _, b in line)
    prof  = DISC + [(r, -z) for r, z in reversed(DISC)]
    pts   = [occ.addPoint(r, 0, z) for r, z in prof]
    loop  = occ.addCurveLoop([occ.addLine(pts[i], pts[(i + 1) % len(pts)])
                              for i in range(len(pts))])
    face  = occ.addPlaneSurface([loop])
    middle = 0.5 * (min(a for _, a in line) + max(a for _, a in line))
    occ.rotate([(2, face)], 0, 0, 0, 0, 0, 1, middle - wide)
    disc  = [e for e in occ.revolve([(2, face)], 0, 0, 0, 0, 0, 1, 2.0 * wide)
             if e[0] == 3]

    edges = []
    for r in (60.0, 360.0):
        pts = [occ.addPoint(r * math.cos(a - 0.5 * PITCH),
                            r * math.sin(a - 0.5 * PITCH), z) for z, a in line]
        edges.append(occ.addWire([occ.addBSpline(pts)]))   # equal knots: radial
    lower = [e for e in occ.addThruSections(edges, makeSolid=False, makeRuled=True)
             if e[0] == 2]
    upper = occ.copy(lower)
    occ.rotate(upper, 0, 0, 0, 0, 0, 1, PITCH)

    def angle(x, y, z):             # from the middle of the sector
        return math.atan2(y, x) - linear(line, z)

    parts = [e for e in occ.fragment(disc, lower + upper)[0] if e[0] == 3]
    keep  = []
    for e in parts:
        x, y, z = occ.getCenterOfMass(*e)
        if abs(math.atan2(y, x) - middle) < 0.5 * PITCH:
            keep.append(e)
    if len(parts) != 3 or len(keep) != 1:
        raise SystemExit("could not cut the sector out of the disc")
    occ.remove([e for e in occ.getEntities(3) if e not in keep + blade], recursive=True)
    occ.remove(occ.getEntities(2), recursive=True)
    disc  = keep

    # Cut the blade at the hub

    hub   = occ.addCylinder(0, 0, -50, 0, 0, 100, HUB)
    blade = occ.cut(blade, [(3, hub)])[0]

    # A line on the bore at y = 0, for a node at its front end

    occ.rotate(blade + disc, 0, 0, 0, 0, 0, 1, -turn)
    if len(blade) != 1:
        raise SystemExit("could not make the blade")
    a, b  = occ.addPoint(BORE, 0, -60), occ.addPoint(BORE, 0, -30)
    hold  = occ.addLine(a, b)
    parts = occ.fragment(blade + disc, [(1, hold)])[1]
    blade, disc = parts[0], parts[1]
    occ.synchronize()

    if len(blade) != 1 or len(disc) != 1:
        raise SystemExit("could not join the blade and the disc")

    # Sector faces: the mesh of the upper is a copy of that of the lower

    sides = {-1: [], 1: []}
    for _, tag in gmsh.model.getBoundary(disc, oriented=False):
        lo, hi = gmsh.model.getParametrizationBounds(2, tag)
        x = gmsh.model.getValue(2, tag, [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])])
        d = angle(*x) + turn
        if abs(abs(d) - 0.5 * PITCH) < 5.0e-3:
            sides[1 if d > 0 else -1].append(tag)
    if len(sides[1]) != len(sides[-1]) or not sides[1]:
        raise SystemExit("could not find the sector faces")

    c, s = math.cos(PITCH), math.sin(PITCH)
    gmsh.model.mesh.setPeriodic(2, sides[1], sides[-1],
                                [c, -s, 0, 0, s, c, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1])

    # Groups

    front = []
    for _, tag in gmsh.model.getBoundary(disc, oriented=False):
        b = gmsh.model.getBoundingBox(2, tag)
        if max(abs(b[2] + 60.0), abs(b[5] + 60.0)) < 1.0e-3:
            front.append(tag)

    group = {}
    for dim, tags, name in (
            (3, [blade[0][1], disc[0][1]], "Domain"), (3, [blade[0][1]], "Blade"),
            (3, [disc[0][1]], "Disc"), (2, sides[-1], "Lower"), (2, sides[1], "Upper"),
            (2, front, "Front")):
        if not tags:
            raise SystemExit("group %s is empty" % name)
        group[name] = gmsh.model.addPhysicalGroup(dim, tags, name=name)

    # Mesh

    def size(dim, tag, x, y, z, lc):
        r = math.hypot(x, y)
        if r >= HUB - 2.0:
            return min(lc, args.blade)
        return min(lc, args.disc, args.blade + 0.25 * (HUB - r))

    gmsh.model.mesh.setSizeCallback(size)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 1)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 6)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 1.0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", args.disc)
    gmsh.option.setNumber("Mesh.Optimize", 1)
    gmsh.option.setNumber("Mesh.ElementOrder", 2)
    gmsh.option.setNumber("Mesh.HighOrderOptimize", 0)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.model.mesh.generate(3)

    # Pairs of nodes on the sector faces, by the periodicity of the mesh

    mate = {}
    for f in sides[1]:
        _, up, low, _ = gmsh.model.mesh.getPeriodicNodes(2, f, True)
        for m, n in zip(up, low):
            mate[int(m)], mate[int(n)] = int(n), int(m)

    # Edges of bad elements (along small radii) are made straight

    bad = 0.1
    for _ in range(10):
        tags, conn = [v[0] for v in gmsh.model.mesh.getElements(3)[1:]]
        qual  = gmsh.model.mesh.getElementQualities(tags, "minSJ")
        worst = [i for i, q in enumerate(qual) if q < bad]
        if not worst:
            break
        for i in worst:
            e = [int(t) for t in conn[10 * i:10 * i + 10]]
            for m, (a, b) in enumerate(((0, 1), (1, 2), (2, 0), (3, 0), (3, 2), (3, 1))):
                x = [gmsh.model.mesh.getNode(t)[0] for t in (e[a], e[b])]
                gmsh.model.mesh.setNode(e[4 + m], [0.5 * (u + v) for u, v in zip(*x)], [])
                if e[4 + m] in mate:
                    x = [gmsh.model.mesh.getNode(mate[t])[0] for t in (e[a], e[b])]
                    gmsh.model.mesh.setNode(mate[e[4 + m]], [0.5 * (u + v) for u, v in zip(*x)], [])
        bad *= 0.8
    else:
        raise SystemExit("the mesh has bad elements")

    # The constraints need an exact match: put the upper nodes in place

    pairs = []
    for f in sides[1]:
        _, up, low, _ = gmsh.model.mesh.getPeriodicNodes(2, f, True)
        pairs += [(int(m), int(n)) for m, n in zip(up, low)]
    pairs = sorted(set(pairs))

    count = len(gmsh.model.mesh.getNodesForPhysicalGroup(2, group["Upper"])[0])
    if len(pairs) != count or len({n for m, n in pairs}) != count:
        raise SystemExit("the sector faces do not match")
    for m, n in pairs:
        x, y, z = gmsh.model.mesh.getNode(n)[0]
        q       = (c * x - s * y, s * x + c * y, z)
        if math.dist(gmsh.model.mesh.getNode(m)[0], q) > 0.01:
            raise SystemExit("the sector faces do not match")
        gmsh.model.mesh.setNode(m, q, [])

    qual = gmsh.model.mesh.getElementQualities(tags, "minSJ")

    # Single nodes, and temperatures

    n, x, _ = gmsh.model.mesh.getNodes()
    used    = set(int(t) for t in gmsh.model.mesh.getElements(3)[2][0])
    points  = {int(t): x[3 * m:3 * m + 3] for m, t in enumerate(n) if int(t) in used}
    skin    = [t for t, q in points.items() if math.hypot(q[0], q[1]) > TIP - 1.0e-3]
    tipNode = min(skin, key=lambda t: points[t][2])      # leading edge
    bore    = min(points, key=lambda t: math.dist(points[t], (BORE, 0.0, -60.0)))
    volume  = [sum(gmsh.model.mesh.getElementQualities(
                   gmsh.model.mesh.getElements(3, v[0][1])[1][0], "volume"))
               for v in (blade, disc)]

    upper   = set(m for m, n in pairs)
    face    = [int(t) for t in gmsh.model.mesh.getNodesForPhysicalGroup(2, group["Front"])[0]]

    gmsh.write(args.out + ".msh")
    gmsh.finalize()

    subprocess.run([os.path.join(HERE, "..", "gmsh2jive", "gmsh2jive"),
                    "--file", args.out + ".msh", "--meshDim", "3"], check=True)

    with open(args.out + ".mesh", "a") as f:
        for name, t in (("TipNode", tipNode), ("BoreNode", bore)):
            f.write("<NodeGroup name=%s>\n{%d}\n</NodeGroup>\n\n" % (name, t))

    folder = os.path.dirname(args.out)

    with open(os.path.join(folder, "ties.data"), "w") as f:
        f.write("<NodeConstraints>\n")
        for m, n in sorted(pairs):
            f.write("  ux[%d] = ux[%d];\n" % (m, n))
        f.write("</NodeConstraints>\n")

    with open(os.path.join(folder, "mount.data"), "w") as f:
        f.write("<NodeConstraints>\n")
        for t in sorted(set(face) - upper):         # upper: by the cyclic symmetry
            f.write("  uy[%d] = %.10g * ux[%d];\n" % (t, points[t][1] / points[t][0], t))
        f.write("</NodeConstraints>\n")

    with open(os.path.join(folder, "temps.data"), "w") as f:
        f.write("<!-- Nodal temperatures, in degrees Celsius -->\n\n"
                "<NodeTable name=\"cold\">\n  <Section columns=\"temp\">\n"
                "    all %g;\n  </Section>\n</NodeTable>\n\n"
                "<NodeTable name=\"hot\">\n  <Section columns=\"temp\">\n" % COLD)
        for t, q in sorted(points.items()):
            f.write("    %d %.1f;\n" % (t, linear(HOT, math.hypot(q[0], q[1]))))
        f.write("  </Section>\n</NodeTable>\n")

    print("%d nodes, %d elements, %d pairs of nodes; smallest scaled Jacobian %.3f\n"
          "volume of the blade %.6g, of the disc %.6g mm^3"
          % (len(points), len(tags), len(pairs), min(qual), volume[0], volume[1]))


main()
