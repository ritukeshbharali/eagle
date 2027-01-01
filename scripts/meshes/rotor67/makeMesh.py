#!/usr/bin/env python3
"""Structured Hex20 mesh of one blade of NASA Rotor 67, a transonic fan rotor
with 22 blades (design speed 16043 rpm).

The surfaces are splines through the coordinates of NASA TP-2879, Table I
(sections.csv). The blade runs from the hub to the running tip, at 1.016 mm
from the casing. The edge circles (radius 0.2 to 0.5 mm) are replaced by
flat faces, and there is no fillet at the hub.

Coordinates (mm): z is the rotation axis, x = r cos(theta) points along the
blade and y = r sin(theta).

Usage:  python3 makeMesh.py [--chord 8] [--span 10] [--thick 1]
                            [--out problem.mesh]

Writes the element group DomainElems, and the node groups RootNodes (the hub
section), TipLE and TipTE (corner nodes at the tip on the leading and trailing
edge, on surface 2).
"""

import argparse
import math
import os
import textwrap

GAP = 1.016    # tip clearance (mm)


def spline(x, y):
    """Cubic spline through the points (x, y) with the not-a-knot condition."""

    n = len(x)
    h = [x[i + 1] - x[i] for i in range(n - 1)]
    a = [[0.0] * n for _ in range(n)]
    b = [0.0] * n

    a[0][0], a[0][1], a[0][2] = h[1], -(h[0] + h[1]), h[0]
    a[-1][-3], a[-1][-2], a[-1][-1] = h[-1], -(h[-2] + h[-1]), h[-2]

    for i in range(1, n - 1):
        a[i][i - 1] = h[i - 1]
        a[i][i]     = 2.0 * (h[i - 1] + h[i])
        a[i][i + 1] = h[i]
        b[i] = 6.0 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1])

    for i in range(n):
        p = max(range(i, n), key=lambda j: abs(a[j][i]))
        a[i], a[p], b[i], b[p] = a[p], a[i], b[p], b[i]
        for j in range(i + 1, n):
            f = a[j][i] / a[i][i]
            if f:
                b[j] -= f * b[i]
                for k in range(i, n):
                    a[j][k] -= f * a[i][k]

    m = [0.0] * n
    for i in reversed(range(n)):
        m[i] = (b[i] - sum(a[i][k] * m[k] for k in range(i + 1, n))) / a[i][i]

    def value(t):
        i = 0
        while i < n - 2 and t > x[i + 1]:
            i += 1
        p, q = x[i + 1] - t, t - x[i]
        return ((m[i] * p ** 3 + m[i + 1] * q ** 3) / (6.0 * h[i])
                + (y[i] / h[i] - m[i] * h[i] / 6.0) * p
                + (y[i + 1] / h[i] - m[i + 1] * h[i] / 6.0) * q)

    return value


def readSections():
    """The table as t[quantity][section][point]; quantities z, r, th1, th2 in
    mm and rad."""

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "sections.csv")
    rows = [line.split(",") for line in open(path)
            if line[0] != "#" and line[0] != "s"]
    t = [[[0.0] * 35 for _ in range(14)] for _ in range(4)]

    for row in rows:
        for q in range(4):
            scale = 10.0 if q < 2 else 1.0
            t[q][int(row[0]) - 1][int(row[1]) - 1] = scale * float(row[2 + q])

    return t


def blade(nc, ns):
    """Function of (i, j), in half elements along the chord and the span, that
    returns z, r, th1 and th2."""

    t = readSections()

    # Along the span: a spline per point of the sections. The parameter s is
    # the radius of the section, from 0 at the hub to 1 at the running tip.

    lines = []

    for k in range(35):
        r = t[1]
        s = [r[a][k] for a in range(14)]
        slope = ((r[13][min(k + 1, 34)] - r[13][max(k - 1, 0)])
                 / (t[0][13][min(k + 1, 34)] - t[0][13][max(k - 1, 0)]))
        tip = s[13] - GAP * math.sqrt(1.0 + slope ** 2)
        cols = [spline(s, [t[q][a][k] for a in range(14)]) for q in range(4)]
        lines.append([[f(s[0] + (tip - s[0]) * j / (2.0 * ns)) for f in cols]
                      for j in range(2 * ns + 1)])

    # Along the chord: a spline per station

    u = [k / 34.0 for k in range(35)]
    grid = []

    for j in range(2 * ns + 1):
        cols = [spline(u, [lines[k][j][q] for k in range(35)])
                for q in range(4)]
        grid.append([[f(i / (2.0 * nc)) for f in cols]
                     for i in range(2 * nc + 1)])

    return lambda i, j: grid[j][i]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--chord", type=int, default=8,  help="elements along the chord")
    p.add_argument("--span",  type=int, default=10, help="elements along the span")
    p.add_argument("--thick", type=int, default=1,  help="elements in the thickness")
    p.add_argument("--out",   default="problem.mesh")
    args = p.parse_args()

    nc, ns, nt = args.chord, args.span, args.thick
    at    = blade(nc, ns)
    ids   = {}
    nodes = []

    for j in range(2 * ns + 1):
        for i in range(2 * nc + 1):
            for k in range(2 * nt + 1):
                if i % 2 + j % 2 + k % 2 > 1:
                    continue              # Hex20 has corner and edge nodes only

                z, r, th1, th2 = at(i, j)
                th = th2 + (th1 - th2) * k / (2.0 * nt)

                ids[i, j, k] = len(nodes) + 1
                nodes.append((r * math.cos(th), r * math.sin(th), z))

    # Order of jive: around the lower face (corner, edge, corner, ...), the
    # four edges in between, and around the upper face

    ring = [(0, 0), (1, 0), (2, 0), (2, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
    node = ([(a, b, 0) for a, b in ring]
            + [(a, b, 1) for a, b in ring[::2]]
            + [(a, b, 2) for a, b in ring])

    # (chord, thickness, span) or the reverse, so that the volume is positive

    def volume(order):
        x = [nodes[ids[order(*v)] - 1] for v in ((0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2))]
        a, b, c = [[x[m][d] - x[0][d] for d in range(3)] for m in (1, 2, 3)]
        return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))

    order = lambda a, b, c: (a, c, b)
    if volume(order) < 0.0:
        order = lambda a, b, c: (b, c, a)

    elems = []

    for j in range(ns):
        for i in range(nc):
            for k in range(nt):
                e = []
                for v in node:
                    a, b, c = order(*v)
                    e.append(ids[2 * i + a, 2 * j + b, 2 * k + c])
                elems.append(e)

    root = [n for (i, j, k), n in ids.items() if j == 0]

    with open(args.out, "w") as f:
        f.write("<!-- NASA Rotor 67, one blade (Hex20). Made by\n"
                "     scripts/meshes/rotor67/makeMesh.py, with %d x %d x %d elements\n"
                "     (chord, span, thickness) -->\n\n<Nodes>\n" % (nc, ns, nt))
        for n, x in enumerate(nodes, 1):
            f.write("%d %.8g %.8g %.8g;\n" % ((n,) + x))
        f.write("</Nodes>\n\n<Elements>\n")
        for n, e in enumerate(elems, 1):
            f.write("%d %s;\n" % (n, " ".join(map(str, e))))
        f.write("</Elements>\n")
        for kind, name, group in (
                ("Element", "DomainElems", range(1, len(elems) + 1)),
                ("Node", "RootNodes", root),
                ("Node", "TipLE", [ids[0, 2 * ns, 0]]),
                ("Node", "TipTE", [ids[2 * nc, 2 * ns, 0]])):
            text = textwrap.fill(", ".join(map(str, group)), 76)
            f.write("\n<%sGroup name=%s>\n{\n%s\n}\n</%sGroup>\n"
                    % (kind, name, text, kind))

    print("%d nodes, %d elements" % (len(nodes), len(elems)))


main()
