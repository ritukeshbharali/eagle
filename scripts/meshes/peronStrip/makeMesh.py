#!/usr/bin/env python3
"""Structured mesh of the soil strip on the serrated metal mold of
Lan et al. (2024), Fig. 6 (desiccation test of Peron et al., 2009).

Geometry (mm, plane strain), x along the strip, y upwards:

    y = 12           +---------------------------------------+  soil top (w = 5 %)
                     |              soil strip               |
    y =  0     ...+--+  +--+  +--+  +--+  +--+  +--+  +--+  ...  tops of the teeth
                  |  |  |  |  |  |  |  |  |  |  |  |  |  |       (soil fills the gaps)
    y = -1     ...+  +--+  +--+  +--+  +--+  +--+  +--+  +  ...
                     |              metal mold               |
    y = -4           +---------------------------------------+  fixed

The soil is 295 x 12 mm above the teeth (paper: 295 mm x 12 mm) and
fills the gaps between the teeth; the mold is 4 mm high including the
teeth (paper: 295 mm x 4 mm). The square serrations have a pitch of
2 mm (paper: "2 mm spaced square serrations"); their width and height
(1 mm each by default) are not given in the paper.

Soil and mold share the nodes on the serrated interface (perfect bond).
The paper models it as a hard contact with Coulomb friction (0.2).

Usage:  python3 makeMesh.py [--h 0.5] [--order 2] [--out problem.mesh]

Writes jive mesh data with the element groups SoilElems, MoldElems and
DomainElems, and the node groups TopNodes (soil top), BottomNodes
(mold bottom) and SoilNodes.
"""

import argparse
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h",       type=float, default=0.5,   help="element size (mm)")
    ap.add_argument("--order",   type=int,   default=2,     help="1: Quad4, 2: Quad8")
    ap.add_argument("--length",  type=float, default=295.0, help="strip length (mm)")
    ap.add_argument("--soilH",   type=float, default=12.0,  help="soil height above the teeth (mm)")
    ap.add_argument("--moldH",   type=float, default=4.0,   help="mold height incl. teeth (mm)")
    ap.add_argument("--pitch",   type=float, default=2.0,   help="tooth pitch (mm)")
    ap.add_argument("--toothW",  type=float, default=1.0,   help="tooth width (mm)")
    ap.add_argument("--toothH",  type=float, default=1.0,   help="tooth height (mm)")
    ap.add_argument("--out",     default="problem.mesh")
    a = ap.parse_args()

    h = a.h

    def ncells(length, what):
        n = round(length / h)
        if abs(n * h - length) > 1e-9 * max(1.0, length):
            sys.exit(f"{what} = {length} is not a multiple of h = {h}")
        return n

    nx      = ncells(a.length, "length")
    nBase   = ncells(a.moldH - a.toothH, "moldH - toothH")
    nTooth  = ncells(a.toothH, "toothH")
    nSoil   = ncells(a.soilH, "soilH")
    nPitch  = ncells(a.pitch, "pitch")
    nToothW = ncells(a.toothW, "toothW")
    ny      = nBase + nTooth + nSoil

    if nToothW >= nPitch:
        sys.exit("toothW must be smaller than pitch")

    y0 = -a.moldH

    # A cell (i, j) of the tooth layer is mold if it lies in a tooth.
    # The teeth are centred in each pitch, so that the strip ends sit
    # in a gap (soil) if the length is a multiple of the pitch.

    off = (nPitch - nToothW) // 2

    def is_mold(i, j):
        if j < nBase:
            return True
        if j < nBase + nTooth:
            k = i % nPitch
            return off <= k < off + nToothW
        return False

    q = a.order                     # nodes per cell edge - 1
    NX, NY = q * nx + 1, q * ny + 1

    # Node numbering: column by column (x major), small bandwidth.
    # Quad8: no node at the cell centres.

    nid = {}
    coords = []
    for I in range(NX):
        for J in range(NY):
            if q == 2 and I % 2 == 1 and J % 2 == 1:
                continue
            nid[(I, J)] = len(coords) + 1
            coords.append((I * h / q, y0 + J * h / q))

    # Elements: anticlockwise, Quad8 as corner, mid, corner, mid, ...

    elems = []
    soil, mold = [], []
    for i in range(nx):
        for j in range(ny):
            I, J = q * i, q * j
            if q == 1:
                conn = [(I, J), (I + 1, J), (I + 1, J + 1), (I, J + 1)]
            else:
                conn = [(I, J), (I + 1, J), (I + 2, J), (I + 2, J + 1),
                        (I + 2, J + 2), (I + 1, J + 2), (I, J + 2), (I, J + 1)]
            elems.append([nid[c] for c in conn])
            (mold if is_mold(i, j) else soil).append(len(elems))

    soilNodes = sorted({n for e in soil for n in elems[e - 1]})
    top    = [nid[(I, NY - 1)] for I in range(NX)]
    bottom = [nid[(I, 0)]      for I in range(NX)]

    def group(tag, name, ids):
        body = ",".join(str(k) for k in ids)
        return f'<{tag} name="{name}">\n{{{body}}}\n</{tag}>\n\n'

    with open(a.out, "w") as f:
        f.write("<Nodes>\n")
        for k, (x, y) in enumerate(coords, 1):
            f.write(f"{k} {x:.10g} {y:.10g};\n")
        f.write("</Nodes>\n\n<Elements>\n")
        for k, e in enumerate(elems, 1):
            f.write(f"{k} " + " ".join(map(str, e)) + ";\n")
        f.write("</Elements>\n\n")
        f.write(group("ElementGroup", "SoilElems",   soil))
        f.write(group("ElementGroup", "MoldElems",   mold))
        f.write(group("ElementGroup", "DomainElems", range(1, len(elems) + 1)))
        f.write(group("NodeGroup",    "TopNodes",    top))
        f.write(group("NodeGroup",    "BottomNodes", bottom))
        f.write(group("NodeGroup",    "SoilNodes",   soilNodes))

    print(f"{a.out}: {len(coords)} nodes, {len(elems)} elements "
          f"({len(soil)} soil, {len(mold)} mold), Quad{4 * q}")


if __name__ == "__main__":
    main()
