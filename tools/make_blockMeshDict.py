#!/usr/bin/env python3
"""
Generate a structured O-grid blockMeshDict for 2D flow past a circular cylinder.

Topology: a 3x3 grid of rectangular blocks fills the outer domain; the centre
cell is replaced by 4 "ring" blocks forming an O-grid wrapped around the
cylinder. Block winding (for positive cell volumes) and boundary patches are
worked out from geometry, so the mesh is consistent by construction.

Run:  python3 make_blockMeshDict.py > ../system/blockMeshDict
"""
import math

# ----------------------------------------------------------------------------
# Geometry & resolution knobs  (D = cylinder diameter = 1, U_inlet = 1)
# ----------------------------------------------------------------------------
R   = 0.5          # cylinder radius  -> diameter D = 1
B   = 1.0          # half-size of inner square that surrounds the cylinder
XMIN, XMAX = -10.0, 30.0   # domain: 10D upstream, 30D wake
YMIN, YMAX = -10.0, 10.0   # 10D each side  (blockage ratio D/H = 5%)
ZB,  ZF    = -0.5, 0.5     # depth = 1D (single cell -> effectively 2D)

NCIRC = 30   # circumferential cells per quarter of the cylinder
NR    = 24   # radial cells across the O-grid ring
NUP   = 36   # cells from inlet to inner square (x: XMIN -> -B)
NWAKE = 110  # cells from inner square to outlet (x: +B -> XMAX)
NSIDE = 36   # cells from each far wall to inner square (y direction)

# expansion ratios (last-cell / first-cell along the block-local edge)
G_UP    = 0.4   # upstream: refine toward the cylinder
G_WAKE  = 6.0   # wake: coarsen away from the cylinder
G_BELOW = 0.4   # bottom band: refine toward the cylinder
G_ABOVE = 2.5   # top band: refine toward the cylinder

# ----------------------------------------------------------------------------
verts = []          # list of (x,y,z)
vindex = {}         # (x,y,z) rounded -> index

def vid(x, y, z):
    key = (round(x, 6), round(y, 6), round(z, 6))
    if key not in vindex:
        vindex[key] = len(verts)
        verts.append((x, y, z))
    return vindex[key]

# outer 4x4 point grid lines
xs = [XMIN, -B, B, XMAX]
ys = [YMIN, -B, B, YMAX]

# cylinder surface points at 45,135,225,315 deg (aligned with square diagonals)
ang = [45, 135, 225, 135 + 180, 315]
c = {}  # name -> (x,y)
for nm, a in (("c1", 45), ("c2", 135), ("c3", 225), ("c4", 315)):
    c[nm] = (R * math.cos(math.radians(a)), R * math.sin(math.radians(a)))

def signed_area(pts):
    s = 0.0
    for i in range(len(pts)):
        x0, y0 = pts[i]
        x1, y1 = pts[(i + 1) % len(pts)]
        s += x0 * y1 - x1 * y0
    return 0.5 * s

blocks = []   # (8 vertex ids, (n1,n2,n3), grading-string)

def add_block(p2d, na, nb, gx, gy):
    """p2d: 4 (x,y) corners around the quad; na along p0->p1, nb along p1->p2."""
    if signed_area(p2d) < 0:           # make back face CCW (positive volume)
        p2d = [p2d[0], p2d[3], p2d[2], p2d[1]]
        na, nb = nb, na
        gx, gy = gy, gx
    back  = [vid(x, y, ZB) for (x, y) in p2d]
    front = [vid(x, y, ZF) for (x, y) in p2d]
    grad = f"simpleGrading ({gx} {gy} 1)"
    blocks.append((back + front, (na, nb, 1), grad))

# ---- 8 outer rectangular blocks (3x3 grid minus the centre cell) -----------
col_nx = {0: NUP,  1: NCIRC, 2: NWAKE}
row_ny = {0: NSIDE, 1: NCIRC, 2: NSIDE}
col_gx = {0: G_UP, 1: 1, 2: G_WAKE}
row_gy = {0: G_BELOW, 1: 1, 2: G_ABOVE}
for ci in range(3):
    for cj in range(3):
        if ci == 1 and cj == 1:
            continue   # centre cell -> handled by the O-grid ring
        x0, x1 = xs[ci], xs[ci + 1]
        y0, y1 = ys[cj], ys[cj + 1]
        rect = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]  # CCW, na=x, nb=y
        add_block(rect, col_nx[ci], row_ny[cj], col_gx[ci], row_gy[cj])

# ---- 4 O-grid ring blocks (cylinder arc -> inner square edge) --------------
# each: (inner_start, inner_end, outer_end, outer_start); na=circumf, nb=radial
sq = {"s1": (B, B), "s2": (-B, B), "s3": (-B, -B), "s4": (B, -B)}
ring = [
    (c["c2"], c["c1"], sq["s1"], sq["s2"]),   # TOP
    (c["c1"], c["c4"], sq["s4"], sq["s1"]),   # RIGHT
    (c["c4"], c["c3"], sq["s3"], sq["s4"]),   # BOTTOM
    (c["c3"], c["c2"], sq["s2"], sq["s3"]),   # LEFT
]
for quad in ring:
    add_block(list(quad), NCIRC, NR, 1, 1)

# ---- arc edges on the cylinder (mid-angle interpolation points) ------------
arc_mid = {
    ("c2", "c1"): (0.0, R), ("c1", "c4"): (R, 0.0),
    ("c4", "c3"): (0.0, -R), ("c3", "c2"): (-R, 0.0),
}
edges = []
for (a, b), (mx, my) in arc_mid.items():
    for z in (ZB, ZF):
        va = vid(*c[a], z); vb = vid(*c[b], z)
        edges.append((va, vb, mx, my, z))

# ---- boundary patches from geometry ----------------------------------------
HEX_FACES = [(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4),
             (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)]
face_count = {}
face_store = {}
for vids, _, _ in blocks:
    for f in HEX_FACES:
        quad = tuple(vids[i] for i in f)
        key = frozenset(quad)
        face_count[key] = face_count.get(key, 0) + 1
        face_store[key] = quad

def classify(quad):
    pts = [verts[i] for i in quad]
    if all(abs(p[2] - ZB) < 1e-6 for p in pts) or all(abs(p[2] - ZF) < 1e-6 for p in pts):
        return "frontAndBack"
    if all(abs(p[0] - XMIN) < 1e-6 for p in pts):  return "inlet"
    if all(abs(p[0] - XMAX) < 1e-6 for p in pts):  return "outlet"
    if all(abs(p[1] - YMAX) < 1e-6 for p in pts):  return "top"
    if all(abs(p[1] - YMIN) < 1e-6 for p in pts):  return "bottom"
    if all(abs(math.hypot(p[0], p[1]) - R) < 1e-6 for p in pts): return "cylinder"
    return None

patches = {k: [] for k in ["inlet", "outlet", "top", "bottom", "cylinder", "frontAndBack"]}
for key, n in face_count.items():
    if n != 1:
        continue
    name = classify(face_store[key])
    assert name is not None, f"unclassified boundary face {face_store[key]}"
    patches[name].append(face_store[key])

# ---- emit blockMeshDict -----------------------------------------------------
def fmt_v(v):
    return f"    ({v[0]:.6f} {v[1]:.6f} {v[2]:.6f})"

out = []
out.append("""/*--------------------------------*- C++ -*----------------------------------*\\
| blockMeshDict  --  generated by tools/make_blockMeshDict.py                  |
| 2D laminar flow past a circular cylinder (D = 1, O-grid topology)           |
\\*---------------------------------------------------------------------------*/
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }

scale 1;

vertices
(""")
for v in verts:
    out.append(fmt_v(v))
out.append(");\n\nblocks\n(")
for vids, (n1, n2, n3), grad in blocks:
    vs = " ".join(str(i) for i in vids)
    out.append(f"    hex ({vs}) ({n1} {n2} {n3}) {grad}")
out.append(");\n\nedges\n(")
for va, vb, mx, my, z in edges:
    out.append(f"    arc {va} {vb} ({mx:.6f} {my:.6f} {z:.6f})")
out.append(");\n\nboundary\n(")
patch_type = {"inlet": "patch", "outlet": "patch", "top": "patch",
              "bottom": "patch", "cylinder": "wall", "frontAndBack": "empty"}
for name, faces in patches.items():
    out.append(f"    {name}\n    {{\n        type {patch_type[name]};\n        faces\n        (")
    for q in faces:
        out.append(f"            ({q[0]} {q[1]} {q[2]} {q[3]})")
    out.append("        );\n    }")
out.append(");\n\nmergePatchPairs ();\n")

print("\n".join(out))

import sys
ncells = sum(n1 * n2 * n3 for _, (n1, n2, n3), _ in blocks)
print(f"// vertices={len(verts)} blocks={len(blocks)} cells={ncells}", file=sys.stderr)
for k, f in patches.items():
    print(f"//   patch {k}: {len(f)} faces", file=sys.stderr)
