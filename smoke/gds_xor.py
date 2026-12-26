"""Geometric diff of baseline vs. sliced GDS.

Beam polygons (where the two files are fractured differently) are XOR'ed device by
device on the 1 nm file grid; every other polygon must match vertex-for-vertex.
"""
import sys, runpy, gdstk, numpy as np
from collections import Counter

g = runpy.run_path('baseline.py', run_name='notmain')
for k in ('init_pos_of_units', 'init_pos_of_nanobeams'):
    g[k]()
g = g['init_pos_of_units'].__globals__
boxes = []
for i, j, k, n in g['_iter_devices']():
    if k == 0: continue
    xc, yc = g['PosOfUnits'][i, j]; yb = g['RelPosYOfDevices'][k] + yc
    L, W = g['NANOBEAM_L'], g['NANOBEAM_W']
    boxes.append((xc - L/2, yb - W/2, xc + L/2, yb + W/2))
boxes = np.array(boxes); eps = 1e-3

def split(fp):
    polys = gdstk.read_gds(fp).top_level()[0].polygons
    bb = np.array([np.r_[p.bounding_box()[0], p.bounding_box()[1]] for p in polys])
    owner = np.full(len(polys), -1)
    for d, (x0, y0, x1, y1) in enumerate(boxes):
        m = (polys and (bb[:, 0] >= x0-eps) & (bb[:, 1] >= y0-eps) & (bb[:, 2] <= x1+eps) & (bb[:, 3] <= y1+eps)
             & np.array([p.layer == 0 for p in polys]))
        owner[m] = d
    per_dev = [[polys[t] for t in np.nonzero(owner == d)[0]] for d in range(len(boxes))]
    rest = Counter((p.layer, p.datatype, np.round(p.points, 4).tobytes()) for t, p in enumerate(polys) if owner[t] < 0)
    return per_dev, rest, len(polys)

A, ra, na = split(sys.argv[1]); B, rb, nb = split(sys.argv[2])
print(f"polygons: {na} vs {nb}")
print("non-beam polygons identical:", ra == rb, f"({sum(ra.values())} polygons)")
worst_t, tot_x, worst_da = 0.0, 0.0, 0.0
for a, b in zip(A, B):
    x = gdstk.boolean(a, b, "xor", precision=1e-3)
    tot_x += sum(p.area() for p in x)
    worst_t = max([worst_t] + [2*p.area()/p.perimeter() for p in x])
    worst_da = max(worst_da, abs(sum(p.area() for p in a) - sum(p.area() for p in b)))
print(f"devices compared: {len(A)}")
print(f"total XOR area: {tot_x:.3e} um^2, thickest XOR sliver: {worst_t*1e3:.4f} nm, "
      f"worst per-device area diff: {worst_da:.3e} um^2")
