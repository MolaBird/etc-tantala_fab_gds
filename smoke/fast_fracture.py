"""Parallel pre-fracturing for gdstk libraries.

gdstk's write_gds fractures every polygon with > max_points vertices, single-threaded.
Nanobeams with ~1500-point elliptical holes become 60k+ vertex polygons, and that
fracture dominates runtime. Here we do the exact same fracture call
(Polygon.fracture(max_points, precision=lib.precision)) in a process pool, so the
written file is byte-identical (apart from timestamps) to a plain write_gds.
"""
import os
from multiprocessing import Pool

import gdstk


def _fracture_one(args):
    points, max_points, precision = args
    return [p.points for p in gdstk.Polygon(points).fracture(max_points=max_points, precision=precision)]


def write_gds_parallel(lib, outfile, max_points=199, processes=None, timestamp=None):
    precision = lib.precision          # what write_gds passes to fracture internally
    for cell in lib.cells:
        polys = cell.polygons
        big = [i for i, p in enumerate(polys) if len(p.points) > max_points]
        if not big:
            continue
        # biggest first -> better load balancing
        order = sorted(big, key=lambda i: -len(polys[i].points))
        jobs = [(polys[i].points, max_points, precision) for i in order]
        with Pool(processes or os.cpu_count()) as pool:
            results = pool.map(_fracture_one, jobs, chunksize=1)
        pieces = dict(zip(order, results))

        new_polys = []
        for i, p in enumerate(polys):
            if i in pieces:
                new_polys.extend(gdstk.Polygon(pts, layer=p.layer, datatype=p.datatype)
                                 for pts in pieces[i])
            else:
                new_polys.append(p)
        cell.remove(*polys)
        cell.add(*new_polys)
    kw = {} if timestamp is None else {"timestamp": timestamp}
    lib.write_gds(outfile, max_points=max_points, **kw)
