#!/usr/bin/env python3
"""Measure how far the fibres of Sample3 move sideways along z (decision point D).

The mean along z averages each voxel with the 8 slices above and below it.
That is harmless only if the fibres stay in place over such a column. This
script measures the sideways shift of the fibre pattern between slice z and
slice z + dz, for dz = 4 ... 128, in small patches spread over the rod and
the scan:

- a patch of PATCH x PATCH voxels (about 3 x 3 fibres) of the raw slice z
  is compared with patches of slice z + dz shifted by up to SEARCH voxels
  in x and y; the shift with the highest normalised cross-correlation is
  refined to a fraction of a voxel by a parabola through its neighbours;
- patches sit at RADII from the rod axis (run/region/sample3_region.txt),
  ANGLES around it, at the slices FIRST_SLICES. The patch moves with the
  rod axis, so the tilt of the rod is part of the shift.

Writes run/drift/fibre_drift.csv (one line per patch and dz) and prints, per
dz, the median, 95th percentile and largest shift, and the peak correlation.

Usage (from the repository root):
    python run/fibre_drift.py

Needs only the Python standard library; reads data/RAW/Sample3 (local).
"""

import array
import csv
import glob
import math
import os
import statistics
import sys

REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
RAW = "data/RAW/Sample3"
REGION = "run/region/sample3_region.txt"
OUT = "run/drift/fibre_drift.csv"

PATCH = 40
SEARCH = 6
DZ = [4, 8, 16, 32, 64, 128]
RADII = [400, 550, 700, 850]
ANGLES = [k * 45 for k in range(8)]
FIRST_SLICES = [300, 650, 1000, 1350, 1700]


def open_scan(folder):
    vgis = glob.glob(os.path.join(REPO_ROOT, folder, "*.vgi"))
    with open(vgis[0], encoding="latin-1") as f:
        for line in f:
            key, _, value = line.partition("=")
            if key.strip().lower() == "size":
                return os.path.splitext(vgis[0])[0] + ".vol", tuple(int(v) for v in value.split())
    raise RuntimeError(f"{vgis[0]}: no size")


def rod_axis(path):
    with open(os.path.join(REPO_ROOT, path)) as f:
        for line in f:
            key, _, value = line.partition("=")
            if key.strip() == "rod axis":
                return [float(v) for v in value.split()]
    raise RuntimeError(f"{path}: no rod axis")


def read_box(f, size, z, x0, y0, n):
    w, h, _ = size
    rows = []
    for y in range(y0, y0 + n):
        f.seek(((z * h + y) * w + x0) * 2)
        a = array.array("H")
        a.frombytes(f.read(n * 2))
        if sys.byteorder != "little":
            a.byteswap()
        rows.append([float(v) for v in a])
    return rows


def shift(a, b):
    """Shift (dx, dy) of the PATCH x PATCH centre of `a` found in `b` (both
    (PATCH + 2 SEARCH)^2 boxes), and the peak normalised cross-correlation."""
    s, n = SEARCH, PATCH
    ref = [a[y][s:s + n] for y in range(s, s + n)]
    m = sum(map(sum, ref)) / (n * n)
    ref = [[v - m for v in row] for row in ref]
    ref_norm = math.sqrt(sum(v * v for row in ref for v in row))
    score = {}
    for dy in range(-s, s + 1):
        rows = b[s + dy:s + dy + n]
        for dx in range(-s, s + 1):
            cand = [row[s + dx:s + dx + n] for row in rows]
            cm = sum(map(sum, cand)) / (n * n)
            num = 0.0
            sq = 0.0
            for rr, cr in zip(ref, cand):
                for p, q in zip(rr, cr):
                    q -= cm
                    num += p * q
                    sq += q * q
            score[(dx, dy)] = num / (ref_norm * math.sqrt(sq))
    (bx, by), best = max(score.items(), key=lambda kv: kv[1])

    def vertex(lo, mid, hi):
        d = lo - 2 * mid + hi
        return 0.0 if d >= 0 else 0.5 * (lo - hi) / d

    fx = vertex(score[(bx - 1, by)], best, score[(bx + 1, by)]) if abs(bx) < s else 0.0
    fy = vertex(score[(bx, by - 1)], best, score[(bx, by + 1)]) if abs(by) < s else 0.0
    return bx + fx, by + fy, best, abs(bx) == s or abs(by) == s


def main():
    vol, size = open_scan(RAW)
    x0, y0, ax, ay = rod_axis(REGION)
    os.makedirs(os.path.join(REPO_ROOT, os.path.dirname(OUT)), exist_ok=True)
    rows = []
    box = PATCH + 2 * SEARCH
    with open(vol, "rb") as f:
        for z in FIRST_SLICES:
            for r in RADII:
                for angle in ANGLES:
                    t = math.radians(angle)
                    cx = x0 + ax * z + r * math.cos(t)
                    cy = y0 + ay * z + r * math.sin(t)
                    bx0 = int(round(cx)) - box // 2
                    by0 = int(round(cy)) - box // 2
                    a = read_box(f, size, z, bx0, by0, box)
                    for dz in DZ:
                        b = read_box(f, size, z + dz, bx0, by0, box)
                        dx, dy, peak, edge = shift(a, b)
                        rows.append({"slice": z, "radius": r, "angle": angle, "dz": dz,
                                     "dx": round(dx, 3), "dy": round(dy, 3),
                                     "shift": round(math.hypot(dx, dy), 3),
                                     "rod_tilt_shift": round(math.hypot(ax * dz, ay * dz), 3),
                                     "correlation": round(peak, 4), "at_search_limit": int(edge)})
            print(f"slice {z} done", file=sys.stderr)
    with open(os.path.join(REPO_ROOT, OUT), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    print(f"{len(rows) // len(DZ)} patches of {PATCH} x {PATCH} voxels; shifts in voxels")
    print("   dz  median    95 %     max  rod tilt  median corr  at limit")
    for dz in DZ:
        sel = [r for r in rows if r["dz"] == dz]
        s = sorted(r["shift"] for r in sel)
        p95 = s[min(len(s) - 1, int(0.95 * len(s)))]
        print(f"{dz:5d}  {statistics.median(s):6.2f}  {p95:6.2f}  {s[-1]:6.2f}  {sel[0]['rod_tilt_shift']:8.2f}"
              f"  {statistics.median(r['correlation'] for r in sel):11.3f}  {sum(r['at_search_limit'] for r in sel):8d}")
    print(f"Table: {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
