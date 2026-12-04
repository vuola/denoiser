#!/usr/bin/env python3
"""Measure the outlines of the rod and of the bore hole along a scan.

For each slice examined, rays are cast from a first guess of the centre in
360 directions. The bore-hole edge is the first radius, going outwards, where
the mean of the next SUSTAIN voxels along the ray lies above BORE_THRESHOLD;
the rod surface is the first radius, going inwards from outside the rod,
where the mean of the next SUSTAIN voxels inwards lies above ROD_THRESHOLD.
Asking for a stretch of material, not one bright voxel, keeps noise in the
air from being taken for an edge. A circle is fitted to each set of edge
points by least squares (Kasa fit); points more than 3 times the median
deviation away are dropped once and the circle fitted again. The table gives
centre, radius, how far the kept edge points stray from the circle, and how
many points were kept.

Both axes are tilted against the z axis of the scan. A straight line is
fitted to the centres of each circle in the slices FIRST...LAST, and the
analysis region of step 4.2 is written with these axes, the median radius of
the rod, and the limits of README section 3 (exclusion radius around the
bore-hole axis, surface band, slices). `denoiser` reads that file with
--region.

Used for step 4.2 (analysis region), docs/log.md chapter 18. Works on the
mean along z (less noise than the raw scan); see README section 3.

Usage (from the repository root):
    python run/outlines.py [--scan data/filtered/Sample3_zmean_r8]
                           [--slices 150 250 375 ...] [--out run/region/outlines.csv]
                           [--region run/region/sample3_region.txt]

Needs only the Python standard library.
"""

import argparse
import array
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figures import REPO_ROOT, open_scan  # noqa: E402

BORE_GUESS = (1144.0, 1112.0)
ROD_GUESS = (1152.0, 1105.0)
BORE_THRESHOLD = 15500.0   # between bore-hole air (about 14 400) and the rim (15 800 and up)
ROD_THRESHOLD = 16500.0    # between the air outside (up to 15 300) and rod material (17 500 and up)
DIRECTIONS = 360
SUSTAIN = 15
BORDER = 40      # edge points closer than this to the border of the slice are not used


def read_slice(vol, size, z):
    w, h, _ = size
    with open(vol, "rb") as f:
        f.seek(z * w * h * 2)
        values = array.array("H")
        values.frombytes(f.read(w * h * 2))
    if sys.byteorder != "little":
        values.byteswap()
    return values


def ray(values, size, centre, angle, r_from, r_to):
    """Values along a ray, one per voxel of radius, nearest voxel."""
    w, h, _ = size
    c, s = math.cos(angle), math.sin(angle)
    out = []
    for r in range(r_from, r_to):
        x = int(round(centre[0] + r * c))
        y = int(round(centre[1] + r * s))
        out.append(values[y * w + x] if 0 <= x < w and 0 <= y < h else 0)
    return out


def fit_circle(points):
    """Least-squares circle through points: (cx, cy, r, rms, max deviation)."""
    n = len(points)
    sx = sum(p[0] for p in points) / n
    sy = sum(p[1] for p in points) / n
    suu = suv = svv = suuu = svvv = suvv = svuu = 0.0
    for x, y in points:
        u, v = x - sx, y - sy
        suu += u * u
        suv += u * v
        svv += v * v
        suuu += u * u * u
        svvv += v * v * v
        suvv += u * v * v
        svuu += v * u * u
    b1 = 0.5 * (suuu + suvv)
    b2 = 0.5 * (svvv + svuu)
    det = suu * svv - suv * suv
    uc = (b1 * svv - b2 * suv) / det
    vc = (suu * b2 - suv * b1) / det
    cx, cy = sx + uc, sy + vc
    r = math.sqrt(uc * uc + vc * vc + (suu + svv) / n)
    dev = [math.hypot(x - cx, y - cy) - r for x, y in points]
    rms = math.sqrt(sum(d * d for d in dev) / n)
    return cx, cy, r, rms, max(abs(d) for d in dev)


def edges(values, size, centre, r_from, r_to, threshold, inwards):
    points = []
    for k in range(DIRECTIONS):
        angle = 2 * math.pi * k / DIRECTIONS
        line = ray(values, size, centre, angle, r_from, r_to)
        if inwards:
            hits = (i for i in range(len(line) - 1, SUSTAIN - 2, -1)
                    if sum(line[i - SUSTAIN + 1:i + 1]) > threshold * SUSTAIN)
        else:
            hits = (i for i in range(len(line) - SUSTAIN + 1)
                    if sum(line[i:i + SUSTAIN]) > threshold * SUSTAIN)
        i = next(hits, None)
        if i is not None:
            r = r_from + i
            x, y = centre[0] + r * math.cos(angle), centre[1] + r * math.sin(angle)
            # Near the border of the slice the values are not those of air
            # (the rod comes within about 20 voxels of it at mid-height).
            if min(x, y, size[0] - 1 - x, size[1] - 1 - y) >= BORDER:
                points.append((x, y))
    return points


def robust_fit(points):
    """fit_circle(), then again without the points far from the first circle."""
    cx, cy, r, _, _ = fit_circle(points)
    dev = sorted(abs(math.hypot(x - cx, y - cy) - r) for x, y in points)
    limit = 3 * max(dev[len(dev) // 2], 0.5)
    kept = [(x, y) for x, y in points if abs(math.hypot(x - cx, y - cy) - r) <= limit]
    return fit_circle(kept) + (len(kept),)


FIRST, LAST = 250, 2000      # slices of the analysis region
BORE_EXCLUSION = 260         # voxels from the bore-hole axis
SURFACE_BAND = 100           # voxels inside the rod surface


def line_fit(zs, vs):
    """Least-squares line v = a + b z: (a, b, largest residual)."""
    n = len(zs)
    mz, mv = sum(zs) / n, sum(vs) / n
    b = sum((z - mz) * (v - mv) for z, v in zip(zs, vs)) / sum((z - mz) ** 2 for z in zs)
    a = mv - b * mz
    return a, b, max(abs(v - a - b * z) for z, v in zip(zs, vs))


def region_text(bore, rod, rod_radius):
    """The region file: axes as centre at slice 0 and change per slice."""
    (bx, by), (rx, ry) = bore, rod
    return (
        "# denoiser analysis region (docs/log.md chapter 18), written by run/outlines.py\n"
        f"slices = {FIRST} {LAST}\n"
        f"bore axis = {bx[0]:.2f} {by[0]:.2f} {bx[1]:.6f} {by[1]:.6f}\n"
        f"bore exclusion radius = {BORE_EXCLUSION}\n"
        f"rod axis = {rx[0]:.2f} {ry[0]:.2f} {rx[1]:.6f} {ry[1]:.6f}\n"
        f"rod radius = {rod_radius:.1f}\n"
        f"surface band = {SURFACE_BAND}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--scan", default="data/filtered/Sample3_zmean_r8")
    parser.add_argument("--slices", type=int, nargs="+",
                        default=[150] + list(range(FIRST, LAST + 1, 125)) + [2100])
    parser.add_argument("--out", default="run/region/outlines.csv")
    parser.add_argument("--region", default="run/region/sample3_region.txt")
    args = parser.parse_args()

    vol, size = open_scan(args.scan)
    fitted = []
    rows = ["slice,bore_x,bore_y,bore_r,bore_rms,bore_max,bore_points,"
            "rod_x,rod_y,rod_r,rod_rms,rod_max,rod_points"]
    for z in args.slices:
        values = read_slice(vol, size, z)
        bore = edges(values, size, BORE_GUESS, 100, 300, BORE_THRESHOLD, inwards=False)
        rod = edges(values, size, ROD_GUESS, 850, 1150, ROD_THRESHOLD, inwards=True)
        b = robust_fit(bore)
        r = robust_fit(rod)
        row = (f"{z},{b[0]:.1f},{b[1]:.1f},{b[2]:.1f},{b[3]:.2f},{b[4]:.1f},{b[5]},"
               f"{r[0]:.1f},{r[1]:.1f},{r[2]:.1f},{r[3]:.2f},{r[4]:.1f},{r[5]}")
        rows.append(row)
        print(row, flush=True)
        if FIRST <= z <= LAST:
            fitted.append((z, b, r))
    out = os.path.join(REPO_ROOT, args.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="\n") as f:
        f.write("\n".join(rows) + "\n")
    print(out)

    zs = [z for z, _, _ in fitted]
    axes = {}
    for name, k in (("bore", 1), ("rod", 2)):
        cx = line_fit(zs, [item[k][0] for item in fitted])
        cy = line_fit(zs, [item[k][1] for item in fitted])
        radii = sorted(item[k][2] for item in fitted)
        print(f"{name} axis: x = {cx[0]:.2f} + {cx[1]:.6f} z (largest residual {cx[2]:.1f}), "
              f"y = {cy[0]:.2f} + {cy[1]:.6f} z (largest residual {cy[2]:.1f}); "
              f"radius median {radii[len(radii) // 2]:.1f}, {radii[0]:.1f}...{radii[-1]:.1f}")
        axes[name] = ((cx, cy), radii[len(radii) // 2])
    region = os.path.join(REPO_ROOT, args.region)
    with open(region, "w", newline="\n") as f:
        f.write(region_text(axes["bore"][0], axes["rod"][0], axes["rod"][1]))
    print(region)


if __name__ == "__main__":
    main()
