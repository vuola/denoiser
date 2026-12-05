"""The bubble test of step 4.6: roundness and darkness of the pocket
candidates and of artificial bubbles pasted into a copy of the scan.

Roundness: in every slice, the area of the candidate (holes filled) over the
area of its convex outline (a rubber band stretched around it). A disc gives
about 1, a star-shaped gap between fibres much less. The candidate's
roundness is the mean over its slices of at least 20 voxels, weighted by
area.

Darkness, by the 20-slice check: 0 % at the local epoxy level, 100 % at the
local air level (the levels the search used). The search keeps the voxels
where the noise happens to be dark, so any measure on a candidate's own
voxels reads as dark as air, whatever the region is. The check therefore
finds the darkest spot (3 x 3 voxels of the mean along z) within the
candidate in one slice and reads the same spot 20 slices further up and
down, where the mean along z (17 slices) holds none of the same voxels. A
real cavity running along z is still there; a dip of the noise is not. The
check slice must still belong to the candidate, so the check needs a
candidate at least 21 slices long. Darkness is the mean over all spots and
checks of the candidate.

Pasted bubbles (run/paste_bubbles.py) are matched to the pockets found in
the copy: a bubble is found if a pocket holds a voxel within half its width
of the bubble's centre.

Usage (from the repository root, after denoiser pockets on both scans with
--voxels; see docs/log.md chapter 23):
    python run/bubble_test.py

Writes run/bubbles/bubble_test.csv and run/bubbles/detection.csv.
Needs only the Python standard library.
"""

import array
import csv
import math
import os
import sys
from collections import defaultdict

SIZE = (2284, 2284, 2304)
ZR = 8  # radius of the mean along z
REAL = ("data/RAW/Sample3/Sample3_.vol", "run/pockets/sample3_pockets.csv", "data/pockets/sample3_pocket_voxels.csv")
PASTED = ("data/pasted/Sample3_bubbles/Sample3_bubbles.vol", "run/bubbles/pasted_pockets.csv",
          "data/pockets/pasted_pocket_voxels.csv")
BUBBLES = "run/bubbles/pasted_bubbles.csv"
OUT = "run/bubbles/bubble_test.csv"
DETECTION = "run/bubbles/detection.csv"
MIN_VOXELS = 500  # real candidates measured


def read_voxels(path, wanted):
    """id -> {z: set of (x, y)} for the ids in wanted."""
    out = defaultdict(lambda: defaultdict(set))
    with open(path) as f:
        next(f)
        for line in f:
            i, x, y, z = line.split(",")
            i = int(i)
            if i in wanted:
                out[i][int(z)].add((int(x), int(y)))
    return out


def fill_holes(pixels):
    xs = [p[0] for p in pixels]
    ys = [p[1] for p in pixels]
    x0, x1, y0, y1 = min(xs) - 1, max(xs) + 1, min(ys) - 1, max(ys) + 1
    outside = set()
    stack = [(x0, y0)]
    while stack:
        p = stack.pop()
        if p in outside or p in pixels or not (x0 <= p[0] <= x1 and y0 <= p[1] <= y1):
            continue
        outside.add(p)
        x, y = p
        stack.extend(((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)))
    return {(x, y) for x in range(x0, x1 + 1) for y in range(y0, y1 + 1) if (x, y) not in outside}


def hull_area(pixels):
    """Area of the convex hull of the pixels' corners."""
    pts = sorted({(x + dx, y + dy) for x, y in pixels for dx in (-0.5, 0.5) for dy in (-0.5, 0.5)})

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    hull = lower[:-1] + upper[:-1]
    return 0.5 * abs(sum(hull[i][0] * hull[i - 1][1] - hull[i - 1][0] * hull[i][1] for i in range(len(hull))))


def zmean_box(f, x0, x1, y0, y1, z0, z1):
    """Mean along z (radius ZR) over x0..x1, y0..y1, slices z0..z1: dict z -> rows."""
    w, h, _ = SIZE
    nx = x1 - x0 + 1
    raw = {}
    for z in range(z0 - ZR, z1 + ZR + 1):
        rows = []
        for y in range(y0, y1 + 1):
            f.seek(((z * h + y) * w + x0) * 2)
            a = array.array("H")
            a.frombytes(f.read(nx * 2))
            if sys.byteorder != "little":
                a.byteswap()
            rows.append(a)
        raw[z] = rows
    out = {}
    for z in range(z0, z1 + 1):
        out[z] = [[sum(raw[zz][j][i] for zz in range(z - ZR, z + ZR + 1)) / (2 * ZR + 1) for i in range(nx)]
                  for j in range(y1 - y0 + 1)]
    return out


CHECK = 20  # slices between a spot and its check


def measure(f, slices, epoxy, air):
    """Roundness, darkness by the 20-slice check (None if too short), checks."""
    filled = {z: fill_holes(p) for z, p in slices.items()}
    weight = rsum = 0.0
    for p in filled.values():
        if len(p) >= 20:
            rsum += len(p) * len(p) / hull_area(p)
            weight += len(p)
    if weight == 0.0:
        p = max(filled.values(), key=len)
        rsum, weight = len(p) * len(p) / hull_area(p), len(p)
    roundness = rsum / weight

    z0, z1 = min(filled), max(filled)
    if z1 - z0 < CHECK:
        return roundness, None, 0
    xs = [x for p in filled.values() for x, _ in p]
    ys = [y for p in filled.values() for _, y in p]
    x0, x1, y0, y1 = min(xs) - 1, max(xs) + 1, min(ys) - 1, max(ys) + 1
    zm = zmean_box(f, x0, x1, y0, y1, z0, z1)

    def box3(x, y, z):
        rows = zm[z]
        return sum(rows[y - y0 + j][x - x0 + i] for j in (-1, 0, 1) for i in (-1, 0, 1)) / 9.0

    values = []
    for z, p in filled.items():
        checks = [zz for zz in (z - CHECK, z + CHECK) if zz in filled]
        if not checks:
            continue
        spot = min(p, key=lambda q: box3(q[0], q[1], z))
        values.extend(box3(spot[0], spot[1], zz) for zz in checks)
    if not values:
        return roundness, None, 0
    return roundness, (epoxy - sum(values) / len(values)) / (epoxy - air), len(values)


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    rows = []

    # Real candidates.
    vol, pockets_csv, voxels_csv = REAL
    pockets = {int(p["id"]): p for p in csv.DictReader(open(pockets_csv)) if int(p["voxels"]) >= MIN_VOXELS}
    voxels = read_voxels(voxels_csv, set(pockets))
    with open(vol, "rb") as f:
        for i, p in pockets.items():
            r, d, n = measure(f, voxels[i], float(p["epoxy"]), float(p["air"]))
            rows.append(("candidate", i, int(p["voxels"]), int(p["extent_z"]), "", "", 1, r, d, n,
                         float(p["x"]), float(p["y"]), float(p["z"])))
    print(f"{len(pockets)} candidates measured")

    # Pasted bubbles, matched to the pockets of the copy.
    vol, pockets_csv, voxels_csv = PASTED
    found_pockets = {int(p["id"]): p for p in csv.DictReader(open(pockets_csv))}
    bubbles = list(csv.DictReader(open(BUBBLES)))
    near = {}
    for b in bubbles:
        bx, by, bz = int(b["x"]), int(b["y"]), int(b["z"])
        near[int(b["id"])] = [i for i, p in found_pockets.items()
                              if int(p["x_min"]) - 2 <= bx <= int(p["x_max"]) + 2
                              and int(p["y_min"]) - 2 <= by <= int(p["y_max"]) + 2
                              and int(p["z_min"]) - 2 <= bz <= int(p["z_max"]) + 2]
    voxels = read_voxels(voxels_csv, {i for v in near.values() for i in v})
    with open(vol, "rb") as f:
        for b in bubbles:
            bid = int(b["id"])
            bx, by, bz, width = int(b["x"]), int(b["y"]), int(b["z"]), int(b["width"])
            match = None
            for i in near[bid]:
                if any(math.dist((x, y, z), (bx, by, bz)) <= width / 2.0
                       for z, pix in voxels[i].items() for x, y in pix):
                    match = i
                    break
            if match is None:
                rows.append(("pasted", bid, "", "", width, int(b["length"]), 0, None, None, 0, bx, by, bz))
                continue
            p = found_pockets[match]
            r, d, n = measure(f, voxels[match], float(p["epoxy"]), float(p["air"]))
            rows.append(("pasted", bid, int(p["voxels"]), int(p["extent_z"]), width, int(b["length"]), 1,
                         r, d, n, bx, by, bz))
    print(f"{len(bubbles)} pasted bubbles, {sum(1 for r in rows if r[0] == 'pasted' and r[6])} found")

    with open(OUT, "w", newline="") as out:
        out.write("kind,id,voxels,extent_z,width,length,found,roundness,darkness,checks,x,y,z\n")
        for r in rows:
            cells = []
            for k, v in enumerate(r):
                if v is None:
                    cells.append("")
                elif isinstance(v, float) and k in (7, 8):
                    cells.append(f"{v:.3f}")
                elif isinstance(v, float):
                    cells.append(f"{v:.1f}")
                else:
                    cells.append(str(v))
            out.write(",".join(cells) + "\n")

    with open(DETECTION, "w", newline="") as out:
        out.write("shape,width,length,width_um,bubble_voxels,pasted,found,found_voxels_median,roundness_median,"
                  "darkness_median,darkness_checked\n")
        groups = defaultdict(list)
        for b, r in zip(bubbles, [r for r in rows if r[0] == "pasted"]):
            groups[(b["shape"], int(b["width"]), int(b["length"]))].append((int(b["voxels"]), r))
        med = lambda v: sorted(v)[len(v) // 2] if v else float("nan")
        fmt = lambda v: "" if v != v else f"{v:.3f}"
        order = {"ellipsoid": 0, "tube": 1}
        for (shape, wd, ln), items in sorted(groups.items(), key=lambda g: (order[g[0][0]], g[0][2] != g[0][1],
                                                                             g[0][1:])):
            found = [r for _, r in items if r[6]]
            out.write(f"{shape},{wd},{ln},{wd * 2.5:.0f},{items[0][0]},{len(items)},{len(found)},"
                      f"{med([r[2] for r in found]) if found else ''},"
                      f"{fmt(med([r[7] for r in found]))},{fmt(med([r[8] for r in found if r[8] is not None]))},"
                      f"{sum(1 for r in found if r[8] is not None)}\n")
    print(open(DETECTION).read())


if __name__ == "__main__":
    main()
