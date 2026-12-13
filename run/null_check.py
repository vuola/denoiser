"""Null test of the 20-slice darkness check (run/bubble_test.py): how much
does the darkness of a region scatter, by noise and structure alone, as a
function of the number of readings it gets?

The check is applied, unchanged (bubble_test.measure), to straight tubes
along z that are not found by the search but placed at random:

- epoxy: in the analysis region of the rod, away from every candidate, so
  the true darkness is that of the material (resin and fibres), not air;
- air:   in the bore hole (within 120 voxels of its axis), real air.

A tube of L slices gets 2 (L - 20) readings, so the tube lengths set the
number of readings. The local epoxy and air levels come from the
calibration (run/calibration/sample3_levels.csv, slab x ring x sector);
in the bore hole the air level is the measured bore-hole air and the epoxy
level that of the innermost ring of the slab.

Usage (from the repository root, on the machine that holds the scan):
    python3 run/null_check.py [footprints per setting, default 200]

Writes run/bubbles/null_check.csv (one row per tube) and
run/bubbles/null_check_summary.csv. Standard library only.
"""

import csv
import math
import os
import random
import statistics as st
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_test import CHECK, REAL, measure, zmean_box  # noqa: E402

LEVELS = "run/calibration/sample3_levels.csv"
POCKETS = "run/pockets/sample3_pockets.csv"
OUT = "run/bubbles/null_check.csv"
SUMMARY = "run/bubbles/null_check_summary.csv"

ROD = (1133.61, 1065.17, 0.014944, 0.005735)
BORE = (1119.06, 1106.69, 0.020035, 0.007838)
BORE_EXCLUSION = 260
BORE_AIR = 120          # tube centres within this distance of the bore axis
BORE_AIR_LEVEL = 14320.95
SITE = 30              # resin site chosen this many slices below the tube
LENGTHS = (22, 24, 26, 28, 30, 35, 40, 50, 70)   # readings 4 ... 100
WIDTHS = (7, 11)        # tube diameters in voxels (checked candidates: 5-11)


def disc(width):
    r = width / 2.0
    c = (width - 1) / 2.0
    return [(i, j) for i in range(width) for j in range(width) if (i - c) ** 2 + (j - c) ** 2 <= r * r]


def axis(a, z):
    return a[0] + a[2] * z, a[1] + a[3] * z


def main():
    per = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    rng = random.Random(20261213)
    cells = [c for c in csv.DictReader(open(LEVELS)) if c["kind"] == "cell"]
    with_epoxy = [c for c in cells if c["epoxy"]]
    boxes = [(int(p["x_min"]), int(p["x_max"]), int(p["y_min"]), int(p["y_max"]), int(p["z_min"]), int(p["z_max"]))
             for p in csv.DictReader(open(POCKETS))]

    def overlaps(x0, x1, y0, y1, z0, z1):
        m = 5
        return any(b[0] - m <= x1 and x0 <= b[1] + m and b[2] - m <= y1 and y0 <= b[3] + m
                   and b[4] - m <= z1 and z0 <= b[5] + m for b in boxes)

    def cell_at(x, y, z):
        rx, ry = axis(ROD, z)
        r = math.hypot(x - rx, y - ry)
        a = math.degrees(math.atan2(y - ry, x - rx)) % 360.0
        for c in cells:
            if (int(c["first_slice"]) <= z <= int(c["last_slice"]) and float(c["r_inner"]) <= r < float(c["r_outer"])
                    and float(c["a_inner"]) <= a < float(c["a_outer"])):
                return c
        return None

    def inner_epoxy(z):
        v = [float(c["epoxy"]) for c in cells if c["epoxy"] and int(c["first_slice"]) <= z <= int(c["last_slice"])
             and float(c["r_inner"]) == min(float(d["r_inner"]) for d in cells)]
        return st.median(v)

    rows = []
    with open(REAL[0], "rb") as f:
        for width in WIDTHS:
            shape = disc(width)
            for length in LENGTHS:
                # Epoxy arm.
                done = tries = 0
                while done < per and tries < 100 * per:
                    tries += 1
                    c = rng.choice(with_epoxy)
                    z0 = rng.randint(int(c["first_slice"]) + SITE, int(c["last_slice"]) - length + 1)
                    zc = z0 + length // 2
                    r = rng.uniform(float(c["r_inner"]), float(c["r_outer"]))
                    a = math.radians(rng.uniform(float(c["a_inner"]), float(c["a_outer"])))
                    rx, ry = axis(ROD, zc)
                    x0 = int(round(rx + r * math.cos(a))) - width // 2
                    y0 = int(round(ry + r * math.sin(a))) - width // 2
                    bx, by = axis(BORE, zc)
                    if math.hypot(x0 + width / 2 - bx, y0 + width / 2 - by) < BORE_EXCLUSION + width:
                        continue
                    if overlaps(x0, x0 + width - 1, y0, y0 + width - 1, z0, z0 + length - 1):
                        continue
                    here = cell_at(x0 + width // 2, y0 + width // 2, zc)
                    if here is None or not here["epoxy"]:
                        continue
                    epoxy, air = float(here["epoxy"]), float(here["air"])
                    # Resin site: the darkest 3 x 3 spot of the mean along z in a 15 x 15 window,
                    # SITE slices below the tube, where the mean along z shares no slice with the
                    # data the check reads; kept if it reads as resin (between the midpoint to air
                    # and half a step above epoxy). The tube is centred on it.
                    zs = z0 - SITE
                    cx, cy = x0 + width // 2, y0 + width // 2
                    zm = zmean_box(f, cx - 8, cx + 8, cy - 8, cy + 8, zs, zs)[zs]
                    v, sx, sy = min((sum(zm[j + dj][i + di] for dj in (-1, 0, 1) for di in (-1, 0, 1)) / 9.0,
                                     cx - 8 + i, cy - 8 + j) for j in range(1, 16) for i in range(1, 16))
                    step = epoxy - air
                    if not (epoxy - 0.5 * step < v < epoxy + 0.5 * step):
                        continue
                    x0, y0 = sx - width // 2, sy - width // 2
                    if overlaps(x0, x0 + width - 1, y0, y0 + width - 1, z0, z0 + length - 1):
                        continue
                    slices = {z: {(x0 + i, y0 + j) for i, j in shape} for z in range(z0, z0 + length)}
                    _, d, n = measure(f, slices, epoxy, air)
                    rows.append(("epoxy", width, length, n, d, x0, y0, z0, epoxy, air))
                    done += 1
                # Air arm (bore hole).
                for _ in range(per // 2):
                    z0 = rng.randint(250, 2000 - length + 1)
                    zc = z0 + length // 2
                    bx, by = axis(BORE, zc)
                    r = BORE_AIR * math.sqrt(rng.random())
                    a = rng.uniform(0, 2 * math.pi)
                    x0 = int(round(bx + r * math.cos(a))) - width // 2
                    y0 = int(round(by + r * math.sin(a))) - width // 2
                    epoxy, air = inner_epoxy(zc), BORE_AIR_LEVEL
                    slices = {z: {(x0 + i, y0 + j) for i, j in shape} for z in range(z0, z0 + length)}
                    _, d, n = measure(f, slices, epoxy, air)
                    rows.append(("air", width, length, n, d, x0, y0, z0, epoxy, air))
                print(f"width {width}, length {length}: done", flush=True)

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="") as out:
        out.write("arm,width,length,checks,darkness,x0,y0,z0,epoxy,air\n")
        for r in rows:
            out.write(f"{r[0]},{r[1]},{r[2]},{r[3]},{r[4]:.4f},{r[5]},{r[6]},{r[7]},{r[8]:.1f},{r[9]:.1f}\n")

    with open(SUMMARY, "w", newline="") as out:
        out.write("arm,width,length,checks,n,mean,sd,p05,p95,above_75,below_75\n")
        for arm in ("epoxy", "air"):
            for width in WIDTHS:
                for length in LENGTHS:
                    d = sorted(r[4] for r in rows if r[0] == arm and r[1] == width and r[2] == length)
                    q = lambda p: d[round(p * (len(d) - 1))]
                    out.write(f"{arm},{width},{length},{2 * (length - CHECK)},{len(d)},{st.mean(d):.3f},"
                              f"{st.pstdev(d):.3f},{q(0.05):.3f},{q(0.95):.3f},"
                              f"{sum(v > 0.75 for v in d) / len(d):.3f},{sum(v < 0.75 for v in d) / len(d):.3f}\n")
    print(open(SUMMARY).read())


if __name__ == "__main__":
    main()
