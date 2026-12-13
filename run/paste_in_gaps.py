"""Pasted bubbles in resin gaps (docs/log.md chapter 26).

run/paste_bubbles.py pasted its bubbles at random places, mostly over
fibres. A real bubble is more likely to sit where resin is, and the
compact candidates of the search are resin gaps between fibres (a missing
fibre, 35-40 um across). This script pastes balls centred on such gaps,
so the search and the measures can be compared on bubbles where they
would most likely be.

A resin gap: in the mean along z (radius 8) at the bubble's centre slice
and 8 slices above and below, every voxel within 4 voxels of the centre
reads below the midpoint between the local epoxy and glass levels (a resin
region at least 9 voxels, 22 um, across). The site is the darkest such
centre in a 31 x 31 window around a random place in the analysis region,
at least 60 voxels from other bubbles and 40 from every candidate of 100
voxels or more. The pasting itself is that of run/paste_bubbles.py (air
from the bore hole, shifted to the local air level, edge blended over one
voxel).

Usage (from the repository root, on the machine that holds the scan):
    python3 run/paste_in_gaps.py paste     # writes data/pasted/Sample3_gaps/ (24 GB)
    denoiser pockets data/pasted/Sample3_gaps --levels run/calibration/sample3_levels.csv \\
        --region run/region/sample3_region.txt --out run/bubbles/gap_pockets.csv \\
        --voxels data/pockets/gap_pocket_voxels.csv --voxels-min 1
    python3 run/paste_in_gaps.py measure   # writes run/bubbles/gap_bubble_test.csv

Standard library only.
"""

import csv
import math
import os
import random
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_test import measure, read_voxels  # noqa: E402
from paste_bubbles import (BORE_RADIUS, BORE_SLICES, LEVELS, POCKETS, RAW, SIZE, VGI, Levels,  # noqa: E402
                           axis_at, read_box, read_region, write_box)

OUT_DIR = "data/pasted/Sample3_gaps"
OUT_NAME = "Sample3_gaps"
LIST = "run/bubbles/gap_bubbles.csv"
FOUND = "run/bubbles/gap_pockets.csv"
FOUND_VOXELS = "data/pockets/gap_pocket_voxels.csv"
RESULT = "run/bubbles/gap_bubble_test.csv"
WIDTHS = (10, 12, 16, 20)   # 25, 30, 40, 50 um
COUNT = 16
GAP_RADIUS = 4
ZR = 8
SEED = 2612


def cell_levels(cells, z, r, angle):
    for c in cells:
        if (int(c["first_slice"]) <= z <= int(c["last_slice"]) and float(c["r_inner"]) <= r < float(c["r_outer"])
                and float(c["a_inner"]) <= angle < float(c["a_outer"]) and c["epoxy"] and c["glass"]):
            return float(c["epoxy"]), float(c["glass"])
    return None


def zmean_slice(f, x0, y0, z, n):
    """Mean along z (radius ZR) of an n x n box at slice z: rows of floats."""
    box = read_box(f, x0, y0, z - ZR, n, n, 2 * ZR + 1)
    return [[sum(box[k * n + j][i] for k in range(2 * ZR + 1)) / (2 * ZR + 1) for i in range(n)] for j in range(n)]


def find_gap(f, x, y, z, limit):
    """Darkest centre in a 31 x 31 window whose disc of GAP_RADIUS is resin at z and z +- 8."""
    half, n = 15, 31 + 2 * GAP_RADIUS
    x0, y0 = x - half - GAP_RADIUS, y - half - GAP_RADIUS
    planes = [zmean_slice(f, x0, y0, zz, n) for zz in (z - 8, z, z + 8)]
    disc = [(i, j) for i in range(-GAP_RADIUS, GAP_RADIUS + 1) for j in range(-GAP_RADIUS, GAP_RADIUS + 1)
            if i * i + j * j <= GAP_RADIUS * GAP_RADIUS]
    best = None
    for j in range(GAP_RADIUS, n - GAP_RADIUS):
        for i in range(GAP_RADIUS, n - GAP_RADIUS):
            if all(p[j + dj][i + di] < limit for p in planes for di, dj in disc):
                v = sum(planes[1][j + dj][i + di] for di, dj in disc)
                if best is None or v < best[0]:
                    best = (v, x0 + i, y0 + j)
    return None if best is None else best[1:]


def paste():
    region = read_region()
    rod, bore = region["rod axis"], region["bore axis"]
    z_first, z_last = (int(v) for v in region["slices"])
    outer = region["rod radius"][0] - region["surface band"][0]
    bore_excl = region["bore exclusion radius"][0]
    levels = Levels()
    cells = [c for c in csv.DictReader(open(LEVELS)) if c["kind"] == "cell"]
    real = [(float(p["x"]), float(p["y"]), float(p["z"])) for p in csv.DictReader(open(POCKETS))
            if int(p["voxels"]) >= 100]
    rng = random.Random(SEED)

    bubbles = []
    with open(RAW, "rb") as f:
        for width in WIDTHS:
            a = width / 2.0
            for _ in range(COUNT):
                for _attempt in range(20000):
                    z = round(rng.uniform(z_first + a + 30, z_last - a - 30))
                    rx, ry = axis_at(rod, z)
                    r = math.sqrt(rng.uniform((bore_excl + 60) ** 2, (outer - a - 30) ** 2))
                    t = rng.uniform(0, 2 * math.pi)
                    x, y = round(rx + r * math.cos(t)), round(ry + r * math.sin(t))
                    bx, by = axis_at(bore, z)
                    if math.hypot(x - bx, y - by) < bore_excl + a + 30:
                        continue
                    lv = cell_levels(cells, z, r, math.degrees(t) % 360)
                    if lv is None:
                        continue
                    site = find_gap(f, x, y, z, 0.5 * (lv[0] + lv[1]))
                    if site is None:
                        continue
                    x, y = site
                    if any(math.dist((x, y, z), b[:3]) < 60 for b in bubbles):
                        continue
                    if any(math.dist((x, y, z), p) < 40 + a for p in real):
                        continue
                    break
                else:
                    raise RuntimeError("no gap found")
                rr = math.hypot(x - rx, y - ry)
                angle = math.degrees(math.atan2(y - ry, x - rx)) % 360
                bubbles.append((x, y, z, width, rr, angle))
                print(f"site {len(bubbles)}: {x} {y} {z} width {width}", flush=True)

    vol = os.path.join(OUT_DIR, OUT_NAME + ".vol")
    os.makedirs(OUT_DIR, exist_ok=True)
    print("copying the scan ...", flush=True)
    shutil.copyfile(RAW, vol)
    with open(os.path.join(OUT_DIR, OUT_NAME + ".vgi"), "w", newline="\n") as fv:
        fv.write(VGI.format(w=SIZE[0], h=SIZE[1], d=SIZE[2], name=OUT_NAME))

    with open(vol, "r+b") as f, open(LIST, "w", newline="") as out:
        out.write("id,x,y,z,width,length,shape,voxels,radius,angle,air,source_x,source_y,source_z\n")
        for k, (x, y, z, width, r, angle) in enumerate(bubbles, 1):
            a = c = width / 2.0
            nx = ny = nz = int(math.ceil(a)) * 2 + 3
            x0, y0, z0 = x - nx // 2, y - ny // 2, z - nz // 2
            sz = rng.randint(BORE_SLICES[0], BORE_SLICES[1] - nz)
            bx, by = axis_at(bore, sz + nz // 2)
            t, rr = rng.uniform(0, 2 * math.pi), rng.uniform(0, BORE_RADIUS - 0.75 * nx)
            sx, sy = round(bx + rr * math.cos(t)) - nx // 2, round(by + rr * math.sin(t)) - ny // 2
            source = read_box(f, sx, sy, sz, nx, ny, nz)
            target = read_box(f, x0, y0, z0, nx, ny, nz)
            air = levels.air(z, r, angle)
            shift = air - levels.bore_air(sz + nz // 2)
            inside = row = 0
            for dz in range(nz):
                for dy in range(ny):
                    t_row, s_row = target[row], source[row]
                    row += 1
                    for dx in range(nx):
                        px, py, pz = x0 + dx - x, y0 + dy - y, z0 + dz - z
                        rho = math.sqrt((px * px + py * py) / (a * a) + (pz * pz) / (c * c))
                        weight = min(1.0, max(0.0, (1.0 - rho) * a + 0.5))
                        if weight <= 0.0:
                            continue
                        if rho <= 1.0:
                            inside += 1
                        value = weight * (s_row[dx] + shift) + (1.0 - weight) * t_row[dx]
                        t_row[dx] = max(0, min(65535, int(round(value))))
            write_box(f, x0, y0, z0, nx, ny, nz, target)
            out.write(f"{k},{x},{y},{z},{width},{width},ellipsoid,{inside},{r:.1f},{angle:.1f},{air:.0f},"
                      f"{sx},{sy},{sz}\n")
    print(f"{len(bubbles)} bubbles pasted into resin gaps; list {LIST}")


def measure_found():
    found = {int(p["id"]): p for p in csv.DictReader(open(FOUND))}
    bubbles = list(csv.DictReader(open(LIST)))
    near = {}
    for b in bubbles:
        bx, by, bz = int(b["x"]), int(b["y"]), int(b["z"])
        near[b["id"]] = [i for i, p in found.items()
                         if int(p["x_min"]) - 2 <= bx <= int(p["x_max"]) + 2
                         and int(p["y_min"]) - 2 <= by <= int(p["y_max"]) + 2
                         and int(p["z_min"]) - 2 <= bz <= int(p["z_max"]) + 2]
    voxels = read_voxels(FOUND_VOXELS, {i for v in near.values() for i in v})
    with open(os.path.join(OUT_DIR, OUT_NAME + ".vol"), "rb") as f, open(RESULT, "w", newline="") as out:
        out.write("id,width,found,pocket,voxels,extent_z,roundness,darkness,checks,significance,seed_share\n")
        for b in bubbles:
            bx, by, bz, width = int(b["x"]), int(b["y"]), int(b["z"]), int(b["width"])
            match = next((i for i in near[b["id"]]
                          if any(math.dist((x, y, z), (bx, by, bz)) <= width / 2.0
                                 for z, pix in voxels[i].items() for x, y in pix)), None)
            if match is None:
                out.write(f"{b['id']},{width},0,,,,,,,,\n")
                continue
            p = found[match]
            r, d, n = measure(f, voxels[match], float(p["epoxy"]), float(p["air"]))
            out.write(f"{b['id']},{width},1,{match},{p['voxels']},{p['extent_z']},{r:.3f},"
                      f"{'' if d is None else f'{d:.3f}'},{n},{p['significance']},"
                      f"{int(p['seed_voxels']) / int(p['voxels']):.3f}\n")
    print(open(RESULT).read())


PROFILE = "run/bubbles/gap_profile.csv"
DIP = 20


def dip_at(f, x, y, z, epoxy, air):
    """Dip along z: the darkest 3 x 3 spot of the mean along z within 4 voxels of (x, y) at slice z,
    against the same spot DIP slices up and down, in units of the epoxy-air step. Positive: darker
    at z than above and below."""
    n = 2 * (4 + 1) + 1
    x0, y0 = x - 5, y - 5
    planes = {zz: zmean_slice(f, x0, y0, zz, n) for zz in (z - DIP, z, z + DIP)}

    def box3(p, i, j):
        return sum(p[j + dj][i + di] for dj in (-1, 0, 1) for di in (-1, 0, 1)) / 9.0

    spots = [(i, j) for j in range(1, n - 1) for i in range(1, n - 1) if (i - 5) ** 2 + (j - 5) ** 2 <= 16]
    i, j = min(spots, key=lambda s: box3(planes[z], *s))
    centre = box3(planes[z], i, j)
    around = 0.5 * (box3(planes[z - DIP], i, j) + box3(planes[z + DIP], i, j))
    step = epoxy - air
    return (around - centre) / step, (epoxy - centre) / step


def profile():
    """Dip along z for the pockets found at the bubbles in resin gaps and for the real candidates of
    500 voxels or more (same procedure on the copy and on the scan)."""
    found = {p["id"]: p for p in csv.DictReader(open(FOUND))}
    gaps = list(csv.DictReader(open(RESULT)))
    real = [p for p in csv.DictReader(open(POCKETS)) if int(p["voxels"]) >= 500]
    with open(PROFILE, "w", newline="") as out:
        out.write("kind,id,width,voxels,dip,centre\n")
        with open(os.path.join(OUT_DIR, OUT_NAME + ".vol"), "rb") as f:
            for g in gaps:
                if g["found"] != "1":
                    continue
                p = found[g["pocket"]]
                d, c = dip_at(f, round(float(p["x"])), round(float(p["y"])), round(float(p["z"])),
                              float(p["epoxy"]), float(p["air"]))
                out.write(f"gap,{g['id']},{g['width']},{p['voxels']},{d:.3f},{c:.3f}\n")
        with open(RAW, "rb") as f:
            for p in real:
                d, c = dip_at(f, round(float(p["x"])), round(float(p["y"])), round(float(p["z"])),
                              float(p["epoxy"]), float(p["air"]))
                out.write(f"candidate,{p['id']},,{p['voxels']},{d:.3f},{c:.3f}\n")
    print(f"written {PROFILE}")


if __name__ == "__main__":
    {"paste": paste, "measure": measure_found, "profile": profile}[sys.argv[1]]()
