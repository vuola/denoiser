"""Small balls, ellipsoids and tubes pasted into resin (docs/log.md chapter 27).

run/paste_bubbles.py (step 4.6) pasted its bubbles at random places, most
of them over fibres, where a small bubble or a thin void cannot be. The
gap test (run/paste_in_gaps.py, chapter 26) pasted balls of 25-50 um into
resin gaps. This script pastes the other shapes the same way, so that
every pasted bubble in the report sits in resin:

    balls       10, 15, 20 um across (width 4, 6, 8 voxels)
    ellipsoids  three times as long along z as wide, 15-40 um wide
                (width 6, 8, 12, 16)
    tubes       along z, 10-30 um wide (width 4, 6, 8, 12), 0.16 mm
                (64 slices) long

A site is a resin gap as in run/paste_in_gaps.py (every voxel within 4
voxels of the centre reads below the epoxy-glass midpoint in the mean
along z), required here at the same (x, y) in every eighth slice over the
whole length of the shape, from end to end: for a tube a straight resin
channel 64 slices long. The pasting is that of run/paste_bubbles.py (air
from the bore hole shifted to the local air level, edge blended over one
voxel).

Usage (from the repository root, on the machine that holds the scan):
    python3 run/paste_in_resin.py paste     # writes data/pasted/Sample3_resin/ (24 GB)
    denoiser pockets data/pasted/Sample3_resin --levels run/calibration/sample3_levels.csv \\
        --region run/region/sample3_region.txt --out run/bubbles/resin_pockets.csv \\
        --voxels data/pockets/resin_pocket_voxels.csv --voxels-min 1
    python3 run/paste_in_resin.py measure   # writes run/bubbles/resin_bubble_test.csv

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
from paste_in_gaps import GAP_RADIUS, cell_levels, zmean_slice  # noqa: E402

OUT_DIR = "data/pasted/Sample3_resin"
OUT_NAME = "Sample3_resin"
LIST = "run/bubbles/resin_bubbles.csv"
FOUND = "run/bubbles/resin_pockets.csv"
FOUND_VOXELS = "data/pockets/resin_pocket_voxels.csv"
RESULT = "run/bubbles/resin_bubble_test.csv"
# (width, length, shape) in voxels of 2.5 um
SHAPES = ([(w, w, "ellipsoid") for w in (4, 6, 8)] +
          [(w, 3 * w, "ellipsoid") for w in (6, 8, 12, 16)] +
          [(w, 64, "tube") for w in (4, 6, 8, 12)])
COUNT = 16
STEP = 8
SEED = 2713


def offsets(length):
    """Slices, relative to the centre, where the gap must be: every STEP slices from end to end."""
    c = max(STEP, int(math.ceil(length / 2.0)))
    k = c // STEP
    out = [i * STEP for i in range(-k, k + 1)]
    if c % STEP:
        out = [-c] + out + [c]
    return out


def find_channel(f, x, y, z, limit, dzs):
    """Darkest centre in a 31 x 31 window whose disc of GAP_RADIUS is resin in every slice z + dz."""
    half, n = 15, 31 + 2 * GAP_RADIUS
    x0, y0 = x - half - GAP_RADIUS, y - half - GAP_RADIUS
    disc = [(i, j) for i in range(-GAP_RADIUS, GAP_RADIUS + 1) for j in range(-GAP_RADIUS, GAP_RADIUS + 1)
            if i * i + j * j <= GAP_RADIUS * GAP_RADIUS]
    centre = zmean_slice(f, x0, y0, z, n)
    alive = [(i, j) for j in range(GAP_RADIUS, n - GAP_RADIUS) for i in range(GAP_RADIUS, n - GAP_RADIUS)
             if all(centre[j + dj][i + di] < limit for di, dj in disc)]
    for dz in dzs:
        if not alive:
            return None
        if dz == 0:
            continue
        p = zmean_slice(f, x0, y0, z + dz, n)
        alive = [(i, j) for i, j in alive if all(p[j + dj][i + di] < limit for di, dj in disc)]
    if not alive:
        return None
    i, j = min(alive, key=lambda s: sum(centre[s[1] + dj][s[0] + di] for di, dj in disc))
    return x0 + i, y0 + j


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
        for width, length, shape in SHAPES:
            a, c = width / 2.0, length / 2.0
            dzs = offsets(length)
            for _ in range(COUNT):
                for attempt in range(50000):
                    z = round(rng.uniform(z_first + c + 30, z_last - c - 30))
                    rx, ry = axis_at(rod, z)
                    r = math.sqrt(rng.uniform((bore_excl + 60) ** 2, (outer - a - 30) ** 2))
                    t = rng.uniform(0, 2 * math.pi)
                    x, y = round(rx + r * math.cos(t)), round(ry + r * math.sin(t))
                    bx, by = axis_at(bore, z)
                    if math.hypot(x - bx, y - by) < bore_excl + a + 30:
                        continue
                    if any(math.dist((x, y, z), b[:3]) < 60 + 0.5 * (length + b[4]) for b in bubbles):
                        continue
                    lv = cell_levels(cells, z, r, math.degrees(t) % 360)
                    if lv is None:
                        continue
                    site = find_channel(f, x, y, z, 0.5 * (lv[0] + lv[1]), dzs)
                    if site is None:
                        continue
                    x, y = site
                    if any(math.dist((x, y, z), b[:3]) < 60 + 0.5 * (length + b[4]) for b in bubbles):
                        continue
                    if any(math.dist((x, y, z), p) < 40 + c for p in real):
                        continue
                    break
                else:
                    raise RuntimeError(f"no site found for {shape} {width}x{length}")
                rr = math.hypot(x - rx, y - ry)
                angle = math.degrees(math.atan2(y - ry, x - rx)) % 360
                bubbles.append((x, y, z, width, length, shape, rr, angle))
                print(f"site {len(bubbles)}: {x} {y} {z} {shape} {width}x{length} ({attempt + 1} tries)",
                      flush=True)

    vol = os.path.join(OUT_DIR, OUT_NAME + ".vol")
    os.makedirs(OUT_DIR, exist_ok=True)
    print("copying the scan ...", flush=True)
    shutil.copyfile(RAW, vol)
    with open(os.path.join(OUT_DIR, OUT_NAME + ".vgi"), "w", newline="\n") as fv:
        fv.write(VGI.format(w=SIZE[0], h=SIZE[1], d=SIZE[2], name=OUT_NAME))

    with open(vol, "r+b") as f, open(LIST, "w", newline="") as out:
        out.write("id,x,y,z,width,length,shape,voxels,radius,angle,air,source_x,source_y,source_z\n")
        for k, (x, y, z, width, length, shape, r, angle) in enumerate(bubbles, 1):
            a, c = width / 2.0, length / 2.0
            nx = ny = int(math.ceil(a)) * 2 + 3
            nz = int(math.ceil(c)) * 2 + 3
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
                        if shape == "tube":
                            depth = min(a - math.sqrt(px * px + py * py), c - abs(pz))
                            rho = 0.0 if depth >= 0 else 2.0
                        else:
                            rho = math.sqrt((px * px + py * py) / (a * a) + (pz * pz) / (c * c))
                            depth = (1.0 - rho) * a
                        weight = min(1.0, max(0.0, depth + 0.5))
                        if weight <= 0.0:
                            continue
                        if rho <= 1.0:
                            inside += 1
                        value = weight * (s_row[dx] + shift) + (1.0 - weight) * t_row[dx]
                        t_row[dx] = max(0, min(65535, int(round(value))))
            write_box(f, x0, y0, z0, nx, ny, nz, target)
            out.write(f"{k},{x},{y},{z},{width},{length},{shape},{inside},{r:.1f},{angle:.1f},{air:.0f},"
                      f"{sx},{sy},{sz}\n")
    print(f"{len(bubbles)} bubbles pasted into resin; list {LIST}")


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
        out.write("id,shape,width,length,found,pocket,voxels,extent_z,roundness,darkness,checks,"
                  "significance,seed_share\n")
        for b in bubbles:
            bx, by, bz, width = int(b["x"]), int(b["y"]), int(b["z"]), int(b["width"])
            head = f"{b['id']},{b['shape']},{width},{b['length']}"
            match = next((i for i in near[b["id"]]
                          if any(math.dist((x, y, z), (bx, by, bz)) <= width / 2.0
                                 for z, pix in voxels[i].items() for x, y in pix)), None)
            if match is None:
                out.write(f"{head},0,,,,,,,,\n")
                continue
            p = found[match]
            r, d, n = measure(f, voxels[match], float(p["epoxy"]), float(p["air"]))
            out.write(f"{head},1,{match},{p['voxels']},{p['extent_z']},{r:.3f},"
                      f"{'' if d is None else f'{d:.3f}'},{n},{p['significance']},"
                      f"{int(p['seed_voxels']) / int(p['voxels']):.3f}\n")
    print(open(RESULT).read())


if __name__ == "__main__":
    {"paste": paste, "measure": measure_found}[sys.argv[1]]()
