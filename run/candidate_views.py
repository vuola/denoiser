"""Views of pocket candidates and of pasted bubbles, for judging compact
candidates by eye (docs/log.md chapter 26).

For each item one PNG with three panels, 48 x 48 voxels (0.12 mm) around
its centre: a slice of the raw scan, the same slice of the mean along z
(radius 8), and a section along the rod (x across, z down) of the mean
along z over 81 slices. Red ticks on the frame mark the centre. One fixed
grey window for all (WINDOW).

Pasted bubbles are rebuilt in memory from run/bubbles/pasted_bubbles.csv
exactly as run/paste_bubbles.py pasted them (the pasted copy of the scan
need not exist).

Usage (from the repository root):
    python3 run/candidate_views.py OUTDIR c17 c27 p34 ...
c<id>: candidate of run/pockets/sample3_pockets.csv; p<id>: pasted bubble;
g<id>: bubble pasted into a resin gap (run/paste_in_gaps.py).
Standard library only.
"""

import array
import csv
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figures import write_png  # noqa: E402
from paste_bubbles import Levels  # noqa: E402

RAW = "data/RAW/Sample3/Sample3_.vol"
SIZE = (2284, 2284, 2304)
HALF = 24           # crop half width
ZHALF = 40          # section half height
ZR = 8              # mean along z
ZOOM = 4
WINDOW = (12500, 20500)
RED = (230, 30, 30)


def read_crop(f, x0, y0, z0, nx, ny, nz):
    """dict z -> list of rows (lists of ints)."""
    w, h, _ = SIZE
    out = {}
    for z in range(z0, z0 + nz):
        rows = []
        for y in range(y0, y0 + ny):
            f.seek(((z * h + y) * w + x0) * 2)
            a = array.array("H")
            a.frombytes(f.read(nx * 2))
            if sys.byteorder != "little":
                a.byteswap()
            rows.append(list(a))
        out[z] = rows
    return out


def paste(f, crop, x0, y0, b, levels):
    """Apply pasted bubble b (a row of pasted_bubbles.csv) to the crop, as paste_bubbles.py does."""
    x, y, z = int(b["x"]), int(b["y"]), int(b["z"])
    width, length, shape = int(b["width"]), int(b["length"]), b["shape"]
    a, c = width / 2.0, length / 2.0
    nx = ny = int(math.ceil(a)) * 2 + 3
    nz = int(math.ceil(c)) * 2 + 3
    bx0, by0, bz0 = x - nx // 2, y - ny // 2, z - nz // 2
    sx, sy, sz = int(b["source_x"]), int(b["source_y"]), int(b["source_z"])
    source = read_crop(f, sx, sy, sz, nx, ny, nz)
    shift = float(b["air"]) - levels.bore_air(sz + nz // 2)
    for dz in range(nz):
        zz = bz0 + dz
        if zz not in crop:
            continue
        for dy in range(ny):
            for dx in range(nx):
                px, py, pz = bx0 + dx - x, by0 + dy - y, zz - z
                if shape == "tube":
                    depth = min(a - math.sqrt(px * px + py * py), c - abs(pz))
                else:
                    rho = math.sqrt((px * px + py * py) / (a * a) + (pz * pz) / (c * c))
                    depth = (1.0 - rho) * a
                wgt = min(1.0, max(0.0, depth + 0.5))
                if wgt <= 0.0:
                    continue
                cx, cy = bx0 + dx - x0, by0 + dy - y0
                t = crop[zz][cy][cx]
                v = wgt * (source[sz + dz][dy][dx] + shift) + (1.0 - wgt) * t
                crop[zz][cy][cx] = max(0, min(65535, int(round(v))))


def grey(v):
    lo, hi = WINDOW
    g = max(0, min(255, int((v - lo) * 255.0 / (hi - lo))))
    return (g, g, g)


def panel(values, ticks):
    """values: rows of counts; ticks: (column, row) of the centre."""
    rows = [[grey(v) for v in r] for r in values]
    h, w = len(rows), len(rows[0])
    cx, cy = ticks
    for k in range(3):
        rows[k][cx] = rows[h - 1 - k][cx] = RED
        rows[cy][k] = rows[cy][w - 1 - k] = RED
    out = []
    for r in rows:
        wide = [p for p in r for _ in range(ZOOM)]
        out.extend([wide] * ZOOM)
    return out


def view(f, x, y, z, bubble=None, levels=None):
    x0, y0 = x - HALF, y - HALF
    n = 2 * HALF + 1
    z0 = z - ZHALF - ZR
    crop = read_crop(f, x0, y0, z0, n, n, 2 * (ZHALF + ZR) + 1)
    if bubble is not None:
        paste(f, crop, x0, y0, bubble, levels)

    def zmean(zz, j, i):
        return sum(crop[k][j][i] for k in range(zz - ZR, zz + ZR + 1)) / (2 * ZR + 1)

    raw = crop[z]
    filt = [[zmean(z, j, i) for i in range(n)] for j in range(n)]
    section = [[zmean(zz, HALF, i) for i in range(n)] for zz in range(z - ZHALF, z + ZHALF + 1)]
    panels = [panel(raw, (HALF, HALF)), panel(filt, (HALF, HALF)), panel(section, (HALF, ZHALF))]
    height = max(len(p) for p in panels)
    gap = [(255, 255, 255)] * 8
    rows = []
    for k in range(height):
        row = []
        for m, p in enumerate(panels):
            if m:
                row.extend(gap)
            row.extend(p[k] if k < len(p) else [(255, 255, 255)] * len(p[0]))
        rows.append(row)
    return rows


def main():
    out_dir = sys.argv[1]
    os.makedirs(out_dir, exist_ok=True)
    pockets = {p["id"]: p for p in csv.DictReader(open("run/pockets/sample3_pockets.csv"))}
    bubbles = {"p" + b["id"]: b for b in csv.DictReader(open("run/bubbles/pasted_bubbles.csv"))}
    if os.path.exists("run/bubbles/gap_bubbles.csv"):
        bubbles.update({"g" + b["id"]: b for b in csv.DictReader(open("run/bubbles/gap_bubbles.csv"))})
    levels = Levels()
    images = []
    with open(RAW, "rb") as f:
        for item in sys.argv[2:]:
            if item[0] == "c":
                p = pockets[item[1:]]
                rows = view(f, round(float(p["x"])), round(float(p["y"])), round(float(p["z"])))
            else:
                b = bubbles[item]
                rows = view(f, int(b["x"]), int(b["y"]), int(b["z"]), b, levels)
            path = os.path.join(out_dir, item + ".png")
            write_png(path, rows, colour=True)
            images.append(rows)
            print(path, flush=True)
    # All items on one sheet, two per row, in the order given.
    white = (255, 255, 255)
    width = len(images[0][0])
    sheet = []
    for k in range(0, len(images), 2):
        pair = images[k:k + 2]
        for r in range(len(pair[0])):
            row = list(pair[0][r]) + [white] * 24
            row += list(pair[1][r]) if len(pair) > 1 else [white] * width
            sheet.append(row)
        sheet.extend([[white] * (2 * width + 24)] * 24)
    write_png(os.path.join(out_dir, "sheet.png"), sheet, colour=True)


if __name__ == "__main__":
    main()
