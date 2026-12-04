#!/usr/bin/env python3
"""Render the figures of the reports from the scans into latex/figures/.

Every figure is a grey PNG with one fixed grey window (stored counts 12000
to 22000 shown as black to white), so figures can be compared with each
other. The list of figures is FIGURES below; each one names the scan it is
cut from, the plane, the position and the step between the voxels shown.
A panel can also name an analysis region file (step 4.2); the border of the
region is then drawn in amber and the figure is a colour PNG.

Scans used (local, not in git):
    data/RAW/Sample3                             the raw scan
    data/filtered/Sample3_zmean_r8               denoiser run --method zmean --radius 8

Usage (from the repository root):
    python run/figures.py                      all figures
    python run/figures.py --only fibres_raw_vs_zmean

Needs only the Python standard library.
"""

import argparse
import array
import glob
import os
import struct
import sys
import zlib

REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
WINDOW = (12000, 22000)

RAW = "data/RAW/Sample3"
ZMEAN = "data/filtered/Sample3_zmean_r8"
REGION = "run/region/sample3_region.txt"
BORDER_COLOUR = (255, 190, 0)

# name: list of panels, side by side; each panel is
#   (scan, plane, position, (first column, first row, columns, rows), step, zoom[, region file])
# plane "z": a slice at z = position, columns along x, rows along y
# plane "y": a section at y = position, columns along x, rows along z
FIGURES = {
    "sample3_slice_overview": [(RAW, "z", 1152, (0, 0, 2284, 2284), 4, 1)],
    "sample3_section_along_axis": [(RAW, "y", 1142, (0, 0, 2284, 2304), 4, 1)],
    "sample3_borehole_rim": [(RAW, "z", 1152, (850, 850, 600, 600), 1, 1)],
    "sample3_slice_near_end": [(RAW, "z", 100, (0, 0, 2284, 2284), 4, 1)],
    "fibres_raw_vs_zmean": [(RAW, "z", 1152, (583, 661, 200, 200), 1, 2),
                            (ZMEAN, "z", 1152, (583, 661, 200, 200), 1, 2)],
    # Step 4.2: the analysis region on the raw scan.
    "region_slices": [(RAW, "z", 250, (0, 0, 2284, 2284), 6, 1, REGION),
                      (RAW, "z", 1125, (0, 0, 2284, 2284), 6, 1, REGION),
                      (RAW, "z", 2000, (0, 0, 2284, 2284), 6, 1, REGION)],
    "region_section_along_axis": [(RAW, "y", 1115, (0, 0, 2284, 2304), 4, 1, REGION)],
    "region_borehole_rim": [(RAW, "z", 1125, (842, 816, 600, 600), 1, 1, REGION)],
    "region_surface": [(RAW, "z", 1125, (1984, 816, 300, 600), 1, 1, REGION)],
    # Step 4.3: the object in the upper bore hole, on the mean along z;
    # a slice below it (1300) and one within it (1800), and a section
    # through the bore axis from slice 250 to 2000.
    "bore_object_slices": [(ZMEAN, "z", 1300, (900, 870, 500, 500), 1, 1),
                           (ZMEAN, "z", 1800, (900, 870, 500, 500), 1, 1)],
    "bore_object_section": [(ZMEAN, "y", 1115, (850, 250, 600, 1751), 2, 1)],
}


def read_region(path):
    """The analysis region file as a dict of number lists."""
    values = {}
    with open(os.path.join(REPO_ROOT, path), encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                key, _, value = line.partition("=")
                values[key.strip().lower()] = [float(v) for v in value.split()]
    return values


def in_region(region, x, y, z):
    """Same test as inAnalysisRegion() in src/analysis_region.cpp."""
    first, last = region["slices"]
    if z < first or z > last:
        return False
    rx0, ry0, rdx, rdy = region["rod axis"]
    inner = region["rod radius"][0] - region["surface band"][0]
    if (x - rx0 - rdx * z) ** 2 + (y - ry0 - rdy * z) ** 2 > inner * inner:
        return False
    bx0, by0, bdx, bdy = region["bore axis"]
    exclusion = region["bore exclusion radius"][0]
    return (x - bx0 - bdx * z) ** 2 + (y - by0 - bdy * z) ** 2 >= exclusion * exclusion


def region_border(region_file, plane, position, box, step):
    """Rows of True where the shown pixel lies on the border of the region."""
    region = read_region(region_file)
    c0, r0, cols, rows = box
    inside = []
    for r in range(r0, r0 + rows, step):
        line = []
        for c in range(c0, c0 + cols, step):
            x, y, z = (c, r, position) if plane == "z" else (c, position, r)
            line.append(in_region(region, x, y, z))
        inside.append(line)
    border = []
    for j, line in enumerate(inside):
        out = []
        for i, v in enumerate(line):
            right = line[i + 1] if i + 1 < len(line) else v
            below = inside[j + 1][i] if j + 1 < len(inside) else v
            out.append(v != right or v != below)
        border.append(out)
    return border


def open_scan(folder):
    """Return (vol path, (width, height, depth)) of a scan folder."""
    vgis = glob.glob(os.path.join(REPO_ROOT, folder, "*.vgi"))
    if len(vgis) != 1:
        raise RuntimeError(f"{folder}: expected one .vgi file, found {len(vgis)}")
    with open(vgis[0], encoding="latin-1") as f:
        for line in f:
            key, _, value = line.partition("=")
            if key.strip().lower() == "size":
                size = tuple(int(v) for v in value.split())
                break
        else:
            raise RuntimeError(f"{vgis[0]}: no size")
    return os.path.splitext(vgis[0])[0] + ".vol", size


def read_panel(scan, plane, position, box, step):
    """Return the panel as rows of grey levels 0...255."""
    vol, (w, h, d) = open_scan(scan)
    c0, r0, cols, rows = box
    lo, hi = WINDOW
    scale = 255.0 / (hi - lo)
    out = []
    with open(vol, "rb") as f:
        for r in range(r0, r0 + rows, step):
            if plane == "z":
                f.seek(((position * h + r) * w + c0) * 2)
            else:
                f.seek(((r * h + position) * w + c0) * 2)
            line = array.array("H")
            line.frombytes(f.read(cols * 2))
            if sys.byteorder != "little":
                line.byteswap()
            out.append([max(0, min(255, int((v - lo) * scale))) for v in line[::step]])
    return out


def zoomed(rows, zoom):
    out = []
    for row in rows:
        wide = [v for v in row for _ in range(zoom)]
        out.extend([wide] * zoom)
    return out


def write_png(path, rows, colour=False):
    """Grey PNG from rows of 0...255, or colour PNG from rows of (r, g, b)."""
    def chunk(tag, data):
        c = struct.pack(">I", len(data)) + tag + data
        return c + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)
    width, height = len(rows[0]), len(rows)
    if colour:
        raw = b"".join(b"\x00" + bytes(v for px in r for v in px) for r in rows)
    else:
        raw = b"".join(b"\x00" + bytes(r) for r in rows)
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n")
        f.write(chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 2 if colour else 0, 0, 0, 0)))
        f.write(chunk(b"IDAT", zlib.compress(raw, 9)))
        f.write(chunk(b"IEND", b""))


def render(name, panels, out_dir):
    colour = any(len(panel) > 6 for panel in panels)
    images = []
    for s, p, pos, box, step, zoom, *region in panels:
        grey = read_panel(s, p, pos, box, step)
        if colour:
            border = region_border(region[0], p, pos, box, step) if region else None
            grey = [[BORDER_COLOUR if border and border[j][i] else (v, v, v) for i, v in enumerate(line)]
                    for j, line in enumerate(grey)]
        images.append(zoomed(grey, zoom))
    gap = 8
    white = (255, 255, 255) if colour else 255
    rows = []
    for i in range(len(images[0])):
        row = []
        for k, image in enumerate(images):
            if k:
                row.extend([white] * gap)
            row.extend(image[i])
        rows.append(row)
    path = os.path.join(out_dir, name + ".png")
    write_png(path, rows, colour)
    print(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--only", nargs="+", choices=sorted(FIGURES), help="figures to make")
    parser.add_argument("--out", default=os.path.join(REPO_ROOT, "latex", "figures"))
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    try:
        for name in args.only or FIGURES:
            render(name, FIGURES[name], args.out)
    except (OSError, RuntimeError) as error:
        print(f"Failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
