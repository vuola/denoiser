#!/usr/bin/env python3
"""Render the figures of the reports from the scans into latex/figures/.

Every figure is a grey PNG with one fixed grey window (stored counts 12000
to 22000 shown as black to white), so figures can be compared with each
other. The list of figures is FIGURES below; each one names the scan it is
cut from, the plane, the position and the step between the voxels shown.

Scans used (local, not in git):
    data/RAW/Sample3                             the raw scan
    data/filtered/Sample3_zmean_r8               denoiser zmean --radius 8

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

# name: list of panels, side by side; each panel is
#   (scan, plane, position, (first column, first row, columns, rows), step, zoom)
# plane "z": a slice at z = position, columns along x, rows along y
# plane "y": a section at y = position, columns along x, rows along z
FIGURES = {
    "sample3_slice_overview": [(RAW, "z", 1152, (0, 0, 2284, 2284), 4, 1)],
    "sample3_section_along_axis": [(RAW, "y", 1142, (0, 0, 2284, 2304), 4, 1)],
    "sample3_borehole_rim": [(RAW, "z", 1152, (850, 850, 600, 600), 1, 1)],
    "sample3_slice_near_end": [(RAW, "z", 100, (0, 0, 2284, 2284), 4, 1)],
    "fibres_raw_vs_zmean": [(RAW, "z", 1152, (583, 661, 200, 200), 1, 2),
                            (ZMEAN, "z", 1152, (583, 661, 200, 200), 1, 2)],
}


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


def write_png(path, rows):
    def chunk(tag, data):
        c = struct.pack(">I", len(data)) + tag + data
        return c + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)
    width, height = len(rows[0]), len(rows)
    raw = b"".join(b"\x00" + bytes(r) for r in rows)
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n")
        f.write(chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 0, 0, 0, 0)))
        f.write(chunk(b"IDAT", zlib.compress(raw, 9)))
        f.write(chunk(b"IEND", b""))


def render(name, panels, out_dir):
    images = [zoomed(read_panel(s, p, pos, box, step), zoom) for s, p, pos, box, step, zoom in panels]
    gap = 8
    rows = []
    for i in range(len(images[0])):
        row = []
        for k, image in enumerate(images):
            if k:
                row.extend([255] * gap)
            row.extend(image[i])
        rows.append(row)
    path = os.path.join(out_dir, name + ".png")
    write_png(path, rows)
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
