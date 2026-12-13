#!/usr/bin/env python3
"""Render the figures of the reports from the scans into latex/figures/.

Every figure is a grey PNG with one fixed grey window (stored counts 12000
to 22000 shown as black to white), so figures can be compared with each
other. The list of figures is FIGURES below; each one names the scan it is
cut from, the plane, the position and the step between the voxels shown.
A panel can also name an analysis region file (step 4.2); the border of the
region is then drawn in amber and the figure is a colour PNG. A panel cut
from a label volume (step 4.4, a .vol path instead of a scan folder) shows
air in red, epoxy in dark grey, glass in light grey and voxels outside the
analysis region in black.

Scans used (local, not in git):
    data/RAW/Sample3                             the raw scan
    data/filtered/Sample3_zmean_r8               denoiser run --method zmean --radius 8
    data/labels/Sample3_zmean_labels.vol         denoiser classify ... --labels
    data/pasted/Sample3_resin                    python3 run/paste_in_resin.py paste
    data/pasted/Sample3_resin_zmean_r8           denoiser run --method zmean --radius 8 on it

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
LABELS = "data/labels/Sample3_zmean_labels.vol"
PASTED = "data/pasted/Sample3_resin"
PASTED_ZMEAN = "data/pasted/Sample3_resin_zmean_r8"
BORDER_COLOUR = (255, 190, 0)
LABEL_COLOURS = [(0, 0, 0), (230, 40, 40), (90, 90, 90), (215, 215, 215)]  # outside, air, epoxy, glass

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
    # Step 4.4: the mean along z and its labels, a part of slice 1125 at
    # radius 300-700 from the rod axis, and a detail of it.
    "labels_slice": [(ZMEAN, "z", 1125, (500, 870, 400, 400), 1, 1),
                     (LABELS, "z", 1125, (500, 870, 400, 400), 1, 1)],
    "labels_detail": [(RAW, "z", 1125, (600, 1000, 120, 120), 1, 4),
                      (ZMEAN, "z", 1125, (600, 1000, 120, 120), 1, 4),
                      (LABELS, "z", 1125, (600, 1000, 120, 120), 1, 4)],
    # Decision point D: fibres along z, a section at y = 700 (about 370
    # voxels from the rod axis), x 950-1149, slices 800-1399; raw and mean
    # along z.
    "fibres_along_z": [(RAW, "y", 700, (950, 800, 200, 600), 1, 1),
                       (ZMEAN, "y", 700, (950, 800, 200, 600), 1, 1)],
    # Step 4.4: NLM against the mean along z in block b2 (an NLM run on
    # x 442-697, y 940-1195, slices 600-727): slice 664, a box of 150 x 150;
    # mean along z, its labels, NLM, its labels.
    "labels_nlm_vs_zmean": [(ZMEAN, "z", 664, (542, 1040, 150, 150), 1, 2),
                            (LABELS, "z", 664, (542, 1040, 150, 150), 1, 2),
                            ("data/filtered/nlm_b2", "z", 64, (100, 100, 150, 150), 1, 2),
                            ("data/labels/nlm_b2_labels.vol", "z", 64, (100, 100, 150, 150), 1, 2)],
    # Step 4.5: the largest pocket candidate (12,721 voxels, centre x 265,
    # y 1090, slice 1127): raw and mean along z in slice 1127, and a section
    # at y = 1090 over slices 1007-1246.
    "pocket_largest_slice": [(RAW, "z", 1127, (185, 1010, 160, 160), 1, 2),
                             (ZMEAN, "z", 1127, (185, 1010, 160, 160), 1, 2)],
    "pocket_largest_section": [(RAW, "y", 1090, (185, 1007, 160, 240), 1, 2),
                               (ZMEAN, "y", 1090, (185, 1007, 160, 240), 1, 2)],
    # Step 4.5: a candidate of 2,798 voxels (x 543, y 1113, slice 659) in NLM
    # block b2: raw, mean along z and NLM.
    "pocket_nlm": [(RAW, "z", 659, (493, 1063, 100, 100), 1, 3),
                   (ZMEAN, "z", 659, (493, 1063, 100, 100), 1, 3),
                   ("data/filtered/nlm_b2", "z", 59, (51, 123, 100, 100), 1, 3)],
    # Step 4.6: the two candidates that pass the bubble test (ids 11 and 26
    # of run/pockets/sample3_pockets.csv) and a tube 8 voxels wide pasted
    # into a resin channel (bubble 160 of run/bubbles/resin_bubbles.csv) for comparison: a slice
    # through each (raw, mean along z) and a section along z over 100 slices
    # around it (mean along z).
    "void_candidate_11": [(RAW, "z", 1838, (898, 453, 100, 100), 1, 3),
                          (ZMEAN, "z", 1838, (898, 453, 100, 100), 1, 3),
                          (ZMEAN, "y", 503, (898, 1788, 100, 100), 1, 3)],
    "void_candidate_26": [(RAW, "z", 449, (1445, 1410, 100, 100), 1, 3),
                          (ZMEAN, "z", 449, (1445, 1410, 100, 100), 1, 3),
                          (ZMEAN, "y", 1460, (1445, 399, 100, 100), 1, 3)],
    "pasted_tube": [(PASTED, "z", 1305, (760, 1395, 100, 100), 1, 3),
                    (PASTED_ZMEAN, "z", 1305, (760, 1395, 100, 100), 1, 3),
                    (PASTED_ZMEAN, "y", 1445, (760, 1255, 100, 100), 1, 3)],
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
    """Return (vol path, (width, height, depth)) of a scan folder or a .vol file."""
    if folder.endswith(".vol"):
        vgis = [os.path.join(REPO_ROOT, os.path.splitext(folder)[0] + ".vgi")]
    else:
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
    """Return the panel as rows of grey levels 0...255, or of labels 0...3
    for a label volume (8-bit)."""
    vol, (w, h, d) = open_scan(scan)
    labels = scan.endswith(".vol")
    size = 1 if labels else 2
    c0, r0, cols, rows = box
    lo, hi = WINDOW
    scale = 255.0 / (hi - lo)
    out = []
    with open(vol, "rb") as f:
        for r in range(r0, r0 + rows, step):
            if plane == "z":
                f.seek(((position * h + r) * w + c0) * size)
            else:
                f.seek(((r * h + position) * w + c0) * size)
            if labels:
                out.append(list(f.read(cols)[::step]))
                continue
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
    colour = any(len(panel) > 6 or panel[0].endswith(".vol") for panel in panels)
    images = []
    for s, p, pos, box, step, zoom, *region in panels:
        grey = read_panel(s, p, pos, box, step)
        if s.endswith(".vol"):
            grey = [[LABEL_COLOURS[v] for v in line] for line in grey]
        elif colour:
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
