"""Data of the bubble-test charts (step 4.6), for pgfplots in the submittal.

Writes into latex/figures/:

    bubble_roundness.dat   roundness of the candidates of 2 000 voxels or
                           more (row 1, group candidate) and of the pasted
                           bubbles found (row 0, group pasted; all pasted
                           bubbles here are those pasted into resin, see
                           below), one dot
                           each, with a small vertical offset where dots
                           would overlap; the chart colours by group, not
                           by height
    bubble_scatter.dat     darkness (20-slice check, %) against roundness
                           for every candidate of 500 voxels or more and
                           every pasted bubble long enough for the check;
                           class: tube, ellipsoid, large (candidate of
                           2 000 voxels or more), small (500-1 999); label:
                           the id of candidates darker than 75 % with 20
                           checks or more, else empty ({})
    bubble_labels.dat      the labelled candidates of bubble_scatter.dat:
                           their dot, the step from the dot to the label
                           (LABEL_AT, chosen by eye in the free space of
                           the chart) and the label; the chart draws a
                           thin line from dot to label, so that the labels
                           stay readable beside the dense pasted bubbles
    bubble_corner.dat      the corner where the pasted tubes lie: from the
                           lowest 5 % of their roundness and darkness up
    darkness_dots.dat      darkness (%) of every candidate and every pasted
                           tube and ellipsoid with 20 readings or more, one dot each; row: the line of the
                           darkness scale (SCALE_ROWS); group: candidate
                           or pasted
    darkness_bands.dat     per line of the darkness scale: 5 %, median and
                           95 % of the darkness and the count; the resin
                           and bore-air lines come from the null test
                           (straight tubes at random, not selected by the
                           search), bore air only below slice AIR_Z_MAX

Reads the candidates from run/bubbles/bubble_test.csv (run/bubble_test.py),
the pasted bubbles from run/bubbles/gap_bubble_test.csv (balls of 25-50 um
in resin gaps, run/paste_in_gaps.py) and run/bubbles/resin_bubble_test.csv
(small balls, ellipsoids and tubes in resin, run/paste_in_resin.py), and
the null test from run/bubbles/null_check.csv (run/null_check.py). The
first pasting (run/paste_bubbles.py, mostly over fibres) is no longer used. The charts themselves are drawn in
latex/submittal/07_air_pockets.tex.

Usage (from the repository root):
    python run/bubble_figures.py
Needs only the Python standard library.
"""

import csv
import os

TABLE = "run/bubbles/bubble_test.csv"
GAP_TABLE = "run/bubbles/gap_bubble_test.csv"
RESIN_TABLE = "run/bubbles/resin_bubble_test.csv"
NULL = "run/bubbles/null_check.csv"
# lines of the darkness scale, top to bottom (the chart reverses y)
SCALE_ROWS = {"air": 1, "tube": 2, "ellipsoid": 3, "candidate": 4, "resin": 5}
MIN_READINGS = 20
# above this slice the fixed bore-air level reads the bore air too dark
# (docs/log.md, chapter 25)
AIR_Z_MAX = 1450
OUT = "latex/figures"
# where the label of a dark candidate sits, in chart units (roundness,
# darkness %), chosen by eye in the free space of the chart
LABEL_AT = {"2": (0.66, 100), "11": (0.74, 135), "26": (0.84, 140), "35": (0.66, 70), "424": (0.93, 130)}


def pasted_rows():
    """The pasted bubbles found: shape (ball, ellipsoid or tube), width, length, roundness, darkness, checks."""
    out = []
    for r in csv.DictReader(open(GAP_TABLE)):
        if r["found"] == "1":
            out.append(dict(r, shape="ball", length=r["width"]))
    for r in csv.DictReader(open(RESIN_TABLE)):
        if r["found"] == "1":
            shape = "ball" if r["shape"] == "ellipsoid" and r["width"] == r["length"] else r["shape"]
            out.append(dict(r, shape=shape))
    return out


def roundness_rows(rows, pasted):
    """(roundness, height, group) for the dot strip; overlapping dots stacked."""
    out = []
    groups = ((1, "candidate", [float(r["roundness"]) for r in rows if r["kind"] == "candidate" and int(r["voxels"]) >= 2000]),
              (0, "pasted", [float(r["roundness"]) for r in pasted]))
    for row, group, values in groups:
        placed = []
        for v in sorted(values):
            k = 0
            while any(abs(v - pv) < 0.008 and k == pk for pv, pk in placed):
                k += 1
            placed.append((v, k))
            offset = (k % 2 * 2 - 1) * ((k + 1) // 2) * 0.06
            out.append((v, row + offset, group))
    return out


def scatter_rows(rows, pasted):
    out = []
    for r in pasted:
        if r["darkness"]:
            cls = "tube" if r["shape"] == "tube" else "ellipsoid"
            out.append((float(r["roundness"]), 100 * float(r["darkness"]), cls, "{}"))
    for r in rows:
        if not r["darkness"] or r["kind"] != "candidate":
            continue
        else:
            cls = "large" if int(r["voxels"]) >= 2000 else "small"
            dark = 100 * float(r["darkness"])
            label = r["id"] if int(r["checks"]) >= 20 and dark >= 75 else "{}"
        out.append((float(r["roundness"]), 100 * float(r["darkness"]), cls, label))
    return out


def quantile(values, p):
    v = sorted(values)
    i = p * (len(v) - 1)
    a = int(i)
    b = min(a + 1, len(v) - 1)
    return v[a] + (v[b] - v[a]) * (i - a)


def scale_groups(rows, pasted, null_rows):
    """Darkness (%) per line of the darkness scale."""
    groups = {k: [] for k in SCALE_ROWS}
    for r in rows:
        if r["kind"] == "candidate" and r["darkness"] and int(r["checks"]) >= MIN_READINGS:
            groups["candidate"].append(100 * float(r["darkness"]))
    for r in pasted:
        if r["darkness"] and int(r["checks"]) >= MIN_READINGS and r["shape"] in groups:
            groups[r["shape"]].append(100 * float(r["darkness"]))
    for r in null_rows:
        if int(r["checks"]) < MIN_READINGS:
            continue
        if r["arm"] == "epoxy":
            groups["resin"].append(100 * float(r["darkness"]))
        elif r["arm"] == "air" and float(r["z0"]) < AIR_Z_MAX:
            groups["air"].append(100 * float(r["darkness"]))
    return groups


def main():
    rows = list(csv.DictReader(open(TABLE)))
    pasted = pasted_rows()

    with open(os.path.join(OUT, "bubble_roundness.dat"), "w", newline="\n") as f:
        f.write("roundness row group\n")
        for v, y, group in roundness_rows(rows, pasted):
            f.write(f"{v:.3f} {y:.3f} {group}\n")

    pts = scatter_rows(rows, pasted)
    with open(os.path.join(OUT, "bubble_scatter.dat"), "w", newline="\n") as f:
        f.write("roundness darkness class label\n")
        for r, d, cls, label in pts:
            f.write(f"{r:.3f} {d:.1f} {cls} {label}\n")
    with open(os.path.join(OUT, "bubble_labels.dat"), "w", newline="\n") as f:
        f.write("roundness darkness u v label\n")
        for r, d, cls, label in pts:
            if label != "{}":
                lx, ly = LABEL_AT[label]
                f.write(f"{r:.3f} {d:.1f} {lx - r:.3f} {ly - d:.1f} {label}\n")

    tubes = [p for p in pts if p[2] == "tube"]
    rs = sorted(p[0] for p in tubes)
    ds = sorted(p[1] for p in tubes)
    with open(os.path.join(OUT, "bubble_corner.dat"), "w", newline="\n") as f:
        f.write("roundness darkness\n")
        f.write(f"{rs[int(0.05 * (len(rs) - 1))]:.3f} {ds[int(0.05 * (len(ds) - 1))]:.1f}\n")

    groups = scale_groups(rows, pasted, list(csv.DictReader(open(NULL))))
    with open(os.path.join(OUT, "darkness_dots.dat"), "w", newline="\n") as f:
        f.write("darkness row group\n")
        for key in ("candidate", "ellipsoid", "tube"):
            group = "candidate" if key == "candidate" else "pasted"
            for d in groups[key]:
                f.write(f"{d:.1f} {SCALE_ROWS[key]} {group}\n")
    with open(os.path.join(OUT, "darkness_bands.dat"), "w", newline="\n") as f:
        f.write("row low median high count\n")
        for key, row in SCALE_ROWS.items():
            v = groups[key]
            f.write(f"{row} {quantile(v, 0.05):.1f} {quantile(v, 0.5):.1f} {quantile(v, 0.95):.1f} {len(v)}\n")

    for name in ("bubble_roundness.dat", "bubble_scatter.dat", "bubble_labels.dat", "bubble_corner.dat",
                 "darkness_dots.dat", "darkness_bands.dat"):
        print(os.path.join(OUT, name))


if __name__ == "__main__":
    main()
