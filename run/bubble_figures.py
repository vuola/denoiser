"""Data of the bubble-test charts (step 4.6), for pgfplots in the submittal.

Writes into latex/figures/:

    bubble_roundness.dat   roundness of the candidates of 2 000 voxels or
                           more (row 1, group candidate) and of the pasted
                           bubbles found (row 0, group pasted), one dot
                           each, with a small vertical offset where dots
                           would overlap; the chart colours by group, not
                           by height
    bubble_scatter.dat     darkness (20-slice check, %) against roundness
                           for every candidate of 500 voxels or more and
                           every pasted bubble long enough for the check;
                           class: tube, ellipsoid, large (candidate of
                           2 000 voxels or more), small (500-1 999); label:
                           the id of candidates darker than 75 % with 20
                           checks or more, else empty ({}); anchor: where
                           the label sits against its dot (LABEL_ANCHOR),
                           so that the labels of the dark cluster do not
                           overlap
    bubble_corner.dat      the corner where the pasted tubes lie: from the
                           lowest 5 % of their roundness and darkness up

Reads run/bubbles/bubble_test.csv (run/bubble_test.py) and
run/bubbles/pasted_bubbles.csv. The charts themselves are drawn in
latex/submittal/07_air_pockets.tex.

Usage (from the repository root):
    python run/bubble_figures.py
Needs only the Python standard library.
"""

import csv
import os

TABLE = "run/bubbles/bubble_test.csv"
BUBBLES = "run/bubbles/pasted_bubbles.csv"
OUT = "latex/figures"
# TikZ anchor of a label against its dot, as an angle (0 east: the label
# sits to the left of its dot; 90 north: below; 45 north east: below left;
# 225 south west: above right; 315 south east: above left); chosen by eye
# for the dark candidates, which lie close together
LABEL_ANCHOR = {"11": 90, "26": 225, "35": 0, "424": 90}


def roundness_rows(rows):
    """(roundness, height, group) for the dot strip; overlapping dots stacked."""
    out = []
    groups = ((1, "candidate", [float(r["roundness"]) for r in rows if r["kind"] == "candidate" and int(r["voxels"]) >= 2000]),
              (0, "pasted", [float(r["roundness"]) for r in rows if r["kind"] == "pasted" and r["found"] == "1"]))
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


def scatter_rows(rows, shapes):
    out = []
    for r in rows:
        if not r["darkness"]:
            continue
        if r["kind"] == "pasted":
            cls = "tube" if shapes[r["id"]] == "tube" else "ellipsoid"
            label = "{}"
        else:
            cls = "large" if int(r["voxels"]) >= 2000 else "small"
            dark = 100 * float(r["darkness"])
            label = r["id"] if int(r["checks"]) >= 20 and dark >= 75 else "{}"
        out.append((float(r["roundness"]), 100 * float(r["darkness"]), cls, label))
    return out


def main():
    rows = list(csv.DictReader(open(TABLE)))
    shapes = {b["id"]: b["shape"] for b in csv.DictReader(open(BUBBLES))}

    with open(os.path.join(OUT, "bubble_roundness.dat"), "w", newline="\n") as f:
        f.write("roundness row group\n")
        for v, y, group in roundness_rows(rows):
            f.write(f"{v:.3f} {y:.3f} {group}\n")

    pts = scatter_rows(rows, shapes)
    with open(os.path.join(OUT, "bubble_scatter.dat"), "w", newline="\n") as f:
        f.write("roundness darkness class label anchor\n")
        for r, d, cls, label in pts:
            anchor = LABEL_ANCHOR.get(label, 0)
            f.write(f"{r:.3f} {d:.1f} {cls} {label} {anchor}\n")

    tubes = [p for p in pts if p[2] == "tube"]
    rs = sorted(p[0] for p in tubes)
    ds = sorted(p[1] for p in tubes)
    with open(os.path.join(OUT, "bubble_corner.dat"), "w", newline="\n") as f:
        f.write("roundness darkness\n")
        f.write(f"{rs[int(0.05 * (len(rs) - 1))]:.3f} {ds[int(0.05 * (len(ds) - 1))]:.1f}\n")

    for name in ("bubble_roundness.dat", "bubble_scatter.dat", "bubble_corner.dat"):
        print(os.path.join(OUT, name))


if __name__ == "__main__":
    main()
