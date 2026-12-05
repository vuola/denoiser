"""Grey levels and glass share by ring, as a data file for a chart.

Averages the calibration cells (run/calibration/sample3_levels.csv) and the
classification cells (run/classification/sample3_zmean.csv) over each ring
of 100 voxels around the rod axis, weighted by voxels, and writes

    latex/figures/levels_by_ring.dat

with the columns radius (centre of the ring, mm), epoxy, glass, air,
noise (grey-level counts) and glass share (%). The submittal draws it with
pgfplots (chapter 6). Epoxy is averaged over the cells where it was found.

Usage (from the repository root):
    python run/level_profile.py
Needs only the Python standard library.
"""

import collections
import csv

LEVELS = "run/calibration/sample3_levels.csv"
LABELS = "run/classification/sample3_zmean.csv"
OUT = "latex/figures/levels_by_ring.dat"
VOXEL_MM = 0.0025


def main():
    sums = collections.defaultdict(lambda: collections.defaultdict(float))
    for r in csv.DictReader(open(LEVELS)):
        if r["kind"] != "cell":
            continue
        ring, w = float(r["r_inner"]), int(r["voxels"])
        s = sums[ring]
        for f in ("glass", "air", "noise"):
            s[f] += w * float(r[f])
        s["w"] += w
        if r["epoxy"]:
            s["epoxy"] += w * float(r["epoxy"])
            s["w_epoxy"] += w
    shares = collections.defaultdict(lambda: [0, 0])
    for r in csv.DictReader(open(LABELS)):
        if r["kind"] == "cell":
            shares[float(r["r_inner"])][0] += int(r["glass"])
            shares[float(r["r_inner"])][1] += int(r["voxels"])
    with open(OUT, "w", newline="\n") as f:
        f.write("radius epoxy glass air noise glass_share\n")
        for ring in sorted(sums):
            s = sums[ring]
            g, n = shares[ring]
            f.write(f"{(ring + 50) * VOXEL_MM:.3f} {s['epoxy'] / s['w_epoxy']:.0f} {s['glass'] / s['w']:.0f} "
                    f"{s['air'] / s['w']:.0f} {s['noise'] / s['w']:.0f} {100 * g / n:.1f}\n")
    print(OUT)


if __name__ == "__main__":
    main()
