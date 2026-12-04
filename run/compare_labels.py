#!/usr/bin/env python3
"""Compare the labels of two filter methods in boxes of the scan (step 4.4).

For each box, the label volume of an NLM run on that box (denoiser classify
--labels with --origin) is compared voxel by voxel with the same box of the
label volume of the whole scan filtered by the mean along z. Only voxels of
the analysis region (label > 0) count. Printed per box: voxels, the share of
air, epoxy and glass for both methods, the share of voxels with the same
label, and the table of NLM label against mean-along-z label.

Usage (from the repository root):
    python run/compare_labels.py data/labels/Sample3_zmean_labels.vol \\
        BOX_LABELS.vol X Y Z [BOX_LABELS.vol X Y Z ...]

Label volumes are 8-bit with a .vgi file that gives the size. Needs only
the Python standard library.
"""

import os
import sys

NAMES = ["air", "epoxy", "glass"]


def size_of(vol):
    vgi = os.path.splitext(vol)[0] + ".vgi"
    with open(vgi, encoding="latin-1") as f:
        for line in f:
            key, _, value = line.partition("=")
            if key.strip().lower() == "size":
                return tuple(int(v) for v in value.split())
    raise RuntimeError(f"{vgi}: no size")


def compare(whole, box, origin):
    W, H, _ = size_of(whole)
    w, h, d = size_of(box)
    x0, y0, z0 = origin
    table = [[0] * 4 for _ in range(4)]  # [nlm][zmean]
    with open(whole, "rb") as fw, open(box, "rb") as fb:
        for z in range(d):
            for y in range(h):
                fb.seek((z * h + y) * w)
                b = fb.read(w)
                fw.seek(((z0 + z) * H + y0 + y) * W + x0)
                a = fw.read(w)
                for p, q in zip(b, a):
                    table[p][q] += 1
    return table


def main(argv):
    if len(argv) < 5 or (len(argv) - 1) % 4:
        print(__doc__)
        return 1
    whole = argv[0]
    for k in range(1, len(argv), 4):
        box = argv[k]
        origin = tuple(int(v) for v in argv[k + 1:k + 4])
        t = compare(whole, box, origin)
        n = sum(t[p][q] for p in range(1, 4) for q in range(1, 4))
        outside = sum(t[0][1:]) + sum(t[p][0] for p in range(1, 4))
        print(f"{os.path.basename(box)} at {origin}: {n} voxels in the region"
              + (f" ({outside} where only one is inside: error)" if outside else ""))
        if n == 0:
            continue
        nlm = [sum(t[p][1:]) / n for p in range(1, 4)]
        zm = [sum(t[p][q] for p in range(1, 4)) / n for q in range(1, 4)]
        same = sum(t[p][p] for p in range(1, 4)) / n
        print("  share        " + "  ".join(f"{s:>7}" for s in NAMES))
        print("  nlm          " + "  ".join(f"{100 * v:6.2f}%" for v in nlm))
        print("  zmean        " + "  ".join(f"{100 * v:6.2f}%" for v in zm))
        print(f"  same label   {100 * same:6.2f}%")
        print("  nlm \\ zmean  " + "  ".join(f"{s:>7}" for s in NAMES))
        for p in range(1, 4):
            print(f"  {NAMES[p - 1]:<12} " + "  ".join(f"{100 * t[p][q] / n:6.2f}%" for q in range(1, 4)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
