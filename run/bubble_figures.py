"""Charts of the bubble test (step 4.6) as SVG, into latex/figures/.

    bubble_roundness.svg   roundness of the candidates of 2 000 voxels or
                           more and of the pasted bubbles found, one dot each
    bubble_scatter.svg     darkness (20-slice check) against roundness for
                           every candidate and pasted bubble long enough for
                           the check, with the corner where the pasted tubes
                           lie; dark candidates with 20 checks or more
                           are labelled with their id

Reads run/bubbles/bubble_test.csv (run/bubble_test.py).
Usage (from the repository root):
    python run/bubble_figures.py
Needs only the Python standard library.
"""

import csv
import os

TABLE = "run/bubbles/bubble_test.csv"
BUBBLES = "run/bubbles/pasted_bubbles.csv"
OUT = "latex/figures"
INK, MUTED, GRID = "#222222", "#777777", "#dddddd"
CANDIDATE, CANDIDATE_SMALL, BUBBLE, TUBE, CORNER = "#d0573a", "#e8b3a5", "#7fa6d6", "#1f4f8f", "#e3edf8"
FONT = 'font-family="Helvetica, Arial, sans-serif"'


def svg(width, height, body):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}">\n<rect width="{width}" height="{height}" fill="white"/>\n'
            + "\n".join(body) + "\n</svg>\n")


def text(x, y, s, size=13, anchor="middle", colour=INK, extra=""):
    return f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}" fill="{colour}" {FONT} {extra}>{s}</text>'


def roundness_strip(rows):
    cands = sorted(float(r["roundness"]) for r in rows if r["kind"] == "candidate" and int(r["voxels"]) >= 2000)
    bubbles = sorted(float(r["roundness"]) for r in rows if r["kind"] == "pasted" and r["found"] == "1")
    w, h, left, right = 640, 230, 150, 30
    lo, hi = 0.4, 1.0
    X = lambda v: left + (v - lo) / (hi - lo) * (w - left - right)
    body = []
    for t in [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]:
        body.append(f'<line x1="{X(t):.1f}" y1="30" x2="{X(t):.1f}" y2="170" stroke="{GRID}"/>')
        body.append(text(X(t), 190, f"{t:.1f}", 12, colour=MUTED))
    body.append(text((left + w - right) / 2, 218, "roundness: area / area of the rubber-band outline", 13))
    for label, values, colour, y in (("candidates, 2 000 voxels or more", cands, CANDIDATE, 70),
                                     ("pasted bubbles found", bubbles, BUBBLE, 130)):
        body.append(text(left - 12, y + 4, label.split(",")[0], 13, "end"))
        if "," in label:
            body.append(text(left - 12, y + 20, label.split(", ")[1], 11, "end", MUTED))
        # dots, stacked where they would overlap
        placed = []
        for v in values:
            x = X(v)
            k = 0
            while any(abs(x - px) < 7 and k == pk for px, pk in placed):
                k += 1
            placed.append((x, k))
            yy = y + (k % 2 * 2 - 1) * ((k + 1) // 2) * 7
            body.append(f'<circle cx="{x:.1f}" cy="{yy:.1f}" r="3.5" fill="{colour}" fill-opacity="0.85"/>')
    return svg(w, h, body)


def scatter(rows, shapes):
    pts = []
    for r in rows:
        if not r["darkness"]:
            continue
        if r["kind"] == "pasted":
            kind = "tube" if shapes[r["id"]] == "tube" else "bubble"
        else:
            kind = "large" if int(r["voxels"]) >= 2000 else "small"
        label = r["id"] if r["kind"] != "pasted" and int(r["checks"]) >= 20 else ""  # labelled if 20 checks or more
        pts.append((float(r["roundness"]), 100 * float(r["darkness"]), kind, label))
    bub = [p for p in pts if p[2] == "tube"]
    w, h, left, right, top, bottom = 640, 480, 70, 170, 20, 60
    xlo, xhi, ylo, yhi = 0.4, 1.0, -40, 160
    X = lambda v: left + (v - xlo) / (xhi - xlo) * (w - left - right)
    Y = lambda v: top + (yhi - v) / (yhi - ylo) * (h - top - bottom)
    body = []
    # the bubble corner: from the lowest 5 % of the pasted tubes upward
    if bub:
        rs = sorted(p[0] for p in bub)
        ds = sorted(p[1] for p in bub)
        r0 = rs[int(0.05 * (len(rs) - 1))]
        d0 = ds[int(0.05 * (len(ds) - 1))]
        body.append(f'<rect x="{X(r0):.1f}" y="{Y(yhi):.1f}" width="{X(xhi) - X(r0):.1f}" '
                    f'height="{Y(d0) - Y(yhi):.1f}" fill="{CORNER}"/>')
        body.append(text(X(xhi) - 6, Y(yhi) + 16, "bubble corner", 12, "end", TUBE))
    for t in range(-40, 161, 20):
        body.append(f'<line x1="{left}" y1="{Y(t):.1f}" x2="{w - right}" y2="{Y(t):.1f}" stroke="{GRID}"/>')
        body.append(text(left - 8, Y(t) + 4, f"{t} %", 11, "end", MUTED))
    for t in [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]:
        body.append(f'<line x1="{X(t):.1f}" y1="{top}" x2="{X(t):.1f}" y2="{h - bottom}" stroke="{GRID}"/>')
        body.append(text(X(t), h - bottom + 18, f"{t:.1f}", 11, colour=MUTED))
    for v, label in ((0, "epoxy"), (100, "air")):
        body.append(f'<line x1="{left}" y1="{Y(v):.1f}" x2="{w - right}" y2="{Y(v):.1f}" stroke="{MUTED}" '
                    f'stroke-dasharray="4 3"/>')
        body.append(text(w - right + 6, Y(v) + 4, label, 11, "start", MUTED))
    body.append(text((left + w - right) / 2, h - 16, "roundness", 13))
    body.append(text(18, (top + h - bottom) / 2, "darkness (20-slice check)", 13,
                     extra=f'transform="rotate(-90 18 {(top + h - bottom) / 2:.1f})"'))
    for kind, colour, rad in (("bubble", BUBBLE, 4), ("tube", TUBE, 4.5), ("small", CANDIDATE_SMALL, 3),
                              ("large", CANDIDATE, 4.5)):
        for r, d, k, ident in pts:
            if k == kind:
                cx, cy = X(r), Y(max(ylo, min(yhi, d)))
                if kind in ("bubble", "tube"):
                    body.append(f'<rect x="{cx - rad:.1f}" y="{cy - rad:.1f}" width="{2 * rad}" height="{2 * rad}" '
                                f'fill="{colour}" fill-opacity="0.85"/>')
                else:
                    body.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{rad}" fill="{colour}" fill-opacity="0.85"/>')
                if ident and d >= 75:
                    body.append(text(cx - 7, cy + 4, ident, 11, "end", INK))
    lx = w - right + 20
    legend = (("pasted tube", TUBE, 4.5, "square", "along z, 64 slices"),
              ("pasted ellipsoid", BUBBLE, 4, "square", "tapered ends"),
              ("candidate,", CANDIDATE, 4.5, "circle", "2 000 voxels or more"),
              ("candidate,", CANDIDATE_SMALL, 3, "circle", "500-1 999 voxels"))
    for i, (label, colour, rad, mark, note) in enumerate(legend):
        y = top + 60 + i * 40
        if mark == "square":
            body.append(f'<rect x="{lx - rad}" y="{y - rad}" width="{2 * rad}" height="{2 * rad}" fill="{colour}"/>')
        else:
            body.append(f'<circle cx="{lx}" cy="{y}" r="{rad}" fill="{colour}"/>')
        body.append(text(lx + 10, y + 4, label, 12, "start"))
        body.append(text(lx + 10, y + 19, note, 11, "start", MUTED))
    return svg(w, h, body)


def main():
    rows = list(csv.DictReader(open(TABLE)))
    shapes = {b["id"]: b["shape"] for b in csv.DictReader(open(BUBBLES))}
    for name, content in (("bubble_roundness.svg", roundness_strip(rows)),
                          ("bubble_scatter.svg", scatter(rows, shapes))):
        path = os.path.join(OUT, name)
        with open(path, "w", newline="\n") as f:
            f.write(content)
        print(path)


if __name__ == "__main__":
    main()
