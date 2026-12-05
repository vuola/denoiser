"""Paste artificial air bubbles into a copy of the raw scan (step 4.6).

Each bubble is a ball, an ellipsoid long along z or a straight tube along z, cut out of the air in
the bore hole and pasted into the rod: its voxels take the raw values of a
block of bore-hole air, shifted from the bore-hole air level to the air
level at the bubble's place (calibration, step 4.3). The bubble edge is
blended over one voxel, about the blur of the scan. The bubbles replace
whatever lies there, fibres and epoxy alike.

The copy is then searched like the scan itself (denoiser pockets), and
run/bubble_test.py measures the bubbles found the same way as the real
candidates. Bubbles of known size and darkness in the real noise and the
real fibre structure show what the search finds and how a true bubble
looks to the measures.

Places are drawn at random (fixed seed) within the analysis region, at
least 10 voxels inside its border, 60 voxels apart from each other and 40
voxels from every real candidate of 100 voxels or more.

Usage (from the repository root; writes a 24 GB copy into data/pasted/):
    python run/paste_bubbles.py

Writes run/bubbles/pasted_bubbles.csv (one line per bubble).
Needs only the Python standard library.
"""

import array
import csv
import math
import os
import random
import shutil
import sys

RAW = "data/RAW/Sample3/Sample3_.vol"
OUT_DIR = "data/pasted/Sample3_bubbles"
OUT_NAME = "Sample3_bubbles"
LEVELS = "run/calibration/sample3_levels.csv"
REGION = "run/region/sample3_region.txt"
POCKETS = "run/pockets/sample3_pockets.csv"
LIST = "run/bubbles/pasted_bubbles.csv"
SIZE = (2284, 2284, 2304)
VGI = """{{volume1}}
[representation]
size = {w} {h} {d}
bitsperelement = 16
datatype = unsigned integer
datarange = 0 65535
[file1]
FileFormat = raw
Size = {w} {h} {d}
Name = {name}.vol
bitsperelement = 16
datatype = unsigned integer
datarange = 0 65535
{{volumeprimitive9}}
[geometry]
resolution = 0.002500 0.002500 0.002500
unit = mm
"""

# (width in voxels, length along z in voxels, how many, shape): balls and
# ellipsoids long along z, and straight tubes along z (round in the slice,
# flat ends), like a thin void along the fibres.
SHAPES = ([(d, d, 8, "ellipsoid") for d in (4, 6, 8, 10, 12, 16, 20, 24, 32)] +
          [(d, 3 * d, 8, "ellipsoid") for d in (6, 8, 12, 16)] +
          [(d, 64, 8, "tube") for d in (4, 6, 8, 12)])
BORE_SLICES = (300, 1400)   # bore-hole air below the body in the upper bore hole
BORE_RADIUS = 110           # source blocks lie within this distance of the bore axis
SEED = 46


def read_region():
    r = {}
    for line in open(REGION):
        if "=" in line:
            k, v = line.split("=", 1)
            r[k.strip()] = [float(t) for t in v.split()]
    return r


def axis_at(axis, z):
    return axis[0] + axis[2] * z, axis[1] + axis[3] * z


class Levels:
    """Air level and bore-hole air level from the calibration table: linear
    in z and radius between cell centres, the nearest sector."""

    def __init__(self):
        rows = list(csv.DictReader(open(LEVELS)))
        self.cells = {}
        self.bore = []
        for r in rows:
            if r["kind"] == "cell" and r["air"]:
                key = (int(r["first_slice"]), float(r["r_inner"]), float(r["a_inner"]))
                self.cells[key] = (int(r["last_slice"]), float(r["r_outer"]), float(r["a_outer"]), float(r["air"]))
            elif r["kind"] == "bore_air":
                self.bore.append((int(r["first_slice"]), int(r["last_slice"]), float(r["air"])))
        self.slabs = sorted({(k[0], v[0]) for k, v in self.cells.items()})
        self.rings = sorted({(k[1], v[1]) for k, v in self.cells.items()})
        self.sectors = sorted({(k[2], v[2]) for k, v in self.cells.items()})

    def bore_air(self, z):
        for z0, z1, a in self.bore:
            if z0 <= z <= z1:
                return a
        raise ValueError(z)

    @staticmethod
    def _bracket(centres, v):
        if v <= centres[0]:
            return 0, 0, 0.0
        if v >= centres[-1]:
            return len(centres) - 1, len(centres) - 1, 0.0
        for i in range(len(centres) - 1):
            if centres[i] <= v <= centres[i + 1]:
                return i, i + 1, (v - centres[i]) / (centres[i + 1] - centres[i])

    def air(self, z, r, angle):
        sector = next(s for s in self.sectors if s[0] <= angle < s[1])[0]
        zc = [0.5 * (a + b) for a, b in self.slabs]
        rc = [0.5 * (a + b) for a, b in self.rings]
        i0, i1, fz = self._bracket(zc, z)
        j0, j1, fr = self._bracket(rc, r)
        value = 0.0
        for i, wz in ((i0, 1 - fz), (i1, fz)):
            for j, wr in ((j0, 1 - fr), (j1, fr)):
                cell = self.cells.get((self.slabs[i][0], self.rings[j][0], sector))
                if cell is None:  # a cell without levels: the nearest ring that has them
                    ring = min((k for k in self.cells if k[0] == self.slabs[i][0] and k[2] == sector),
                               key=lambda k: abs(k[1] - self.rings[j][0]))
                    cell = self.cells[ring]
                value += wz * wr * cell[3]
        return value


def read_box(f, x0, y0, z0, nx, ny, nz):
    w, h, _ = SIZE
    out = []
    for z in range(z0, z0 + nz):
        for y in range(y0, y0 + ny):
            f.seek(((z * h + y) * w + x0) * 2)
            a = array.array("H")
            a.frombytes(f.read(nx * 2))
            if sys.byteorder != "little":
                a.byteswap()
            out.append(a)
    return out


def write_box(f, x0, y0, z0, nx, ny, nz, rows):
    w, h, _ = SIZE
    k = 0
    for z in range(z0, z0 + nz):
        for y in range(y0, y0 + ny):
            a = rows[k]
            k += 1
            if sys.byteorder != "little":
                a = array.array("H", a)
                a.byteswap()
            f.seek(((z * h + y) * w + x0) * 2)
            f.write(a.tobytes())


def main():
    region = read_region()
    rod, bore = region["rod axis"], region["bore axis"]
    z_first, z_last = (int(v) for v in region["slices"])
    outer = region["rod radius"][0] - region["surface band"][0]
    bore_excl = region["bore exclusion radius"][0]
    levels = Levels()
    real = [(float(p["x"]), float(p["y"]), float(p["z"])) for p in csv.DictReader(open(POCKETS))
            if int(p["voxels"]) >= 100]
    rng = random.Random(SEED)

    bubbles = []
    for width, length, count, shape in SHAPES:
        for _ in range(count):
            a, c = width / 2.0, length / 2.0
            for _attempt in range(10000):
                z = rng.uniform(z_first + c + 10, z_last - c - 10)
                rx, ry = axis_at(rod, z)
                r = math.sqrt(rng.uniform((bore_excl + 60) ** 2, (outer - a - 10) ** 2))
                t = rng.uniform(0, 2 * math.pi)
                x, y = rx + r * math.cos(t), ry + r * math.sin(t)
                bx, by = axis_at(bore, z)
                if math.hypot(x - bx, y - by) < bore_excl + a + 10:
                    continue
                if any(math.dist((x, y, z), b[:3]) < 60 + 0.5 * (length + b[4]) for b in bubbles):
                    continue
                if any(math.dist((x, y, z), p) < 40 + c for p in real):
                    continue
                break
            else:
                raise RuntimeError("no place found")
            angle = math.degrees(math.atan2(y - ry, x - rx)) % 360
            bubbles.append((round(x), round(y), round(z), width, length, r, angle, shape))

    vol = os.path.join(OUT_DIR, OUT_NAME + ".vol")
    os.makedirs(OUT_DIR, exist_ok=True)
    print("copying the scan ...")
    shutil.copyfile(RAW, vol)
    with open(os.path.join(OUT_DIR, OUT_NAME + ".vgi"), "w", newline="\n") as f:
        f.write(VGI.format(w=SIZE[0], h=SIZE[1], d=SIZE[2], name=OUT_NAME))

    os.makedirs(os.path.dirname(LIST), exist_ok=True)
    with open(vol, "r+b") as f, open(LIST, "w", newline="") as out:
        out.write("id,x,y,z,width,length,shape,voxels,radius,angle,air,source_x,source_y,source_z\n")
        for k, (x, y, z, width, length, r, angle, shape) in enumerate(bubbles, 1):
            a, c = width / 2.0, length / 2.0
            nx = ny = int(math.ceil(a)) * 2 + 3
            nz = int(math.ceil(c)) * 2 + 3
            x0, y0, z0 = x - nx // 2, y - ny // 2, z - nz // 2
            # Source block of bore-hole air.
            while True:
                sz = rng.randint(BORE_SLICES[0], BORE_SLICES[1] - nz)
                bx, by = axis_at(bore, sz + nz // 2)
                t, rr = rng.uniform(0, 2 * math.pi), rng.uniform(0, BORE_RADIUS - 0.75 * nx)
                sx, sy = round(bx + rr * math.cos(t)) - nx // 2, round(by + rr * math.sin(t)) - ny // 2
                break
            source = read_box(f, sx, sy, sz, nx, ny, nz)
            target = read_box(f, x0, y0, z0, nx, ny, nz)
            air = levels.air(z, r, angle)
            shift = air - levels.bore_air(sz + nz // 2)
            inside = 0
            row = 0
            for dz in range(nz):
                for dy in range(ny):
                    t_row, s_row = target[row], source[row]
                    row += 1
                    for dx in range(nx):
                        px, py, pz = x0 + dx - x, y0 + dy - y, z0 + dz - z
                        if shape == "tube":
                            depth = min(a - math.sqrt(px * px + py * py), c - abs(pz))  # inside the surface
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
            out.write(f"{k},{x},{y},{z},{width},{length},{shape},{inside},{r:.1f},{angle:.1f},{air:.0f},{sx},{sy},{sz}\n")
    print(f"{len(bubbles)} bubbles pasted; list {LIST}")


if __name__ == "__main__":
    main()
