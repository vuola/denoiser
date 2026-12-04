# denoiser

Tools to find out whether the epoxy of a pultruded glass-fibre rod holds air
bubbles, from a micro-CT scan: reading the scan, noise estimate, denoising
filters (Non-Local Means and a mean along the fibres), and, in phase 4,
material classification and the search for air pockets.

This file is the current plan. The detailed record of every step
(measurements, reasons, superseded plans) is in [docs/log.md](docs/log.md).

## 1. Goal

Answer one question: **are there air bubbles in the epoxy?** Every step and
every test is kept only if it helps to answer it.

## 2. Data

| Item | Value |
|---|---|
| Scan | `Sample3`: 2284 × 2284 × 2304 voxels, 2.5 µm, 16-bit unsigned little-endian `.vol` with `.vgi`, 24 GB. No further scans will come |
| Rod | 5.19 mm diameter (radius 1038.5 voxels), fibres along the rod, the whole cross-section in view with air around it. Its axis is tilted 0.9° against z: centre (1137, 1067) in slice 250, (1164, 1077) in slice 2000. The surface comes within 28 voxels of the border of the slices |
| Fibres | 35–40 µm, about 15 voxels across, along z to within a few degrees: they move sideways by 0.03 voxels per slice (median; local waviness in random directions, no twist). The scan holds over the material specification |
| Glass share | 71.4 % of the analysis region (mean along z); 67 % next to the bore hole, 70–72 % elsewhere, the same along the scan. Datasheet: over 60 % |
| Bore hole | 0.98 mm (radius 197 voxels); axis tilted 1.2° against z, centre (1124, 1109) in slice 250 and (1159, 1122) in slice 2000, about 45 voxels from the rod axis; a damaged rim about 45 voxels wide around it. From slice 1560 upward it holds a faint body that is not air |
| Grey levels (mean along z) | Epoxy 15 290 near the bore hole to 15 820 near the surface, glass 19 030 to 19 760, air (from the ratio k) 14 320 to 14 820. Along the scan epoxy is stable to ±40, glass drops by about 180. Epoxy lies 1.0–1.2 noise units above air, glass 4.1–4.8 above epoxy. Per cell in `run/calibration/sample3_levels.csv` |
| Noise | 820–930 counts per voxel in the rod, lower towards the surface; 790–850 in the bore-hole air. Neighbours along z share 45 % of it |
| Usable slices | 250–2000; the ends of the scan are degraded |
| Storage | Scans in `data/RAW/`, local only and never in git |
| Test data | Two tracked 64³ crops of older 5 µm scans (`tests/data/`) and the synthetic rod phantom (`tests/phantom/`), for the unit tests and checks |

## 3. Method and decisions in force

| Topic | Decision |
|---|---|
| Noise estimate | Sigma from differences between voxels 4 apart along z (`denoiser noise`), because neighbouring voxels share noise |
| NLM filter | Fast version (running sums), single precision by default; double precision reproduces the brute-force reference exactly and is used for checks |
| NLM | Kept unchanged as a check, not as the filter method (decision point D): patch along z only (radius 8), search window 3 × 3 × 30, h = 0.4 σ, summed distance, rational weight. Run on a block around each pocket candidate (one minute per 256 × 256 × 128); no speed or GPU work |
| Mean along z | **The filter method** (decision point D): `denoiser run --method zmean --radius 8`, 17 slices, the whole of `Sample3` in about 4 minutes. It leaves 0.44 of the raw noise; glass and epoxy are then about 9.5 of these noise units apart, epoxy and air about 2.4. Fibres move by 0.44 voxels (median, 1.34 at most) over its column, less than the blur of the scan. It dilutes anything shorter along z than its window, so air pockets are searched in the raw data |
| Analysis region | Leaves out the bore hole and its rim (radius below 260 voxels from the bore-hole axis), the outer 100 voxels of the rod and the slices outside 250–2000. Both axes are straight lines fitted to the outlines measured along the scan. Stored in `run/region/sample3_region.txt` (written by `run/outlines.py`), read by every later step; 4.47 × 10⁹ voxels |
| Calibration | `denoiser calibrate`, in cells of 125 slices × rings of 100 voxels around the rod axis (112 cells). Epoxy and glass are the histogram peaks of the mean along z in each cell, noise the robust sigma of the raw scan. Air follows from them by the contrast ratio k = (glass − air) / (epoxy − air) = 4.91, measured against the bore-hole air in slices 250–1499 only (`--ratio-slices`), below the body in the bore hole. Later steps use the levels of the cell a voxel lies in |
| Classification | `denoiser classify`: glass at or above the midpoint between the local epoxy and glass levels, air below the midpoint between air and epoxy, epoxy in between; the levels of the calibration cells interpolated between the cell centres. The whole region is classified on the mean along z; NLM was compared on four blocks and gives the same labels for 96–97 % of the voxels. The air label of a single voxel is noise (the threshold lies 1.2 filtered noise units below epoxy) and is not evidence of air |
| Air pocket | A clear local cavity darker than the epoxy level of its calibration cell by at least 6 times the noise of its mean. Smallest size at the measured contrast of about 950 counts: about 11–12 voxels (28 µm) across; a pocket elongated along the fibres can be narrower. Step 4.6 sets the real limit. Smaller dark spots are reported as unresolved |
| Artefacts | Told apart from air pockets by the size limit, by checking each candidate on slice images, and by comparing the rate of candidates in the middle of the scan with the rate near its ends |
| Large volumes | Read and written piece by piece (slices for the mean along z, tiles with a margin for NLM); the scan does not fit in memory. Results equal those of filtering the whole scan at once |
| Filtering | One command, `denoiser run`, with the method as a setting; every run writes `run_record.txt` with every setting. NLM works on the stored values, so sigma and h are in stored units |

## 4. Plan

| Step | Content | Result |
|---|---|---|
| 4.5 | **Search for air pockets** in the raw data, relative to the local epoxy level, by the criterion of section 3; candidates listed with position, size, shape, mean and significance, and checked on slice images and on NLM of a block around each | List of air pockets: the answer to the goal |
| 4.6 | **Validation** on a phantom with the levels and noise of `Sample3` and cavities of known size | Smallest pocket found reliably; false alarms |
| 4.7 | Phase 4 report | `latex/phase4.tex`, PDF |
| 2 | **Refactor** the mean along z, classification and pocket search into documented, unit-tested functions; NLM kept in its present tested form; cross-platform comparison | Clean code base |
| 3 | **Final report**: method, results, user manual | `latex/report.tex`, PDF |

## 5. Build and use

```
make                      # program -> build/denoiser
make test                 # unit tests
make test SANITIZE=1      # with address and undefined-behaviour checks (Linux)
make bruteforce           # reference filter -> build/denoiser_bruteforce
make remote-test          # tests of the last commit on the second machine
make report               # phase report -> latex/phase1.pdf, built on the second machine
```

```
denoiser info    <scan>                     size, type, voxel size, statistics
denoiser crop    <scan> --roi X0 Y0 Z0 W H D --out DIR
denoiser profile <scan> --centre X Y        brightness against radius
denoiser noise   <scan> --roi X0 Y0 Z0 W H D
denoiser run     <scan> --out DIR [--roi ...] [--method zmean|nlm] [settings]
denoiser region  <scan> --region FILE       voxels in the analysis region
denoiser calibrate <filtered> --raw <scan> --region FILE --out CSV [--ratio-slices Z0 Z1]
                                            levels and noise per slab and ring
denoiser classify <filtered> --levels CSV --region FILE --out CSV [--labels FILE.vol]
                                            air, epoxy and glass per voxel
```

`<scan>` is a scan folder, its `.vgi` or its `.vol`; a raw file without
`.vgi` is described with `--raw W H D` (and `--type`, `--big-endian`,
`--header`). `denoiser --help` lists every option.

Tools: C++17, OpenMP, GNU make, doctest; Python scripts use only the
standard library. Builds and tests run on the Windows development machine
(MinGW) and on a second Linux machine with an NVIDIA GPU, SSH alias `gpu`.
No `-ffast-math`, so results compare between machines.

## 6. Workflow

- Work goes step by step through section 4. Each step ends with its results
  under "Awaiting review" below and in a chapter of `docs/log.md`, then
  stops until the results are reviewed.
- After review, the decisions go into sections 2–4, the step moves to
  section 8, and one commit per step goes to `main`. Commit and push only
  when asked.
- The repository holds no scan data, no lab paths and no details of the
  machines used; `ORIGINAL_CODE/` and `data/` (except `data/README.txt`)
  stay local.
- Figures for the reports go to `latex/figures/`, rendered from the scans
  by `python run/figures.py`. Reports are built to PDF on demand with
  `make report`; the PDFs are not tracked.
- Licence GPL-3; the code derives from Samuel Väisänen's C++ filter and the
  ImageJ plugin of Behnel and Wagner.

## 7. Awaiting review

Nothing.

## 8. Completed steps

| Step | Content | Log |
|---|---|---|
| 0.1 | Folder layout, build and tests | [ch. 3](docs/log.md#3-step-01--folder-layout-build-and-tests) |
| 0.2 | Original filter as reference program | [ch. 4](docs/log.md#4-step-02--the-original-filter-as-reference-program) |
| 0.3 | Phantom, scoring, brute-force filter | [ch. 6](docs/log.md#6-step-03--phantom-scoring-and-the-brute-force-filter) |
| 0.4 | Baseline: run time, memory, accuracy, phantom scores | [ch. 7](docs/log.md#7-step-04--baseline) |
| 1.1 | Scan reader, `denoiser info` | [ch. 8](docs/log.md#8-step-11--scan-reader) |
| 1.2 | Scan writer | [ch. 9](docs/log.md#9-step-12--scan-writer) |
| 1.3 | Crop, intensity mapping, brightness profile | [ch. 10](docs/log.md#10-step-13--pre-processing-and-brightness-drift) |
| 1.4 | Noise estimate | [ch. 11](docs/log.md#11-step-14--noise-estimate) |
| 1.5 | Filter settings, defaults for rods | [ch. 12](docs/log.md#12-step-15--filter-settings) |
| 1.6 | Fast NLM filter and its accuracy | [ch. 13](docs/log.md#13-step-16--the-fast-filter-and-its-accuracy) |
| — | First look at `Sample3`, plan revised for it | [ch. 14](docs/log.md#14-sample3--first-look-at-the-new-scan-and-plan-changes) |
| 1.7 | Mean along z; report figures | [ch. 15](docs/log.md#15-step-17--the-mean-along-z) |
| 1.8 | `denoiser run` with both methods and the run record | [ch. 16](docs/log.md#16-step-18--denoiser-run-and-the-run-record) |
| 1.9 | Phase 1 report, `latex/phase1.tex`; `make report` | [ch. 17](docs/log.md#17-step-19--phase-1-report) |
| 4.2 | Analysis region along tilted axes, `denoiser region` (step 4.1 folded into 4.2–4.3) | [ch. 18](docs/log.md#18-step-42--analysis-region) |
| 4.3 | Calibration per slab and ring, `denoiser calibrate`; the body in the upper bore hole | [ch. 19](docs/log.md#19-step-43--calibration) |
| 4.4 | Classification into air, epoxy and glass, `denoiser classify`; NLM compared on four blocks | [ch. 20](docs/log.md#20-step-44--classification) |
| D | Decision: mean along z (R = 8) is the filter method, NLM a check; phase 5 dropped; fibre drift measured | [ch. 21](docs/log.md#21-decision-point-d--nlm-or-mean-along-z) |
