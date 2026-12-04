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
| Fibres | 35–40 µm, about 15 voxels across, straight along z. The scan holds over the material specification |
| Bore hole | 0.98 mm (radius 197 voxels); axis tilted 1.2° against z, centre (1124, 1109) in slice 250 and (1159, 1122) in slice 2000, about 45 voxels from the rod axis; a damaged rim about 45 voxels wide around it |
| Grey levels (smoothed) | Bore-hole air about 14 400 (drifts by ±300), epoxy about 15 600, glass about 19 300 |
| Noise | 898 counts per voxel; neighbours along z share 45 % of it |
| Usable slices | 250–2000; the ends of the scan are degraded |
| Storage | Scans in `data/RAW/`, local only and never in git |
| Test data | Two tracked 64³ crops of older 5 µm scans (`tests/data/`) and the synthetic rod phantom (`tests/phantom/`), for the unit tests and checks |

## 3. Method and decisions in force

| Topic | Decision |
|---|---|
| Noise estimate | Sigma from differences between voxels 4 apart along z (`denoiser noise`), because neighbouring voxels share noise |
| NLM filter | Fast version (running sums), single precision by default; double precision reproduces the brute-force reference exactly and is used for checks |
| NLM settings | Patch along z only and a search window long along z, h = 0.4 σ, summed distance, rational weight. The lengths in voxels are set anew for `Sample3` at decision point D |
| Mean along z | Second filter method: `denoiser run --method zmean --radius R`, the whole of `Sample3` in about 4 minutes. After it, glass and epoxy are 9.6 noise units apart, epoxy and air 3.3. R = 8 (17 slices) until decision point D. It dilutes anything shorter along z than its window, so air pockets are searched in the raw data |
| Analysis region | Leaves out the bore hole and its rim (radius below 260 voxels from the bore-hole axis), the outer 100 voxels of the rod and the slices outside 250–2000. Both axes are straight lines fitted to the outlines measured along the scan. Stored in `run/region/sample3_region.txt` (written by `run/outlines.py`), read by every later step; 4.47 × 10⁹ voxels |
| Calibration | Air is not taken from the bore hole or the surrounding air. Epoxy and glass levels are read from histogram peaks per slab of slices and per ring around the axis; the air level follows from them |
| Air pocket | A clear local cavity darker than the local epoxy level by at least 6 times the noise of its mean. Smallest size: about 9–11 voxels (25 µm) across, or about 5 voxels across and 25 long along the fibres. Smaller dark spots are reported as unresolved |
| Artefacts | Told apart from air pockets by the size limit, by checking each candidate on slice images, and by comparing the rate of candidates in the middle of the scan with the rate near its ends |
| Large volumes | Read and written piece by piece (slices for the mean along z, tiles with a margin for NLM); the scan does not fit in memory. Results equal those of filtering the whole scan at once |
| Filtering | One command, `denoiser run`, with the method as a setting; every run writes `run_record.txt` with every setting. NLM works on the stored values, so sigma and h are in stored units |

## 4. Plan

| Step | Content | Result |
|---|---|---|
| 4.3 | **Calibration** from epoxy and glass, per slab and ring; completes the first look of [log chapter 14](docs/log.md#14-sample3--first-look-at-the-new-scan-and-plan-changes) (former step 4.1) | Local air, epoxy and glass levels; contrast, noise and drift across the scan |
| 4.4 | **Classification** of every voxel in the region into glass, epoxy and air, with both filter methods | Label volume, glass share |
| D | **Decision: NLM or mean along z**, from fibre drift along z, the classifications and the air pockets found with both | The filter method kept |
| 4.5 | **Search for air pockets** in the raw data, relative to the local epoxy level, by the criterion of section 3; candidates listed with position, size, shape, mean and significance, and checked on slice images | List of air pockets: the answer to the goal |
| 4.6 | **Validation** on a phantom with the levels and noise of `Sample3` and cavities of known size | Smallest pocket found reliably; false alarms |
| 4.7 | Phase 4 report | `latex/phase4.tex`, PDF |
| 2 | **Refactor** the methods kept into documented, unit-tested functions; cross-platform comparison | Clean code base |
| 3 | **Final report**: method, results, user manual | `latex/report.tex`, PDF |
| 5 | **Speed of NLM and GPU versions**, only if D keeps NLM | Run time of `Sample3` |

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
