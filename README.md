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
| Rod | The tip of sample 2 of 2024 (18.15 mm), turned down to 5.19 mm diameter (radius 1038.5 voxels), fibres along the rod, the whole cross-section in view with air around it. Its axis is tilted 0.9° against z: centre (1137, 1067) in slice 250, (1164, 1077) in slice 2000. The surface comes within 28 voxels of the border of the slices |
| Fibres | 35–40 µm, about 15 voxels across, along z to within a few degrees: they move sideways by 0.03 voxels per slice (median; local waviness in random directions, no twist). The scan holds over the material specification |
| Glass share | 72.6 % of the analysis region (mean along z); 67.8 % next to the bore hole, 70.6–73.4 % elsewhere, the same along the scan. Datasheet: over 60 % |
| Bore hole | 0.98 mm (radius 197 voxels); axis tilted 1.2° against z, centre (1124, 1109) in slice 250 and (1159, 1122) in slice 2000, about 45 voxels from the rod axis; a damaged rim about 45 voxels wide around it. From slice 1560 upward it holds a faint body that is not air |
| Grey levels (mean along z) | Epoxy (resin pools) 15 115 near the bore hole to 15 595 near the surface, glass 19 020 to 19 800, air (measured: 14 320 in the bore hole, 13 610–13 860 around the rod, linear in radius between) 14 240 next to the bore hole to 13 880 in the outer ring; the levels also drift around the axis, by up to about 700 in the outer ring. Along the scan epoxy is stable to ±20, glass drops by about 170. Epoxy lies 870–1 700 counts (0.97–2.07 noise units) above air, glass 4.3–5.1 noise units above epoxy. The ratio k = (glass − air) / (epoxy − air) from the bore hole (5.96) would put air in the outer rod 850 too high: the brightening of the materials towards the surface does not apply to air. Resin next to fibres reads 160–290 higher than in the pools. Per cell in `run/calibration/sample3_levels.csv` |
| Noise | 820–930 counts per voxel in the rod, lower towards the surface; 790–850 in the bore-hole air. Neighbours along z share 45 % of it |
| Usable slices | 250–2000; the ends of the scan are degraded |
| Dark regions | 3 977 candidates darker than epoxy (steps 4.5–4.6): 18 of 2 000 voxels (39 µm) or more, 2 of 4 000, 1 of 8 000 (the largest 8 768 voxels), none of 16 000. **Two are likely thin voids along the fibres** (candidates 11 and 26: about 10 µm wide, 0.15 mm long, as dark as air over about 60 slices). Three at the border of the analysis region are unresolved. The rest are resin of lower density: star-shaped, a median 18 % of the way from epoxy to air. No bubble of 30 µm or more. More frequent towards the surface. List and summary in `run/pockets/`, the bubble test in `run/bubbles/` |
| Storage | Scans in `data/RAW/`, local only and never in git |
| Test data | Two tracked 64³ crops of older 5 µm scans (`tests/data/`) and the synthetic rod phantom (`tests/phantom/`), for the unit tests and checks |

## 3. Method and decisions in force

| Topic | Decision |
|---|---|
| Noise estimate | Sigma from differences between voxels 4 apart along z (`denoiser noise`), because neighbouring voxels share noise |
| NLM filter | Fast version (running sums), single precision by default; double precision reproduces the brute-force reference exactly and is used for checks |
| NLM | Kept unchanged as a check, not as the filter method (decision point D): patch along z only (radius 8), search window 3 × 3 × 30, h = 0.4 σ, summed distance, rational weight. Run on a block around each pocket candidate (one minute per 256 × 256 × 128); no speed or GPU work |
| Mean along z | **The filter method** (decision point D): `denoiser run --method zmean --radius 8`, 17 slices, the whole of `Sample3` in about 4 minutes. It leaves 0.44 of the raw noise; glass and epoxy are then about 10 of these noise units apart, epoxy and air 2.3–4.5. Fibres move by 0.44 voxels (median, 1.34 at most) over its column, less than the blur of the scan. It dilutes anything shorter along z than its window, so air pockets are searched in the raw data |
| Analysis region | Leaves out the bore hole and its rim (radius below 260 voxels from the bore-hole axis), the outer 100 voxels of the rod and the slices outside 250–2000. Both axes are straight lines fitted to the outlines measured along the scan. Stored in `run/region/sample3_region.txt` (written by `run/outlines.py`), read by every later step; 4.47 × 10⁹ voxels |
| Calibration | `denoiser calibrate --sectors 8`, in cells of 125 slices × rings of 100 voxels × 8 sectors of 45° around the rod axis (881 cells). Glass is the upper histogram peak of the mean along z in each cell; epoxy the peak of the resin pools only (voxels with no glass within 2 voxels in the slice; a cell with fewer than 20 000 such voxels takes the epoxy of the nearest ring); the two peaks at least 3 000 apart. Noise is the robust sigma of the raw scan. Air is measured (`--air measured`, the default): the bore-hole air in slices 250–1499 (`--ratio-slices`, below the body in the bore hole) on the inside, the air 30–100 voxels beyond the rod surface on the outside (leaving out the outer 40 voxels of the field of view), linear in radius between. The ratio k is still reported. Later steps interpolate the levels between cell centres in z, radius and angle |
| Classification | `denoiser classify`: glass at or above the midpoint between the local epoxy and glass levels, air below the midpoint between air and epoxy, epoxy in between; the levels of the calibration cells interpolated between the cell centres. The whole region is classified on the mean along z; NLM was compared on four blocks and gives the same labels for 96–97 % of the voxels. The air label of a single voxel is noise (the threshold lies 1.2–2.3 filtered noise units below epoxy) and is not evidence of air |
| Air pocket | `denoiser pockets` on the raw scan. Seed: the mean of a 7 × 7 × 7 cube at least 6 noise units below the local epoxy level, the noise of that mean 0.155 of the voxel noise (measured; neighbours share noise), so a seed is about at the air level over 17.5 µm. Extent: voxels within a seed's cube whose 3³ mean lies below the midpoint of air and epoxy; 26-connected regions holding a seed are the candidates. A dark region can also be low-density resin or porosity, and the larger it is the more likely it is air, so results are reported side by side at volume limits of 500–64 000 voxels (25–124 µm equivalent diameter); the reader picks the limit. The listed mean and air_fraction are biased dark by the selection and only rank candidates |
| Bubble test | `run/bubble_test.py` on every candidate of 500 voxels or more. **Roundness:** area over the area of its convex outline (a rubber band), per slice; pasted bubbles 0.77–0.95, gaps between fibres much less. **Darkness by the 20-slice check:** the darkest spot of the mean along z in a slice, read 20 slices up and down, where the noise is new (a candidate's own voxels read as dark as air by selection); 0 % epoxy, 100 % air; for candidates at least 21 slices long; pasted straight tubes 79–110 %. Both compared with bubbles cut out of the bore-hole air and pasted into a copy of the scan (`run/paste_bubbles.py`), which also give the detection limit: balls from 25–30 µm, voids along the fibres from 20–30 µm wide |
| Artefacts | Told apart from air pockets by the size limit, the bubble test, checking each candidate on slice images, and comparing the rate of candidates in the middle of the scan with the rate near its ends. Candidates at the border of the analysis region (bore-hole rim, surface band) are reported as unresolved |
| Large volumes | Read and written piece by piece (slices for the mean along z, tiles with a margin for NLM); the scan does not fit in memory. Results equal those of filtering the whole scan at once |
| Filtering | One command, `denoiser run`, with the method as a setting; every run writes `run_record.txt` with every setting. NLM works on the stored values, so sigma and h are in stored units |
| Submittal | `latex/submittal.tex` in the 2024 course template, one file per chapter in `latex/submittal/`, references in `latex/submittal.bib` (style `ieeetr`); `make report` builds it and prints the pages per chapter against the budget of log ch. 24.2 (`run/page_budget.py`). Plans show as grey notes until `\plannotesfalse`. Figures copied from publications stay out of the repository; own drawings replace them. Numbers are written by hand and checked against `run/` in the read-through. Charts are drawn with pgfplots from data files written by run scripts (e.g. `run/level_profile.py`). The 2024 material takes 4–8 pages; the measured fibre width (35–40 µm) replaces the 20 µm of the 2024 report; scan settings come from the acquisition files, the 20 µm scan time is an estimate (about 60 min). The NLM settings and the credit for the earlier program go into appendix A. Figures float freely (`[htbp]`), with `\FloatBarrier` only before the declarations, the appendices and the references; the bubble-test charts come from `run/bubble_figures.py` (pgfplots data); the pasted tubes' darkness is reported over all 14 (57–110 %). The draft is complete (about 12 pages against 21.75); the acknowledgement names and the AI use of the 2024 report are left to the author as grey notes, and the plan notes stay on until they are filled in. After the read-through: 13 pages (11.3 against 21.75), one term "the analysed volume", σ in the nomenclature, numbers checked against `run/` |

## 4. Plan

Phase 5 is the submittal: one report of the 2024 scans and of this work,
about 20 pages and about 3 pages of appendices, chapter structure and page
budget in [log ch. 24](docs/log.md#24-plan-for-the-submittal). It replaces
the phase 4 report and the final report of the earlier plan. Each step is
reviewed as before and shows the pages per chapter against the budget.

| Step | Content | Result |
|---|---|---|
| 2 | **Refactor** (optional, after the submittal; adds nothing to the answer) the mean along z, classification and pocket search into documented, unit-tested functions; NLM kept in its present tested form; cross-platform comparison | Clean code base |

## 5. Build and use

```
make                      # program -> build/denoiser
make test                 # unit tests
make test SANITIZE=1      # with address and undefined-behaviour checks (Linux)
make bruteforce           # reference filter -> build/denoiser_bruteforce
make remote-test          # tests of the last commit on the second machine
make report               # submittal -> latex/submittal.pdf and its page budget, built on the second machine
make report REPORT=phase1 # phase 1 report -> latex/phase1.pdf
```

```
denoiser info    <scan>                     size, type, voxel size, statistics
denoiser crop    <scan> --roi X0 Y0 Z0 W H D --out DIR
denoiser profile <scan> --centre X Y        brightness against radius
denoiser noise   <scan> --roi X0 Y0 Z0 W H D
denoiser run     <scan> --out DIR [--roi ...] [--method zmean|nlm] [settings]
denoiser region  <scan> --region FILE       voxels in the analysis region
denoiser calibrate <filtered> --raw <scan> --region FILE --out CSV [--ratio-slices Z0 Z1] [--sectors N]
                 [--air measured|ratio]
                                            levels and noise per slab, ring and sector
denoiser classify <filtered> --levels CSV --region FILE --out CSV [--labels FILE.vol]
                                            air, epoxy and glass per voxel
denoiser pockets <scan> --levels CSV --region FILE --out CSV [--volume-limits V1,V2,...]
                 [--voxels FILE [--voxels-min N]]
                                            air pocket candidates, and a summary at volume limits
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
- `latex/2024_report/` (the 2024 report) stays local and out of git: its
  title page holds personal data. Step 5.1 moves these to the untracked
  `latex/author.tex`.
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
| 4.5 | Search for air pockets, `denoiser pockets`; results at volume limits; calibration in sectors with epoxy from resin pools | [ch. 22](docs/log.md#22-step-45--search-for-air-pockets) |
| 4.6 | Bubble test (roundness, 20-slice darkness check) against bubbles pasted into the scan; detection limit; air level measured | [ch. 23](docs/log.md#23-step-46--validation-and-the-bubble-test) |
| 5.1 | Skeleton of the submittal in the 2024 course template; page budget per chapter; author details in an untracked file; 2024 figures checked | [ch. 25](docs/log.md#25-step-51--skeleton-of-the-submittal) |
| 5.2 | Submittal chapters 1–4: introduction, X-ray CT with an own cone-beam drawing, rods and scans, the 2024 campaign | [ch. 26](docs/log.md#26-step-52--chapters-14-of-the-submittal) |
| 5.3 | Submittal chapter 5: noise and denoising | [ch. 27](docs/log.md#27-step-53--chapter-5-of-the-submittal) |
| 5.4 | Submittal chapter 6: grey levels and materials; chart of the levels by ring; label figure renewed | [ch. 28](docs/log.md#28-step-54--chapter-6-of-the-submittal) |
| 5.5 | Submittal chapter 7 (the search for air pockets) and appendix B (candidate list); bubble-test charts in pgfplots | [ch. 29](docs/log.md#29-step-55--chapter-7-and-appendix-b-of-the-submittal) |
| 5.6 | Submittal discussion, conclusions, abstract, declarations (use of AI) and appendix A; the draft is complete | [ch. 30](docs/log.md#30-step-56--discussion-conclusions-abstract-declarations-appendix-a) |
| 5.7 | Read-through of the submittal: numbers checked, terms unified, chart labels readable, floats placed freely; 13 pages | [ch. 31](docs/log.md#31-step-57--read-through-of-the-submittal) |
