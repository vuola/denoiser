# denoiser — project log

The detailed record of the project, one chapter per step: what was done,
measurements, results and the reasons for decisions. It is kept for the
phase reports and as the reference that code comments point to. It is a
history: plans, numbers and open points in earlier chapters may have been
superseded by later ones. **The current plan and the decisions in force are
in [README.md](../README.md).**

| Chapter | Content | Status |
|---|---|---|
| 1 | Project plan (superseded: the current plan is README.md) | Reviewed and approved |
| 2 | Existing toolkit and the pipeline for new scans | Reviewed and approved |
| 3 | Step 0.1: folder layout, build and tests | Done, committed |
| 4 | Step 0.2: the original filter as reference program | Done, committed |
| 5 | Research objectives and the requirements they set | Reviewed and approved |
| 6 | Step 0.3: phantom, scoring and the brute-force filter | Done, committed |
| 7 | Step 0.4: baseline (run time, memory, accuracy, phantom scores) | Done, committed |
| 8 | Step 1.1: scan reader and the command `denoiser info` | Done, committed |
| 9 | Step 1.2: scan writer | Done, committed |
| 10 | Step 1.3: pre-processing, and the brightness drift of the present scans | Done, committed |
| 11 | Step 1.4: noise estimate, and the noise of the present scans | Done, committed |
| 12 | Step 1.5: filter settings, and which of them suit fibre rods | Done, committed |
| 13 | Step 1.6: the fast filter and its accuracy | Done, committed |
| 14 | `Sample3`: first look at the new scan, and plan changes | Reviewed, committed |
| 15 | Step 1.7: the mean along z | Done, committed |
| 16 | Step 1.8: `denoiser run` and the run record | Done, committed |
| 17 | Step 1.9: phase 1 report | Done, committed |
| 18 | Step 4.2: analysis region | Done, committed |
| 19 | Step 4.3: calibration | Done, committed |
| 20 | Step 4.4: classification | Done, committed |
| 21 | Decision point D: NLM or mean along z | Done, committed |
| 22 | Step 4.5: search for air pockets | Done, committed |
| 23 | Step 4.6: validation and the bubble test | Done, committed |
| 24 | Plan for the submittal | Reviewed and approved |
| 25 | Step 5.1: skeleton of the submittal | Done, committed |
| 26 | Step 5.2: chapters 1–4 of the submittal | Done, committed |
| 27 | Step 5.3: chapter 5 of the submittal | Done, committed |
| 28 | Step 5.4: chapter 6 of the submittal | Done, committed |
| 29 | Step 5.5: chapter 7 and appendix B of the submittal | Done, committed |
| 30 | Step 5.6: discussion, conclusions, abstract, declarations, appendix A | Done, committed |
| 31 | Step 5.7: read-through of the submittal | Done, committed |

---

## 1. Project plan

### 1.1 Goal

Turn the 3D Non-Local Means (NLM) filter in `ORIGINAL_CODE` into a maintained,
tested and documented tool for denoising 3D CT volumes, in three main phases:

1. **Optimise** the original implementation for 3D CT data and give it a
   flexible interface for describing the input data format and pre-processing
   the data before filtering.
2. **Refactor** the filter into small, readable, fully documented subfunctions
   that are unit tested, comparable across computing platforms, and replaceable
   one by one with GPU versions later.
3. **Document** the work continuously in this README and as a LaTeX/PDF report
   at the end of each main phase.

Phase 2 prepares for GPU versions of the subfunctions. Writing them was first
left outside this plan; the size of the coming scans (section 5.6) makes them
necessary for production runs, so they are added as phase 5.

The filter serves a measurement task: finding small air bubbles in the epoxy of
glass-fibre rods. Chapter 5 describes that task and the requirements it sets,
and phase 4 adds the tools for it after the filter work.

### 1.2 Starting point

`ORIGINAL_CODE` holds:

| File | What it is |
|---|---|
| `denoiserVersionA.cpp` | 3D NLM filter in C++ by Samuel Väisänen (2024), a port of the 2D ImageJ plugin |
| `NLMeansDenoising_.java` | The 2D ImageJ plugin by Behnel and Wagner (GPL-3) that the C++ is based on |
| `Fast_nonlocal_filtering_applied_to_electron_cryomicroscopy.pdf` | Darbon et al. 2008: the fast integral-image algorithm |
| `Non-Local Means Denoising.pdf` | Buades, Coll, Morel 2011 (IPOL): noise threshold and parameter table |
| `CORRESPONDENCE` | Emails with the usage notes of the C++ code |

Findings from the code review that shape the plan:

- **Algorithm.** The code is the Darbon algorithm (integral image of squared
  differences per search shift, constant-time patch distance, weight
  `h²/(h² + d)`, centre voxel weighted with the maximum weight) with the IPOL
  noise threshold `2σ²` and the IPOL grey-image parameter table.
- **Input.** Only one format: headerless raw, 32-bit big-endian float,
  x fastest, dimensions parsed from the file name (`name_WxHxD.raw`). Values are
  expected in 0–255 because the parameters are chosen from the absolute value of
  sigma. NaN and Inf are not handled.
- **Deviations from the papers.** The patch distance is not divided by the patch
  size, so filtering is stricter than in IPOL; the IPOL `h` values (tuned for an
  exponential kernel and 2D patches) are used with a rational kernel and 3D
  patches.
- **Numerical risk (not yet tested).** The integral image is accumulated in
  32-bit floats over a 256³ block, so patch distances may lose precision.
- **Speed.** About 14 hours for a 1000×1000×900 volume on a multi-core lab
  machine, according to the author. Known inefficiencies: all search shifts are
  computed although half would do by symmetry; threads are created per block;
  each thread holds a full 256³ result array; file I/O is voxel by voxel.

### 1.3 Repository layout

The layout follows the `NMSC-assignment` project folder.

```
denoiser/
  README.md        living project document (this file)
  makefile         build, test, benchmark and report targets
  include/         public headers (function interface documentation lives here)
  src/             implementation and command-line program
  tests/           unit tests, regression tests, cross-platform comparison tool
  tests/reference/ scripts that run the original filter and compare volumes
  tests/phantom/   scripts that make the synthetic rod phantom and score results against it
  tests/data/      64³ test scans cut from the CT scans (tracked), the script that cuts them,
                   and the original program's results for them (original_outputs/)
  run/             benchmark scripts and their results (run/baseline/), figures
  latex/           phase reports (.tex) and their figures
  third_party/     vendored dependencies (test framework, header-only readers)
  data/            full CT scans, larger crops (data/crops/) and historical tools
                   (local only; data/README.txt is tracked)
  ORIGINAL_CODE/   untouched reference material (local only, not in git)
```

Test data: the full scans live in `data/RAW/` and are ignored by git.
`python tests/data/make_crops.py` cuts a 64×64×64 cube from each into
`tests/data/<scan>_c64/` as a miniature scan folder in the lab's format (`.vol`
plus `.vgi`, 0.5 MB, tracked), so tests run from a fresh clone. Details are in
`data/README.txt`.

`include/` is not in the list of required folders but the NMSC project has it;
it is proposed here because phase 2 puts the interface documentation in
headers.

### 1.4 Tools and conventions

| Topic | Choice | Reason |
|---|---|---|
| Build | GNU make, one `makefile` at the root | Preferred; works on this Windows machine (MinGW g++ 16, make 4.4) and on Linux |
| CMake | Not used for now | CPU code does not need it. CUDA on Linux builds with make and `nvcc`. CMake is added only if a CUDA build on Windows is wanted, where `nvcc` needs the Microsoft compiler instead of MinGW |
| GPU target | NVIDIA/CUDA (later, outside this plan) | Decided in review |
| Reports | LaTeX built on the second machine (TeX Live with `pdflatex` and `latexmk`); the PDF is copied back | Already installed there, so the Windows machine needs no LaTeX. MiKTeX is dropped |
| Language | C++17 | Supported by current CPU and GPU compilers |
| Threads | OpenMP | Same as the NMSC project; simpler than hand-made thread pools |
| Unit tests | doctest (single header in `third_party/`) | No installation, runs with `make test` |
| Code comments | Doxygen-style blocks on every function | Phase 2 requirement; can generate a reference manual |
| Floating point | No `-ffast-math`; fixed summation order in the reference path | Needed for comparing results across platforms |

The new code derives from Samuel Väisänen's C++ and, through it, from the
GPL-3 ImageJ plugin of Behnel and Wagner. The repository therefore stays GPL-3
and the source files credit both.

### 1.5 Workflow

- Work proceeds in the numbered steps of section 1.6.
- Each step ends with a README chapter (what was done, results, open points)
  and a stop. The next step starts only after you have read the chapter and
  commented or approved.
- One commit per approved step, on `main` (decided in review, section 3.6).
- At the end of each main phase a LaTeX report is written from the README
  chapters and built to PDF.

### 1.6 Phases and steps

**Revised in the review of step 1.6.** On the phantom, a plain mean along z
classified glass and epoxy as well as the best Non-Local Means setting
(section 12.1); the gain over the original filter came from averaging along
the fibre direction, not from the non-local weighting. Whether NLM is needed
can only be decided on a scan where single fibres are resolved.

**Revised again after the first look at `Sample3` (chapter 14).** No further
scans will come; the analysis uses `Sample3` at 2.5 µm, where the fibres are
resolved with about 15 voxels. The end goal is one question: **are there air
bubbles in the epoxy?** Every step, and every test, is kept only if it
contributes to answering it (decided in the review of chapter 14). The
order of work:

1. Phase 1 finishes with the mean along z as a second filter method (step
   1.7), `denoiser run` offering both methods (step 1.8), both streaming
   the volume in slabs along z, and the report (step 1.9).
2. Phase 4 on `Sample3`: analysis region, calibration from epoxy and glass,
   classification, and the search for air pockets (steps 4.1–4.7).
3. **Decision point D** on `Sample3`: NLM or the mean along z, from the
   measurements listed below; it is taken with the classification of step
   4.4.
4. Then phase 2 (refactoring and tests of the methods kept), and the speed
   work and GPU versions of phase 5 only if D keeps NLM.

The speed work that was step 1.7 is now step 5.1. Earlier chapters that
refer to it as step 1.7 mean step 5.1.

#### Phase 0 — Foundation

| Step | Content | Result |
|---|---|---|
| 0.1 | Create the folder layout, `makefile`, `.gitignore` fix | `make`, `make test`, `make clean` work |
| 0.2 | Build the original code unchanged as the reference program, with a small converter that feeds it a test scan as a temporary float file and discards the file afterwards | Reference binary usable on `.vol` test scans |
| 0.3 | Test volumes: the 16-bit test scans in `tests/data/` (done); a synthetic rod phantom with known noise and a known material label for every voxel (section 5.4); a scoring script (PSNR and share of misclassified voxels); a small brute-force NLM for tiny volumes | Inputs in the lab's format; ground truth for quality, classification and correctness |
| 0.4 | Baseline: reference outputs, run time and memory on the test volumes; phantom scores of the original filter and of a median and a mean filter along z (section 5.5) | Numbers every later step is compared with |

#### Phase 1 — Optimise for 3D CT data, input interface, pre-processing

| Step | Content | Result |
|---|---|---|
| 1.1 | **Scan reader.** Read a scan folder as the CT lab delivers it: dimensions, sample type and voxel size from the `.vgi` file, voxels from the `.vol` file. The same description (dimensions, sample type, byte order, header offset) can be given by hand for other raw files | Scans load without ImageJ |
| 1.2 | **Writer.** Output as `.vol` plus `.vgi` in the input's sample type, so the result opens wherever the input does | Output in the lab's format |
| 1.3 | **Pre-processing.** Region-of-interest crop in voxel coordinates, intensity mapping to the working range and back, NaN/Inf handling. The mapping is linear and nothing is clipped by default (requirement R2). A measurement of how brightness drifts from the rod centre to the rim, as a basis for deciding on a correction (R4) | Replaces `PickCube.ijm` and `scaleToRange.py` |
| 1.4 | **Noise estimate.** Sigma estimated from the data with the method of `estimate_noise.py`, or given by hand | Replaces `estimate_noise.py` |
| 1.5 | **Filter parameters.** Patch radius and search radius settable separately for x, y and z (R5), `h` settable; the sigma table with its cubes stays as the default. Patch-size normalisation and kernel selectable: original behaviour or as in the IPOL paper | Deviations from the papers become explicit choices |
| 1.6 | **Fast filter and numerical accuracy.** The filter computed with running sums, for all settings of step 1.5, checked against the brute-force filter in double and single precision (scope extended in the review of step 1.5, section 12.9) | Tested accuracy statement |
| 1.7 | **Mean along z.** A filter method that averages each voxel with its neighbours along the fibre direction over a settable radius (section 12.5), checked against a brute-force version. Reads and writes the volume in slabs along z, because `Sample3` (24 GB, 48 GB as floats) does not fit in memory | Second filter method, fast |
| 1.8 | **One-command run and run record.** `denoiser run <scan folder>` chains steps 1.1–1.5 and the filter, with the method (NLM or mean along z) as a setting, and writes a record of every setting next to the output | The pipeline of chapter 2 |
| 1.9 | Phase 1 report | `latex/phase1.tex`, PDF |

Acceptance for phase 1 (revised in the review of step 0.3, section 6.5): with
the original settings the output matches the **brute-force filter** within a
tight, stated tolerance on the small test volumes. The difference from the
original program is measured and reported, and explained by the limited
accuracy of the original's 32-bit running sums. Every intended difference is
listed and justified.

#### Decision point D — NLM or mean along z

Added in the review of step 1.6; taken on `Sample3` (review of chapter 14),
from:

- **Fibre drift.** Single fibres followed along z: how far a fibre moves
  sideways over the length of the averaging column, against the fibre
  diameter. Small drift favours the mean along z.
- **Noise of `Sample3`.** Sigma 898 counts, 45 % shared between z
  neighbours (section 14.6); the column length of the filters is set anew
  in voxels for fibres about 15 voxels thick.
- **Classification with both methods** (phase 4): glass, epoxy and air
  fractions, and how they differ, overall and near fibre edges and the rod
  surface.
- **An independent reference, where available:** the glass fraction from the
  density of the rod (weighing in air and in water, ASTM D792) or from the
  datasheet of the rod supplier.

- **Air pockets found** (step 4.5) with both methods: the same list, or not.

If both methods give the same fractions and the same air pockets, the mean
along z becomes the default and phase 5 is dropped.

#### Phase 2 — Refactor for readability, tests and GPU replacement

After decision point D. The design of step 2.1 covers the methods kept; the
backend interface of step 2.5 is needed only if phase 5 goes ahead.

| Step | Content | Result |
|---|---|---|
| 2.1 | **Subfunction design.** Proposed chain: read block → pad borders → squared difference for one shift → 3D prefix sum → patch distance from 8 corners → weight → accumulate → normalise → write block. Each works on plain contiguous arrays plus a small dimensions struct, with no hidden state | Interface chapter for review before coding |
| 2.2 | **Implementation** of the readable CPU reference with complete interface documentation; speed is secondary | Reference backend |
| 2.3 | **Unit tests** per subfunction: analytic cases, comparison with the brute-force NLM, edge cases | `make test` |
| 2.4 | **Cross-platform comparison.** Fixed test vectors; each subfunction's output written with platform tag, checksum and statistics; a tool compares two platforms with exact match for integers and a stated tolerance for floats | `make compare` |
| 2.5 | **Backend interface.** Subfunctions selected through one table so a GPU version can replace one at a time and be checked with the step 2.4 tool | Documented replacement procedure |
| 2.6 | Phase 2 report | `latex/phase2.tex`, PDF |

#### Phase 3 — Documentation

| Step | Content | Result |
|---|---|---|
| 3.1 | Continuous: README chapter per step (runs through phases 0–2 and 4) | This file |
| 3.2 | Final report: theory, differences from the papers, user manual, interface reference, test and benchmark results. Written after phase 4 | `latex/report.tex`, PDF |

#### Phase 4 — Material classification and bubble analysis

Added after the review of the research objectives (chapter 5). Rewritten in
the review of chapter 14: everything runs on `Sample3`; air is calibrated
from the materials, not from the bore hole; the search looks for air
pockets as clear local cavities.

| Step | Content | Result |
|---|---|---|
| 4.1 | **Look at the data.** Done in chapter 14 for the first part; folded into steps 4.2 and 4.3 after step 1.9 (section 1.8, decision 9) | Numbers for contrast, noise and drift |
| 4.2 | **Analysis region.** Excludes the bore hole and its damaged rim (radius below 260 voxels from the bore-hole axis), the outer surface band of the rod (outer 100 voxels) and the scan ends (slices below 250 and above 2000). Limits settable and written to the run record; the provisional values are checked on slice images | Region mask; used by every later step |
| 4.3 | **Calibration.** Epoxy and glass levels from the peaks of the smoothed histogram, per slab of slices and per ring around the axis; the air level follows from them and is checked against the bore hole | Local epoxy, glass and air levels across the scan |
| 4.4 | **Classification.** Label every voxel in the region as glass, epoxy or air from the filtered volume and the local levels, with either filter method. Output: a label volume as `.vol` plus `.vgi` | Label volume; glass fraction; input to decision point D |
| 4.5 | **Search for air pockets in the raw data.** An air pocket is a clear local cavity: a connected region darker than the local epoxy level, large enough that its mean is significantly below epoxy and its core reaches the air level (section 14.10). Smaller dark dots are reported as unresolved, not as air pockets. Candidates are listed with position, size, shape, mean value and significance, and checked on slice images | List of air pockets, and the answer to the end goal |
| 4.6 | **Validation.** Phantom with the levels and noise of `Sample3` and cavities of known size and position: share found against size, false alarms per volume | The smallest air pocket found reliably, compared with the estimate of section 14.10 |
| 4.7 | Phase 4 report | `latex/phase4.tex`, PDF |

#### Phase 5 — Speed of NLM and GPU versions

Only if decision point D keeps NLM (revised in the review of step 1.6).

| Step | Content | Result |
|---|---|---|
| 5.1 | **Speed and memory on the CPU** (formerly step 1.7). Buffers that fit the processor cache, threads within a block, symmetric shifts, block I/O; starting points in section 13.9 | Benchmark table against the baseline |
| 5.2 | **GPU versions.** Added because the scans grew far beyond the 5 µm ones (`Sample3`: 12 × 10⁹ voxels, chapter 14). The subfunctions of phase 2 are replaced one at a time by CUDA versions on the second machine, each checked against the CPU reference with the comparison tool of step 2.4. The volume is processed block by block, so it need not fit in GPU memory | Run time of a 1 µm scan |
| 5.3 | Phase 5 report | `latex/phase5.tex`, PDF |

### 1.7 Risks

| Risk | Handling |
|---|---|
| Real CT data has no noise-free ground truth | Synthetic phantom with known noise for quality figures; real crops for regression and benchmarks |
| `ORIGINAL_CODE` is not in git, so the original program cannot be rebuilt from a fresh clone | The reference is the brute-force filter, which is in git (section 6.5). Outputs of the original program for the tracked crops are stored in `tests/data/` in step 0.4, for comparison only |
| Optimisation changes results unnoticed | Brute-force results on the small test volumes checked in every step |
| Float results differ between compilers and platforms | Tolerances defined in step 2.4, no unsafe math flags |
| Readable reference becomes too slow for full volumes | Phase 1 optimised path kept as a second backend |
| The 5 µm scans resolve a fibre with only 4 voxels, so they say little about how the filter behaves on finer scans | Resolved: `Sample3` at 2.5 µm resolves fibres with about 15 voxels; defaults are reviewed on it (chapter 14) |
| The filter removes or blurs the small bubbles that are the target | Bubbles are searched in the raw data; the filtered volume is used only for the material labels (section 5.2) |
| The mean along z blurs fibres that wander, which the phantom with its straight fibres cannot show | Fibre drift is measured on `Sample3` (decision point D); NLM stays available as the fallback |
| Reconstruction artefacts (dark streaks between dense regions, edge bands) are taken for air pockets | Analysis region excludes surface and scan ends; air pockets must be clear cavities of a minimum size (section 14.10); every candidate is checked on slice images; the rate of candidates in the middle of the scan is compared with that near the ends |
| The bore hole and the surrounding air do not give a fixed air level | Calibration from the epoxy and glass peaks (step 4.3) |
| No independent measurement of the glass fraction | Density of the rod by weighing in air and in water, or the datasheet of the supplier (decision point D) |

### 1.8 Decisions from the plan review

| # | Question | Decision |
|---|---|---|
| 1 | CT data format | Revised: scans arrive as in `data/RAW`, a 16-bit unsigned little-endian `.vol` with a `.vgi` metadata file. Input and output are `.vol` only; no float files are stored. See chapter 2 |
| 2 | Real test data | Scans B (`Sample1_18p15_5mu`) and D (`Sample2_5mu`), 5 µm voxels; 64³ test scans in `tests/data/`. Samples A and C (20 µm voxels) are dropped |
| 3 | Default filter behaviour | Approved: the original behaviour stays the default; the IPOL variant becomes an option in step 1.5. Reasons below |
| 4 | GPU family | NVIDIA/CUDA |
| 5 | LaTeX | Revised: TeX Live on the second machine replaces MiKTeX on the Windows PC |
| 6 | Original code and emails | Removed from the remote repository; `ORIGINAL_CODE` is local only |
| 7 | Speed work for NLM before knowing whether NLM is needed (review of step 1.6) | Deferred: mean along z and `denoiser run` first, phase 4 ahead of phase 2, decision point D; speed and GPU work (phase 5) only if NLM is kept. See section 1.6 |
| 8 | Data and goal after the first look at `Sample3` (review of chapter 14) | No further scans; analysis at 2.5 µm on `Sample3`. Calibration from epoxy and glass; analysis region excludes bore hole and rim, surface band and scan ends; air pockets searched as clear local cavities relative to the local epoxy level; volumes streamed in slabs; only tests that serve the question "are there air bubbles in the epoxy?". See chapter 14 |
| 9 | Step 4.1 "look at the data" needs the tools of steps 4.2 and 4.3 (after step 1.9) | Folded into them: step 4.2 measures the rod and bore-hole outlines along the scan, step 4.3 gives contrast, noise and drift per slab and ring. Phase 4 starts with step 4.2 |

**Decision for question 3 (approved).** Keep the behaviour of the original code
(which is also the behaviour of the ImageJ plugin) as the default through
phases 0–2, and add the IPOL patch-size normalisation and exponential kernel as
options in step 1.5. Reasons:

- The regression baseline of step 0.4 only works if the default reproduces the
  original output.
- Sigma values and results you already have for these samples were obtained
  with this behaviour, as were those of other users of the ImageJ plugin.
- The IPOL variant is not known to be better here: its parameters were tuned
  for 2D photographs, not for 3D CT patches.

Step 1.5 then compares both variants on the phantom (PSNR against the known
noise-free volume) and on the real crops. The default changes only if that
comparison shows a clear gain, and you decide on the basis of those numbers.

### 1.9 Open questions

1. ~~Which noise sigma did you use for samples A–D?~~ Answered: 17 on the
   0–255 scale. See section 4.6.
2. ~~Is a second test platform with an NVIDIA GPU available?~~ Answered: yes, a
   Linux machine with an NVIDIA GPU and the CUDA compiler. It is the second
   platform for the cross-platform comparison of step 2.4 and the CUDA platform
   later.
3. ~~Geometry of the coming 1 µm scan.~~ Answered: a region inside the rod,
   up to three times the present voxel count. Section 5.6 recommends
   2000 × 2000 × 975 voxels and lists three points to settle with the CT lab.
   The bore hole is 900 µm in diameter (confirmed). Superseded: the hole
   was not drilled to a precise size; in `Sample3` it measures 0.98 mm,
   and the measured size holds (section 14.8).

---

## 2. Existing toolkit and the pipeline for new scans

Goal: a new scan from the CT lab is filtered with one documented command,
without ImageJ, and the run can be repeated exactly.

### 2.1 What the CT lab delivers

Each scan is a folder such as `data/RAW/Sample2_5mu/` (phoenix nanotom,
datos|x reconstruction):

| File | Content | Used by the pipeline |
|---|---|---|
| `.vol` | Voxels: headerless, 16-bit unsigned, little-endian, x fastest. 1142 × 1142 × 1000 voxels, 2.6 GB | Yes |
| `.vgi` | Text: volume size, bits per element, data type, voxel size (0.005 mm) | Yes |
| `.pcr` | Text: reconstruction settings, and the physical values that counts 0 and 65535 stand for (`Min`, `Max`) | Recorded in the run record |
| `.pca`, `.pcj`, `.pcp`, `.dtxml` | Acquisition geometry and per-projection log | No |

The `.vgi` file does not state the byte order. Little-endian is confirmed by
the check in section 2.3. The file size equals 1142 × 1142 × 1000 × 2 bytes, so
there is no header.

The two scans have different `Min`/`Max` in their `.pcr` files (upper value
0.303 against 0.242), so the same count does not mean the same attenuation in
both scans.

### 2.2 Existing tools in `data/`

| Tool | What it does | Problem for repeatability |
|---|---|---|
| ImageJ import and "Save As > Raw data" | Reads the `.vol`, converts to 32-bit float, writes big-endian raw | Menu actions; nothing records what was done |
| `macros/PickCube.ijm` | Cuts a centred cube; size and centre typed into a dialog | Dialog input; slice numbers are 1-based |
| `scripts/scaleToRange.py` | Maps an input range linearly to 0–255 and clips | Forces big-endian input, so it cannot read the `.vol` directly; needs numpy |
| `scripts/estimate_noise.py` | Estimates sigma from 20 slices with five estimators; recommends the median of the neighbour-difference and local-residual estimates | Works on the float file; needs numpy |
| `ORIGINAL_CODE/denoiserVersionA.cpp` | The filter | Float big-endian input only; dimensions from the file name |

The other macros and scripts (median, Frangi and tubeness filters, CPU/GPU
comparison scripts) are not part of the filtering chain.

### 2.3 How the existing samples were made (verified)

Samples B and D were recomputed from the two scans in `data/RAW` and compared
with the existing float files, all 15.6 million voxels each:

- **Crop:** the 250³ cube starts at voxel (446, 446, 374), counted from zero.
  That is `PickCube.ijm` with the default centre. The z start is one voxel
  lower than the x and y starts because ImageJ counts slices from 1.
- **Scaling:** value = count × 255 / 65535. The full 16-bit range was mapped,
  not a narrower window, and nothing was clipped.
- **Agreement:** the largest difference is 0.000008, which is float rounding.

So the range of samples B and D (for example 30–226) is the range of the data
itself. Sample A reaches exactly 0 and 255, which would mean saturated counts
in that scan or a different scaling. The scans of samples A and C are not in
`data/RAW`, so this could not be checked.

### 2.4 Target pipeline

One program, `denoiser`, with the steps as subcommands:

| Command | Purpose |
|---|---|
| `denoiser info <scan>` | Print what the `.vgi` says, check the file size, print value statistics |
| `denoiser noise <scan>` | Estimate sigma |
| `denoiser run <scan>` | Read, crop if asked, scale, estimate sigma unless given, filter, write the result and the run record |

`<scan>` is the scan folder or its `.vgi` file. Filtering a new scan is then:

```
1. Copy the scan folder into data/RAW/
2. denoiser run data/RAW/<scan name>
```

Options of `run`, all with defaults:

| Option | Default | Meaning |
|---|---|---|
| `--roi x0 y0 z0 w h d` | whole volume | Region to filter, zero-based voxel coordinates |
| `--centre-cube n` | off | Shortcut for a centred n³ region |
| `--scale lo hi` | `0 65535` | Counts mapped to the working range 0–255; the default reproduces the existing samples |
| `--sigma s` | estimated | Noise sigma in working-range units |
| `--out dir` | `run/<scan name>/` | Output folder |

Output folder:

| File | Content |
|---|---|
| `<scan name>_nlm.vol` | Filtered volume, 16-bit unsigned little-endian, same scaling as the input |
| `<scan name>_nlm.vgi` | Metadata for the filtered volume (size, type, voxel size) |
| `run_record.txt` | Program version, full command line, input file size and checksum, region, scaling, sigma and how it was obtained, filter parameters, run time |

Repeating a run means running the command line stored in `run_record.txt`.

### 2.5 Design choices

- **One C++ program instead of Python scripts plus ImageJ.** Reading, cropping
  and scaling are needed inside the filter anyway, because it processes the
  volume block by block. Doing them there removes numpy and ImageJ from the
  chain and leaves one tool to document and test. The existing scripts and
  macros stay in `data/` as reference.
- **No intermediate float file.** The filter reads 16-bit blocks directly from
  the `.vol`, converts each block in memory and writes 16-bit blocks. A full
  scan as float would be 5.2 GB on disk and in the old chain existed twice.
- **Zero-based voxel coordinates everywhere,** so a region means the same in
  the tool, in the record and in the test data.
- **Sigma method kept, then examined.** Step 1.4 first reproduces what
  `estimate_noise.py` recommends, so old and new runs are comparable. Its
  estimators assume noise that is independent between neighbouring voxels,
  which reconstruction filtering violates, so step 1.4 also checks it on the
  phantom with known noise.
- **Full scans need the speed work.** The original filter took about 14 hours
  for a volume of this size. `run` works on a region from the start; full-scan
  runs become practical with step 1.7.

### 2.6 Decisions from the review

| # | Question | Decision |
|---|---|---|
| 1 | Output format | `.vol` plus `.vgi` only. No float files are written or stored |
| 2 | `data/macros`, `data/scripts` | Historical reference, not tracked. Everything in `data/` except `README.txt` is ignored by git |
| 3 | Test material | Scans B and D (5 µm voxels) are enough. A and C (20 µm) are dropped. Future scans will have 1 µm voxels |

Consequences:

- **Regression baseline without stored float files.** The original program
  reads only float input. Step 0.2 therefore converts a test scan to a
  temporary float file, runs the original on it and deletes the file. The
  16-bit test scans were checked against the earlier float crops before those
  were removed: they agree to 0.000008.
- **16-bit output loses nothing that matters.** One 16-bit count is 0.004 on
  the 0–255 working scale, far below the noise.
- **1 µm scans change the scale of structures.** A fibre that is a few voxels
  wide at 5 µm is five times wider in voxels at 1 µm, and the noise per voxel
  will differ. The patch and search radii of the sigma table are in voxels, so
  the defaults may not suit 1 µm data. Step 1.5 makes the radii settable, the
  run record stores the voxel size, and the defaults are reviewed when the
  first 1 µm scan arrives.

---

## 3. Step 0.1 — Folder layout, build and tests

Status: done and committed.

### 3.1 What was added

| Path | Content |
|---|---|
| `makefile` | Build, test, clean and remote-test targets |
| `.gitattributes` | Text files use LF line endings on every platform; `.vol`, `.raw`, `.pdf`, `.png` are never converted |
| `include/version.hpp`, `src/version.cpp` | The first library function, `denoiser::version()` |
| `src/main.cpp` | The command-line program. It recognises `info`, `noise`, `run`, `--version` and `--help`; the three commands only report that they are not implemented yet |
| `tests/test_main.cpp` | Test runner (doctest supplies `main`) |
| `tests/test_setup.cpp` | Two tests of the setup: the version text is well formed, and the two tracked test scans are present with the right size |
| `third_party/doctest/` | doctest 2.4.12, one header, with its MIT licence text |
| `run/`, `latex/` | Empty for now (a `.gitkeep` file keeps them in git) |

### 3.2 Commands

Run from the repository root.

| Command | Effect |
|---|---|
| `make` | Builds the program `build/denoiser` |
| `make test` | Builds and runs the unit tests (`build/run_tests`) |
| `make clean` | Removes `build/` and `build-san/` |
| `make test SANITIZE=1` | Builds into `build-san/` with address and undefined-behaviour checks, then runs the tests. Linux only |
| `make remote-test` | Sends the last commit to the second machine and runs the tests there (section 3.4) |
| `make help` | Lists the targets |

### 3.3 Build choices

- **Output goes to `build/`.** Object files and programs stay out of the source
  folders, and `build/` is already ignored by git.
- **Flags: `-O2 -std=c++17 -Wall -Wextra`, with OpenMP.** There is no
  `-march=native` and no `-ffast-math`, so that two machines compile the same
  arithmetic (section 1.4). Whether `-march=native` is worth adding for speed
  is measured in step 1.7.
- **Header dependencies are tracked automatically.** Changing a header
  rebuilds exactly the files that include it.
- **New source files need no makefile change.** Every `src/*.cpp` except
  `main.cpp` is library code and is linked into both the program and the
  tests; every `tests/*.cpp` is part of the test program.
- **On Windows the compiler's runtime is linked into the program (`-static`).**
  Without it the test program did not start from Git Bash: Git for Windows
  ships an older `libstdc++` DLL that was found before the compiler's own.
- **On Windows `make` needs the Unix tools of Git for Windows on the PATH.** It
  was tested from Git Bash and from PowerShell.

### 3.4 The second machine

A Linux machine with an NVIDIA GPU is the second platform (section 1.9). The
repository refers to it only by the SSH host alias `gpu`; the alias is defined
in `~/.ssh/config` on the development machine, outside the repository.

One-time setup:

1. Add a `Host gpu` entry with the machine's address and user name to
   `~/.ssh/config`. Key login must work without a prompt.
2. Clone the repository on that machine into `~/denoiser`.
3. On the development machine: `git remote add gpu gpu:denoiser`.

After that, `make remote-test` pushes the last commit to the branch
`remote-test` of that clone, checks it out there and runs `make test`.
Uncommitted changes are not sent, and nothing goes to GitHub. Another alias or
folder can be given as `make remote-test REMOTE=name REMOTE_DIR=folder`.

### 3.5 Results

| Platform | Compiler | `make` | `make test` | `make test SANITIZE=1` |
|---|---|---|---|---|
| Windows 11, development machine | MinGW g++ 16.2 | builds | 2 test cases, 12 checks, all pass | not available |
| Linux, second machine | g++ 15.2 | builds | 2 test cases, 12 checks, all pass | all pass, no sanitizer report |

Both builds are free of compiler warnings. After the step was committed,
`make remote-test` ran with the same result on the second machine.

### 3.6 Open points

- ~~LaTeX is not installed on either machine yet.~~ Resolved: LaTeX is now
  installed on the second machine (`pdflatex` and `latexmk` found there).
  Reports are built on that machine; a make target that sends the report
  source there and fetches the PDF is added with the first report (step 1.9).
- ~~Branch per main phase or `main`?~~ Decided: work continues on `main`.
  There is one developer and each step is reviewed before it is committed.
  Section 1.5 is changed accordingly.

---

## 4. Step 0.2 — The original filter as reference program

Status: done and committed.

### 4.1 What was added

| Path | Content |
|---|---|
| `makefile`, target `reference` | Compiles `ORIGINAL_CODE/denoiserVersionA.cpp` without any change into two programs (section 4.3) |
| `tests/reference/run_reference.py` | Runs a reference program on a scan folder (`.vgi` + `.vol`) and writes the result as `.vol` + `.vgi` |
| `tests/reference/compare_volumes.py` | Compares two volumes voxel by voxel: number of differing voxels, largest and RMS difference |
| `tests/reference/slice_images.py` | Writes PNG images of slices for visual inspection: input, filtered, difference (section 4.7) |
| `tests/reference/one_worker.cpp` | A few lines that make the original source start one worker thread instead of many |

The original source stays outside git. To build the reference on another
machine, copy that one file into `ORIGINAL_CODE/` of the clone there.

### 4.2 Commands

```
make reference
python tests/reference/run_reference.py tests/data/Sample2_5mu_c64 --sigma 10 --one-worker
python tests/reference/compare_volumes.py a.vol b.vol
python tests/reference/slice_images.py tests/data/Sample2_5mu_c64 build/reference/Sample2_5mu_c64_ref_s10.vol
```

The Python command is `python` on Windows and `python3` on Linux. On Windows
`python3` is only a placeholder that reports that Python is missing.

`run_reference.py` does what section 2.6 announced: it converts the scan to a
temporary float file (value = count × 255 / 65535), runs the original program
on it, converts the result back to 16-bit and deletes the temporary files.
`--sigma` is on the 0–255 scale. Results go to `build/reference/` unless
`--out` names another folder; `--keep-float` also keeps the unrounded result
as a `.f32` file for exact comparisons. The script holds the volume in memory
and is meant for the test scans only.

### 4.3 Finding: the original program is not repeatable

The original source compiles unchanged and without warnings with both
compilers (as C++20, which it needs). Two runs of it on the same input do not
give the same output:

| Comparison (Sample2 test scan, sigma 10) | Voxels differing | Largest difference |
|---|---|---|
| Original, run 1 against run 2, float result | 86 % | 0.0002 on the 0–255 scale |
| Original, run 1 against run 2, 16-bit result | 0.5 % | 1 count |

The cause is in the threading. The program starts one worker per processor
(minus one). The workers take search shifts from a shared counter, so which
worker handles which shift depends on timing, and each worker keeps its own
partial sums. The partial sums are added at the end, and floating-point
addition gives slightly different results for different groupings.

A program whose output changes between runs cannot serve as a regression
reference. The target `make reference` therefore builds two programs from the
same unchanged source:

| Program | Workers | Use |
|---|---|---|
| `build/denoiser_reference` | processors − 1, as the author built it | Run time of the original |
| `build/denoiser_reference_1w` | 1 | Repeatable reference for comparing results |

The one-worker program is made by linking `tests/reference/one_worker.cpp`,
which replaces the standard library's processor count with 1. The filter
source itself is not touched.

### 4.4 Results

All runs: 64³ test scans, sigma 10 (patch radius 1, search radius 10).

| Check | Result |
|---|---|
| One-worker program, run 1 against run 2, both machines, both scans | Identical, bit for bit |
| One-worker program, Windows/MinGW g++ 16.2 against Linux/g++ 15.2, both scans | Identical, bit for bit |
| One-worker against multi-worker program, float result | Largest difference 0.0055 on the 0–255 scale |
| One-worker against multi-worker program, 16-bit result | 5.8 % of voxels differ, by at most 2 counts |
| Result values outside 0–65535 after conversion, NaN or infinite values | None |

Run time of the original program on one 64³ test scan:

| Machine | Multi-worker | One worker |
|---|---|---|
| Development machine (11 workers) | 12–13 s | 38–51 s |
| Second machine (15 workers) | 7.6 s | 27–29 s |

The times are single runs, noted only to show that the reference is usable;
step 0.4 measures properly.

### 4.5 What this means for later steps

- **The one-worker program is the repeatable form of the original.** Its
  output is the same on every run and on both platforms. It was first meant
  as the regression reference; step 0.3 found that its 32-bit running sums
  are not accurate enough for that, and the brute-force filter took over that
  role (section 6.5). The one-worker program remains the way to state how far
  new code is from the original.
- **The 0.0055 difference is a first measurement for step 1.6.** One worker
  adds 9260 terms per voxel in one long chain; several workers add shorter
  chains. The gap between the two is rounding error of 32-bit sums, and it
  exceeds one 16-bit count (0.004). It is small against the noise (sigma about
  10), but it shows that the summation order must be fixed by design in the
  new code, not left to thread timing.
- **Many workers give little speed-up.** Fifteen workers are only 3.7 times
  faster than one. Likely causes are the items already listed in section 1.2
  (threads created per block, 200 MB of result storage per worker); step 1.7
  looks into it.

### 4.6 Open points

- The sigma of 10 used here was a placeholder. The earlier filtering of these
  samples used sigma 17 (answered in review). The two values fall in
  different rows of the original parameter table: up to 15 the patch radius
  is 1, from 15 to 30 it is 2. The runs above therefore did not exercise the
  patch size that was actually used. Step 0.4 takes the baseline at sigma 17
  and at sigma 10, so both rows are covered.
- A rough neighbour-difference estimate on the two test scans gives 12 and
  14, below the table's limit of 15, while 17 is above it. The estimate thus
  decides the patch size; step 1.4 looks at this when it reproduces the
  earlier estimate.
- ~~The `.vgi` writer shared with `make_crops.py` handles cubes only.~~
  Resolved in step 0.3: it accepts any volume size. The real writer is still
  step 1.2.

### 4.7 Visual inspection

`tests/reference/slice_images.py` replaces looking at results in ImageJ. It
takes the input volume and the filtered volume (each a scan folder or a `.vol`
file with its `.vgi`) and writes one PNG per axis into `build/slices/`. Each
image shows the same slice three times, left to right:

| Panel | Content |
|---|---|
| Input | The slice before filtering |
| Filtered | The slice after filtering, on the same grey scale |
| Difference | Filtered minus input; mid-grey is "no change" |

A difference panel that looks like pure noise means the filter removed only
noise. Outlines of fibres in it mean the filter also changed the structure.

Options: `--axis x|y|z|all` (default all), `--slice N` (default the middle
slice), `--window LOW HIGH` in counts (default the 0.5 and 99.5 percentiles of
the input slice), `--gain` for the difference panel (default 1), `--out`.
The script reads only the requested slices; one slice of a full
1142×1142×1000 scan takes about 4 seconds. It needs only the Python standard
library.

First look at the reference result (Sample2 test scan, sigma 10): the filtered
panel is clearly smoother and the difference panel shows noise without
visible structure. The 64³ test scans are too small to judge more than that
by eye: a slice of the full scan shows fibres running along z, but a 64-voxel
window holds only a few of them. A larger crop for visual checks, kept local
and not tracked, is proposed for step 0.4.

---

## 5. Research objectives and the requirements they set

Status: reviewed and approved. This chapter records
what the filter is for and what follows from it for the plan of section 1.6.

**Updated after `Sample3` (chapter 14).** The planned 1 µm scan will not
come. The scan to analyse is `Sample3`: 2.5 µm voxels, 2284 × 2284 × 2304,
the whole rod with air around it. Its fibres measure about 35–40 µm, not
20 µm, so they are about 15 voxels thick, close to the fine phantom. The
bore hole is not used as the air reference (section 14.4). Sections 5.1 and
5.6 below keep the original planning figures; where they differ, chapter 14
holds.

### 5.1 The measurement task

The samples are pultruded glass-fibre rods: glass fibres running along the
rod, with epoxy between them. The question to answer is whether the epoxy
holds small air bubbles.

| Property | Value | Source |
|---|---|---|
| Fibre diameter | Planned: about 20 µm. Measured in `Sample3`: about 35–40 µm; the material specification is wrong here, and the scan with its stated voxel size holds (chapter 14) | Project owner; measured |
| Glass share of the volume | about 60 % (datasheet: more than 60 %) | Project owner, supplier datasheet |
| Fibre direction | Along the scan's z axis. Fibre positions drift sideways from slice to slice and form gently twisted, rope-like bundles; no sharp bends | Project owner, from the 5 µm scans |
| Earlier experience | A median filter along z over 33 voxels (165 µm), with no window in x and y, improved the contrast of the 5 µm scans clearly | Project owner; parameters from the macros in `data/macros` (section 5.5) |
| Coming scans | Planned: 1 µm voxels. Delivered: `Sample3`, 2.5 µm voxels, rod turned down to 5 mm diameter with a bore hole of about 1 mm along the axis, whole rod in the field of view; no further scans | Project owner; chapter 14 |

What these numbers mean in voxels, assuming evenly spaced fibres:

| Quantity | Size | At 5 µm voxels | At 1 µm voxels |
|---|---|---|---|
| Fibre diameter | 20 µm | 4 | 20 |
| Distance between fibre centres | about 25 µm | 5 | 25 |
| Epoxy gap between two neighbouring fibres | about 5 µm | 1 | 5 |
| Largest epoxy pocket between three fibres | about 8 µm across | 1–2 | 8 |
| Window along z of the earlier median filter | 165 µm | 33 | 165 |

Two things follow directly. At 5 µm the epoxy is at most two voxels wide, so
the present scans cannot show glass and epoxy as separate regions; the 1 µm
scans can. And a bubble that sits in the epoxy without pushing fibres aside is
at most a few micrometres across: a handful of voxels even at 1 µm.

### 5.2 The analysis chain

| Stage | Input | Output | Phase |
|---|---|---|---|
| 1. Denoise | Raw scan | Filtered volume | 1–2 |
| 2. Classify | Filtered volume | Label per voxel: glass, epoxy or air | 4 |
| 3. Mask | Labels | Epoxy voxels away from fibre edges; air voxels in the bore hole | 4 |
| 4. Search | **Raw** scan, masks | Bubble candidates, judged against the epoxy level and the bore-hole air level | 4 |

The search goes back to the raw values on purpose. Non-local means averages
voxels whose surroundings look alike. A small bubble has few look-alikes, so
the filter either leaves it noisy or blends it into the epoxy. The filtered
volume is therefore used only to decide where the epoxy is.

### 5.3 Requirements

| # | Requirement | Reason | Where |
|---|---|---|---|
| R1 | Filter quality is judged by how well glass and epoxy can be told apart afterwards: share of misclassified voxels on the phantom, and whether fibre edges stay in place. PSNR is reported too but does not decide | Stage 2 is what the filter is for | Steps 0.3, 0.4, 1.5 |
| R2 | Voxel values stay linear from input to output: no clipping, no contrast stretch, same count scale in and out | The bore-hole calibration compares raw and filtered values with a reference level | Steps 1.2, 1.3 |
| R3 | The filtered volume has exactly the same voxel grid as the input, or a region of it with its offset in the run record | Masks made from the filtered volume are applied to the raw scan | Steps 1.3, 1.8 |
| R4 | Slow brightness drift across the rod is measured, and corrected if it would move the glass/epoxy threshold | A full slice of the 5 µm scans is not equally bright at centre and rim. The bore hole gives the air level at the centre only; air outside the rod gives a second point at the rim | Step 1.3 (measure), 4.1–4.2 |
| R5 | Search radius and patch radius are settable per axis | Section 5.5 | Step 1.5 |
| R6 | The epoxy mask can be shrunk by a settable number of voxels | A voxel on a fibre edge holds part glass and part epoxy and reads like "unusual epoxy", just as a bubble edge does | Step 4.3 |
| R7 | The bubble search states the smallest bubble it can find reliably | A bubble of N voxels stands out by contrast × √N / noise. Contrast comes from the bore hole, noise from the raw epoxy voxels. Single-voxel bubbles will probably stay below the limit | Steps 4.4, 4.5 |
| R8 | Filter defaults are reviewed on `Sample3` (originally: on the first 1 µm scan) | Radii are in voxels; structures are five times larger in voxels than in the scans used so far | Steps 1.5, 1.8 |
| R9 | A scan of 3.9 × 10⁹ voxels (three times the present size) is filtered in a practical time, block by block, on a GPU with less memory than the scan | Section 5.6 | Step 1.7, phase 2, phase 5 |

### 5.4 The phantom of step 0.3

The phantom imitates the 1 µm case, because the tracked 5 µm test scans cannot
show the structures that matter (section 5.1).

- Cylinders of 20 voxels diameter along z, filling about 60 % of the volume,
  with a small tilt and sideways drift so that they are not perfectly aligned.
- Epoxy between them, at a lower value than glass.
- An air-filled hole along the axis.
- Voids of several sizes in the epoxy, at known positions.
- Added noise of known strength; optionally a slow brightness drift from
  centre to rim.
- Written as `.vol` plus `.vgi`, together with the noise-free volume and the
  true label of every voxel.

A second, coarser version with fibres 4 voxels thick imitates the present
5 µm scans. Size, grey levels and noise strength are fixed in step 0.3; the
grey levels start from the histograms of the real scans.

### 5.5 Using the fibre direction in the filter

The structure changes slowly along z and quickly across it. The filter can
use that in two ways, both cheap in this algorithm:

| Change | Effect | Cost |
|---|---|---|
| Search window longer along z, shorter across | More true look-alikes per voxel | Lower than now: 11 × 11 × 41 shifts are about half of 21 × 21 × 21 |
| Patch longer along z | Patch comparison is less noisy, without mixing across fibre edges | None: the patch sum takes 8 look-ups for any box size |

Decision proposed: step 1.5 makes the radii settable per axis (R5). The
default stays the cube of the original code, so the regression baseline holds.
Whether a stretched window becomes the default is decided from the phantom
scores.

The filter used earlier on these rods is added to the baseline of step 0.4 as
a competitor. According to the macros kept in `data/macros`
(`median_filter_current_image.ijm`, `open_and_median_filter.ijm`) it was
ImageJ's "Median 3D" with radii x = 0, y = 0, z = 16 (an earlier setting,
commented out, was z = 15). That is a median over a single column of 33 voxels
along z, 165 µm at 5 µm voxels, with no window in x and y. The baseline holds
two filters along z with that window: the median, and the mean for comparison.

Both are far cheaper than NLM. Their weakness is the twist: within the window
a fibre moves sideways, so they mix glass and epoxy at fibre edges, while NLM
still finds matching voxels in the neighbouring columns. The median handles
this better than the mean, because it keeps an edge as long as the fibre
stays in the column for more than half the window. The phantom scores show
how much NLM gains over them, and at what tilt.

### 5.6 Size of the 1 µm scan

Answered in review: the scanned region is widened in x and y so that it holds
enough rod around the bore hole, and shortened in z if the voxel count gets
too large. It stays inside the 5 mm rod sideways. The total may grow to three
times the present count: 3 × 1142 × 1142 × 1000 = 3.9 × 10⁹ voxels.

The bore hole is 900 µm in diameter (confirmed in review), which is 900 voxels.

| x × y × z (voxels = µm) | Rod around the hole, each side | Rod volume in the scan | Share of voxels that is rod | `.vol` size |
|---|---|---|---|---|
| 1600 × 1600 × 1500 | 350 µm (14 fibre spacings) | 2.9 mm³ | 75 % | 7.7 GB |
| **2000 × 2000 × 975** | **550 µm (22 fibre spacings)** | **3.3 mm³** | **84 %** | **7.8 GB** |
| 2400 × 2400 × 675 | 750 µm (30 fibre spacings) | 3.5 mm³ | 89 % | 7.8 GB |

**Recommended: 2000 × 2000 × 975**, with the bore hole centred.

- The ring of rod around the hole is 22 fibre spacings wide. That holds
  several thousand fibres per slice and leaves material well away from the
  drilled surface, where drilling damage could be mistaken for bubbles.
- 975 slices are about the present depth. The filter needs depth only for its
  search along z (some tens of voxels), so more slices mainly add more of the
  same fibres, while more width adds new fibres and new epoxy pockets.
- Going wider than 2000 gains little rod volume (3.5 against 3.3 mm³) and
  costs a third of the depth.

Points to settle with the CT lab:

1. **Detector width.** The metadata of the present scans show a detector of
   1152 × 1152 pixels, which gives the 1142 voxels across. If a single scan
   cannot be wider than that, 2000 voxels need a finer detector mode or
   several scans joined together. If neither is possible, the fallback is
   about 1150 × 1150 × 2900 with the hole off-centre, so that the field of
   view holds a segment of the hole and otherwise rod. A centred 900 µm hole
   would leave a ring of only 125 µm.
2. **Scan inside the sample.** The field of view (2 mm) is smaller than the
   sample (5 mm). Reconstructions of such scans typically show a brightness
   drift towards the edge of the field of view. That makes requirement R4
   more important, and the air outside the rod is no longer available as a
   second reference: the bore hole is the only air in the picture.
3. **Hole size.** The air reference needs some thousands of voxels, not
   600 000 per slice. A smaller hole (200–300 µm), if it can be drilled,
   would leave more of the scan for rod.

Consequences for this project:

- **Run time.** The filter's time grows in proportion to the voxel count. The
  original program would need about 40 hours for such a scan (14 hours for
  the present size, according to its author). Production runs therefore need
  the speed work of step 1.7 and a GPU version (requirement R9).
- **Memory.** The scan is 7.8 GB as 16-bit counts and twice that as floats,
  more than the memory of the GPU on the second machine. The filter must work
  block by block on the GPU too; the block design of phase 2 allows that.
- **No fixed size.** Nothing in the code may assume 1142 × 1142 × 1000 or a
  cube; readers and writers take the size from the `.vgi` file.

### 5.7 Changes to the plan

| Place | Change |
|---|---|
| Section 1.1 | Pointer to this chapter |
| Step 0.3 | Phantom as in section 5.4, with true labels; scoring script |
| Step 0.4 | Phantom scores of the original filter and of a median and a mean filter along z |
| Step 1.3 | Linear, unclipped mapping stated as a requirement; brightness drift measured |
| Step 1.5 | Radii settable per axis |
| Phase 4 (new) | Classification, masks, bubble search, validation, report |
| Phase 5 (new) | GPU versions of the subfunctions, needed for production runs on 1 µm scans |
| Sections 1.9, 4.6 | Sigma 17 recorded; the baseline of step 0.4 includes it |
| Step 3.2 | Final report moves after phase 4 |
| Sections 1.7, 1.9 | Two risks and the geometry question added |

---

## 6. Step 0.3 — Phantom, scoring and the brute-force filter

Status: done and committed.

### 6.1 What was added

| Path | Content |
|---|---|
| `tests/phantom/make_phantom.py` | Makes a synthetic rod scan with known noise, the noise-free volume and the true material of every voxel (section 6.2) |
| `tests/phantom/score.py` | Scores a volume against a phantom: error, share of misclassified voxels, void contrast (section 6.3) |
| `include/nlm_bruteforce.hpp`, `src/nlm_bruteforce.cpp` | The filter written straight from its definition, in double precision, with radii per axis; and the parameter table of the original program as a function (section 6.4) |
| `tests/test_nlm_bruteforce.cpp` | Eight unit tests of the two functions |
| `tests/reference/bruteforce_main.cpp`, `make bruteforce` | The brute-force filter behind the command line of the original program -> `build/denoiser_bruteforce` |
| `tests/reference/run_reference.py` | New option `--bruteforce`; volumes no longer need to be cubes |
| `tests/data/make_crops.py` | The shared `.vgi` writer accepts any volume size |

### 6.2 The phantom

```
python tests/phantom/make_phantom.py --preset fine
python tests/phantom/make_phantom.py --preset coarse
```

Output below `build/phantom/` (not tracked; the same seed gives the same
files on every platform):

| Folder | Content |
|---|---|
| `<name>/` | The noisy scan as `.vol` + `.vgi`, 16-bit; `phantom.txt` with every setting, voxel counts and file checksums; `voids.csv` with centre, diameter and voxel count of every void |
| `<name>_clean/` | The same volume without noise |
| `<name>_labels/` | Material of every voxel, 8-bit: 0 air in the bore hole, 1 epoxy, 2 glass, 3 air in a void; 16 is added for an edge voxel that mixes two materials |

| Setting | `fine` (imitates 1 µm scans) | `coarse` (imitates 5 µm scans) |
|---|---|---|
| Size | 160 × 160 × 96 | 64 × 64 × 64 |
| Fibre diameter | 20 voxels | 4 voxels |
| Bore-hole diameter | 40 voxels | 16 voxels |
| Void diameters, 6 voids of each | 1, 3, 5, 7 voxels | 1, 3 voxels |
| Twist about the rod axis | 0.0005 rad per slice | 0.0025 rad per slice |
| Glass share | 60 % requested; 59 % and 60 % obtained outside the bore hole | |
| Sideways tilt | 0.02 in x and 0.01 in y, voxels per slice | |
| Noise sigma | 14 on the 0–255 scale (3598 counts) | |

Every setting can be changed on the command line (`--size`, `--sigma`,
`--twist`, `--void-diameters`, `--drift` for a brightness drift from centre to
rim, and so on; see `--help`).

How it is built:

- **Fibres** are circles on a hexagonal grid whose spacing gives the glass
  share. Each is moved by a random offset small enough that fibres never
  overlap. From slice to slice all fibres rotate about the rod axis and shift
  sideways together, so they stay apart at every depth. The bore hole stays on
  the axis.
- **Edges** are one voxel wide: a voxel cut by a fibre edge or by the bore
  wall gets a mixed value.
- **Voids** are balls centred on a pure-epoxy voxel. Only epoxy voxels inside
  the ball become air, so the fibres around a large void cut into it, as they
  would around a real bubble that does not push fibres aside. A void of
  7 voxels diameter keeps 120–170 of the ball's 179 voxels.
- **Noise** is independent from voxel to voxel and very close to a normal
  distribution. It is made from integer random numbers only, which is what
  makes the files identical on both platforms.

Grey levels, in counts:

| Material | Level | Where it comes from |
|---|---|---|
| Air | 18 000 | The `.pcr` files of the two scans give the attenuation that counts 0 and 65535 stand for; zero attenuation falls at count 17 900 and 15 400 |
| Epoxy | 26 000 | Assumption, see below |
| Glass | 38 000 | Assumption, see below |

The mean count of the two test scans is 32 900 and 27 600. That mean is a mix
of 60 % glass and 40 % epoxy, which the 5 µm scans do not show separately. The
split assumes that glass attenuates 2.5 times as strongly as epoxy. This ratio
is an assumption of mine, not a measurement; it sets the contrast between
glass and epoxy (12 000 counts, 3.3 times the noise sigma) and so how hard the
phantom is. It is to be replaced by the measured ratio from the first 1 µm
scan.

What the phantom leaves out: real CT noise is correlated between neighbouring
voxels, real edges are blurred over more than one voxel, and fibres vary in
diameter. These can be added when the first 1 µm scan shows how much they
matter.

### 6.3 The scores

```
python tests/phantom/score.py build/phantom/phantom_fine <volume to score>
```

| Score | Meaning |
|---|---|
| `rmse`, `psnr` | Error against the noise-free volume, on the 0–255 scale; PSNR = 20 log₁₀(255 / rmse) |
| `wrong_all` | Share of voxels classified wrongly. Each voxel is classified from its value alone, with fixed thresholds halfway between the air, epoxy and glass levels |
| `wrong_interior` | The same among voxels that hold one material only |
| `wrong_edge` | The same among edge voxels |
| `void_contrast` | How much of the step from epoxy down to air is left in the void voxels: 1 = as dark as air, 0 = filled in to the epoxy level |

A table of true material against classified material is printed as well.

First scores, with the original program (the proper baseline is step 0.4):

| Phantom | Volume scored | PSNR | `wrong_all` | `wrong_interior` | `wrong_edge` | `void_contrast` |
|---|---|---|---|---|---|---|
| fine | Noisy scan, unfiltered | 25.2 dB | 12.1 % | 10.2 % | 25.6 % | 0.98 |
| fine | Original filter, sigma 14 | 38.1 dB | 1.5 % | 0.06 % | 11.8 % | 0.07 |
| fine | Original filter, sigma 17 | 39.9 dB | 1.2 % | 0.05 % | 9.3 % | 0.25 |
| coarse | Noisy scan, unfiltered | 25.2 dB | 18.1 % | 8.2 % | 26.2 % | 1.04 |
| coarse | Original filter, sigma 14 | 31.8 dB | 8.5 % | 0.17 % | 15.2 % | −0.57 |
| coarse | Original filter, sigma 17 | 32.0 dB | 7.5 % | 0.09 % | 13.5 % | −0.23 |

What the numbers say:

- **The filter does what the classification needs.** On the fine phantom the
  share of wrongly classified voxels falls from 12 % to about 1 %, and nearly
  all remaining errors are edge voxels, which are mixtures anyway.
- **The filter removes the voids.** In the unfiltered scan the void voxels are
  as dark as air (contrast 0.98). After filtering only 7–25 % of the step is
  left. This confirms the plan of section 5.2: bubbles must be searched in the
  raw data.
- **At 5 µm the filter cannot separate the materials.** On the coarse phantom
  8 % of the voxels stay wrong, and the voids end up brighter than the epoxy
  around them (negative contrast), because the filter fills them with values
  from nearby glass edges.
- **Sigma 17 scores better than the true sigma of 14 here.** Sigma 17 uses the
  larger patch of the parameter table (radius 2 instead of 1). Step 0.4 looks
  at this over a range of sigma values.

### 6.4 The brute-force filter

`nlmBruteForce()` computes the filter exactly as its definition reads: for
every voxel and every shift in the search window it sums the squared
differences of the two patches voxel by voxel, turns the sum into a weight
and averages. The formulas, taken from the original source, are written out in
`include/nlm_bruteforce.hpp`. Differences from the original program are in
the arithmetic only:

| | Original program | Brute force |
|---|---|---|
| Patch distance | Through a running-sum table in 32-bit floats | Summed directly in double precision |
| Weighted sums | 32-bit floats | Double precision |
| Order of operations | Depends on thread timing (section 4.3) | Fixed per voxel; independent of the number of threads |
| Patch and search radius | One value for all axes | One value per axis (requirement R5) |
| Cost per voxel and shift | 8 look-ups | One operation per patch voxel |

It is slow by design and meant for volumes up to about 64³: a 64³ volume at
sigma 10 takes 34 s on the development machine.

`originalParams(sigma)` returns the patch radius, search radius and `h` that
the original program picks for a noise level.

Unit tests (`make test`, now 10 test cases with 772 checks): the parameter
table; a constant volume stays unchanged; a three-voxel case worked out by
hand; a search window of one voxel returns the input; results stay within the
input's range; mirroring the volume mirrors the result; swapping two axes of
volume and radii swaps the result; bad arguments are rejected.

### 6.5 Finding: the original program's 32-bit running sums cost accuracy

```
make bruteforce
python tests/reference/run_reference.py build/phantom/phantom_tiny --sigma 10 --bruteforce --keep-float
python tests/reference/run_reference.py build/phantom/phantom_tiny --sigma 10 --one-worker --keep-float
python tests/reference/compare_volumes.py build/reference/phantom_tiny_ref_s10.f32 build/reference/phantom_tiny_bf_s10.f32
```

Brute force against the one-worker original program, differences on the 0–255
scale:

| Volume | Sigma | Largest difference | RMS difference |
|---|---|---|---|
| 32³ phantom | 10 | 2.37 | 0.037 |
| 32³ phantom | 17 | 0.53 | 0.012 |
| 64³ test scan (Sample2) | 10 | 2.74 | 0.049 |

A difference of 2.7 is about 700 counts. Most voxels agree closely; a small
number are off by a lot, at any distance from the volume's edge.

To find the cause, a throwaway copy of the original source was changed in one
respect only: the running-sum table and the distance taken from it were
switched from 32-bit to 64-bit floats. That copy agrees with the brute-force
filter to 0.007 at the worst (RMS 0.0006) for both sigma values. So:

- **The brute-force filter computes the same filter as the original
  program.** The definition in the header is the right one.
- **The differences come from the 32-bit running sums.** The table adds up
  squared differences over the whole block, reaching values of 10⁸ and more,
  where a 32-bit float resolves only steps of 8 or 16. A patch distance is
  the small difference of eight such large numbers, so it is off by tens,
  while the filter strength `h²` is 16 (at sigma 10). For voxels with few
  good matches that error changes the weights noticeably.
- **The error grows with the block size.** The original program works in
  blocks of 256³, where the running sums are far larger than in these small
  volumes. Step 0.4 measures this on a larger crop.

This answers the "numerical risk (not yet tested)" of section 1.2 ahead of
step 1.6: the risk is real, and double precision in the running sums removes
it. The consequence for the acceptance rule of phase 1 ("the output matches
the reference within a stated tolerance") is that the tolerance against the
original program cannot be tight.

**Decided in review: the brute-force filter is the reference.** New code is
required to match it tightly on the small test volumes. Its difference from
the original program is measured, reported and explained by this finding.
The acceptance rule in section 1.6 is changed accordingly. Because the
brute-force filter is in git, the reference can now be rebuilt from a fresh
clone, which the original program could not.

### 6.6 Results on both platforms

| Check | Development machine (Windows, MinGW g++ 16.2) | Second machine (Linux, g++ 15.2) |
|---|---|---|
| `make test` | 10 test cases, 772 checks, all pass | the same |
| `make test SANITIZE=1` | not available | all pass, no sanitizer report |
| Compiler warnings | none | none |
| Phantom files (fine, coarse and a 32³ one) | | checksums identical to the development machine |
| Brute-force result on the 32³ phantom | | identical, bit for bit |
| Brute force, 32³ phantom, sigma 10 | 8 s | 1.2 s |

### 6.7 Open points

- **Glass-to-epoxy ratio of 2.5** is assumed (section 6.2).
- **The phantoms are not tracked.** They are regenerated from the seed, and
  the checksums in `phantom.txt` show that both platforms get the same files.
  Step 0.4 stores the reference outputs it needs in `tests/data/`.
- **The Python scripts are for phantoms only.** Generating and scoring the
  fine phantom take a few seconds each, but both hold the volume in memory, so
  they do not suit full scans.

---

## 7. Step 0.4 — Baseline

Status: **done, committed.**

This step records the numbers that later steps are compared with: how fast
the original program is, how much memory it takes, how far it is from the
brute-force reference, and how well it and the simple z filters score on the
phantoms. Three results matter beyond the bookkeeping, and they are stated
first.

### 7.1 Main results

1. **The original program's error grows with the block size.** Against the
   brute-force filter it is off by up to 2.7 (on the 0–255 scale) in a 64³
   volume, 7.5 in a 128³ volume and 17.6 in a 232³ volume, at sigma 10. The
   program filters real scans in blocks of 256³, so this is its working
   condition. At sigma 17, the value used on the real samples, the error is
   much smaller: up to 1.4, with an RMS of 0.04 (section 7.4).
2. **A plain mean along z classifies the fine phantom as well as the original
   filter.** A window of 17 slices leaves 0.98 % of the voxels wrong, the
   original filter at its best sigma 1.09 %. The original filter gives the
   lower noise (40.8 dB against 38.2 dB). The phantom favours the z filters,
   so this is a lead to follow, not a verdict (section 7.5).
3. **The original filter's quality depends sharply on sigma.** It is best at
   sigma 16–17 for a true noise sigma of 14, and it collapses when sigma is
   set to twice the true value (section 7.5).

### 7.2 What was added

| File | Purpose |
|---|---|
| `run/baseline.py` | Runs the whole baseline and writes the result tables |
| `run/baseline/windows/`, `run/baseline/linux/` | The result tables of the two machines: `timing.csv`, `scores.csv`, `accuracy.csv` |
| `tests/phantom/z_filter.py` | Median or mean filter along z, the kind of filter used on the rods earlier (section 5.5) |
| `tests/data/original_outputs/` | Results of the original program (one worker) for the two tracked test scans at sigma 10 and 17: four `.vol` + `.vgi` pairs, 0.5 MB each |
| `tests/reference/run_reference.py` | Now also reports the peak memory of the program it runs (measured on Linux only) |
| `tests/data/make_crops.py` | New options `--centre`, `--scan` and `--out`, for cutting larger local crops |

```
make reference bruteforce
python run/baseline.py                          everything
python run/baseline.py --parts timing accuracy --sizes 64
```

Larger crops for the accuracy part are local only (`data/crops/`, not
tracked). They are cut from the middle of scan `Sample2_5mu` with:

```
python tests/data/make_crops.py --scan Sample2_5mu --size 128 --centre --out data/crops
python tests/data/make_crops.py --scan Sample2_5mu --size 232 --centre --out data/crops
```

The 232³ crop is the largest that the original program filters as one block
(232 voxels plus a border of 12 on each side at sigma 17 make 256). It also serves for
looking at results by eye. The full baseline took about 2.5 hours on the
second machine, nearly all of it for the 232³ crop; on the development
machine only the timing and the 64³ accuracy were run.

### 7.3 Run time and memory

64³ test scans, best of three runs. The two scans give the same times within
a few per cent; the table shows `Sample1_18p15_5mu_c64`.

| Program | Sigma | Development machine | Second machine | Peak memory (second machine) |
|---|---|---|---|---|
| Original, all workers | 10 | 13.8 s | 7.6 s | 3 908 MB |
| Original, all workers | 17 | 12.6 s | 8.6 s | 3 908 MB |
| Original, one worker | 10 | 26.4 s | 27.1 s | 324 MB |
| Original, one worker | 17 | 31.4 s | 31.1 s | 324 MB |
| Brute force | 10 | 29.7 s | 11.0 s | 26 MB |
| Brute force | 17 | 75.1 s | 32.5 s | 26 MB |

Larger volumes, second machine, one run each:

| Volume | Sigma | Original, one worker | Brute force (all cores) |
|---|---|---|---|
| 64³ | 10 | 28 s | 11 s |
| 64³ | 17 | 32 s | 32 s |
| 128³ | 10 | 232 s | 90 s |
| 128³ | 17 | 233 s | 258 s |
| 232³ | 10 | 1 288 s | 541 s |
| 232³ | 17 | 1 232 s | 2 949 s |

What the numbers say:

- **Memory is the original program's weak point.** It takes 3.9 GB to filter
  a 0.5 MB volume, about 324 MB for every worker, whatever the volume size.
  The brute-force filter needs 26 MB for the same job. Step 1.7 (smaller
  per-thread storage) starts from here.
- **The original program's run time grows in proportion to the voxel count**,
  about 105 s per million voxels with one worker and about 29 s per million
  voxels with all workers on the second machine. It does not depend on the
  patch size. For a present scan (1142 × 1142 × 1000 voxels) this projects to
  roughly 10 hours, in line with the 14 hours the author reported, and to
  roughly 30 hours for the planned 2000 × 2000 × 975 scan. These are the
  figures the optimisation of step 1.7 and the GPU version of phase 5 are
  measured against.
- **The brute-force filter is usable as a reference up to about 128³.** Its
  run time grows with the patch size, so sigma 17 costs three times as much
  as sigma 10. The 64³ test scans take 11–32 s on the second machine and
  30–75 s on the development machine, which is acceptable for a check that is
  run once per step. The 232³ run at sigma 17 took 49 minutes.

### 7.4 Accuracy of the original program

Original program (one worker) against the brute-force filter on the same
volume. Float results are on the 0–255 scale; one unit is 257 counts.

| Volume | Sigma | Largest difference | RMS difference | Largest, in counts | RMS, in counts | Voxels that differ in the 16-bit result |
|---|---|---|---|---|---|---|
| `Sample1_18p15_5mu_c64` | 10 | 5.29 | 0.088 | 1 359 | 22.5 | 52 % |
| `Sample1_18p15_5mu_c64` | 17 | 1.08 | 0.022 | 276 | 5.6 | 64 % |
| `Sample2_5mu_c64` | 10 | 2.74 | 0.049 | 705 | 12.5 | 68 % |
| `Sample2_5mu_c64` | 17 | 0.24 | 0.003 | 63 | 0.9 | 31 % |
| `Sample2_5mu_c128` | 10 | 7.53 | 0.148 | 1 936 | 38.1 | 89 % |
| `Sample2_5mu_c128` | 17 | 0.39 | 0.008 | 100 | 2.0 | 49 % |
| `Sample2_5mu_c232` | 10 | 17.64 | 0.480 | 4 533 | 123.3 | 97 % |
| `Sample2_5mu_c232` | 17 | 1.43 | 0.036 | 367 | 9.2 | 71 % |

The 64³ rows are identical on both machines, digit for digit. The brute-force
results for the 64³ scans are identical bit for bit on both machines, and so
are the original program's one-worker results.

What the numbers say:

- **The error grows with the block size.** This fits the cause found in step
  0.3: the running sums are kept in 32-bit floats, and the larger the block,
  the larger the sums and the coarser their last digit. From 64³ to 232³ the
  RMS difference grows tenfold.
- **Small sigma suffers most.** The filter compares each patch distance with
  a threshold that grows with sigma² and with the patch size (5 400 at sigma
  10, 72 250 at sigma 17). The same rounding error in the distance is a much
  larger share of the smaller threshold.
- **At the setting used on the real samples the error is small.** Sigma 17
  with 256³ blocks gives an RMS difference of about 0.04 on the 0–255 scale,
  against a noise sigma of 17. Earlier results made at sigma 17 are therefore
  not called into question. A run at sigma 15 or below would be: there the
  largest errors reach 7 % of the full scale.
- **For the tolerance of phase 1** this confirms the decision of section 6.5.
  New code is compared with the brute-force filter; the table above is the
  stated and explained distance of the original program from it.

### 7.5 Phantom scores

Scores as defined in section 6.3. The phantoms have a true noise sigma of 14.
Results of the second machine; the original program ran with all workers.

**Fine phantom** (20-voxel fibres, as in the coming 1 µm scans):

| Filter | Setting | PSNR | `wrong_all` | `wrong_interior` | `wrong_edge` | `void_contrast` |
|---|---|---|---|---|---|---|
| None | | 25.2 dB | 12.05 % | 10.19 % | 25.6 % | 0.98 |
| Original | sigma 8 | 30.0 dB | 3.60 % | 0.53 % | 26.0 % | −0.35 |
| Original | sigma 10 | 31.5 dB | 2.77 % | 0.29 % | 20.9 % | −0.30 |
| Original | sigma 12 | 34.6 dB | 1.85 % | 0.10 % | 14.7 % | −0.15 |
| Original | sigma 14 | 38.1 dB | 1.47 % | 0.06 % | 11.8 % | 0.07 |
| Original | sigma 15 | 39.3 dB | 1.41 % | 0.05 % | 11.3 % | 0.16 |
| Original | **sigma 16** | **40.8 dB** | 1.09 % | 0.05 % | 8.7 % | 0.10 |
| Original | sigma 17 | 39.9 dB | 1.16 % | 0.05 % | 9.3 % | 0.25 |
| Original | sigma 20 | 36.2 dB | 1.51 % | 0.06 % | 12.1 % | 0.22 |
| Original | sigma 25 | 34.3 dB | 2.36 % | 0.22 % | 18.0 % | 0.01 |
| Original | sigma 30 | 26.8 dB | 8.61 % | 3.65 % | 44.8 % | −0.05 |
| Original | sigma 35 | 21.4 dB | 36.06 % | 33.83 % | 52.3 % | −0.48 |
| Median along z | radius 1 | 28.7 dB | 4.50 % | 2.72 % | 17.5 % | 0.87 |
| Median along z | radius 2 | 30.6 dB | 2.58 % | 0.98 % | 14.3 % | 0.77 |
| Median along z | radius 4 | 32.8 dB | 1.55 % | 0.21 % | 11.4 % | 0.50 |
| Median along z | radius 8 | 35.2 dB | 1.18 % | 0.07 % | 9.3 % | 0.19 |
| Median along z | radius 16 | 36.8 dB | 1.19 % | 0.06 % | 9.4 % | 0.06 |
| Median along z | radius 32 | 35.5 dB | 2.05 % | 0.18 % | 15.7 % | −0.02 |
| Mean along z | radius 1 | 29.9 dB | 3.05 % | 1.39 % | 15.2 % | 0.81 |
| Mean along z | radius 2 | 32.1 dB | 1.75 % | 0.33 % | 12.1 % | 0.69 |
| Mean along z | radius 4 | 34.6 dB | 1.20 % | 0.07 % | 9.5 % | 0.48 |
| Mean along z | **radius 8** | 37.0 dB | **0.98 %** | 0.06 % | 7.7 % | 0.26 |
| Mean along z | radius 16 | 38.2 dB | 1.04 % | 0.06 % | 8.2 % | 0.11 |
| Mean along z | radius 32 | 35.6 dB | 1.99 % | 0.17 % | 15.3 % | 0.02 |

The original filter took 45 s per run on this phantom (204 s at sigma 35,
which uses the larger search window), the z filters 1–7 s as Python scripts.

**Coarse phantom** (4-voxel fibres, as in the present 5 µm scans), the best
setting of each filter and the settings next to it:

| Filter | Setting | PSNR | `wrong_all` | `wrong_interior` | `wrong_edge` | `void_contrast` |
|---|---|---|---|---|---|---|
| None | | 25.2 dB | 18.1 % | 8.22 % | 26.2 % | 1.04 |
| Original | sigma 14 | 31.8 dB | 8.5 % | 0.17 % | 15.2 % | −0.57 |
| Original | **sigma 16** | 33.1 dB | 6.9 % | 0.07 % | 12.5 % | −0.31 |
| Original | sigma 17 | 32.0 dB | 7.5 % | 0.09 % | 13.5 % | −0.23 |
| Original | sigma 25 | 24.0 dB | 36.8 % | 17.6 % | 52.4 % | −0.67 |
| Median along z | radius 4 | 32.4 dB | 6.7 % | 0.16 % | 12.0 % | −0.02 |
| Median along z | radius 8 | 33.3 dB | 6.4 % | 0.06 % | 11.5 % | −0.21 |
| Mean along z | radius 4 | 34.2 dB | 5.4 % | 0.05 % | 9.8 % | 0.13 |
| Mean along z | **radius 8** | **34.4 dB** | **5.4 %** | 0.03 % | 9.8 % | −0.10 |
| Mean along z | radius 16 | 30.4 dB | 10.5 % | 0.75 % | 18.4 % | −0.26 |

All rows are in `run/baseline/linux/scores.csv`.

What the numbers say:

- **Sigma is not a safe dial on the original filter.** The best result comes
  at sigma 16, the first value that uses the larger patch (radius 2), not at
  the true sigma of 14. Above sigma 20 the result gets worse quickly, and at
  about twice the true sigma the filter treats all patches as alike and
  becomes a plain average over the whole search window: on the fine phantom
  36 % of the voxels are then wrong, three times as many as without any
  filter. The value 17 used on the real samples is close to the best one,
  provided the noise there is near 14–15 on the 0–255 scale. Step 1.4 (noise
  estimate) therefore matters more than it looked, and step 1.5 should
  separate the choice of patch size from sigma.
- **Averaging along the fibres works.** With a window of 9–33 slices the mean
  along z classifies as well as the original filter or slightly better, on
  both phantoms, at a tiny fraction of the cost. The mean does better than
  the median throughout. This supports requirement R5 (separate radii for x,
  y and z): a Non-Local Means filter that searches further along z than
  across should combine the strengths of both.
- **The window along z has an upper limit set by the twist.** Radius 32 on
  the fine phantom and radius 16 on the coarse one are clearly worse, because
  over that length the fibres have moved sideways by a good part of their
  diameter. The median with radius 16 that was used earlier at 5 µm is, by
  this measure, already past the best window (radius 8).
- **All good settings remove the voids.** Every filter that gets
  `wrong_all` near its minimum leaves less than 30 % of the void contrast.
  Short z windows keep the voids (radius 1–2: 70–87 %) but classify poorly.
  This confirms again that bubbles are searched in the raw data (section
  5.2).
- **At 5 µm no filter separates the materials well.** The best result on the
  coarse phantom leaves 5.4 % of the voxels wrong, nearly all of them edge
  voxels, which at four voxels per fibre are a large share of the volume.

How far these conclusions carry: the phantom favours the z filters. Its
noise is independent from voxel to voxel, while CT noise is correlated
between neighbours; its fibres are perfectly regular with one common twist;
and the fine phantom is only 96 slices deep, so the widest windows are cut
short at both ends. The comparison has to be repeated on real data when the
classification of phase 4 gives a way to judge it.

### 7.6 Stored outputs of the original program

`tests/data/original_outputs/` holds the one-worker results of the original
program for the two tracked test scans, at sigma 10 and sigma 17. They are
identical on both machines (same checksums). Since `ORIGINAL_CODE/` is not in
git, these files are what a fresh clone has of the original program's
behaviour. They are for stating how far new code is from the original, with
`tests/reference/compare_volumes.py`; the pass/fail reference is the
brute-force filter (section 6.5).

### 7.7 Results on both platforms

| Check | Development machine | Second machine |
|---|---|---|
| `make test` | 10 test cases, 772 checks, all pass | the same |
| Timing, 64³ test scans | measured | measured, with peak memory |
| Accuracy, 64³ test scans | measured | identical values |
| Accuracy, 128³ and 232³ crops | not run | measured |
| Phantom scores | not run | measured |
| Original program's one-worker outputs | stored in `tests/data/original_outputs/` | identical checksums |

### 7.8 Open points

- **Phase 0 is complete with this step.** Decided in review: no separate
  report for phase 0; its results go into the phase 1 report.
- **Per-axis radii come late in the plan.** Result 2 suggests that searching
  further along z is the most promising change to the filter itself. It is
  step 1.5 in the plan. It could be tried earlier, with the brute-force
  filter, which already takes separate radii for x, y and z, on the phantoms
  only. Proposal: do this as a short experiment at the start of step 1.5,
  not before, so that the reader and writer of steps 1.1–1.2 come first as
  planned.
- **The baseline is not part of `make test`.** It takes hours and is run by
  hand when a step calls for it.
- **The z filters are Python scripts for phantoms and small crops.** If a
  mean along z is to be used on full scans, it is added to the C++ program
  in phase 1.

---

## 8. Step 1.1 — Scan reader

Status: **done, committed.**

The program can now read a scan as the CT lab delivers it, without ImageJ
and without a converted copy. `denoiser info` is the first working command.

### 8.1 What was added

| File | Purpose |
|---|---|
| `include/scan_reader.hpp`, `src/scan_reader.cpp` | The scan reader |
| `include/volume.hpp` | Volume size and region, shared by all parts (the size was in `nlm_bruteforce.hpp` before) |
| `src/main.cpp` | The command `denoiser info` |
| `tests/test_scan_reader.cpp` | 10 test cases for the reader |

The program version is now 1.1.0, after the step it implements.

### 8.2 The command

```
denoiser info data/RAW/Sample2_5mu
```

```
Voxel file:   data/RAW/Sample2_5mu/Sample2_5mu_.vol
Size:         1142 x 1142 x 1000 voxels (1304164000)
Sample type:  16-bit unsigned integer, little-endian
Header:       0 bytes
Voxel size:   0.005 x 0.005 x 0.005 mm
File size:    2608328000 bytes, as expected
Minimum:      0
Maximum:      65535
Mean:         28235.24
Std. dev.:    4213.6733
```

This takes 8 seconds for the 2.6 GB scan on the development machine. The
scan may be given as its folder, its `.vgi` file or its `.vol` file.

A raw file that has no `.vgi` file is described by hand, for example one of
the float files of the old workflow:

```
denoiser info SampleB_BE255_250x250x250.raw --raw 250 250 250 --type f32 --big-endian
```

| Option | Meaning |
|---|---|
| `--raw W H D` | Volume size in voxels; marks the file as described by hand |
| `--type T` | `u8`, `u16` (default) or `f32` |
| `--big-endian` | Samples are stored highest byte first (default: lowest first) |
| `--header N` | Bytes to skip before the first voxel (default 0) |

Exit codes: 0 success, 1 wrong command line, 3 the scan cannot be read. The
message names the file and the reason, for example:

```
denoiser info: scan.vol: the file has 524288 bytes, but 64 x 64 x 63 voxels
of type 16-bit unsigned integer with a header of 0 bytes need 516096
```

### 8.3 The reader

All functions are documented in `include/scan_reader.hpp`.

| Function | What it does |
|---|---|
| `openScan(path)` | Finds the `.vgi` file, reads the description and checks the voxel file's size |
| `parseVgi(text, name)` | Reads the description from the text of a `.vgi` file |
| `describeRaw(path, size, type, byte order, header)` | The same description given by hand |
| `checkScan(info)` | Checks that the file has exactly header + voxels × bytes per voxel |
| `readRegion(info, region)` | Reads a box of voxels; only those voxels are read from the file |
| `readVolume(info)` | Reads all voxels; for small volumes |
| `scanStatistics(info)` | Minimum, maximum, mean and standard deviation, read slice by slice |

How it behaves:

- **What is taken from the `.vgi` file:** `size`, `bitsperelement`,
  `datatype`, `resolution` and `unit`, and `skipheader` if present. Keys are
  matched without regard to case, and the first occurrence counts, as in the
  Python scripts of phase 0.
- **The voxel file is found by name, not from the `.vgi` text.** It is the
  `.vgi` file's name with the extension `.vol`. The lab's `.vgi` files hold
  a path of the lab's own computer, which is of no use here.
- **Byte order.** The `.vgi` format does not state it; little-endian is
  assumed, as verified in section 2.3. Files described by hand can be
  big-endian.
- **Sample types:** 8-bit and 16-bit unsigned integers and 32-bit floats.
  Anything else is refused with a message that lists these.
- **Values are returned unchanged,** as 32-bit floats: a count of 31139
  becomes 31139.0. Mapping to the working range 0–255 is step 1.3.
- **Regions are zero-based** and must lie inside the volume; a region that
  does not fit is an error, not silently cut.
- **Large files work.** Positions are 64-bit throughout; reading single
  voxels at the end of the 2.6 GB scan gives the same values as an
  independent Python check.
- **Errors** are reported by exception with the file name in the message;
  the command line turns them into the messages above.

### 8.4 Tests

| Test case | Checks |
|---|---|
| `.vgi` text of a lab scan | Windows line ends, indented keys, a second `Size` further down, a lab path in `Name` |
| Sample types and optional keys | 8-bit, float, header, missing voxel size |
| Unreadable `.vgi` text | 11 kinds of faulty text are refused; the message names the file |
| Opening a scan | From the folder, the `.vgi` file and the `.vol` file |
| Missing and mismatching files | No folder, no `.vgi`, two `.vgi` files, no `.vol`, a `.vol` one byte short |
| Region content | Every voxel of a region, for 16-bit in both byte orders (one with a header), 8-bit, and float in both byte orders |
| Region limits | Full-width regions, the last voxel alone, five regions that do not fit |
| Description by hand | Wrong size, wrong header, missing file |
| Statistics | Known values; NaN and infinity counted and left out |
| Tracked test scans | Sum, minimum, maximum and three voxels of each scan against values computed independently in Python |

### 8.5 Results on both platforms

| Check | Development machine | Second machine |
|---|---|---|
| `make test` | 20 test cases, 902 checks, all pass | the same |
| `make test SANITIZE=1` | not available | all pass, no sanitizer report |
| Compiler warnings | none | none |
| `denoiser info` on a tracked test scan | | same figures as on the development machine |
| `denoiser info` on the full scans (2.6 GB) | 8 s each | not run (the full scans are on the development machine only) |

Statistics of the full scans, in counts:

| Scan | Minimum | Maximum | Mean | Standard deviation |
|---|---|---|---|---|
| `Sample1_18p15_5mu` | 0 | 65535 | 33 403 | 5 041 |
| `Sample2_5mu` | 0 | 65535 | 28 235 | 4 214 |

### 8.6 Open points

- **Both full scans reach 0 and 65535.** Some voxels are therefore at the
  limits of the 16-bit range, where the true value may have been cut off in
  the reconstruction. The 64³ test scans do not contain such voxels. How
  many there are and where they lie (inside the rod, or only in the air and
  the holder around it) is counted in step 1.3, because it bears on
  requirement R2 (nothing is clipped).
- **The reader returns floats.** A block of voxels takes four bytes per
  voxel in memory although the file has two. This is what the filter works
  with anyway; step 1.7 decides whether blocks are converted on the fly.
- **Step 1.2 (writer) is next.** It writes `.vol` plus `.vgi` in the input's
  sample type and uses the description of this step.

---

## 9. Step 1.2 — Scan writer

Status: **done, committed.**

The program can now write a volume in the CT lab's format, `.vol` plus
`.vgi`, in the same sample type as the input. A full scan read with the
reader of step 1.1 and written back block by block is identical to the
original, byte for byte.

### 9.1 What was added

| File | Purpose |
|---|---|
| `include/scan_writer.hpp`, `src/scan_writer.cpp` | The scan writer |
| `tests/test_scan_writer.cpp` | 8 test cases for the writer |

The program version is now 1.2.0. There is no new command: the writer is
used by `denoiser run` (step 1.8) and, before that, by the tests and by the
pre-processing of step 1.3.

### 9.2 The writer

All functions are documented in `include/scan_writer.hpp`.

| Function | What it does |
|---|---|
| `createScan(info)` | Writes the `.vgi` file and creates the `.vol` file at its full size, all voxels zero |
| `writeRegion(info, region, values)` | Writes a box of voxels into that file; everything outside the box stays as it is |
| `writeVolume(info, values)` | Both of the above for a volume held in memory |
| `vgiText(info)` | The text of the `.vgi` file |

The description `info` is the same one the reader returns. Writing a result
in the input's format is therefore: copy the input's description, change the
file name, write.

How it behaves:

- **Block by block.** A large result is created once and then filled region
  by region, in any order. This is what the filter needs, since it works on
  blocks and never holds a full scan in memory.
- **Same sample type as the input:** 8-bit or 16-bit unsigned integers or
  32-bit floats, in either byte order.
- **Rounding.** Values arrive as floats. For integer types they are rounded
  to the nearest whole number.
- **Nothing is cut off unnoticed.** A value below 0 or above the largest
  storable number (65535 for 16 bits) is stored as that limit, and NaN as 0.
  Every write returns how many values were below, above or NaN, so the
  caller can report it. With float output all values are stored unchanged.
- **The `.vgi` file** holds the size, the sample type, the voxel file's name
  without any folder, and the voxel size. For 16-bit scans it is, character
  for character, the format of the tracked test scans. No path is written,
  so nothing about the computer that made the file gets into it.
- **Guard against writing into the wrong file.** Before writing a region
  the file's size is checked against the description; a file that does not
  match is refused.
- **Files are written without a header,** as the lab's files are.

### 9.3 Tests

| Test case | Checks |
|---|---|
| `.vgi` text | Exact text for a 16-bit scan; float; no folder in the text; the reader of step 1.1 understands it |
| Creating a scan | Both files exist, all voxels zero, the reader opens it, creating again replaces it |
| Write and read back | 16-bit in both byte orders (bytes on disk checked), 8-bit, float in both byte orders |
| Values that do not fit | Rounding at the halves, values below and above the range, NaN, infinity: stored values and counts, for 16-bit, 8-bit and float |
| A region | The box holds the values, every voxel outside it is untouched |
| Blocks against the whole | A volume written in 12 blocks, last block first, and one written slice by slice are byte-identical to the same volume written at once |
| Refusals | Regions that do not fit, wrong number of values, a file of another size, a missing file, a header, an empty name, a missing folder; the file is left as it was |
| Tracked test scans | Read and written back: `.vol` and `.vgi` identical to the originals, byte for byte |

### 9.4 Results on both platforms

| Check | Development machine | Second machine |
|---|---|---|
| `make test` | 28 test cases, 1172 checks, all pass | the same |
| `make test SANITIZE=1` | not available | all pass, no sanitizer report |
| Compiler warnings | none | none |
| Full scan `Sample2_5mu` (2.6 GB) copied in slabs of 50 slices, last slab first | identical to the original, byte for byte; 18 s for reading and writing | not run (the full scans are on the development machine only) |

The full-scan copy also shows that file positions beyond 2 GB are
handled correctly when writing.

### 9.5 Open points

- **Rounding of exact halves.** A value exactly halfway between two counts
  is rounded away from zero (2.5 becomes 3). The Python scripts of phase 0
  do the same for the values that occur there. It matters only for
  bit-for-bit comparisons, and those compare programs that use this writer.
- **What the caller does with the counts** of limited values is decided in
  step 1.3 (mapping back from the working range) and step 1.8 (run record).
  Proposal: the run record states them, and the program prints a warning
  when the count is not zero.
- **Step 1.3 (pre-processing) is next:** region of interest, mapping to the
  working range and back, NaN handling, the count of voxels at the limits of
  the 16-bit range (section 8.6), and the measurement of brightness drift
  from the rod centre to the rim.

---

## 10. Step 1.3 — Pre-processing and brightness drift

Status: **done, committed.**

This step adds the pieces between reading a scan and filtering it: cutting
a region, mapping counts to the working range and back, and handling NaN
values. It also measures how brightness changes from the centre of the scan
to its rim (requirement R4). The measurement gave three results that matter
for the later phases, stated first.

### 10.1 Main results

1. **Both scans get about 10 % brighter from the centre to the rim.** The
   rise is about 3 000 counts (12 on the 0–255 scale). That is more than a
   quarter of the whole spread between dark and bright voxels, so one fixed
   threshold between glass and epoxy cannot hold across a slice. The drift
   is too slow to disturb the filter (section 10.5).
2. **The present scans contain no air.** Neither a bore hole nor air around
   the rod shows in the profiles. They therefore cannot be used to test the
   bore-hole calibration of phase 4.
3. **The usable part of a scan is a circle, not the full square.** Beyond a
   radius of about 540 voxels the brightness falls steeply; the corners of
   the square lie outside the reconstructed field of view.

The voxels at 0 and 65535 found in step 1.1 turned out to be harmless: each
scan has exactly one of each, next to the rotation axis.

### 10.2 What was added

| File | Purpose |
|---|---|
| `include/preprocess.hpp`, `src/preprocess.cpp` | Intensity mapping, centred cube, NaN replacement, cutting a region |
| `include/radial_profile.hpp`, `src/radial_profile.cpp` | Brightness against distance from the axis |
| `include/scan_reader.hpp` | The statistics now count the voxels at 0 and at the top of the range |
| `src/main.cpp` | Commands `denoiser crop` and `denoiser profile`; `denoiser info` prints the counts at the limits |
| `tests/test_preprocess.cpp` | 10 test cases |
| `run/profile/` | The profiles of the two full scans (CSV) |

The program version is now 1.3.0.

### 10.3 Commands

**Cut a region** (replaces `PickCube.ijm` and the Python crop script for
everyday use):

```
denoiser crop data/RAW/Sample2_5mu --centre-cube 232 --out data/crops/Sample2_5mu_c232
denoiser crop data/RAW/Sample2_5mu --roi 446 446 374 250 250 250 --out data/crops/old_cube
```

| Option | Meaning |
|---|---|
| `--roi X0 Y0 Z0 W H D` | First voxel, counted from 0, and size |
| `--centre-cube N` | Cube of N voxels in the middle of the scan |
| `--out DIR` | Output folder; created if missing |

The result is a scan folder in the lab's format: `DIR/<name>.vol` and
`.vgi`, where `<name>` is the last part of `DIR`, in the source's sample
type and with its voxel size. `DIR/crop_record.txt` states the source and
the first voxel, so that a result computed on the crop can be placed back
into the grid of the full scan (requirement R3):

```
denoiser 1.3.0 crop
source = data/RAW/Sample2_5mu/Sample2_5mu_.vol
source size = 1142 1142 1000
first voxel (x y z, counted from 0) = 455 455 384
size (x y z) = 232 232 232
```

**Brightness profile:**

```
denoiser profile data/RAW/Sample2_5mu --out run/profile/Sample2_5mu_radial.csv
```

| Option | Default | Meaning |
|---|---|---|
| `--centre X Y` | middle of the x-y plane | The axis, in voxels |
| `--ring W` | 8 | Ring width in voxels |
| `--slices Z0 N` | all | Use N slices starting at slice Z0 |
| `--out FILE` | screen | Where the table goes |

The voxels are sorted into rings by their distance from the axis. The table
has one line per ring: inner and outer radius, number of voxels, mean, 10th
percentile, median, 90th percentile, and the number of voxels at the bottom
and at the top of the value range. In a rod the 10th percentile follows the
darker material and the 90th the brighter one, so drift can be told from a
change in the mix of materials. A full scan takes 8 to 20 seconds.

**`denoiser info`** now ends with two more lines:

```
At 0:         1 voxels (7.67e-08 %)
At 65535:     1 voxels (7.67e-08 %)
```

### 10.4 Functions

All are documented in the headers.

| Function | What it does |
|---|---|
| `IntensityMap` with `toWork()`, `toStored()` | Linear mapping between stored values and the working range: `low` becomes 0, `high` becomes 255 |
| `defaultMap(type)` | Full range of the sample type (0–65535 for 16 bits), the scaling of the old workflow |
| `mapToWork()`, `mapToStored()` | The mapping applied to a block of values |
| `centredCube(size, n)` | Region of a cube in the middle of a volume |
| `replaceNonFinite(values, replacement)` | Replaces NaN and infinity, returns how many |
| `cropScan(source, region, path)` | Writes a region as a scan of its own, slab by slab |
| `radialProfile(info, settings)` | The brightness profile |

How the mapping behaves:

- **Linear, and nothing is clipped** (requirement R2). A value outside the
  mapped range lands outside 0–255 and comes back unchanged. Only the writer
  limits values to what the file type can hold, and it counts them (section
  9.2).
- **Same numbers as the old workflow.** With the default mapping the working
  value is count × 255 / 65535, computed in double precision and rounded to
  float once, exactly as the reference scripts of phase 0 do.
- **Loss-free there and back.** Every one of the 65 536 possible counts
  returns to itself after mapping to the working range and back, also with
  a narrower or wider mapped range.
- **The mapping decides what sigma means.** The filter picks its settings
  from sigma on the working scale. With a narrower mapped range the same
  noise is a larger sigma. The default keeps old and new runs comparable.

NaN and infinity occur only in float files. The filter cannot work with
them. The function to replace them is in place; what `denoiser run` does by
default is proposed in section 10.7.

### 10.5 Brightness drift of the two scans

Profiles around the middle of the x-y plane, all 1000 slices, rings of 8
voxels, values in counts. The full tables are in `run/profile/`.

| | `Sample1_18p15_5mu` | `Sample2_5mu` |
|---|---|---|
| Centre (radius below 96 voxels): mean | 33 022 | 27 759 |
| Centre: 10th / 90th percentile | 27 148 / 38 855 | 22 787 / 32 692 |
| Brightest ring: radius | 536–544 voxels (2.7 mm) | 536–544 voxels |
| Brightest ring: mean | 36 329 | 30 672 |
| Brightest ring: 10th / 90th percentile | 30 248 / 42 365 | 25 590 / 35 720 |
| Rise of the mean, centre to brightest ring | 3 307 counts (10.0 %) | 2 913 counts (10.5 %) |
| The same on the 0–255 scale | 12.9 | 11.3 |
| Rise as a share of the 10th–90th percentile spread | 28 % | 29 % |
| Mean at radius 571 (edge of the inscribed circle) | 33 000 | 27 900 |
| Mean in the corners (radius 800) | 26 000 | 21 900 |

Mean brightness against radius, `Sample1_18p15_5mu`:

| Radius (voxels) | 0–100 | 144 | 240 | 336 | 432 | 480 | 536 | 552 | 568 | 600 | 700 | 800 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Mean (counts) | 33 100 | 33 200 | 33 350 | 33 930 | 34 730 | 35 350 | 36 330 | 35 110 | 33 000 | 30 780 | 27 670 | 25 970 |

The drift also depends on the height in the scan. Mean in the ring of radius
480–540 voxels:

| Slices | `Sample1_18p15_5mu` | `Sample2_5mu` |
|---|---|---|
| 0–99 | 34 869 | 29 421 |
| 450–549 | 35 904 | 30 297 |
| 900–999 | 34 827 | 29 441 |

At the centre the three heights agree within 250 counts.

What the numbers say:

- **The drift is an offset, not a change of contrast.** The 10th and the
  90th percentile rise by nearly the same amount as the mean (about 3 100
  and 3 500 counts in the first scan). Dark and bright voxels are lifted
  together.
- **It is nearly flat near the centre and grows towards the rim.** Inside a
  radius of 250 voxels the mean changes by 1.5 % in the first scan and 3 %
  in the second. Most of the rise comes in the outer third.
- **It is stronger at mid-height than at the top and bottom,** by about
  1 000 counts at the rim. A correction that depends on the radius alone
  would leave this part.
- **The filter is not disturbed by it.** The steepest part of the drift is
  about 35 counts per voxel. Over the filter's search radius of 10 voxels
  that is 350 counts, or 1.4 on the 0–255 scale, against a noise sigma of
  about 17. No correction is needed before filtering, and none is applied,
  so the values stay linear (R2).
- **The classification is disturbed by it.** A threshold that separates
  glass from epoxy at the centre is off by more than a quarter of the
  dark-to-bright spread at the rim. Phase 4 (steps 4.1–4.2) has to work with
  levels that follow the position, or correct the drift first. The profile
  command gives the data for either.
- **No air in these scans.** With the lab's scaling, air would lie near
  17 900 counts in the first scan and 15 400 in the second (section 6.2).
  The 10th percentile never comes near these values at any radius inside the
  field of view; it stays at the level of the rod material. There is no bore
  hole on the axis and no air at the rim. The first scan's field of view
  (5.7 mm) lies inside the 18.15 mm rod, which explains the rim.
- **Beyond a radius of about 540 voxels the data are not reliable.** The
  brightness turns and falls by 10 000 counts towards the corners. The
  square is 1142 voxels wide, so the inscribed circle has a radius of 571;
  the last 30 voxels inside it are already affected. Results from this zone
  should not be used.
- **The voxels at 0 and 65535** are one each per scan, both within 16
  voxels of the axis. They look like marks or a reconstruction artefact on
  the rotation axis, not like clipping. No other voxel reaches a limit,
  so the default mapping loses nothing.

### 10.6 Tests and results on both platforms

| Test case | Checks |
|---|---|
| Default mapping | Same numbers as the old workflow; float scans unchanged |
| There and back | All 65 536 counts return to themselves, for three mapped ranges |
| Linear, not clipped | Values outside the mapped range continue on the same line |
| Bad ranges | Refused; the values are left untouched |
| Centred cube | The cube of the old workflow, odd leftover space, cubes that do not fit |
| NaN replacement | NaN and both infinities replaced and counted |
| Cutting a region | Right voxels, description kept, whole scan copied byte for byte, bad region and overwriting the source refused |
| Profile on rings | A volume whose value depends on the radius only: every ring's mean exact, percentiles within one histogram class, voxel counts, part of the slices, another axis, settings out of range |
| Percentiles and limits | Known 10th, 50th and 90th percentile; voxels at the limits counted |
| Statistics at the limits | Counted for integer scans, zero for the tracked scans and for float scans |

| Check | Development machine | Second machine |
|---|---|---|
| `make test` | 38 test cases, 1489 checks, all pass | the same |
| `make test SANITIZE=1` | not available | all pass, no sanitizer report |
| Compiler warnings | none | none |
| Profile of the 232³ crop | | identical output, character for character |
| `denoiser crop --centre-cube 232` of a full scan | identical to the crop made with the Python script in step 0.4, `.vol` and `.vgi` | |
| Profiles of the full scans | 8–20 s each | not run (the full scans are on the development machine only) |

### 10.7 Open points

- **Centre of a cube and the old workflow.** `--centre-cube 250` starts at
  slice 375, the true middle. The old macro started at 374 because ImageJ
  counts slices from 1 (section 2.3). To repeat an old crop exactly, use
  `--roi 446 446 374 250 250 250`.
- **NaN in float input: proposal.** `denoiser run` refuses a float scan
  that contains NaN or infinity and says how many there are, unless a
  replacement value is given with an option. Scans from the lab are 16-bit
  and cannot contain them, so this only concerns other raw files.
- **Mapped range: proposal.** `denoiser run` keeps `--scale 0 65535` as the
  default (section 2.4), for comparability with the old runs and because
  the noise estimate of step 1.4 then gives sigma on the familiar scale.
- **Drift correction is left to phase 4,** as planned in R4. This step
  shows that it is needed for the classification and that it must follow
  both radius and height. Nothing is corrected in the filter.
- **Usable region of a scan.** Results are meaningful inside a radius of
  about 530 voxels only, about 68 % of the square slice. Proposal: `denoiser
  run` gets no mask for this (the filter does no harm outside), but phase 4
  restricts its analysis to the reliable circle, and the report states the
  radius.
- **Consequence for the planned 1 µm scan (section 5.6).** If the new scan
  is also reconstructed as a square with a circular field of view, the
  recommended 2000 × 2000 voxels give a usable circle of about 1 900 voxels
  diameter, or 1.9 mm around the 0.9 mm bore hole. The rise towards the rim
  will be present there too, because that scan also lies inside the rod.
  The bore hole on the axis gives the air level where the drift is flattest,
  which is favourable. It is worth asking the CT lab whether their
  reconstruction offers a correction for scans inside the sample.
- **The test scans and crops lie near the axis** (within 165 voxels), where
  the drift is below 2 %. The baseline of step 0.4 is not affected.
- **Step 1.4 (noise estimate) is next.**

---

## 11. Step 1.4 — Noise estimate

Status: **done, committed.**

The filter needs the noise sigma: it decides the patch size, the search size
and the smoothing strength. This step adds the command `denoiser noise`. It
reproduces the estimate of the earlier script `estimate_noise.py` and checks
that estimate on the phantom and on the full scans. The check changed the
picture, so the results come first.

### 11.1 Main results

1. **The earlier method is reproduced exactly.** The new command gives the
   same numbers as the formulas of `estimate_noise.py`, to all printed
   digits (section 11.6).
2. **On the present scans the earlier method reads about 20 % low.** It
   gives 13.2 and 11.0 on the 0–255 scale. The noise is about 16.4 in the
   first scan and 13.7 in the second.
3. **The reason: the noise of neighbouring voxels is not independent.**
   Directly neighbouring voxels share 45 % of their noise, voxels two apart
   9 %, voxels three apart 1 %. The figures are the same in both scans, so
   this comes from the reconstruction, not from the samples. Every estimator
   that compares direct neighbours therefore sees too little noise.
4. **On the phantom the earlier method reads high.** There the noise is
   independent, and the method takes fibre edges for noise: 14.9 on the fine
   phantom and 19.1 on the coarse one, against a true 14.0. On the coarse
   phantom *without any noise* it still reports 14.5.
5. **Differences along z, four voxels apart, give the right value in both
   cases.** The fibres run along z, so the material hardly changes between
   slices, and at four voxels the noise is independent again. This estimate
   is 14.1 and 14.6 on the phantoms (true 14.0) and is the 16.4 and 13.7
   quoted above for the scans.
6. **The sigma of 17 used on the earlier samples was a good value for the
   first scan** (4 % above its noise) **and high for the second** (24 %
   above).

### 11.2 What was added

| File | Purpose |
|---|---|
| `include/noise_estimate.hpp`, `src/noise_estimate.cpp` | The estimators, the summary over slices, the table by distance |
| `src/main.cpp` | Command `denoiser noise`; the region options are now shared by `crop` and `noise` |
| `tests/test_noise_estimate.cpp` | 9 test cases |

The program version is now 1.4.0.

### 11.3 Command

```
denoiser noise data/RAW/Sample1_18p15_5mu --roi 196 196 0 750 750 1000
```

```
Voxel file:   data/RAW/Sample1_18p15_5mu/Sample1_18p15_5mu_.vol
Region:       first voxel 196 196 0, size 750 x 750 x 1000
Slices:       20, from 0 to 999
Scale:        0 ... 65535 stored -> 0 ... 255

Estimator      median     mean       Q1       Q3   (working scale)
std_dev        17.976   18.045   17.922   18.045
mad            17.953   18.020   17.905   18.036
diff           13.533   13.605   13.499   13.643
resid          12.781   12.852   12.751   12.901
zdiff          12.160   12.223   12.134   12.217
zdiff_robust   12.160   12.217   12.132   12.215

Sigma from differences between voxels a distance apart (working scale)
distance        x        y        z
       1   13.523   13.504   12.144
       2   17.367   17.367   15.629
       3   17.822   17.851   16.268
       4   17.844   17.859   16.384
       5   17.812   17.834   16.410
       6   17.824   17.818   16.427

Sigma, earlier method (diff and resid):   13.157   (3381.302 stored units)
Sigma, z neighbours (zdiff_robust):       12.160   (3125.151 stored units)
Sigma, z differences 4 apart:             16.384   (4210.724 stored units)
```

| Option | Default | Meaning |
|---|---|---|
| `--roi X0 Y0 Z0 W H D` or `--centre-cube N` | whole scan | Region to examine |
| `--slices N` | 20 | Number of slices examined, spread evenly from the first to the last slice of the region |
| `--scale LO HI` | `0 65535` (`0 255` for 8-bit and float scans) | Stored values that map to 0 and 255. Sigma is printed on the 0–255 scale and in stored units |
| `--lags N` | 6 | Largest distance in the second table; 0 leaves the table out |

The example takes 5 seconds; the whole scan with its corners takes 18.
A scan with NaN or infinite values is refused.

### 11.4 The estimators

Each examined slice gives one value per estimator. The first table shows
the median, mean and quartiles of these values over the slices.

| Name | Formula (s = slice, n = next slice) | What it contains besides noise |
|---|---|---|
| `std_dev` | standard deviation of s | All material contrast. An upper limit only |
| `mad` | 1.4826 × MAD(s) | The same |
| `diff` | std of all x and y neighbour differences / √2 | Material edges within the slice |
| `resid` | 1.4826 × MAD(s − mean of the 3 × 3 neighbourhood) | Material edges within the slice. Reads 5.7 % low even on pure independent noise, because the mean contains the voxel itself |
| `zdiff` | std of (n − s) / √2 | Only what changes from slice to slice |
| `zdiff_robust` | 1.4826 × MAD(n − s) / √2 | The same, less sensitive to single outliers |

MAD(v) is the median of |v − median(v)|. The first five are the estimators
of the script. Its recommendation, printed as "earlier method", is the mean
of the medians of `diff` and `resid`. `zdiff_robust` is new.

The second table repeats the robust difference estimate for voxels 1, 2, …
N apart, along each axis. How to read it:

- **All entries equal:** independent noise, no material change over these
  distances. Every entry is sigma.
- **Entries rise over the first few distances and then stay level:** the
  noise of nearby voxels is correlated. The level is sigma. The entry at
  distance d is low by the factor √(1 − correlation at distance d).
- **Entries keep rising:** the material changes over these distances.

The last line of the output, "z differences 4 apart", is the z entry of
this table at distance 4.

### 11.5 Functions

| Function | Purpose |
|---|---|
| `sliceNoise(slice, next, width, height)` | The six estimates of one slice held in memory |
| `summarise(values)` | Median, mean and quartiles; quartiles interpolated as numpy does |
| `sampleSlices(depth, count)` | The slice numbers: i × (depth − 1) / (count − 1), rounded down |
| `estimateNoise(info, region, slices)` | Reads the slices of a scan and returns all estimates and the earlier recommendation |
| `differenceByLag(info, region, slices, max_lag)` | The table by distance |

`sliceNoise` works on plain arrays and reads no files, so it can later be
replaced by a GPU version (phase 5). All results are in stored units; the
command converts them to the working scale. Memory use is two slices.

### 11.6 Check against the earlier script

The script needs numpy, which neither machine has, so it could not be run
itself. Two independent checks stand in for it:

- **Its formulas written again in plain Python** (standard library only)
  and run on the tracked scan `Sample1_18p15_5mu_c64`, in counts:

  | Estimator | Plain Python: median / mean / Q1 / Q3 | `denoiser noise` |
  |---|---|---|
  | `diff` | 3692.052 / 3696.376 / 3581.232 / 3777.587 | identical |
  | `resid` | 3456.064 / 3471.520 / 3349.729 / 3553.442 | identical |
  | `zdiff` | 3721.410 / 3701.614 / 3450.459 / 3913.973 | identical |
  | recommended | 3574.058 | identical |

- **A slice of four voxels computed by hand** is a unit test.

The rough neighbour-difference figures of section 4.6 (12 and 14 for the
two test scans) are the `diff` values found here (12.1 and 14.4).

One difference remains possible: the script picks its slices with floating
point arithmetic, the new code with whole numbers. They can differ by one
slice when i × (depth − 1) / (count − 1) is a whole number. For 20 slices
out of 1000, 250 or 64 it never is, except for the first and last slice.

### 11.7 Check on the phantom

The phantoms of chapter 6 have independent noise of sigma 14.0 on the 0–255
scale.

| Phantom | Earlier method | z neighbours | z, 4 apart |
|---|---|---|---|
| Fine (fibres 20 voxels wide) | 14.90 | 14.05 | 14.12 |
| Coarse (fibres 4 voxels wide) | 19.14 | 14.04 | 14.65 |
| Coarse, noise-free volume | 14.47 | 0.35 | 2.02 |

- **The earlier method takes fibre edges for noise.** The error is 6 % on
  the fine phantom and 37 % on the coarse one, where every other voxel is an
  edge. A noise-free volume is reported as sigma 14.5.
- **The z estimates are right** to 0.3 % at distance 1. At distance 4 they
  are 1 % and 5 % high: the phantom fibres twist around the axis, so the
  material does change a little over four slices. The coarse phantom twists
  five times more per voxel than the fine one.

### 11.8 The noise of the two full scans

Region: the square inside the reliable circle of chapter 10, all 1000
slices (`--roi 196 196 0 750 750 1000`). Values on the 0–255 scale.

| | `Sample1_18p15_5mu` | `Sample2_5mu` |
|---|---|---|
| Spread of a slice (`std_dev`) | 17.98 | 15.04 |
| Earlier method | 13.16 | 11.02 |
| z neighbours | 12.16 | 10.17 |
| **z, 4 apart** | **16.38** | **13.70** |
| In counts | 4 211 | 3 521 |

Estimate from z differences by distance:

| Distance | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| `Sample1_18p15_5mu` | 12.14 | 15.63 | 16.27 | 16.38 | 16.41 | 16.43 |
| `Sample2_5mu` | 10.16 | 13.08 | 13.61 | 13.70 | 13.72 | 13.72 |
| Share of noise in common | 45 % | 9 % | 1 % | – | – | – |

What the numbers say:

- **The noise is correlated over about two voxels.** The estimate rises by
  35 % from distance 1 to distance 4 and is level after that. The shares in
  the last row follow from the ratio to the level and are the same for both
  scans to within one percentage point. The x and y columns show the same
  rise over the same distances, so the correlation is alike in all three
  directions.
- **The level is noise, not material.** Over 40 slices the z estimate rises
  further only slowly, from 13.59 at distance 4 to 13.72 at 10, 13.91 at 20
  and 14.23 at 40 (232³ crop of the second scan). That slow rise is the
  material changing along the fibres. Carried back to distance 4 it amounts
  to less than 1 %.
- **Single voxels carry more noise than signal.** Taking the noise out of
  the slice spread leaves a material contrast of about 7.4 (first scan) and
  6.2 (second scan) as standard deviation, less than half the noise. At 5 µm
  voxels a 20 µm fibre is four voxels wide and mostly edge.
- **The noise is nearly the same everywhere in the reliable circle.**

  | Where | `Sample1_18p15_5mu` | `Sample2_5mu` |
  |---|---|---|
  | Column 200 × 200 on the axis | 16.26 | 13.59 |
  | Column at radius 250 | 16.39 | 13.70 |
  | Column at radius 400 | 16.51 | 13.78 |
  | Slices 0–99 | 17.04 | 14.25 |
  | Slices 450–549 | 16.39 | 13.70 |
  | Slices 900–999 | 16.36 | 13.69 |
  | Region of the earlier 250³ samples | 16.26 | 13.54 |

  It grows by 1.5 % from the axis to radius 400, and the first hundred
  slices are 4 % noisier than the rest. One sigma per scan is enough.
- **The whole scan including its corners reads lower** (15.70 and 13.16),
  because it includes the corners outside the field of view. The estimate
  should be taken on the region that is filtered.

### 11.9 What this means for the filter

- **Sigma decides the patch size in the original program** (section 4.6):
  up to 15 the patch radius is 1, above 15 it is 2. The earlier method would
  have put both scans in the first row (13.2 and 11.0). The noise found here
  puts the first scan in the second row (16.4) and the second scan in the
  first (13.7). The 17 used earlier is in the second row. Step 1.5 separates
  the patch size from sigma, as chapter 7 already proposed.
- **Which number the filter should get.** The filter compares patches that
  lie several voxels apart. The difference between two such patches contains
  the full noise of both, whatever the correlation between direct
  neighbours. The value at the level (16.4 and 13.7) is therefore the right
  sigma for the filter, not the neighbour value.
- **The phantom results of chapter 7 were obtained with independent
  noise.** Real noise that is shared between neighbours forms small blobs
  two to three voxels wide. A patch of radius 1 is no larger than such a
  blob, so the filter can mistake noise for structure more easily than on
  the phantom. How much this costs is not known yet.

### 11.10 Tests and results on both platforms

`make test`: 47 test cases, 1570 checks, all pass on both machines; the
build with address and undefined-behaviour checks on the second machine
reports nothing. The new cases:

| Case | What it checks |
|---|---|
| `sampleSlices` | First and last slice, rounding, fewer slices than asked for |
| `summarise` | Median, mean and quartiles as numpy gives them; NaN left out |
| Four voxels by hand | All six estimators against values computed by hand; single voxel; no next slice |
| Independent noise | All estimators within 2–3 % of the true sigma; `resid` at √(8/9) of it |
| Material equal in both slices | In-slice estimators read high, z estimators stay right |
| `estimateNoise` | Slice numbers, summaries, regions, wrong arguments |
| NaN | Refused |
| Tracked scan | Fixed values for `Sample2_5mu_c64`, the same on every platform |
| Correlated noise | Noise with known correlation along z: the table by distance shows √(1 − correlation) at distances 1 and 2 and the true sigma from 3 on |

The output of `denoiser noise` for the 232³ crop and for a tracked 64³ scan
is the same on both machines, digit for digit.

### 11.11 Open points and decisions

- **Decided in review: `denoiser run` takes "z differences 4 apart" as its sigma**
  when none is given, estimated on the region to be filtered, and writes all
  three values and the method into the run record. `--sigma` overrides it.
  The earlier method stays in the output for comparison with old runs.
- **Limit of the new estimate.** It relies on the material being nearly
  constant over four slices. That holds for rods scanned with the fibres
  along z. For a sample without such a direction the estimate reads high,
  and the table by distance shows it by rising without a level.
- **Limit of the fixed distance.** Four voxels suit these scans. A scan
  reconstructed differently may need another distance; the table shows where
  the level begins. The distance is a constant in `src/main.cpp`.
- **Decided in review: give the phantom correlated noise** (an option of
  `make_phantom.py`, 45 % and 9 % as measured) and repeat the scores of
  chapter 7 with it at the start of step 1.5, before the experiment with
  separate radii per axis. Otherwise the choice of patch size rests on a
  noise model the scans do not follow.
- **The planned 1 µm scan gives a direct check.** The air in the bore hole
  has no material contrast, so the plain standard deviation there is the
  noise. It should agree with the estimate from z differences. Whether the
  noise is correlated over two voxels there as well depends on how the lab
  reconstructs that scan.
- **Sigma differs between scans** (16.4 and 13.7 with the same nominal
  settings), so it has to be estimated for each scan, not carried over.
- **Step 1.5 (parameter choice and radii per axis) is next.** See chapter 12.

---

## 12. Step 1.5 — Filter settings

Status: **done, committed.**

This step makes every choice that the original program has built in a
setting: patch radius and search radius per axis, `h`, how the patch
distance is counted, and the weight function. It then measures on the
phantom which settings classify glass and epoxy best. As decided in the
review of step 1.4, the phantom first got noise that is shared between
neighbouring voxels, as in the real scans.

### 12.1 Main results

1. **Noise shared between neighbours costs the original filter much of its
   benefit.** Its best result on the fine phantom goes from 1.09 % wrong
   voxels to 1.93 %, on the coarse phantom from 6.9 % to 9.0 %.
2. **A patch that is a single column along z is the best patch found.** With
   a column of 17 voxels and a search window that is narrow across and long
   along z, 1.32 % of the voxels are wrong on the fine phantom and 7.0 % on
   the coarse one. Against the original filter at its best that is a third
   fewer on the fine phantom and a fifth fewer on the coarse one.
3. **That filter no longer depends on getting sigma right.** From sigma 12
   to 16 (true value 14) its result moves between 1.26 % and 1.45 %. The
   original filter changes its patch size at sigma 15 and fails above 25.
4. **It visits a third of the positions.** The window of 7 × 7 × 61 has
   2 989 positions against 9 261 of the original 21 × 21 × 21.
5. **The plain mean along z classifies equally well** (1.26–1.31 % and
   7.0 %). The column filter is ahead in the other scores: it leaves a
   smaller error against the noise-free volume and keeps more of the small
   voids.
6. **The IPOL variant helps cube patches a little and column patches not at
   all.** The original weight function stays the default.

### 12.2 What was added

| File | Purpose |
|---|---|
| `include/nlm_bruteforce.hpp`, `src/nlm_bruteforce.cpp` | Settings for the distance (sum or mean over the patch) and the weight function (rational or exponential); `nlmWeight`, `patchVoxels` |
| `tests/reference/bruteforce_main.cpp` | Options `--patch`, `--search`, `--h-factor`, `--normalise`, `--kernel` |
| `tests/reference/run_reference.py` | Passes such options on to the brute-force program |
| `tests/phantom/make_phantom.py` | Option `--correlated-noise` |
| `run/params.py` | The experiments of this chapter |
| `run/params/linux/*.csv` | Their results: 5 files, 177 rows |
| `tests/test_nlm_bruteforce.cpp` | 3 new test cases |

The program version is now 1.5.0. The command `denoiser` itself is
unchanged in this step; the settings reach it with the fast filter (section
12.9).

### 12.3 The settings

| Setting | Original program | Now |
|---|---|---|
| Patch radius | One number for all axes, chosen by sigma from a table | Three numbers: x, y, z |
| Search radius | One number, from the same table | Three numbers |
| `h` | 0.3 to 0.4 × sigma, from the table | Any factor |
| Patch distance | Sum over the patch | Sum, or mean over the patch |
| Weight | h² / (h² + excess) | That, or exp(−excess / h²) |

"Excess" is the patch distance minus what noise alone would give
(2 × sigma² per voxel). Mean distance with the exponential weight is the
variant of the IPOL paper. With the summed distance the same `h` acts more
sharply the larger the patch is; with the mean it does not.

The table of the original program remains available as `originalParams`,
and with it the brute-force filter still reproduces the original program:
on the coarse phantom both give 8.99 % wrong voxels at sigma 16.

### 12.4 The phantom with shared noise

```
python tests/phantom/make_phantom.py --preset fine --correlated-noise
```

makes `build/phantom/phantom_fine_cn`. The independent noise is averaged
with its neighbours along x, y and z with the weights 0.02, 0.245, 1,
0.245, 0.02 and scaled back to the requested sigma.

| Distance in voxels | 1 | 2 | 3 |
|---|---|---|---|
| Share of noise in common, phantom | 44.6 % | 8.9 % | 0.9 % |
| The same, measured on the real scans (section 11.8) | 45 % | 9 % | 1 % |

`denoiser noise` on the coarse phantom made this way shows the pattern of
the real scans: 10.5 from z neighbours, 14.6 from z differences four apart
(true sigma 14.0). Without the option the phantoms are the same files as
before, byte for byte, and both kinds are identical on both machines.

One thing is not known: how much noise diagonal neighbours share in the
real scans. The phantom's value follows from its construction (20 %).

### 12.5 Experiments

All runs are on the second machine with the brute-force filter, true sigma
14, sigma given to the filter 14 and `h` = 0.4 × sigma unless stated. Radii
are written x y z. "Wrong" is the share of misclassified voxels
(`wrong_all` of section 6.3); "voids" is the share of void contrast that is
left. The files in `run/params/linux/` hold all rows and all scores.

**Fine phantom, shared noise** (fibres 20 voxels wide, as in the coming
1 µm scans):

| Filter | Patch | Search | Wrong | PSNR | Voids | Time |
|---|---|---|---|---|---|---|
| None | | | 12.03 % | 25.2 dB | 1.05 | |
| Original table, sigma 14 | 1 1 1 | 10 10 10 | 2.60 % | 33.4 dB | 0.36 | 124 s |
| Original table, sigma 16 (its best) | 2 2 2 | 10 10 10 | 1.93 % | 36.8 dB | 0.44 | 413 s |
| IPOL variant | 2 2 2 | 10 10 10 | 1.79 % | 36.4 dB | 0.77 | 430 s |
| Cube patch, long window | 2 2 2 | 3 3 20 | 1.79 % | 35.6 dB | 0.58 | 90 s |
| Stretched patch | 1 1 4 | 5 5 20 | 1.61 % | 36.6 dB | 0.47 | 192 s |
| Stretched patch | 2 2 4 | 5 5 20 | 1.57 % | 36.4 dB | 0.58 | 394 s |
| Stretched patch | 1 1 8 | 5 5 20 | 1.39 % | 37.7 dB | 0.55 | 353 s |
| Column of 9 | 0 0 4 | 5 5 20 | 1.62 % | 34.4 dB | 0.45 | 67 s |
| Column of 17 | 0 0 8 | 5 5 20 | 1.33 % | 36.3 dB | 0.40 | 120 s |
| **Column of 17** | 0 0 8 | 3 3 30 | **1.32 %** | 36.4 dB | 0.42 | 73 s |
| Column of 17 | 0 0 8 | 2 2 30 | 1.34 % | 36.2 dB | 0.46 | 37 s |
| Column of 17 | 0 0 8 | 1 1 30 | 1.42 % | 35.6 dB | 0.53 | 14 s |
| Column of 25 | 0 0 12 | 3 3 30 | 1.24 % | 37.2 dB | 0.37 | 105 s |
| Column of 33 | 0 0 16 | 3 3 30 | 1.23 % | 37.6 dB | 0.33 | 142 s |
| Mean along z | | 0 0 8 | 1.31 % | 34.1 dB | 0.27 | |
| Mean along z | | 0 0 16 | 1.26 % | 35.8 dB | 0.14 | |
| Median along z | | 0 0 16 | 1.38 % | 35.0 dB | 0.08 | |

**Coarse phantom, shared noise** (fibres 4 voxels wide, as in the present
5 µm scans):

| Filter | Patch | Search | Wrong | PSNR | Voids | Time |
|---|---|---|---|---|---|---|
| None | | | 18.3 % | 25.2 dB | 0.94 | |
| Original table, sigma 14 | 1 1 1 | 10 10 10 | 12.9 % | 29.2 dB | −0.41 | 13 s |
| Original table, sigma 16 (its best) | 2 2 2 | 10 10 10 | 9.0 % | 31.3 dB | −0.13 | 44 s |
| IPOL variant | 2 2 2 | 10 10 10 | 8.6 % | 31.8 dB | 0.20 | 46 s |
| Stretched patch | 1 1 4 | 5 5 20 | 8.6 % | 31.8 dB | −0.31 | 20 s |
| Stretched patch | 1 1 8 | 5 5 20 | 7.8 % | 32.4 dB | −0.03 | 37 s |
| Column of 9 | 0 0 4 | 5 5 20 | 8.0 % | 31.9 dB | 0.06 | 7 s |
| Column of 17 | 0 0 8 | 5 5 20 | 7.0 % | 33.1 dB | 0.02 | 13 s |
| **Column of 17** | 0 0 8 | 3 3 30 | **7.0 %** | 33.0 dB | 0.02 | 8 s |
| Column of 25 | 0 0 12 | 3 3 30 | 7.1 % | 32.9 dB | −0.03 | 11 s |
| Column of 33 | 0 0 16 | 3 3 30 | 7.4 % | 32.6 dB | −0.05 | 15 s |
| Mean along z | | 0 0 8 | 7.0 % | 32.5 dB | −0.06 | |
| Mean along z | | 0 0 16 | 11.5 % | 29.9 dB | −0.28 | |

**Independent against shared noise,** wrong voxels:

| Filter | Fine, independent | Fine, shared | Coarse, independent | Coarse, shared |
|---|---|---|---|---|
| Patch 1 1 1, sigma 14 | 1.47 % | 2.60 % | 8.5 % | 12.9 % |
| Patch 2 2 2, sigma 14 | 1.36 % | 1.85 % | 8.3 % | 9.1 % |
| Patch 2 2 2, sigma 16 | 1.09 % | 1.93 % | 6.9 % | 9.0 % |
| Column of 9, search 5 5 20 | | 1.62 % | 6.0 % | 8.0 % |
| Mean along z, radius 8 | 0.98 % | 1.31 % | 5.4 % | 7.0 % |

**How the column of 17 with search 3 3 30 reacts to sigma,** and for
comparison the original table:

| Sigma given | 12 | 14 | 16 | 18 | 20 | 25 |
|---|---|---|---|---|---|---|
| Column of 17, fine | 1.45 % | 1.32 % | 1.26 % | | | |
| Column of 17, coarse | 7.5 % | 7.0 % | 6.9 % | | | |
| Column of 9, fine | 1.77 % | 1.62 % | 1.56 % | 1.54 % | | |
| Original table, fine | 2.71 % | 2.60 % | 1.93 % | | 2.75 % | 3.77 % |
| Original table, coarse | 12.9 % | 12.9 % | 9.0 % | | 16.0 % | 36.3 % |

**How the column of 9 reacts to `h`** (search 5 5 20): factors 0.4, 0.8,
1.6 and 3.2 give 1.62, 1.59, 1.57 and 1.59 % on the fine phantom and 8.0,
7.9, 8.1 and 9.3 % on the coarse one.

**The IPOL variant with long patches:** patch 0 0 4 gives 1.63 % (fine) and
8.0 % (coarse), the same as the original weight function; patch 1 1 4 gives
1.56 % and 8.4 % against 1.61 % and 8.6 %.

### 12.6 What the numbers say

- **Small cube patches are the wrong tool for this noise.** A patch of
  radius 1 is as large as one blob of shared noise, so blobs look like
  structure and survive. The damage is largest exactly there: 12.9 %
  against 8.5 % on the coarse phantom.
- **Length along z is what counts.** Along z the material is the same over
  many voxels while the noise is fresh after three, so a long column
  averages the noise out of the comparison without mixing materials. Width
  across the fibres adds cost and, on the coarse phantom, harm: 1 1 8 is
  worse than 0 0 8 there, and 2 2 4 worse than 1 1 4.
- **The best length depends on the voxel size.** On the fine phantom the
  result still improves up to a column of 33 voxels. On the coarse phantom
  17 is best and longer columns are worse, because the fibres there move
  sideways faster per voxel. Requirement R8 (defaults reviewed on the first
  1 µm scan) applies to this number in particular.
- **A narrow, long search window is enough.** Three voxels to each side
  across and 30 along z give the same result as 5 and 20, at 60 % of the
  cost. Two voxels across cost another half and lose little.
- **Sigma and `h` become uncritical.** With the column patch the result
  changes by a few tenths of a percentage point over the whole range tried.
  An error of the noise estimate of 10 to 15 % no longer matters.
- **The mean along z remains as good at classifying.** It is the limit of
  this filter family: a window of one column with all weights equal. What
  the weights add shows in the other scores (about 2 dB better PSNR on
  the fine phantom, more void contrast left), and should show on real rods,
  whose fibres are not as regular as the phantom's. The phantom cannot
  decide this.
- **The window along z has the same upper limit as before** (section 7.5):
  mean and median with radius 16 are clearly worse on the coarse phantom.
  The earlier median with radius 16 at 5 µm was past the best window.

### 12.7 Defaults for fibre rods (decided in review)

| Setting | Default | Reason |
|---|---|---|
| Patch radius | 0 0 8 | Best or equal best on both phantoms |
| Search radius | 3 3 30 | Same result as wider windows; a third of the original's positions |
| Sigma | z differences 4 apart (decided, section 11.11) | |
| `h` | 0.4 × sigma | Uncritical; the original's value |
| Distance, weight | Sum, rational (the original's) | The IPOL variant brings no gain with this patch |

- **Decided in review: this becomes the default of `denoiser run`,** in place of the original
  behaviour. Section 1.8 (decision 3) says the default changes only on a
  clear gain and by your decision. The gain on the phantom is a fifth to a third
  fewer wrong voxels than the original at its best sigma, no dependence on that
  sigma, and a third of the positions. The original table stays available
  as an option, and the regression against the original program is
  unaffected: it compares the fast filter with the brute-force filter at
  equal settings.
- **These defaults are for rods scanned with the fibres along z.** For any
  other sample the original table is the safer choice.
- **Whether the mean along z should be offered as a second method** in the
  program is left open. It costs almost nothing to compute. Phase 4 can
  compare both on real scans once a classification exists.

### 12.8 Tests and results on both platforms

`make test`: 50 test cases, 1795 checks, all pass on both machines; the
build with address and undefined-behaviour checks on the second machine
reports nothing. The new cases:

| Case | What it checks |
|---|---|
| `nlmWeight` | The four combinations of distance and weight function against values computed by hand; patch size from per-axis radii |
| Exponential weight by hand | Three voxels, result computed by hand |
| Mean distance | With the rational weight, the mean distance with `h` equals the summed distance with `h` × √(patch size); the exponential weight gives a different result |

The experiments ran on the second machine only (about two hours with the
brute-force filter).

### 12.9 Open points

- **The fast filter does not exist in the new program yet.** The plan lists
  accuracy (step 1.6) and speed (step 1.7) but no step that writes it.
  Proposal: step 1.6 writes the fast filter with all settings of this
  chapter and checks it against the brute-force filter; the accuracy of the
  summed-area arithmetic is settled there. The command-line options follow
  with `denoiser run` in step 1.8 as planned.
- **A column patch needs no summed-area table in x and y.** The patch sum
  runs along z only, which makes the fast filter simpler and its rounding
  error smaller. Step 1.6 can use that.
- **What the phantom does not show.** Its fibres are perfectly straight
  with one common twist, and its shared noise is built from the correlation
  along the axes only. The ranking of column filter and mean along z has to
  be confirmed on real scans.
- **Cost estimate.** The original program needed about 10 hours for a
  present scan (section 7.3). With a third of the positions the same code
  would need about 3 hours, before any of the speed work of step 1.7.

## 13. Step 1.6 — The fast filter and its accuracy

Status: **done, committed.**

The review of step 1.5 extended this step (section 12.9): besides settling
the accuracy of the summed-distance arithmetic, it writes the fast filter
with all settings of chapter 12 and checks it against the brute-force
filter. The fast filter computes the same filter as the brute-force filter,
but finds every patch distance with running sums instead of summing the
patch voxel by voxel.

### 13.1 Main results

1. **In double precision the fast filter gives the brute-force result
   exactly.** On five volumes with three settings each, the largest
   difference is 0. That meets the acceptance rule of phase 1 (section 1.6)
   with no tolerance at all.
2. **In single precision it is off by at most 0.004 on the 0–255 scale**,
   at most one count after rounding to 16 bits. The original program's
   32-bit running sums were off by up to 2.7 (section 6.5). The difference
   is that the running sums here never reach beyond one block plus the
   patch, so they stay small.
3. **Single precision is the default (decided in review).** It is 25–35 %
   faster on the larger volumes and its error is far below the noise.
   Double precision remains an option and is what the checks against the
   brute-force filter use (section 13.5).
4. **The cost no longer grows with the patch.** The original table at
   sigma 17 (patch 5³) takes about as long as at sigma 10 (patch 3³); the
   brute-force filter needed three to four times as long.
5. **It is not yet faster than the original program with all its workers.**
   With the original settings on the 232³ crop it takes 600 s on the second
   machine, against an estimated 360 s for the original program (section
   7.3). With the rod defaults it takes 144 s in double and 106 s in single
   precision. Per voxel and position it is slow (13.6); that is the task of
   step 5.1 (formerly 1.7).

### 13.2 What was added

| File | Purpose |
|---|---|
| `include/nlm_fast.hpp`, `src/nlm_fast.cpp` | The fast filter `nlmFast` with the options block size and precision |
| `include/nlm_bruteforce.hpp`, `src/nlm_bruteforce.cpp` | The check of the arguments is now the public function `checkNlmInput`, shared by both filters |
| `tests/reference/bruteforce_main.cpp` | Options `--fast`, `--single` (default), `--double`, `--block N` |
| `run/fast_check.py` | The check of this chapter: brute force, fast double and fast single on every volume and setting |
| `run/fast/linux/check.csv` | Its results: 45 rows |
| `tests/test_nlm_fast.cpp` | 5 new test cases |

The program version is now 1.6.0. As planned, the command `denoiser` gets
the filter with `denoiser run` in step 1.8; until then it is reached through
the brute-force program with `--fast`.

### 13.3 Commands

```
make bruteforce
build/denoiser_bruteforce <input> <output> <sigma> --fast
build/denoiser_bruteforce <input> <output> <sigma> --fast --double --block 32
python run/fast_check.py
python run/fast_check.py --volumes Sample2_5mu_c64 --settings rods
```

The program takes the same input and output files as in chapter 6
(headerless big-endian floats, size at the end of the file name) and all
options of chapter 12. `run/fast_check.py` writes one row per volume, setting and computation into
`run/fast/<machine>/check.csv` as soon as it is ready, and removes the
filtered volumes afterwards.

### 13.4 How the fast filter works

The patch distance between voxel u and the voxel shifted by d is the sum of
the squared differences (v(u + q) − v(u + q + d))² over the patch offsets q.
For one shift d, the squared differences are the same numbers for all
voxels, only summed over different boxes. So the filter takes one shift at a
time:

1. Squared differences for all voxels of the block plus the patch margin.
2. Their sum over the patch box, one axis after the other: a running sum
   along x, then along y, then along z. Each costs two additions per voxel
   whatever the patch radius. An axis with patch radius 0 is skipped, so
   the column patch of the rod defaults needs the z pass only.
3. Weight of every voxel from its distance, exactly as in `nlmWeight`, and
   the weighted sums.

The volume is cut into cubic blocks (default 64³). Each block is copied
with a margin of patch plus search radius, edges replicated as in the
brute-force filter, and filtered on its own. Blocks are shared out among the
threads. The shifts run in the order of the brute-force filter, and the
accumulators are always in double precision.

Why the error is small: a running sum adds and removes squared
differences, so its rounding error grows with the size of the sums it
carries. Here a running sum covers at most one block edge plus the patch,
not the whole block as in the original program's summed-area table. In
double precision the remaining rounding never changed a result in any of
the 15 cases; in single precision (24 bits) it shows in the last digits.

Unlike the original program, the result does not depend on the number of
threads. The block size can change it at the level of rounding, because
the running sums start anew at each block.

### 13.5 Accuracy

Fast filter against the brute-force filter, all on the second machine.
"Largest" and "RMS" are differences of the float results on the 0–255
scale; "counts" is the largest difference after rounding to 16 bits.

| Volume | Setting | Double: largest | Single: largest | Single: RMS | Single: counts |
|---|---|---|---|---|---|
| `Sample1_18p15_5mu_c64` | table 10 | 0 | 0.0040 | 3.2·10⁻⁵ | 1 |
| | table 17 | 0 | 0.0011 | 1.4·10⁻⁵ | 1 |
| | rods | 0 | 0.0003 | 5.8·10⁻⁶ | 1 |
| `Sample2_5mu_c64` | table 10 | 0 | 0.0010 | 1.6·10⁻⁵ | 1 |
| | table 17 | 0 | 0.00005 | 2.9·10⁻⁶ | 1 |
| | rods | 0 | 0.00006 | 2.7·10⁻⁶ | 1 |
| `Sample2_5mu_c232` | table 10 | 0 | 0.0017 | 9.3·10⁻⁶ | 1 |
| | table 17 | 0 | 0.00008 | 1.8·10⁻⁶ | 1 |
| | rods | 0 | 0.0001 | 2.1·10⁻⁶ | 1 |
| `phantom_coarse_cn` | table 10 | 0 | 0.0029 | 4.2·10⁻⁵ | 1 |
| | table 17 | 0 | 0.0007 | 1.5·10⁻⁵ | 1 |
| | rods | 0 | 0.0002 | 5.4·10⁻⁶ | 1 |
| `phantom_fine_cn` | table 10 | 0 | 0.0035 | 2.8·10⁻⁵ | 1 |
| | table 17 | 0 | 0.0010 | 8.2·10⁻⁶ | 1 |
| | rods | 0 | 0.0003 | 3.2·10⁻⁶ | 1 |

Settings: "table 10" and "table 17" are the original table at sigma 10
(patch 3³, window 21³) and sigma 17 (patch 5³, window 21³); "rods" are the
defaults of section 12.7 at sigma 14 (patch 1 × 1 × 17, window 7 × 7 × 61).

One count is 1/257 of a step on the 0–255 scale. The noise of the present
scans (sigma 14–16 on that scale) is 3 600–4 100 counts, and the filter
moves a voxel by hundreds to thousands of counts. The classification of
phase 4 cannot see a difference of one count.

**Decided in review: single precision is the default.** The reasons:

- Its error is far below the noise, as above.
- The error does not grow with the scan. A running sum spans one block plus
  the patch, so the bound depends on the block size, not on the volume
  size; a 2000 × 2000 × 975 scan has the same bound as the 232³ crop.
- The result is repeatable: same input and settings give the same bits,
  whatever the number of threads.
- It is 25–35 % faster on the larger volumes (section 13.6) and halves the
  buffer memory.
- The GPU version of phase 5 computes in single precision; using it on the
  CPU already proves that arithmetic on real scans.

Double precision stays as an option for one purpose: it reproduces the
brute-force filter to rounding (difference 0 in all 15 cases), so a check
against the reference can demand a difference of 0, and any difference
points to a bug. The tests and `run/fast_check.py` use it for that; single
precision is checked against the same reference with a tolerance of 0.01.

### 13.6 Run time

Second machine, all threads, one run each:

| Volume | Setting | Brute force | Fast double | Fast single |
|---|---|---|---|---|
| 64³ test scan | table 10 | 13 s | 12 s | 12 s |
| | table 17 | 44 s | 15 s | 14 s |
| | rods | 8 s | 4–5 s | 4–5 s |
| `phantom_fine_cn` (160 × 160 × 96) | table 10 | 122 s | 107 s | 69 s |
| | table 17 | 413 s | 114 s | 73 s |
| | rods | 73 s | 27 s | 18 s |
| 232³ crop | table 10 | 625 s | 598 s | 402 s |
| | table 17 | 2 728 s | 623 s | 418 s |
| | rods | 373 s | 144 s | 106 s |

On the development machine (all threads), 232³ crop: rods 132 s in double,
116 s in single, 102 s in double with blocks of 32³; table 17 398 s.

What the numbers say:

- **Small volumes use one thread.** A 64³ volume is a single block, so the
  fast filter runs on one thread there while the brute-force filter uses
  all of them. Per thread it is 17 to 48 times faster than brute force, but
  the wall time hardly shows it.
- **Per voxel and position it is slow.** On the 232³ crop with the original
  settings it spends about 80 ns per voxel and position per thread on the
  second machine (about 40 ns on the development machine). The arithmetic is
  a few operations; the time goes into memory traffic. A block of 64³ with
  its margin needs well over 10 MB of buffers per thread, all of it touched
  for every shift (input, squared differences, the sums along each axis,
  three accumulators in double precision),
  which is far beyond the processor cache. Smaller blocks were already faster
  (102 s against 132 s), and single precision, with half the buffer size,
  is faster by a quarter to a third.
- **Against the original program.** With all its workers the original
  program needs about 360 s for the 232³ crop (29 s per million voxels,
  section 7.3) and 3.9 GB of memory. The fast filter is at 600 s with
  the same settings, so the original's speed is not reached yet. With the
  rod defaults, which visit a third of the positions, it is at 106–144 s.
- **Projection.** With the rod defaults, blocks of 32³ and single
  precision, the reliable region of a present scan (750 × 750 × 1000) would
  take about an hour and a quarter on the development machine; the
  original program needs about 10 hours for a whole scan.
- **Memory.** Peak 300–400 MB on the 232³ crop, of which the volume in and
  out takes about 100 MB. The original program needs 3.9 GB for any volume.

### 13.7 Functions

| Function | Purpose |
|---|---|
| `nlmFast(volume, size, params, options)` | The filter, for all settings of `NlmParams`; `NlmFastOptions` sets block size (default 64) and precision (default single) |
| `checkNlmInput(volume, size, params)` | Rejects a size, radius or setting out of range and a vector whose length does not match the size; used by both filters |

### 13.8 Tests and results on both platforms

`make test`: 55 test cases, 2489 checks, all pass on both machines; the
build with address and undefined-behaviour checks on the second machine
reports nothing. The new cases:

| Case | What it checks |
|---|---|
| Many settings | 13 combinations against brute force, in double (to 10⁻⁴) and single precision (to 0.01), on an 11 × 9 × 13 volume cut into blocks of 4: cube, column, x-only, y-only and one-voxel patches, uneven radii, a patch larger than the block, a window larger than the volume or of one voxel, mean distance, exponential weight and the IPOL variant |
| Tracked test scan | A 24³ part of `Sample2_5mu_c64` at sigma 17 with the original table, against brute force: double precision to 10⁻⁴, the default (single) to 0.01 |
| Block size and threads | In double precision, blocks of 5 and one block agree to 10⁻⁴; the same call twice gives identical bits whatever the thread timing |
| Constant volume and range | A constant volume stays exactly constant; results stay within the input's range |
| Bad arguments | A size that does not match the vector, h = 0, a negative radius and a block size of 0 are rejected |

The check of section 13.5 ran on the second machine (about two hours, most
of it the brute-force filter on the 232³ crop).

### 13.9 Open points

- **Speed is for step 5.1** (formerly step 1.7; deferred in the review of
  this step until decision point D, section 1.6), and this step shows where
  to start: buffers
  that fit the cache (smaller blocks, or several shifts per pass over a
  smaller tile), threads within a block so small volumes use all of them,
  and single precision for the running sums. The goal set by the baseline
  is the original program's 29 s per million voxels with the original
  settings.
- **Speed gap between the precisions.** Single precision is faster now
  mainly because its buffers are half the size and memory traffic is the
  bottleneck. If step 1.7 makes the buffers fit the cache, the gap may
  shrink; the default stays single either way, since it costs nothing in
  accuracy that matters.

## 14. Sample3 — first look at the new scan, and plan changes

Status: **reviewed; the plan changes of section 14.9 are applied to
section 1.6; committed.**

A new scan, `Sample3`, arrived after step 1.6. The project owner noted on
first sight: the voxel size is about 2.5 µm, not 1 µm; the scan is larger
than planned; drilling the bore hole damaged a rim of material around it,
which is to be excluded; the bore hole and the air around the rod are not as
dark as expected, and some voxels inside the epoxy are darker still, so
neither can serve directly as the air reference. This chapter checks these
points with measurements and proposes what changes in the plan.

The measurements used `denoiser info`, `noise` and `profile`, and short
throwaway scripts for slice images and smoothed statistics. Smoothed values
are box means of 3 × 3 × 17 voxels (x, y, z), the mean along z of the column
filter in section 12.7 with a little width added. The scan itself stays
local, as all of `data/`.

### 14.1 Main results

1. **The scan is 2284 × 2284 × 2304 voxels of 2.5 µm, 24 GB**: three times
   the voxel count planned for a 1 µm scan, holding the whole rod cross
   section with air around it. The rod measures 5.05 mm, the bore hole
   0.98 mm, both consistent with the stated voxel size.
2. **Fibres are resolved and run straight along z.** Neighbouring fibre
   centres are about 17–18 voxels (44 µm) apart, so the fibres are about
   14–16 voxels thick, which is about twice the 20 µm assumed so far
   (section 5.1). In sections along z the fibres show no visible sideways
   drift. This scan can already answer decision point D.
3. **The damaged rim is about 45 voxels (110 µm) wide.** Measured from the
   bore-hole axis, the hole edge is at radius 196 voxels and normal rod
   material starts at about 240. In between the material is mixed and has
   no clear fibre pattern.
4. **Air is not a usable fixed reference, confirmed.** In the smoothed data,
   the bore-hole air is 14 250 at its centre and 14 520 at its edge, and
   rises from 14 400 at the bottom of the scan to 14 730 at the top. The air
   outside the rod ranges from 13 400 to 15 300 depending on position and
   slice, with a dark band right next to the rod surface.
5. **Epoxy and glass are a stable reference.** The smoothed histogram of the
   rod has two clear peaks, epoxy at 15 550–15 650 and glass at
   19 150–19 350, the same within 100 counts from slice 250 to slice 2000.
6. **Most of the dark voxels in the epoxy are noise.** The noise is about
   900 counts per voxel, while epoxy lies only about 1 150 above the
   bore-hole air. Of the single voxels in the rod, 2.6 % are darker than the
   bore-hole air; after smoothing, 0.01–0.06 % remain in the middle of the
   scan, in small spots that
   are elongated along z and sit in epoxy-rich pockets. They are bubble
   candidates, or artefacts; this inspection cannot tell which.
7. **The ends of the scan are degraded.** Below slice about 200 and above
   slice about 2050 the glass peak drops, at the very ends the two peaks
   merge, and dark voxels become far more frequent (1–6 % after
   smoothing).

### 14.2 The scan

| Property | Planned (section 5.6) | `Sample3` |
|---|---|---|
| Voxel size | 1 µm | 2.5 µm (`.vgi`) |
| Size | about 2000 × 2000 × 975 | 2284 × 2284 × 2304 |
| Voxels | 3.9 × 10⁹ | 12.0 × 10⁹ |
| `.vol` file | 7.8 GB | 24.0 GB |
| Field of view | region inside the rod | whole rod, with air around it |
| Rod diameter | 5 mm | about 2 020 voxels = 5.05 mm |
| Bore hole diameter | 900 µm | about 392 voxels = 0.98 mm |
| Bore-hole axis | | (1144, 1112), 11 voxels from the rod axis (1152, 1105) |
| Fibre centre spacing | about 25 µm | about 17–18 voxels = 44 µm |
| Fibre diameter | about 20 µm | about 14–16 voxels = 35–40 µm (by eye; the scan holds, section 14.8) |
| Glass share | about 60 % (datasheet: over 60 %) | about 73 % above the midpoint between the peaks (rough, see 14.5) |
| Sample type | 16-bit unsigned | the same, values about 11 000–23 000 |

`denoiser info` reads the scan unchanged (45 s for the 24 GB on the
development machine).

### 14.3 The damaged rim around the bore hole

Mean and median of all voxels in rings around the bore-hole axis, slices
1100–1199, rings 8 voxels wide:

| Radius (voxels) | 0–184 | 192 | 200 | 208 | 216–232 | 240–264 | 272–400 | 600 | 960 |
|---|---|---|---|---|---|---|---|---|---|
| Mean | 14 250–14 520 | 14 770 | 15 820 | 17 010 | 17 180–17 290 | 17 570–17 700 | 17 850–18 040 | 18 240 | 18 980 |
| Median | | 14 680 | 15 690 | 16 860 | 17 080–17 250 | 17 880–18 050 | 18 210–18 400 | 18 580 | 19 390 |

Inside the rim (radius 200–232) the median lies below the mean, the reverse
of normal rod material, where the many glass voxels pull the median up. The
fibre pattern is missing there in the slice images. From radius 240 the
histogram is that of normal rod. Proposed exclusion: radius below 260 voxels
from the bore-hole axis, which keeps a margin of 20 voxels (50 µm) beyond
the visible damage.

### 14.4 Air in and around the rod

Smoothed values, slices across the scan:

| Slice | Bore-hole air (mean ± sd) | Air next to the rod (20–80 voxels out) | Air further out (80–200 out) |
|---|---|---|---|
| 150 | 14 411 ± 211 | 13 913 | 14 723 |
| 400 | 14 411 ± 196 | 14 771 | 15 295 |
| 1152 | 14 370 ± 206 | 14 651 | 15 242 |
| 1600 | 14 538 ± 274 | 14 647 | 15 224 |
| 2000 | 14 734 ± 200 | 14 427 | 14 641 |
| 2100 | 14 730 ± 194 | 13 370 | 14 474 |

Within the bore hole the air brightens by about 270 from the axis to the
edge, and between the bottom and the top of the scan by about 330. The air
outside differs from the bore-hole air by −1 400 to +900, depending on the
distance from the rod and the slice. Both are typical of the reconstruction
rather than of the material: an offset that is not zero, a drift with
radius, and dark and bright bands at strong edges. So the owner's
observation holds: neither region gives a fixed air level.

### 14.5 Epoxy and glass as the reference

Peaks of the smoothed histogram of the rod, outside the rim and away from
the surface:

| Slice | 150 | 250 | 300 | 400 | 700 | 1152 | 1600 | 1900 | 2000 | 2100 | 2240 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Epoxy | 15 550 | 15 650 | 15 650 | 15 650 | 15 550 | 15 550 | 15 550 | 15 650 | 15 650 | 15 550 | — |
| Glass | 18 050 | 19 350 | 19 350 | 19 350 | 19 350 | 19 350 | 19 250 | 19 150 | 19 150 | 18 850 | 17 050 (one peak) |

Across the rod the brightness still rises by about 1 100 counts from the
rim of the bore hole to the outer surface, about half of it in the outer
200 voxels (mean 17 900 at radius 280, 18 410 at 800, 18 980 at 960). This is
the drift of section 10.5 again; within each ring the two peaks are where
a calibration can be read.

The share of rod voxels above the midpoint between the peaks (17 450) is
72.5–73.2 % in slices 400, 1152 and 1900. This is a rough number: the box
smoothing widens glass into epoxy at every fibre edge, and the midpoint
threshold ignores the drift.

### 14.6 Noise and the dark voxels in the epoxy

`denoiser noise` on a block of 400 × 400 × 300 voxels in the rod (first
voxel 1400 900 1000): sigma 898 counts (3.49 on the 0–255 scale) from z
differences 4 apart; neighbours along z share 45 % of their noise, the same
as in the 5 µm scans (section 11.8).

| | Contrast to air | In units of the noise |
|---|---|---|
| Glass | about 4 900 | 5.4 |
| Epoxy | about 1 150 | 1.3 |

A single epoxy voxel falls below the air level by noise alone with a
probability of about 10 %. That explains the 2.6 % of dark single voxels in
the rod. After smoothing over 3 × 3 × 17 voxels, 0.014–0.055 % of the rod
voxels stay below the bore-hole air in slices 300–1600, and 0.2–0.26 % in
slices 1900–2000. The darkest of them form spots of a few voxels across,
elongated along z, in epoxy-rich pockets. Whether these are bubbles or
artefacts (dark streaks between dense regions are a known reconstruction
artefact) is a question for phase 4.

What this means for the bubble search: a bubble is only visible as a group
of voxels. To stand out by 5 times the noise of its mean, a bubble of air
in epoxy must average about 15 independent voxels; with the correlated
noise, about 30–40 voxels, a sphere of about 10 µm. This is an estimate for
planning; step 4.5 measures it on the phantom.

### 14.7 Proposed changes to the plan

| # | Change | Reason | Where |
|---|---|---|---|
| P1 | **Decision point D on `Sample3`**, not on a future 1 µm scan | Fibres are resolved with 14–16 voxels and run straight; the 1 µm scan may not come | Section 1.6 |
| P2 | **Calibration from epoxy and glass**, read from the histogram peaks per slab of slices and per ring around the axis; the bore-hole air only as a check | Air drifts by several hundred counts within the bore hole and differs by up to 1 400 outside; the material peaks are stable | Step 4.3 (new content), decision point D |
| P3 | **Analysis region**: excludes the bore hole and its rim (radius below 260 voxels from the bore-hole axis), the outer surface band of the rod (outer 100 voxels, provisionally), and the scan ends (slices below 250 and above 2000, provisionally). Settable, written to the run record | The rim is damaged material; surface and ends carry reconstruction artefacts | New step 4.2, before classification; used by noise estimate, histograms, classification and bubble search |
| P4 | **Bubble search relative to the local epoxy level**, with a significance test against correlated noise, instead of against the air of the bore hole | Epoxy lies only 1.3 noise units above air, and the air level is not fixed | Step 4.5 (formerly 4.4) |
| P5 | **Phantom with the levels of `Sample3`**: air, epoxy and glass at the measured levels, noise of 900 counts with 45 % shared between z neighbours, fibres 15 voxels thick, optionally a damaged rim and a brightness drift | The phantom must have the contrast of the real scan, especially the low epoxy-to-air contrast | Step 4.6 (validation) |
| P6 | **Volumes are streamed in slabs along z** by the mean along z and by `denoiser run` | 24 GB of 16-bit data are 48 GB as floats, more than the development machine holds | Steps 1.7, 1.8 |
| P7 | **Test crops of `Sample3`**: a 64³ crop of normal rod and one across the rim, tracked in `tests/data/` | Tests and checks on the current data, as for the 5 µm scans | Step 1.7 |
| P8 | **Section 5 updated**: voxel size, scan size, fibre size and the role of the bore hole | The assumptions there no longer hold | Chapter 5, after review |

Phase 4 would then read:

| Step | Content |
|---|---|
| 4.1 | Look at the data: partly done in this chapter, completed with the tools of 4.2–4.3 |
| 4.2 | **Analysis region** (P3) |
| 4.3 | **Calibration** from epoxy and glass per slab and ring (P2) |
| 4.4 | **Classification** into glass, epoxy, air, with either filter method |
| 4.5 | **Bubble search** in the raw data, relative to the local epoxy level (P4) |
| 4.6 | **Validation** on the phantom with the levels of `Sample3` (P5) |
| 4.7 | Phase 4 report |

Run time, for scale: the NLM filter with the rod defaults would need about
28 hours for the whole of `Sample3` on the development machine at the speed
of section 13.6 (about 10 hours within the analysis region). The mean along
z is limited by reading the file, a few minutes. This supports the order
decided after step 1.6: mean along z and `denoiser run` first, speed work
for NLM only if decision point D keeps it.

### 14.8 Questions to the project owner

1. ~~Fibre diameter of this rod.~~ Answered: the material specification
   is wrong for this rod. The voxel size of the `.vgi` file and what the
   scan shows hold: fibres of about 35–40 µm, 14–16 voxels.
2. ~~Are 1 µm scans still planned?~~ Answered: no further scans; the
   analysis uses `Sample3` (section 14.9).
3. ~~Bore hole size.~~ Answered: the hole was not drilled to a precise
   size; the 0.98 mm seen in the scan holds.
4. ~~Reconstruction.~~ Answered: the lab has no information on dark
   streaks or a beam-hardening correction. Artefacts therefore have to be
   told apart from air pockets within this project: by the size limit of
   section 14.10, by checking candidates on slice images, and by comparing
   the rate of candidates in the middle of the scan with that near the
   degraded ends (risk table, section 1.7).

### 14.9 Decisions in review

| # | Decision |
|---|---|
| P1 | No further scans will come. The analysis uses `Sample3` at 2.5 µm; decision point D is taken on it |
| P2 | As proposed: calibration from the epoxy and glass peaks; the bore-hole air only as a check |
| P3 | As proposed: the analysis region excludes bore hole and rim, the surface band and the scan ends |
| P4 | The search is relative to the local epoxy level. Hypothesis: an air pocket worth finding forms a clear local cavity, not a few dark dots at the limit of the resolution. A lower size limit for labelling a region as an air pocket is estimated in section 14.10 |
| P5 | As proposed: the phantom gets the levels and noise of `Sample3` |
| P6 | As proposed: volumes are streamed in slabs. The second machine is to work again (section 14.11) |
| P7 | Only tests that contribute to the end goal, the answer to "are there air bubbles in the epoxy?" |
| P8 | As proposed: chapter 5 notes where `Sample3` differs from the planning figures |

### 14.10 Smallest air pocket: an estimate

An air pocket shows as a region whose mean lies below the local epoxy level.
Two things limit how small it can be and still be labelled as air:

1. **Noise.** The mean of a region must lie clearly below epoxy, which is
   only about 1 150 counts above air. How fast the noise of a mean falls
   with the region size was measured in the bore hole, which holds only air
   (slice 1152, radius below 140 voxels, slow radial trend removed):

   | Cube | Voxels | Noise of the mean | Air contrast in noise units | Independent voxels |
   |---|---|---|---|---|
   | 1 | 1 | 969 | 1.2 | 1 |
   | 3³ | 27 | 353 | 3.3 | 7.5 |
   | 5³ | 125 | 190 | 6.1 | 26 |
   | 7³ | 343 | 130 | 8.9 | 56 |
   | 9³ | 729 | 99 | 11.6 | 95 |
   | 11³ | 1 331 | 81 | 14.1 | 142 |

   Because neighbouring voxels share noise, a region of n voxels counts as
   only about n/5 to n/14 independent ones. The analysis region holds about
   4 × 10⁹ voxels, some 3 × 10⁷ regions of 5³. For less than one false alarm
   in ten scans from noise alone, a region must lie 6 noise units below
   epoxy. For a pocket of full air contrast to be found with 95 %
   certainty, its contrast must be 6 + 1.65 ≈ 7.7 units: between the 5³ and
   7³ cubes, a core of about 200–350 voxels.
2. **Resolution.** Noise shared between neighbours (45 % at distance 1,
   9 % at distance 2) shows a blur of about one voxel to each side. Only
   voxels at least one voxel inside the wall of a pocket reach the full air
   level, so the pocket is two voxels wider than its core.

**Estimate:** a region is labelled as an air pocket if its core of voxels
lies at least 6 noise units below the local epoxy level and holds about
200–350 voxels or more. For a round pocket that means about **9–11 voxels
across, about 25 µm**, about 400–650 voxels in all. A pocket elongated along
the fibres can be narrower: about 5 voxels (12 µm) across and 25 voxels
(60 µm) long. Darker regions below this size are reported as unresolved,
not as air pockets.

At about two thirds of a fibre diameter, such a pocket cannot fit between
fibres; it must push them apart, which matches the hypothesis of a clear
local cavity. Step 4.6 measures the real limit on the phantom with cavities
of known size.

**First application, slice 1152 only.** With cube means of 5³ and a
threshold 6 noise units below the global epoxy level (15 600), 87 spots of
together 666 voxels pass in the analysis region of this one slice; the
largest covers 44 voxels in the slice. With cubes of 7³, 78 spots pass, the
largest covering 53 voxels. The darkest means are 13 740–14 370, at or
below the air level. Noise alone would give essentially none, so these are
real dark structures. Whether they are air pockets or reconstruction
artefacts cannot be told from single slices at full noise; it needs the
local calibration of step 4.3 and the three-dimensional search of step 4.5.

### 14.11 The second machine

The second machine was unreachable because the router had given it a new
network address. Its host keys were checked to be unchanged, and the SSH
alias `gpu` now uses the machine's network name, which follows address
changes. Its clone is at the last pushed commit; the local commit of the
plan revision is not pushed yet.

## 15. Step 1.7 — The mean along z

Status: **done, committed.**

The second filter method of the plan: every voxel becomes the mean of
itself and R neighbours above and below it along z, the fibre direction.
It works on scans larger than the memory.

### 15.1 What was added

| File | Purpose |
|---|---|
| `include/z_mean.hpp`, `src/z_mean.cpp` | `meanAlongZ` (volume in memory) and `meanAlongZScan` (scan file in, scan file out) |
| `src/main.cpp` | Command `denoiser zmean <scan> --radius R --out DIR`, optionally `--roi` or `--centre-cube`; writes `zmean_record.txt` next to the output |
| `tests/test_z_mean.cpp` | 3 test cases |
| `run/figures.py`, `latex/figures/*.png` | Figures for the reports, rendered from the scans (section 15.5) |

The program version is now 1.7.0.

How it works: the sum always runs over the 2R + 1 slices in order from the
lowest to the highest, in double precision, so the in-memory and the file
version give identical numbers. At the first and last slice of the scan the
edge slice is repeated, as in the NLM filters. For a region of a scan, the
neighbours above and below the region are taken from the scan, so the
result equals that of filtering the whole scan and cutting the region out.
`meanAlongZScan` holds 2R + 1 slices of the region in memory (for
`Sample3` and R = 8, 17 slices of 21 MB) and reads every slice once.

### 15.2 Results on `Sample3`

Whole scan, R = 8 (17 slices, 42 µm), on the development machine:

| Quantity | Value |
|---|---|
| Run time | 3 min 43 s for 12.0 × 10⁹ voxels, reading 24 GB and writing 24 GB |
| Check | Slice 1152 of the output equals an independent box mean of 1 × 1 × 17 voxels: 0 voxels differ |

Middle slice (1152), single voxels before and after the filter:

| | Raw | Mean along z, R = 8 |
|---|---|---|
| Noise in the bore hole (sd) | 976 | 384 |
| Histogram of the rod | one broad peak | epoxy peak at 15 650, glass peak at 19 350 |
| Glass minus epoxy, in units of the noise | 3.8 | 9.6 |
| Epoxy minus bore-hole air, in units of the noise | 1.3 | 3.3 |
| Rod voxels darker than the bore-hole air | 2.6 % | 0.35 % |

What the numbers say:

- **Glass and epoxy separate cleanly.** At 9.6 noise units apart, a voxel is
  put on the wrong side of the midpoint by noise alone about once in a
  million. Fibres stand out clearly in the slice images.
- **Air is still not decided voxel by voxel.** Epoxy lies 3.3 noise units
  above air after the filter, so the air-pocket criterion of README section
  3 (a region of 200–350 voxels or more) stays necessary.
- **The noise falls by 2.5, not by √17 = 4.1**, because neighbouring slices
  share noise (45 % at distance 1, docs/log.md section 14.6). A longer
  window gains less than its length suggests.
- **The filter keeps the fibres, which run along z, but dilutes anything
  short along z.** An air pocket shorter than the window (42 µm at R = 8)
  is mixed with epoxy. This is why the search for air pockets
  (step 4.5) works on the raw data and uses the filtered scan only for the
  material labels.
- **Run time is no obstacle.** The whole scan takes under 4 minutes, against
  an estimated 28 hours for NLM (section 14.7).

### 15.3 Tests

`make test`: 58 test cases, 3216 checks, all pass on both machines; the
build with address and undefined-behaviour checks on the second machine
reports nothing. Kept to what the goal needs:

| Case | What it checks |
|---|---|
| Definition | The result equals the mean written out voxel by voxel, for R = 0, 1, 3 and a window longer than the volume, edges included |
| Streaming | The file version gives the same values as the in-memory version, rounded to 16 bits, for a region inside a test scan (neighbours from outside the region) and for the whole test scan |
| Bad arguments | Negative radius, a size that does not match, a region outside the scan |

### 15.4 Open points

- **The radius.** R = 8 is the length that worked best on the phantom,
  whose fibres are close to those of `Sample3` in voxels. It is chosen
  finally at decision point D, from the classification.

### 15.5 Figures for the reports

Added in the review of this step: figures useful for the reports are kept in
`latex/figures/`, rendered by `python run/figures.py` from the local scans.
All use one grey window (stored counts 12 000–22 000 from black to white).

| File | Content |
|---|---|
| `sample3_slice_overview.png` | Slice 1152 of `Sample3`, every 4th voxel: the whole rod, bore hole and surrounding air (section 14.2) |
| `sample3_section_along_axis.png` | Section along z through the bore-hole axis (y = 1142), every 4th voxel: straight fibres, the bore hole, the degraded ends (sections 14.1, 14.5) |
| `sample3_borehole_rim.png` | The bore hole and its damaged rim at full resolution, 600 × 600 voxels of slice 1152 (section 14.3) |
| `sample3_slice_near_end.png` | Slice 100, every 4th voxel: ring artefacts and the bright halo near the end of the scan (section 14.5) |
| `fibres_raw_vs_zmean.png` | 200 × 200 voxels (0.5 mm) of slice 1152, raw (left) and after the mean along z with R = 8 (right), shown twice enlarged (section 15.2) |

## 16. Step 1.8 — `denoiser run` and the run record

Status: **done, committed.**

One command filters a scan, or a region of it, with either method, and
writes a record of every setting next to the output.

### 16.1 What was added

| File | Purpose |
|---|---|
| `src/main.cpp` | Command `denoiser run <scan> --out DIR`, with `--method zmean` (default) or `--method nlm`; writes `run_record.txt` |
| `include/nlm_scan.hpp`, `src/nlm_scan.cpp` | `nlmScan`: Non-Local Means over a scan file of any size, tile by tile |
| `include/nlm_fast.hpp`, `src/nlm_fast.cpp` | `nlmFastRegion`: the fast filter computes only a region of the volume it is given; `nlmFast` is now the special case of the whole volume |
| `tests/test_nlm_scan.cpp` | 2 test cases |

The program version is now 1.8.0.

### 16.2 The command

```
denoiser run <scan> --out DIR [--roi X0 Y0 Z0 W H D | --centre-cube N]
             [--method zmean] [--radius R]
denoiser run <scan> --out DIR [--roi ... | --centre-cube N] --method nlm
             [--sigma S] [--patch PX PY PZ] [--search SX SY SZ] [--h-factor F]
             [--double] [--block N] [--tile X Y Z]
```

| Setting | Default | Note |
|---|---|---|
| `--method` | `zmean` | The mean along z, until decision point D |
| `--radius` | 8 | zmean: 17 slices |
| `--sigma` | estimated | nlm: in stored units; estimated from z differences 4 apart in 20 slices of the region (README section 3) |
| `--patch`, `--search`, `--h-factor` | 0 0 8, 3 3 30, 0.4 | nlm: the rod defaults of log section 12.7 |
| `--double` | off | nlm: single precision is the default (section 13.5) |
| `--block`, `--tile` | 32; 256 256 64 | nlm: computation only, not the result (in double precision exactly) |

Options of the other method are refused, so a record never lists a setting
that had no effect.

NLM now works on the stored values. Sigma and h are then in stored units;
the filter itself does not depend on the scale, so this gives the same
weights as the 0–255 working scale used in steps 1.5–1.6, without mapping
the values back and forth.

How NLM covers a scan larger than the memory: the region is cut into tiles;
each tile is read with a margin of patch + search radius on every side (as
far as the scan reaches) and only the tile itself is filtered. The margin
holds the real neighbours, and at the faces of the scan the filter repeats
the edge voxels as before, so the result is that of filtering the whole
scan at once. Memory for the default tile and rod settings: about 40 MB of
input per tile.

### 16.3 The run record

`DIR/run_record.txt` holds the program version, the full command line, the
source and its size, the region, every setting of the method (for NLM with
sigma and where it came from), the output file and the run time. Example
from `Sample3`:

```
denoiser 1.8.0 run
command = denoiser run data/RAW/Sample3 --method nlm --roi 1400 900 1000 256 256 128 --out data/filtered/run_nlm_roi
source = data/RAW/Sample3/Sample3_.vol
source size = 2284 2284 2304
first voxel (x y z, counted from 0) = 1400 900 1000
size (x y z) = 256 256 128
method = nlm (Non-Local Means, fast version)
sigma = 893.2 stored units (estimated from z differences 4 apart, 20 slices of the region)
h = 357.28 stored units (0.4 * sigma)
patch radius (x y z) = 0 0 8
search radius (x y z) = 3 3 30
distance = summed over the patch; weight = rational
precision = single
block = 32
tile (x y z) = 256 256 64
output = data/filtered/run_nlm_roi/run_nlm_roi.vol
seconds = 59.4
```

### 16.4 Results on `Sample3`

| Run | Voxels | Time (development machine) |
|---|---|---|
| zmean, R = 8, centre cube 512³ | 1.3 × 10⁸ | 7.2 s |
| zmean, R = 8, whole scan (step 1.7) | 1.2 × 10¹⁰ | 3 min 43 s |
| nlm, rod defaults, 256 × 256 × 128 in the rod | 8.4 × 10⁶ | 59.4 s |

The estimated sigma, 893 counts, agrees with the 898 of section 14.6. NLM
takes 7.1 µs per voxel, about 24 hours for the whole scan or about 9 hours
for the analysis region: usable for the comparison at decision point D on
regions, not as the routine method unless D finds it necessary.

### 16.5 Tests

`make test`: 60 test cases, 3223 checks, all pass on both machines; the
build with address and undefined-behaviour checks on the second machine
reports nothing.

| Case | What it checks |
|---|---|
| Region of the fast filter | `nlmFastRegion` equals the same region cut out of `nlmFast` of the whole volume, exactly in double precision, for the whole volume, an inner box and a single corner voxel; a region outside is refused |
| Scan tile by tile | `nlmScan` with tiles smaller than the margin gives exactly the whole-volume result (rounded to 16 bits), for a region touching two faces of the scan and one inside it; a zero tile size is refused |

### 16.6 Open points

- **`denoiser zmean` duplicates `denoiser run --method zmean`.** Decided in
  review: the command `zmean` of step 1.7 is removed; `run` is the one
  filtering command, so every filtered scan has a full record. The
  functions `meanAlongZ` and `meanAlongZScan` stay.

## 17. Step 1.9 — Phase 1 report

Status: **done, committed.**

The report of phases 0 and 1 (decided in review of step 0.4: no separate
phase 0 report), written from chapters 3–16.

### 17.1 What was added

| File | Purpose |
|---|---|
| `latex/phase1.tex` | The report: 14 sections and two appendices, 17 pages |
| `.gitignore` | Report PDFs in `latex/` are not tracked |
| `makefile`, target `report` | Builds a report on the second machine and fetches the PDF (open point of section 3.6) |

```
make report                  latex/phase1.pdf
make report REPORT=phase4    a later report
```

The target sends the working tree's `latex/` folder into `build/latex/` of
the remote clone, so the clone's own files are not touched, runs `latexmk`
there and copies the PDF back. On failure it prints the end of the LaTeX
output.

### 17.2 Content

| Section | Content | From log |
|---|---|---|
| 1–2 | Question, starting point, plan, conventions; the scans | 1, 2, 5, 14 |
| 3 | The filter's definition; the original program not repeatable; its 32-bit running sums; the brute-force reference | 4, 6, 7.4 |
| 4–5 | Phantom and scores; baseline (run time, memory, scores) | 6, 7 |
| 6 | Reader, writer, crop, mapping, brightness drift | 8, 9, 10 |
| 7 | Noise estimate; shared noise; sigma from z differences 4 apart | 11 |
| 8 | Filter settings; rod defaults | 12 |
| 9 | Fast filter: method, accuracy, run time | 13 |
| 10 | `Sample3`: scan, rim, ends, air and material levels, dark voxels, smallest air pocket | 14 |
| 11 | Mean along z on `Sample3` | 15 |
| 12 | `denoiser run`, run record, streaming | 16 |
| 13–14 | Tests; conclusions against the acceptance rule of phase 1; next steps | all |
| A–B | Commands; references | |

Figures: the five slice images of `latex/figures/` and four plots drawn by
LaTeX (pgfplots) from the numbers of the log: the original program's error
against the volume size, the baseline scores against sigma and against the
z radius, and the noise estimate against distance. All numbers in the
report are those of the log; nothing was measured anew.

The report names no machine details beyond "Windows development machine"
and "second Linux machine", and no customer or supplier.

### 17.3 Decisions in review

- **The PDF is built on demand only** (`make report`), not tracked in git.
  It is 1.7 MB, nearly all of it the slice images, and would be a second
  copy of what the source and the figures already hold.

## 18. Step 4.2 — Analysis region

Status: **done, committed.**

The analysis region is the part of `Sample3` in which glass, epoxy and air
are classified and air pockets are searched. It leaves out the bore hole and
its damaged rim, a band under the rod surface and the ends of the scan
(README section 3). This step measured where rod and bore hole lie along the
scan, wrote the region down as a file, added the code that every later step
uses to visit it, and checked it on slice images. Step 4.1 ("look at the
data") is folded into this step and step 4.3 (section 1.8, decision 9).

### 18.1 Main results

1. **Rod and bore hole are tilted against the z axis of the scan.** From
   slice 250 to slice 2000 the centre of the bore hole moves by 35 voxels in
   x and 14 in y (1.2°), that of the rod by 26 and 10 (0.9°). Straight lines
   fit the measured centres to within 2.6 voxels. A region with a fixed
   centre would have been off by up to 40 voxels at the ends.
2. **The bore hole is not on the rod axis:** its axis lies about 45 voxels
   (0.11 mm) from that of the rod, and the two are 0.3° apart.
3. **Sizes:** the bore hole has a radius of 197 voxels (195–198 along the
   scan, 0.98 mm diameter as before); the rod surface a radius of 1038.5
   voxels (1037.5–1039.7), a diameter of 5.19 mm. The earlier 5.05 mm
   (section 14.2) was a rough reading from a slice image.
4. **The region holds 4.47 × 10⁹ voxels** (37 % of the scan), 2.55 million
   per slice, nearly the same in every slice.
5. **The limits hold on the slice images.** The exclusion radius of 260
   voxels lies outside the damaged rim all around, with a margin of about
   20 voxels where the rim is widest; the band of 100 voxels under the
   surface is clear of the dark band and halo outside the rod.

### 18.2 What was added

| File | Purpose |
|---|---|
| `run/outlines.py` | Measures rod and bore-hole outlines slice by slice, fits straight axes, writes the region file |
| `run/region/outlines.csv` | The measured outlines, 17 slices |
| `run/region/sample3_region.txt` | The analysis region of `Sample3` |
| `include/analysis_region.hpp`, `src/analysis_region.cpp` | The region: file format, the test of a voxel, the voxels of a slice as spans along x, the voxel count |
| `src/main.cpp` | Command `denoiser region <scan> --region FILE` |
| `tests/test_analysis_region.cpp` | 3 test cases |
| `run/figures.py`, `latex/figures/region_*.png` | Four figures with the region's border drawn in (section 18.5) |

The program version is now 4.2.0.

### 18.3 Measuring the outlines

`python run/outlines.py` works on the mean along z (`data/filtered/Sample3_zmean_r8`,
less noise than the raw scan). In each of 17 slices (150, every 125th slice
from 250 to 2000, and 2100) it casts 360 rays from a first guess of each
centre:

- **Bore-hole edge:** going outwards, the first radius from which the mean
  of the next 15 voxels lies above 15 500 counts (between the bore-hole air,
  about 14 400, and the rim, 15 800 and above).
- **Rod surface:** going inwards from outside the rod, the first radius from
  which the mean of the next 15 voxels lies above 16 500 (between the air
  outside, at most 15 300, and the rod, 17 500 and above).

Asking for 15 voxels of material keeps noise in the air from being taken
for an edge. Edge points within 40 voxels of the border of the slice are
not used: the rod comes within 28 voxels of the border near the top of the
slices, and the values there are not those of air. A circle is fitted to the
edge points by least squares; points more than three times the median
deviation from it are dropped once and the circle fitted again.

| Slice | Bore centre (x, y) | Bore radius | Rod centre (x, y) | Rod radius | Rod: RMS / largest deviation of the edge points |
|---|---|---|---|---|---|
| 250 | 1124.0, 1107.3 | 196.9 | 1137.6, 1067.7 | 1037.8 | 3.0 / 7.4 |
| 750 | 1134.0, 1113.3 | 197.8 | 1144.5, 1068.2 | 1039.3 | 5.4 / 42.2 |
| 1125 | 1140.4, 1114.7 | 195.5 | 1150.4, 1072.4 | 1038.2 | 3.1 / 8.8 |
| 1500 | 1147.5, 1118.4 | 197.6 | 1156.9, 1071.9 | 1039.4 | 6.9 / 48.5 |
| 2000 | 1161.7, 1121.6 | 197.3 | 1162.3, 1077.8 | 1037.5 | 3.0 / 7.6 |

All 17 rows are in `run/region/outlines.csv`. The bore-hole circles fit
their edge points to 2–4 voxels RMS. The larger deviations of the rod are
edge points found **outside** the true surface, by up to 86 voxels, all in
the upper part of the slice (directions −130° to −30°), where the rod comes
close to the border of the slice and the background is brighter. They are
the points the second fit drops. Points **inside** the circle deviate by at
most 17 voxels, so the surface band of 100 voxels is never thinner than
about 80.

Straight axes fitted to the centres of slices 250–2000:

| Axis | x at slice z | y at slice z | Largest residual (x, y) | Tilt |
|---|---|---|---|---|
| Bore hole | 1119.06 + 0.020035 z | 1106.69 + 0.007838 z | 2.6, 1.3 voxels | 1.23° |
| Rod | 1133.61 + 0.014944 z | 1065.17 + 0.005735 z | 1.2, 1.9 voxels | 0.92° |

The fibres run along the rod, so they too are tilted by about 0.9° against
z: over the 17 slices of the mean along z with R = 8 a fibre moves sideways
by 0.27 voxels, against a diameter of about 15. The tilt does not limit the
mean along z (decision point D).

### 18.4 The region file and the code

`run/region/sample3_region.txt`, written by `run/outlines.py`:

```
slices = 250 2000
bore axis = 1119.06 1106.69 0.020035 0.007838
bore exclusion radius = 260
rod axis = 1133.61 1065.17 0.014944 0.005735
rod radius = 1038.5
surface band = 100
```

An axis is given as its centre in slice 0 and its change per slice. A voxel
(x, y, z) is inside if its slice lies within the limits, its distance from
the rod axis in that slice is at most rod radius − band (938.5 voxels), and
its distance from the bore axis at least the exclusion radius. Every limit
is a line of the file, so a later run that uses other limits records them
by naming its region file.

| Function | Purpose |
|---|---|
| `readAnalysisRegion(path)`, `parseAnalysisRegion(text, name)` | Read the file; every key required once, unknown keys and inconsistent limits refused |
| `analysisRegionText(region)` | The text of the file |
| `inAnalysisRegion(region, x, y, z)` | The test of one voxel |
| `analysisRegionSpans(region, size, z)` | The voxels of a slice inside the region, as runs along x, at most two per row; what later steps iterate over |
| `analysisRegionVoxels(region, size)` | Their number |

`denoiser region data/RAW/Sample3 --region run/region/sample3_region.txt`
(11 s on the development machine):

```
Rod surface to slice border: at least 28.1 voxels (slice 250)
Voxels in the region: 4473256961 (37.2 % of the scan)
  slice 250: 2554677
  slice 1125: 2554670
  slice 2000: 2554647
```

### 18.5 Check on slice images

Rendered by `python run/figures.py` from the raw scan, region border in
amber:

| File | Content |
|---|---|
| `region_slices.png` | Slices 250, 1125 and 2000, every 6th voxel |
| `region_section_along_axis.png` | Section along z at y = 1115, every 4th voxel: the tilted bore hole and the limits along z |
| `region_borehole_rim.png` | 600 × 600 voxels around the bore hole, slice 1125, full resolution |
| `region_surface.png` | 300 × 600 voxels at the right-hand surface of the rod, slice 1125, full resolution |

What they show:

- The exclusion circle encloses the bore hole and the whole damaged rim.
  The rim is widest at the upper right of the hole, where it reaches to
  about 240 voxels from the axis.
- The band under the surface: the surface is sharp, and the dark band and
  bright halo of the air outside stay well beyond the region's border.
- The section shows the bore hole running at a slant through the scan and
  the region following it.
- Inside the region, the slices show dark curved lines several hundred
  voxels long running across the rod. They lie well inside the region and
  are a matter for the calibration (step 4.3) and the search (step 4.5):
  resin-rich seams between fibre bundles or reconstruction streaks.

### 18.6 Tests

`make test`: 63 test cases, 3271 checks, all pass on both machines; the
build with address and undefined-behaviour checks on the second machine
reports nothing.

| Case | What it checks |
|---|---|
| Region file | A file with comments, Windows line ends, indented and capitalised keys; written and read back; repeated, unknown and missing keys, values that are not numbers, too many numbers, a slice that is not whole, first slice after the last, a band wider than the rod, a missing file |
| One voxel | Bore axis moving along x: a voxel at exactly the exclusion radius is inside, one closer is outside, in two slices; exactly at rod radius − band inside, one further outside; slices outside the limits |
| Spans | Tilted axes with fractional centres, a bore hole that splits rows, a rod that leaves the volume: the spans of every slice equal the voxels found by testing every voxel; the count equals their sum; slices outside the region or the volume are empty |

### 18.7 Open points

- **The limits stay as decided** (260, 100, slices 250–2000). The images
  give no reason to change them; step 4.3 shows whether the levels near the
  limits differ from those inside.

## 19. Step 4.3 — Calibration

Status: **done, committed.**

Air pockets are searched relative to the local epoxy level, and the levels
of epoxy and glass drift across the rod and along the scan (chapter 14).
This step measures the levels of epoxy, glass and air and the noise
everywhere in the analysis region, cell by cell, and writes them to a table
that steps 4.4–4.6 read. It also completes the first look at `Sample3` that
was step 4.1 (decision 9): contrast, noise and drift across the scan.

### 19.1 Main results

1. **Epoxy lies only 0.97–1.26 noise units above air**, 1.05 in the middle
   of the rod and 1.23 in the outer ring. Epoxy minus air is 896–1 014
   counts, the raw noise 806–938. Chapter 14 had 1 150 counts and 1.3 units
   from one slice and the bore-hole air.
2. **Glass lies 4.1–4.8 noise units above epoxy** (3 700–3 940 counts).
3. **The levels rise towards the rod surface**, all three by about the same
   amount: epoxy from 15 286 (ring 200–300 around the rod axis) to 15 822
   (outer ring), glass from 19 034 to 19 758, air from 14 322 to 14 819.
   Inside radius 700 the rise is gentle (70–110 counts per 100 voxels);
   in the outer 250 voxels it steepens. The noise falls towards the
   surface, from 900–908 to 818.
4. **Along the scan epoxy is stable to ±40 counts** (slab medians 15 532–
   15 615). **Glass drops by about 180** from the first to the last slab
   (19 305 to 19 122), most of it after slice 1250. The noise is 871–927,
   highest at the bottom of the region.
5. **The contrast ratio is k = (glass − air) / (epoxy − air) = 4.91**,
   measured per slab from the bore-hole air and the cell next to the bore
   hole, the median over slices 250–1499 (4.81–5.15 in those slabs).
6. **The upper bore hole holds something that is not air.** From about
   slice 1550 upward the bore hole is about 400 counts brighter (section
   19.4); k measured there would be 7.6–7.8. Those slabs are left out of k.

### 19.2 What was added

| File | Purpose |
|---|---|
| `include/calibration.hpp`, `src/calibration.cpp` | Histogram peaks of epoxy and glass, robust noise from z differences, the calibration of a scan cell by cell, the table as CSV |
| `src/main.cpp` | Command `denoiser calibrate <filtered> --raw <raw> --region FILE --out CSV [--slabs N] [--ring W] [--ratio-slices Z0 Z1]`; writes the table and `<out>.record.txt` with every setting |
| `tests/test_calibration.cpp` | 3 test cases |
| `run/calibration/sample3_levels.csv`, `.record.txt` | The calibration of `Sample3` |
| `run/figures.py`, `latex/figures/bore_object_*.png` | Two figures of the object in the upper bore hole (section 19.4) |

The program version is now 4.3.0.

### 19.3 Method

- **Cells.** The slices of the region (250–2000) are split into 14 slabs of
  125 slices; each slab into rings of width 100 around the rod axis, from
  the exclusion radius of the bore hole outward. The ring index is the
  distance to the rod axis, which lies 45 voxels from the bore axis; the
  innermost ring therefore starts at 200 and is cut by the bore-hole
  exclusion on one side. 8 rings × 14 slabs = 112 cells, each with 9 to 67
  million voxels.
- **Epoxy and glass** come from the histogram of the mean along z (R = 8,
  the default method of `denoiser run`) in each cell, bins of 10 counts.
  Glass is the highest point of the histogram smoothed over ±50 counts;
  epoxy the highest local maximum 1 500–6 000 counts below it. Each peak is
  then refined by fitting a Gaussian (a parabola through the logarithm of
  the counts) within ±200 counts of it. The epoxy peak was found in every
  cell.
- **Noise** is sigma of the raw scan from differences between voxels 4
  slices apart (as `denoiser noise`), robust: 1.4826 · MAD / √2, on every
  25th slice of a slab, 0.36–3.2 million pairs per cell. Pockets and fibre
  edges hardly move the MAD.
- **Air** cannot be read from a histogram: epoxy holds no air peak. It
  follows from the ratio k = (G − A) / (E − A): A = E − (G − E) / (k − 1).
  k is measured where air is known, in the bore hole (voxels within 140 of
  its axis): per slab, from the bore-hole air peak and the epoxy and glass
  of the innermost ring. The median over the chosen slabs is used for every
  cell. This assumes that the three levels drift together, as an offset and
  a common gain; the outer rings, where all three rise by similar amounts
  (section 19.5), agree with that.
- **Run time** on `Sample3`: 68 s for the 4.47 × 10⁹ voxels of the region,
  reading the filtered scan once and 8 % of the raw slices.

### 19.4 The object in the upper bore hole

The bore-hole air level is 14 274–14 395 from slice 250 to 1499, then
rises to 14 425 in slab 1500–1624 and 14 703–14 709 above slice 1625. The
noise there rises only slightly (820 to 832–852).

The figures show why. Below slice 1550 the bore hole is empty
(`bore_object_slices.png`, left, slice 1300). Above it a faint body of low
density fills the bore hole, separated from the wall by a thin dark gap,
with a few bright specks in it (right, slice 1800). On the section through
the bore axis (`bore_object_section.png`, slices 250–2000 from top to
bottom) its lower end is rounded and tilted. Means of 16 × 16 voxels of the
filtered scan place the end at slice 1560 on the bore axis and at
1570–1670 at 120–170 voxels from it; above the end the level is about 450
counts higher than the air below. It is material, not air: what it is, the
scan cannot say. It lies inside the bore hole and so outside the analysis
region; it matters only for the air level measured there.

A k measured from those slabs (5.5 and 7.6–7.8) is therefore wrong, and
`--ratio-slices 250 1499` restricts k to the slabs below the object.
Against the median over all slabs (4.95) this moves the air level by about
12 counts.

### 19.5 Levels by ring and by slab

Medians over the 14 slabs of each ring:

| Ring | Epoxy | Glass | Air | Noise | G − E | E − A | (E − A) / noise | (G − E) / noise |
|---|---|---|---|---|---|---|---|---|
| 200–300 | 15 286 | 19 034 | 14 322 | 900 | 3 748 | 964 | 1.07 | 4.16 |
| 300–400 | 15 396 | 19 124 | 14 442 | 907 | 3 728 | 954 | 1.05 | 4.11 |
| 400–500 | 15 469 | 19 186 | 14 524 | 908 | 3 718 | 944 | 1.04 | 4.09 |
| 500–600 | 15 527 | 19 237 | 14 586 | 903 | 3 710 | 942 | 1.04 | 4.11 |
| 600–700 | 15 577 | 19 310 | 14 630 | 890 | 3 733 | 946 | 1.06 | 4.20 |
| 700–800 | 15 627 | 19 416 | 14 659 | 869 | 3 789 | 968 | 1.11 | 4.36 |
| 800–900 | 15 728 | 19 586 | 14 746 | 842 | 3 858 | 982 | 1.17 | 4.58 |
| 900–938.5 | 15 822 | 19 758 | 14 819 | 818 | 3 935 | 1 004 | 1.23 | 4.81 |

Medians over the 8 rings of each slab, and the bore-hole air:

| Slices | Epoxy | Glass | Air | Noise | Bore air | Bore noise | k |
|---|---|---|---|---|---|---|---|
| 250–374 | 15 615 | 19 305 | 14 671 | 927 | 14 395 | 849 | 5.15 |
| 375–499 | 15 590 | 19 288 | 14 644 | 901 | 14 378 | 822 | 5.15 |
| 500–624 | 15 566 | 19 285 | 14 614 | 883 | 14 332 | 801 | 4.95 |
| 625–749 | 15 549 | 19 283 | 14 593 | 872 | 14 319 | 786 | 4.81 |
| 750–874 | 15 542 | 19 279 | 14 586 | 871 | 14 319 | 793 | 4.90 |
| 875–999 | 15 542 | 19 277 | 14 586 | 877 | 14 337 | 793 | 4.96 |
| 1000–1124 | 15 556 | 19 271 | 14 604 | 881 | 14 321 | 800 | 4.85 |
| 1125–1249 | 15 550 | 19 276 | 14 596 | 896 | 14 321 | 829 | 4.84 |
| 1250–1374 | 15 552 | 19 254 | 14 604 | 893 | 14 305 | 817 | 4.91 |
| 1375–1499 | 15 554 | 19 238 | 14 611 | 895 | 14 274 | 820 | 4.83 |
| 1500–1624 | 15 544 | 19 204 | 14 607 | 897 | 14 425 | 832 | (5.54) |
| 1625–1749 | 15 558 | 19 174 | 14 633 | 900 | 14 703 | 837 | (7.74) |
| 1750–1874 | 15 532 | 19 139 | 14 609 | 904 | 14 709 | 844 | (7.81) |
| 1875–2000 | 15 552 | 19 122 | 14 639 | 913 | 14 707 | 852 | (7.60) |

The bore-hole air (about 14 320 below slice 1500) equals the air of the
innermost ring (14 322), as it must, since k is measured there; the slab
medians of air are higher because they are taken over all rings. The noise in the bore
hole (786–852) is lower than in the material (871–927): glass fibres and
epoxy add structure that shows in the z differences.

### 19.6 What it means for the search

- The epoxy–air contrast is about 950 counts, not 1 150. In section 14.10 a
  pocket needed a core 7.7 noise units of its mean below epoxy; with 950
  counts that takes a mean noise of about 125 instead of 150: a core of
  about 350–450 voxels instead of 200–350, about **11–12 voxels (28 µm)
  across** for a round pocket. Step 4.6 measures the real limit on the
  phantom.
- Because epoxy rises by 540 counts from the inner to the outer rings,
  more than half the epoxy–air contrast, the search must use the local
  epoxy level of the cell (or one interpolated between cells), not one
  level for the rod. The table gives it.
- The glass drop along z (180 counts) is small against G − E (3 700); one
  glass/epoxy threshold per cell (step 4.4) takes it in.

### 19.7 Tests

`make test`: 66 test cases, 3 331 checks, all pass on both machines; the
build with address and undefined-behaviour checks on the second machine
reports nothing.

| Case | What it checks |
|---|---|
| Material peaks | Two Gaussian peaks found to within a few counts; a weak epoxy peak under the higher flank of glass; a single peak (no epoxy); a shoulder without a maximum (not taken); an empty histogram |
| Noise from differences | Sigma of a known Gaussian from a histogram of its differences; an empty histogram |
| Synthetic calibration | A small volume with rings of known epoxy, glass and air levels (+300 per ring) and known noise, written as scans and calibrated: slabs and rings, levels, noise and air of every cell, the bore-hole air; a brighter bore hole in the upper slab is kept out of k by the ratio slice range, and with all slabs k is the median of both; scans of different sizes, a region beyond the scan and a bad setting are refused |

### 19.8 Open points

- **Inner and outer limits.** The outer ring (900–938.5) differs most; the
  band of 100 voxels stays, since the levels change smoothly up to it.
- **Decisions, approved in review:** k from slices 250–1499 only; cells of 125
  slices × 100 voxels; the search to use the local level of the cell.

## 20. Step 4.4 — Classification

Status: **done, committed.**

Every voxel of the analysis region is labelled air, epoxy or glass from the
filtered scan and the local levels of step 4.3. The labels give the glass
share of the rod and tell the pocket search (step 4.5) where the epoxy is.
The whole region was classified on the mean along z. NLM was run on four
blocks of the scan and classified the same way, as input to decision point
D.

### 20.1 Main results

1. **Glass share 71.4 %** of the analysis region (mean along z; epoxy
   24.4 %, air 4.2 %). It is 67 % in the ring next to the bore hole and
   69.6–72.3 % from radius 300 outward, and the same in every slab (71.2–71.6
   %). The datasheet asks for more than 60 %; the rough estimate of
   section 14.2 was 73 %.
2. **Glass and epoxy separate cleanly.** Their thresholds lie 4.7 noise
   units of the filtered scan from either level; the label border follows
   the fibre edges on the slice images (section 20.5).
3. **The air label of a single voxel is noise.** The mean along z leaves
   360–375 counts of noise in the bore-hole air (0.44 of the raw noise).
   The air/epoxy threshold lies only about 475 counts (1.2 of that noise)
   below epoxy, so about 12 % of pure epoxy is labelled air by noise alone.
   13–17 % of the non-glass voxels are labelled air, as scattered single
   voxels in the epoxy. Per voxel the label cannot tell air from epoxy;
   the pocket search of step 4.5 works on regions, as planned.
4. **NLM and the mean along z agree on 96–97 % of the voxels** in four
   blocks of 256 × 256 × 128 across the rod. Glass shares differ by 0.4–0.5
   percentage points (NLM higher). NLM labels fewer voxels as air (2.2–3.1 %
   against 3.6–4.1 %): it leaves less noise in the epoxy. Nearly all
   disagreements are air/epoxy; 1.3–1.6 % are glass/epoxy at fibre edges.
5. **Run time:** 191 s for the whole region with the label volume (12 GB,
   8-bit, local in `data/labels/`); NLM 54–63 s per block.

### 20.2 What was added

| File | Purpose |
|---|---|
| `include/classification.hpp`, `src/classification.cpp` | Reading the calibration table, the local levels interpolated between cell centres, the label of a value, the classification of a filtered scan or of a box of it, the counts as CSV |
| `src/main.cpp` | Command `denoiser classify <filtered> --levels CSV --region FILE --out CSV [--labels FILE.vol] [--origin X Y Z]`; writes the counts and `<out>.record.txt` |
| `tests/test_classification.cpp` | 2 test cases |
| `run/compare_labels.py` | Compares the labels of an NLM block with the same box of the whole-scan labels |
| `run/classification/sample3_zmean.csv`, `sample3_nlm_b1.csv` … `b4.csv`, with records | Counts per cell for the whole region (mean along z) and for the four NLM blocks |
| `run/figures.py`, `latex/figures/labels_*.png` | Label panels (air red, epoxy dark grey, glass light grey); three figures (section 20.5) |

The program version is now 4.4.0.

### 20.3 Method

- **Thresholds halfway between the levels:** glass at or above
  (epoxy + glass) / 2, air below (air + epoxy) / 2, epoxy in between. The
  phantom scores of phase 1 used the same rule (chapter 6); halfway is
  also where a voxel half filled with fibre falls, so the glass share is
  not biased by the fibre edges.
- **Local levels.** The levels of the 112 cells of step 4.3 are taken at
  the cell centres (slab centre in z, ring centre in radius from the rod
  axis) and interpolated linearly between them in both, held constant
  beyond the outermost centres. Without this, the thresholds would jump by
  up to 100 counts at ring borders near the surface.
- **Counts** per cell of the calibration grid; the label volume, if asked
  for, has the size of the filtered scan: 0 outside the region, 1 air, 2
  epoxy, 3 glass, with a `.vgi` so that it opens in the lab's software.
- **A box of the scan** (an NLM run on a part) is classified with
  `--origin`, the position of its first voxel in the scan, so that region
  and levels are found in the scan's coordinates.

### 20.4 The NLM blocks

NLM with the rod defaults of step 1.8 (patch along z of radius 8, search
3 × 3 × 30, h = 0.4 σ, σ estimated in each block), on four blocks of
256 × 256 × 128 voxels:

| Block | First voxel (x y z) | Radius from rod axis | Note |
|---|---|---|---|
| b1 | 1400 900 1000 | 250–535 | next to the bore hole; a few voxels in its exclusion |
| b2 | 442 940 600 | 444–712 | middle of the rod |
| b3 | 1028 1763 1500 | 690–955 | at the surface band, upper part of the scan |
| b4 | 1520 1450 300 | 540–900 | outer part, lower end of the scan |

| Block | Voxels | Glass NLM / zmean | Epoxy NLM / zmean | Air NLM / zmean | Same label |
|---|---|---|---|---|---|
| b1 | 8.38 M | 68.75 / 68.36 % | 29.02 / 27.55 % | 2.22 / 4.09 % | 95.90 % |
| b2 | 8.39 M | 72.87 / 72.50 % | 24.91 / 23.87 % | 2.21 / 3.63 % | 96.55 % |
| b3 | 8.10 M | 70.85 / 70.46 % | 26.20 / 25.50 % | 2.95 / 4.03 % | 96.79 % |
| b4 | 8.39 M | 73.15 / 72.67 % | 23.75 / 23.35 % | 3.10 / 3.98 % | 96.79 % |

Of the voxels labelled air by NLM, 82–89 % are air in the mean along z
too. NLM labels glass at 0.8–1.0 % of the voxels where the mean along z
says epoxy, and epoxy at 0.4–0.6 % where it says glass: the fibre edges
differ by a fraction of a voxel. For the glass share the two methods are
equivalent; for single-voxel air neither is good enough.

### 20.5 Check on slice images

- `labels_slice.png`: part of slice 1125 (radius 300–700, the bore-hole
  exclusion at the right edge), mean along z and its labels. The glass
  label covers the fibres; fibres that touch merge into one glass area.
- `labels_detail.png`: a detail of 120 × 120 voxels, raw, mean along z and
  labels, enlarged 4 times. The air labels are single voxels and small
  groups inside the larger epoxy pockets, where the filtered values are
  darkest; no pocket-like region shows here.
- `labels_nlm_vs_zmean.png`: block b2, slice 664, mean along z and its
  labels next to NLM and its labels. The glass borders agree; NLM has
  fewer air voxels. One darker epoxy pocket at the left edge holds a group
  of air labels in both: a case for step 4.5.

### 20.6 Tests

`make test`: 68 test cases, 3 393 checks, all pass on both machines; the
build with address and undefined-behaviour checks on the second machine
reports nothing.

| Case | What it checks |
|---|---|
| Local levels | The table is read (Windows line ends, bore-air lines skipped); levels at the cell centres, halfway between four centres, held beyond them; a missing cell, a missing level, a missing column and a value that is not a number are refused; the thresholds lie halfway, values exactly at a threshold included |
| Classification | A tilted region in a small scan whose voxel values cycle through air, epoxy and glass: the counts per cell and the label volume equal those found voxel by voxel, for the whole scan and for a box of it given with its origin; the CSV header and total line |

### 20.7 Open points

- **For decision point D:** for the classification the methods are
  equivalent; NLM costs about 9 hours for the region against 4 minutes.
  What remains for D is the pocket search (step 4.5), which works on the
  raw data, and the fibre drift along z.
- **Glass share 71 % against "over 60 %"** in the datasheet: within the
  specification. Whether the fibres in the scan are slightly enlarged by
  the blur of the reconstruction cannot be told from the scan alone.
- **Decisions, approved in review:** thresholds halfway between local levels
  interpolated between cell centres; the whole region classified with the
  mean along z, NLM only on blocks; the air label of a voxel is not used as
  evidence of air.

## 21. Decision point D — NLM or mean along z

Status: **done, committed.**

Decision point D chooses the filter method for `Sample3`: NLM or the mean
along z (section 1.6, the inputs listed in chapter 1). Step 4.4 compared
the classifications. This step measures the last physical input, how far
the fibres move sideways along z, gathers the other inputs, and proposes
the decision.

### 21.1 Main results

1. **The fibres move by less than half a voxel over the column of the mean
   along z.** Between slices 16 apart (the span of R = 8) the fibre pattern
   moves by 0.44 voxels (median of 160 patches), 0.96 at the 95th
   percentile and 1.34 at most. The fibres are 15 voxels thick.
2. **The drift is local waviness, not a twist or a tilt.** It grows about
   in proportion to the distance along z (0.03 voxels per slice, about
   1.6°; 0.06 or 3.4° at the 95th percentile) in random directions. The
   component around the axis is below 0.15 voxels over 16 slices at every
   radius and changes sign, so the rod is not twisted. The tilt of the rod
   (0.9°) accounts for 0.26 voxels. The drift is the same along the scan
   and slightly larger near the bore hole.
3. **What this does to the mean along z:** a fibre edge is spread over
   about as much as it moves within the column, half a voxel typically and
   one voxel at most, less than the blur of the reconstruction itself
   (about one voxel, section 14.10). This matches step 4.4: the labels of
   NLM and of the mean along z differ at only 1.3–1.6 % of the voxels at
   fibre edges, and the glass shares by 0.4–0.5 points.
4. **Proposal: the mean along z with R = 8 is the filter method;** NLM
   stays in the program as it is, as a check, and the speed and GPU work
   of phase 5 is dropped.

### 21.2 The inputs of decision point D

| Input (chapter 1) | Finding | Points to |
|---|---|---|
| Fibre drift along z | 0.44 voxels median, 1.34 at most over 16 slices, against fibres 15 voxels thick (section 21.3) | Mean along z |
| Noise of `Sample3` | 898 counts, 45 % shared with the z neighbours. The mean along z with R = 8 leaves 0.44 of it (step 4.4); glass and epoxy are then 4.7 noise units from their threshold. A longer column would gain little for glass and epoxy and double the drift blur | R = 8 |
| Classification with both methods | 96–97 % of the voxels get the same label; glass shares within 0.5 points, near the bore hole, in the middle and at the surface band alike (chapter 20) | Equivalent |
| Independent reference for the glass share | The datasheet: over 60 %; the scan gives 71.4 %. No density measurement of the rod is available | Neither; consistent with both |
| Air pockets found with both (step 4.5) | Not yet available. The pocket search works on the raw data (section 3 of the README); the filter enters only through the glass label, where both agree to 0.5 points. Proposed instead: each candidate of step 4.5 is also checked on an NLM run of its neighbourhood (a block of 256 × 256 × 128 takes one minute) | Mean along z, with NLM as a check |
| Cost | Mean along z: 4 minutes for the whole scan. NLM: about 9 hours for the analysis region, 24 for the scan | Mean along z |

### 21.3 Measuring the drift

`run/fibre_drift.py` compares a patch of 40 × 40 voxels of raw slice z
(about 3 × 3 fibres) with slice z + dz, for dz = 4 to 128, at shifts of up
to 6 voxels in x and y. The shift with the highest normalised
cross-correlation is refined by a parabola through its neighbours. 160
patches: radii 400, 550, 700 and 850 from the rod axis, 8 directions,
slices 300, 650, 1000, 1350 and 1700. The patches move with the rod axis.
Run time 22 s; the table is `run/drift/fibre_drift.csv`.

| dz | Median shift | 95 % | Largest | Rod tilt alone | Median correlation |
|---|---|---|---|---|---|
| 4 | 0.13 | 0.29 | 0.43 | 0.06 | 0.73 |
| 8 | 0.23 | 0.47 | 0.70 | 0.13 | 0.72 |
| 16 | 0.44 | 0.96 | 1.34 | 0.26 | 0.70 |
| 32 | 0.91 | 2.00 | 2.27 | 0.51 | 0.65 |
| 64 | 1.90 | 3.99 | 7.14 | 1.02 | 0.55 |
| 128 | 4.07 | 7.04 | 7.74 | 2.05 | 0.36 |

Shifts in voxels. At dz = 128, 29 of the 160 patches reached the search
limit of 6 voxels, and the correlation is low; that row is a lower bound.
Up to dz = 32 no patch reached the limit and the correlation stays high,
so the noise of the raw slices does not disturb the measurement. The
median at dz = 4 (0.13) is about what the drift of 0.03 voxels per slice
gives, so the error of a single measurement is small.

After the rod tilt is taken out, the drift over 16 slices by radius:

| Radius | Around the axis (median) | Outward (median) | Size, median | Size, largest |
|---|---|---|---|---|
| 400 | 0.08 | 0.05 | 0.50 | 1.59 |
| 550 | 0.14 | 0.03 | 0.35 | 1.31 |
| 700 | −0.03 | 0.07 | 0.37 | 0.82 |
| 850 | −0.02 | −0.15 | 0.29 | 0.99 |

Along the scan the median over 16 slices is 0.39–0.49 in every one of the
five slice positions.

The section `fibres_along_z.png` (y = 700, about 370 voxels from the rod
axis, x 950–1149, slices 800–1399; raw and mean along z) shows the same:
the epoxy gaps between fibres run at a slant of a few degrees, by up to
about 40 voxels over 600 slices, and the mean along z keeps them sharp.
Chapter 14 saw no drift by eye; measured, the fibres are straight to
within a few degrees.

### 21.4 Decision (proposed and approved in review)

- **The mean along z with R = 8 is the filter method for `Sample3`.** It
  is the default of `denoiser run` already; the R = 8 "until decision
  point D" in the README becomes final.
- **NLM stays in the program unchanged,** tested as it is, as a second
  method and as a check on the pocket candidates of step 4.5.
- **Phase 5 (speed and GPU versions of NLM) is dropped.** Phase 2
  (refactoring) covers the mean along z, the classification and the pocket
  search; NLM is kept in its present tested form, without further work.
- **The criterion "air pockets found with both" is replaced** by a check of
  every candidate of step 4.5 on NLM, block by block, because the search
  itself works on the raw data.

### 21.5 Tests

No program code changed in this step; `run/fibre_drift.py` and the new
figure use only the Python standard library.

## 22. Step 4.5 — Search for air pockets

Status: **done, committed.**

The pocket search looks for regions of the raw scan that are darker than
the local epoxy level, by the criterion of the README (section 3). A dark
region in the rod can have other causes than air: resin of lower density,
fine porosity below the resolution, or artefacts of the reconstruction.
The larger such a region is, the more likely it is to be air. The results
are therefore given in parallel for a series of volume limits, from every
candidate to those of 64 000 voxels and more, so that the answer can be
read at the limit the reader trusts.

On the way the calibration of step 4.3 had to be refined twice: the levels
now also depend on the angle around the rod axis (8 sectors), and the
epoxy level is taken from the resin pools only. Both changes were forced
by false pockets and are part of this step's review.

### 22.1 Main results

1. **3 969 candidates, none larger than 12 721 voxels (0.20 nl, an
   equivalent sphere of 72 µm).** They hold 456 ppm of the analysis region
   in all, and 29 ppm counting only those of 2 000 voxels and more.

   | Volume limit (voxels) | Equivalent diameter (µm) | Candidates | Near the region border | Voxels | Volume (mm³) | Share of region (ppm) |
   |---|---|---|---|---|---|---|
   | 1 (all) | 3.1 | 3 969 | 161 | 2 038 816 | 0.0319 | 456 |
   | 500 | 24.6 | 1 326 | 47 | 1 181 577 | 0.0185 | 264 |
   | 1 000 | 31.0 | 337 | 16 | 514 224 | 0.0080 | 115 |
   | 2 000 | 39.1 | 45 | 3 | 128 728 | 0.0020 | 29 |
   | 4 000 | 49.2 | 4 | 1 | 25 520 | 0.0004 | 5.7 |
   | 8 000 | 62.0 | 1 | 0 | 12 721 | 0.0002 | 2.8 |
   | 16 000 | 78.2 | 0 | 0 | 0 | 0 | 0 |
   | 32 000 | 98.5 | 0 | 0 | 0 | 0 | 0 |
   | 64 000 | 124.1 | 0 | 0 | 0 | 0 | 0 |

   The table is `run/pockets/sample3_pockets.csv.summary.csv`; the list of
   all candidates with position, extent, volume, mean and significance is
   `run/pockets/sample3_pockets.csv`.
2. **The candidates are the cores of large resin pools,** not sharp-edged
   bubbles. Every one of the largest looked at (sections 22.6–22.7) is the
   middle of a resin pool between fibres, darker than the epoxy around the
   fibres, with a soft edge. The largest runs 159 slices (0.4 mm) along the
   fibres. NLM shows the same in the block that holds a candidate of 2 798
   voxels.
3. **These cores are darker than epoxy, but not as dark as air.** In the
   mean along z the core of the largest candidate lies 170–570 counts below
   the local epoxy level, 20–70 % of the way from epoxy to air, varying
   along z. Across all pools the value is flat from 3 voxels away from the
   nearest fibre outward and drops only in the cores of the largest pools
   (section 22.5). This fits lower-density resin or fine porosity in
   resin-rich regions better than a gas bubble, which would reach the air
   level across its core.
4. **No candidate is a clear air bubble of 50 µm or more.** Four
   candidates exceed 4 000 voxels (49 µm), one exceeds 8 000 (62 µm), none
   16 000 (78 µm). If the reader accepts only regions of 16 000 voxels and
   more as air, the scan has none.
5. **The candidates are spread evenly** along the scan (512–622 per 250
   slices, no excess near the ends) and around the axis (415–584 per 45°
   sector). They become more frequent towards the surface: 34 in ring
   200–300, 1 082 in ring 800–900, which is more than the area grows.
6. **Noise alone gives no candidates.** A seed needs a 7³ mean 6 noise
   units below epoxy; with 4.5 × 10⁹ positions noise alone would give a
   few seeds at most, against 173 981 seed voxels found.
7. **The calibration changed** (section 22.4): epoxy is now 170–290 counts
   lower than in step 4.3, so epoxy minus air shrinks from 900–1 010 to
   790–850 counts, and the ratio k rises from 4.91 to 5.96. The glass share
   of step 4.4 changes accordingly (section 22.8).
8. **Run time:** 164 s for the whole region (raw scan, one pass).

### 22.2 What was added

| File | Purpose |
|---|---|
| `include/pocket_search.hpp`, `src/pocket_search.cpp` | The pocket search: seeds, extent, connected pockets, their measures, the summary at volume limits, both as CSV |
| `src/main.cpp` | Command `denoiser pockets <raw> --levels CSV --region FILE --out CSV [--sigmas S] [--noise-factor F] [--volume-limits V1,V2,...]`; writes the list, `<out>.summary.csv` and `<out>.record.txt`. `denoiser calibrate --sectors N` |
| `include/calibration.hpp`, `src/calibration.cpp` | Cells in sectors around the axis; epoxy from the resin pools; `min_separation` 3 000; new columns `a_inner`, `a_outer`, `epoxy_all`, `pool_voxels` |
| `include/classification.hpp`, `src/classification.cpp` | Levels with noise; interpolation in z, radius and angle (periodic); missing cells filled from the nearest ring of the same slab and sector |
| `tests/test_pocket_search.cpp` | 1 test case: a synthetic volume with three pockets, a spot too small and a region too faint |
| `tests/test_calibration.cpp`, `tests/test_classification.cpp` | Resin pools, sectors, noise, the filling of missing cells |
| `run/pockets/sample3_pockets.csv`, `.summary.csv`, `.record.txt` | The candidates and the summary at volume limits |
| `run/calibration/sample3_levels.csv`, `run/classification/sample3_zmean.csv`, with records | Run again with the new calibration |
| `run/figures.py`, `latex/figures/pocket_*.png` | Three figures (sections 22.6–22.7) |

The program version is now 4.5.0.

### 22.3 Method

- **Seeds.** A voxel is a seed if the mean of the raw values in the 7 × 7 ×
  7 cube around it lies at least 6 noise units below the local epoxy
  level. The noise of such a mean is not the cell noise / √343, because
  neighbouring voxels share noise (45 % along z, chapter 11). It was
  measured in the bore-hole air after removing the slow trend: the cube
  means of edge 1, 3, 5, 7, 9 and 11 have noise 764, 340, 183, 129, 98 and
  82 counts, so for edge 7 it is 0.155 of the noise of one voxel (√343
  would give 0.054). With the cell noise of 820–910 a seed lies 760–850
  counts below epoxy, about at the air level: the core of a seed must be
  nearly all air over 7 voxels (17.5 µm).
- **Extent.** Around each seed, within its 7³ cube, every voxel whose 3³
  mean lies below the midpoint between air and epoxy joins the pocket.
  The seeds themselves always join.
- **Pockets.** Voxels of the extent are joined into 26-connected
  components, slice by slice with union-find, streaming through the scan
  with 8 slices in memory. A pocket must hold at least one seed.
- **Levels.** Epoxy, air and noise come from the calibration table,
  interpolated in z, radius and angle (chapter 19, section 22.4).
- **Per pocket:** volume, centroid, radius from the rod axis, extents,
  number of seeds, mean raw value, local epoxy and air, air_fraction =
  (epoxy − mean) / (epoxy − air), significance (the deepest seed in noise
  units of the 7³ mean) and near_border (a seed within 3√3 voxels of the
  border of the analysis region, so that part of the pocket may lie
  outside).
- **Summary at volume limits** 500, 1 000, 2 000, 4 000, 8 000, 16 000,
  32 000 and 64 000 voxels (and all), each with the diameter of a sphere
  of that volume. The limits are a setting (`--volume-limits`).
- **The mean and air_fraction are biased low.** The extent takes the
  voxels whose neighbourhood happens to be dark, so the mean of the raw
  values over a pocket lies several hundred counts below the true value of
  the region, and air_fraction comes out at 1.1–2.2. They rank candidates
  but are not a measured air content; section 22.6 gives the unbiased
  values for the largest candidate, measured on the mean along z.

### 22.4 Two changes to the calibration

**Sectors around the axis.** The first run, with the levels of step 4.3
(slabs × rings), gave 12 759 candidates, the largest clustered at
225–315° (the top of the slice images, where the rod comes nearest the
edge of the field of view). The levels drift around the axis: in the
outer ring epoxy is 15 430 at 225° and 16 150 at 90°, and glass shifts
with it. `denoiser calibrate --sectors 8` splits every ring into 8
sectors of 45° (881 cells), and the levels are interpolated around the
axis as well (periodically). Sectors without enough voxels or without
levels take those of the nearest ring of the same slab and sector. With
sectors, two cells of the outer ring at 45° showed a false epoxy peak
(17 400–18 300) on the flank of glass; raising the least separation of
the epoxy and glass peaks from 1 500 to 3 000 counts removes them. In
`Sample3` glass lies 3 310–4 080 above epoxy in every cell; the false
peaks lay 1 600–2 540 below glass.

**Epoxy from the resin pools.** With 8 sectors the search gave 14 560
candidates, the largest at 45–90° and radius 800–920; in the images they
were ordinary resin pools. The epoxy level was too high: where fibres are
packed densely nearly every epoxy voxel touches a fibre, and the blur of
the scan lifts it. The epoxy peak of all voxels lay 160–290 counts (by
ring, median) above that of the resin away from fibres. The calibration
now takes epoxy from the *resin pools* only: voxels of the mean along z
whose 5 × 5 neighbourhood in the slice holds no value above the midpoint
between the epoxy and glass peaks of all voxels of the cell
(`pool_radius` 2). 5–9 % of the voxels of a cell are pool voxels; a cell
with fewer than 20 000 has no epoxy level and takes that of the nearest
ring (11 of 881 cells). The epoxy of all voxels stays in the table as
`epoxy_all`. Glass and the ratio k are measured as before; k uses the new
epoxy.

| Ring | Epoxy (pools) | Epoxy (all voxels) | Glass | Air | Epoxy − air | Noise |
|---|---|---|---|---|---|---|
| 200–300 | 15 115 | 15 287 | 19 019 | 14 326 | 787 | 898 |
| 300–400 | 15 197 | 15 396 | 19 123 | 14 411 | 788 | 906 |
| 400–500 | 15 253 | 15 498 | 19 167 | 14 466 | 789 | 908 |
| 500–600 | 15 290 | 15 524 | 19 215 | 14 502 | 791 | 902 |
| 600–700 | 15 319 | 15 600 | 19 294 | 14 526 | 799 | 889 |
| 700–800 | 15 389 | 15 653 | 19 406 | 14 576 | 812 | 868 |
| 800–900 | 15 485 | 15 767 | 19 588 | 14 660 | 831 | 842 |
| 900–938 | 15 593 | 15 862 | 19 795 | 14 737 | 849 | 819 |

Medians over slabs and sectors. Air near the bore hole (14 326) matches
the bore-hole air (14 273–14 425 in slices 250–1 624), as the ratio k
requires. Pool epoxy brought the candidates down from 14 560 to 3 969.

### 22.5 Is the pool epoxy level right?

If the blur of the fibres still lifted the pool voxels, the epoxy level
would be too high and the cores of large pools would only look dark
against it. `dist_profile` (a check, not kept) took 200 × 200 crops of
the mean along z around two candidates and averaged the value by the
distance to the nearest glass voxel:

| Distance to glass (voxels) | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12+ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Slice 1127, r 886 (pool epoxy 15 521) | 15 570 | 15 501 | 15 535 | 15 519 | 15 547 | 15 457 | 15 524 | 15 488 | 15 383 | 15 339 | 15 532 |
| Slice 1290, r 829 (pool epoxy 15 333) | 15 472 | 15 315 | 15 317 | 15 283 | 15 263 | 15 173 | 15 204 | 15 137 | 15 032 | 15 007 | 14 649 |

From 3 voxels out the value equals the pool epoxy level to within the
noise; the blur of the fibres does not reach further. In the second crop
the value falls in the cores of the largest pool, 300–700 counts below
epoxy at 10 voxels and more from glass. So the level is right for the
resin as a whole, and the dark cores are a property of a few large pools.

### 22.6 The largest candidate

12 721 voxels at x 265, y 1090, slices 1047–1205 (centre 1127), radius 886
from the rod axis; 25 × 37 voxels across and 159 slices long. The mean
along z in a 7 × 7 × 20 box at its centre: 14 955 (slices 1060–1079),
15 089, 15 351 and 15 321 (slices 1180–1199), against epoxy 15 521 and
air 14 684: 20–70 % of the way to air.

![The largest candidate, slice 1127](../latex/figures/pocket_largest_slice.png)

*`pocket_largest_slice.png`: slice 1127 around the largest candidate,
160 × 160 voxels, raw and mean along z. It is the dark resin pool in the
middle; a small darker spot lies at its centre.*

![The largest candidate along z](../latex/figures/pocket_largest_section.png)

*`pocket_largest_section.png`: the section y = 1090 through it, slices
1007–1246. The pool runs along the fibres; a thin darker streak crosses
it in its lower half.*

### 22.7 Check on NLM

Of the NLM blocks of step 4.4, b2 holds a candidate of 2 798 voxels
(x 543, y 1113, slice 659), and b1–b4 hold 14 smaller ones of 300–1 200
voxels. On NLM they look the same: resin pools with a darker core and no
sharp edge.

![A candidate on NLM](../latex/figures/pocket_nlm.png)

*`pocket_nlm.png`: slice 659, 100 × 100 voxels around the candidate of
2 798 voxels: raw, mean along z and NLM.*

### 22.8 Effect on steps 4.3 and 4.4

- **Calibration (4.3):** epoxy 170–290 counts lower; k 5.96 (was 4.91);
  epoxy lies 0.87–1.04 raw noise units above air (was 0.97–1.26); glass
  4.3–5.1 above epoxy.
- **Classification (4.4):** glass share 72.6 % of the analysis region
  (was 71.4 %), epoxy 24.7 % (24.4 %), air 2.7 % (4.2 %). The glass
  threshold lies halfway between epoxy and glass and moves down with
  epoxy, so fibre edges gain about one point. By ring 67.8 % next to the
  bore hole and 70.6–73.4 % from radius 300 outward; by slab 72.5–72.9 %.
  The datasheet asks for more than 60 %. Run again with the label volume
  in 283 s; `run/classification/sample3_zmean.csv` now has a row per
  slab, ring and sector. The NLM block tables of step 4.4 were not run
  again; both methods were compared with the same levels, and new levels
  move both alike.

### 22.9 Decisions, approved in review

- **Calibration in 8 sectors around the axis** (`--sectors 8`) and a least
  separation of epoxy and glass of 3 000 counts.
- **Epoxy from the resin pools** (`pool_radius` 2, at least 20 000 pool
  voxels per cell).
- **Seed criterion:** 7³ mean at least 6 noise units below epoxy, the
  noise of the mean 0.155 of the voxel noise.
- **Results at volume limits** 500 to 64 000 voxels (25–124 µm equivalent
  diameter), as in section 22.1, reported side by side; the reader picks
  the limit.
- **For step 4.6:** the validation phantom gets resin pools with darker
  cores as well as cavities of known size, so that the volume at which a
  real bubble can be told from a dark pool is measured, not assumed; and
  the air content of a candidate is measured without the selection bias
  (on the mean along z, or on voxels not used to select it).

### 22.10 Tests

69 test cases, 3 524 checks, pass on both machines, and with the address
and undefined-behaviour checks on the second machine. New: the pocket
search on a synthetic volume (three pockets found with their volume,
seeds and border flag; a spot of 4³ and a region 40 % of the way to air not
found; the summary rows). The calibration test now has resin pools of 6 ×
6 voxels with brighter rims, and checks that epoxy comes from the pools,
that `epoxy_all` lies higher, and that a run without pools falls back to
all voxels.

## 23. Step 4.6 — Validation and the bubble test

Status: **done, committed.**

Step 4.5 found dark regions in the rod and gave them side by side at
volume limits. This step asks two questions of them that a reader can
check on a picture: **is the region round, like a bubble, or star-shaped,
like a gap between fibres?** And **is it as dark as air?** To show what a
real bubble looks like to the search and to both measures, artificial
bubbles cut out of the bore-hole air were pasted into a copy of the scan
and searched in the same way. On the way the air level of step 4.3 turned
out to be wrong near the surface and was replaced by air measured in the
scan.

### 23.1 Main results

1. **Two candidates look like thin voids along the fibres:** ids 11 and 26
   of `run/pockets/sample3_pockets.csv` (2 383 and 1 759 voxels). In each,
   the darkest spot sits in the same place, to within one or two voxels,
   over about 60 slices (0.15 mm), and reads at or below the air level
   there; checked 20 slices away it is still as dark (98 % and 102 % of the
   way from epoxy to air). Their roundness (0.81, 0.85) lies at the low end
   of the pasted bubbles. The void itself is narrow, a few voxels (about 10
   µm) across, inside a resin channel; the candidate around it also holds
   dark resin. Both lie well inside the rod (radius 611 and 529, slices
   1 838 and 449).
2. **Three more pass the darkness check but lie at the border of the
   analysis region** (ids 2, 424 and 35: the damaged rim of the bore hole
   and the surface band). They stay unresolved: the scan is disturbed
   there.
3. **The other candidates are darker resin, not air.** Of the 41
   candidates long enough for a reliable check (500 voxels or more, 20
   checks or more), the median reads 18 % of the way from epoxy to air, and
   none of the other large ones exceeds 36 %. Their roundness is 0.53–0.81
   (2 000 voxels or more, median 0.73) against 0.77–0.95 for the pasted
   bubbles (median 0.90).
4. **What the search finds** (pasted into the real scan, real noise and
   fibres): balls 25 µm (10 voxels) across and larger nearly always (7 or 8
   of 8), 20 µm and smaller never; ellipsoids 20 µm wide and three times as
   long 7 of 8; straight tubes along z 20 µm wide 6 of 8, 30 µm 8 of 8,
   15 µm 1 of 8, 10 µm none. The volume it reports is 47–84 % of the true
   volume (the blurred edge is lost; most for thin shapes).
5. **The air level of step 4.3 was too high near the surface.** It came
   from the bore-hole air through the ratio k, which assumes that air
   brightens towards the surface as epoxy and glass do. Air outside the rod
   reads 13 610–13 860, below the bore-hole air (14 320), not above it. The
   air level is now the bore-hole air on the inside and the air around the
   rod on the outside, linear in radius in between: 14 240 in the ring next
   to the bore hole down to 13 880 in the outer ring. Epoxy now lies 870
   (inner ring) to 1 700 counts (outer ring) above air, 0.97–2.07 noise
   units; step 4.3 had 790–850.
6. **Results at the volume limits, with the measured air level:**

   | Volume limit (voxels) | Equivalent diameter (µm) | Candidates | Share of region (ppm) |
   |---|---|---|---|
   | all | — | 3 977 | 337 |
   | 500 | 25 | 733 | 139 |
   | 1 000 | 31 | 153 | 51 |
   | 2 000 | 39 | 18 | 11.9 |
   | 4 000 | 49 | 2 | 2.9 |
   | 8 000 | 62 | 1 | 2.0 |
   | 16 000 | 78 | 0 | 0 |

   The seeds are unchanged (they depend on epoxy and noise only); the lower
   air level makes the extent of each candidate smaller, so fewer pass each
   limit than in step 4.5 (45 at 2 000 voxels, 4 at 4 000).
7. **Classification (step 4.4) with the measured air:** glass 72.6 %
   (unchanged), epoxy 26.2 %, air 1.3 % (was 2.7 %).

### 23.2 What was added

| File | Purpose |
|---|---|
| `include/calibration.hpp`, `src/calibration.cpp` | Air level from the measured air (default): bore-hole air inside, air around the rod outside (a band 30–100 voxels beyond the surface, leaving out the outer 40 voxels of the field of view), linear in radius. `--air ratio` keeps the step 4.3 method. New table lines `outside_air` |
| `include/pocket_search.hpp`, `src/pocket_search.cpp` | The voxels of the pockets can be kept (`keep_voxels_min`) and written as CSV (`pocketVoxelsCsv`) |
| `src/main.cpp` | `denoiser calibrate --air measured\|ratio`; `denoiser pockets --voxels FILE [--voxels-min N]` |
| `run/paste_bubbles.py` | Pastes 136 artificial bubbles cut out of the bore-hole air into a copy of the raw scan (local, `data/pasted/`); writes `run/bubbles/pasted_bubbles.csv` |
| `run/bubble_test.py` | Roundness and darkness (20-slice check) of the candidates of 500 voxels or more and of the pasted bubbles found; `run/bubbles/bubble_test.csv`, `detection.csv` |
| `run/bubble_figures.py` | The two charts as SVG (section 23.5) |
| `run/figures.py` | Figures of the two void candidates and of a pasted tube |
| `tests/test_calibration.cpp`, `tests/test_pocket_search.cpp` | Measured air; kept voxels |
| `run/calibration/`, `run/classification/`, `run/pockets/` | Run again with the measured air |

The program version is now 4.6.0. The voxel lists (`data/pockets/`) and
the pasted copy with its mean along z (`data/pasted/`, 2 × 24 GB) stay
local.

### 23.3 The air level

The derived air of step 4.3 put air in the outer ring at 14 740, 500–900
counts above any air the scan shows. Measured in the mean along z:

| Where | Air |
|---|---|
| Bore hole (within 140 voxels of its axis), slices 250–1 499 | 14 270–14 400 (median 14 321) |
| Around the rod, 30–100 voxels beyond its surface, inside the field of view | 13 610 (slices 250–374), 13 760–13 860 (all others) |
| Derived from k (step 4.3), outer ring | 14 740 |

Just outside the rod the air reads a little lower still (an undershoot at
the edge), and near the edge of the field of view higher, by up to 2 000
where the rod comes within 28 voxels of the slice border; the band and the
margin keep both out. The brightening of epoxy and glass towards the
surface (by about 480 and 780) is an effect of the materials in the beam;
air does not take part in it. With no air inside the rod to measure, the
level in between is taken as linear in radius between the two measured
airs. In the outer ring this puts air about 850 counts lower than before.

| Ring | Air (measured) | Epoxy − air | In noise units |
|---|---|---|---|
| 200–300 | 14 240 | 871 | 0.97 |
| 300–400 | 14 187 | 1 009 | 1.11 |
| 400–500 | 14 133 | 1 125 | 1.25 |
| 500–600 | 14 080 | 1 214 | 1.35 |
| 600–700 | 14 026 | 1 303 | 1.47 |
| 700–800 | 13 973 | 1 412 | 1.62 |
| 800–900 | 13 919 | 1 565 | 1.86 |
| 900–938 | 13 882 | 1 704 | 2.07 |

What it changes: the extent of a candidate (voxels below the midpoint of
air and epoxy) and the air label of the classification lie further below
epoxy in the outer rod, and the darkness scale of section 23.4 reaches
further. The seed criterion (6 noise units below epoxy) does not use the
air level; in the outer ring a seed now lies only about halfway to air,
which is why candidates remain more frequent towards the surface (1 082 in
ring 800–900 against 34 in ring 200–300).

### 23.4 The two measures

**Roundness.** In every slice of a candidate: its area, holes filled,
divided by the area of a rubber band stretched around it (its convex
outline). A disc gives about 1, a star-shaped gap between fibres much less.
The candidate's roundness is the area-weighted mean over its slices of 20
voxels or more. The outline is that of the voxels the search kept, so it is
ragged by noise; a pasted ball reaches about 0.90, not 1.

**Darkness, by the 20-slice check.** 0 % at the local epoxy level, 100 % at
the local air level. A first attempt measured the darkness of the
candidate's own voxels and gave 100–270 % for nearly every candidate,
darker than air: the search keeps exactly the voxels where the noise
happens to be dark (the noise of one voxel is about one epoxy–air step), so
any measure on those voxels reads as air, whatever the region is. Measuring
inside the rubber band or over the candidate's footprint did not help
enough. The check avoids the bias: in each slice of the candidate find the
darkest spot (3 × 3 voxels of the mean along z) within it, then read the
same spot 20 slices up and 20 slices down, where the mean along z (17
slices) holds none of the same voxels and the noise is new. A real cavity
running along z is still there; a dip of the noise is not. Only checks that
still fall within the candidate count, so a candidate must be at least 21
slices long; darkness is the mean over all its checks.

The check reads 79–110 % (median 93 %) for pasted straight tubes along z,
so a real long void reads close to 100 %. Pasted ellipsoids read less
(median 50 %), because they taper towards their ends and the spot 20 slices
away lies near or beyond the end. Compact candidates (shorter than 21
slices) are judged by roundness alone.

### 23.5 Candidates against pasted bubbles

![Roundness](../latex/figures/bubble_roundness.svg)

*`bubble_roundness.svg`: roundness of the 18 candidates of 2 000 voxels or
more and of the 85 pasted bubbles found.*

![Darkness against roundness](../latex/figures/bubble_scatter.svg)

*`bubble_scatter.svg`: darkness (20-slice check) against roundness for the
candidates of 500 voxels or more that are long enough for the check (127)
and the pasted bubbles (squares). The shaded corner starts at the lowest 5
% of the pasted tubes. Candidates darker than 75 % with 20 checks or more
carry their id.*

The candidates of 2 000 voxels or more, and candidate 26:

| Id | Voxels | Size x × y × z | Radius | Slice | Roundness | Darkness (checks) | Verdict |
|---|---|---|---|---|---|---|---|
| 1 | 8 768 | 25 × 36 × 159 | 886 | 1 126 | 0.74 | 36 % (278) | Dark resin pool, star-shaped |
| 2 | 4 175 | 21 × 19 × 66 | 235 | 1 273 | 0.71 | 86 % (92) | At the damaged rim of the bore hole: unresolved |
| 3 | 3 284 | 27 × 36 × 17 | 830 | 1 290 | 0.68 | — | Star-shaped: not a bubble |
| 4 | 3 067 | 23 × 33 × 46 | 832 | 1 700 | 0.76 | 5 % (52) | Dark resin |
| 5 | 2 723 | 27 × 30 × 30 | 900 | 651 | 0.76 | −8 % (20) | Dark resin |
| 6 | 2 658 | 25 × 31 × 32 | 767 | 1 908 | 0.68 | 0 % (24) | Dark resin |
| 7 | 2 643 | 22 × 30 × 29 | 780 | 1 380 | 0.61 | 12 % (18) | Dark resin, star-shaped |
| 8 | 2 568 | 21 × 34 × 52 | 768 | 519 | 0.73 | 22 % (64) | Dark resin |
| 9 | 2 527 | 25 × 25 × 20 | 754 | 930 | 0.73 | — | Star-shaped: not a bubble |
| 10 | 2 424 | 26 × 20 × 34 | 296 | 504 | 0.67 | 23 % (28) | Dark resin |
| 11 | 2 383 | 11 × 12 × 64 | 611 | 1 838 | 0.81 | 98 % (88) | **Thin void along the fibres, likely** |
| 12 | 2 337 | 29 × 27 × 14 | 779 | 1 466 | 0.64 | — | Star-shaped: not a bubble |
| 13 | 2 319 | 18 × 44 × 16 | 885 | 1 848 | 0.53 | — | Star-shaped: not a bubble |
| 14 | 2 304 | 19 × 27 × 24 | 475 | 1 022 | 0.78 | 23 % (8) | Dark resin |
| 15 | 2 283 | 17 × 19 × 52 | 814 | 1 378 | 0.72 | 13 % (64) | Dark resin |
| 16 | 2 275 | 25 × 19 × 30 | 602 | 659 | 0.79 | 0 % (20) | Dark resin |
| 17 | 2 146 | 24 × 24 × 18 | 545 | 474 | 0.80 | — | Compact, roundish: unresolved by darkness |
| 18 | 2 122 | 25 × 23 × 28 | 880 | 1 265 | 0.75 | 17 % (16) | Dark resin |
| 26 | 1 759 | 10 × 13 × 59 | 529 | 449 | 0.85 | 102 % (78) | **Thin void along the fibres, likely** |

In candidates 11 and 26 the darkest spot of the mean along z, slice by
slice every 8 slices:

| Candidate | Spot (x, y) | Spot value | Checked 20 slices away | Local epoxy / air |
|---|---|---|---|---|
| 11 | (946–947, 502–505) | 13 540–13 840 | 13 660–14 530 | 15 260 / 14 070 |
| 26 | (1 495–1 497, 1 456–1 462) | 13 300–14 080 | 13 190–15 250 | 15 340 / 14 090 |

![Candidate 11](../latex/figures/void_candidate_11.png)

*`void_candidate_11.png`: candidate 11, slice 1 838, 100 × 100 voxels (raw,
mean along z) and the section y = 503 over slices 1 788–1 887 (mean along
z). The void is the narrow dark line in the resin channel in the middle of
the section.*

![Candidate 26](../latex/figures/void_candidate_26.png)

*`void_candidate_26.png`: candidate 26, slice 449 and the section y = 1 460
over slices 399–498. The dark core runs along the resin channel in the
middle.*

![A pasted tube](../latex/figures/pasted_tube.png)

*`pasted_tube.png`: a pasted tube 8 voxels (20 µm) wide and 64 slices long,
for comparison, in the copy of the scan: slice 1 543 and the section y =
1 293 over slices 1 493–1 592. The tube is twice as wide as the two voids
and so blacker in the slice.*

### 23.6 What the search finds

Pasted into the real scan at random places in the analysis region (at
least 60 voxels apart and 40 from any real candidate), 8 of each shape. A
bubble is found if a candidate holds a voxel within half its width of the
bubble's centre.

| Shape | Width (µm) | Length (voxels) | Found | Volume found / pasted | Roundness (median) |
|---|---|---|---|---|---|
| Ball | 10, 15, 20 | — | 0, 0, 0 of 8 | — | — |
| Ball | 25 | 10 | 7 of 8 | 318 / 515 | 0.89 |
| Ball | 30 | 12 | 8 of 8 | 560 / 925 | 0.90 |
| Ball | 40 | 16 | 8 of 8 | 1 491 / 2 109 | 0.89 |
| Ball | 50 | 20 | 8 of 8 | 3 046 / 4 169 | 0.92 |
| Ball | 60 | 24 | 8 of 8 | 5 502 / 7 153 | 0.91 |
| Ball | 80 | 32 | 8 of 8 | 14 344 / 17 077 | 0.92 |
| Ellipsoid | 15 | 18 | 0 of 8 | — | — |
| Ellipsoid | 20 | 24 | 7 of 8 | 366 / 785 | 0.89 |
| Ellipsoid | 30 | 36 | 8 of 8 | 1 795 / 2 693 | 0.88 |
| Ellipsoid | 40 | 48 | 8 of 8 | 4 447 / 6 389 | 0.91 |
| Tube | 10 | 64 | 0 of 8 | — | — |
| Tube | 15 | 64 | 1 of 8 | 1 474 / 1 885 | 0.79 |
| Tube | 20 | 64 | 6 of 8 | 1 625 / 3 185 | 0.90 |
| Tube | 30 | 64 | 8 of 8 | 4 691 / 7 345 | 0.90 |

So the search finds a bubble reliably from about 25–30 µm across, and a
void along the fibres from about 20–30 µm wide. Voids as narrow as those of
candidates 11 and 26 (about 10 µm) are at the edge of what it can find:
others like them may be missed. The pasted copy has 4 069 candidates, 92 more
than the scan; 85 of them are the bubbles found.

### 23.7 Effect on steps 4.3–4.5

- **Calibration (4.3):** air from measured air; epoxy − air 870–1 700
  (was 790–850). k (5.96) is still measured and reported but no longer
  used.
- **Classification (4.4):** air 1.3 % (was 2.7 %), epoxy 26.2 %, glass
  72.6 %.
- **Pocket search (4.5):** the same seeds, smaller extents (section 23.1,
  item 6). The verdict of step 4.5 that the large candidates are dark resin
  pools holds for all but two; the "no visible bubble" of step 4.5 does not
  hold for candidates 11 and 26, which are thin voids rather than bubbles.

### 23.8 Decisions, approved in review

- **Air level from measured air** (bore hole inside, around the rod
  outside, linear in radius) instead of from k.
- **The bubble test:** roundness for every candidate, darkness by the
  20-slice check for candidates at least 21 slices long, each compared with
  pasted bubbles and tubes in the same scan.
- **Pasting into the real scan replaces the synthetic phantom** planned for
  this step: it gives the detection limit in the real noise and fibre
  structure.
- **The answer for the report:** two likely thin voids along the fibres
  (ids 11 and 26, about 10 µm wide and 0.15 mm long, each about 0.02 nl or
  less), three dark regions at the border of the analysis region left
  unresolved, no bubble of 30 µm or more (found 8 of 8 when pasted) in the analysis
  region;
  the other dark regions are resin of lower density.

### 23.9 Tests

69 test cases, 8 709 checks, pass on both machines, and with the address
and undefined-behaviour checks on the second machine. New: the measured air
in the synthetic calibration (bore-hole air, a band of air outside the rod,
the linear level between, the refusal when no outside air is in view), and
the kept voxels of the pocket search (all voxels of the largest pocket,
none of the smaller ones, the CSV).

## 24. Plan for the submittal

Status: **reviewed and approved; the plan of section 24.4 is in README
section 4.**

The work is to be submitted as one report that covers both the 2024 scans
(the lab report in `latex/2024_report/`, kept local) and this project. The
recent work must not take an excessive share of the pages: each part is
written compactly, with the essential methods and findings, and clarity for
the reader comes first.

### 24.1 The 2024 report

Kept:

- why pores matter in insulator rods (Zhang et al., Ogbonna et al.);
- X-ray attenuation and cone-beam CT, with the reconstruction figure;
- the instrument and the scan settings; the thicker rods gave no usable
  signal;
- at 20 µm, the low-density areas near the surface follow how the fibres
  bend;
- at 5 µm, dark dots that look like bubbles; their histograms could not
  tell air from epoxy. This is where the recent work starts: in the scan the
  noise is about as large as the difference between epoxy and air.

To fix:

- the conclusions and the declarations are still template text;
- table 1 lists "Total scan time test" twice, and 1000 s does not fit
  "several hours"; the three tables share one label;
- Z⁴ is called exponential; typos ("the s produces", "CBTC");
- `references.bib` holds 120 entries, 4 of them cited;
- the title page holds name, student number and email, and the repository
  is public: these move to an untracked `latex/author.tex` (step 5.1), and
  the folder stays out of git until then.

### 24.2 Chapter structure and page budget

| # | Chapter | Content | Pages |
|---|---|---|---|
| — | Abstract | The question and the answer in five sentences | ¼ |
| 1 | Introduction | Why pores matter; the question; the two scan campaigns; the answer in one paragraph | 1½ |
| 2 | X-ray CT in brief | Attenuation and cone-beam reconstruction, from 2024 sections 1–3; the literature review folded in; one figure | 1½ |
| 3 | Rods and scans | Rods, instrument, one table with three columns (20 µm, 5 µm, 2.5 µm `Sample3`); the geometry of `Sample3` (bore hole, fibres, tilt) | 2 |
| 4 | First campaign (2024): looking at the slices | 20 µm overview and the low-density areas near the surface; 5 µm dark dots and histograms; why looking alone could not decide | 3 |
| 5 | Noise and denoising | Neighbouring voxels share noise; the mean along z as the filter, NLM as the check (decision D); one figure | 2½ |
| 6 | Grey levels and materials | Analysis region, levels per cell, measured air, classification; glass share 72.6 % against the datasheet's over 60 %; one figure | 2½ |
| 7 | The search for air pockets | Seeds and candidates; one table of counts at the volume limits; the bubble test against pasted bubbles; the detection limit; candidates 11 and 26 | 3½ |
| 8 | Discussion | What the answer covers and what not (one 5 mm rod, the 25–30 µm limit, the regions at the border); how it relates to the 2024 dots; recommendations | 1½ |
| 9 | Conclusions | 250–450 words of running text, as the template asks | ½ |
| — | Declarations | Acknowledgements; use of AI (the toolkit was written with Claude) | ¼ |
| A | Appendix: the toolkit | Commands, run records, tests, how to repeat the analysis; a pointer to the repository and this log | 2 |
| B | Appendix: candidate list | The 18 candidates of 2 000 voxels or more | 1 |

About 7 pages for 2024 (chapters 2–4), 8½ for the recent work (chapters
5–7), 3 for the frame. In the report each method is a few sentences, the key
numbers, one figure. Left to this log, with at most a sentence in the report:
the baseline and phantom scores, the faults of the original program, the
accuracy proofs of the filters, methods that were dropped (the ratio k, the
other darkness readings), the step history.

### 24.3 Writing in the workflow

- Phase 5 replaces the phase 4 report (step 4.7) and the final report
  (step 3). `latex/phase1.tex` stays as an internal record.
- Each step goes through README section 7 and a log chapter and is
  committed on approval, as before. Its review shows the pages per chapter
  against the budget of section 24.2.
- Figures are rendered by the run scripts into `latex/figures/`; the 2024
  figures go to `latex/figures/2024/` after a check for lab and personal
  details.
- Optional: a script that writes the key numbers from the `run/` tables
  into `latex/submittal/numbers.tex`, so the text cannot drift from the
  results. Decided in step 5.1.
- The refactor (step 2) adds nothing to the answer: after the submittal, or
  dropped. Appendix A describes the code at the commit the report refers to.

### 24.4 Steps

| Step | Content |
|---|---|
| 5.1 | Skeleton in `latex/submittal/`, one `.tex` per chapter, `make report`; template chosen; 2024 figures checked and moved; references cut; `latex/author.tex` |
| 5.2 | Chapters 1–4 |
| 5.3 | Chapter 5 |
| 5.4 | Chapter 6 |
| 5.5 | Chapter 7, appendix B |
| 5.6 | Chapters 8–9, abstract, declarations, appendix A |
| 5.7 | Read-through: clarity, consistent terms, length, numbers against `run/` |

### 24.5 Open points, answered by the project owner

1. **Template:** the course template of 2024 (`timet.sty`, `ctscan.tex`).
2. **`Sample3`:** scanned with the same laboratory equipment as in 2024,
   with other settings, which are in the metadata of the scan folder. The
   sample is the 2024 rod narrowed at its tip by turning material off
   (photo `latex/figures/Puikko.pdf`, for chapter 3). The settings are in
   the acquisition and reconstruction files (`.pca`, `.pcr`) of the scan
   folder in the copy of `data/` on the second machine; against the 2024
   scans at 5 µm (same files):

   | Setting | 2024, 5 µm (samples 1 and 2) | `Sample3`, 2.5 µm |
   |---|---|---|
   | Tube voltage, current | 100 kV, 150 µA | 60 kV, 240 µA |
   | Beam filter | 0.5 mm Cu | none (the file says "Unknown"; confirmed by the project owner) |
   | Source–object, source–detector distance | 12.5 mm, 250 mm | 10.0 mm, 200 mm |
   | Magnification | 20.0 | 20.0 |
   | Detector pixels used | 1152 × 1152 of 0.1 mm (2 × 2 binning) | 2304 × 2304 of 0.05 mm (no binning) |
   | Projections over 360° | 1200 | 1600 |
   | Exposure per projection | 500 ms, average of 5, 1 skipped | 750 ms, average of 3, 1 skipped |
   | Scan time (projections × (averaged + skipped) × exposure) | about 60 min | about 80 min |
   | Voxel size | 5.0 µm | 2.5 µm |
   | Reconstructed volume | 1142 × 1142 × 1000 | 2284 × 2284 × 2304 |
   | Software | datos\|x 2.4 (acquisition and reconstruction) | the same |

   The detector shift during the scan (against ring artefacts) was on.
   The 2024 report's table 1 gave 1200 s for the final scan time and
   0.100 mm as the physical pixel size; the files give about 3600 s and
   0.050 mm pixels binned 2 × 2 to 0.100 mm. Corrected in
   `latex/2024_report/ctscan.tex` (local). The test scan (1000 s, 1000
   projections at 20 µm) has no files to check against.
3. **Names:** the instrument and software brands appear in the report; the
   name of the provider of the glass-fibre rods does not.

## 25. Step 5.1 — Skeleton of the submittal

Status: **done, committed.**

The frame for the submittal of chapter 24: a report that builds, in the
2024 course template, with every chapter in place and its plan shown, and
a way to see each chapter's length against its budget.

### 25.1 Files

| File | Content |
|---|---|
| `latex/submittal.tex` | Main file: the preamble of the 2024 template (`ctscan.tex`), the title page, the nomenclature, the chapters, the appendices, the references |
| `latex/submittal/*.tex` | One file per chapter (`01_introduction.tex` … `09_conclusions.tex`, `declarations.tex`, `appendix_a_toolkit.tex`, `appendix_b_candidates.tex`), the abstract (`00_abstract.tex`) and the nomenclature entries (`nomenclature.tex`) |
| `latex/submittal.bib` | References: the four the 2024 report cites, and Buades et al. 2005 and 2011 (NLM) and Schindelin et al. 2012 (Fiji) |
| `latex/timet.sty` | The 2024 template's font file, unchanged |
| `latex/latexmkrc` | Lets latexmk build the nomenclature list |
| `latex/author.tex.example` | What the untracked `latex/author.tex` holds: name, student number, affiliation, email |
| `latex/figures/2024/` | The 2024 figures made by the author (section 25.3) |
| `run/page_budget.py` | Pages per chapter against the budget of section 24.2 |
| `makefile` | `make report` builds `submittal` by default (`REPORT=phase1` for the phase 1 report), leaves `latex/2024_report/` out of what it sends, fetches the `.aux` and prints the page budget |
| `.gitignore` | `latex/author.tex` and `latex/2024_report/` |

### 25.2 Template and build

The preamble is the template's, with `inputenc` (the chapters are UTF-8),
`amsmath`, `textcomp` and `zref-savepos` added and the lorem-ipsum package
left out. `headheight` is set to 14 pt, which removes the template's
warning about the header. The bibliography style is `ieeetr`, the one
commented out in the template, because `IEEEtran.bst` is not installed on
the second machine; the two differ only in details of layout.

Each chapter begins with `\chapterstart{key}`, which saves the page and the
height on the page where the chapter starts. `run/page_budget.py` reads
these from the `.aux` file and prints the length of each chapter to a tenth
of a page, flagging chapters more than a quarter page over their budget.
`\plan{...}` prints the plan of a chapter in grey italics while drafting;
`\plannotesfalse` in the main file hides all of them for the final PDF.

The skeleton builds without errors (bibtex reports that nothing is cited
yet). It is 2 pages: the title page with the abstract plan and the
nomenclature, then the chapter headings with their plans.

### 25.3 The 2024 figures

Checked one by one for lab details and personal data:

| Figure | New name | Verdict |
|---|---|---|
| Attenuation sketch (`xrayAbsorption.pdf`) | `attenuation_sketch.pdf` | Own drawing; kept |
| Instrument photo (`goodOverviewLarge.jpg`) | `instrument.jpg` | Shows only the instrument and its controls (the model name is visible, as wanted); kept |
| Samples 1 and 2 at 20 µm | `20um/overview_samples1_2.png` | Kept |
| Ten crops at 20 µm | `20um/sample{1,2}{a–e}_slice{N}.png` | Kept |
| Slice of sample 1 at 5 µm, median along z (file name held the machine type) | `5um/sample1_slice239_median16.png` | Kept, renamed |
| Ten crops at 5 µm, two histograms | `5um/...` | Kept |
| CBCT geometry, reconstruction steps (`CBCT.png`, `imageProcessing.png`) | — | Copied from Withers et al. 2021; not put in the public repository (decision 1) |
| `Snapshot_Sample1_2_small.png` | — | Not used by the 2024 report; left out |

`latex/figures/Puikko.pdf` (the photo of the turned-down rod, for
chapter 3) shows the rod only; it is committed with this step.

### 25.4 Decisions, approved in review

1. **The two figures from Withers et al. stay out of the repository.** It
   is public, and the figures belong to the journal. Chapter 2 gets one
   drawing of our own of the cone-beam set-up instead (step 5.2); the
   reconstruction is described in words.
2. **No script for the numbers.** Numbers are written into the text by hand
   and checked against `run/` in the read-through (step 5.7); a script to
   generate them would be one more piece to build and test, for a report
   that is written once.
3. **The SVG charts of step 4.6 become PDF** when chapter 7 is written
   (step 5.5); LaTeX cannot include SVG directly.

## 26. Step 5.2 — Chapters 1–4 of the submittal

Status: **done, committed.**

The first four chapters of the submittal: the introduction with the answer,
X-ray CT in brief, the rods and scans, and the 2024 campaign. The 2024
material is taken from the 2024 report, shortened and corrected.

### 26.1 Content

| Chapter | Content | Figures and tables |
|---|---|---|
| 1 Introduction | Why pores matter in insulator rods; the question; the two campaigns in two items; the answer in one paragraph; a guide to the rest | — |
| 2 X-ray CT in brief | Attenuation (Beer–Lambert, energy, Z⁴, density) and why glass, epoxy and air differ; cone-beam CT and reconstruction in one paragraph; magnification, noise and sample size as the limits that shaped both campaigns | Fig. 1: cone-beam set-up, own drawing (TikZ) with FOD, FDD and the magnification |
| 3 Rods and scans | The rods (provider not named); why only 18.15 mm; sample 3 turned down at the tip; the instrument (Phoenix nanotom, Waygate Technologies, datos\|x 2.4); sample 3 in a paragraph | Fig. 2: scanner, turned-down rod, slice of sample 3. Table 1: settings of the three scans side by side |
| 4 First campaign (2024) | 20 µm: bundles and low-density regions near the surface; 5 µm: round dark spots that stay in place; the histogram test; what it could not decide and the three things the recent work adds | Fig. 3: samples 1 and 2 at 20 µm. Fig. 4: five crops at 20 µm, five at 5 µm. Fig. 5: a 5 µm slice and the histograms of sample 1 |

Pages (`make report`): chapters 1–4 take about 4 pages against a budget of
8. The script's per-chapter numbers are shifted while figures float onto
the next page; the count from the PDF is: chapter 1 half a page, chapter 2
about 1, chapter 3 about 1¼, chapter 4 about 1½. The 2024 material is
complete at this length; the spare pages go to the reader, not to filling.

### 26.2 Left out of the 2024 report

The wavelength–energy relation, the separate literature review (its one
point, Hounsfield and Cormack, is in chapter 2), the attenuation sketch,
the safety arrangements of the lab, tables 2 and 3 (attenuation ranges per
sample), the histogram of sample 2 (it shows the same as sample 1), and
the description of Fiji beyond its name.

### 26.3 Corrections to the 2024 report

- **Fibre width:** the 2024 report took the specification's 20 µm. Sample 3
  measures 35–40 µm (chapter 14), so a fibre spans about two voxels at
  20 µm and 7–8 at 5 µm.
- **Scan settings:** from the acquisition files (chapter 24.5): 2 × 2
  binned 0.05 mm pixels, about 60 min per 5 µm scan. The 20 µm scans have
  no files; their projections (1 000, sample 1) are from the 2024 report,
  and their scan time is the project owner's estimate of about 60 min
  (first given as about 2 hours, corrected by the author)
  (the 1 000 s of the 2024 report is dropped).
- The interpretation of the histograms is sharper than in 2024: a 100 µm
  cube is mostly fibres and resin, and the noise is as wide as the
  epoxy–air difference, so the histograms could not decide.

### 26.4 Confirmed by the project owner

1. Sample 3 is the tip of sample 2, turned down; chapters 1 and 3 say so.
2. The instrument name: the maker (Waygate Technologies, a Baker Hughes
   business) spells it "Phoenix nanotom" (models nanotom m and nanotom
   HR), so the text stands.
3. The 20 µm scan time is not known; about 60 min is the estimate (first
   about 2 hours, corrected by the author), marked
   as such in table 1.

### 26.5 Decisions, approved in review

1. The 2024 material takes about 4 pages, under its budget of 8, without
   leaving out a finding; anything from 4 to 8 pages is acceptable.
2. The measured fibre width (35–40 µm) replaces the 20 µm of the 2024
   report.
3. The cone-beam drawing is our own and carries the magnification, which
   Table 1 and the voxel sizes refer to.

## 27. Step 5.3 — Chapter 5 of the submittal

Status: **done, committed.**

Chapter 5, "Noise and denoising": how large the noise of sample 3 is, why
it decides everything that follows, the mean along z as the filter, its
one weakness, and NLM as the check.

### 27.1 Content

| Paragraph | Content | Source |
|---|---|---|
| Opening | The program reads the scan as delivered and works piece by piece; pointer to appendix A | README section 3 |
| How large is the noise? | Voxel against the voxel four slices on; why four (shared noise 45 / 9 / 1 %); 820–930 counts; epoxy–air only 1–2 noise units, so a single voxel cannot tell epoxy from air, which is why the 2024 histograms could not decide | Chapters 11, 14, 22, 23 |
| The mean along the fibres | 17 voxels along z (42 µm); edges across the rod stay sharp; fibres move 0.44 voxels over the column; 0.44 of the noise left (not 0.24, shared noise); glass–epoxy 10 units, wrong side once in a million; epoxy–air 2.3–4.5 units; four minutes | Chapters 15, 21, phase 1 report |
| The weakness | Dilutes what is shorter than its column: a 20 µm bubble loses more than half its contrast, so the pocket search uses the raw scan | README section 3 |
| NLM as a check | What NLM does in one sentence; nine hours against four minutes; rewritten from an earlier lab program and tested; 96–97 % same labels; the dark regions look the same on both | Chapters 20–22 |

Figure 6: a slice raw and filtered, and a section along the rod raw and
filtered (`fibres_raw_vs_zmean.png`, `fibres_along_z.png`).

Pages: about 1.4 against a budget of 2.5. Chapters 1–5 now take about 5.3
pages against 11.

### 27.2 Left out

The details of the estimator (robust spread), the phantom tests, the faults
of the original program (not repeatable, 32-bit running sums), the running
sums and the precision of the fast filter, the run times of the baseline,
the settings of NLM, and the drift tables. They stay in this log.

### 27.3 Decisions, approved in review

1. Chapter 5 at about 1.4 pages, under its budget.
2. The NLM settings (patch, search window, h) and the credit for the
   earlier program (Väisänen's C++ filter, the ImageJ plugin of Behnel and
   Wagner) go into appendix A, where the program is described; chapter 5
   only says that NLM was rewritten from an earlier lab program and tested.

## 28. Step 5.4 — Chapter 6 of the submittal

Status: **done, committed.**

Chapter 6, "Grey levels and materials": the analysis region, why the grey
levels must be measured locally, the cells, air measured in the scan, the
labels and the glass share, and why the air label of single voxels is not
air content.

### 28.1 Content

| Paragraph | Content | Source |
|---|---|---|
| Analysis region | What is left out and why (bore hole and rim within 0.65 mm of its axis, outer 0.25 mm, degraded end slices); axes fitted as lines; 4.47 × 10⁹ voxels, 70 mm³, 4.4 mm long | Chapter 18 |
| The levels change across the rod | Epoxy 15 100 → 15 550, glass 19 000 → 19 750 from bore hole to surface, air darkening; up to 700 around the rod; one threshold would fail; 881 cells; glass the upper peak, epoxy from resin pools only | Chapters 19, 22 |
| Air measured in the scan | Bore hole 14 320, band 75–250 µm outside the rod 13 610–13 860, linear between; the ratio shortcut 850 too high; epoxy 870–1 700 above air | Chapter 23 |
| Labelling the voxels | Midpoint thresholds interpolated between cells; 72.6 / 26.2 / 1.3 %; glass 67.8 % at the bore hole, 70.6–73.4 % elsewhere; datasheet over 60 % | Chapters 20, 23 |
| Closing | The 1.3 % air label is noise in epoxy (threshold 1.2–2.3 filtered noise units below epoxy), not air content; a bubble is a compact region dark throughout, which leads to chapter 7 | Chapter 20 |

Figures: Fig. 7, the grey levels of glass, epoxy and air by ring
(pgfplots, from `latex/figures/levels_by_ring.dat`); Fig. 8, part of a
slice filtered and labelled (`labels_slice.png`).

Pages: about 1.3 against a budget of 2.5. Chapters 1–6 take about 6.6
pages against 13.5.

### 28.2 New and renewed files

- `run/level_profile.py` averages the calibration and classification cells
  by ring and writes `latex/figures/levels_by_ring.dat` (radius in mm,
  epoxy, glass, air, noise, glass share), which the chart reads.
- `latex/figures/labels_slice.png` rendered again (`python run/figures.py
  --only labels_slice`): the figure of step 4.4 still showed the air label
  with the air level of that step (4.2 % air); the labels of step 4.6 give
  1.3 %.
- `pgfplots` added to the preamble.

### 28.3 Left out

The cell rules in detail (fewer than 20 000 pool voxels, the nearest ring),
the minimum separation of the peaks, the k ratio and its history, the
sector drift tables, and the NLM blocks' glass shares.

### 28.4 Decisions, approved in review

1. Chapter 6 at about 1.3 pages, under its budget.
2. **Charts are drawn with pgfplots from data files written by run
   scripts,** so they share the report's fonts. This replaces decision 3 of
   step 5.1 (SVG converted to PDF): the two charts of step 4.6 are redrawn
   this way in step 5.5.

## 29. Step 5.5 — Chapter 7 and appendix B of the submittal

Status: **done, committed.**

Chapter 7, "The search for air pockets", and appendix B, the candidate
list. This is the core of the answer; the chapter is written so that a
reader can follow each measure on a picture.

### 29.1 Content

| Part | Content | Source |
|---|---|---|
| Opening | A bubble is a compact region dark throughout; why the raw scan and small cubes; two stages | README section 3 |
| 7.1 Finding dark regions | Seeds (7³ cube mean six of its noise units below epoxy; 0.155 of the voxel noise; about at air near the bore hole, halfway near the surface); extent (3³ neighbourhood below the epoxy–air midpoint, connected regions); 3 977 candidates; volume limits with ball diameters (Table 2); more frequent towards the surface | Chapters 22, 23 |
| 7.2 The bubble test | Roundness (rubber band); darkness 0–100 % and why the candidate's own voxels cannot be used; the 20-slice check; 136 pasted bubbles (balls, ellipsoids, tubes); results: roundness 0.53–0.81 against 0.77–0.95, tubes 57–110 % (median 94 %), candidates median 18 %; candidates 11 and 26 likely thin voids; 2, 35, 424 at the border unresolved; what the search can find | Chapter 23 |
| Appendix B | The 18 candidates of 2 000 voxels or more and 26, 35, 424: voxels, ball diameter, size, radius, slice, roundness, darkness (checks), verdict; pointer to the full list | `run/pockets/sample3_pockets.csv`, `run/bubbles/bubble_test.csv` (rows read from the tables, not typed from the log) |

Figures: Fig. 9 roundness strip, Fig. 10 darkness against roundness with
the bubble corner (both pgfplots), Fig. 11 candidates 11 and 26 and a
pasted tube (`void_candidate_11.png`, `void_candidate_26.png`,
`pasted_tube.png`). Table 2 the volume limits, table 3 (appendix B) the
candidates.

Pages: chapter 7 about 2.7 against 3.5; appendix B about 0.4 against 1.
Chapters 1–7 take about 10.4 pages against 17.

### 29.2 Changes in the frame

- `placeins` (option `section`): figures stay within their section. Before,
  the figures of chapter 7 and table 3 floated past the references, and the
  page budget counted them in the wrong chapter. It leaves some white space
  at the ends of sections; the layout is tuned in step 5.7.
- `pgfplotstable` and a filter `discard if not` (rows of one class) in the
  preamble, for the scatter chart.
- `run/bubble_figures.py` now writes the chart data for pgfplots
  (`latex/figures/bubble_roundness.dat`, `bubble_scatter.dat`,
  `bubble_corner.dat`) instead of SVG. The two SVG files of step 4.6 stay
  as they are, because log chapter 23 shows them.

### 29.3 Numbers checked

- The darkness of the pasted tubes is 57–110 % (median 94 %) over all 14
  tubes checked; log chapter 23 gave 79–110 %, which leaves out the one
  tube found only in part (28 checks, 57 %). The submittal uses the full
  range.
- Candidate 35 reads 79.6 %; the text says "more than 75 %" for the five
  dark candidates, as the chart marks them.

### 29.4 Left out

The significance and air-fraction columns, the counts by ring, the pasted
copy's candidate count, the volume found against pasted, the first
darkness measures that were dropped (own voxels, rubber band, footprint)
beyond one sentence, and the NLM check of the candidates (chapter 5
mentions it).

### 29.5 Decisions, approved in review

1. Chapter 7 at about 2.7 pages and appendix B at about 0.4.
2. Figures stay within their sections (`placeins`).
3. `run/bubble_figures.py` writes pgfplots data; the SVGs remain as the
   record of step 4.6.
4. The full range of the pasted tubes' darkness (57–110 %) is reported.

## 30. Step 5.6 — Discussion, conclusions, abstract, declarations, appendix A

Status: **done, committed.**

The last parts of the submittal. With them the draft is complete: 14
pages, of which about 12 count against the budget of 21.75.

### 30.1 Content

| Part | Content | Pages (budget) |
|---|---|---|
| Abstract | The risk, the 2024 scans and why they could not decide, the new scan and the method in one sentence, the answer, the glass share (six sentences) | — |
| 8 Discussion | What the answer covers (one scan, 70 mm³, firm above 30 µm, weaker below, the turned-away surface, the border regions); the size of the two voids (about 0.01 nl each, under one part in a million); the 2024 dots seen as resin pools of the same kind, not checkable one by one; the three things that made the difference; recommendations (more material incl. the original surface and the other rod, a finer scan of a thinner core, an independent test such as dye penetration) | 0.5 (1.5) |
| 9 Conclusions | 352 words of running text, no subheadings, citations or lists, as the template asks: question, 2024, method, answer, limits, what is general in the approach, what would extend it | 0.5 (0.5) |
| Declarations | Acknowledgements: the lab, the manufacturer (not named), the origin of the NLM program. Use of AI: the program, tests, scripts and the draft of this report written with Claude (Anthropic) through Claude Code; the author set the question and the scans, decided each step in review, checked results on images and is responsible; every number from recorded runs | 0.3 (0.25) |
| A The toolkit | Program and repository (C++17, OpenMP, make; Python standard library; the public repository, README and log; GPL-3; scans not included); table of the analysis steps with command and output; tests (69 cases, 8 709 checks; NLM against its definition, exact in double precision; sanitizers); NLM origin, what the rewrite fixed, its settings; how to repeat the analysis | 0.9 (2.0) |

Nomenclature, the 2024 material and chapters 5–7 are unchanged.

### 30.2 For the author to complete

Two grey plan notes stay in the PDF until the author fills them in:

1. The names to thank in the acknowledgements.
2. Whether AI tools were used for the 2024 report; the declaration says
   nothing about it yet.

The wording of the AI declaration is the author's to confirm. The
repository address (`github.com/vuola/denoiser`) appears in appendix A, as
the plan of chapter 24 foresaw.

### 30.3 Decisions, approved in review

1. The complete draft at about 12 pages against 21.75; no chapter is over
   its budget except the declarations (0.3 against 0.25).
2. The AI declaration as written, completed by the author.
3. The NLM settings and its origin in appendix A, as decided in step 5.3.

## 31. Step 5.7 — Read-through of the submittal

Status: **done, committed.**

The whole draft read once more for clarity, terms, numbers and layout. The
submittal is now 13 pages, of which 11.3 count against the budget of 21.75.

### 31.1 Numbers checked

Every number in the text, tables and figures was traced to its source:
the run tables and CSV files in `run/`, the scan files of sample 3, or the
log chapter that recorded it. No number had to change. `make test` gives
69 of 69 cases and 8 709 checks, as appendix A says.

### 31.2 Changes

| Where | Change |
|---|---|
| Ch. 6, 8, appendix A | One term for the volume left after the exclusions: "the analysed volume" (was also "analysis region", "region kept"); "the damaged rim of the bore hole" (was also "the drilled rim") |
| Nomenclature | σ, the noise of one voxel, added; the text uses it in chapter 5 and appendix A |
| Fig. 10 (scatter) | The numbers of the dark candidates no longer overlap: each label has its own place against its dot (11 below, 26 above right, 35 left, 424 below), set in `run/bubble_figures.py` (anchor column of `bubble_scatter.dat`); the "epoxy" and "air" labels of the dashed lines sit inside the chart, no longer clipped at its left edge |
| Preamble | `microtype` and `\hfuzz=1pt`: no overfull lines left |
| Floats | Figures and tables may go to the top or bottom of a page or onto a page of floats (`[htbp]`, was `[h]`). Float barriers only before the declarations, the appendices and the references, no longer at every section: the section barriers broke the page after a pending figure and left pages 6 and 10 half empty. Figures now stay within one page of where they are cited |

The LaTeX log has only the two warnings of the template's geometry
settings and two underfull cells in a table.

### 31.3 Page budget

| Chapter | Pages | Budget |
|---|---|---|
| 1 Introduction | 0.5 | 1.5 |
| 2 X-ray CT in brief | 0.7 | 1.5 |
| 3 Rods and scans | 1.0 | 2.0 |
| 4 First campaign (2024) | 1.5 | 3.0 |
| 5 Noise and denoising | 1.0 | 2.5 |
| 6 Grey levels and materials | 1.7 | 2.5 |
| 7 The search for air pockets | 1.7 | 3.5 |
| 8 Discussion | 1.1 | 1.5 |
| 9 Conclusions | 0.5 | 0.5 |
| Declarations | 0.3 | 0.25 |
| A The toolkit | 0.9 | 2.0 |
| B Candidate list | 0.5 | 1.0 |
| **Total** | **11.3** | **21.75** |

The pages per chapter count where the chapter starts and ends, so a figure
that floats into the next chapter moves its space there (figure 11 of
chapter 7 now sits at the top of page 10, in chapter 8).

### 31.4 For the author to complete

Still open from step 5.6, shown as grey notes in the PDF:

1. The names to thank in the acknowledgements.
2. Whether AI tools were used for the 2024 report.

When both are filled in, `\plannotesfalse` in `latex/submittal.tex` hides
the plan notes for the final PDF.

### 31.5 Decisions, approved in review

1. The draft as read through, at 13 pages (11.3 against 21.75).
2. "The analysed volume" as the one term for the region of the analysis.
3. Floats placed freely (`[htbp]`), with barriers only before the back
   matter.
4. Plan notes stay on until the author has completed the two notes above.
