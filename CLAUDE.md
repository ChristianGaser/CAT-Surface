# CLAUDE.md — Claude Code guide for CAT-Surface

> Full agent context is in [`Agents.md`](Agents.md). This file is the concise
> quick-reference loaded automatically by Claude Code.

## Sub-Agent Routing Rules

- **Use sub-agents freely:** delegate self-contained work (exploration, research, porting or
  reviewing separate modules, long validation runs) to sub-agents, and run independent ones
  in parallel.
- **Dependencies:** a task that needs another task's output waits for it.
- **Reviews:** `security`, `performance` and `style` checks are independent and may run in
  parallel; merge their findings before changing code.
- **No shared state:** parallel agents never edit the same files or share a build directory --
  give each its own files (or a git worktree) and its own build/scratch directory.

## Background Execution Rules
 
Run in background automatically:
 
- Web research and documentation lookups
- Codebase exploration and analysis
- Security audits and performance profiling
- Any task where results aren't immediately needed
- Research or analysis tasks (not file modifications)
- Results aren't blocking your current work

## Project at a glance

C library + 70+ CLI tools for cortical surface mesh processing (neuroimaging).
Backend for the [CAT12](https://github.com/ChristianGaser/cat12) SPM toolbox.

- **Language:** C99
- **Build system:** GNU Autotools (Autoconf / Automake / Libtool)
- **External dependencies:** none; FFTW3 and the other libraries are bundled in `3rdparty/`

## Build & test

```bash
# First time / after changing configure.ac or Makefile.am
./autogen.sh
./configure        # add --prefix=... if desired
make -j$(nproc)

# Run unit tests
make check

# Build the Python bindings against the tree and smoke-test them.
# Needed because cat_surf/_*.c are untracked build artifacts, so only an
# actual build proves the .pyx sources still cythonize, compile and link.
# setup.py stops if libCAT.a is older than Lib/ or Include/ (run make first)
# or lacks an arch being built (python.org universal2: ARCHFLAGS="-arch arm64").
CAT_SURFACE_ROOT=$PWD CAT_BUILD_DIR=$PWD pip install ./cat_surface_cython
python cat_surface_cython/tests/smoke_test.py

# Spell-check before every PR
codespell --config .codespellrc
```

CI runs the build, `make check` and the binding smoke test on Ubuntu 22.04 via
`.github/workflows/ci.yml`. It does **not** run codespell — that stays a local
pre-PR step. What lives in a tool and not in `Lib/` is tested by `tests/test_tools.c`, which
runs the tools on phantoms.

## Directory layout

```
Include/    Public headers   CAT_<Module>.h
Lib/        Library source   CAT_<Module>.c  → compiled into libCAT
Progs/      CLI entry points CAT_<Tool>.c    → thin wrappers over libCAT
3rdparty/   Vendored deps    DO NOT modify unless unavoidable
tests/      Unit tests       minunit framework; run with `make check`
docs/       Generated Doxygen output
cat_surface_cython/  Cython bindings (`cat-surf` package) exposing libCAT to Python
```

## Python bindings (`cat-surf`)

`cat_surface_cython/` builds the `cat-surf` PyPI package. Keep three layers consistent:

- **Low-level array API** (`cat_surf.<fn>`): numpy in/out, one function per algorithm.
- **File-based CLI mirror** (`cat_surf.cli.<fn>`): one function per `CAT_<Tool>` binary,
  same positional order/defaults; reads files → calls the array API → writes files.
- **Downstream callers**: T1Prep's `surface_estimation.py` and the Nipype
  `nipype.interfaces.t1prep.cat_surf` interfaces call `cat_surf.cli.*`.

Spherical registration is Spherical Demons:

| Algorithm | Binary | Array API | CLI mirror |
| --- | --- | --- | --- |
| Spherical Demons | `CAT_SurfSphericalDemon` | `cat_surf.spherical_demon` | `cat_surf.cli.surf_spherical_demon` |

The DARTEL back-end was deprecated: `CAT_SurfWarp`, `CAT_SurfApplyWarp`,
`CAT_SurfApplyWarpValues`, `CAT_SurfWarpDartel.[ch]` and the sphere solver
(`diffeosphere.c`, `optimizersphere.c`) now live in `deprecated/`, and
`cat_surf.surf_warp` / `cat_surf.cli.surf_warp` are gone. Nothing of DARTEL is left in
`3rdparty/`: the sphere sample points Spherical Demons took from `init_dartel_poly()` are
made in `Lib/CAT_WarpDemons.c` (`struct sphere_steps`).

Defaults live in the C source of truth (`Include/CAT_WarpDemons.h` +
`CAT_WarpDemonsDefaults`); the Cython signature/docstring and the docs must match it.

For PBT, `cat_surf.cli.vol_thickness_pbt` reproduces `CAT_VolThicknessPbt` bit for bit: it
applies the blood-vessel correction first (`blood_vessel_correction=False` is `-no-bvc`). The
array API `cat_surf.vol_thickness_pbt` does **not**: a caller that corrects the label map
itself would apply it twice. Every other PBT keyword,
`oriented_filter` included, is a sentinel that keeps the `CAT_PbtOptionsInit()` default.

LAS and the partition have both layers: `cat_surf.vol_las`, `vol_las_simple`,
`vol_las_defaults`, `vol_las_atlas_to_image`, `vol_partition`, `vol_partition_defaults`,
`vol_partition_roles_aseg` / `_nmm`, `vol_partition_atlas_to_image`,
`vol_partition_resample`, and the mirrors `cat_surf.cli.vol_las` / `cli.vol_partition`.
Every option keyword is `None` for the default of `CAT_LasOptionsInit()` /
`CAT_PartitionOptionsInit()`. **The two mirrors read and write through libCAT's own NIfTI
functions, not nibabel**, so the files they write are those of the binaries byte for byte
(24 files per subject on IXI199 and HR075, ten command variants; 24 files of twelve variants
again after the audit below) and CI, which has numpy only, can test them -- against the
array API: CI keeps no byte comparison with the binaries, that is a local check. What the
tools check on files the mirrors check through the same functions of `Lib/CAT_SegmentIO.c`
(`_NiftiHeader`: same grid, voxel size, derived header, output names before the work, and
`CAT_SegmentIOWriteLattice()` for the header of a `-vox` map). Still duplicated from
`Progs/`, because the library does not hold it: the CLI-only defaults `-lasstr` 1.0 and
`-border` 3.0, the class maps `-simple` makes from a rounded label map or `-prob`, and the
order of reading, checking and writing. Two known differences: an input name must be the
file itself (the binaries also find `t1.nii` for `t1`), and what the library prints with
`verbose` goes to the C `stdout`, which `contextlib.redirect_stdout` does not capture. The
smoke test reads the option tables of `Progs/CAT_VolLas.c` and `Progs/CAT_VolPartition.c`,
so a new option of either tool fails it until the mirror has it. `cli.vol_unified_seg` and
`cli.vol_shoot` go through the same functions. Up to cat-surf 1.2.12 they used nibabel, took a
flipped mask or map, and `params_file` was another JSON than that of `-params` (classes counted
from 0, other keys). `cat_surf.__all__` has to hold every public name of the extension modules;
the smoke test compares them. `CAT_VolSegment` has the array
function alone, `cat_surf.vol_segment`, which returns the report of the tool as `info`;
`CAT_SegmentAmap()` is `vol_segment_amap` and `CAT_VolSkullstrip` is `vol_brainnet_strip`. The
`-las` options of `CAT_VolUnifiedSeg` have no binding.

The surface chain has both layers too (`cat_surf/_chain.pyx`): `cat_surf.surf_estimate`,
`surf_estimate_defaults` (`amap=True`: the thickness correction of `-amap`),
`surf_estimate_barrier_reference`, the quality measures
`glued_sulci` and `thickness_shape`, and `cat_surf.cli.surf_estimate`, **which is what T1Prep
calls** -- a change of its keywords, step names or returned dict breaks T1Prep. `step(name,
seconds)` is called at the begin (`seconds` None) and the end of every step; an exception it
raises stops the chain and is passed on. A step that fails raises `SurfEstimateError` with
`step` and `result`, what was complete before it; the mirror and the binary write those files
and remove the ones of an earlier run that were not made again.

`cat_surf/_*.c` are Cython build artifacts, gitignored and regenerated from the `.pyx` at
build time — never commit them. Building needs Cython (`pip install cython`, or just build
through pip, which installs it from `build-system.requires`).

## The sulcal barrier in PBT (`-sulcal-barrier`)

The defaults in `CAT_PbtOptionsInit()` are the values tuned on real data and both front-ends
defer to them: `n_avgs` 5, `n_median_filter` 0, `median_subsample` 2, `sulcal_width` 5.0,
`barrier_gmtfactor` 1.5, `barrier_q` 0.7. `sulcal_barrier` itself defaults to **off**, as
`CAT_PpmSulciOpts::strength` does, so the correction stays out of the way until asked for.
`correct_thickness` is deliberately left at its old default: it compensates the border shift
of whichever segmentation produced the label map, so it is a per-pipeline value (+0.25 for
AMAP, -0.05 otherwise in the surface chain) that no single library default can express.


The buried sulcus is created in the **distance map**, not at marching cubes. Where the
classifier lost the CSF in a sulcus there is no boundary for the CSF distance to stop at,
so the front from one bank runs through the fused grey matter into the other; GMT follows
it and the PPM never drops below the isovalue.

`CAT_VolSulcalMedialSet()` recovers the midline the front should have stopped at **from
geometry alone** — it is where the fronts from the two banks collide, detected as
`||grad dist_WM|| <= q`. No intensity image, no sheetness, no per-subject threshold. Gyral
crowns cannot false-positive, and that is structural rather than a guard: a front leaving a
blade has nothing to collide with, because outside the crown is CSF and not more cortex.

Two properties make it safe to leave on, and both are asserted in the tests:

- **Applied as a minimum.** Where CSF *was* segmented it is nearer than the midline, so the
  result is bit-identical to not running it. A correctly segmented sulcus also produces no
  collisions at all, because the CSF splits the band.
- **One-sided.** The distance can only shrink, so an overestimated thickness can be fixed
  but a correct one can never be inflated.

It gates the projection too — capping the distance alone is not enough, because
`projection_based_thickness()` would hand the thickness straight across the fused banks
again. The medial voxels are marked CSF in the scratch copy the projection reads, never in
the segmentation.

Measured on a fused-bank phantom against the same phantom correctly segmented (banks of 3.0 mm,
GMT 3.19 mm with the `correct_thickness` of 0.25, surfaces at x = 25.9 / 37.1): fusing gives GMT
4.19 and surfaces at 26.9 / 36.1; the barrier restores GMT and surfaces exactly. (With the ORNLM
filter in the projection the segmented banks had 2.19 mm.) `barrier_q` is flat between 0.5 and
0.9 and only fails at 0.4 and below; `barrier_halfwidth` does not move the surface at all and trades against
thickness accuracy only. That insensitivity is the point — it is what the pre-PBT repair
could not deliver.

### Why there is no gyral dual

The mirror construction — fronts inward from the pial boundary, bounding `dist_WM` — detects
lost blades correctly on phantoms but **must not be used**, and the asymmetry is structural,
not a tuning problem. `PPM = (GMT - dist_WM)/GMT` has `dist_WM` in the *numerator*, so a
false collision does not perturb the thickness, it flips the voxel to WM-like (PPM -> 1).
On real data that produces stripes of spurious white matter inside the cortex — breaks in
the surface — while also shrinking `sum_dist` and so the thickness. `dist_CSF` enters only
through GMT, a far gentler dependence, which is why the sulcal direction is usable and the
gyral one is not. It was implemented, tested on real data, and removed.

### `barrier_gmtfactor` — the gate follows the cortex

The collision test alone is far too permissive on real data. Measured on an ADNI subject
(`lh.seg`, 0.5 mm), with the thickness gate disabled it caps **20.5% of the cortex** at
`q = 0.8` and drops the mean thickness from 2.31 mm to 1.81 mm — the surface-sampled result
was 1.44 mm against ~2.0 mm for FreeSurfer 8, CAT12 and T1Prep. It was truncating the whole
distribution, not fixing sulci.

The discriminator is that **a glued sulcus does not merely look thick, it looks like two
cortices back to back** — 5-6 mm where 2-3 mm is normal. Gating on the implied thickness at
the voxel, `dist_WM + dist_CSF`, separates the two populations; gating on the CSF distance
alone (`barrier_dmin`) does not, because plenty of ordinary voxels sit far from CSF simply
by being near the white matter.

| gate | capped | mean GMT | p95 |
| --- | --- | --- | --- |
| off | 20.5% | 1.814 | 2.122 |
| 4 mm | 5.7% | 2.242 | 3.115 |
| 5 mm | 2.4% | 2.277 | 3.213 |
| 6 mm | 1.0% | 2.290 | 3.234 |
| *no barrier at all* | — | 2.311 | 3.246 |

**The threshold is derived from the data, not fixed.** A glued sulcus is two cortices back to
back, so the gate belongs at a multiple of *this brain's* thickness — `barrier_gmtfactor`,
default 1.5 — rather than at a millimetre value that is only right for the cortex it was
tuned on. The proxy is `dist_WM + dist_CSF` in the GM band: for a band of locally constant thickness
those are complementary and sum to it exactly. It is summarised by the **mean of the values
below `barrier_gmtpct` (default p90)**, not by a median — the glued sulci the gate exists to
find sit in that upper tail, and a median only limits their influence, it still sits inside a
distribution they have skewed. Measured against the GMT finally reported, on four hemispheres
from two datasets, the ratio spans 0.087 for the trimmed mean against 0.102 for the median,
so a factor calibrated against it transfers better between subjects. On the ADNI subject it derives 2.72 mm -> 5.45 mm;
on a deliberately thinned copy of the same brain, 2.48 mm -> 4.96 mm, with the capped
fraction holding at 1.6-1.9% either way.

The one assumption is that glued sulci are a **minority** — true on a brain, where the
capped fraction is under 2%, but false on a phantom built entirely out of fused banks, where
the median measures the fusion itself and the derived gate comes out too loose. Pin
`-barrier-gmtmax` in that case.

A second caveat: that median is the *pre-projection* proxy and runs about 15% high
against the GMT finally reported (2.72 vs 2.36 mm here), so a factor of 2.0 is nearer 2.3x
the reported thickness. `-verbose` prints the value actually in use. `-barrier-gmtmax`
overrides it with an absolute millimetre value.

With the gate the parameters stop mattering, which was the whole point. Across
`q` in 0.6-0.9 and `barrier_tmin` in 0.4-0.8 the mean spans 2.252-2.293 mm — a spread of
0.04 mm, against 0.34 mm without it. `-verbose` reports the capped percentage: a few percent
is glued sulci being fixed, anything approaching double digits means the gate is too loose.

**The gate does not remove the parameter dependence -- it moves it into the factor.**
Measured on 5 subjects (T1Prep settings), the mean GM-band correction runs 0.215 / 0.151 /
0.117 / 0.094 mm at `barrier_gmtfactor` 1.3 / 1.5 / 1.7 / 2.0 and never levels off: about
0.027 mm per 10% change of the gate. No per-voxel or per-patch quantity separates fused from
normal cortex either (implied thickness, CSF distance and CSF/WM ratio at the medial voxels,
patch medians -- all unimodal). A stricter `q` cannot replace the gate: at `q = 0.2` without
it, 27-47% of the band is still capped, because `min(dist_CSF, dist_medial)` turns every
medial voxel into CSF for everything around it.

**Choosing the factor against the pial-white distance.** The surface chain, and so T1Prep, uses
1.2, or 1.5 for a label map that AMAP refined (see *The level after the change*); the library
default is 1.5, and T1Prep used 1.3 when this was measured. Scored against Tfs on 8 hemispheres
(precision: share of the removed thickness lying where the unbarriered PBT exceeds Tfs by more
than 0.5 mm; recall: share of an excess > 1 mm that is removed), 1.3 has the same precision as
1.5 (45-47% vs 45-46%), better recall (48-49% vs 35-38%) and puts the mean PBT within 0.02-0.03
mm of the mean Tfs (1.5: 0.04-0.05; no barrier: 0.13-0.14). Tfs is not independent of PBT -- the
pial search starts at central + half the PBT thickness -- so this was checked against two
references, surfaces built from gate-1.3 PBT (0.7.4) and from gate-1.5 PBT (0.7.1); the ranking
is the same. Tfs is not ground truth either.

Lower factors do not improve on it (shared reference, same 8 hemispheres, precision / recall /
thickness removed where Tfs agrees / mean PBT - mean Tfs):

| factor | correction | capped | PPM pushed below 0.5 per 1000 | prec. | recall | removed @ agree | PBT - Tfs |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1.3 | 0.162 | 16% | 23 | 45-47% | 48-49% | 0.063 | +0.02/+0.03 |
| 1.2 | 0.198 | 20% | 28 | 43-46% | 55-56% | 0.074 | -0.01/+0.01 |
| 1.1 | 0.250 | 24% | 36 | 41-43% | 62-63% | 0.094 | -0.04/-0.03 |
| 1.0 | 0.319 | 27% | 47 | 39-41% | 70-71% | 0.127 | -0.09/-0.08 |
| 0.9 | 0.407 | 31% | 60 | 37-38% | 78-79% | 0.178 | -0.17/-0.15 |

Precision falls with every step and the false correction accelerates below 1.2, where the mean
also drops under Tfs (which itself runs short through shortcuts). 1.2 matches the Tfs mean best.

Through the full T1Prep surface pipeline (19 subjects, both hemispheres), 1.2 against 1.3 lowers
the mean PBT by 0.023 mm and the final thickness by 0.022 mm while Tfs moves only 0.009 mm, cuts
the vertices above 1.6x the median by 42% (0.93% -> 0.54%; BUSS02 rh 4.4% -> 2.2%) and the upper
thickness skewness by 0.11. The surfaces barely move (mean 0.043 mm, 0.58% of the vertices by
> 0.5 mm) and their quality does not change systematically: the glued fraction goes down in 20
and up in 18 hemispheres (it reacts strongly and in both directions to small changes), and one
Euler defect at 1.2 (002 rh) stands against one intersecting central surface at 1.3.

### Shared reference for both hemispheres (`barrier_gmtref`)

The reference estimate differs by up to 10% between the hemispheres of a subject (mean 4.2%
over 19 subjects), and the difference follows the amount of fusion, not the thickness: a
hemisphere with more fused sulci gets a *looser* gate and still *more* correction (r = 0.85
between gate and capped fraction). `CAT_VolPbtBarrierReference()` (`-barrier-ref-only`,
`cat_surf.vol_pbt_barrier_reference`) returns the reference a full run would derive -- same
preprocessing, bit-identical -- in ~13 s on real data before the speed-ups under
*Performance* (6.6 -> 3.1 s on the phantom there), and `barrier_gmtref` (`-barrier-gmtref`)
hands it back. The benefit is small and is about applying one criterion to both sides rather than about
the mean: at factor 1.3 on all 19 subjects the mean thickness is unchanged, a hemisphere's
band mean moves by 0.007 mm on average (at most 0.019 mm), and the mean |lh-rh| drops from
0.080 to 0.069 mm (smaller in 15/19; up to 0.04 mm where the references differ by 7-9%).
That matters for asymmetry analyses, where effects are of the same size. T1Prep does this by
default in the simplest way: each hemisphere process estimates both references itself (~20 s
extra before the speed-ups, about half that now) and passes the mean -- the estimate is deterministic, so both arrive at the same value
without any coordination -- and writes the references into its QA sidecar for the report
(`barrier_ref_lh/rh/shared`).

The reference was not what changed between T1Prep 0.7.1 and 0.7.3 (improved ventricle
filling): gate and correction moved by at most 0.7% and 0.011 mm. The hemisphere asymmetries
that appeared there came from `CAT_SurfCorrectThicknessFolding` -- see below.

### PBT is deterministic now

`projection_based_thickness()` used to vary between calls on the same input, by up to 1 mm
per voxel on the fused-bank phantom (most visible with the barrier on), for two reasons:
`pmax()` read a 15th neighbour past the end of its 14-element stack arrays, and `ornlm()`
added the contributions of neighbouring thread slabs to their shared slice in
timing-dependent order -- float sums depend on it, and the projection amplifies 1e-7 into
tenths of a millimetre. The slabs now run in two passes (even, then odd), which never share
a slice, so no lock is needed either. On real data this moves single voxels by up to 0.57 mm
and the mean by 1e-4 mm; the runtime is unchanged.

The CLI also ignored the library's `n_avgs` unless `-n-avgs` was given: it clamped the unset
sentinel to 1, and halved an explicit value twice under `-fast`. Results from
`CAT_VolThicknessPbt` without `-n-avgs` before this fix used a single distance level (the
reference on ADHD200 lh: 4.93 mm with one level, 4.85 mm with the default five).

### The box around the hemisphere does not matter any more

One voxel of background (label 1) on both sides of an axis used to move the mean GMT of the band
(label 1.5-2.5) by up to 0.14 mm (0.27 mm in the infant), in either direction and differently for the
hemispheres of a brain, so it entered lh-rh differences too. A label map that differs in a few voxels
at the edge of the brain moves the box in the same way: **every comparison of single hemispheres made
before this carries it.** 0.5 mm maps of 19 scans, 38 hemispheres, `CAT_VolThicknessPbt` with its
defaults:

| | mean shift, padded in x / y / z | largest | scans below 0.005 mm in x, y and z |
| --- | --- | --- | --- |
| classic `ornlm()` before the projection | 0.046 / 0.051 / 0.015 mm | 0.274 mm | 0 of 19 |
| no filter, no thickness taken from CSF | 0.001 / 0.001 / 0.001 mm | 0.008 mm | 17 of 19 |
| **and label 0 taken as CSF (now)** | 0.001 / 0.001 / 0.001 mm | 0.004 mm | 19 of 19 |

`projection_based_thickness()` replaced its rounded labels by the minimum of themselves and an
ORNLM-filtered copy. What that did, on labels of exactly 1, 2 and 3:

- **It took all CSF voxels just below 1**, wherever the filter's grid sat, through its Rician term.
  `pmax()` reads a neighbour only from 1.0 up, so CSF voxels handed on nothing. That is the part worth
  keeping -- the WM distance of a CSF voxel reaches past the GM/CSF border -- and it is a condition in
  `pmax()` now (`SEG > CSF`). Without filter and condition the GMT of IXI199 rh is 0.15 mm higher.
- **It gave grey matter four values 1e-7 apart**, and `pmax()` compares the labels of neighbours: in
  13% of the pairs of grey matter voxels rounding decided whether a thickness was handed on. The
  blocks of the filter sit on every second voxel, so the raw thickness had a pattern of two voxels:
  2.61 mm where x and y are even, 2.13 mm where both are odd (IXI199 rh; 2.80 mm everywhere now).
- **The subsampled median turned the pattern into a shift of the mean.** It reads every fourth voxel
  where the extent of the volume can be divided by four -- even positions only, the high ones -- and
  voxels of all positions where it cannot. Padding by 1 + 1 switches between the two, 2 + 2 or 1 + 3
  does not. The extent before the padding predicts the direction of the shift in x and y in 66 of 76
  cases.

What was left in z (HR075 lh 0.007, BUSS02 lh 0.008 mm) came from the orientation field: its noise
scale is half the largest Hessian norm of the volume, and the edge between label 0 outside of the
brain mask and the padded label 1 counts as well. Labels below CSF are now taken as CSF
(`estimate_distances()`), which moves the mean by less than 0.001 mm otherwise.

**The old filter also cost accuracy**, which nobody saw because `correct_thickness` was tuned on top:
two banks of exactly 3.0 mm with a sulcus between them came out 1.0 mm too thin (0.5 to 1.0 mm,
differently in the two banks), a shell of 2 to 4 mm by 0.10 to 0.16 mm, growing with the thickness.
Now the banks are 0.06 mm too thin and the shells a constant 0.08 to 0.09 mm (`correct_thickness` 0;
with label noise of SD 0.2 0.11 to 0.16 mm, before 0.13 to 0.24 mm). `tests/test_pbt.c` asserts the
padding, that label 0 and label 1 outside give the same result, and the shell; the binding's smoke
test the banks. `CAT_VolLayerSmooth` uses the same projection and changes with it.
Without the filter `CAT_VolThicknessPbt` needs 22% less CPU time (HR075 lh 21.1 -> 16.2 s, 11.5 ->
10.2 s elapsed, MacBook Air M5).

### The level after the change: `correct_thickness` and the gate

**For AMAP the offset is +0.25 since the version after cat-surf 1.2.7**
(`CAT_SURFEST_CORRECT_THICKNESS_AMAP`: `CAT_SurfEstimate -amap`, the mirror's `amap=True`, and so
T1Prep's `--amap`, which gets 0.25 mm thicker with that cat-surf whatever its own version). The
other two defaults the numbers below speak for, +0.05 for the other label maps and 0.08 in the
library, are unchanged. `scripts/CAT_Preprocess` with AMAP (its default now) against the same
script without it, final thickness at the vertices of the reference, IXI199, HR075, 002 and
ADNI_014 -- four of the nine scans the offset was read from, so no independent test:

| | CAT26: bias / MAE / r | FreeSurfer 8: bias / MAE / r |
| --- | --- | --- |
| no AMAP, -0.05 | -0.151 / 0.267 / 0.821 | -0.102 / 0.423 / 0.596 |
| **AMAP, +0.25** | -0.129 / 0.222 / 0.817 | -0.071 / 0.402 / 0.604 |
| AMAP, 0 as before (computed) | -0.379 / 0.395 / 0.817 | -0.321 / 0.467 / 0.604 |

The MAE falls on 4 of 4 against CAT26 and on 3 of 4 against FreeSurfer (ADNI_014 0.426 -> 0.427).
What AMAP costs there: 5 to 60 ml of grey matter go to CSF and white matter (002: 632 -> 572 ml),
and on 002 the glued fraction rises from 0.5 / 0.8% to 1.3 / 1.2% (unchanged on the other three).

**What the new filter did to the level.** Through the surface chain the final thickness rises by
0.055 mm on average (0.03 to 0.05 mm with AMAP), about half of what the raw GMT gains. Old filter ->
now, `~/Dropbox/T1` without ADHD200 and BUSS02, both hemispheres, at the offsets then in use:

| label map (offset then in use) | reference (scans) | bias (mm) | MAE | r, vertices | lowest MAE at | no bias at |
| --- | --- | --- | --- | --- | --- | --- |
| unified segmentation (-0.05) | CAT26 (17) | -0.225 -> -0.170 | 0.344 -> 0.324 | 0.748 -> 0.751 | +0.10: 0.291 | +0.12 |
| | FreeSurfer 8 (9) | -0.151 -> -0.096 | 0.451 -> 0.443 | 0.546 -> 0.553 | 0 to +0.05: 0.439 | +0.05 |
| T1Prep's networks (-0.05) | CAT26 (9) | -0.174 -> -0.125 | 0.357 -> 0.347 | 0.738 -> 0.739 | +0.10: 0.321 | +0.08 |
| | FreeSurfer 8 (9) | -0.144 -> -0.096 | 0.446 -> 0.441 | 0.566 -> 0.571 | +0.05: 0.436 | +0.05 |
| T1Prep `--amap` (0.0) | CAT26 (9) | -0.284 -> -0.241 | 0.369 -> 0.344 | 0.721 -> 0.728 | +0.20: 0.283 | +0.24 |
| | FreeSurfer 8 (9) | -0.234 -> -0.192 | 0.459 -> 0.446 | 0.542 -> 0.551 | +0.15: 0.426 | +0.19 |
| `CAT_VolSegment -amap` (0.0) | CAT26 (9) | -0.381 -> -0.351 | 0.426 -> 0.402 | 0.766 -> 0.766 | +0.30: 0.253 | +0.35 |
| | FreeSurfer 8 (9) | -0.336 -> -0.307 | 0.489 -> 0.476 | 0.574 -> 0.574 | +0.25: 0.417 | +0.31 |

- **What is gained is the independence of the box, not agreement with the references.** With the
  offset that suits each filter best, the MAE is the same within 0.01 mm in every row, and r rises by
  at most 0.01. yv98 loses in the regions against CAT26 (r 0.59 -> 0.45) and gains at the vertices
  against FreeSurfer (0.50 -> 0.54).
- The standard error of the offset without bias is 0.03 to 0.09 mm. **+0.05 suits the unified
  segmentation and the networks alike, +0.25 both kinds of AMAP** (within 0.008 mm of the lowest MAE
  of each). On all 17 scans the networks have a bias of -0.171 mm against CAT26 with the new filter,
  no bias at +0.12 and the lowest MAE at +0.15. The phantom, whose thickness is known, says +0.08. A
  run with +0.05 instead of -0.05 (9 scans) shifts the final thickness by 0.100 mm: the offset acts as
  computed.
- **The library default of 0.25 was never tuned**: it is the "0.5 voxel" of the first version in mm
  (a550b0e). Without the barrier, on the unified label maps, it is 0.31 / 0.39 mm above CAT26 /
  FreeSurfer (old filter 0.25 / 0.32). It only reaches callers of `CAT_VolThicknessPbt` and
  `cat_surf.vol_thickness_pbt` that give no offset: the chain has its own, and cat12 passes
  `-correct-thickness 0` and adds 0.25 - 0.35 x voxel size itself (`cat_surf_createCS2.m`, `CS4`).
  cat12's own correction was made for the old filter, so new binaries there raise its thickness.
- **ADHD200** (CAT26): bias -0.278 -> -0.234, MAE 0.472 -> 0.457, lh-rh -0.048 -> -0.002 (reference
  -0.036). **BUSS02**, the infant: +0.102 -> +0.240, 0.426 -> 0.460, -0.167 -> -0.016 (-0.064).
- The difference lh - rh follows CAT26's better (r 0.84 -> 0.89 over 17 scans, most of it one scan,
  Aarhus: -0.039 -> +0.035 mm, CAT26 +0.050) and FreeSurfer's as before (0.90).

**The gate factor stays at 1.2 in the chain for label maps without AMAP.** Unified label maps, new
filter, 9 scans, MAE with the offset that suits each factor best:

| `barrier_gmtfactor` | 1.0 | **1.2** | 1.35 | 1.5 |
| --- | --- | --- | --- | --- |
| MAE, CAT26 / FreeSurfer 8 | 0.297 / 0.442 | **0.288 / 0.439** | 0.289 / 0.441 | 0.293 / 0.445 |
| r, vertices | 0.705 / 0.516 | 0.748 / 0.553 | 0.762 / 0.563 | 0.768 / 0.564 |
| vertices above 1.6x the median | 0.09% | 0.08% | 0.48% | 1.40% |

r prefers a looser gate, the MAE and the upper tail a tighter one. Of the library default of 1.5 that
says it is on the loose side.

**For a label map that AMAP refined it is 1.5** (`CAT_SURFEST_BARRIER_GMTFACTOR_AMAP`:
`CAT_SurfEstimate -amap`, the mirror's `amap=True`, and so T1Prep's `--amap`; option
`barrier_gmtfactor` of the chain). AMAP opens the sulci the gate is meant to find, so at 1.2 it mostly
cuts into cortex that is thick, the temporal lobe above all. Label maps of `CAT_VolSegment -amap`, offset
0.25, the whole surface chain without the sphere, final thickness at the vertices of the reference:

| 8 scans (FreeSurfer 8: 7) | 1.2 | **1.5** |
| --- | --- | --- |
| CAT26: bias / MAE / r | -0.069 / 0.255 / 0.775 | -0.022 / 0.241 / 0.809 |
| FreeSurfer 8: bias / MAE / r | -0.025 / 0.408 / 0.598 | +0.013 / 0.403 / 0.619 |
| glued fraction | 1.10% | 0.95% |
| vertices above 1.6x the median (CAT26 0.64%, FreeSurfer 2.8%) | 0.01% | 0.29% |

r rises in 7 of 8 scans against CAT26 and in 7 of 7 against FreeSurfer. The MAE falls in 6 of 8 and
in 5 of 7 (worse: yv98 0.258 -> 0.273 and Schneider sub-03 0.293 -> 0.296 against CAT26, sub-03
0.410 -> 0.418 against FreeSurfer; sii39 is the same there). The temporal lobe of Schneider sub-02
goes from -0.39 to -0.27 mm. In the PBT maps 1.35 lies in between. A gate that follows the regional
thickness (`-barrier-local 30`) gains nothing over the global one: in the PBT map r is 0.839 / 0.664 at
1.35 with it and 0.831 / 0.663 at 1.5 without.

### What does not work

Three things that do **not** work, all measured rather than assumed:

- **Smoothing the arrival time before differentiating.** Intuition says a derivative operator
  wants a smoothed input; in fact flattening the field lowers `||grad T||` everywhere and
  makes the false-positive rate *worse* (13.8% -> 19.8% at `q = 0.6`).
- **Raising `q` towards 1.** `||grad T|| = 1` is the regular value of an uncollided front, so
  `q = 1` admits everything: on an all-healthy phantom it caps 56448 voxels and costs
  0.57 mm of mean thickness, where 0.4-0.8 cap none at all.
- **Keeping only collisions with a label dip.** Across the ridge of `dist_WM` about 40% of the
  medial voxels show a dip of >= 0.1 in the label map (19% on the ADHD200 motion scan), the
  rest none -- two populations, but the dipping one has no gap to cut at. As the only gate it
  over-corrects: 0.39 mm mean correction at a dip of 0.1, 30% of the band capped, the mean PBT
  0.20 mm *below* Tfs and 0.29 mm removed where Tfs and the unbarriered PBT agree; the result
  still moves 0.43 -> 0.22 mm over dips of 0.05-0.3. Combined with the thickness gate it halves
  the correction without raising its precision (45% vs 47%). Dips of 0.1-0.3 are within the
  label noise of grey matter (p10-p90 1.85-2.20), so a dip does not prove a lost sulcus -- the
  information that makes the pial profile search useful is not available at the collision.

## Folding correction (`CAT_SurfCorrectThicknessFolding`)

The correction is applied where the smoothed mean curvature is positive. With the
outward-oriented surfaces CAT writes, that is **convex (gyral)** cortex -- the opposite of
FreeSurfer's `?h.curv` sign: on real central surfaces the mean curvature averages -0.12 in the
deepest quarter of the sulcal depth and +0.14 in the shallowest.

The sign used to be taken after the curvature was centred on its mean. A few hundred
degenerate vertices of the averaged central surface reach |H| ~ 1e4 against a p1-p99 range of
-0.9 to 0.3, so the mean -- and with it the selection -- jumped between hemispheres and
between versions: 0.1% of the vertices were corrected in one hemisphere, 99.6% in another.
That, not the sulcal barrier, is what made ADHD200 rh, BUSS02 rh, OASIS rh, HR075 lh and
yv98 lh change between T1Prep 0.7.1 and 0.7.3 (the PBT maps themselves agree to 0.015 mm).
With the sign taken before centring, 50-53% of every hemisphere is corrected, the
0.7.1 -> 0.7.3 change drops from 0.135 to 0.015 mm (max) and the lh-rh difference of the
correction from 0.144 to 0.043 mm (max).

**The shape index is the only regressor**, linear and squared. The Gaussian curvature,
curvedness and mean curvature of the paper were in the design as well, and the same degenerate
vertices then set the strength of the correction. A central surface has 0 to 1700 vertices with an
edge of 0.01-0.15 mm (0.57 mm elsewhere), where |k| reaches 1e2 to 1e5 per mm (p99.9 of a clean
mesh: 3), and the nine vertices of the highest leverage held 0.5 to 2.5 of the 9 degrees of
freedom. ADNI_AD lh with and without the dura rule: SD of the correction 0.051 / 0.091 mm; with
the 100 vertices of the largest curvature out of the fit 0.099 / 0.107, with 1000 0.120 / 0.119.
Such vertices damp the correction, by an amount that depends on the mesh and not on the brain.
16 scans with and without that rule (32 pairs), then the 19 scans of T1Prep 0.9.8, which had no
part in the choice, with their vertices moved by 0.01 mm:

| | all four measures | curvature capped at 2 per mm | **shape index** |
| --- | --- | --- | --- |
| pairs: SD of the change, mean / max | 0.026 / 0.068 mm | 0.033 / 0.075 | **0.015 / 0.035** |
| ... vertices changed by > 0.1 mm, mean / max | 1.6 / 13.4% | 2.3 / 11.5% | **0.6 / 2.1%** |
| moved by 0.01 mm: SD, mean / max | 0.026 / 0.075 mm | | **0.004 / 0.016** |
| CAT26 (16 scans): MAE / r | 0.308 / 0.788 | 0.313 / 0.783 | **0.305 / 0.791** |
| FreeSurfer 8 (8 scans): MAE / r | 0.415 / 0.602 | 0.420 / 0.592 | **0.414 / 0.605** |
| SD of the correction | 0.099 mm | 0.119 | 0.085 |

- **The gain is stability, not accuracy.** Scaled to the same SD all three have the same MAE within
  0.001 mm. Without any correction the agreement is better than with each of them (CAT26 0.303 /
  0.801, FreeSurfer 0.406 / 0.632), although CAT26 applies the same correction itself: neither
  reference can say how strong it should be.
- Within convex cortex it removes less of what the folding explains: R2 of all four measures 4.7%
  before, 4.1% after, 3.3% with the old regressors, 1.6% with capped ones. The gap between convex
  and concave cortex closes alike (0.21 mm -> 0.10 / 0.09 / 0.09).
- Capping or winsorizing removes the jumps of the strength but makes the correction stronger and
  noisier. Bounded versions of the other measures (arctan, log) add noise and no agreement.
- Results shift by 0.002 mm in the mean of a hemisphere (at most 0.007). The median hemisphere has
  0.1-0.3% of its vertices changed by > 0.1 mm, clean meshes up to 18% (the infant 26%): there all
  columns had been active.
- What is left of the change between two runs is the PBT thickness (sii39: 11.3% > 0.1 mm, PBT
  11.8%).

A flat patch gave NaN for the whole hemisphere (shape index 0/0); it counts as 0 now.
`tests/test_folding.c` has both cases, collapsed triangles and a flat patch.

`pinv()` also left the part of `S` outside the leading rank block uninitialized, which only
matters for rank-deficient designs (`tests/test_folding.c`).

## Topology correction (`CAT_VolMarchingCubes`)

Three mechanisms decide whether a topological defect is opened or closed, and two
of them used to ignore anatomy entirely.

**The morphological step was the expensive one.** Before genus0 the binary volume is
opened or closed globally by `dist_morph`, and that distance used to be chosen by the
number of voxels *genus0* changed afterwards -- its own cost was never counted.
Measured on three hemispheres: it picked a 1.5 mm closing that changes 95448 voxels
(3.3% of the foreground, 94% of them inside sulcal sheets, i.e. every sulcus narrower
than 3 mm bridged) to save genus0 the 9 voxels it would otherwise have changed; on
another hemisphere a 1.0 mm opening, 16703 voxels, 89% on gyral ridges. The search now
counts the morphology's own voxels too, which picks `dist = 0` on all three, and Euler 2
is still reached in one or two iterations -- ADNI_014 lh gains 5.8% of surface area
(901 -> 954 cm2) that the opening had eaten.

**The filling pass used to count as zero -- and that switched the pre-cut off.** After the first
genus0 call, `vol_uint16` (which `g0->input` points to) was overwritten with the output *before*
the changes were summed, so the difference was always zero: the voxels the filling pass adds
never entered the search's cost, `best_change_values` or `vol_changed`. Since
`best_change_values > 0` gates both the `-topo-sheet` pre-cut and the genus0 pair in the main
loop, a hemisphere whose defects filling alone resolves reported no change at all: no pre-cut,
no median over the corrected areas, and the main loop reused the search's genus0 output. The
changes are now summed before the copy. On the phantom under *Performance*, at the T1Prep
settings: 0 -> 286 voxels changed (281 filled), the pre-cut now runs and cuts all 16 contested
regions, and the surface changes (267004 -> 270134 vertices). Where the cut pass had work
anyway -- a configuration with 166 changed voxels -- the surface is identical; only the count
(-> 380) and the change map differ. Every measurement in this section predates the fix, so the
pre-cut in it only acted on hemispheres where the cut pass or the morphology had work; the 16
bit-identical hemispheres below are at least partly the fill-only ones it skipped. They need to
be re-run. The search itself should still pick `dist = 0`: the fills are tens to hundreds of
voxels against thousands to tens of thousands for any opening or closing.

**Filling is the safer default, and the order enforces it.** The pair of genus0 calls
resolves a defect by filling it if the first (filling, 6-connected) call can, and cuts
only what is left for the second. That asymmetry is deliberate: cutting a defect that sits
in a gyral blade severs the blade, and a severed blade is a hole in the surface, while an
unnecessary fill is a local thickening. `-topo-sheet` (default 0.3, 0 disables) does not
change the order. It runs genus0 twice on the same input to see both resolutions, and
takes away only the defects where filling is the wrong default -- a sulcus whose banks
nearly touch, which the filling closes into a bridge. Those are cut in the volume the pair
is then given; everything else reaches the pair untouched and is filled as before.

**The absolute sheetness of a defect says nothing, and reading it as if it did is what cut
gyri.** Filling adds *background* voxels, which are dark and therefore read as a valley;
cutting removes *foreground* voxels, which are bright and read as a ridge. Measured on four
hemispheres, all 15 contested regions had a negative fill mean (-0.05 to -0.57) and a
positive cut mean (+0.03 to +0.59) -- the sign is a property of the operation, not of the
anatomy. A rule that took the mean over both sets therefore cut 11 of those 15 regions,
i.e. it silently replaced fill-priority with cut-priority. What does carry information is
how strong the structure each action would damage is, so the two means are only ever
compared with each other: cut when the filling would run along a dark sheet of at least
`topo_sheet` **and** cutting damages less (`-mean_fill > mean_cut`). That selects 8 of the
15.

Two more things were measured rather than assumed:

- **Do not undo a decision afterwards.** Reverting genus0's cut only puts the handle back,
  a local closing rarely closes it, and the surface ends at Euler -6 instead of 2.
  Pre-resolving in the *input*, before genus0 runs, avoids that.
- **Do not run the local Euler pass on the result.** It only ever removed voxels, and the
  corner it picks is the one whose probability is closest to the isovalue -- exactly the
  voxels a fill has just added. It is only needed when two genus-0 results are mixed,
  which this no longer does.

**The rough pass before genus0 was removal-only for the same reason**, and there it is not
a mixing artefact but the rule itself: it resolved a 2x2x2 defect by flipping the most
ambiguous *foreground* corner, so a defect in a thin blade was always resolved by severing
the blade -- adding the one ambiguous hole voxel was never even a candidate, although the
apply step has always handled both directions. Both now compete on the same
|prob - thresh|. It fires rarely: over 36 hemispheres the surfaces move 0.002 mm on average
(0.03% of the vertices by more than 0.5 mm), the mean thickness by 0.001 mm and the area by
0.006%, while the glued fraction drops from 0.52% to 0.50% (lower in 10 hemispheres, higher
in 7) and one of the two central surfaces that still had self-intersections comes out clean.

Taking the cut run as the base also applied every removal it had made anywhere, not only
in the contested regions: 002 rh lost 1910 vertices that way on a hemisphere where genus0
found no defect at all.

`-verbose` prints one line per contested defect -- the two means and the decision -- which
is the diagnostic that separates the two failure modes.

At the T1Prep settings (`strength_sulci` 1.0, `sheet_offset` 0.2) the pre-cut lowers the
glued fraction of the marching-cubes surface -- 002 lh 0.37% -> 0.23%, BUSS02 rh 0.55% ->
0.25%, ADNI_014 lh 0.048% -> 0.042% -- and removes the intersections that the touching
banks caused (58 -> 0 and 37 -> 0 pairs), at Euler 2 everywhere. A hemisphere with no
contested defect is bit-identical to plain genus0.

Through the full T1Prep pipeline, on 19 subjects from the same segmentations (36
hemispheres; the 4397 scan is excluded, its GM/WM segmentation fails on huge ventricles):

| | genus0 alone | **pre-cut + symmetric pass** | mean over both sets, cut-priority |
| --- | --- | --- | --- |
| glued fraction | 0.574% | **0.502%** | 0.365% |
| mean thickness | 2.266 | 2.272 | 2.247 |
| area (mm2) | 99961 | 99987 | 99881 |
| white surfaces left with self-intersections | 4 (up to 121 pairs) | **0** | 1 (52) |
| pial | 2 (8, 24) | **0** | 0 |
| central | 1 (2) | 1 (11) | 0 |

Against plain genus0 the glued fraction falls in 17 of the 36 hemispheres and rises in 5,
every white and pial surface comes out clean, and the thickness and area barely move
(+0.006 mm, +0.03%). **16 hemispheres are bit-identical**: the rule only acts where a
defect is genuinely contested. The cut-priority column is the version this replaced -- it
reaches the lowest glued fraction of the three, and has the smallest area and the thinnest
cortex to go with it, which is what severed blades look like in the mean.

## The signed sheetness offset (`CAT_PpmSulciOpts::offset`)

`CAT_VolMarchingCubes` no longer exposes the offset knobs (removed in `7b8abd6`); they are set
through `CAT_PpmSulciOpts` or the `sheet_offset`, `sheet_offset_gyri` and `sulci_skeleton`
keywords of `cat_surf.vol_marching_cubes`. T1Prep up to 0.9.7 passes those keywords, so they must stay
in the Python API. The option names below are the ones used when this was measured.

A global isovalue shift cannot fix glued sulci without breaking thin gyri, because it moves
every voxel the same way regardless of what is there. Measured on an ADNI PPM, lowering the
isovalue by 0.05 produces **88402 downward crossings of 0.5 and zero upward** — every change
opens a sulcus or thins a blade, indiscriminately.

`CAT_SheetnessOpts::signed_response` makes a valley negative and a ridge positive, so adding
the map lowers the PPM along sulci and raises it along blades in one pass. Same subject:

| | down | up |
| --- | --- | --- |
| global isovalue -0.05 | 88402 | **0** |
| global isovalue -0.10 | 170511 | **0** |
| signed offset 0.05 | 5133 | 5141 |
| signed offset 0.10 | 9980 | 10308 |

Balanced, and two orders of magnitude more surgical.

The defaults in `CAT_PpmSulciOptionsInit()` are what both front-ends use unless told
otherwise: `sheet_strength` 1.0, `offset` 0.2, `sigma_factor` 0.75, `cutoff` 0.2,
`sheet_skeleton` off -- the values `CAT_SurfEstimate()` uses for T1Prep. (Before the response was
anchored they were `sheet_strength` 30, `offset` 0.6, `sigma_factor` 0.9, `cutoff` 0.4.)
`sheet_skeleton` off is a deliberate trade against the flank argument below — the unthinned
map does push the flanks the wrong way, but across subjects the stronger correction won.
`strength` itself defaults to **0**, so the correction stays off until it is asked for
(T1Prep uses 1.0); the values above are what it uses once `strength_sulci` is raised.

**The map must be skeletonized before it is used as an offset**, and that is not a
preference. The flanks of a valley curve upward and therefore read as *ridges*, carrying the
opposite sign: on a profile through a one-voxel valley the response runs
`+0.19 +0.29 -0.86 +0.29 +0.19`. Added unthinned, the offset would push the surface the wrong
way immediately beside every structure. Non-maximum suppression along the normal removes the
flanks and leaves the structure's own value untouched; `tests/test_sheetness.c` asserts both
halves of that. Skeletonization is **off** by default (`sulci_skeleton=True` enables it), and
it is a weaker correction at the same offset -- roughly a third of the crossings -- so raise
`offset` by about 3x when comparing against the unthinned field.

Everything internal to the filter stays defined on the magnitude; the sign is applied last,
after the anchor, the gain and the skeleton. Never hand a signed map to the oriented filters
-- they clamp to [0,1] and would silently discard every sulcus.

### The two halves are not symmetric (`offset_gyri`)

One offset scales both halves of the signed map, and that is not what the data wants. Only
the *raising* half can re-glue banks: lowering a valley opens a sulcus, while raising a ridge
protects a thin blade but lifts the sulcal floor beside it at the same time. On real PPMs the
raising half is also the larger one, so the "balanced" offset **adds** tissue on net --
measured at `offset` 0.6:

| subject | down (sulci opened) | up | ratio |
| --- | --- | --- | --- |
| OASIS (2.1 mm cortex) | 87608 | 133322 | 0.66 |
| ADNI 014_S_0328 | 111507 | 172166 | 0.65 |
| IXI199 | 152404 | 157145 | 0.97 |
| Aarhus (3.1 mm cortex) | 260306 | 235039 | 1.11 |

`offset_gyri` scales the raising half alone; negative (the default) means "same as `offset`",
so nothing changes unless it is asked for. Lowering it does **not** reduce the number of sulci
opened -- that count is identical at every value, because the two halves act on disjoint
voxels -- it only removes the inflation. `-verbose` now reports both crossing counts, which is
the diagnostic that shows whether the offset is opening the surface or growing it.

### `sigma_factor` derives a scale that is too coarse

`sigma_factor` ties `sigma_max` to the PPM's own median thickness (0.9x when measured, 0.75x
since `7b8abd6`). The derived value is
the **worst** of the tested range on all four subjects above, and by a wide margin on the two
thin-cortex ones -- it maximizes the raising half without opening more sulci. A single fine
scale (`n_scales = 1`, i.e. `sigma_min` = 0.3 mm alone) is better everywhere:

| subject | derived | `sigma_max` 0.9 | `n_scales` 1 |
| --- | --- | --- | --- |
| OASIS | 0.66 | 0.89 | **1.09** |
| ADNI | 0.65 | 0.84 | **1.20** |
| Aarhus | 1.11 | 1.07 | **1.47** |
| IXI | 0.97 | 1.04 | **1.19** |

On OASIS and ADNI it raises the absolute opening too (87608 -> 102329, 111507 -> 129095). The
reason is in the `-sigma-max` help text: a sulcal CSF sheet at 0.5 mm is one to three voxels,
and 1.9 mm of sigma is about four -- large scales start answering to the cortical ribbon
itself, which is a ridge, not the sulcus. The factor has since been lowered to 0.75, but
`sigma_factor` should still be regarded as unproven rather than tuned.

**`sigma_max` used to be silently ignored.** The derivation runs whenever `sigma_factor > 0`
and overwrote whatever the caller passed, so `-sulci-sigma-max` -- the one knob the docs point
at -- did nothing at all. Setting it explicitly now switches the derivation off unless
`sigma_factor` is passed too. Both front-ends were affected.

## The sheetness family (`Include/CAT_Sheetness.h`)

One shared shape prior feeds four tools, so a change to `Lib/CAT_Sheetness.c` propagates to
all of them — treat them as one unit. It exists because every isotropic regularizer (local
median, Potts MRF, TV) penalizes boundary area and therefore deletes thin structures
whichever side of the label boundary they lie on: the same filter that opens a glued sulcus
closes a cerebellar fissure.

| Consumer | Option |
| --- | --- |
| `CAT_VolSheetness` | the tool itself — writes the response map for tuning |
| `CAT_VolLocalStat` | `-oriented` (with `-stat 7`) |
| `CAT_VolThicknessPbt` | always (`oriented_filter`, on by default; `-oriented-cutoff`) |
| `CAT_VolMarchingCubes` | `-strength-sulci` — on the PPM, no intensity image needed |

**The response is anchored, so thresholds are data-independent.**
`CAT_SheetnessOpts::normalize` (default `CAT_SHEETNESS_NORMALIZE` = 1.0) scales the
response so its p99.9 is 1. The automatic noise scale is half the largest Hessian norm in
the volume, so the raw level depends on whatever the strongest structure in that image is —
which is why fixed thresholds used to need a per-dataset gain of 20 or more before anything
happened. The anchor removes that, and every threshold is now read as a fraction of it:

- `CAT_PpmSulciOpts::thresh` = **0.3**: the effect grows linearly from there to a response of 1.
  At 0.60, where the p99 of the reference response sits (raw 0.20 / p99.9 0.33), it is 43%.
- `CAT_ORIENTED_MEDIAN_CUTOFF` = **0.10**, i.e. preservation from 0.20. Lowered from the
  0.30 that the same derivation gives, because on real data the median needs to protect
  well below the p99 level to be useful.

Scaling is a single positive factor, so ranking, winning scale and the zero set are
untouched and the s = 0 invariant still holds exactly.

**`skeletonize` tightens what the thresholds see.** The plate response is as wide as the
Gaussian that produced it, so a large `sigma_max` locates a structure well but answers
several voxels into the tissue on either side, and the per-voxel gates then correct that
tissue too. Non-maximum suppression along the sheet normal collapses the band onto its
ridge line — one voxel at any scale — leaving the ridge value exactly unchanged. Off by
default; `-skeleton` on `CAT_VolSheetness`, `sulci_skeleton=True` in
`cat_surf.vol_marching_cubes`.
It runs *before* the anchor, so p99.9 is then taken over ridge values.

`sheet_strength` / `gain` survives as a deliberate relative adjustment but should no longer
be needed for calibration. Pass `-normalize 0` to `CAT_VolSheetness` (`sulci_normalize=0`
in `cat_surf.vol_marching_cubes`) to get the raw response back — the one case that needs it is an image
that may contain no sheets at all, where a percentile anchor amplifies noise.

**Invariant:** where the sheetness is zero, every oriented operator must be numerically
identical to the isotropic one it replaces. `tests/test_sheetness.c` asserts this voxel by
voxel — do not break it.

**Two thresholds decide whether any of this is visible**, and both must match the response
the data actually produces — check it with `CAT_VolSheetness` before tuning anything else.

1. `CAT_VolOrientedMedian()` admits a neighbour when `s*(dhat.n)^2 < cutoff`. A
   one-voxel-thick sheet is preserved from `s >= 2*cutoff`, so the cutoff is *half* the
   sheetness at which a thin structure starts being protected. Default
   `CAT_ORIENTED_MEDIAN_CUTOFF = 0.10`; override with `-sheet-cutoff` /
   `-oriented-cutoff`. The `s = 0` invariant holds at every cutoff.
2. The response itself is usually far lower than expected, because the automatic noise
   scale `c` is half the largest Hessian norm in the volume. Raise `-sheet-strength` (a
   gain, `CAT_SheetnessOpts::gain`), lower `-c`, or widen the scale range to bracket the
   voxel size — the scale defaults are tuned for 0.5 mm data.

On a 0.5 mm MPRAGE the dark-sheet response has `p99 = 0.20` and max `0.56`, so the old
cutoff of 0.5 changed 0.000% of brain voxels while 0.10 changes ~2.6%; on the same scan the
repair went from 0.23% to 4.6% of the GM band.



## Pial placement by profile search (`CAT_Surf2PialWhite`, `Include/CAT_SurfPialProfile.h`)

The pial surface is placed per vertex from the label profile along its normal
(`CAT_PialWhiteOptions::pial_profile`, default on), starting from central surface + half
thickness; the white surface starts from ADE streamlines and keeps the balloon deformation
(`method` 2, the default -- see *Start surfaces* below). `-legacy-pial` / `pial_profile = 0`
restores the old pial path.

The balloon deformation stopped at label 1.7-1.8 instead of 1.5, for three separate reasons,
measured on HR075 -- tuning `w1`/`w2`/`w3`/`sigma` cannot fix any of them:

- **Smoothing the accumulated displacement** after the loop (with its `exp(-sigma)` damping)
  pulls convex crowns inwards: gyri are at 1.498 at the end of the loop and 1.68 after it.
  Smoothing the *update* inside the loop does not bias the fixed point, which is why annealing
  `sigma` changes nothing (1.693 vs 1.686).
- **`find_near_self_intersections` flags 23-37% of all vertices** per iteration, ~95% of them
  2-ring neighbours on the same sheet: the radius is 0.75x the mean edge on a decimated mesh with
  edges from 0.4 to 1.8 mm. Each flagged step is reverted 1.5x.
- **In glued sulci 1.5 does not exist**: 31% of vertices reach a valley first, 15% see a flat
  grey-matter plateau.

The profile search takes the isovalue crossing, or the valley bottom where the profile rises by
`valley_depth` above its running minimum first. Vertices without either in range are **held** --
letting them balloon ran them 3.8 mm out at p95. Facing sulcal walls (opposing normals, other
wall in front) clamp the outward step to half the gap, so both banks meet in the middle. The
normal Laplacian acts in concave regions only, because on a convex crown it pulls inwards.

**`search_out` is 2 mm, not 1.** With 1 mm, 60-69% of the vertices left more than 0.5 mm short
sat on a grey-matter plateau with the boundary 1.5-1.6 mm away. 2 mm halves that tail; 3 mm
adds nothing and more intersections. What remains (~5%) sits in concave fundi where walls touch
and where the central-surface normal used for evaluation diverges from the pial normal; a
smaller contact margin or a looser fold threshold recovers none of it.

Measured on 18 hemispheres (AD, controls, 7T from `T1Prep-0.7.1`, T1Prep settings `method 2
-remove_intersect`; label at the pial surface unless noted):

| | balloon | profile |
| --- | --- | --- |
| gyri | 1.78 (1.60-1.88) | 1.51 (1.509-1.517, median 1.500) |
| sulcal walls | 1.70 | 1.53 |
| offset from the 1.5 crossing | -0.44 mm | -0.02 mm |
| valley vertices: label - valley minimum | +0.155 | -0.009 |
| more than 0.5 mm short of the crossing | 37% | 5.1% |
| pial vertices in CSF (< 1.25) | 2.4% | 0.2% |

The pial-white distance moves from 1.89 to 2.29 mm against a PBT mean of 2.27; the exception is
the 3 mm Aarhus cortex (2.76 vs 2.93).

**The placed pial surface is smoothed with 2 HC Laplacian iterations** (`smooth_laplacian(.., 2,
0.1, 0.5)`, before the repair). Placement is per vertex and leaves the mesh visibly noisier than
the central surface; 2 iterations were the visual sweet spot. Measured on HR075 lh (umbrella =
mean distance of a vertex to its neighbour centroid; central surface 0.084):

| iterations | 0 | 1 | **2** | 3 | 5 | 10 |
| --- | --- | --- | --- | --- | --- | --- |
| umbrella | 0.102 | 0.086 | **0.082** | 0.080 | 0.078 | 0.076 |
| label mean | 1.658 | 1.658 | **1.659** | 1.659 | 1.660 | 1.662 |
| label MAE vs 1.5 | 0.173 | 0.184 | **0.189** | 0.192 | 0.196 | 0.201 |
| vertices in CSF (< 1.25) | 0.13% | 0.52% | **0.67%** | 0.78% | 0.92% | 1.10% |

The white surface needs nothing extra: `surf_deform_dual` already ends with 2 of these iterations.

**The label map, not the T1.** The bias- and LAS-corrected T1 is linear in the label scale
(3*T1: CSF 1.0, GM 2.0, WM 3.0) but opens only ~10% of the glued sulci, and its grey-matter spread
(p10-p90 1.85-2.20) exceeds most valley depths. Max-gradient targets were also worse than the
crossing on the label map (gyri 1.556, sulci 1.595).

**Gradient orientation.** `gradient3D()` differentiates along the voxel axes, but surface
normals and streamline positions live in world space. `surf_deform`, `surf_deform_dual` and the
ADE streamlines used it directly, so the gradient changed sign with every axis stored negatively
and was wrong by the rotation of oblique images -- 8 of the 9 test label maps.
`gradient3D_world_matrix()` now rotates it. On axis-aligned images stored with all axes negative
nothing changes (HR075 bit-identical); `tests/test_deform.c` asserts RAS and LAS storage give the
same surface for all three. The effect was small for the balloon terms (legacy pial gyri 1.86 ->
1.65 on RAS-stored images; `CAT_SurfDeform` on the PPM moves 0.002 mm, because `w3` = 1.0
dominates `w2` = 0.1) and large for ADE -- see below.

### Start surfaces: ADE for the white, thickness for the pial surface (`method` 2)

**The white intersections came from ADE.** Its streamlines stepped along the voxel-axis gradient
in world space, i.e. the wrong way: 361/143375 white streamlines converged on ADNI, 610/166444 on
HR075, and on mixed-sign storage they ran along corrupted paths (Aarhus: 282k intersecting pairs
at the start). `-remove_intersect` then left 0-440 per hemisphere. With world-space streamlines
99.8-100% converge.

Measured on the same 18 hemispheres; white error against the 2.5 crossing, CPU time per stage:

| white surface | thickness start + deformation | **ADE start + deformation** | ADE alone |
| --- | --- | --- | --- |
| label MAE | 0.121 | **0.091** | 0.247 |
| position MAE / bias | 0.174 / +0.124 mm | **0.135 / -0.047 mm** | 0.334 / -0.294 mm |
| self-intersections (repaired) | 135 (7T 365) | **0** | 0.5 |

| pial surface | **thickness start + profile** | ADE start + profile | ADE alone |
| --- | --- | --- | --- |
| gyri / sulcal walls | 1.512 / 1.529 | 1.502 / 1.482 | 1.168 / 1.226 |
| valley: label - valley minimum | **-0.009** | -0.172 | -0.431 |
| vertices in CSF | **0.2%** | 2.2% | 58% |
| self-intersections (repaired) | **0** | 600 | 724 |

ADE stops its streamlines at phi >= 0.999 / <= 0.001, the far end of the partial-volume ramp:
the white surface lands 0.29 mm inside WM, and in glued sulci the pial streamlines cross the
valley into the opposite bank, from where profile placement cannot bring them back. So ADE is
the better *start* for the white surface only, and never the final surface.

| CPU s (mean) | ADE | deform white | pial profile | repair white | repair pial | total |
| --- | --- | --- | --- | --- | --- | --- |
| `method` 0 | -- | 11.3 | 11.1 | 12.4 | 7.8 | 42.4 |
| `method` 1 | 6.6 | 9.4 | 13.1 | 5.5 | 25.5 | 60.1 |
| **`method` 2** | 6.6 | 9.4 | 11.1 | 5.4 | 7.6 | 40.1 |

In `method` 2 ADE traces only the white streamlines (`surf_ade_pial_white` takes `pial_out = NULL`),
which saves about 1 s of the 6-10 s; the solve dominates. The white fallback where |grad phi|
vanishes used to step outward (double negation) and now follows the inward normal.

ADE pays for itself through a shorter white deformation and a cheaper white repair; run alone,
`method` 2 took 43 s on HR075 and 40 s on yv98 against 35 / 48 s for `method` 0. With the ADE start the white target offset
is 0.1 (`GWM + 0.1`), not 0.2: 0.2 put the surface 0.10 mm inside WM, 0.0 is unbiased on average
but has the higher error (label MAE 0.097 vs 0.091).

**Why a few intersections always survived the repair.** `remove_intersections_iter` detected
defects once and then only re-tested the triangles it had labelled, but smoothing a defect can
make it cut unlabelled neighbours. Later passes kept smoothing the stale regions and the new
crossings were never seen: a pre-repair white surface went 1088 -> 114 pairs with "5 regions
left"; detecting afresh before every pass gives 0. On a marching-cubes mesh the old loop even
reported 0 regions while 1 pair remained. With the fix all 36 surfaces end at 0.

**What smoothing cannot repair at all: crossed sheets (`remove_intersections_ref`).** On the 38
hemispheres of the T1Prep test set, 2-4 white surfaces per run still ended with 86-269
intersecting pairs, and 1-3 pial surfaces with 3-126. They are not local folds: 99-100% of the
pairs join triangles more than 10 mesh steps apart, and on the central surface those partners
lie back to back 0.8-1.3 mm from each other. They are **thin gyral blades whose two sides were
driven through each other**: each side moves inward by 0.6-0.9 mm towards a white target the
label never reaches inside the blade (2.48 where 2.6 is asked for), the same way the pial
surface overshoots in a glued sulcus. The balloon deformation creates them -- ADNI_AD rh keeps
0 pairs from its ADE start surface and 86 after it -- and no amount of smoothing separates two
sheets that already cross: three times the passes or four times the iterations left 265 of 269.

The way back is the surface the deformation started from: the central surface for pial and
white, the start mesh for the central one. `remove_intersections_ref()` moves the vertices of
every defect the smoothing could not resolve, plus `CAT_RETREAT_RINGS` (2) rings of
neighbours, `CAT_RETREAT_FRACTION` (0.25) of the way back and repairs again, up to
`CAT_RETREAT_STEPS` (16) times. `CAT_Surf2PialWhite` and `CAT_SurfDeform` use it, and
`CAT_SurfFixSelfIntersect -reference` / `cat_surf.fix_self_intersect(reference=...)` expose it.
Measured on the five failing hemispheres: every one ends at 0 pairs, 0.13-0.55% of the vertices
move, the mean label error of the surface changes by at most 0.0004 and the pial-white distance
by at most 0.0004 mm. A reference is not needed everywhere, only where the defects are -- but
where the reference itself crosses (a central surface that came out of its own repair with
defects), the retreat cannot help either.

Profile placement of the white surface (the pial search on a mirrored label map, so a blade
ridge becomes a valley) was tried instead and rejected: more accurate (label MAE 0.03-0.05
against 0.07-0.10) but 200-600 pairs left after the repair, because the white surface has far
more thin structures for the facing-wall clamp to get wrong.

### `surf_deform` (`CAT_SurfDeform`, the central surface in T1Prep)

Two safeguards against self-intersections cost accuracy, measured on six central surfaces
(T1Prep steps 1-3 rebuilt, `-iter 75 -remove_intersect`; error = mean |PPM - 0.5| at the vertices):

- **The near-intersection check froze correct vertices.** `find_near_self_intersections` flags
  8-11% of a reduced central surface per iteration, 88-99.9% of them 2-ring neighbours of the
  same sheet. It now uses `find_near_facing_intersections` (opposing normals only): loop error
  0.0346 -> 0.0263, while the loop leaves 832 intersections for the repair (7410 without any
  check). A contact clamp or the fold revert of the pial placement do not help
  here -- these intersections are neither folds nor sulcal contacts.
- **The post-loop step moved outliers the wrong way and smoothed the result off the isovalue.**
  Displacements above the 95th percentile were replaced by one fixed vector (the per-axis
  percentiles, 6000-8400 vertices), and the total displacement was smoothed with a shrinking
  kernel. The outliers are now capped in length keeping their direction, and the smoothing is gone.

| | old | new |
| --- | --- | --- |
| PPM error | 0.0429 | **0.0275** |
| vertices within 0.1 of the isovalue | 91.5% | **95.5%** |
| self-intersections after `-remove_intersect` | 0 | 0 |

The surfaces move 0.08-0.15 mm on average. `surf_deform_dual` still uses the distance test.

**Open issue: the near-contact search misses pairs.** `find_near_intersections()` searches
+-1 cell of a grid whose cell is bbox/250 -- 0.49 mm on the phantom under *Performance*, ~0.56 mm
on a real hemisphere -- while the threshold is 0.75x the mean edge, 0.68 mm on that reduced mesh.
Contacts between the two can sit two cells away and are never tested. Sizing the cells from the
threshold fixes it, but more vertices are then frozen or reverted, so the central, pial and
white surfaces change; it is left for an evaluation on real hemispheres.

The result is then smoothed with 2 HC Laplacian iterations, before `-remove_intersect`. Unlike
smoothing the accumulated displacement, this reduces the error: on HR075 lh the PPM error goes
0.0220 -> 0.0194 and the umbrella roughness 0.084 -> 0.072, with 0 intersections after the repair.

`-giter` (gradient refinement) was removed, from the Python binding (`gradient_iterations`) too:
it searched for the slope sample nearest to the vertex, which is the vertex itself, so it did
not move the surfaces.

## Mapping volumes onto surfaces (`CAT_Vol2Surf`)

**`-equivolume` was mirrored up to cat-surf 1.2.12**, in the binding too. Eq. 10 of Waehnert et al.
(2014) counts from the white surface, the sampling grid from the pial one (negative is outwards),
and the two areas were not swapped. On a shell of 6 to 14 mm the middle layer came out at 8.76 mm
instead of 11.25, so every `-equivolume` result between the two surfaces changes;
`CAT_SurfCentral2Pial -equivolume` was right. `tests/test_tools.c` and the smoke test check it.

## Performance (the T1Prep path)

Per hemisphere on a 0.5 mm phantom (190x280x240 voxels, a 67k-vertex central surface -- a
real one has about twice the vertices), with every output byte-identical before and after:

| stage | before | after |
| --- | --- | --- |
| `vol_pbt_barrier_reference` (T1Prep runs it twice) | 6.6 s | 3.1 s |
| `vol_thickness_pbt` | 23.8 s | 12.7 s |
| `vol_marching_cubes` | 36.4 s | 16.8 s |
| `surf_deform` | 7.4 s | 6.0 s |
| all cat-surf calls of one hemisphere | 107 s | 68 s |

Fixing the genus0 change count (see *Topology correction*) then took marching cubes to 31.4 s
(82 s in total): the pre-cut and the genus0 pair now run on hemispheres where the bug skipped
them. That is work that should have been done, not overhead -- but the pre-cut's filling call
repeats the search's `dist = 0` filling call on the same volume and could reuse its output.

Where it came from, and what keeps it:

- **Order statistics are selected, never sorted.** `get_median_double()`,
  `get_prctile_double()` and the oriented median use Hoare selection, which returns exactly the
  value a sorted copy holds at that index. The median filters used to pay a `qsort` per voxel
  (and `get_median_double` a malloc/free on top), and every sheetness normalization sorted
  ~10^7 responses to read one percentile -- 12 s of the old PBT between them.
  `tests/test_sheetness.c` checks both against a sort-based reference. Do not reintroduce a
  sort or an allocation inside a per-voxel loop.
- **No OpenMP, only pthreads.** OpenMP was removed in June 2026: libomp in the macOS wheels
  clashed with PyTorch's runtime in T1Prep's process, and it dragged libomp/libgomp builds
  into the wheel, Windows and conda packaging. Never add `#pragma omp`, `-fopenmp` or an
  OpenMP runtime; ported code that has OpenMP loops (SPM's `shoot_*.c`, for example) gets
  them rewritten as `cat_parallel_run()` workers, keeping the race-free loop order of the
  OpenMP path where the order matters (red-black relaxation).
- **Per-voxel stencils run on `cat_parallel_run()`** (`Include/CAT_Vol.h`), split by slices
  and capped at `MAX_NTHREADS` = 4 per process, since T1Prep runs both hemispheres at once
  (raising it to 8 gained 3% on an 8-core 4P+4E Mac). The sheetness eigen loop and
  `CAT_VolOrientedMedian()` use it; every voxel writes only its own output, so the result
  cannot depend on the split. `projection_based_thickness()` cannot be split that way: its
  forward and backward sweeps propagate in raster order.
- **The oriented median skips constant neighbourhoods** -- any admitted subset of equal values
  has that value as its median -- and most voxels of a label map or a PPM sit in one. Its
  neighbours are admitted in antipodal pairs, so the count is always odd.
- **The `dist_morph` search evaluates `dist = 0` first and prunes.** A candidate's own
  morphology voxels are a lower bound on its total, since genus0 only adds to it, so any
  candidate that cannot beat the best so far is skipped without running genus0; ties still go
  to the earlier entry of `dist_values`, so the choice is the one an exhaustive search makes.
  Up to 12 whole-volume genus0 calls became typically 2.
- **The deform loops pass their neighbour table** to `find_near_*_intersections_nb()` instead of
  rebuilding it every iteration, and the spatial grid keeps its nodes in one pool, so freeing
  it no longer walks all 250^3 cells.
- **`smooth_heatkernel()` computes the kernel weights once when it smooths values**: the points
  do not move, so neither do the distances. 3.2-3.9x at FWHM 25 on a 164k-vertex surface
  (2.7-3.0x at 15), bit-identical with and without NaN values, also the sign of a zero. It has
  to sum in the order of `heatkernel_blur_points()` and start from 0. Smoothing the points
  themselves keeps the per-iteration path.

Measured and deliberately not done:

- Masking the sheetness to the brain: the p99.9 anchor is taken over every non-zero response,
  including faint ones outside the brain, so a mask would move the normalization.
- Masking PBT's final median to where its blend weight is non-zero: that is 47% of the
  volume, and the median costs 0.11 s there.
- Fusing the valley and the signed sheetness runs in marching cubes (~1.4 s): the signed run
  sees the PPM after the gyri-mask offset, so fusing changes results.

## The input sphere of spherical registration (`CAT_Surf2Sphere -relax`)

T1Prep's `space-fsaverage_desc-reg` sphere sat a median 2.8 / 3.0 deg (lh / rh) from recon-all's
`sphere.reg` on sub-01 of the fMRIPrep example data, 90th percentile 5.6 / 7.4 deg, which made
fMRIPrep's fsaverage5 time series of the two pipelines correlate at r 0.4.  **It is not a
rotation**: the best global rotation between the two is 1.0 / 2.3 deg and removing it leaves the
median unchanged.  Separated by input (median deviation from recon-all's `sphere.reg`, cortex):

| Spherical Demons on | lh | rh |
| --- | --- | --- |
| recon-all's surface and sphere | 1.53 | 1.67 |
| recon-all's surface, sphere from `CAT_Surf2Sphere` (`stop_at` 6) | 2.24 | 2.27 |
| T1Prep's surface and sphere (T1Prep 0.7.9) | 2.77 | 3.00 |

FreeSurfer's own sphere.reg and MSMSulc differ by 1.91 / 1.98 deg on the same surface, so the
registration itself is fine; the sphere it starts from was not.  Per region the deviation was a
fold slip, not a spread: rh inferior temporal 14.4 deg and fusiform 13.9 deg, on recon-all's
surface too once the sphere came from `CAT_Surf2Sphere` (14.4 deg), 1.4 deg with FreeSurfer's.

**The inflation compresses the poles and expands the medial wall.**  Area share of each DK region
on the sphere against the cortex (log2, three hemispheres): frontal pole -1.2 to -1.7, cuneus and
pericalcarine -0.9 to -1.5, parahippocampal +0.6 to +1.1; the SD over regions is 0.53-0.68
against 0.36-0.39 for FreeSurfer's sphere.  The coarse levels of the registration (320 and 1280
triangles, i.e. 162 and 642 vertices) see a compressed lobe as a handful of vertices, and
`l_dist` pulls towards the metric of
the input sphere, so the distortion survives: on `stop_at` 10 spheres kappa is 0.834 / 0.837 /
0.840 at `l_dist` 0.6 / 0.3 / 0, while with FreeSurfer's sphere 0.6 is the better setting (0.851
vs 0.846).  More areal smoothing (`stop_at` 10, the value the tool's help has always recommended;
T1Prep passed 6) removes the slip but hardly the regional distortion.

`-relax` (`CAT_SphereRelaxMetric()`, `Include/CAT_SphereRelax.h`; `relax=True` in
`cat_surf.surf_to_sphere`) does what FreeSurfer's `mris_sphere` does after the inflation: the
distances between every vertex and its neighbours within two rings are pulled towards their
distances on the folded surface, scaled to the area of the sphere, with the gradient averaged
over 1024, 256, 64, 16, 4, 1 and 0 neighbour iterations in turn (`MRISunfold`) -- averaged over
many neighbours it moves area between lobes, which no local step does.  As in FreeSurfer a step
may fold a triangle; the nonlinear area term (weight 1000) pushes it back and a local Laplacian
removes what is left after each scale.  Refusing every folding step instead stalled the descent
on T1Prep meshes (energy -3% against -56%): their inflated spheres carry ~200 triangles crushed
below 1% of their area, which flip under any step.  The 1024 and 256 averages run on a
hierarchy of aggregated vertices (168k -> 46k -> 13k -> 3.5k -> ...), each level smoothed 32
passes before its aggregates are averaged -- the gradient is almost all high frequency and
aliases otherwise -- which reproduces the exact averaging with r 0.987 / 0.991 at a fraction of
the cost; the exact passes made the relaxation take 46 s.

Time for one T1Prep hemisphere (168k vertices, MacBook Air M2, one thread):

| `CAT_Surf2Sphere` | before | now |
| --- | --- | --- |
| `stop_at` 6 (T1Prep until now) | 15.0 s | 10.3 s |
| `stop_at` 10 | 50.7 s | 33.2 s |
| `stop_at` 6, `-relax` | -- | 23.6 s |

The areal smoothing is 1.6x faster with bit-identical output: the tile areas are computed inline
with the arithmetic of bicpl's `get_polygon_surface_area()` instead of copying three points into
a call per tile.  Threads did not pay for the relaxation: split by vertices the averaging needs a
barrier after every pass, and with more threads than free cores (several subjects at once) a
hemisphere took 11 minutes; split by coordinate it gathers every neighbour three times and was
no faster than one thread.

Kappa of manually edited DK labels mapped to fsaverage, against fsaverage's aparc
(`validate_surface_registration` in Dropbox: three subjects, six hemispheres, recon-all surfaces;
unknown, corpus callosum and insula excluded as in `calc_kappa_aparc.m`), and on sub-01 with
T1Prep's own surface (its automatic aparc, which favours FreeSurfer's registration; fsaverage5:
median distance on the cortex between the points recon-all's and T1Prep's registration sample):

| sphere given to Spherical Demons | manual labels | sub-01 kappa | sub-01 fsaverage5 |
| --- | --- | --- | --- |
| `stop_at` 6 (T1Prep until now) | 0.817 | 0.861 | 4.2 / 4.4 mm |
| `stop_at` 10 | 0.834 | 0.892 | 3.9 / 4.0 mm |
| `stop_at` 10, relaxation that refused folds | 0.851 | 0.898 | 3.8 / 3.9 mm |
| **`stop_at` 6, `-relax`** | **0.847** | **0.908** | **3.4 / 3.4 mm** |
| `stop_at` 10, `-relax` | 0.849 | 0.909 | 3.4 / 3.4 mm |
| FreeSurfer's `?h.sphere` | 0.851 | -- | -- |
| FreeSurfer's own `sphere.reg` | 0.857 (5 hemispheres) | 0.943 | -- |

With `-relax`, `stop_at` 10 adds nothing.  On sub-01 more than 10 mm apart: 5 / 10% of the
fsaverage5 vertices before, 0.4 / 1.3% now.  **Open: a criterion without labels disagrees.**  On
36 T1Prep 0.7.7 hemispheres (19 subjects, `~/Dropbox/T1`) the correlation of the subject's sulc,
mapped to fsaverage6, with fsaverage's `avg_sulc` is 0.807 for `stop_at` 6, 0.821 for `stop_at`
10 with the relaxation that refused folds (better in 31/36) and 0.803 / 0.804 with `-relax` at
`stop_at` 6 / 10.  On the validation set that criterion ranks the variants only loosely like the
labels (Spearman 0.43; it rates `stop_at` 10 without any relaxation highest, the labels lowest),
so it rewards fitting depth rather than correspondence -- but only labelled T1Prep data can
settle which to trust.

**Most of T1Prep's spheres are folded.**  `stop_at` 6 leaves folded triangles in 31 of these 36
hemispheres (up to 2095, in a few clusters of hundreds; the meshes are consistently oriented,
manifold and free of self-intersections; sub-01's sphere is fold-free), the same as T1Prep 0.7.7
shipped.  They lie where registrations failed: inferior temporal 16%, lingual 12%, pericalcarine
11%, entorhinal 10%, insula 8%, medial orbitofrontal 7%.  `stop_at` 10 removes 60% of them and
`-relax` none (it only keeps from adding folds); they are removed now, see *Fold removal* below.

The FreeSurfer-faithful relaxation earlier on the manual-label set (refusing folds, weight 100):
regional area SD 0.65 -> 0.34, triangles off by more than a factor of 2: 27% -> 7% (FreeSurfer's
sphere: 0.39, 11%), and the kappa rose in all six hemispheres.  On sub-01 the deviation from
recon-all's sphere.reg drops from 2.77 / 3.00 to 2.33 / 2.57 deg.  What is left on T1Prep's
surface sits at the medial wall (anterior cingulate 6-8 deg, entorhinal 6-7 deg) and is partly
the surface: T1Prep's surface lies more than 2 mm from recon-all's over 10-17 cm2, half of it at
the ventral medial wall and insula, while the cingulate cortex itself agrees to 0.5 mm.

Measured and not worth it (sub-01 and the validation set): a template cortex mask (no change);
the white surface against fsaverage's white instead of the central surfaces (0.915 vs 0.915 on
recon-all's surface, 0.901 vs 0.902 on T1Prep's); **FreeSurfer's features** -- the subject's sulc
and curv against fsaverage's `avg_sulc` / `avg_curv`, sulc on the coarse levels and curv on the
finest -- 0.852 against 0.853 for the depth potential on four hemispheres, and worse on T1Prep's
surface (0.886 vs 0.898; the anterior cingulate to 11.8 deg), because sulc carries T1Prep's
medial wall; the 164k instead of the 32k template (+0.003).

The relaxation minimises distance distortion, not area distortion: on a brain the two fall
together, on an elongated ellipsoid area distortion rises (the binding's smoke test checks the
distance).  It is off by default, so `CAT_Surf2Sphere` and everything inside the library that
inflates (gyrification, convex hull) are unchanged by it; the fold removal below is on by
default in `CAT_Surf2Sphere` and `cat_surf.surf_to_sphere`, but not inside the library, which
calls `surf_to_sphere()` directly.  Spherical Demons re-centres both spheres on
their vertex centroid, which is off-centre wherever vertices are spread unevenly: 0.2 mm on the
32k template (a 0.1 deg shift of its frame), 1.8 mm on a T1Prep sphere; left as is.

### Fold removal (`CAT_SphereRemoveFolds`, `Include/CAT_SphereUntangle.h`)

`CAT_Surf2Sphere` removes the folds by default once the surface is a sphere (`stop_at` >= 5),
as the last step, after `-relax` if given; `-keep-folds` skips it (`remove_folds=False` in
`cat_surf.surf_to_sphere`; `cat_surf.sphere_remove_folds` runs it on its own).  A sphere without
folds comes back bit for bit, so only defective spheres change.

**The folds sit where the inflation crushes the map**, often by orders of magnitude: a cluster of
657 vertices within 2.6 deg on Schneider sub-02 rh, a patch with det J ~ 1e-7 on sbg52 lh.  That
is why everything local failed, measured on the worst hemisphere (2095 folded triangles at
`stop_at` 6, 1385 after `-relax`):

- FreeSurfer's negative-area removal (`mrisRemoveNegativeArea`: the area term alone, averages
  1024 -> 0, passes with the distance weight raised 1e-6 -> 0.1) stalls at ~330: the force of an
  area term on a vertex scales with the opposite edge, which is 100x shorter in a crushed region.
  In C, inside the relaxation, it took 230 s per hemisphere and still left 256.
- Scale-free re-embedding -- FreeSurfer's final `MRISremoveOverlapWithSmoothing` (a Laplacian on
  the vertices of negative triangles) or Tutte's embedding of a region -- holds a rim that lies in
  the crushed region and leaves the inside crushed into slivers: 1385 -> 9 negative, but 1134
  zero-length edges, and 47 negative again once written in single precision.
- Local LP untangling (Freitag & Plassmann: each vertex to the point that maximises the smallest
  relative area of its star) cannot unfold a mirrored region from inside, where every link runs
  clockwise: 1385 -> 2049 negative.
- The metric relaxation refolds an untangled sphere (35 -> 3869 on the same hemisphere): its soft
  area term costs a crushed triangle almost nothing.

What works is the barrier energy of Garanzha et al. (2021, "Foldover-free maps in 50 lines of
code") on a disk of the mesh.  A triangle is bad when its signed height (2 area / longest edge) is
below 1e-6 of the radius -- folded, or thin enough for a float32 write to flip it.  Bad triangles
sharing a vertex form a cluster; it is grown by 2, 4, 8, 16 or 32 rings, enclosed holes and
enclosed vertices are added, the ring outside stays fixed, and in the gnomonic plane of the patch
E = sum A_ref [(1 - theta) |J|^2 + theta (det^2 J + 1)] / chi(det J, eps), J against the cortical
triangle (degenerate ones blended towards an equilateral one), theta 0.5, is minimised by L-BFGS
while eps drops by the paper's rule until no triangle is folded.  A patch is accepted only if
every triangle it touches ends up good.  Three details decide whether it works, each measured:

1. **The rim must be a simple polygon in the plane**, or no fold-free embedding exists: the
   657-vertex cluster had a rim crossing itself 4 times at 4 rings.  Such patches are skipped.
2. **Start from Tutte's embedding of the patch**, not from the tangled map: from the map no patch
   size succeeded within 40 stages; from Tutte 16 rings succeeded in 18.
3. **Normalise the reference to the area inside the rim and start a fold-free Tutte embedding
   with eps = 0.1 min det J.**  In a crushed patch det J is ~1e-7, below the paper's start of
   eps = 1e-6; the barrier then cannot tell a fold from a thin triangle, and the minimisation
   folded a fold-free start (sbg52 lh: 261 bad triangles left; with both, 0 in 0.3 s).

On the 36 T1Prep 0.7.7 hemispheres every sphere ends fold-free, with `stop_at` 6 alone and with
`-relax` (24641 bad triangles over the 72 spheres), also after a float32 write.  It costs 0.1-3 s
per hemisphere (0.01 s to find that there is nothing to do); `CAT_Surf2Sphere` takes 0.2-1.3 s
longer (MacBook Air M2: 11.7 -> 12.8 s at `stop_at` 6 and 20.9 -> 22.2 s with `-relax` on the
worst hemisphere, 9.2 -> 9.3 s on a fold-free one).  1.3% of the vertices move on the
worst hemisphere, median 2.9 deg, and the largest moves (20-33 deg) are flaps folded across the
sphere, whose vertices sat 10x farther from their own neighbours than usual.  Within a patch the
slivers become small, well-shaped triangles (SD of log2 area ratio 8.0 -> 2.4 there), but the
patch as a whole stays as compressed as its rim -- the removal untangles, it does not
decompress.

**It does not make the registration measurably better, and is not meant to.**  The folds sit
where the map is crushed, so after Spherical Demons few template vertices sample them: over the
28 relaxed hemispheres with folds a median of 44 fsaverage6 vertices (0.1%) fall into the
repaired regions dilated by four rings, 8 without `-relax`.  The registered spheres agree with
those from the folded input within 0.001 deg (median; at most 1.9% of a hemisphere's vertices by
more than 1 deg); the correlation of the mapped sulc with fsaverage's `avg_sulc` changes by
+0.0001 (worst -0.0002), and inside the repaired regions by -0.014 against `avg_sulc` and -0.008
against the leave-one-out mean of the other hemispheres (better in 9 and 16 of 28) -- noise.
What it buys is a valid map: no part of the sphere is covered twice, so point location,
barycentric resampling and area measures on the sphere are well defined everywhere.

**Removing the folds before `-relax` as well was measured and is not done.**  A tangled region
cannot be pulled open, and on the distortion the order removal, relax, removal wins (36
hemispheres, weighted by cortical area, mean (worst)):

| sphere | folded | SD log2 area | area < 0.1x | area < 0.01x | mean \|log2 edge\| |
| --- | --- | --- | --- | --- | --- |
| `stop_at` 6 | 319 (2095) | 1.026 (2.069) | 0.72% (3.05) | 0.32% (2.31) | 0.456 (0.566) |
| + fold removal | 0 | 0.939 (1.470) | 0.72% (3.06) | 0.26% (1.86) | 0.453 (0.551) |
| `-relax` alone | 247 (1866) | 0.522 (1.475) | 0.080% (1.04) | 0.055% (0.75) | 0.296 (0.368) |
| **relax, then removal** | **0** | **0.434 (0.761)** | **0.079% (1.11)** | **0.019% (0.26)** | **0.294 (0.375)** |
| removal, relax, removal | 0 | 0.430 (0.671) | 0.061% (0.73) | 0.016% (0.14) | 0.292 (0.360) |

But it changes the relaxation everywhere -- the registered spheres move 0.3 deg (median; up to
47% of a hemisphere's vertices by more than 1 deg) -- and inside the repaired regions the sulc
correlation fell from 0.274 to 0.203 against `avg_sulc` and from 0.296 to 0.224 against the
leave-one-out mean (better in 12 and 11 of 28).  The relaxation also folds the untangled sphere
again (369 -> 236 bad triangles on average, more than it started with on some hemispheres:
BUSS02 lh 123 -> 147, yv98 lh 307 -> 399).

### The global rotation belongs to the sphere, not to the warp

`CAT_WarpDemonsRegister()` used to fold the rotation of its global search into the running warp
(`g = R^-1`).  `warp_demon` smooths the **total** displacement against the undeformed grid in
every iteration (the elastic prior), and a rigid rotation is a first-order field that every
heat-kernel pass shrinks, so wherever the data term is weak the warp drifted back towards the
unrotated input.  The rotation is now applied to a copy of the source sphere and the pyramid
starts from the identity.  A bumpy sphere registered to itself through a map rotated by 20 deg
(`tests/test_demons.c`) came back with a median error of 1.17 deg in its featureless cap and
0.48 deg elsewhere (0.12 / 0.08 without a rotation); now 0.17 / 0.13.

It was found through the two hemispheres `-relax` broke on Mindboggle-101 (T1Prep 0.8.1, 20
subjects, LOO Dice against the other 19).  The global rotations there are large (median 15 deg,
up to 31), and OASIS-TRT-20-16 rh lost its parahippocampal gyrus into the template's medial
wall (0.72 -> 0.00): it started 13 deg into the wall after the rotation, and the registration
ended where the *unrotated* input had it (+20 deg against +19).  With the fix it is 0.77.
Over all 40 hemispheres, against the same spheres registered the old way:

| input sphere | LOO | pairs | better |
| --- | --- | --- | --- |
| `stop_at` 6, fold removal | +0.001 [-0.003, +0.005] | +0.001 [-0.005, +0.007] | 12/20 subjects |
| **`stop_at` 6, `-relax`** | **+0.004 [+0.001, +0.008]** | **+0.007 [+0.002, +0.013]** | 17/20, 157/190 pairs |

(subject bootstrap; the relaxed arm goes 0.8445 / 0.7845 -> 0.8488 / 0.7914).  Without the two
failing hemispheres it is still +0.003 / +0.004, both intervals above zero.

**MMRR-3T7T-2-2 lh, the other one, is not fixed** -- its central region slips one gyrus
forward (postcentral 0.61 -> 0.23; 0.31 with the fix).  Its central and postcentral sulci are
equally deep, on T1Prep's central surface and on FreeSurfer's pial alike (depth potential 1/250:
-0.78 / -0.86; most hemispheres have the central sulcus clearly deepest), and shifting its start
along the anterior direction shows a capture range of only +2 to +6 deg, against more than
19 deg for unambiguous hemispheres.  The relaxed sphere starts it at +11 deg, the inflated one at
+6.  FreeSurfer 8.1 registers it (0.90 / 0.93).

The relaxed spheres also carry a systematic bias against the fsaverage sphere: they reproduce
T1Prep's central-surface metric, which gives the insula and entorhinal cortex half their
template share and the precentral gyrus 15-20% less, so after the rotation the parahippocampal
gyrus starts a median 4-5 deg into the medial wall and the left central region 4-5 deg anterior.
Measured and not done:

- Registering to a template sphere warped by the mean of that bias (estimated on 17 independent
  T1Prep 0.7.7 subjects, composed back onto fsaverage) fixes OASIS-TRT-20-16 rh but moves the
  central region of NKI-TRT-20-9 rh one gyrus instead (+0.003 LOO).
- Relaxing towards the white or the pial surface instead of the central one: LOO 0.836 /
  0.841 against 0.845, and the failures move to other hemispheres.
- Coarse-level stiffness (1.5-2.5), the cortex mask, `l_dist` 0.3 or 0, `fwhm_curv` 24, and
  features computed on the full mesh and sampled onto each level (the pyramid point-samples the
  geometry: r 0.69-0.89 against that at the 162-vertex level): none repairs either hemisphere.

### A failed inflation turned the warp NaN

Three T1Prep hemispheres (a lesion-masked ATLAS scan, a motion-corrupted scan, an MP2RAGE)
reached Spherical Demons with "spheres" whose inflation had failed: radius CV 0.24-0.42 around the
vertex centroid (good spheres 0.004-0.058) and 43-49% of the triangles flipped once projected
radially, i.e. a random orientation (32 good spheres of 16 hemispheres: at most 0.06%). The
registration ran anyway. The level meshes resampled from such a sphere have coincident vertices (`min_angle` hit
its 1e-6 clamp, so `reg_const` was 765625 and level 1 did not move), and carrying the level-1
warp up to the full mesh interpolated in zero-area triangles, where bicpl's barycentric weights
are 0/0: 10 NaN vertices. The heat-kernel smoothing spread them to every vertex within a few
iterations, and the convergence test never fired -- every comparison with NaN is false, so
`count_break` was reset -- so each level ran all 150 iterations on NaN, and the final inversion
built a bintree over NaN points (one hemisphere was still running after 10 minutes).

`CAT_WarpDemonsRegister()` now refuses a surface with non-finite coordinates and a sphere that
is not a spherical map (`CAT_SphereMapCheck()`, below) before it modifies anything or runs the
rotation search, and stops at the first non-finite feature, similarity, level warp or output.
With the input check disabled, the level-warp check alone stops the ATLAS hemisphere after level
1. On ERROR the output is an empty mesh, so the binding's `delete_object()` is safe. A good
hemisphere (IXI199 lh, `-unfold`) is bit-identical.

**Why the inflation fails.** `inflate_surface_and_smooth_fingers()` (`Lib/CAT_Surf.c`) centres
every stage on the vertex mean and inflates along rays from it, which needs a surface that is
star-shaped around that point. ATLAS is a brain -- a hemisphere with a large lesion cavity around
the Sylvian fissure -- and its vertex mean lies in the cavity (winding number 0 from the first
stage on; 1 at every stage on good hemispheres), so the mesh ends folded back onto itself. The
other two are no longer brain-shaped (gaps and see-through holes from a failed segmentation) and
are not what the fix is tuned for. A centroid outside is not sufficient for failure: rods bent by
up to 320 deg and thick bowls, whose centroid also lies outside, inflate correctly, so there is no
synthetic failure for `surf_to_sphere()` to be tested with.

**Centring on a point inside the surface does not fix it**, measured: the vertex mean where it is
inside, otherwise the deepest interior point, gives ATLAS degree 1 but 14.5% of its triangles
flipped, and the fold removal leaves 43068 bad triangles; CATHY reaches degree 1 at the ellipsoid
(15.9% flipped) and loses it again in the areal smoothing (degree 0, 23.9%); sub-054 stays at
degree 0 (43%). The volume centroid reduced the flipped share (ATLAS 51 -> 2.7%, but 43 -> 13%
and 49 -> 22% on the other two) and changed good spheres.

**The failure is detected (`CAT_SphereMapCheck()`, `Include/CAT_SphereUntangle.h`).** Every
triangle is projected radially from the vertex centroid and its signed solid angle summed (Van
Oosterom-Strackee); over a closed mesh that is 4 pi times the degree of the map, taken in the
sign of the majority of the triangles. A spherical map has degree 1 whatever its folds; a sphere
folded back onto itself has degree 0. Accepted: degree 1, at most `CAT_SPHERE_MAX_FOLDED` (5%)
of the triangles flipped, every vertex finite. Calibration, 98 good spheres from the CAT12 and
T1Prep inflation (68k-168k vertices) against the 6 failed ones (the three above and their
reruns):

| | degree | flipped | unsigned coverage |
| --- | --- | --- | --- |
| good | 1.0000 (all) | 0-0.06% | 1.0000 |
| failed | 0.0000 (all) | 43-49% | 0.003-0.31 |

Right after the inflation, before `-relax`, the three failures have degree 0 too, with 28-49% of
the triangles flipped (ATLAS 27.7%, unsigned coverage 1.30). The check costs 20 ms on 300k
triangles.

**... and repaired by a flow (`CAT_SphereFlow()`, `Include/CAT_SphereFlow.h`).** For `stop_at`
>= 5 `surf_to_sphere()` checks its result, and a sphere that does not cover itself once is made
again from the input surface: implicit steps (M_t + delta L) x_{t+1} = M_t x_t with L the graph
Laplacian of the mesh (uniform weights, fixed) and M_t the lumped vertex areas of the current
surface, after every step centred on the area centroid and scaled to an area of 4 pi -- the
conformalized mean curvature flow of Kazhdan, Solomon & Ben-Chen (2012) with uniform instead of
cotangent weights. It needs no centre and no star-shaped surface. delta 0.2; it stops at a radius
variation (SD/mean) below 2% or when that has not improved by 1% for 10 steps, at most 60 steps;
Jacobi-PCG to 1e-3, the three coordinates on three threads. The result is projected and areally
smoothed as before, and `-relax` and the fold removal follow in `CAT_Surf2Sphere`. A sphere that
passes the check is untouched: on the 16 hemispheres of `~/Dropbox/T1/surf` (`-relax`, `stop_at`
6) no fallback ran and the coordinates are bit-identical (15.4-22.1 s).

On ATLAS `CAT_Surf2Sphere -relax` now takes 25 s and gives degree 1, no folded triangle, SD of
the log2 area ratio 0.742. sub-054 fails after the flow as well (18.1% flipped, exit 1 after 6 s);
CATHY now passes (7 s, no fold), although its surface is broken and its registration is
meaningless. Choices that were measured:

- **Uniform, not cotangent weights**: the same quality, 33 instead of 89 s on ATLAS (flow and
  areal smoothing in a harness).
- **Areal smoothing after the flow.** The flow is conformal-like and crushes what lies behind
  narrow necks. SD of the log2 area ratio, `stop_at` 6 without `-relax` -- normal sphere / flow /
  flow and areal smoothing: IXI 0.854 / 1.738 / 1.329, HR075 0.788 / 1.660 / 1.261, ATLAS
  -- / 2.919 / 1.869. With `-relax` and fold removal the flow alone is the less distorted one on
  good hemispheres (IXI 0.373 / 0.366 / 0.381, HR075 0.410 / 0.373 / 0.434, ADNI_067 rh 0.375 /
  0.354 / 0.379, yv98 0.389 / 0.463 / 0.612), but not on ATLAS (0.849 against 0.716), and there
  the flow alone registered the temporal lobe 10-20 deg away, with a depth correlation of 0.34
  where the smoothed sphere reaches 0.67. One failing brain decides this.

The flow was also forced on four good hemispheres and both spheres registered to the 32k
template (Spherical Demons `-unfold`); distance between the registrations (median / p90 / share
of the area beyond 5 deg) and the correlation of the depth potential (1/0.0015), mapped to the
template, with the template's:

| hemisphere | flow + areal vs normal | depth r normal / flow + areal |
| --- | --- | --- |
| IXI199 lh | 0.55 / 1.56 deg / 0.8% | 0.877 / 0.870 |
| HR075 lh | 0.35 / 1.20 deg / 0.0% | 0.861 / 0.861 |
| ADNI_067 rh | 0.27 / 0.67 deg / 0.0% | 0.877 / 0.875 |
| yv98 lh | 1.74 / 5.76 deg / 13% | 0.855 / 0.856 |

For scale, FreeSurfer's sphere.reg and MSMSulc differ by 1.9 deg. yv98 ends in another optimum of
the same fit: the cingulate fits better (0.716 against 0.648), the temporal and parietal lobes
worse (0.843 / 0.786 against 0.858 / 0.808). The registered ATLAS sphere has a depth correlation
of 0.570 (good hemispheres 0.85-0.88): occipital 0.893, cingulate 0.843, insula 0.797, temporal
0.667, frontal and parietal, where the lesion is, 0.42.

`CAT_Surf2Sphere` checks the result of `surf_to_sphere()` and stops if the flow failed too: exit
status 1, nothing written, before the relaxation, which like the fold removal keeps the degree. It
checks again at the end. `cat_surf.surf_to_sphere` raises `cat_surf.SphereMapError` (a
`RuntimeError` with `degree`, `folded`, `coverage`) at the same points; `cat_surf.sphere_map_check`
returns the measures. `CAT_SurfEstimate()` skips the registration and the atlas labels of such a
hemisphere, T1Prep also the fMRIPrep cortex mask and the fsLR spheres, with a warning,
and reports the degree as `sphere_map_<hemi>`. `tests/test_sphere_flow.c` flows a thick bowl
(degree 0 seen from its centroid) to a fold-free sphere; the fallback inside `surf_to_sphere()` is
reached by a mesh of about 1000 vertices (see *The surface chain*).

## Head-motion correction (`CAT_VolRealign`, an mcflirt replacement)

`CAT_VolRealign` (library `Include/CAT_Realign.h`, `cat_surf.vol_realign`,
`cat_surf.cli.vol_realign`) replaces FSL `mcflirt` for what fMRIPrep's head-motion workflow
uses: `mcflirt -in bold -out bold_mcf.nii.gz -reffile boldref -mats -plots -rmsabs -rmsrel`,
everything else at the default.  fMRIPrep reads only the MAT files (to ITK for its single
resampling), the `.par` (motion confounds and FD) and `_rel.rms` (`rmsd`); the realigned series
is written but never read.  `CatSurfVolRealign` in `cat_surface_cython/examples/nipype` carries
`fsl.MCFLIRT`'s input and output names, so that node can be swapped without new connections.

**The output conventions are mcflirt's and were checked against it** (FSL 6.0.7.23), because
FD and the ITK transforms are computed from them.  Given mcflirt's own matrices the library
reproduces its `.par` to 5e-7 rad and 1e-4 mm and its RMS files to 1.5e-4 mm, i.e. to the
precision of FSL's text output:

- Names append to the whole `-out` string: `bold_mcf.nii.gz.par`, `bold_mcf.nii.gz.mat/MAT_0000`,
  `bold_mcf.nii.gz_abs.rms` (Nipype computes these paths itself).
- MAT files map the volume to the reference in FSL's scaled-voxel coordinates: voxel times
  pixdim, x reversed for neurological storage (`vox2fsl_matrix()`, `ras_to_fsl_matrix()`).
- `.par` is rx ry rz (rad) tx ty tz (mm) with R = Rx Ry Rz, the translation taken after
  rotating about the reference's **centre of mass** -- computed, as FSL does, from the
  intensities **minus the image minimum** (an offset of 1000 moves it, and the translations,
  by 0.05 mm otherwise).  FD uses these translations.
- The RMS is Jenkinson's over an 80 mm sphere around the **grid centre** (n - 1) / 2 * pixdim,
  not the centre of mass; `_abs.rms` has nt values, `_rel.rms` nt - 1.

The registration is CAT_VolumeReg's robust Gauss-Newton, outward from the middle volume on two
threads, each volume starting from its neighbour's estimate (as mcflirt), with the reference
pyramid built once.  **The global intensity scale is what makes it usable here**: fMRIPrep's
boldref is usually the median of the non-steady-state volumes, brighter than the series, and
without the scale most of the brain is a Tukey outlier.  Error against known motion (mean / max
mm, 60 synthetic EPI volumes of 3 mm each):

| series | CAT_VolRealign | without the scale | mcflirt |
| --- | --- | --- | --- |
| fMRIPrep-like, brighter `-reffile` | **0.038 / 0.087** | 1.41 / 4.18 | 0.286 / 0.611 |
| smooth drift, `-refvol 30` | **0.046 / 0.090** | 0.042 / 0.078 | 0.100 / 0.161 |
| random jumps of 2 deg / 2 mm (24 volumes) | **0.032 / 0.054** | -- | 0.320 / 1.177 |

A run takes about as long as mcflirt (6.7 s against 6 s for 60 volumes of 60x72x60).  3 and 4
pyramid levels gave identical results; 3 is the default because an EPI with few slices would
have a nearly empty fourth level.  mcflirt aborts on a `-reffile` with another grid;
CAT_VolRealign resamples into it.

**On real runs mcflirt reports the least motion, and that is not a sign of accuracy.**  Six
runs from three scanners (sub-01 of the fMRIPrep example data, Prisma 2.5 mm; three sessions of
the SPM course study, 3.3x3.3x4 mm; two sessions of the course's preprocessing data, Trio
2x2 mm with 2 mm slices 3 mm apart), every method registered to the same reference, FD computed
by one convention from the world-space matrices of each.  Since there is no ground truth, each
run was resampled with every method's matrices and the same cubic B-spline, and the temporal SD
at the brain edge measures how much motion is left (lower is better):

| run | mcflirt | SPM12 (5 mm, quality 0.9) | CAT before | **CAT now** |
| --- | --- | --- | --- | --- |
| FD sub-01 | 0.045 | 0.061 | 0.055 | 0.052 |
| FD course S1-S3 | 0.35-0.36 | 0.39-0.42 | 0.34-0.37 | 0.38 |
| FD Trio 1 / 2 | 0.077 / 0.085 | 0.101 / 0.102 | 0.146 / 0.129 | 0.104 / 0.101 |
| edge SD sub-01 | 3.470 | 3.373 | 3.358 | **3.347** |
| edge SD course S1-S3 | 5.92-6.23 | 5.80-6.16 | 5.90-6.26 | **5.74-6.10** |
| edge SD Trio 1 / 2 | 5.93 / 6.94 | 5.75 / 6.48 | 5.93 / 6.77 | **5.73 / 6.42** |

mcflirt's FD is the lowest on every run while its series keep the most residual motion: it
under-tracks volume-to-volume motion, and an FD from another tool is 10-35% higher for that
reason alone (SPM12's too) -- FD thresholds do not transfer between tools.  The FD of CAT now
correlates with mcflirt's at 0.80-0.99 and with SPM12's at 0.89-0.99, as closely as the two
agree with each other (0.75-0.99).

**What was wrong before: the Tukey scale was the air's.**  The median and MAD that set the
saturation were taken over the whole field of view, 65-75% of which is air in an EPI volume.
That scale gave 6% (sub-01) to 22% (the Trio runs, 15-27% from volume to volume) of the brain
zero weight, a different part of it in every volume, and the estimates jittered: on the Trio runs
FD 0.146 / 0.129 and a correlation with mcflirt's of only 0.37 / 0.33.  `CAT_VolumeReg` now takes
the scale over the foreground of the fixed image (above 10% of its 98th percentile), which leaves
0.5-0.8% of the brain to be rejected and makes the realignment 2-3x faster.  Even then the 95%
efficiency point of 4.685 down-weights the structured residuals of BOLD (spin history, slice
timing) enough to cost accuracy -- edge SD up to 1.6% above least squares on the course data --
so `CAT_VolRealignOptionsInit()` saturates at 20 robust SDs: within 0.1% of least squares
everywhere, while spikes and dropouts still lose their weight.  `test_volrealign`'s noisy object
in air, mostly air like an EPI volume, was 2.6 mm off with the old scale and is at the noise
floor (0.5 mm, as least squares) now.  Pre-smoothing the series (3 or 5 mm FWHM, as mcflirt and
SPM smooth) and the intensity scale were measured and are not the cause.

Along the way, `CAT_VolumeReg` sorted all residuals twice per iteration for the MAD (now Hoare
selection, 2.9x faster, bit-identical), rebuilt the reference pyramid per call (now
`CAT_VolumeReg_pyramid()`), and every libCAT reader left `sto_xyz` zero for qform-only files
(now `set_world_matrix()`: the sform, else the qform -- a qform-only pair used to register to
the identity, silently).

**The Gauss-Newton step of `CAT_VolumeReg` was undamped**, so directions the images do not
determine moved freely.  On a noisy spherical phantom the motion-free volumes, which start from a
moved neighbour's estimate, ended with the object up to 238 mm away (a third of them beyond
0.5 mm), and a 40-volume motion-free series came out 61 mm off.  A Levenberg-Marquardt floor of
1e-3 x diag(A'WA) stops this (object within 0.26 mm at every noise level tried; a floor of 1e-6
does not); a step that keeps less than half of the overlap or doubles the weighted residual is
solved again with more damping.  A strict "the cost must not rise" test was tried and dropped:
the residual of noisy images follows the sub-voxel offset, because trilinear interpolation
averages the moving image's noise, and refusing every rise stopped registrations early (0.10
instead of 0.07 mm on the realign test phantom).  Where the images determine the motion nothing
changed: 7 phantom scenarios x 20 seeds (thin slabs, 7 mm / 0.15 rad starts, noise, gain) agree
within 1e-4 mm, and a real run lies 0.0001 mm from the undamped one at the same speed.  The
rotation about a symmetric object's centre stays noise-driven, for mcflirt too (median 22 deg
for mcflirt, 39 deg here over 40 motion-free volumes): `.par` rotations and FD of spherical QA
phantoms mean nothing, though the images are realigned.

**The Powell line searches of BBR and the NMI path gave up when both trial steps were
uphill** -- the one case where the minimum is bracketed -- so any parameter within a step of its
optimum stayed put (0.5 mm / 0.005 rad for BBR after its grid search; 28 of 60 NMI parameters
stayed exactly at 0 in a test).  With Brent on [-step, step], NMI went from 0.87 to 0.05 mm on
same-modality pairs and BBR from 0.37 to 0.21 mm on BOLD-like images synthesised from the MNI
template's tissue maps (better in all 8 trials), at about 1.7x the BBR run time.

**Affine BBR (`-dof 9/12`, `cat_surf.bbreg(dof=)`) refines the rigid result** with scales and
shears about the centroid of the cortex vertices (`CAT_AffineParams`: M = T R T(c) K T(-c), K
upper triangular); the grid search and the NMI init stay rigid, and the 6-DOF path is bit
identical to before (one Powell now serves 6, 9 and 12 parameters).  On `test_bbreg`'s phantom
9 DOF recover scales of 3-4% within 0.18 mm (rigid: 1.9 mm) and 12 DOF shears within 0.14 to
0.33 mm, depending on the noise seed (0.29 for the test's).
**The BBR cost is biased for scales**, which a rigid transform hides: the contrast peaks where
the boundary lies midway between the WM and GM samples, and around a closed surface only a
scale can move it everywhere at once.  With the 2 / 1 mm sampling the scales came out 1% too
large, symmetric sampling removed that, and tissue brighter than GM beyond the ribbon (CSF in
BOLD) added 1.5% more.  bbregister's --9/--12 use the same cost.  That bias belongs to the
sampling, not to the form of the cost: on the phantom the cost that took either sign of the
contrast and the signed one (next paragraph) give +0.89% and +0.89% at 2 / 1 mm and -0.04%
at 1.5 / 1.5 mm.  On real data the form decides whether a scale is seen at all -- see there.

**The cost is that of Greve & Fischl (2009): `mean(1 - tanh(slope * c))`, signed.**  Until
cat-surf 1.2.0 it was `mean(1 - tanh^2)`, which takes either sign of the contrast (#45).  That
made `-t1` / `-t2` / `invert_contrast` and the contrast detection no-ops (byte-identical
matrices), and it counted a reversed contrast as aligned: at bbregister's position on sub-01's
BOLD reference 81% of the vertices have the expected sign and 15% a strongly reversed one;
4 mm off the sign is at chance (51.5%).  Measured on sub-01 with recon-all's / T1Prep's white
surfaces, one subject:

| | `tanh^2` | signed |
| --- | --- | --- |
| T1w against its own surfaces (truth: identity) | 0.158 / 0.076 mm | 0.056 / 0.053 mm |
| BOLD, 6 DOF: distance to fMRIPrep's bbregister | 0.19 / 0.31 mm | 0.10 / 0.17 mm |
| BOLD, 6 DOF: distance to fMRIPrep's FLIRT-BBR | 0.27 / 0.38 mm | 0.22 / 0.33 mm |
| 24 raw volumes, spread after undoing the motion (recon-all's) | 0.054 mm | 0.044 mm |
| BOLD, 9 DOF: mean scale | +0.01 / +0.24% | -1.31 / -1.55% |
| BOLD, 9 DOF: distance to `bbregister --9` | 0.99 / 1.15 mm | 0.32 / 0.26 mm |
| 20 starts up to 10 mm / 6 deg, direction given | 20 / 19 converge | 20 / 20 |

**9 DOF is where it matters.**  `bbregister --9` (FreeSurfer 8.1) finds scales of 0.985 /
0.986 / 0.977 along x / y / z on that run, FLIRT's BBR 0.986 / 0.985 / 0.983, and FLIRT's
volume-based 9-DOF registrations, which share nothing with BBR, -0.7% (NMI) and -2.3%
(correlation ratio) on average -- they end 3-5 mm from the boundary-based results, so only
their sign and size count.  The signed cost gives 0.990 / 0.993 / 0.978; `tanh^2` gave 1.002 /
1.007 / 0.991 and missed the scale.  With true scales of 1 both stay within 0.3% on the T1w
and within 0.6% on synthetic BOLD, the signed one 0.1-0.35% lower.  At 6 DOF the gain is not
proven for BOLD: both references use the signed form themselves, and on synthetic BOLD with a
known transform the signed cost is 0.03-0.06 mm *worse* (0.13-0.14 against 0.08-0.10 mm).
Those images do not model what the two forms differ in, though -- under 1% of their vertices
have a reversed contrast, against 15-17% on the real BOLD -- so they do not settle it either.
A steeper slope does not help (1.5: 0.18 mm), nor FreeSurfer's `--ignore-neg` form, which lies
in between.

**The direction is found after the registration, not at the start** (`invert_contrast` -1,
the default).  `CAT_BBReg_detect_contrast()` at the start position is right only within about
3 mm of the solution: for 2 of 21 starts on that BOLD, with either set of surfaces, and
otherwise below its 1% threshold or of the wrong sign.  The signed cost with the wrong
direction ends on the boundary of opposite polarity, about 7 mm off -- which is what the
one-line change to the signed cost does on its own (19 of 21 starts lost).  So without a
direction `CAT_BBReg_optimise()` runs the grid search and Powell with `tanh^2`, which needs
none, reads the direction there (the sign of `1 - cost`), and refines with the signed cost:
21 / 21 and 20 / 21 starts converge, the one miss being a 10.9 mm start that `tanh^2` alone
misses too, at +11% run time (18.7 -> 20.8 s; 18.2 s with `-t2`), and the result is that of
the direction given within 0.01-0.02 mm.  Choosing the direction in the grid search instead
(the better of the two polarities at each grid point, which costs nothing) lost 3 and 7 of
those starts.  Below a mean saturated contrast of 0.2 (`CAT_BBREG_MIN_CONTRAST`; a registered
BOLD reaches 0.5-0.56, a T1w 0.98, a failed registration 0.06) the `tanh^2` result is kept
with a warning, because a wrong direction is worse than none.  The contrast is read at a slope
of 0.5 whatever `-slope` is, or a flat slope would put a clear contrast below the threshold.  `CAT_BBReg_cost_matrix()` takes
the same convention: a negative `invert_contrast` is the cost without a direction.  The
detection function stays as a diagnostic for a volume that is already registered; neither
front-end calls it.  A wrongly given direction cannot be flagged afterwards: `-t1` on that
BOLD ends 6.5 mm off at a cost of 0.83, below the 1 of no contrast.

No vertex inside the volume costs `CAT_BBREG_COST_EMPTY` (10, as in mri_segreg), not 1, which
is the cost of no contrast.  If that holds at the start and everywhere in the grid search,
`CAT_BBReg_optimise()` returns it with the parameters unchanged, `CAT_SurfBBReg` exits with an
error and `cat_surf.bbreg` raises; the first corner of the grid used to come back as the
result, because every position tied.  The cost is still the mean over the vertices inside, as
FreeSurfer's: on a 35 mm slab of that BOLD their share stays at 37-42% over +-20 mm, so there
is nothing to gain by leaving -- unless the direction is wrong, in which case the surface of
`test_bbreg` runs 100 mm out of its volume.

**One set of BBR defaults: `CAT_BBRegOptionsInit()`**, shared by CAT_SurfBBReg and
`cat_surf.bbreg`; the smoke test fails if the binding's signature drifts from it.  They had
drifted: the binding, added 21 minutes after the CLI was tuned (cc99536, 2026-05-10), kept a
+-15 mm grid in 5 mm steps, tol 1e-5 and one fwhm (0) for both stages.  On BOLD-like images
synthesised from sub-01's tissue maps with a known transform (8 trials per cell), the +-4 mm
grid in 1 mm steps failed less from the header with up to 10 mm / 6 deg motion (worst trial
9.8 instead of 28 mm at a WM distance of 2 mm).  **WM is sampled 0.5 mm inside the surface,
not bbregister's 2 mm.**  2 mm doubled the error with T1Prep's surfaces (0.072 vs 0.047 mm,
with 3x noise 0.140 vs 0.058 mm; a 2x2 ablation pins it on wm_dist) and changed nothing with
FreeSurfer's (0.104 vs 0.109 mm); on sub-01's real BOLD it moved the result from 0.48 to
0.31 mm from bbregister with T1Prep surfaces (0.24 vs 0.26 mm with recon-all's).  The price is
capture range: from the header with up to 10 mm / 6 deg the worst trial went from 9.8 to
44.8 mm with recon-all surfaces (13.5 mm with T1Prep's), while with the NMI initialisation no
trial failed at either distance.  All of this was measured with the `tanh^2` cost.  With the
signed one the WM distance matters less on synthetic images with a known transform (0.064 /
0.087 mm at 0.5 / 2 mm with recon-all's surfaces, 0.247 / 0.215 mm with T1Prep's, where
`tanh^2` went from 0.059 to 0.431 mm), so 0.5 mm stays; it has not been repeated on real data.

## Geodesic shooting (`CAT_VolShoot`, CAT12/CAT26's optimised shooting)

`CAT_VolShoot` (library `Include/CAT_GeodesicShoot.h`, `cat_surf.vol_shoot`) is CAT26's geodesic
shooting, `run_Shooting` and `regsetup` of `cat_main_registration.m`, in C. It registers GM/WM maps
to the five `Template_*_GS` shooting templates on a grid refined from 2.5 mm to the template
resolution, with CAT's early level switching and CAT's safeguards: a class of its own for very large
ventricles, the filtering of Jacobian hot spots, and lesion masking. `regstr` 4 runs SPM's default
schedule instead. Defaults live in `CAT_VolShootOptionsInit()`; the Python keywords left at `None`
keep them.

**The defaults are not CAT's.** They are `regstr` 1 (every scheduled iteration) and `reg_scale` 0.5
(half of CAT's regularisation), the setting with the best label accuracy in T1Prep's Mindboggle
evaluation. CAT itself runs `regstr` 0.5 and `reg_scale` 1, and the CAT26 reproduction below uses
those. Measured on 20 subjects (LOO Dice):

| setting | Dice | Jacobian p1-p99 | time |
| --- | --- | --- | --- |
| CAT's | 0.742 | 0.61-1.31 | 13 s |
| default | 0.770 | 0.54-1.45 | 30 s |

At equal Jacobian spread, CAT's 1 mm templates gave no better Dice than its 1.5 mm ones, at three
to seven times the time.

**The regulariser's voxel size is the template's** (`reg_vx` <= 0). CAT always takes its TPM's
1.5 mm, which equals the template's for its 1.5 mm series. On a 1 mm series CAT's choice weakens
the regularisation: with 1 mm, 1 mm templates match 1.5 mm with `reg_scale` 0.25. Pass `reg_vx`
1.5 to reproduce CAT exactly.

It is three layers:

- **`3rdparty/spm_shoot/`**: SPM26's C behind `spm_diffeo`, `spm_bsplinc` and `spm_bsplins`, vendored
  with documented modifications (README there). Include only `spm_shoot.h`; the `shoot_*.h` headers
  rename SPM's generic symbols by macros.
- **`Lib/CAT_Cat12Utils.c`**: CAT12's MATLAB helpers as the safeguards call them (`cat_vol_smooth3X`,
  `cat_vol_div`, `cat_vol_morph` l/d/o/ldc/ldo, `cat_vol_localstat`, `cat_vbdist`). libCAT's own
  `localstat3` and distance transforms do not reproduce them.
- **`Lib/CAT_GeodesicShoot.c`**: CAT's driver plus the MATLAB-level parts of SPM's Shoot toolbox
  (`spm_shoot_update`, `spm_shoot3d`, and `spm_shoot_greens` through FFTW).

Everything was checked against CAT26 itself:

- **SPM primitives:** bit-identical to the SPM26 mex for every thread count
  (`tests/spm_shoot_reference/`).
- **CAT12 helpers:** voxel-identical to MATLAB except smoothing, which differs by float rounding
  (`tests/cat12_utils_reference/`).
- **End to end:** on 20 Mindboggle subjects (T1Prep's affine GM/WM maps), with CAT's settings
  (`regstr` 0.5, `reg_scale` 1, `reg_vx` 1.5), the deformations agree with CAT26's MATLAB run to
  7.6e-5 voxels, and the label Dice is identical.
- **Speed:** 37 s single-threaded and 12 s with 8 threads on an M2 Ultra, against 68 s for
  single-threaded MATLAB. Results do not depend on the number of threads.

Things that are easy to get wrong:

- **No floating-point contraction.** SPM's mex files contain no fused multiply-add. `libspmshoot.la`
  is built with `-ffp-contract=off`, which GCC needs; clang honours the pragma in `shoot_types.h`.
  The driver sets the pragma too, because MATLAB does not fuse either.
- **Zero the accumulated outputs.** SPM adds into the outputs of `kernel`, `push`, `pushc` and
  `pushc_grads`, and the fmg scratch must be zero as well. MATLAB's gateways hand them zeroed
  arrays; forgetting this broke every shooting step after the second.
- **No concurrent calls.** The primitives thread internally (`spm_shoot_set_threads`, 0 = serial)
  and must never be called from several threads at once.
- **Mirrored grids.** CAT's corner logic (`if tmpbb(1)<tmpbb(2)`, swap) orders the registration
  grid like a LAS image, so for any other orientation it mirrors the template grid. Outputs are
  reordered through `Mads`.
- **CAT's own quirks are kept.** `extdt` uses MATLAB's matrix division, so in effect it tests
  `max(dt)`. The hot-spot loop takes `div(u(:,:,:,1))` three times. `rred(ti)` is the first column.
- **MATLAB references need double or uint8 input.** `run_Shooting` must get its `Ycls` as double or
  uint8, never single. `single(Ycls{k1})` does not copy a single array, and `spm_smooth` writes in
  place, so the maps get smoothed cumulatively over the levels. This cost 0.003 Dice before it was
  found.

## Unified segmentation (`CAT_VolUnifiedSeg`, SPM's model with shooting)

`CAT_VolUnifiedSeg` (library `Include/CAT_UnifiedSeg.h`, `cat_surf.vol_unified_seg`,
`cat_surf.cli.vol_unified_seg`) is SPM's unified segmentation as CAT runs it
(`cat_spm_preproc_run.m`, `cat_spm_preproc8.m`, `cat_spm_preproc_write8.m`, `spm_maff8.m`), in C,
for one channel and with mixtures of Gaussians only. Its priors are a **shooting template series
of six classes** (GM, WM, CSF, bone, soft tissue, air; `Template_0..4_GS.nii`, no TPM), deformed
onto the image by geodesic shooting on the five levels of `CAT_VolShoot` instead of SPM's
small-deformation model. Outputs: the six class maps (optionally with SPM's MRF, and by default
with its cleanup of the brain classes), a label map with partial volumes, the fractions of all six
classes (those of bone, soft tissue and air from a model of their own only with `-pve-head`), the
bias-corrected image, `y`/`iy`/Jacobian, and the parameters as JSON (what SPM keeps
in `*_seg8.mat`). Defaults live in `CAT_UnifiedSegOptionsInit()`; Python keywords left at `None` keep
them (`cat_surf.vol_unified_seg_defaults()` reports them).

**How the two parts are coupled.** `CAT_VolShootFit()` runs the grids, schedule and safeguards of
`CAT_VolShoot` with a *data model* (`CAT_VolShootModel`) in place of fixed tissue maps: a callback
hands it the likelihoods of the classes on the registration grid. At a template voxel the
posterior is `q_k = w_k mu_k f_k(y) / sum`, the gradient is that of the multinomial term with `q`
for the pulled maps, and the multinomial Hessian bounds the true one from above -- so every
Gauss-Newton step is an EM step for the deformation. Between the steps the Gaussians, class
weights and bias field are re-estimated on image voxels `samp` mm apart, as SPM does, with the
priors pulled through the inverse of the current deformation (`spm_invdef` on that lattice).
`CAT_VolShoot` itself is untouched: `y`, `iy` and the Jacobian are bit-identical to before.

Measured on 20 T1 images (`~/Dropbox/T1`: 0.5-1.3 mm, 1.5-7 T, six storage orientations,
skull-stripped, defaced, a hydrocephalus, an infant), against `cat_spm_preproc_run` with SPM's TPM
in MATLAB R2023b. Dice is against CAT's `p0` on the nine images that have one -- **not an
independent truth**: the templates stem from CAT segmentations, SPM's TPM does not.

| | GM | WM | CSF | time per image |
| --- | --- | --- | --- | --- |
| SPM (`cat_spm_preproc_run`) | 0.880 | 0.910 | 0.774 | 35-117 s, median 70 |
| **`CAT_VolUnifiedSeg`** | **0.891** | **0.933** | **0.775** | 16-24 s, median 19 (6 threads) |
| ... with `-sanlm` | 0.895 | 0.935 | 0.781 | +3-9 s |
| ... with `-sanlm -noise 0.02` | 0.898 | 0.939 | 0.788 | +3-9 s |
| ... class weights free as in SPM (`-wp-reg 0`) | 0.843 | 0.909 | 0.737 | |

Better than SPM for GM in 6 of 9 images, WM in 9, CSF in 6; worse on a motion scan (ADHD200, GM
0.85 vs 0.88), an R1 map (Aarhus) and an averaged scan. The label map has a lower RMSE against
CAT's `p0` than SPM's posterior mean on 8 of 9 images (0.157-0.383; Aarhus 0.264 vs 0.256). One
image took 52 / 19 / 14 s with 1 / 4 / 8 threads before the cleanup, which adds 0.5 s on a 1 mm image
(IXI) and 4.1 s at 0.5 mm (yv98), the extra pass over the posteriors it needs included; `-pve-head`
adds 0.3 and 1.5 s more. Results are bit-identical for every thread count
(sums are kept per slice), with the MRF and the cleanup too.

Over all 20 images the hard labels of the two agree with a Dice of 0.83 / 0.89 / 0.72 (GM, WM,
CSF) and 0.53 / 0.76 / 0.94 (bone, soft tissue, air). Where they disagree most, SPM is the one
that failed (checked by eye): it labels most of the cortex of the hydrocephalus (4397) as CSF,
and its **bone class is empty** in sbg52, sii39 and Schneider sub-03 (14-46 ml against 650-770 ml
here; the skull is soft tissue or CSF there). Two things to know before using the bone class: the
eyes come out as bone (as dark as bone, and the templates hold little CSF there, where SPM's TPM
does), and below the templates dark noise is labelled bone (002: 1718 ml) -- restrict it to the
field of view of the templates. This SPM is `cat_spm_preproc_run` with its defaults, without the
preprocessing (APP) that CAT puts in front of it.

### The class weights must not be free (`wp_reg`)

The one finding that decides whether this works. With SPM's free class weights the Gaussians come
out as SPM's (avg_rTrioTim: GM 139 +- 16 vs 135 +- 17, WM 180 +- 6.6 vs 178 +- 6.7), but the weights
do not: SPM ends at GM : WM : CSF = 0.32 : 0.24 : 0.24, this code at 0.14 : 0.05 : 0.41. SPM's TPM was
made with the same model, so its priors match what a single Gaussian per tissue classifies. The
shooting templates give WM what that Gaussian leaves to GM (partial volumes), the free weights
compensate by turning WM down three- to fourfold, and the deformation then follows the
misclassification -- more shooting iterations made it *worse* (`-regstr 1`: mean Dice 0.798,
ADHD200 GM 0.52). Holding the weights near 1/6 fixes all of it. `wp_reg` gives pseudo-counts of
that multiple of the prior mass of every class (scale-free, unlike SPM's `wp_reg` of one voxel):

| `wp_reg` | 0 | 0.1 | 0.25 | **0.5** | 1 | 2 | fixed |
| --- | --- | --- | --- | --- | --- | --- | --- |
| mean Dice (9 images) | 0.830 | 0.857 | 0.864 | **0.865** | 0.865 | 0.864 | 0.864 |

Fixed is best for young brains (IXI 0.933 vs 0.927), a little freedom for atrophy (ADNI_005: 0.885
fixed, 0.922 at 0.5, 0.934 at 0.25): the brain has more CSF than the template. With the weights
held, `-regstr 1` no longer hurts (0.867) but doubles the time, so the default is 0.5. More
Gaussians for GM and WM (`2 2 2 3 4 2`) help with free weights (0.854) but not with held ones.

### No floor under the priors: holes in white matter

SPM adds `tiny` = 1e-4 to every prior, and CAT's shooting templates carry a floor of 1e-4 in every
class. Inside the brain that turns bone, soft tissue and air into outlier classes: white matter
more than about 4.5 SD above its Gaussian -- gyral crowns next to a coil element, where the bias
field is steeper than its basis allows -- has a likelihood ratio of over 1e4 for the broad
soft-tissue Gaussians and became soft tissue, i.e. label 0 inside white matter. On HR075 that was
101 voxels by default and 863 (47 clusters, up to 233 voxels) with `-sanlm`, which narrows the
WM Gaussian. The floor of every class (its minimum over the template) is now subtracted before
the priors are renormalised, and `TPL_TINY` (1e-9) only keeps the logarithm finite: in CAT's pure
WM (p0 >= 2.95, 993k voxels) the share classed as soft tissue went from 0.003% / 0.12% (`-sanlm`)
to 0, against 0.016% for SPM, and voxels up to 8 SD above the WM mean keep a label of 3.0. What is
left (40-49 voxels, clusters of up to 13) sits in the medulla, where CAT's label is 2.3-2.4 too.
`test_bright_white_matter` puts voxels 5.6 SD above white matter: all of them lost with the
floor (mean label 0.02), none without. The mean Dice of the nine images rose by 0.003 (ADHD200 GM
+0.029).

### Affine registration

`spm_maff8` (mutual information of intensity and class), but SPM's two starts are not enough.
Shifting the header by 40-100 mm or tilting it by 20-30 deg, the first version -- header origin
and centre of mass, the better *coarse* result refined -- failed on IXI (tilted head: 100 mm off)
and picked a wrong optimum for 002 (1.17 bits where 1.39 is reachable); sii39 was caught at a zoom
of 1.12 instead of 1.32. Now 12 coarse starts (header origin, and the top 130 mm of the head put
onto that of the template -- independent of how much neck is in the field of view -- straight and
tilted +-20 deg, each at zoom 1, 1.2, 1.4), of which the best three *different* solutions are
refined and the best final one is kept: 0.7-1.3 s, and every shift, tilt and combination tested
returns within 1.7 mm of the unperturbed solution on three images. Not covered: a header whose
voxels are 20% too small (zoom beyond the starts and the `mni` prior), and infants.

CAT26's centre of mass is three more starts (`cat_vol_set_com.m`: the voxels brighter than the
median of those at least as bright as the median, put onto [0 -20 -15] mm; `cat_run_job.m` uses it
as the only start of its first `spm_affreg`). Over 6 subjects x 9 variants -- 40 and 80 mm of the
neck cropped, 10 and 20 mm of the head top cropped, 100 mm of empty field added below, header
shifts and tilts -- the result was the same within 0.2 mm in 52 cases, improved once (IXI, header
shifted 60 mm with 60 mm of neck cropped: 5.7 -> 2.7 mm) and was never worse. The head-top anchor
already does what the centre of mass does for a multi-start search, without depending on how much
neck is in the field of view; the extra starts cost about 0.15 s. Cropping 80 mm of a 180 mm field
of view leaves IXI 8 mm off with either start, because the lower brain is gone.

### The affine registration slipped a layer (`tpl_affine`, `affine_weight`)

On the 20 images where the segmentation was worst in a comparison of methods (HBN children, IXI,
ADNI and OASIS with atrophy, the hydrocephalus, PIN, NIH, Wayne, and five skull-stripped images:
four Rusak phantoms and INDI) most failures were one failure. The mutual information of intensity
and class does not know which class is bright. With the very smooth template 0 and every voxel
counted alike it accepts a solution with the layers of the head one too far out: the bone class
on the bright scalp, the CSF class on the dark skull, soft tissue on the background noise, and a
brain 10-40% too large (a child: zoom 1.04 where about 1.15 is right, TIV 1795 ml against 1283).
Nothing after the affine registration mends it: `wp_reg` 0, `reg_scale` 0.25 to 2, `regstr` 1,
more Gaussians, `affreg subj`, added noise, `samp` 2, `lowres` 4 and 8 shooting iterations all end
with the same wrong layers, and forcing the zoom up by 10-15% fixes them.

Two changes to the registration do, and both are the default now. `tpl_affine` 1 registers to
template 1 instead of 0 (the shooting still starts on template 0; starting it on template 1 or 2,
`tpl_first`, adds nothing: 0.835 and 0.836 against 0.835). `affine_weight` weights every voxel by
its class, 6 : 5 : 4 : 3 : 2 : 1 for GM, WM, CSF, bone, soft tissue and air as CAT-SPM's
class-weighted refinement does; here the weights follow the template at every trial transform and
are scaled to a mean of 1 over the voxels used, so that the starts stay comparable (CAT-SPM holds
them fixed during a call). Mean over the 20 images; Dice of the rounded label against the best
method of the comparison, which is no truth; reference: Dice against the truth of the four
phantoms and accuracy on sparse expert labels of three images:

| | \|log TIV ratio\| mean (max) | Dice CSF / GM / WM | mean of the three (worst image) | reference |
| --- | --- | --- | --- | --- |
| before | 0.119 (0.342) | 0.656 / 0.809 / 0.884 | 0.783 (0.620) | 0.792 |
| template 1 for the affine | 0.047 (0.192) | 0.744 / 0.854 / 0.907 | 0.835 (0.626) | 0.807 |
| class weights | 0.043 (0.144) | 0.748 / 0.861 / 0.913 | 0.841 (0.671) | 0.795 |
| **both** | 0.037 (0.162) | 0.753 / 0.862 / 0.912 | 0.843 (0.707) | 0.810 |
| ... and the vote on grey matter (below) | 0.037 (0.162) | 0.759 / 0.872 / 0.916 | 0.849 (0.707) | 0.815 |
| ... and `wp_reg` 0.1, `ngaus 2 2 2 3 4 2` | 0.032 (0.154) | 0.780 / 0.892 / 0.928 | 0.867 (0.732) | 0.843 |
| ... the vote, skull-stripped images and CAT-SPM's denoising (below): **the default** | 0.033 (0.155) without the phantoms | 0.762 / 0.883 / 0.921 | 0.855 (0.724) | 0.897 |

The weights fix two images that template 1 alone does not (ADNI_023_S_0093: TIV ratio 1.20 ->
1.05; NIH1488: 1.10 -> 1.03). On the nine control images with a CAT `p0` the default is where it
was (Dice 0.739 / 0.899 / 0.941 and RMSE 0.300 before, 0.738 / 0.900 / 0.941 and 0.296 now), and
the run time is unchanged (18.1 s both on IXI, six threads). Weaknesses: the motion scan
(ADHD200) is worse with the weights (GM+WM Dice 0.885 -> 0.875, RMSE 0.400 -> 0.434) and better
with template 1 alone (0.890, 0.355) -- one image. And the weighted registration aligns the
brain, not what lies outside it: on the test phantom a grey-matter island beside the head is no
longer put on that of the templates, while the brain is recovered better (Dice of GM 0.980
against 0.953); `test_cleanup` uses the unweighted registration for that reason.

The default is also the one least dependent on the header. Four images (IXI, ADNI_005, an HBN
child, NIH1488), each with its header shifted by 40-80 mm, tilted by 15-20 deg or both in six
ways; the largest distance of the corners of a 160 x 200 x 160 mm box between the registration of
the moved image, taken back, and that of the image as it is (affine pass: `samp` 8, `lowres` 6, no
bias field):

| | largest | more than 5 mm off |
| --- | --- | --- |
| before | 10.5 mm | 3 of 24 |
| template 1 for the affine | 9.1 mm | 3 of 24 |
| class weights | 2.5 mm | 0 |
| **both** | 2.1 mm | 0 |

The three failures are NIH1488 with a tilted header, with and without template 1; before, the
child also sat at the slipped solution (zoom 1.038 against 1.14-1.16) and moved by up to 3.5 mm.

`wp_reg` 0.1 with `ngaus 2 2 2 3 4 2` is not the default. Freer class weights and two Gaussians
for GM and WM gain on atrophy and lose elsewhere. On top of the default, problem images: 0.855 ->
0.869 and reference 0.897 -> 0.906 (hydrocephalus 0.724 -> 0.818, ADNI_023 0.816 -> 0.873, OASIS
AD 0.802 -> 0.874; INDI 0.857 -> 0.800). On the 20 control brains:

| | default | `wp_reg` 0.1, `ngaus 2 2 2 3 4 2` |
| --- | --- | --- |
| Dice against CAT's `p0` (9 brains), CSF / GM / WM | 0.752 / 0.905 / 0.945 | 0.729 / 0.886 / 0.942 |
| RMSE of the label (9) | 0.283 | 0.299 |
| volumes against CAT26 (19), mean \|log ratio\| CSF / GM / WM | 0.204 / 0.072 / 0.077 | 0.243 / 0.082 / 0.059 |
| ... mean log ratio (bias) CSF / GM / WM | +0.03 / -0.07 / +0.06 | +0.11 / -0.07 / +0.02 |
| ... GM/WM ratio | 0.129 | 0.102 |

It brings the white matter volume and the GM/WM ratio closer to CAT26 and takes grey matter and
CSF further away; voxel by voxel it is worse on the R1 map (GM+WM 0.919 -> 0.843), the motion
scan (0.879 -> 0.859) and both sub-millimetre scans (RMSE 0.292 -> 0.314 and 0.248 -> 0.256), and
better by 0.003 on IXI and ADNI_005. Against the volumes of T1Prep 0.9.0 (18 brains, not
independent: it runs this code) it is worse in every tissue. Either change alone is worse than
both: `wp_reg` 0.1 breaks the hydrocephalus (0.707 -> 0.573 before the vote existed), two
Gaussians with `wp_reg` 0.5 cost the controls 0.009 of GM Dice for 0.003 on the problem images.

### Bias field: splines or DCT, solved without the matrix

`-bias-model spline` (default) uses cubic B-splines with knots `0.75 biasfwhm` apart and
independent coefficients of precision `biasreg h^3`: SPM's prior (a Gaussian-smoothed field of
that FWHM) with basis functions of compact support, so `biasfwhm` and `biasreg` keep their
meaning, and unlike the DCT the model does not change with the field of view. `dct` is SPM's.
Either way the Gauss-Newton system is never formed: it is solved by conjugate gradients through
the separable basis (the dense DCT system of 12^3 coefficients cost a 24 MB matrix and a
1.7 Gflop Cholesky per update). The CG result reproduced the dense one to all printed digits.

Accuracy is the same: mean Dice 0.863 (spline) vs 0.865 (DCT), single images differing by up to
0.03 either way; the spline needs half the CG iterations. N4's histogram sharpening has no place
here -- the mixture model already supplies the bias-free target. Its coarse-to-fine schedule is
the next section.

### The bias field from coarse to fine (`bias_levels`)

With `bias_levels` n the knots of the spline start 2^n times as far apart as `biasfwhm` asks for,
and the spacing is halved at the start of each of the next n shooting levels: the field is
carried over to the finer spline by least squares, and the estimation runs eight more passes.
The prior is the usual one on the whole field, so the last level minimises the same function as
the direct fit; what differs is the path, and with it the optimum. 40 more iterations on the
finest level do not lead back (label RMSE 0.1291 -> 0.1289, direct 0.138). The DCT ignores it.
**Default 2, with a `biasfwhm` of 45 mm**, in `CAT_UnifiedSegOptionsInit()` and so in
`CAT_VolUnifiedSeg` and the binding, and in `CAT_SegmentOptionsInit()`. The library had 60 mm and
the direct fit until cat-surf 1.2.6. T1Prep names every setting whose default
changes here (`UNIFIED_SETTINGS`), so that its results do not move with the library: a new default
has to be named there too, and its cat-surf requirement raised. `bias_levels` 2 and `pve_gm_tol`
0.32 are named since after 0.9.8, which needs cat-surf 1.2.7.

A first test (mean Dice 0.861 against 0.862, 60 mm) had it removed. Six simulated scans with known
truth (t1sim), mean label RMSE in the brain:

| `biasfwhm` | direct | coarse to fine |
| --- | --- | --- |
| 45 mm | 0.1634 | **0.1607** |
| 30 mm | 0.1711 | 0.1642 |
| 20 mm | 0.1747 | 0.1671 |

Most of the gain is the atrophic anatomy (ADNI_014 at 45 mm: 0.138 -> 0.129). Ten real scans through
T1Prep, MAE of the thickness in mm:

| | 45, direct | **45, coarse to fine** | 30, direct | 30, coarse to fine | 20, coarse to fine |
| --- | --- | --- | --- | --- | --- |
| CAT26 (10 scans) | 0.338 | **0.335** | 0.361 | 0.363 | 0.388 |
| FreeSurfer 8 (7 scans) | 0.451 | **0.448** | 0.453 | 0.451 | 0.466 |

- **On real scans the gain at 45 mm is not measurable.** The MAE over 18 scans (the motion scan, the
  infant and the hydrocephalus included) is 0.359 / 0.358 against CAT26, and over nine scans 0.451 /
  0.449 against FreeSurfer 8. A few scans move by 0.02-0.03 mm in either direction, and that is
  mostly not the bias field: the label map moves the crop box of a hemisphere by a voxel, and PBT
  depended on the box then (*The box around the hemisphere*). In the 18 hemispheres whose
  box is the same in both runs coarse to fine is 0.002 mm closer to CAT26 (0.3186 -> 0.3165, SD of
  the difference 0.006; better in 12, worse in 5); in the 18 others the difference is +0.003 with
  an SD of 0.015. The table above carries that noise too, and its runs penalised the change of the
  field on the finer levels instead of the whole field (label maps 0.005-0.008 apart). The case
  for the schedule is the known truth of the simulated scans; the real ones say that it does no
  harm.
- **It does not make a smaller FWHM usable.** What it saves at 20 and 30 mm on the simulated scans
  does not carry over to real ones, whose tissues have regional contrast of their own.
- A prior 30 or 100 times stronger on the finer levels only makes the field stiffer: 30 mm with a
  factor of 30 has 0.1604 on average, but the scan with a strong local field goes from 0.198 to
  0.221, and to 0.288 with a factor of 100.
- **On the grid of the image it is a tie, except for the motion scan.** `CAT_VolUnifiedSeg` with the
  defaults, the seven scans whose CAT `p0` is still there (that of HR075 was overwritten), Dice of
  CSF / GM / WM and label RMSE:

  | | Dice | RMSE | ... without ADHD200 | ADHD200 |
  | --- | --- | --- | --- | --- |
  | 60 mm, direct (the default until 1.2.6) | 0.738 / 0.898 / 0.945 | 0.303 | 0.275 | 0.470 |
  | 60 mm, coarse to fine | 0.733 / 0.894 / 0.943 | 0.313 | 0.274 | 0.545 |
  | 45 mm, direct | 0.738 / 0.898 / 0.946 | 0.301 | 0.276 | 0.446 |
  | **45 mm, coarse to fine** | 0.739 / 0.898 / 0.945 | 0.305 | 0.274 | 0.491 |

  The volumes move more than that where there is no `p0` to judge them by: ADNI_AD has 583 / 481 ml
  of GM / WM with the old default, 630 / 435 with 45 mm and 552 / 535 with 45 mm from coarse to
  fine; Schneider sub-03 goes from 675 / 505 to 694 / 488 ml.
- The overall brightness of the corrected image is not fixed by the model and varies more: white
  matter ends at 0.905-0.988 of the original (direct 0.947-0.987) on the simulated scans at 45 mm.
  The field is as even, and every later step normalises.

### Noise for the estimation (`noise`), SANLM first (`sanlm`)

A noise-free image makes the model degenerate, as known: on a phantom built from a segmentation
(one intensity per class, mixed at the boundaries) the WM Gaussian collapses to SD 1.4 while GM
takes every partial volume (SD 26). `noise` adds Gaussian noise to the image the parameters are
estimated from until its noise SD (median absolute Haar detail / 0.6745) reaches that fraction of
the 1-99% intensity range; an image that is noisier already is left alone, and the segmentation
is always computed from the image without it, with the variances the noise gave. The noise is
measured on the image it is added to -- the filtered one where the parameters come from it
(`est_filtered`); it used to be measured on the image as it came, which reads the noise the
filter has removed and adds too little:

| phantom, `noise` | 0 | 0.01 | 0.02 | 0.05 |
| --- | --- | --- | --- | --- |
| Dice GM / WM | 0.917 / 0.892 | 0.952 / 0.988 | 0.964 / 0.994 | 0.976 / 0.986 |

The noise estimate reads structure as noise when voxels are coarse against the anatomy (1.9% on
the 3.6 mm test phantom, 0.07% on the 1 mm one), so less is added there than asked for.

**`sanlm` filters the image that is segmented, not the one the parameters come from.** Estimated
from the filtered image, the Gaussian of white matter got too narrow against that of grey matter,
which partial volumes keep wide, and the result was worse than without the filter (mean Dice
0.860 against 0.866); estimated from the image as it came, and segmenting the filtered one, it
is 0.870 -- the same as adding matched synthetic noise to the filtered image, and `-rician` makes
no difference. The affine registration uses the unfiltered image too. `-noise 0.02` helps the
nearly noise-free averaged scan (GM 0.857 -> 0.896) but costs ADNI_005 (0.898 -> 0.885); 0.015 and
0.01 sit in between. With nine images that is no basis for a default, so it stays off.

**The noise is added before the affine registration**, which reads the estimation image with
its added noise (the anchors of its starts and both of its lattices), on the grounds that an
image without noise is as degenerate for the joint histogram of intensity and class as for the
mixture. With `noise` 0 the estimation image is the image as it came, so nothing changes without
the option. The one measurement of the effect does not show a gain. HR075 (0.75 mm) and three
simulations of it on its own grid, the header unmoved and moved seven times by up to 40 mm with
tilts of up to 15 deg, T1Prep's affine pass (`samp` 8, `lowres` 6, no bias field); the error is
the largest distance of the corners of a 160 x 200 x 160 mm box around the head from where the
registration of the original scan puts them:

| image | noise estimated | `noise` 0 | 0.01 | 0.02 |
| --- | --- | --- | --- | --- |
| the scan after SANLM | 1.22% | 0.7-0.9 mm | nothing added | 0.4-0.7 mm in six, 2.4 mm in two (1.58% added) |
| simulation, no noise, no bias | 1.35% | 3.1-3.7 mm | nothing added | 3.3-4.0 mm (1.48% added) |
| simulation, SNR 30, bias 30% | 3.69% | 3.1-3.9 mm | nothing added | nothing added |
| constant tissues, no texture | 0.34% | 5.7-6.4 mm | 6.2-6.3 mm (0.94% added) | 5.8-6.4 mm (1.97% added) |

The registration was stable without added noise in every row (0.2 to 0.7 mm between the header
positions). Added noise narrowed the spread once (constant tissues, 0.01), widened it once, and
on the filtered scan sent two of eight positions 2.4 mm off. One subject and eight positions are
no basis for a claim either way; what they do rule out is that the registration of these images
needed the noise. Note the second column: an image without noise that has the texture of an
anatomy reads 1.2 to 1.4% at 0.75 mm, so `noise` 0.01 adds nothing to it -- only the image of
constant tissues reads as noise-free.

### Label map and partial volumes

The label (0, CSF 1, GM 2, WM 3) is the brain posterior times the expected label of a partial
volume model: a brain voxel is pure CSF, GM or WM or a mixture of two with any fraction, pure with
prior `p_a^2` and mixed with `2 p_a p_b` from the deformed templates. The pure means are refined
by EM on the model. A first version re-estimated the means from voxels it called pure -- a
truncated selection that pushed the WM mean up by 5-50% and labelled WM as 2.7. A refined mean
that comes closer to *another tissue* by half the smallest tissue distance rejects the refinement
(`pve_means_drift()`); CSF and WM may move outwards as far as they like (see sbg52 under *The
unified segmentation of T1Prep, on its working grid*). Three choices that were measured:

- **Pure CSF is not CSF's largest Gaussian.** With two CSF Gaussians the larger one usually holds
  the CSF/GM partial volumes (HR075: 245 against 141 for the dark one), and the EM refinement was
  then rejected in 7 of 20 images. Pure CSF starts at the Gaussian (mixing >= 0.1) that lies beyond
  GM as seen from WM and is farthest from GM; "farthest from GM" alone picked a junk Gaussian
  brighter than WM on sii39.
- **The variance of a pure tissue is the narrower of the GM and WM Gaussians.** CSF's dark
  Gaussian is narrow by being dark; as the width of all three it turned the spread of WM into
  partial volumes (label RMSE higher in 5 of 9 images, by up to 0.019, lower in none).
- **The image that is segmented has less noise than the one the parameters come from** (added
  noise, or what the SANLM filter removed), so the pure variance loses the mean squared difference
  of the two on the brain voxels of the lattice. Over the whole image the filter removes twice as
  much (SD 18.7 against 10.5 on HR075): it smooths the scalp too.

Against CAT's `p0` the label RMSE is lower than that of the posterior mean `CSF + 2 GM + 3 WM`
on all nine images and lower than SPM's on eight (not on the Aarhus R1 map); these changes took
HR075 from 0.229 to 0.193 and yv98 from 0.249 to 0.217 (0.187 and 0.216 since the cleanup limits
the partial volumes, below).

Things to know:

- **Outside the templates there is no brain.** SPM continues its priors by the mean of the
  border slices, brain classes included, which labels neck and shoulders as CSF; here the brain
  classes are left out there, and voxels below the templates take no part in the estimation.
- Voxels that are zero or not finite carry no data: they get their prior, also in the volumes of
  the JSON file. In a skull-stripped image those outside the brain get the prior of bone, soft
  tissue and air alone (see *Skull-stripped images*).
- `CAT_VolShootFit` leaves a level as soon as the matching term improves by less than the
  threshold of `regstr`: CAT's absolute level of 0.075 belongs to the term of two tissue maps.
- Not done: SPM's histogram model, several channels, writing warped or imported classes. Infants
  are segmented with adult contrast and come out wrong.

### The intensity of pure grey matter is checked (`pve_gm_tol`)

The mixture model can put grey matter in the wrong place without losing likelihood. On the
hydrocephalus (4397) the deformed templates do not cover the cortex: the Gaussian of GM filled
with the partial volumes of CSF (218 +- 71 with T1Prep's settings: 0.5 mm grid, `samp` 2,
`biasfwhm` 30), that of WM took the bright cortex (379 +- 38), and pure GM came out at 0.49 of
the intensity of WM where the cortex has about 0.8 (CAT26's tissue peaks: 0.78). The label map read the cortex as half white matter: 514 ml of WM in T1Prep against
255 ml in CAT26. The histogram of that brain has no mode between CSF and WM, and the
log-likelihood per voxel was -4.602 to -4.600 for solutions between 0.47 and 0.74, so nothing
that looks at intensities alone can find the value. **No setting moves it**: two Gaussians for
GM, for WM or for both, one or three for CSF, four for bone, `cleanup` 0 and 2, `mrf`, `biasfwhm`
60 instead of 30, `biasreg` ten times larger and smaller, `wp_reg` 5, `reg_scale` 0.25 and 1,
`regstr` 1, `samp` 1 and 3 and the unfiltered image all end at 0.47-0.57. `wp_reg` 0 ends at 0.84
and breaks the label around the ventricles. Three Gaussians for GM end at 0.74, by accident:
their mixing proportions were 0.33, 0.33 and 0.34, and the largest one is taken as pure GM.

Where grey matter lies does tell. The first pass over the posteriors gives every voxel one of
four codes: not brain or darker than 30% of the way from pure CSF to pure WM (the CSF side),
within 10% of WM (the WM side), in between, or in between and grey matter by the deformed
templates (its prior is the largest of the three brain classes). The estimate is the mode of the
intensity of the voxels of the last kind that keep 0.75 mm, and at least one voxel, from both
sides, with voxels beyond the reach of the cleanup's mask counted as outside. It needs 10 ml,
and a mode at either end of the selection is no estimate: a histogram without a mode of its own
peaks where the selection truncates it. (On the 40 images the spatial estimates lie at 0.44-0.77
of the way, so the rule has not changed any of them.)
`res->pve_gm_fit`, `pve_gm_spatial`, `pve_gm_volume` and `pve_gm_corrected` report both values
(`params["pve_gm_*"]` in Python, `"pve": {"gm_fit", "gm_spatial", ...}` in the JSON file).

**It rejects a model, it does not refine one.** If the two differ by more than `pve_gm_tol`
(0.3) of the way from pure CSF to pure WM, the estimate replaces the value of the model; the
intensities of CSF and WM and the variance stay. 0 only reports, a negative value skips the
estimate. The 20 images and the simulated HR075 at their own resolution, library defaults,
measured before the vote below existed (model, estimate as a share of the intensity of WM;
difference as a share of the way from CSF to WM):

| | model | estimate | difference |
| --- | --- | --- | --- |
| **4397** | 0.485 | 0.830 | **+0.49** |
| infant (BUSS02) | 0.978 | 0.903 | -0.27 |
| motion scan (ADHD200) | 0.610 | 0.759 | +0.26 |
| R1 map (Aarhus) | 0.580 | 0.685 | +0.18 |
| sbg52, OASIS1 | 0.574, 0.628 | 0.678, 0.742 | +0.15 |
| the other 15 | | | -0.00 to +0.10 |

**The tolerance was 0.35 until cat-surf 1.2.6, and with `biasfwhm` 45 it missed 4397.** Difference
that is left after the vote, 19 images, bias field fitted directly:

| | T1Prep's setting (0.5 mm, 45 mm) | library defaults of then (grid of the image, 60 mm) |
| --- | --- | --- |
| **4397** | **+0.348** (30 mm: +0.354) | 0 (corrected by the vote) |
| motion scan (ADHD200) | +0.180 | **+0.295** |
| R1 map (Aarhus) | +0.149 | +0.164 |
| sbg52 | +0.075 | +0.118 |
| the other 15 | 0 to +0.060 | -0.001 to +0.062 |

At 0.32, the middle of 0.295 and 0.348, only 4397 is corrected with either setting, and the other
label maps do not change. **There is little room on either side**: the motion scan's model is right
and its spatial estimate wrong, and a correction there (tolerance 0.29, library defaults) takes
the Dice of GM against CAT's `p0` from 0.827 to 0.655. One image is all the evidence for the upper
side. With the bias field from coarse to fine the motion scan stays clear of it in
`CAT_VolSegment` (0.178), where 4397 is corrected by the vote already, and with the defaults of the
library, 45 mm from coarse to fine: 0.282, against 0.502 for 4397, which the tolerance corrects
there, and at most 0.15 for the other 17. At 60 mm from coarse to fine it reaches 0.316.

On 4397 the label changes in 9% of the voxels (23% on the 0.5 mm grid). Through T1Prep:
CSF / GM / WM 305 / 418 / 514 ml -> 485 / 341 / 408 (CAT26: 526 / 336 / 255), absolute Euler
number of the two hemispheres 2588 -> 686, glued vertices 2.0% -> 0.5-1.0%. **The thickness does
not recover**: median 1.41 -> 1.30 mm against 2.06 mm in CAT26 -- T1Prep's networks give 1.45 mm
on that scan too, so that is not the segmentation alone. That was with `biasfwhm` 30. At 45 mm,
without (tolerance 0.35) and with the correction: 348 / 388 / 466 -> 463 / 353 / 379 ml,
thickness 0.69 -> 0.65 mm below CAT26's, r with it 0.42 -> 0.64 (regions 0.57 -> 0.75), glued
vertices 0.8% -> 0.3-0.6%, vertices above 1.6x the median 8-9% -> 1-3%.

Measured and not done:

- **The estimate without the prior.** White matter that a residual bias field leaves below the
  WM side fills the selection: sii39 at 0.8 mm with a bias field of 60 mm FWHM gave 0.84 where
  the model has 0.53 and the GM of a reference label map 0.58; with the prior 0.61.
- **A shell just inside the CSF, without a WM side.** The mode jumps to white matter (R1 map
  0.96, motion scan 0.96).
- **Using it for every image.** Against the GM of reference label maps (T1Prep's `p0`, the truth
  for the simulated image) it is within -0.00 to +0.05 of the intensity of WM on nine of twelve
  images, +0.09 on sbg52, +0.12 on the R1 map, whose GM lies below the CSF side, and +0.18 on the
  motion scan, whose CSF the model has at 0.42 of WM instead of 0.25. The model itself is within
  0.05 on all twelve. On 4397 the estimate (without the prior, 0.5 mm grid) moves from 0.78 to
  0.85 with the WM side at 15% to 5%.
- **Choosing the number of Gaussians by likelihood.** Every Gaussian more gains hundreds to
  thousands of nats on the 700k voxels of the estimation against a BIC penalty of about 20, so
  the likelihood always takes the largest model, and on 4397 it does not tell 0.47 from 0.74.
  On six images that are segmented well (T1Prep's settings) the soft Dice of GM and WM changes
  by at most 0.013 between `1 1`, `2 1`, `3 1`, `1 2` and `2 2` Gaussians for GM and WM (best on
  average: `2 2`, +0.005 and +0.002; simulated image 0.916 / 0.947 -> 0.923 / 0.951).

### Pure grey matter as the middle of three estimates (`pve_gm_vote`)

With the affine registration right, what was left on the atrophic brains was one error. Against
sparse expert labels, 40% (hydrocephalus) and 27% (OASIS AD) of the grey matter voxels were
labelled white matter and 22% and 33% of the CSF voxels grey matter: every boundary one step too
dark. The model has pure grey matter 10-20% of the way from CSF to white matter too dark there.
The deformed templates put grey matter into the widened sulci, the Gaussian of grey matter takes
those partial volumes, and the EM of the partial volume model, which uses the same priors, stays
where it starts. Intensity of pure grey matter in the corrected image (truth: median of the
expert labels, or of the labels of the best method):

| image | truth | model | histogram | spatial | middle |
| --- | --- | --- | --- | --- | --- |
| HBN child | 67 | 69 | 67 | 73 | 69 |
| hydrocephalus (4397) | 324 | 187 | none | 315 | 315 (by `pve_gm_tol`) |
| ADNI_023_S_0093 | 234 | 184 | 227 | 218 | 218 |
| ADNI_022_S_0066 | 207 | 198 | 207 | 209 | 207 |
| INDI (skull-stripped) | 253 | 261 | 252 | 275 | 261 |
| OASIS AD | 936 | 764 | 972 | 896 | 896 |

The histogram estimate (`pve_gm_histogram()`) uses no template but through the posterior that a
voxel is brain: with pure CSF and WM and the variance of the model held, it is the grey matter
intensity (25-95% of the way, in steps of 1%) under which the histogram of the brain is most
likely as a sum of the three pure tissues and the uniform mixtures CSF-GM and GM-WM, each with a
weight of its own. A value at an end of the range is no estimate. The densities are averaged
over each of the 256 bins, not taken at its centre, or a pure tissue narrower than a bin (a
noise-free or simulated image) aliases with the bin grid; on the 20 control images that changed
no estimate and no label. The three fail in different
images -- the model in atrophy, the histogram where CSF dominates (4397), the spatial estimate on
motion scans, R1 maps and skull-stripped images, where it runs bright -- so the middle one is
taken; the test against `pve_gm_tol` follows. On the 20 control images that changes the atrophic
ones (ADNI_005 0.62 -> 0.69 of the way, ADNI_014 0.66 -> 0.70, ADNI_AD 0.68 -> 0.74, OASIS1_AD
0.53 -> 0.67) and two others by 0.01; on the motion scan, the R1 map, sbg52 and sii39, where the
spatial estimate lies 0.12-0.26 above the model, the histogram sides with the model and nothing
changes. Problem images: 0.843 -> 0.849 (ADNI_023 0.735 -> 0.800, OASIS AD 0.746 -> 0.791 with
expert accuracy CSF 0.57 -> 0.64, GM 0.72 -> 0.77, WM 0.95 -> 0.93; ADNI_022 0.900 -> 0.917);
controls 0.738 / 0.900 / 0.941, RMSE 0.296, unchanged in the mean (ADNI_005: 0.922 -> 0.926).

Measured and not done:

- **The variance by EM as well.** With the template priors the EM returns to its start: SD 219 ->
  196 on OASIS AD, where the noise SD is 96, and grey matter stays at 770.
- **The histogram fit with white matter free.** The pure classes lose their weight to the
  mixtures and white matter runs up (1486 where 1290 is right, 352 against 314).
- **White matter has the same bias on the hydrocephalus** (379 against 397) and is not treated.

### Cleanup of the brain classes (`cleanup`)

`clean_gwc` of `spm_preproc_write8.m`, after the MRF: a mask grown from white matter by two
erosions and conditional dilations through GM+WM, then through CSF, each step thresholding,
multiplying with the posteriors and smoothing with a 3x3x3 kernel; GM/WM outside the first mask
and CSF outside the second are removed. Level 1 (as in SPM) dilates through > 0.15,
level 2 through > 0.2. With SPM's step counts the masks equal those of `clean_gwc` in MATLAB
voxel for voxel (IXI and HR075); the class maps differ by rounding, and where every brain class
was removed SPM can leave a voxel with no class at all -- those become soft tissue here (+1e-4, as
in `cat_main_clean_gwc.m`). Two departures:

- **The steps are counted in mm.** SPM runs 2 erosions and 32 dilations whatever the voxel size,
  which at 0.5 mm reaches half as far and cost yv98 1.1 ml more brain; CAT scales them as well.
- **The label and the fractions follow it**: where its mask does not reach, a class also leaves
  the priors of the partial volume model, so a voxel left with CSF only is pure CSF, not a GM/CSF
  mixture. Not where SPM's 5% floor removes it inside the mask: dropping those from the priors
  took the GM partial volume out of sulcal CSF (GM fraction 0.33 -> 0.25 there, label RMSE of the
  averaged scan 0.249 -> 0.268).

Nine images (mean): GM+WM outside CAT's brain mask dilated by 2 mm 4.5 -> 1.0 ml (level 2: 0.6),
mostly IXI (15.8 -> 5.0 -> 1.6) and ADNI_005 (12.4 -> 1.0), at a cost of 0.25 ml (0.5 ml) of
CAT's GM/WM; whole-image Dice GM 0.885 -> 0.887. It takes 0.1-1.1 s, 2.8 s at 0.5 mm, where the
dilation fronts move in most slices of the box (slices whose input did not change are skipped,
which is exact but saves only 18% there).

**Out of reach means out of the priors, whatever the posterior.** GM and WM used to stay in the
priors where the mask did not reach but their posterior was below 5% anyway, and that left a thin,
interrupted rim of GM fraction around the brain, apart from the cortex, where the GM class map is
zero. Dura and vessels lie between CSF and GM in intensity; the posteriors give them to CSF's
brighter Gaussian (HR075: 245 against 141 for the dark one), but the partial volume model has one
narrow pure CSF and read them as CSF/GM mixtures. On HR075 18 ml of the GM fraction lay more than
1.1 mm from the nearest voxel of largest GM posterior, against 0.9 ml of the GM posterior; 3.1 ml
now. (Closer than that the GM fraction where the posterior is 0 is mostly the partial volume of
the cortex itself, and stays.) Over the nine images with a CAT `p0` the GM fraction outside CAT's
brain mask fell in all nine, from 10.1 to 5.2 ml on average (IXI 19.5 -> 6.1, ADNI_005 16.2 ->
7.3, HR075 12.7 -> 5.2, averaged scan 11.6 -> 3.1), and the label RMSE fell in six (IXI 0.1758 -> 0.1685, HR075 0.1910 -> 0.1874, ADNI_005 0.1574
-> 0.1547). It rose in three, none of them a loss of cortex: on the averaged scan (0.2519 ->
0.2552) CAT's `p0` labels the transverse sinus and the tentorium GM, and that is what went there;
on ADNI_067 (0.2968 -> 0.2983) the GM removed lay in CAT's CSF, where the brain posterior is only
0.74 and the spurious GM had lifted the label towards CAT's 1.0; on the Aarhus R1 map (0.2642 ->
0.2655), whose CSF and GM are 2 SD apart, 0.7 ml of CAT's GM went with it. `-cleanup 0` limits
nothing. `test_cleanup_fractions` puts a sheet 60% of the way from CSF to GM into the CSF: GM
fraction 0.68 there without the cleanup, 0 with it, cortex unchanged.

The model falls back on the nearest pure tissue where every likelihood underflows in single
precision (some 13 SD from pure CSF); it now takes the nearest one that has a prior, or a vessel
beyond the reach comes out as WM (7 voxels on HR075, up to 0.9 WM).

Measured and not done: growing a second mask on from SPM's through the GM+WM fractions themselves,
so that cortex the posteriors miss stays within reach. On HR075 it leaked through the CSF into the
rim and kept half of it (13.7 ml beyond 1.1 mm).

**Level 3 is the default** (since 2026-12-09, on request): a light `clean_gwc` followed by
CAT-SPM's `cleanup_brain`, which moves three shares between classes: thin GM/WM outside the
large component of certain brain (meninges, vessels, bridges into the skull) to CSF, brain that
a 2.9 mm opening removes or that lies apart from the main body (eye balls) to bone, and thin bone
inside the brain to CSF. On the six HR075 truth phantoms
against level 1 (mean; better in 6 of 6):

| | label RMSE | ... inside the brain | Dice CSF / GM / WM | CSF ml (truth 363) |
| --- | --- | --- | --- | --- |
| level 1 | 0.2556 | 0.2097 | 0.873 / 0.935 / 0.948 | 336 |
| level 3 | 0.2452 | 0.2105 | 0.883 / 0.936 / 0.948 | 330 |

The gain lies outside the brain: inside it level 3 is slightly worse and takes CSF further from
the truth. On the problem images it changed nothing (0.000). An audit found three errors in it,
fixed before these numbers: it moved bone to CSF outside a skull-stripped brain, where there is
no brain (`test_skullstripped` failed); bone that became CSF was given the pure tissue nearest in
intensity instead of pure CSF; and with `mrf`, `pve_head` and level 3 the head pass applied the
cleanup a second time.

**`clean_brain()` is CAT12's `cleanup_brain`, voxel for voxel.** Given the same posteriors after
`clean_gwc`, its three shares equal MATLAB's (R2023b, cat12 6738d0e6) in every voxel on HR075 at
0.75 and 0.5 mm and on IXI at its own voxels and at 1 mm. Three things were needed:

- **CAT12's morphology, quirks included** (`cat12_vol_morph_distopen()` / `_distdilate()`,
  checked in `tests/cat12_utils_reference/` down to 0.5 mm). The dilations are called without a
  voxel size, so they count voxels; and for radii up to 5 mm the kernel of `'dd'`/`'do'` spans
  round(r) *voxels* to each side whatever their size, so at 0.5 mm the openings by 1.2, 2 and 2.9
  mm reach 0.5, 1 and 1.5 mm and are nearly boxes. The previous version opened by the radius in
  mm (libCAT's `dist_open`) and dilated by 6-neighbour steps.
- **The shares between the steps moved in 8 bits**, `uint8(single(P) .* share)` as in MATLAB;
  computed in double they agree for all 28 x 256 cases.
- **MATLAB's rounding at exact ties of `smooth3(X) > t`.** Where the 3x3x3 sum is exactly 27 t,
  the outcome depends on convn's summation order, which depends on the class of X: for uint8 it
  adds the products with 1/27 in column-major order of the kernel; for double it accumulates them
  by fused multiply-adds, z and x descending (159/159 and 168/168 ties reproduced; no other of
  the 48 orders came close). The C reproduces that only for ties -- and the plain sum needs a
  volatile product, or clang fuses it into a multiply-add and rounds differently.

Against the previous version on the six truth phantoms (CLI, 0.75 mm): label RMSE 0.2452 ->
0.2448, inside the brain 0.2105 -> 0.2107, Dice and volumes the same. On T1Prep's 0.5 mm grid
(its two-pass path, the six phantoms) the truncated kernels cost 0.0017 of label RMSE (0.1848 ->
0.1865), all of it outside the brain; inside it is 0.1499 -> 0.1497. Openings scaled to mm below
1 mm recover the outside (0.1848) and cost 0.0006 inside (0.1503), so the faithful version stays:
nothing T1Prep measures lies outside the brain. The quirk is CAT12's and should be reported there.
It takes 0.7-1.6 s. Not reproduced: the final pass applies the shares to the posteriors as
fractions, where CAT moves the uint8 classes.

### Partial volumes of the head (`pve_head`, off by default)

The fractions output holds all six classes: the brain posterior times the brain fractions, and the
head posterior times the fractions of bone, soft tissue and air. By default those are the head
posteriors themselves; `-pve-head` (`pve_head=True`) takes them from a second model. The option
changes nothing else -- class maps, label map and brain fractions are bit-identical either way
(`test_head_fractions` asserts it) -- and it is off because nothing below validates it. The head classes
are mixtures of Gaussians themselves (cortical bone and marrow, muscle and fat), so one intensity
per class would read muscle as half fat, half air. A pure head voxel follows the Gaussians of its
class; a mixture with fraction t follows one Gaussian of each class, mean `(1-t) m_g + t m_h`,
variance `(1-t) v_g + t v_h`. Mixtures: bone-soft and soft-air (bone-air is dark on dark and
cannot be told from either pure class). Priors as for the brain.

**A mixture is only allowed where both classes are the largest posterior of some voxel of the
3x3x3 neighbourhood.** Without that, the smooth priors -- flat below the templates -- let fat-air
mixtures explain muscle: in the neck of yv98, voxels with a bone posterior of 0.5-0.9 got an air
fraction of 0.40. That needs the classes of the neighbours, so the head fractions take a pass of
their own (1.3-1.5 s at 0.5 mm, 0.2-0.4 s at 1 mm).

There is no ground truth for the head. What was checked: block-averaging four images of 0.5-0.8 mm
to 1.5-1.6 mm, the fractions of the coarse image agree with the block-averaged fine fractions
better than the posteriors do with theirs (bone MAE 3.0-5.0% against 4.3-6.3%, soft 2.8-6.6
against 3.3-7.4; air mixed); in the skull vault the bone fraction is the posterior (bone P > 0.9:
fraction 0.95). The model moves 20-35% of the posterior bone volume of those four images into soft
tissue and air (yv98 743 -> 573 ml; IXI at 1 mm 894 -> 722 ml, 19%), nearly all of it in face and
neck, where the posteriors themselves speckle between bone and soft tissue. For bone measures,
restrict to the vault.

### Skull-stripped images (`skullstripped`)

A skull-stripped image used to lose half of its CSF: what lies beyond the brain of the templates
went to bone and air, although in such an image whatever holds data is brain. Now a stripped
image is segmented with the brain classes alone where it holds data (`brain_only()`: in the
lattice of the estimation, in the class likelihoods the shooting registers to, and in the final
pass) and with none of them outside -- the voxels without data that the border of the volume
reaches through voxels without data (`mark_outside()`). Voxels without data that the brain
encloses (ventricles clipped to zero) and voxels a mask took out keep their prior. Having data
or none is thus part of what the shooting sees, which holds the brain of the templates to the
outline of the data. The cleanup still runs and can take an island out of the brain.

**Detection** (`skullstripped` -1, the default; 0 never, 1 always): where the templates under
the affine registration have bone or soft tissue, does the image hold data? On 40 images the six
stripped ones (four Rusak phantoms, INDI, ADNI_067) hold data in 7-24% of these voxels and the
other 34 in 91-100%, among them heads on a background of zeros (OASIS1: 96%, Wayne: 98%) and
defaced ones. Below 50% the image is stripped (`params["head_coverage"]`), and that is decided
on the first registration alone.

**A brain alone is registered a second time**, because nothing in the first registration tells
its size. On the stripped test phantoms it ends at a zoom of 1.29 (unweighted) and 1.43
(class-weighted) where 1.09 is right, with the brain blown up over the head of the templates; the
coverage is then 37-69% and the segmentation fails (Dice of GM 0.24, CSF 0.00). The second
registration
(`affine_register(.., empty = 1)`) takes the voxels without data as an intensity of their own,
counts bone, soft tissue and air as one class, and all voxels alike. Each part was needed:
without the one class, mutual information pays for giving every head class an intensity of its
own (CSF to soft tissue, grey matter to CSF and bone: zoom 1.39 where 1.00 is right); with the
class weights the voxels without data, which fix the size, count least (1.27 where 1.09 is
right). With all three the zoom is 1.09 and the Dice 0.97 / 0.96 / 0.99. **That registration
must not decide by itself**: it puts whatever holds data on the brain, so a head on a background
of zeros comes out as "stripped" under it (OASIS1: coverage 0.19, the whole head as brain, TIV
3346 ml). It is therefore run only for an image the first registration already calls stripped
(or with `skullstripped` 1), and it is kept only if its own coverage is below 50%.

**It used to be asked for images in between as well**, those with a coverage of 50-90% and no
more than 2.6 l of data, and that misfired on heads whose face and neck had been cut away. Nine
control images, each as a brain masked by CAT's brain mask as it is and dilated by 2 and 5 mm,
and as a head on zeros, with the face cut away, with nothing left 10 mm below and 10 mm above the
bottom of the brain, and the last with voxels 7% too small (63 images, fast affine settings):

| | first registration | brain alone, forced |
| --- | --- | --- |
| brains alone (27) | coverage 0.02-0.39 | 0.03-0.08 |
| heads on zeros (36) | 0.54-1.00 | 0.13-0.21 where it misfired |

The old rule called 13 of the 24 cropped heads stripped, with a brain of 2.0-2.6 l; the second
registration cannot say no to them, and no stricter threshold on it would: the cropped heads of
the test phantom reach 0.05-0.10 under it, where the stripped phantom has 0.06-0.08. Deciding on
the first registration classifies all 63 correctly, and the eight defaced and cropped OASIS1
heads of an audit as well (coverage 0.63-0.86; four of them came out stripped before, with a TIV
of 2244-2561 ml instead of 938-1311 ml). `test_cropped_head` keeps one such head. The margin is
the weakness: the brains dilated by 5 mm reach 0.39, the cropped heads go down to 0.54, and a
stripped image whose first registration slips by as much as the unweighted one did on the test
phantoms (coverage 37-69%) is segmented as a head, and the segmentation fails as described
above. Of the stripped brains measured only synthetic ones slip that far: the sphere of the
binding's smoke test reaches 0.62 under the default registration, so the smoke test gives the
mode and checks the detection on a fixed affine. Neither case can be told from the other with
what was measured -- the second registration accepts both -- so the rule follows the real
images: none of 33 stripped brains slipped, while 17 of 32 cropped or defaced heads were
misdetected, among them heads of child size. On the six real stripped images both registrations
give the same segmentation (phantom 06: CSF 0.966 / 0.965). The affine search also failed
outright on a small brain alone: it samples every 8 mm and needs 1000 voxels with data; it now
samples twice as densely until it has them.

Previous default -> now (the four phantoms against their truth, INDI against expert labels,
ADNI_067 against CAT's `p0`):

| | before | now |
| --- | --- | --- |
| phantoms: Dice of CSF | 0.62-0.70 | 0.965-0.967 |
| phantoms: Dice of GM / WM | 0.909-0.941 / 0.963-0.965 | 0.910-0.940 / 0.963-0.965 |
| phantoms: RMSE of the label | 0.405-0.420 | 0.110-0.120 |
| phantoms: CSF volume (truth 754-977 ml) | 343-525 ml | 706-916 ml |
| INDI: accuracy on expert grey matter (CAT: 0.926) | 0.759 | 0.895 |
| ADNI_067: Dice GM+WM, RMSE | 0.929, 0.279 | 0.936, 0.234 |

The 34 other images are not touched by it (OASIS1 bit for bit). It costs 1.2 s for the second
registration of a stripped image. Open: the CSF of the phantoms is still 6-7% short; the
decision rests on 40 images, none of them an infant; a stripped image whose mask cuts into the
brain is segmented as it is, with a TIV that is the volume of the mask.

### ORNLM first, and noise for the estimation (the default)

As the CAT-SPM segmentation of CAT12: the image is denoised by the noise-adaptive ORNLM filter
with its defaults (`ornlm`: strength 0.5, residual noise floor 0.015, clip to the 0.01 and 99.99
percentiles), the affine registration and the parameters use the filtered image
(`est_filtered`), and noise of 4% of the white matter intensity is added to the samples of the
estimation (`est_noise` < 0: 0.04 where the estimation image is filtered, none otherwise),
Rician for a magnitude image. `-no-ornlm`, `-no-est-filtered` and `-est-noise 0` switch the
three off; `sanlm` replaces the filter. On top of the affine fix, the vote and the handling of
skull-stripped images (problem images: mean Dice against the best method and the truth-based
reference; controls: Dice against CAT's `p0` and RMSE; volumes of 19 control brains against
CAT26 as mean |log ratio|):

| | problem images | reference | controls CSF / GM / WM | RMSE | volumes CSF / GM / WM |
| --- | --- | --- | --- | --- | --- |
| no filter | 0.848 | 0.891 | 0.745 / 0.901 / 0.941 | 0.291 | |
| `ornlm`, estimation from the image as it came | 0.853 | 0.896 | 0.744 / 0.902 / 0.943 | 0.291 | 0.203 / 0.060 / 0.098 |
| `ornlm`, `est_filtered`, no noise | 0.848 | 0.887 | 0.742 / 0.902 / 0.943 | 0.296 | |
| **`ornlm`, `est_filtered`, `est_noise` 0.04** | **0.855** | **0.897** | **0.752 / 0.905 / 0.945** | **0.283** | 0.204 / 0.072 / 0.077 |

The three belong together. Estimating from the filtered image alone is worse than from the
image as it came -- its tissues are too narrow for the mixture, as with SANLM -- and the noise
alone, on the image as it came, was worse too (-0.004 on the problem images, one image 0.873 ->
0.774), which is why the automatic value is 0 there. Together they gain on the controls in every
tissue (averaged scan: GM+WM 0.919 -> 0.935, RMSE 0.290 -> 0.248; IXI RMSE 0.253 -> 0.219) and
on the noisy problem images (two HBN children +0.026 and +0.020, HBN-RU +0.064 against no
filter). Weaknesses: one HBN child loses 0.037 (0.774 -> 0.737, TIV ratio 0.934 -> 0.921);
**on an unmasked R1 map the filter takes the background for tissue** and the result
is worse than without it (Aarhus: GM+WM 0.925 -> 0.919; 0.913 with the filter and no noise) --
`-no-ornlm` is the setting for R1 and MP2RAGE images. The filter adds 1.6 s at 1 mm (IXI: 17.5
-> 18.9 s) and 4.5 s at 0.75 mm (HR075: 16.6 -> 21.1 s), six threads.

### Step control of the coupled shooting (`step_control`)

`CAT_VolShoot` takes every Gauss-Newton step, as CAT does, and so did the coupled shooting. With
a data model that let the deformation run away. NKI-RS sub-NKIeA00039488 through T1Prep's
setting (`regstr` 1, `reg_scale` 0.5, 0.5 mm grid): levels 0-2 are normal, on level 3 the
log-likelihood of the image starts to oscillate, on level 4 it collapses (-4.675 -> -5.13 per
voxel), CAT's hot-spot filter fires seven times without stopping it, and the result has Jacobian
determinants up to 1638 and 18 folded voxels: 300 ml of the brain became bone and soft tissue.
One scan in 250, whose soft-tissue Gaussian sat on grey matter (279 +- 34 against 279 +- 29),
so the intensities could not hold the brain of the templates in place. The failure is chaotic:
rounding the grid affine to float32 (1e-8) or moving it by 1e-5 mm avoided it, and so did
`regstr` 0.5 or `reg_scale` 1 on the same input.

`step_control` (default 1; `-step-control`, `step_control=`) keeps a step only if it does not
raise the objective the step is meant to lower, -log p(image | priors under y) + 0.5 u'Lu with
the Gaussians, class weights and bias field held. The likelihood is the model's own, an E-step
on the estimation lattice (`CAT_VolShootModel::loglik`); the priors of a step that is kept are
reused by the next update. A step that raises it is halved, up to four times, and then undone.
The schedule goes on after an undone step: its regularisation falls with every iteration, so the
next iteration solves another problem. `params["shooting"]` counts `step_halvings` and
`steps_reverted`. `CAT_VolShoot` and levels with merged classes (`shoot_classes`, whose step
leaves out the force between them) take every step as before.

**The objective must be measured in the image, not in the template.** The first version used
the matching term the step itself reports, -sum dt log s in the template. On a healthy brain
(a monitor run that evaluated it at every step) the steps raise that term by 1e-4 to 4e-4 of its
value from level 2 on -- the step treats dt as fixed, so its fixed point is no minimum of that
sum -- and the rule halved and undid steps throughout, which ended levels early like `regstr`
0.5 (32 halvings in 37 iterations on the failing scan). Once voxels fold it is not even bounded
below: the runaway lowered it by 90%. The likelihood in the image fell in 58 of 62 steps of the
same healthy brain; the exceptions rose by 2e-6 to 9e-5 nats per voxel. Five of the 13 steps of
the runaway on level 3 raised it, by 2e-4 to 2e-2, a level before the determinants blew up; on
level 4 the rises reached 0.67.

| | ll per voxel | Jacobian max | hot-spot corrections | halved / undone | GM (ml) |
| --- | --- | --- | --- | --- | --- |
| failing scan, without | -5.363 | 1638 | 7 | | 808.9 |
| **failing scan** | **-4.658** | **5.2** | **0** | 19 / 1 | **881.5** |
| the same, affine rounded to float32, without | -4.662 | 15.2 | 1 | | 879.2 |
| the same, with | -4.659 | 4.0 | 0 | 4 / 0 | 882.2 |
| healthy NKI scan, without | -4.1049 | 3.80 | 0 | | 903.4 |
| healthy NKI scan, with | -4.1053 | 3.76 | 0 | 11 / 2 | 903.5 |

The 1e-8 perturbation no longer decides the result (0.7 ml of GM between the two affines).

On healthy brains at T1Prep's setting the rule barely acts. This was measured on the 19 adults
under 40 of ds005270, through T1Prep's second pass on its 0.5 mm grid:

- It halved steps in 9 of them and undid one step in 6, usually a single step halved four times
  and then undone.
- No hot-spot correction fired with or without it, and the largest determinant was 4.4-6.6
  either way.
- The class volumes moved by at most 1.0 ml (GM) and 0.5 ml (WM). Runs without a halving are
  bit-identical.

**`regstr` stays at 1 in T1Prep.** The runaway needed it -- 0.5 avoided the runaway on the
failing input -- but it did not cause it, and it is what keeps young brains from losing grey
matter. On the same 19 adults, `regstr` 0.5 moves 33-64 ml of the label's GM to CSF in 7 of them
(mean over all 19: GM -17.8 ml, CSF +13.7 ml; 22 iterations against 47-63). It does so with step
control and without it alike: the two agree within 0.1 ml. The class maps point the other way
(GM +15 ml at 0.5), so judge this on the label map. The loss is in the partial-volume label, the
deficit found earlier in the age validation, which was traced to template CSF that the early
level switch leaves in narrow sulci.

There is no tolerance. A tolerance of about 1e-4 per voxel would keep healthy brains at T1Prep's
setting on CAT's path, but three things speak against it:

- It would sit between the largest healthy rise (9e-5) and the smallest rise of the runaway
  (2.3e-4), a gap measured on two subjects.
- At the library defaults healthy rises reach 1.7e-4 (below), so it would not keep those runs
  on CAT's path either.
- The strict rule costs healthy brains at most a millilitre.

At the library defaults (`regstr` 0.5, `reg_scale` 1, the image's own resolution) the rule acts
far more often, and only on level 0. On the nine control images with a CAT `p0` it halved 15-37
steps and undid 2-4 of the 14 iterations there, and none of the two per level after it. The
rises are small (HR075: 5e-6 to 1.7e-4 per voxel). They are not the noise of the estimation:
without it HR075 halves 31 steps instead of 19. More likely they come from the resolution: the
step on the coarse grid of template 0 lowers its own objective while the finer lattice of the
image loses a little. The results do not move:

- Dice against CAT's `p0` and the label RMSE agree within 0.001 on eight images (mean RMSE
  0.2590 both), the volumes within 1 ml, and the levels end after the same iterations.
- The exception is the motion scan: CSF Dice 0.343 -> 0.335, RMSE 0.4455 -> 0.4532, GM -3.4 ml.
  One run each, so this may be the chaotic sensitivity described above rather than the rule.
- The largest determinant rises on four images (HR075 14.6 -> 16.2, averaged scan 7.9 -> 9.1).
  So a determinant threshold for a runaway holds only for the setting it was calibrated on:
  T1Prep's 20 sits above 3.8-6.6 for healthy brains at its own setting, not at these.

It costs one more likelihood per step and one per halving, +3 to +7 s per image here. That was
measured while the machine was heavily loaded, so it is not a clean timing.

### Merged classes on the last shooting level (`shoot_classes`, off by default)

`shoot_classes` 2 lets the last level of the shooting, the one on the sharpest template, match
grey and white matter each by itself and everything else as one class -- what `CAT_VolShoot`
matches with its two tissue maps; 3 adds CSF, with the head as one class. The boundaries between
merged classes then exert no force. 0 (the default) keeps all six classes, as on the levels
before. Scored with T1Prep's Mindboggle-101 protocol (20 subjects, DKT31 labels carried through
the `y` of `CAT_VolUnifiedSeg`, `-cleanup 1`; subject bootstrap):

| shooting | LOO | pairs | iterations | TIV / CSF (ml) |
| --- | --- | --- | --- | --- |
| all six classes, `regstr` 0.5 (the default) | 0.7275 | 0.6058 | 22 | 1445 / 307 |
| GM, WM against the rest (2) | 0.7392 | 0.6221 | 26 | 1390 / 282 |
| GM, WM, CSF against the head (3) | 0.7395 | 0.6220 | 26 | 1451 / 316 |
| all six, `regstr` 0.75 | 0.7277 | 0.6064 | | |
| all six, `regstr` 0.9 | 0.7357 | 0.6168 | | |
| all six, `regstr` 1 | 0.7459 | 0.6313 | 56 | 1445 / 316 |
| GM, WM, CSF against the head, `regstr` 1 | 0.7469 | 0.6325 | 57 | 1451 / 320 |

Merging gains +0.012 LOO at the default schedule (3 against 0: [+0.011, +0.013], 20 of 20
subjects), but **almost all of that is the early level switch**, not the classes. CAT's switch
(`ll1th = 0.0010 + 0.10 (1 - regstr)`) leaves a level once the matching term improves by less
than the threshold, and the term of six classes reaches it sooner (22 iterations against 26).
With every scheduled iteration (`regstr` 1) all six classes gain +0.018 [+0.016, +0.021], and
merging then adds only +0.001 [+0.000, +0.002]. The level-switch threshold is a step, not a
slope: 0.75 changes nothing (+0.0003), 0.9 gives +0.008, 1 gives +0.018.

Merging costs the segmentation. On the six HR075 truth phantoms the label RMSE is 0.256 with
all classes, 0.260 with 3 (worse on 6 of 6) and 0.277 with 2, which takes the CSF from 336 ml to
295 ml (truth 363). Through T1Prep's two-pass path, 3 was worse on the phantom (0.196 against
0.183), IXI (0.254 against 0.245) and ADNI_005 (0.227 against 0.215). So it stays an option: the
lever for the deformation is `regstr`, at roughly twice the shooting time (iterations 22 -> 56),
and that has not been changed either. T1Prep does not use this `y`; it shoots its own GM and WM
maps with `CAT_VolShoot`. (These scores are for the coupled `y`, which is no longer the default;
see the next section.)

### The deformation that is returned: CAT's shooting of the label map (`deform`)

`y`, `iy` and `jac` come by default from a second registration: `CAT_VolShoot()` of the GM and
WM of the label map -- split as CAT splits its `p0` -- onto CAT's `Template_*_GS`, with CAT's
setting (`deform_shoot`: `regstr` 0.5, `reg_scale` 1) and the affine matrix of the segmentation.
The coupled registration still deforms the priors of the segmentation, so class maps, label and
fractions are bit-identical either way (`test_two_stage_deformation`); `-deform 0`
(`deform=False`) returns the coupled deformation as before. The CLI and `cat_surf.cli` take the
`Template_*_GS` series beside a `Template_*_GS_6class` series, whether that is given by one name
or by five (`-deform-template` to name one);
the array API and `CAT_UnifiedSeg()` use the GM and WM of the six-class templates unless
`deform_templates` / `CAT_UnifiedSegEx()` is given them -- which is worse, see below. It runs
only when a deformation is asked for and adds about 13 s at 0.75 mm (HR075, six threads:
19 -> 32 s). T1Prep asks for none.

The coupled deformation had a band of contraction along the cortex: in MNI space the cortical
ribbon shrank against the white matter beneath it, which CAT's deformation of the same brain does
not do. Measured on the seven images with a CAT `p0` (HR075, IXI, ADNI_005, ADNI_067, the 7 T
image, the motion scan, the averaged scan), with log J in the template's cortical ribbon (GM
within 4 mm of CSF or background) minus that in deep white matter (more than 8 mm in), against
CAT's own deformation (`CAT_VolShoot` of CAT's `p0` with CAT's setting and the same affine):

| deformation | band minus CAT's | SD of log J | SD of its high-pass (4 mm) | r with CAT's log J |
| --- | --- | --- | --- | --- |
| CAT's | 0 | 0.163 | 0.094 | 1 |
| **CAT's shooting of the label map (the default)** | **-0.001** | **0.164** | **0.093** | **0.865** |
| coupled (`deform` 0) | -0.078 | 0.180 | 0.116 | 0.651 |
| coupled, `reg_scale` 1 | -0.066 | 0.126 | 0.074 | 0.675 |

The second registration needs CAT's templates. On the GM and WM of the six-class series --
smoother, with a 17-20% lower gradient at level 4 and gyri locally shifted (r 0.97 in the brain,
3.5% of the voxels more than 0.2 apart) -- it reached r 0.808 / 0.854 with CAT's log J on HR075 /
IXI instead of 0.886 / 0.921, and a band of -0.056 / -0.073 instead of -0.019 / -0.039.

Where the band of the coupled deformation comes from (HR075 and IXI, band against CAT's):

- **Mostly the noise of the estimation** (`est_noise` 0.04): without it the band drops from
  -0.092 / -0.105 to -0.028 / -0.020. The noise widens the Gaussians (HR075 WM SD 31 against 20),
  but the registration evaluates them on the image without it; the partial volume model
  compensates for that excess variance, the registration does not. Removing it from the
  likelihoods of the registration alone left -0.053 with mixed segmentation (7 T RMSE 0.317 ->
  0.325, IXI 0.208 -> 0.206); switching the noise off costs IXI CSF Dice 0.866 -> 0.850.
- the six-class templates, about 0.03-0.04, and the class weights in the registration, about
  0.03; `reg_scale` sets the amplitude, `regstr` 1 makes it worse (-0.099).
- Not the cause, measured: likelihoods interpolated instead of point-sampled (-0.100), one
  Gaussian for CSF (-0.076), the head classes merged on every level (no change), `shoot_classes`
  2 or 3 (worse, and the segmentation too).

So the deformation is computed the way CAT computes it, from the segmentation, rather than from
the matching of six classes the segmentation needs.

**Segmenting again with its priors does not help (`resegment`, off).** `-resegment` re-estimates
the parameters and segments every voxel once more with the priors deformed by the second
registration. Same seven images, against CAT's `p0` (mean Dice CSF / GM / WM, label RMSE in the
brain):

| priors | Dice | RMSE | RMSE better than the default |
| --- | --- | --- | --- |
| coupled registration (the default) | 0.779 / 0.907 / 0.942 | 0.2639 | |
| CAT's shooting of the label map, `Template_*_GS` | 0.787 / 0.907 / 0.941 | 0.2643 | 4 of 7 |
| the same on the six-class GM and WM | 0.788 / 0.908 / 0.941 | 0.2633 | 4 of 7 |

The single images move in both directions by up to 0.02 (7 T 0.317 -> 0.299, averaged scan 0.240
-> 0.232; motion scan 0.432 -> 0.453, ADNI_005 0.205 -> 0.212), the log-likelihood per voxel falls
in 6 of 7 (IXI -5.10 -> -5.25), and the CSF goes: IXI 355 -> 304 ml, ADNI_005 527 -> 444 ml (CAT
360 and 508). The second registration sees only GM and WM, so it does not fit the CSF outside the
brain and the head classes the segmentation needs as well -- an atrophic brain gets the CSF prior
of a younger one. The reference is not independent of the comparison either: CAT's `p0` comes
with CAT's deformation, which the second registration is closer to, and still nothing is gained.
A better-matched deformation is not a better prior for a six-class mixture.

### CAT-SPM's strategies, measured here and not adopted

Each on top of template 1 for the affine registration (problem images: 0.835) or of the default
without the vote (0.843 with class weights, `wp_reg` 0.1: 0.851), so the differences count, not
the levels. All are options and off but `cleanup` 3, the default since. (The ORNLM filter and the noise of the estimation were in
this table, measured one at a time; together they are the default, see above.)

| option | problem images | what moved |
| --- | --- | --- |
| `box` 0 (estimation inside the template box) | +0.002 | HBN-RU +0.036, NIH +0.012; the three PIN images -0.005 to -0.008 |
| `cleanup` 3 (`cleanup_brain` after `clean_gwc`) | 0.000 | the default now, for the truth phantoms; see *Cleanup* |
| `mrf` 1 | 0.000 | the label map comes from the partial volume model, which the MRF of the class maps does not reach |
| `pve_mrf` -1 (MRF inside the partial volume model, weight from the noise) | +0.001 without, -0.001 with `ornlm` | |

`pve_mrf` is CAT-SPM's mean-field MRF (`pvm_seg_mrf`) on this partial volume model, with its
weight from the noise: the criterion gives a weight above 0.5 to 11 of the 20 problem images as
they came (noise SD of the pure voxels over the smaller tissue contrast: median 0.124, the ramp
runs from 0.06 to 0.15). On the noisiest one a weight of 1 changes the Dice of GM and WM by
+0.002 and +0.003 and that of CSF by -0.011; ORNLM gains more there. The neighbours of an axis
count by 1 / (voxel size)^2 scaled to a mean of 1, so that the weight means the same at every
resolution (CAT-SPM's is four times stronger at 0.5 mm). It was not tested on phantoms with heavy
noise, and it holds 28 bytes per voxel of the whole image.

## ORNLM denoising (`CAT_VolOrnlm`, `Include/CAT_Nlm.h`)

Three entry points, and which one a caller uses is not a matter of taste:

| function | estimator | used by |
| --- | --- | --- |
| `ornlm()` | classic: the former code, frozen | `CAT_VolAmap -h-ornlm`, `CAT_VolOrnlm -classic`; until December 2026 PBT |
| `CAT_Ornlm()` | CAT12's `ornlm_float.c` (08a4dda0, 4f8d0285) | `CAT_VolOrnlm -h`, `CAT_OrnlmAdaptive()` |
| `CAT_OrnlmAdaptive()` (`Lib/CAT_OrnlmAdaptive.c`) | `cat_vol_ornlm.m`: strength from the noise of the image | `CAT_VolOrnlm` by default |

**The estimator of CAT12** takes the weights relative to the best patch (no float underflow at
small h), estimates the signal as `sqrt(min(m2 - 2 sigma^2, m1^2 - sigma^2))` with a floor of
`0.1 sqrt(m2)`, keeps the signed input of a block without a similar patch, takes sigma as a
scalar or a map, filters single slices and does not depend on the number of threads. Compiled
next to CAT12's source it gives the same bits: phantoms of five sizes, a hemisphere label map
and two T1 images, with sigma = h, a scalar sigma, a sigma map, NaN replacement, patch radius
1 and 2, and 1 to 16 threads. With `normalize` (the default) h, sigma and the map are
fractions of the image maximum, as h always was here; CAT12 has no such scaling. That
comparison ran in a scratch harness; `tests/test_ornlm.c` keeps the properties (threads,
no new zeros, the sign, the Rician bias, NaN, single slices) and the classic values.

**PBT does not use any of them.** Until December 2026 `projection_based_thickness()` ran the classic
filter (h = sigma = 0.005) on its rounded labels, where it did not denoise but lowered the CSF voxels
below 1 and left rounding differences that the projection turned into tenths of a millimetre -- see
*The box around the hemisphere does not matter any more*. What an exchange of the filter gave, on a
phantom of known thickness (2.0, 2.5, 3.0 mm, noise 0 to 0.2, `correct_thickness` 0.25) and five
hemispheres:

| pre-filter | phantom bias / RMSE (mm) | real: mean thickness against classic | RMS to the own noise-free result (noise 0.05 / 0.10) |
| --- | --- | --- | --- |
| classic | +0.19 / 0.193 | 2.80 mm | 0.097 / 0.119 |
| none | +0.44 / 0.437 | +0.22 mm | 0.090 / 0.110 |
| `CAT_Ornlm()`, h 0.005 or 0.02 | +0.43 / 0.435 | +0.20 / +0.21 mm | 0.090 / 0.110 |
| `CAT_Ornlm()`, sigma = h | -0.43 / 0.70 | -0.85 mm | |
| `CAT_OrnlmAdaptive()` | as none | as none, bit for bit | |
| **no filter, nothing taken from CSF (now)** | +0.19 / 0.188 | +0.07 mm | 0.084 / 0.103 |

`CAT_OrnlmAdaptive()` returns an error on a label map (it finds no noise to estimate), so nothing is
filtered.

**It is the former code, not a mode of the new one, and has to stay that.** CAT12 runs both
through the same functions with a flag. Done that way here, the result was the same bit for
bit with clang and with GCC -O2, but under GCC -O3 on Linux aarch64 0.2% of the voxels moved
by 1e-8: contraction to fused multiply-adds fell differently on the two forms of the same
sum (`-ffp-contract=off` made them equal again). PBT turned such differences into tenths of a
millimetre, so `ornlm_classic()` is the old source with integers changed only (see below).
It is identical to the code before with clang -O3 on macOS arm64 and with GCC 11 at -O2 and
-O3 on Linux aarch64 (also -O3 -march=native) and x86-64, where the new estimator equals
CAT12's source as well.

The classic result also depends on its threading, which is why it is frozen rather than
tidied: the volume is cut into 16 slabs and every slab starts its own grid of block slices,
so the grid jumps by one slice at some slab borders. Against CAT12's classic mode, which has
one grid, `min(SEG, filtered)` differs in 36% of the GM band of a hemisphere (mean 5e-4, single
voxels up to 2 label units). `ORNLM_CLASSIC_SLABS` is therefore part of the result.

Found on the way:

- **A patch radius of 2 or more raced in the classic estimator.** Slabs of the same parity
  run together and must not touch, which needs slabs of 2 f slices; they were 2 slices
  whatever f was. Volumes with fewer than 32 f slices gave a different result on every run.
  No caller uses f > 1. The slabs are now at least 2 f thick (unchanged for f = 1).
- **CAT12 reads outside the image when the patch radius exceeds a dimension** (f = 2 on a
  single slice): one mirror reflection is not enough there. The index is clamped here; in
  CAT12 it is still open.
- **`cat_parallel_run()` dropped the work of a thread it could not create** and then joined
  the empty handle. That worker now runs in the calling thread.

### Strength from the noise (`CAT_OrnlmAdaptive`)

The scheme of `cat_vol_ornlm.m`, which the CAT-SPM segmentation of CAT12 runs on its input
(`denoise_images` in `cat_spm_preproc_run.m`): divide the image by the local intensity of its
homogeneous tissues; take the noise SD as the robust SD of the residual to the 3x3x3 mean in
the homogeneous dominant tissue; `NSR = sigma / T` with the intensity T of that tissue; filter
the normalised image with `h = 2 strength NSR` (0.5: h is the noise SD) and the local noise SD
as the Rician sigma; apply the change with the weight `min(1, 2 strength (1 - nsr_floor / NSR))`.

The helpers it needs (`cat_vol_resize` reduceV / dereduceV, `cat_vol_approx`, `cat_vol_grad`,
the box and distance morphology, `cat_vol_median3`, the bin edges of `histcounts`) are ported
step by step and kept static in that file. **libCAT's functions of the same purpose must not
be substituted.** With `vol_approx()` for the field the noise mask was 1.6 to 6 times as
large, NSR was off by -18% to +23% over 20 T1 images and by +26% against the truth on a
phantom: `vol_approx()` keeps the given values, so image / field is 1 on both sides of a
tissue border and edge voxels enter the noise estimate. `cat_vol_approx` smooths the given
values too, on a grid of about 8 mm, and that is what keeps the borders out.

Against MATLAB (CAT12 of 2026-12-04, R2023b) on the 20 images of `~/Dropbox/T1` and a phantom:
the noise mask has the same number of voxels on 17 of the 21 and one or two more or fewer on
4 (it is the same voxel for voxel on the three that were compared directly), the intensity
of the dominant tissue and NSR agree to four digits, and outside the voxels MATLAB clips the
filtered images differ by 5e-9 to 1e-4 of the tissue intensity (rms), where the filter itself
changes up to 0.13. An image takes 0.2 to 12 s with reading and writing, against 0.5 to 11 s
for the MATLAB function alone; the estimate is 0.6 to 0.7 s of that.

`clip` (0.01, `-clip`) limits the output to the 0.01 and 99.99 percentiles of the cropped box
as MATLAB does, also when nothing is filtered: that cuts the brightest 0.01% of the voxels, 200
to 6000 per image, vessels and fat among them; 0 limits to the range of the input instead. The
maxima equal MATLAB's on all 20 images. Deliberate differences: an image that gets a weight of 0
is not passed through the filter (MATLAB returns `(Y / field) * field`); no 4D data and no slice
correction.

What the modes do to real T1 images (8 of the 20; residual noise as NSR in the noise mask,
mean change in that mask in % of the tissue intensity, median out / in of the voxels at 15-45%
of the local tissue intensity, and non-zero voxels that become 0):

| | residual NSR | change in white matter | dark tissue | new zeros |
| --- | --- | --- | --- | --- |
| input | 0.017-0.125 | | | |
| old default (classic, h 0.05, sigma = h) | 0.005-0.024 | -1.7 to -27% | 0.00-0.85 | 24-86% |
| `-h 0.05 -sigma 0.05` | 0.005-0.026 | -1.7 to -16% | 0.13-0.85 | 0 |
| `-h 0.05` | 0.004-0.024 | -0.8 to +0.0% | 1.02-1.11 | 0 |
| **default now (strength 0.5)** | 0.016-0.049 | -0.7 to +0.0% | 0.95-1.00 | 0 |

The old default was not usable on T1 images: with sigma = h = 5% of the image *maximum*, which
is fat or a vessel, the Rician term removed everything below about 7% of it. The same sigma
still darkens the image with the new estimator. **So `CAT_OrnlmOptionsInit()` sets sigma to 0
and `-h` applies no Rician correction unless `-sigma` is given**; CAT12's kernel takes
sigma = h when it gets none (`sigma < 0` here), which is right only where h is the noise SD,
as in its own wrapper. `-h 0.05` alone is a strong filter: it takes 62 to 89% of the noise SD
and lifts thin dark structures by 2 to 11%.

Weaknesses of the scheme itself, all CAT12's and all measured:

- **It measures the background where the background is noise at tissue level.** On the 7 T
  image whose background sits at mid-grey (an MP2RAGE uniform image by its intensities) and on
  the unmasked R1 map of the set the "homogeneous tissue" is 65% of the volume, NSR comes out
  at 0.17 and 0.16, and both get the strongest filter of the set.
- **It is mild.** At strength 0.5 the noise SD drops by 2 to 61% (median 33%), and what
  remains is 1.1 to 3.3 times `nsr_floor`, not the floor.
- **Its thresholds are per voxel, not per mm** (relative gradient 0.15, erosion by 2 voxels), so
  the mask depends on the resolution; and the intensity of the dominant tissue is the centre
  of a histogram bin.

## Local adaptive segmentation (`CAT_VolLas`, `Include/CAT_Las.h`)

LAS maps a bias-corrected T1 image onto the label scale (background 0, CSF 1/3, GM 2/3, WM 1)
through tissue levels that vary over the image, so that a classification with one intensity
per tissue fits everywhere. The inputs are what `CAT_VolUnifiedSeg` writes (`-corrected`,
`-label`, for `-simple` also `-prob`), and `CAT_VolUnifiedSeg -las <file>` / `-las-simple`
run it on the segmentation in memory. `-las` is `CAT_VolLas` on `-corrected` and `-label`, bit
for bit (phantom and ADNI_005); `-las-simple` gets the means of the partial volume model as
peaks, as CAT hands its simple LAS the Gaussians of SPM. `CAT_VolLas` alone takes 1.4 s on a
1 mm image.

| function | what it is | front-end |
| --- | --- | --- |
| `CAT_LasSimple()` | `cat_main_LASsimple.m` of CAT12, step by step: single precision, counted in voxels, `cat12_vol_approx` | `CAT_VolLas -simple`, `CAT_VolUnifiedSeg -las-simple` |
| `CAT_Las()` | an estimator of its own | `CAT_VolLas`, `CAT_VolUnifiedSeg -las` |

On the inputs of a CAT12 run (IXI199, dumped from a shadowed `cat_main1639.m`) the port
reproduces CAT's simple LAS to float rounding (max |diff| 8.3e-7 on a scale of 0-2).

`CAT_Las()` takes its samples from the label map: voxels within `pure` (0.25) of 1, 2 or 3,
with a weight that falls to 0 at the edge of that window, that lie neither on an edge
(relative gradient above `grad_wm` 0.10 / `grad_gm` 0.20 per mm) nor on a thin structure
(|divergence| of the gradient direction above its 85th percentile, `div_pct`). T1Prep's
`apply_LAS` is this function, with `hold_peaks`: a peak that is given is where the pure tissue
ends up, where the default keeps the local levels as the samples have them. The levels are a normalised convolution of the samples on a
2 mm grid; where a kernel holds less than `support` the level of a kernel twice as wide takes
over, and finally the global one. That limits how far a level is carried, it does not make
it local: the widest white matter kernel of the defaults has 64 mm FWHM, and on IXI199 the
level still differed from the global one by up to 2.4% at 60-75 mm from the nearest sample.
The white matter level comes first (`fwhm_wm` 8 mm); grey matter (`fwhm_gm` 12 mm) is
estimated as a ratio to it, and the CSF level is the global CSF/WM ratio times the local
white matter level (a kernel of its own only with `fwhm_csf` > 0). Above white matter the
mapping keeps the GM-WM slope.

**The test is a spatial hold-out.** The levels are estimated from the samples in every other
12 mm cube of a checkerboard and scored in the cubes left out: SD over the cubes of the median
of deep white matter (target 3) and of the intensity at the central surface (target 2), x100.
Seven images, all from the label map and corrected image of `CAT_VolUnifiedSeg`:

| image | WM: global | simple | `CAT_Las` | GM: global | simple | `CAT_Las` |
| --- | --- | --- | --- | --- | --- | --- |
| HR075 | 8.77 | 3.88 | 3.86 | 18.48 | 13.77 | 11.72 |
| ADNI_005 | 10.40 | 4.69 | 4.19 | 10.37 | 11.33 | 9.02 |
| averaged scan | 8.41 | 4.97 | 3.48 | 11.68 | 9.84 | 8.27 |
| 7 T | 6.50 | 3.62 | 2.72 | 17.16 | 14.06 | 12.60 |
| motion scan (ADHD200) | 9.06 | 6.42 | 4.88 | 23.02 | 19.30 | 20.82 |
| yv98 | 5.31 | 3.73 | 3.67 | 15.76 | 13.31 | 11.54 |
| IXI199 | 8.24 | 3.85 | 3.18 | 10.03 | 9.73 | 8.23 |
| mean | 8.10 | 4.45 | 3.71 | 15.21 | 13.05 | 11.74 |

Better than the simple LAS for white matter in 7 of 7 (two within 0.06) and for grey matter in
6 (not on the motion scan), with FreeSurfer's central surfaces as with CAT's (HR075 14.16 ->
11.42, IXI199 12.50 -> 10.41). Without a hold-out, the SD over the medians of the DK regions
says the same on identical inputs (HR075 0.140 / 0.081 / 0.078, ADNI_005 0.071 / 0.071 /
0.050, IXI199 0.084 / 0.075 / 0.074 for global / simple / `CAT_Las`).

**Where the tissues are flat, the simple LAS invents a pattern.** Two phantoms (IXI199 and
HR075): inside the brain every voxel is the mixture of three constant intensities that the
label map says, plus noise of the SD of the real white matter (2.5-2.9%); no bias field. A
local method has nothing to correct there, so any regional variation it leaves is its own.
Segmented by `CAT_VolUnifiedSeg`, then both variants on its outputs; SD x100 over 12 mm cubes
of the median of the voxels that are pure tissue in the truth:

| | WM: global | simple | `CAT_Las` | GM: global | simple | `CAT_Las` |
| --- | --- | --- | --- | --- | --- | --- |
| IXI199 phantom | 1.40 | 2.12 | 1.41 | 2.42 | 5.49 | 1.98 |
| HR075 phantom | 1.21 | 2.35 | 1.23 | 2.10 | 6.64 | 2.29 |

With the simple LAS pure grey matter spans 1.90-2.11 (p5-p95 of the cubes; global 1.97-2.05)
and deep white matter comes out 0.02-0.03 below superficial white matter (2.98-2.99 against
3.01), a gradient the phantom does not have. Its samples are the voxels of a class, partial
volumes included, so its "grey matter level" follows how much CSF or white matter the cortex
of a region is mixed with. `CAT_Las` stays at the level of the global mapping (the floor here
is the bias field `CAT_VolUnifiedSeg` fits to an image that has none). The same phantoms gave
the peaks of `-las`: with the means of the partial volume model pure CSF came out at
0.96-0.97, with the peaks `CAT_Las` takes from the label map at 0.99-1.00.

What the test decided:

- **Narrow kernels.** The white matter SD rises with every step from 8 to 32 mm (ADNI_005
  4.19 -> 7.37); grey matter is best at 8-12 mm and worse at 24-48 mm.
- **The guards are needed.** Without the gradient and divergence limits the grey matter SD is
  worse in 4 of 4 images (HR075 13.85 against 11.72) and so is the white matter offset.
- **The local levels are not scaled to the global peaks.** Scaling them put deep white matter
  at 3.04 instead of 3.02.
- `pure` 0.15 gains 5% for white matter in 4 of 4 and loses for grey matter in 3 of 4; a second
  pass that dropped outlying samples changed nothing (removed); a CSF kernel of its own
  (`fwhm_csf`) has no measurable effect, for want of a measure, and is off.

Weaknesses, measured:

- **Deep white matter ends at 3.02-3.03** (offset x100: +1.7 to +3.1, simple -0.7 to +1.5):
  the level averages superficial white matter too, which is darker. On the phantoms, whose
  white matter is flat, it is 3.006-3.009, deep and superficial alike, so 0.01 of the offset
  is the peak and the rest is the real contrast.
- **Myelinated cortex stays bright.** Its voxels are labelled GM/WM mixtures and are no
  samples, so pericalcarine cortex is 2.19-2.21 on IXI199 and HR075 where the simple LAS,
  which takes its samples from the GM class, has 2.10 (not on ADNI_005: 2.04 against 2.08).
- **Deep nuclei** are left as they are: thalamus 2.3-2.6, putamen 2.1-2.3, pallidum 2.9.
  `-subcortical 1` (thalamus and basal ganglia of CAT's `cat.nii` through `-iy`) and
  `-subcortical 2` (any homogeneous tissue between GM and WM, no atlas) bring thalamus and
  putamen to 2.0-2.3 and cost white matter homogeneity (block SD 1.7 -> 2.2); both are off.
  The pallidum is as bright as white matter and stays there in CAT12 too.

### What CAT12's full LAS adds, and what was not ported

`cat_main_LAS.m` was run inside CAT12 (R2023b, shadowed `cat_main1639.m` and `cat_main_LAS.m`
with switches); volumes of the final `p0` in ml (CSF / GM / WM):

| | IXI199 | ADNI_005 | HR075 |
| --- | --- | --- | --- |
| default: full LAS with atlas | 344.0 / 596.7 / 502.7 | 444.7 / 612.0 / 522.0 | 287.6 / 726.1 / 586.9 |
| full LAS, neutral atlas | 344.1 / 595.8 / 503.7 | 445.0 / 612.0 / 521.8 | 286.6 / 722.7 / 591.4 |
| simple LAS | 351.8 / 578.2 / 512.8 | 454.7 / 590.1 / 531.8 | 286.9 / 725.9 / 588.8 |
| no LAS | 348.5 / 578.5 / 515.9 | 455.0 / 588.6 / 531.8 | 290.0 / 707.8 / 602.3 |
| default with myelination correction (`LASmyostr` 0.5) | 362.1 / 615.3 / 464.6 | 468.9 / 615.8 / 487.6 | 297.2 / 740.4 / 561.0 |

- **The atlas acts in the deep nuclei and nowhere else.** With every brain voxel labelled
  cerebrum the final volumes stay within 1 ml on the two 1 mm images and the grey matter
  drops by 3.4 ml on HR075 (label map RMSE 0.04-0.05). With the atlas the thalamus has
  +0.8 / +0.6 / +3.2 ml of grey matter, the putamen +0.6 / +0.3 / +1.0, the pallidum
  +0.2 / +0.2 / +0.3 (label medians of the LAS image, IXI199: thalamus 2.40 -> 2.35, putamen
  2.19 -> 2.03, pallidum 2.99 -> 2.89; HR075: 2.60 -> 2.32, 2.20 -> 2.06, 2.93 -> 2.84).
  Not ported; `-subcortical` is the stand-in.
- **The full LAS adds 18-23 ml of grey matter against no LAS on all three images, the simple
  LAS on one.** Full: +18.2 / +23.4 / +18.3 ml; simple: -0.3 / +1.5 / +18.1 ml. The first two
  images alone suggested that the simple LAS changes nothing because AMAP adapts by itself;
  HR075, whose grey matter is the least homogeneous of the three after the bias correction
  (hold-out SD 18.5 against 10.0-10.4 above), says otherwise.
  Where the full LAS puts it: cortex +5.7 / +10.2 / +8.0 ml (taken from CSF more than from
  white matter), the atlas' cerebral white matter +4.5 / +4.5 / +4.0, thalamus +2.3 / +2.3 /
  +4.3, putamen +2.2 / +1.7 / +2.6. The simple LAS has no consistent direction in the cortex:
  -4.9 / -2.5 / +5.2 ml.
- **The grey matter goes with the white matter level of the LAS image.** White matter sits at
  2.94 / 2.95 with the full LAS and 2.97 / 2.98 with the simple one on the 1 mm images, where
  their grey matter differs by 18-22 ml, and at 2.97 against 2.98 on HR075, where it differs
  by 0.2 ml. The cortex is as homogeneous with either (SD of the regional medians 0.064 /
  0.041 / 0.061 against 0.063 / 0.045 / 0.059); white matter is less homogeneous with the
  full LAS (block SD 3.1 / 3.1 / 1.7 against 2.2 / 2.2 / 1.6). Real images have no truth for
  that level, so the full LAS was not ported.
- **The myelination correction** takes another 38 / 34 / 26 ml out of white matter (GM +18.6 /
  +3.8 / +14.3 ml, CSF +18.1 / +24.2 / +9.6 ml). It is off in CAT26 and was not ported.

**On phantoms with flat tissues both of CAT12's variants cost accuracy, and half of the grey
matter the full LAS adds is there too.** CAT12 ran on the two phantoms above (no bias, no
local variation, truth known) without LAS, with the simple and with the full one; final `p0`
against the truth, error of the GM / WM volume in ml, RMSE where either is tissue, Dice of
GM / WM:

| | IXI199 phantom | | | HR075 phantom | | |
| --- | --- | --- | --- | --- | --- | --- |
| no LAS | -8.9 / -4.6 | 0.127 | 0.961 / 0.976 | +6.6 / -12.5 | 0.158 | 0.964 / 0.976 |
| simple LAS | -14.5 / -6.2 | 0.135 | 0.950 / 0.973 | +7.7 / -19.2 | 0.167 | 0.954 / 0.972 |
| full LAS | +0.9 / -11.1 | 0.131 | 0.960 / 0.972 | +19.4 / -22.8 | 0.161 | 0.960 / 0.971 |

No LAS is the most accurate on both, the simple LAS the least. The full LAS takes 6.5 /
10.3 ml more out of white matter than no LAS and adds 9.8 / 12.8 ml of grey matter, where it
adds 18-23 ml on the real images: the mean label error in the truth's GM/WM mixtures grows
from -0.016 / -0.040 to -0.035 / -0.065. Its grey matter volume on the IXI199 phantom is
the closest to the truth only because that gain meets the grey matter all three lose to CSF.
In CAT's own LAS images of the phantoms pure grey matter varies with an SD x100 of 5.7 / 8.9
(simple) and 4.0 / 5.4 (full) over 12 mm cubes -- on the outputs of `CAT_VolUnifiedSeg`,
`CAT_Las` has 2.0 / 2.3 and the global mapping 2.4 / 2.1 -- and the full LAS puts deep white
matter at 2.987 / 2.988. What this does not show is what a LAS gains where tissue levels do vary: the phantom
is the null case, and its truth is the mixture model of `CAT_VolUnifiedSeg`. What `CAT_Las`
does to a final segmentation is measured under *AMAP after LAS* below: through AMAP,
partition and PBT the thickness follows FreeSurfer's better with it than with the global
normalisation or CAT12's simple LAS in front, in 9 of 9 subjects.

Found in CAT12 on the way (to report there): `cat_main1639.m` passes `LASstr` > 1 unreduced
to `cat_main_LASsimple`, whose smoothing is therefore always 0; `LABl1 = 0` in
`cat_main_LAS.m` raises an error and the caller falls back to the simple LAS silently;
`cat_main_LASsimple` estimates its peaks from an image shifted by `min + 1`.

## Hemisphere partition (`CAT_VolPartition`, `Include/CAT_Partition.h`)

`CAT_VolPartition` turns a label map into the two hemisphere maps the surface path starts
from (`CAT_VolThicknessPbt`, `CAT_VolMarchingCubes`): the other hemisphere, cerebellum,
brainstem and third and fourth ventricle become CSF; thalamus, basal ganglia, ventral
diencephalon and the lateral ventricles become white matter, so that the white surface passes
over them. It is `get_partition` of T1Prep (`_partition.py`, with its `cortex_guard` and
`ventricle_fill`) in C, on the label map and `-iy` of `CAT_VolUnifiedSeg`: IBSR (aseg
numbering) names the structures, Neuromorphometrics (`-guard`) locates the cortex no fill may
enter. The atlases enter the library as a map of roles (`CAT_PART_*`,
`CAT_PartitionRolesAseg()`, `CAT_PartitionRolesNmm()`), so another atlas needs another table,
not other code. `-vox 0.5` writes the maps on 0.5 mm voxels, cropped to the hemisphere
(`CAT_PartitionResample()`: quadratic B-spline limited to the range of the source, as T1Prep
resamples its maps), which makes label map -> partition -> PBT -> marching cubes a chain of C
tools. `-parts` says what was done where.

**It is T1Prep's partition bit for bit.** On a 0.5 mm image (yv98, 61 million voxels) both
maps equal those of `get_partition` in every voxel -- with the guard, without it, and with
the atlases sampled through `-iy` in C -- and the Euler numbers equal T1Prep's. It takes 4.6 s
with reading and writing. The options are T1Prep's step counts as lengths (count x 0.5 mm),
so the steps follow the voxel size: `max(1, round(mm / mean voxel size))`, with a tolerance
of 1e-4 steps so that a voxel size carrying the rounding of a float32 header (1.00000012)
gives the count of 1.0 -- at 1 mm five of the defaults sit exactly on a tie.

**One deliberate departure: the closings are exact at the border of the volume.** T1Prep's
closings (and `morph_box()`) take what lies outside the volume for background in their final
erosion too, so they delete everything within their radius of a face. A tissue voxel there
ended on neither side, and what is on neither side stays in *both* maps: with IXI199 cut
10 mm into the hemispheres at each of its six faces, 1554-3988 voxels per cut. `part_close()`
continues the volume by background where the mask comes that close to a face, and the count
is 0 in all six. A brain that keeps its distance from the faces is not touched (lh and rh
byte-identical on IXI199, HR075, ADNI_005 and two oblique volumes, native and at 0.5 mm);
where it does not, 0.7-4.9 ml per map change, all of it tissue of the other side removed.
T1Prep's `get_partition` still has the defect.

**It is made for the 0.5 mm grid.** On the native grid against the same label map resampled
to 0.5 mm, maps compared after resampling back (per hemisphere):

| | steps in mm (this tool) | T1Prep's voxel counts unscaled |
| --- | --- | --- |
| IXI199 (0.94 x 0.94 x 1.2 mm): changed by > 0.5 | 3.5 / 3.8 ml | 5.8 / 6.2 ml |
| ... white matter mask differs | 6.2 / 6.1 ml | 7.5 / 8.0 ml |
| HR075 (0.75 mm): changed by > 0.5 | 2.5 / 2.4 ml | 4.0 / 3.9 ml |
| ... white matter mask differs | 8.2 / 9.8 ml | 9.1 / 10.7 ml |

Scaling the steps removes about 40% of what the grid changes in the maps; most of the
difference in the white matter mask is the resampling of the label map itself.

### The 0.5 mm maps (`-vox`)

`CAT_PartitionResample()` puts a hemisphere map on a lattice of isotropic voxels whose outer
edges are those of the source volume, so both hemispheres lie on one lattice, and keeps the
box around the hemisphere with `-border` (3 mm) to spare. The header was checked by sampling
the native map at the world position of every voxel of the `-vox` map: the same to 1e-5 on
IXI199 (0.94 x 0.94 x 1.2 mm, stored PSR) and HR075 (0.75 mm, PIL), where half a voxel along
any axis gives a mean difference of 0.015-0.022.

**The box follows the hemisphere, not the islands beside it.** The right side is whatever the
left mask does not hold, so its map collects stray voxels of the left side: 12-40 islands and
0.03-0.12 ml per map on four brains, against 0-4 islands in the left map. Marching cubes
drops them, but on native grids they widened the box of the right hemisphere by 19% (HR075)
and 8% (ADNI_005); 1% on a 0.5 mm image and 0% on IXI199. The box is therefore taken from the
26-connected parts of at least 1/1000 of the content (`CAT_PART_CROP_ISLAND`), labelled
inside the box of all content, which costs 0-1 s. The maps are the same voxel for voxel
inside the smaller box, and the main body keeps its border. The islands themselves stay in
the maps, as in T1Prep's.

**Partition first, then upsample.** CAT12 partitions on the native grid and interpolates the
hemisphere maps; T1Prep's label map is on 0.5 mm voxels before it is partitioned. Both orders
from the same label map of `CAT_VolUnifiedSeg`, through PBT and marching cubes (a: `-vox 0.5`
on the native map; b: label map to 0.5 mm by the same quadratic B-spline, `iy` trilinearly,
then the partition), thickness against FreeSurfer's at its central surface:

| | IXI199 (1 mm) a | b | HR075 (0.75 mm) a | b |
| --- | --- | --- | --- | --- |
| voxels changed by the topology correction, lh / rh | 8 / 3 | 1 / 66 | 1 / 137 | 1663 / 77 |
| MAE, whole cortex (mm) | 0.501 | 0.506 | 0.470 | 0.477 |
| MAE, lingual / fusiform | 0.550 / 0.556 | 0.580 / 0.568 | 0.522 / 0.536 | 0.538 / 0.560 |
| r, lingual / fusiform | 0.39 / 0.67 | 0.49 / 0.74 | 0.57 / 0.49 | 0.61 / 0.55 |

Order a has the lower error in 15 of 16 comparisons (whole cortex and seven regions per
brain, by 0.002-0.038 mm) and takes 2-3 s instead of about 10. Order b keeps more of the
cortex on the tentorium, where its margin around the cerebellum is 0.5 mm instead of a native
voxel: the thickness there follows FreeSurfer's better (r) but lies further above it (2.26
against 2.14 mm in the lingual gyrus of IXI199, FreeSurfer 1.80). What matters far more than
the order is the kernel: with the label map of IXI199 brought to 0.5 mm trilinearly before
the partition the whole-cortex error was 0.594 mm.

The thickness itself is not the partition's: from the label map of `CAT_VolUnifiedSeg` PBT
gives a mean of 2.73 mm on IXI199, from CAT's `p0` of the same brain 2.59 mm (FreeSurfer
2.37), with errors of 0.50 and 0.42 mm. What CAT does between its unified segmentation and
`p0` is LAS, AMAP and a cleanup; the first two are in the chain now (*The segmentation
chain* below), the cleanup is not.

### Against CAT12's partition (`cat_vol_partvol.m`), which was not ported

`Yl1` and `YMF` were dumped from CAT12 runs of IXI199 and ADNI_005 and applied to CAT's final
`p0` as `cat_surf_createCS4` applies them (fill where `YMF` and not within 2 mm of the
hippocampus, side by the parity of the code, cerebellum, brainstem, optic nerve and vessels
removed). `CAT_VolPartition` ran on the same `p0`, atlases through the `iy` of
`CAT_VolUnifiedSeg` (CAT's own `Yy` instead changes none of the conclusions). Volumes in ml:

| | IXI199 | ADNI_005 |
| --- | --- | --- |
| GM+WM given to the same hemisphere | 945.6 | 985.6 |
| ... to the other one | 1.3 | 2.0 |
| removed by both | 153.3 | 145.7 |
| removed by C only | 4.7 | 6.8 |
| removed by CAT only | 8.1 | 7.3 |
| raised to white matter by C only | 10.2 | 10.9 |
| ... by CAT only | 2.5 | 5.6 |

- **The sides agree to 0.1-0.2%**, without CAT's region growing and side alignment.
- **CAT removes the ventral diencephalon** (5.6 / 5.7 ml, its midbrain label), which T1Prep
  fills as white matter; it also removes what it takes for vessels (0.7 / 0.3 ml) and the
  optic nerve (0.3 ml).
- **C removes cortex on the tentorium** that CAT keeps (lingual and fusiform gyri, 1.9 / 2.1
  ml on these 1 mm grids; see below), and CAT removes other cortex there that C keeps (1.3 /
  0.5 ml).
- **C fills more**: 6.5-6.7 ml of grey matter and 3.5-4.4 ml of CSF that CAT leaves -- ventral
  diencephalon, voxels labelled below white matter inside cerebral white matter (3.9 / 3.1
  ml), thalamus. CAT fills other such voxels in white matter (1.1 / 3.1 ml; its WMH label is
  among them) and parahippocampal cortex (0.3 / 0.6 ml).

Handles of the white matter (voxels >= 2.5, largest component) of the hemisphere maps, lh / rh:

| | IXI199 | ADNI_005 |
| --- | --- | --- |
| sides only, nothing filled | 349 / 242 | 277 / 357 |
| CAT's fill mask | 407 / 283 | 279 / 346 |
| CAT's fill mask and the gap closing of `fillVentricle` | 239 / 141 | 124 / 168 |
| `CAT_VolPartition` | 269 / 145 | 183 / 247 |

Through PBT and marching cubes neither partition is ahead. Both kinds of maps, made from
CAT's `p0` on the native grid, went to 0.5 mm by the same cubic spline. The topology
correction changes 2047 / 155 and 119 / 296 voxels with CAT's maps and 1697 / 1076 and
1041 / 23 with those of `CAT_VolPartition` (lh / rh of IXI199 and ADNI_005; fewer with CAT's
in 2 of 4 hemispheres). PBT thickness against FreeSurfer's on IXI199, the one brain with that
reference: whole cortex MAE 0.415 mm for both; CAT's maps are closer in lingual, fusiform and
parahippocampal cortex (0.460 / 0.454 / 0.599 against 0.475 / 0.505 / 0.609 -- the cortex on
the tentorium, where the margin around the cerebellum is a whole voxel of a 1 mm grid), those
of `CAT_VolPartition` in entorhinal, medial orbitofrontal and insular cortex (0.754 / 0.459 /
0.389 against 0.871 / 0.482 / 0.396).

What `cat_vol_partvol.m` has and this lacks: the atlas is grown onto the subject's tissue
instead of being trusted (downcut region growing), vessels and white matter hyperintensities
are detected from intensity, stroke lesions are masked, and its labels feed gcut, the cleanup
and the WMH correction as well. A label map that calls a WMH grey matter leaves a hole in the
white matter of the hemisphere map here, unless the fill happens to reach it. A faithful port
would need helpers that libCAT does not have bit-exact (`cat_vol_median3c`, `cat_vol_div` with
voxel size, `cat_vol_approx` 'nh', the `'de'` / `'dc'` morphology, `localstat` with MATLAB's
borders). Found on the way, to report in CAT12: `Ya1>0 & ~YA==LAB.BV` (lines 386, 439, 448) is
always false by operator precedence, so those three `cat_vol_median3c` calls do nothing;
likewise `~Ya1==LAB.TH` (658); the condition at 579 is always true.

Measured and not done:

- **The gap closing of `cat_surf_createCS4`** (`fillVentricle`: within 3 mm of the fill mask
  the map is replaced by its Gaussian-smoothed copy where that exceeds 2.1). On the label map
  it removes 40-74% of the handles (table above; on the maps of `CAT_VolPartition` 269 -> 163,
  145 -> 38, 183 -> 63, 247 -> 99) and lowers 2.3-3.2 ml of white matter per hemisphere below
  2.5 on the way. Through PBT and marching cubes on three brains at 0.5 mm, with CAT's kernel
  in voxels (3 voxels, sigma 1) and in mm (5 voxels, sigma 2), the voxels the topology
  correction changes go 8278 -> 101 / 0 on one hemisphere and 1074 -> 4798 / 6826 on another
  (the other four: 521 -> 1056 / 102, 176 -> 231 / 217, 1 -> 0 / 0, 1 -> 1 / 0). That count is
  one or two large defects resolved one way or the other; it does not follow the handles of
  the label map. The PBT thickness against FreeSurfer's does not gain either: whole cortex
  MAE -0.006 to +0.001 mm, parahippocampal cortex worse on 3 of 3 brains (+0.001 to +0.039),
  the insula better on none.
- **Opening and closing both sides, not the left alone** (T1Prep opens and closes only the
  left mask before the dilation): 0.11 / 0.19 ml. Kept as T1Prep has it.
- **Letting the margin around the cerebellum spare guarded cortex.** The one-voxel margin
  takes 0.9-1.15 ml of guarded cortex per brain at 0.5 mm (3.4 ml on a 1 mm grid), lingual and
  fusiform gyri where they lie on the cerebellum. By FreeSurfer 8's surfaces 60-64% of it is
  in the cortical ribbon (kept lingual and fusiform cortex: 80-93%; atlas cerebellum beside
  it: 3-5%), its outer layer by the distance to the central surface (1.3-1.5 mm against
  0.7-0.8). Sparing it changes the PBT thickness at 5-21% of the lingual and fusiform vertices
  and raises it by 0.02-0.05 mm where plain PBT already exceeds FreeSurfer's thickness by
  0.4-0.6 mm: the error against FreeSurfer grew in both regions on 3 of 3 brains.

## The segmentation chain (`CAT_VolSegment`, `Include/CAT_Segment.h`)

`CAT_VolSegment` runs the stages in the order CAT12 runs them (`cat_main1639.m`): unified
segmentation, LAS, AMAP on the LAS image, partition into hemisphere maps; before LAS, dura and
veins at the skull are taken out of the label map (below). It is a thin wrapper around
`CAT_Segment()`, and its options are deliberately few: the outputs (`-label`, `-prob`,
`-corrected`, `-las`, `-wmh`, `-lh`, `-rh`, `-y`, `-iy`, `-mwp1`, `-mwp2`, `-rp1`, `-rp2`, `-report`,
`-regions`, `-params`), the atlases (`-atlas`, `-guard`, `-vessels`, `-lesions`, `-region-atlases`,
`-deform-template`), `-no-dura`, `-no-las`,
`-amap`, `-skullstripped`, `-no-sanlm`, `-mask`, `-grid`, `-vox`, `-threads`, `-verbose`. The
unified segmentation runs with T1Prep's settings and on T1Prep's working grid (next section),
the other stages with their library defaults; whoever needs another setting chains the single
tools.

**T1Prep runs this function and no copy of it** (after 0.10.0, `cat_surf.vol_segment`), so a stage
is changed here and nowhere else. T1Prep hands in its networks as a callback (`CAT_Net`), gets a
callback at every step for its progress bar (`CAT_SegmentOpts::step`), and takes the volumes of
atlas regions (`CAT_RegionVolumes()`) and warped maps from the working grid (`keep_grid`,
`CAT_SegmentResult::grid`).

**The quality of the image** (`CAT_ImageQA()`, `Include/CAT_ImageQA.h`) is the last step, wherever the
label map is an output; `-report` has it under `"quality"`. It follows CAT26's default,
`cat_vol_qa201901x.m`, step by step, and its marks are those `upate_rating()` of `cat_vol_qa.m` sets
for that version, so nothing here is calibrated. The reference was the MATLAB code itself, run in
Octave with CAT12's mex files and SPM's kernel. On 26 images (3 T, 7 T, MP2RAGE, the phantom with
noise up to 25 %, 2.5 mm slices) the marks differ by at most 0.02 (NCR), 0.04 (ICR), 0.02 (contrast),
0.003 (res_ECR), 0.17 (FEC), and IQR by 0.02 and SIQR by 0.12. What matters for that:

- `CAT_SpmSmooth()` and not `smooth3()`: SPM's kernel is convolved with a triangle, and the noise
  depends on it.
- Voxels without any slope count as missing in the resolution (`steepness()`), as
  `cat_vol_localstat` leaves out zeros.
- The bias field is estimated on the voxels of the image, before they are brought to 1 mm.
- FEC is not reproduced to the digit: it counts handles, and one voxel changes it. On purpose it
  lacks a jump of `cat_main_gintnorm.m`, which maps voxels brighter than twice white matter from 2
  down to 0.28 (`numel(T3th)/isc/6`); bright vessels at 7 T are the only ones there.
- IQR and SIQR are missing when one of their measures is; CAT12 then rates by the voxel size alone.
- The noise is the lower one of white matter and CSF. CAT12 writes a mixture weighted by volume,
  but compares mm^3 with a limit of 200 that looks like ml, so CSF always has the full weight.

**The regions** (`CAT_RegionVolumes()`, `-regions` with `-region-atlases`) are read from the working
grid, so `-grid 0` has none. The volumes are those of T1Prep's former Python code to rounding, for all
17 atlases of CAT-Templates. The table beside an atlas is read as it comes out of Excel or R too
(quotes, byte order mark). A comma may stand in the path of an atlas (`CAT_SegmentIOSplitFiles()`),
since `CAT_Preprocess` hands in the paths of its data folder.

T1Prep up to 0.10.1 had a version of the quality measures in Python with a plain Gaussian, without FEC
and with limits of its own: its NCR was 21 to 42 % higher on these images, and its marks cannot be
compared with these.

`Lib/CAT_Segment.c` has three layers: `segment_two_pass()` (registration, filter, skull-strip in RAS
order), `segment_on_grid()` (image to the working grid, results back) and `segment_image()`, which
runs the `stage_*()` functions on one grid. They share the struct `Stages`; every map in it belongs
to `segment_image()`. The caller names the maps it wants in `CAT_SegmentOutputs`.

**Without `-amap`, `-vessels` and `-wmh` LAS changes no result.** Only these and the `-las` output read the LAS image,
so LAS does not even run without them (`"las": {"done": 0}` in the report). `-no-las` without one of the two is
therefore refused; it used to be accepted and to change nothing.

**With `grid` 0, `denoise` 0, `dura` 0 and without AMAP it is the chain of the single tools bit
for bit**, given the same options. On IXI199 the label map,
corrected image, `iy` and LAS image equal the files of `CAT_VolUnifiedSeg` and `CAT_VolLas`
byte for byte, and `-lh` / `-rh` those of `CAT_VolPartition -vox 0.5 -iy -guard` on that
label map (checked with the library defaults the tool had before the working grid). The
atlases are sampled through the positions in mm in single precision, as the tools pass them
in a file. `tests/test_segment.c` asserts the same for the library calls on the head phantom
of `tests/useg_phantom.h` (shared with `test_unifiedseg.c`).

The file helpers the segmentation tools share are in `Lib/CAT_SegmentIO.c`, and all four
tools (`CAT_VolSegment`, `CAT_VolUnifiedSeg`, `CAT_VolLas`, `CAT_VolPartition`) and the
Python mirrors go through them: a template series from one name, a list or all names
(`CAT_SegmentIOReadSeries()`), the atlas, an inverse deformation with its voxels without a
position (`CAT_SegmentIOReadInverseDeformation()`), whether two files share a grid
(`CAT_SegmentIOSameGrid()`), the voxel size, the header of a derived image, the test of every
output name before any work (`CAT_SegmentIOCheckOutput()`), the `-vox` header and the
deformation file. `CAT_VolShoot` uses them too, but has a series reader of its own, which
derives levels that are missing. `tests/test_segment_files.sh` runs it and `CAT_VolUnifiedSeg` on
small files.

One segmentation takes 140-280 s with 4-5 threads on the MacBook Air M5 while other jobs run, and
up to 6.2 GB, whatever the image: every stage runs on the 0.5 mm working grid (no timing on an idle
machine yet). With `-grid 0` and the old settings IXI199 (1 mm) took 40 s: unified segmentation
37 s, LAS 0.9 s, AMAP 1.8 s, partition and resampling 0.6 s.

### The unified segmentation of T1Prep, on its working grid (`-grid`)

`CAT_Segment()` runs the unified segmentation as T1Prep `--unified-seg` does, in two passes
(`segment_two_pass()`):

1. the affine registration and the decision whether the image is skull-stripped, on the
   image as it came (`CAT_UnifiedSegAffine()`);
2. SANLM at the resolution of the image (`denoise`, `-no-sanlm`);
3. the filtered image on a grid in template space (`grid`, 0.5 mm; `Include/CAT_SegmentGrid.h`)
   by quadratic B-spline, voxels whose nearest original voxel is 0 staying 0;
4. every stage on that grid, with the affine fixed to the identity and T1Prep's settings:
   `samp` 2, `biasfwhm` 45, no filter and no noise of the library, `cleanup` 3, `pve_mrf` -1,
   `regstr` 1, and with the bias field from coarse to fine (`bias_levels` 2), which T1Prep
   has after 0.9.8;
5. everything back: label map, fractions, LAS image and `iy` trilinearly, the corrected image
   as filtered image times bias field, the hemisphere maps from the working grid straight onto
   the `-vox` lattice of the image (`CAT_PartitionReslice()`), volumes by the determinant.

The grid follows from the templates alone (`CAT_SegmentGridTemplate()`: three times as many
voxels between the same corner centres, axes towards RAS), so no further template file is
needed; for CAT's 1.5 mm series it is T1Prep's 339 x 411 x 339 voxels. The image is brought
to RAS order first, so the result does not depend on the storage order (asserted).

**Why: the settings and the grid were the whole difference to T1Prep.** With the library
defaults on the grid of the image the thickness differed from T1Prep's by up to 0.3 mm on
the same surface chain (`CAT_SurfEstimate` on T1Prep's own maps: MAE 0.003 mm). Where it came
from (GM / WM of the label map in ml, RMSE against T1Prep's in tissue; `biasfwhm` was 30 in T1Prep
and 60 in the library then):

| ADNI_014_S_0328 | GM / WM | RMSE |
| --- | --- | --- |
| T1Prep | 513 / 571 | |
| library defaults, grid of the image | 553 / 515 | 0.183 |
| ... `biasfwhm` 30 alone | 525 / 564 | 0.140 |
| ... `regstr` 1 alone | 544 / 529 | 0.166 |
| ... SANLM instead of ORNLM and noise | 565 / 496 | 0.211 |
| all of T1Prep's settings but `biasfwhm` | 554 / 511 | 0.197 |
| all of T1Prep's settings | 524 / 563 | 0.116 |
| **and the working grid (now)** | 513 / 571 | 0.034 |

- **`biasfwhm` is the one setting that decides**; the others cancel each other here.
- The grid is not a refinement: on the ADHD200 motion scan the settings alone made the
  thickness worse (bias +0.44 mm against T1Prep, +0.33 with the defaults, +0.05 with the grid).
- **LAS is not involved.** T1Prep's LAS reaches its label map only through the vessel
  correction. Its Python steps after the segmentation -- dura removal and vessel correction --
  change the mean thickness by 0.024 mm on ADHD200 and 0.009 mm on Schneider sub-03, the two of
  seven images where they remove most white matter, so they were not ported. Its brain mask only takes a rim of
  CSF (26 ml on IXI199, 0.05 ml of it with a label above 1.5), which no surface sees; hence the
  CSF volume here is higher.

Thickness on 13 scans (both hemispheres, sampled at T1Prep's central surface, mm; ADHD200 and the
infant BUSS02 left out; everything here with `biasfwhm` 30):

| | bias | MAE | r | regional r / MAE |
| --- | --- | --- | --- | --- |
| before - T1Prep | +0.156 | 0.257 | 0.845 | 0.913 / 0.192 |
| **now - T1Prep** | -0.002 | 0.107 | 0.955 | 0.970 / 0.067 |
| ... without sbg52 | +0.029 | 0.083 | 0.969 | 0.987 / 0.041 |
| before - CAT26 | -0.110 | 0.304 | 0.754 | 0.801 / 0.214 |
| now - CAT26 | -0.270 | 0.358 | 0.743 | 0.813 / 0.309 |
| T1Prep - CAT26 | -0.268 | 0.347 | 0.746 | 0.822 / 0.301 |
| before - FreeSurfer 8 (8 scans) | -0.100 | 0.461 | 0.548 | 0.828 / 0.203 |
| now - FreeSurfer 8 | -0.211 | 0.452 | 0.564 | 0.826 / 0.236 |

**Closer to T1Prep is not closer to the references**: the cortex got 0.11-0.16 mm thinner, as
T1Prep's is, and the MAE against CAT26 rose.

**sbg52 failed at `biasfwhm` 30** (MAE 0.397 against T1Prep, GM 551 ml against 615) although the two
fits are the same to 0.003 in log-likelihood. `pve_setup()` dropped the whole EM refinement of the
pure intensities once one of them had moved by more than half the smallest tissue distance; CSF
moves from 54 to 39 there, just over that limit in one program and just under it in the other. The
limit is meant to keep a tissue from drifting into its neighbour, but it also counted a move away
from it, as this one is. Now only moves towards another tissue count (`pve_means_drift()`;
`test_csf_moves_outwards`). At 30 mm the MAE of sbg52 falls from 0.397 to 0.081 mm against T1Prep
and from 0.718 to 0.387 mm against CAT26 (0.339 at 45 mm); at the 45 mm in use the label maps of
all eleven scans tried are bit-identical, so the tables here, made before the fix, hold.

### Why `biasfwhm` is 45

T1Prep had 30, for 7 T images; both use 45 since December 2026, and the library default followed
from 60. Label RMSE in the brain against the known truth of simulated scans (t1sim, SNR 25,
working grid 0.75 mm):

| anatomy, bias field | 20 | 30 | 45 | 60 |
| --- | --- | --- | --- | --- |
| HR075, none | 0.199 | 0.195 | 0.192 | **0.192** |
| HR075, 45% very local (strength 4) | 0.201 | **0.196** | 0.197 | 0.205 |
| HR075, 90% very local | 0.204 | **0.200** | 0.212 | 0.249 |
| ADNI_014, 30% smooth (strength 2) | | 0.150 | 0.136 | **0.131** |
| ADNI_014, 30% measured (A) | | 0.156 | 0.138 | **0.124** |
| ADNI_014, 45% very local | | 0.149 | **0.133** | 0.144 |
| IXI199, 30% smooth | | 0.154 | **0.136** | 0.137 |
| IXI199, 30% measured (A) | | 0.156 | **0.141** | 0.141 |
| IXI199, 45% very local | | 0.155 | **0.144** | 0.152 |

All of this is with the field fitted directly; *The bias field from coarse to fine* repeats it
with the schedule, and 45 stays.

- 20 mm is worse than 30 in every case tried. 45 is best or within 0.014 of the best everywhere;
  what it costs against 60 is where the field is smooth (0.005 and 0.014 on ADNI_014).
- **On real scans the choice hardly matters.** MAE of the thickness at 30 / 45 / 60: 0.334 / 0.312 /
  0.311 against CAT26 (6 scans), 0.442 / 0.434 / 0.436 against FreeSurfer 8 (5 scans), and most of
  the gain is one atrophic brain (ADNI_014: 0.412 / 0.312 / 0.310, WM 571 / 533 / 533 ml, CAT26 487).
- **The 7 T scan does not confirm it.** Against CAT26 the MAE falls (0.401 -> 0.377) but the regional
  r does too (0.803 -> 0.754, 60 mm 0.756), beyond the 0.03 set as the limit beforehand; without
  the entorhinal cortex it rises (0.860 -> 0.887). That scan looks like an MP2RAGE uniform image,
  whose receive field is divided out already, so a 7 T MPRAGE is still to be tested.
- The truth of ADNI_014 and IXI199 was made with T1Prep's segmentation at 30 mm, and its tissues
  have one intensity each: the test cannot show what a field does to real regional contrast.

**T1Prep's hemisphere maps were stretched up to 0.9.7, this tool's never were.** T1Prep sampled
them with `align_corners` (the corner *centres* of the two lattices coincide) under a header for
which the outer *edges* coincide (`get_resampled_header()`). The maps, and with them all
surfaces, were too large by (voxel size - 0.5) / field of view: 0.18% in plane and 0.39% along
the 1.2 mm slices of IXI199, i.e. up to 0.35 mm at the edge of the field of view. Fitting the
hemisphere maps to the tool's own native label map finds 0.20-0.21% and 0.35-0.39% for T1Prep and
0.05-0.08% here, which is what the trilinear label map alone gives. 0.9.8 keeps the header and
corrects the sampling (`lattice_transform()`). On a scan simulated from IXI199, whose 0.5 mm truth
is known, the scale error of the maps fell from 0.30-0.34 / 0.18-0.20 / 0.15-0.16% (x / y / z) to
at most 0.10%, their shift from 0.13 mm to 0.003 mm and the label RMSE from 0.100 to 0.088. The
surfaces of IXI199 lose 0.5-0.6% of their area and 0.005-0.013 mm of mean thickness, so results of
0.9.8 and earlier versions should not be mixed. An image of 0.5 mm is not affected.

### Tissue maps in template space (`-mwp1`, `-mwp2`, `-rp1`, `-rp2`)

`CAT_SegmentWarp()` and `CAT_SegmentAffine()` put the grey and white matter of `-prob` on the
grid of the templates, the grid of `-y`. The warped map is a trilinear pull through `y`, and
the modulated one (`mwp`) multiplies it by `|jac| |det M_image| / |det M_template|`. `jac` is
the shooting's own Jacobian, in voxel units and affine included, not a finite difference of
an inverted field. That is CAT12's shooting path (`cat_io_writenii` pulls whenever
`trans.warped` has `w` and `yi`, which `run_Shooting` always sets) and T1Prep's `_shoot.py`.
CAT12 additionally fills the Jacobian at the border and smooths it and the result by half the
voxel size; that is not done. The affine map (`rp`) pulls at `M_image^-1 Affine^-1
M_template`, unmodulated, as CAT12's `rp*_affine` (`spm_slice_vol`, trilinear). Outside the
image both are 0 beyond 0.05 voxels, the margin of SPM's pull. CAT12 gives NaN there.

Measured on IXI199 with T1Prep's six-class `Template_*_GS` as templates and deformation
templates:

- The modulated maps keep the volume of the image: GM 576.9 -> 577.6 ml, WM 533.1 -> 533.9 ml
  (`-verbose` prints both).
- Against T1Prep 0.9.0's `mwp1`/`mwp2` of the same scan: r 0.88 / 0.93, volumes 574.0 /
  513.2 ml. Against CAT12's: r 0.79 / 0.85, 566.7 / 507.6 ml. The segmentations differ, so
  these are agreements, not errors.
- The affine maps cover the template's brain with a Dice of 0.896 (the warped ones 0.920), with
  the centroid within 2 mm. They correlate with the sharp Template_4 GM at only 0.29, which
  is the thin cortex under an affine's residual misalignment, not a misregistration: with
  Template_0 the correlation is 0.74.
- `-rp1` alone does not run the second registration (21 s instead of 33 s) and gives the same
  map as a run with the deformation, because the affine comes from the unified segmentation.

`tests/test_segment.c` (`test_template_maps`) uses an image stored with x mirrored, a rotating
and zooming affine, and a deformation equal to that affine. It checks that the affine map of a
linear function is exact, that the warped map equals the affine one, that modulation divides
by the zoom cubed whatever the sign of the Jacobian, and that a smooth ball keeps its volume
to 0.05%.

### Dura and veins at the skull (`CAT_DuraRemove()`, `Include/CAT_Dura.h`, `-no-dura`)

Dura and veins at the skull can be as bright as white matter, and the unified segmentation then
labels them so. AMAP cannot take that back: its limit only keeps it from *adding* tissue. On
sii39 it was 5.5 ml of "white matter" and 13 ml of tissue on top of the brain, and the surfaces
ran around it. With `-atlas`, `CAT_Segment()` now makes such strips CSF before LAS, in the label
map and in the fractions, with or without AMAP (`dura`, default 1). All millilitres in this
section count at the size of the template, as the log does; the report has those of the image
(sii39: 13.0 against 9.6 ml).

A strip starts from voxels with a label of at least 2.5 and at least 95% of the intensity of
white matter, up to 3 mm below the hull (the label map closed by 8 mm), where the deformed
template has less than 5% white matter and at least 10% CSF, **and where the label falls to CSF
or grey matter (at most 2.05) within 3 mm towards the inside**. It goes on through connected
voxels under looser limits, needs 10 mm^3 to start from, and takes with it the tissue within
1 mm on its outer side. Only where the nearest voxel the atlas names is cerebrum: in 002 it took
1 ml of the cerebellum before.

**No single limit keeps the rule off the cortex.** Tissue (label >= 1.5) it takes from inside and
from outside CAT26's pial surface, by more than 0.5 mm, summed over 19 scans, with a Python
version of the rule; the library's takes 0.7 and 24.1 ml:

| | inside (largest scan) | outside |
| --- | --- | --- |
| **all limits** | 0.6 (0.1) ml | 24.2 ml |
| without the label underneath | 3.0 (0.7) ml | 30.4 ml |
| without the CSF of the template | 2.4 (0.5) ml | 29.8 ml |
| without the minimum size | 5.5 (1.3) ml | 50.7 ml |
| without any of the three | 46.1 (15.8) ml | 67.2 ml |

The limits were set on ten of these scans. On the nine others it removes 0 to 0.5 ml (nothing in
the 7 T scan and the R1 map), all of it outside CAT26's pial surface; in the motion scan
(ADHD200) 1.7 ml, vessels and tissue at the skull base, 0.04 ml of it inside, and in the infant
0.3 ml of the orbit. Largest amounts: sii39 13.0 ml, yv98 8.0, sbg52 3.1, sub-02 2.1; FreeSurfer's
pial surface lies further out than CAT26's in the first two and has 1.4 and 1.2 ml of it inside.

**It cleans up surfaces and does not make the thickness more accurate.** The surface chain on the
16 scans whose maps change (AMAP, gate 1.5, without the sphere), without -> with:

- sii39: glued vertices 3.3 / 2.4% -> 0.6 / 1.3% (lh / rh), surface area -2.7 / -1.4%, 3.4 / 1.8% of
  the vertices move by more than 1 mm. The errors barely move: against CAT26 MAE 0.247 -> 0.244 mm
  and r 0.772 -> 0.777, against FreeSurfer 8 0.439 -> 0.440 mm and 0.605 -> 0.600.
- All 16 against CAT26: MAE 0.308 -> 0.308 mm, r 0.788 -> 0.789; eight against FreeSurfer 8: 0.415
  and 0.604 both. The mean thickness of a hemisphere changes by at most 0.006 mm. The glued fraction
  falls from 0.79 to 0.68% on average, but rises in sub-02 rh (2.8 -> 3.4%).
- Single vertices moved more than the rule accounts for, because the strength of the folding
  correction reacted to small changes of the mesh: ADNI_AD lh, where 0.5 ml go, had 18% of its
  vertices changed by more than 0.1 mm (the PBT thickness: 4.5%). Fixed, 4.7% now; see *Folding
  correction*. The numbers above are from before that.

Weaknesses: dura that is labelled grey matter stays, and so does everything without an atlas. It
takes 5.5 s on the 0.5 mm grid. `-no-dura` gives the maps of the version before byte for byte
(16 hemisphere maps). `tests/test_dura.c` puts a strip on a phantom, cortex that is as bright
beside it, and the strip over the cerebellum.

### AMAP after LAS (`CAT_SegmentAmap()`, off by default since 32ea298, `-amap`)

CAT12 runs AMAP on the LAS image, from the labels of the unified segmentation
(`cat_main_amap1639.m`: 10 iterations, lattice 64 mm, partial volumes, adaptive MRF), and
cleans up after it. `CAT_SegmentAmap()` is libCAT's `Amap()` with what that needs:

- the brain is where the initial label is at least 0.5, the initial classes are the rounded
  labels, and the estimation runs on the bounding box of the brain, so the result does not
  depend on the field of view (asserted: same labels in a larger volume and with the brain
  at the border). It does depend on that box, whose corner anchors the lattice: one stray
  voxel with a label of 1 placed 16 slices below the brain of IXI199 moves 28729 voxels by
  more than 0.1 and grey matter by -9.9 ml -- as much as a change of the lattice spacing
  does. On the real label map the extreme planes of the box hold 2, 28 and 44 voxels.
  Taking the box from robust extents would change results; open;
- brain voxels without data (not finite, or not above 0) take no part and keep their
  initial label (CAT12 fills them with noise). The unified segmentation gives such voxels
  the label of its priors on purpose, and AMAP has nothing to replace it with; they used
  to become CSF, which made a hole of every masked lesion;
- the label of a mixed voxel is computed in double from the tissue means and stored in
  single precision, not in the 255 steps of `Pve5()`;
- **the limit** (`limit`, on): AMAP only replaces the label where the initial label map
  holds grey or white matter (above `CAT_SEGMENT_NO_TISSUE` = 1.05).

**Why the limit.** Inside the mask AMAP knows intensities only, and dura and vessels in the
CSF are as bright as grey matter. Without the limit, on three real images AMAP puts
16-23 ml of tissue more than 1.1 mm from any tissue of the unified segmentation (which has
0-9 ml there, CAT's `p0` 2-3 ml), and CAT calls only 14-29% of what AMAP adds tissue. On
three simulated images whose truth leaves out the dura that the image shows (t1sim), the
tissue beyond 1.1 mm of true tissue is 9.6 / 10.0 / 15.5 ml without the limit and 2.2 / 0.3
/ 5.4 ml with it; Dice of CSF and GM rise on 3 of 3 (CSF +0.002 to +0.009), the label RMSE
falls on 3 of 3. Against CAT's `p0` the GM Dice goes 0.932 -> 0.943, 0.924 -> 0.933, 0.910
-> 0.918. The thickness does not see it (MAE within 0.003 mm on 9 of 9). It needs an initial label
map with partial volumes: with hard labels it would freeze the CSF/GM boundary. A threshold
of 1.0, 1.05 or 1.25 gives the same within 0.0005 of Dice. Measured and not better: capping
the label at `initial + 0.5`, keeping bright CSF voxels out of the estimation (the same
within 0.0005), keeping all pure CSF out (worse on 3 of 4).

**What AMAP buys is thickness, not accuracy of the label map.** Label map -> partition ->
PBT, sampled at FreeSurfer 8's central surface, against FreeSurfer's thickness (nine
subjects; MAE in mm / r):

| subject | unified segmentation | + LAS + AMAP, 64 mm | 96 mm | one estimate |
| --- | --- | --- | --- | --- |
| IXI199 | 0.514 / 0.669 | 0.419 / 0.687 | 0.437 / 0.689 | 0.464 / 0.688 |
| HR075 | 0.479 / 0.605 | 0.440 / 0.671 | 0.434 / 0.669 | 0.427 / 0.669 |
| yv98 | 0.451 / 0.562 | 0.391 / 0.607 | 0.421 / 0.592 | 0.444 / 0.588 |
| ADNI_014 | 0.556 / 0.637 | 0.538 / 0.655 | 0.529 / 0.656 | 0.505 / 0.656 |
| OASIS1_AD | 0.601 / 0.522 | 0.395 / 0.610 | 0.424 / 0.597 | 0.421 / 0.595 |
| 002 | 0.580 / 0.568 | 0.406 / 0.606 | 0.423 / 0.610 | 0.438 / 0.606 |
| ADNI_AD | 0.586 / 0.603 | 0.513 / 0.618 | 0.521 / 0.616 | 0.508 / 0.616 |
| Schneider sub-03 | 0.718 / 0.527 | 0.498 / 0.602 | 0.499 / 0.601 | 0.492 / 0.603 |
| sii39 | 0.725 / 0.536 | 0.449 / 0.623 | 0.452 / 0.598 | 0.490 / 0.606 |
| mean | 0.579 / 0.581 | **0.450 / 0.631** | 0.460 / 0.625 | 0.465 / 0.625 |

Better in 9 of 9 for both measures at every lattice; the bias against FreeSurfer halves
(+0.40 -> +0.19 mm; PBT stays above FreeSurfer everywhere). CAT's own `p0` through the same
partition and PBT has 0.463 / 0.654, 0.555 / 0.629 and 0.618 / 0.475 on the first three.
The MAE follows the mean thickness, which follows the grey matter volume, so the
correlation is the measure that does not reward thinning.

Against a known truth the label map does not get more accurate. Label RMSE in the brain
and Dice of the rounded labels, unified segmentation -> AMAP (64 mm, limit):

| phantom | RMSE | Dice CSF | Dice GM | Dice WM |
| --- | --- | --- | --- | --- |
| IXI199, flat tissues | 0.077 -> 0.097 | 0.952 -> 0.952 | 0.967 -> 0.968 | 0.977 -> 0.979 |
| HR075, flat tissues | 0.070 -> 0.098 | 0.944 -> 0.946 | 0.972 -> 0.974 | 0.980 -> 0.981 |
| IXI199, t1sim | 0.165 -> 0.183 | 0.929 -> 0.921 | 0.932 -> 0.930 | 0.948 -> 0.953 |
| HR075, t1sim | 0.136 -> 0.153 | 0.928 -> 0.927 | 0.947 -> 0.953 | 0.958 -> 0.965 |
| ADNI_005, t1sim | 0.142 -> 0.161 | 0.935 -> 0.932 | 0.941 -> 0.940 | 0.966 -> 0.969 |

The RMSE is worse on 5 of 5, which is partly by construction -- the label of the unified
segmentation is a posterior mean, the estimator that minimises it, and AMAP decides per
voxel between a pure tissue and a mixture: in `test_segment.c` 33 of 4945 pure white matter
voxels, those more than about 2.5 SD towards grey matter, come out as mixtures. WM Dice
rises on 5 of 5 (+0.001 to +0.007), GM Dice on 3 (-0.002 to +0.006), CSF Dice falls on the
three t1sim images. The truth of the flat phantoms is the label map of the unified
segmentation of the real image, which favours it; the t1sim images are simulated from such
a label map too, with noise, a bias field, and dura and vessels the truth leaves out.

**Volumes: neither is the one to trust.** Error against the true volumes of the t1sim
images in ml (CSF / GM / WM):

| | fractions of the unified segmentation | AMAP's label map |
| --- | --- | --- |
| IXI199 | +16 / -65 / +54 | +16 / -53 / +33 |
| HR075 | -29 / -40 / +48 | -57 / +18 / +11 |
| ADNI_005 | +64 / -43 / +4 | +34 / -1 / -22 |

AMAP is closer for grey matter on 3 of 3 and for white matter on 2. On the flat phantoms
(label-derived volumes on both sides) it is the same on one (GM -6 -> -4 ml) and 29 ml of
grey matter too high on the other (+0.2 -> +29 ml, at every lattice). The report holds
both: `volume_ml` at the top is that of the final label map, `"unified_seg"` has the
fractions of the unified segmentation. **Open: the unified segmentation loses 7-11% of the
grey matter of these three simulated images to white matter** (40-65 ml), far more than on
the flat phantoms; not looked into.

**The lattice (`sub`, 64 mm as in CAT12) moves the volumes, and no value is right.** GM
volume against CAT's `p0` at 32 / 64 / 96 / 128 mm / one estimate for the brain: IXI199
-29 / -14 / -2 / +14 / +12 ml, HR075 -32 / -18 / -21 / -23 / -24 ml, ADNI_005 +44 / +61 /
+64 / +57 / +48 ml; on the flat IXI199 phantom -16 / -4 / +25 / +26 / +26 ml against the
truth. The thickness table above is a tie (64 mm best in 5 subjects, one estimate in 4,
mean r 0.631 against 0.625), so CAT12's value stays, and with LAS in front the local
estimates of AMAP are not what makes the difference. The lattice is not a CLI option.
`n_iters` is a limit, and `Amap()` does not converge before it: the stop rule (CAT12's)
counts every iteration whose relative change of the likelihood is below 1e-4 -- including
those in which it got *worse*, since the update is a hard classification and the likelihood
is not monotone -- never resets the count, and ends at the third. On IXI199 that is after 7
iterations; without the rule the labels move until about the 40th (GM 587.7 -> 584.1 ml,
WM 521.7 -> 524.9 ml, 11.2 ml of voxels by more than 0.1 of label).

**When the EM stops does not matter measurably, so CAT12's rule stays.** The EM is
deterministic, so every rule leaves the same trajectory at another iteration. Measured on
the nine subjects of the thickness table (label map -> partition -> PBT against FreeSurfer
8) and on five images with a truth (the three t1sim images, the two flat phantoms):

| rule | iterations (mean, range) | MAE | r |
| --- | --- | --- | --- |
| CAT12's | 11.9 (7-32) | 0.450 | 0.631 |
| share of brain voxels changing class < 1e-3 | 13.1 (4-21) | 0.452 | 0.631 |
| relative change of the likelihood < 1e-3, 3 in a row | 19.6 (6-32) | 0.452 | 0.631 |
| share changing class < 1e-4 | 25.4 (11-35) | 0.453 | 0.631 |
| 50 iterations (labels no longer move in 7 of 9) | 50 | 0.453 | 0.631 |

Against CAT12's rule, 50 iterations change the MAE by -0.006 to +0.018 mm (lower in 3,
higher in 5), the mean thickness by -0.023 to +0.035 mm, and move a vertex by 0.022 mm on
average (p95 0.066; 2.2% of the vertices by more than 0.1 mm, 5.8% on ADNI_014). Against
the truth the label RMSE changes by at most 0.0014 and the Dice by at most 0.0008; GM moves
by up to 4 ml (HR075 t1sim +0.7 -> +4.6 ml). The rule stops early because the likelihood it
reads is not descended: on seven of the nine real images it gets worse in 16-39 of 49 steps
and is lowest at the first iteration on five of them; where it does fall in nearly every
step (Schneider sub-03, sii39, four of the five simulated images) the rule runs 12-32
iterations. A rule that reads it is reading a non-monotone quantity; one that counts
changed labels is well defined but costs two to four times the iterations for nothing that
was measured.

**LAS before AMAP matters.** AMAP on the globally normalised image against AMAP on the LAS
image (`CAT_VolAmap`, 96 mm, without the limit): r is higher with LAS in 9 of 9 (mean 0.627
against 0.581), and on Schneider sub-03 and sii39 the MAE falls from 0.595 to 0.474 and
from 0.763 to 0.479 mm. CAT12's simple LAS in front gives the lowest bias (-0.23 to
+0.20 mm, against +0.10 to +0.32) but a lower r than `CAT_Las` in 9 of 9 (mean 0.583).

**No MRF.** The MRF prior makes the thickness worse at every weight tried. The nine
subjects of the thickness table, AMAP at the defaults of the chain (64 mm, limit) and its
MRF on the five codes (`CAT_SegmentAmapOpts::mrf`), then partition and PBT against
FreeSurfer 8:

| `mrf` | weight times beta | MAE | r | mean thickness | GM of the label map |
| --- | --- | --- | --- | --- | --- |
| 0 | | 0.450 | 0.631 | 2.53 mm | |
| 0.05 | 0.034-0.042 | 0.482 | 0.625 | 2.60 mm | +6 to +23 ml |
| 0.1 | 0.069-0.083 | 0.511 | 0.619 | 2.66 mm | +11 to +38 ml |
| 0.2 | 0.137-0.166 | 0.561 | 0.605 | 2.73 mm | +21 to +55 ml |
| 0.1, beta of the old count (below) | 0.104-0.134 | 0.539 | 0.612 | 2.70 mm | +16 to +50 ml |

The MAE is worse and r lower in 9 of 9 at every weight, most on sii39 and Schneider sub-03
(at 0.1: +0.151 and +0.064 mm). The rounded labels hardly change (0-0.2% of the brain at 0.1;
4.0% on sii39, 1.4% on Schneider), but the prior turns partial volumes into grey matter. On
the five images with a truth (three t1sim, two flat phantoms) that is +1 to +21 ml of grey
matter, which helps where the segmentation had lost some (IXI199 t1sim: -71 -> -51 ml at
0.2) and hurts where it had not (HR075 t1sim: +1 -> +19 ml); the label RMSE is lower at 0.05
on 4 of 5 (by 0.0001-0.0028), higher at 0.1 on 4 of 5 and at 0.2 on 5 of 5. CAT12's weight
is adaptive and at most 0.075; that rule was not ported.

**The count of `MrfPrior()` was wrong, and is fixed.** The weight scales a `beta` that
`MrfPrior()` estimates from the initial labels: L = log(n_i / n_j), the ratio of the counts of
two classes in the same 6-neighbour configuration, is regressed on the difference of their
neighbour counts. For three classes the original code -- and CAT12's `MrfPrior.c` -- left the
two unused counts at the 7 their initialisation loops ended at, one past the end of a
`[7][7][7][7]` table (which UBSan stops at), so every configuration was counted in a shifted
cell and the differences were off by +2, +3 and +1 for the three pairs of classes. The
estimate then depended on which tissue had which number: on the test phantom 2.27-2.65 over
the six numberings, 1.568 for all of them now. On the nine subjects beta falls by 28-40%
(0.69-0.83 against 1.04-1.34), on the five truth images by 23-31%, so `-mrf w` now acts about
like 0.6-0.77 w did. Without `-mrf` nothing depends on it: `CAT_VolAmap` in six settings
(`-use-bmap` included) and the AMAP stage of the nine subjects write the same bytes. Two
consequences: from labels in smooth shells no beta can be estimated any more -- two classes
that share a configuration there have as many neighbours of each other, which leaves the
regression nothing to fit -- and the prior is left out, where the offsets used to make up a
beta; and CAT12's weights were calibrated with the old count. Kept from the original:
beta is the *reciprocal* of the least-squares slope (so labels that agree more with their
neighbours get a weaker prior), a choice its authors made empirically on BrainWeb.

**The mask reaches every stage.** `-mask` used to be handed to the unified segmentation
only: a masked lesion kept the label of the priors there, LAS then took its voxels as
samples and AMAP relabelled them by their intensity. Now what the mask takes out is not
finite for LAS (no sample, 0 in the LAS image) and thereby no data for AMAP. On IXI199 with
a ball of 857 white matter voxels darkened to 30%: with the mask its label is 2.96-3.00 and
the brain more than 10 voxels away differs from the run without a lesion by 0.0008 on
average (2206 of 1.38 million voxels by more than 0.1); without the mask it is CSF and the
rest differs by 0.0048 (12778 voxels). One synthetic lesion, no real one.

Defects in `Amap()` found on the way and fixed, with `CAT_VolAmap` writing the same bytes
as before (IXI199: default, `-sub 96`, `-use-median`, `-multistep`, `-mrf 0.1`, 15 files):

- the accumulation worker read the intensity limits `thresh[]` that nothing ever set (now
  -HUGE / HUGE: the label map says which voxels count);
- a lattice wider than the volume made the accumulators allocate `sub`^3 and exit with a
  memory error (now clamped to the largest dimension, which is one estimate; the first
  step of `-multistep` too);
- every lattice point of every class got a buffer of (2 `sub` + 1)^3 doubles for the
  values themselves, which only `-use-median` reads: 136 MB each at a step of 128 voxels,
  i.e. tens of GB of address space at 0.5 mm that macOS and Linux map lazily and another
  system would refuse, and a product that overflowed an `int` from a step of 645 voxels
  on. It is allocated for the median only now, and no larger than the volume. Peak memory
  of `CAT_VolAmap` on IXI199: 513 -> 474 MB, with `-multistep` 1396 -> 474 MB;
- `ComputeInitialPveLabelSub()` read `mean[]` / `var[]` from the stack before the first
  lattice point with a level for every class. A lattice point with fewer than
  `AMAP_MIN_VOXELS` + 1 voxels of a class has no level for it and takes that of the voxel
  before; before the first one the class got the likelihood `HUGE` -- copied from the
  energy, where the smallest value wins, to a place where the largest does -- so every voxel
  scanned before the first level became that class or its mixture. Now it starts from the
  level of the class over the whole volume: on a ball phantom at a step of 16 / 24 voxels
  799 / 61331 CSF voxels of `CAT_SegmentAmap()` were off by half a class, now none. The old
  advice to keep `sub` at 16 voxels or more no longer applies.

`Amap()` still ends the process when it cannot allocate (as `CAT_Las()` and
`CAT_Partition()` do through `SAFE_MALLOC`), so "2: out of memory" of `CAT_Segment()` covers
its own buffers and the unified segmentation only.

A third defect concerns every tool: `write_nifti_float()`, `write_nifti_float_4d()` and
`write_nifti_double()` returned success when the output could not be opened, because
`nifti_image_write()` returns nothing and only prints -- `CAT_VolLas -las missing/x.nii`
exited 0 without a file. They now test that the files of the header can be opened and
return 0 (`check_nifti_writable()`, `tests/test_nifti.c`); the test changes no file and
leaves none behind. `CAT_SegmentIOWriteBytes()` and `CAT_SegmentIOWriteDeformation()`, which
call `nifti_image_write()` themselves, had the same defect one commit longer (`-prob`, `-y`
and `-iy` of `CAT_VolSegment` and `CAT_VolUnifiedSeg`). A write that fails later (a full
disk) is still not seen.

A `-vox` map of a volume without sform and qform lost where its lattice starts, since the
header then holds voxel sizes only; `CAT_SegmentIOWriteLattice()`, which the binding calls
too, gives such an output an sform -- unless the lattice is that of the volume itself
(start 0, step 1), which stays without one, as the native maps of the tools do.

**New tests go through the address sanitizer on Linux before they are handed over.**
`test_segment.c` wrote two results of 56^3 voxels into buffers of a smaller volume, 896
floats too far. macOS did not notice -- large blocks are page-rounded there -- and glibc
aborted with `free(): invalid pointer` in the CI. With that fixed, UBSan stopped the same
test in `MrfPrior()` (above), which no test had reached before. The build job also showed an
assertion of `test_unifiedseg.c` that compared a float sum for equality (`x0 + x1 + x2 - lo -
hi` against the middle value): it held on macOS and on Linux aarch64 and failed on x86-64
(under Rosetta; the hosted logs could not be read).

Not done: CAT12's cleanup after AMAP (`cat_main_clean_gwc1639`, `cat_main_cleanup`; the
unified segmentation's cleanup acts before it here, and the limit keeps AMAP from adding
tissue where that removed it), and any test on children or lesioned brains.

### Audit of the chain (December 2026)

Six reviews (partition, LAS, AMAP, chain and file I/O, binding, documentation), the tools
under ASan, UBSan and LSan on Linux and TSan on `CAT_VolAmap`, and line coverage of the
unit tests. Every fix was checked against the binaries before it, byte for byte on IXI199:
`CAT_VolSegment` (full run with atlas, guard and `-vox 0.5`, with and without `-amap`;
`-amap -mask`), `CAT_VolUnifiedSeg` (all outputs, `-las`, `-las-simple`), `CAT_VolLas`
(four variants), `CAT_VolPartition` (three variants), `CAT_VolAmap` (seven settings) and
the 24 files of the Python mirrors write the same bytes. The deliberate exceptions are listed per stage.

**File I/O.** A truncated NIfTI file was read as complete with a zero tail:
`nifti_read_buffer()` returns `size_t` and reports a short read as `-1`, which a test
`< ntot` never sees. `nifti_image_read_exact()` now refuses it (`tests/test_nifti.c`).
Grids used to be compared by their dimensions only -- a mask, label map, `-prob`, `-iy` or
an atlas without `-iy` from another position was accepted -- and are now compared corner by
corner (`CAT_SegmentIOSameGrid()`, half the smallest voxel). Every output name is tested
before the work (`CAT_SegmentIOCheckOutput()`: folder, NIfTI extension, writable, no file
changed), so a typo no longer costs a whole segmentation. A six-class series must hold
exactly six volumes. The voxel size is the absolute pixdim (a negative one made `-las` of
`CAT_VolUnifiedSeg` fail). Derived images no longer inherit `cal_min` / `cal_max` and the
slice fields of their input. `-iy` voxels without a position are NaN again after reading
(the reader returns 0 for them).

**`-vox` is bounded.** `CAT_PartitionResample()` refuses an output of more than
`CAT_PART_RESAMPLE_MAX` (2^28) voxels or 32767 along an axis before it allocates: a
hemisphere passes at 0.2 mm, not at 0.1 mm. Before, a mistyped voxel size allocated and
touched what it computed (240 GB for a hemisphere at 0.05 mm) -- a review harness that ran
it at 0.0001 mm exhausted memory and swap of the machine. `CAT_Segment()` refuses `vox`
below `CAT_SEGMENT_VOX_MIN` (0.1) before the unified segmentation runs, and an atlas
without a left or right label before it as well.

**Partition.** The exact closings are described above. Further: a step count on a tie no
longer depends on float32 rounding of the voxel size; return 2 for a side without tissue,
for one with less tissue than the atlas has deep nuclei there (its map would be the atlas
-- 61 ml of "white matter" from an empty label map), and when the mask keeps less than half
of a side's tissue (the hemispheres are not joined). A brain with one hemisphere missing is
refused for that reason. Non-finite options, voxel sizes and map values return 1. Where the
crop box reaches a face of the volume with content, the resampling continues the map by its
edge instead of by 0 (white matter at the face was 2.16, now 3.0). `-parts` sets the fill
bits only where nothing was removed (9889 voxels on IXI199). Maps of whole heads are
unchanged.

**LAS.** A label above 3 + `pure` is no sample (CAT's WMH code 4 counted as full-weight
white matter), and a map that lies there with more than 10% of its brain voxels is refused:
an image given as label map used to run. Non-finite or absurd `res`, `fwhm_*` and voxel
sizes return 1 (`-res 1e10` set every brain voxel to 1.667). `CAT_LasSimple()` compares an
estimated peak with its outlier limit on the same scale (changes `-simple` without peaks by
at most 0.0033), and returns 2 for a class at the minimum of the image and when the darkest
peak is not above min + 1 -- an image with white matter near 1, which MATLAB's background
at min + 1 cannot map. Given peaks follow MATLAB as before. `CAT_VolUnifiedSeg -mask -las`
now leaves the masked voxels out of the samples, as the chain does; its LAS image equals
the chain's byte for byte.

**AMAP.** `Amap()` never classified the outermost layer of the volume, and with partial
volumes `Pve5()` then read its three-class codes as five-class ones: white matter in a
border slice came out as 2.000 (`CAT_VolAmap` and `cat_surf.vol_amap`; `CAT_SegmentAmap()`
pads by a voxel and was not affected). A class without a level got the likelihood `HUGE`
(see above). A tissue of one intensity had variance 0 and turned the whole segmentation into
one mixed class; the variance now has a relative floor that no measured tissue reaches.
`Amap()` checks its input (finite intensities in labelled voxels, positive class means,
`niters` >= 1, voxel sizes, the int range) and returns -2 when a class loses all its voxels.
A failed `pthread_create()` dropped that thread's share of the class statistics; its worker
now runs in the caller. A beta that cannot be estimated (two slices) skips the MRF prior
instead of wiping the labels. A voxel no class explains takes the nearest pure tissue
instead of CSF; an extreme outlier still spoils the statistics of its lattice windows.
`-use-bmap` read one voxel past the end and crashed on IXI199 (3 of 3 runs). `-pve 0`
wrote uninitialised class maps outside the brain. IXI199 is byte-identical in all seven
settings.

Open: the lattice anchor (above), with the evidence for a decision; and an allocation that
fails inside `Amap()`, `CAT_Las()`, `CAT_Partition()` or the B-spline still ends the process,
also the Python one. To report in CAT12: the stop rule and the count of `MrfPrior()` are its
code too.

## The surface chain (`CAT_SurfEstimate`, `Include/CAT_SurfaceChain.h`)

`CAT_SurfEstimate` makes the surfaces and thickness of one hemisphere from its label map. The
steps, their order and settings were those of T1Prep's `surface_estimation.py`; **since December
2026 T1Prep calls this chain** (`cat_surf.cli.surf_estimate`) instead of the single functions, so
there is one implementation and it is here. The steps: PBT with the
sulcal barrier, marching cubes, reduction, `surf_deform`, the intersection repair, the
thickness sampled along the normal, pial and white surfaces and their average as the central
surface, the folding correction, the vertex area, the quality measures, the sphere (`stop_at` 6,
`-relax`, fold removal), Spherical Demons (`-unfold`) and the atlases resampled through it. It is a thin
wrapper around `CAT_SurfEstimate()` of `Lib/CAT_SurfaceChain.c` (the library is not named
after the tool, see *Architecture rules*, rule 5); its options are what T1Prep varies
(`-pre-fwhm`, `-median-filter`, `-amap`, `-no-vessel`, `-no-pial-white`,
`-no-correct-folding`), every other setting is fixed -- whoever needs another chains the single
tools. `-contra` takes the other hemisphere's label map and gates both by the mean of their barrier
references, as T1Prep does by default (`CAT_SurfEstimateBarrierReference()`). `-initial-surf`
starts the deformation from a given surface instead of marching cubes (T1Prep's
`--initial-surface`, for longitudinal data).

**If a step fails, what was complete before it is kept** and written, and the exit status is 1; a
caller's `step` callback can stop the chain the same way. Every output in the result belongs to
the central surface in it.

**It is T1Prep's former chain bit for bit, when the label map is float32.** On IXI199 (0.5 mm maps
of a T1Prep run, copied to float32), T1Prep 0.9.7 against the tool, both on the same libCAT: all
20 outputs -- central, pial, white, sphere and registered sphere (points and faces),
thickness, PBT and area, and the DK40 and a2009s atlases, for both hemispheres -- are
identical in every value. So are T1Prep's outputs before and after its switch to the chain, with
`--initial-surface`, `--save-pial-white 0` and `--fmriprep 1` too. Run times are similar (lh 84
against 92 s, rh 96 against 102 s, under load). What that needed:

- **Every step starts from a mesh built afresh from the points of the step before**
  (`fresh_mesh()`), as T1Prep's steps do through their file round trip: new polygons,
  neighbours and normals, no bintree. Whether reusing the mesh in memory would change the
  result was not tested; the round trip was copied so that nothing had to be argued.
- **Values T1Prep passed through a file are rounded where it did**: the PBT thickness at the
  vertices is written as a float32 curvature file before the pial/white placement and the
  folding correction read it back, so `res->pbt` is float-representable.
- The reduction target is `rint(0.25 * n)` (Python's `round()` is half-even); the sampling
  along the normal repeats the binding's arithmetic (`sample_waverage()`).

**T1Prep's label maps are int16, and there its surfaces changed once with the switch.** Up to
0.9.7 `_save_like()` wrote the GMT and PPM volumes with the header of the label map, and nibabel
takes the data type from the header, so they were scaled back to int16 (a PPM step of about
1.5e-5) before marching cubes and the deformation read them. The chain keeps them in float32
(its outputs from the int16 label map and from a float32 copy have the same values). On IXI199
the whole difference is that quantization, and it is
chaotic rather than small: the same vertex count but another vertex order; at the nearest
vertex the central surfaces lie 0.002-0.003 mm apart on average, 0.45-0.64% of the vertices
by more than 0.1 mm and up to 0.94 mm (pial: 1.0-1.4%, up to 1.57 mm); the mean thickness
agrees to 1e-4 mm; the unregistered rh sphere is rotated by about 1 deg (median), the
registered spheres agree to 0.08 deg (median) and the atlases at 99.2-99.6% of the vertices.

**The quality measures** (`Include/CAT_SurfaceQA.h`, `-report`): `CAT_SurfGluedSulci()` counts the
vertices of the central surface that lie within 0.75 mm of another part of it with opposing
normals, more than two edges away; `CAT_ThicknessShape()` gives the skewness of the thickness
from 1 mm up and the share of vertices above 1.6x the median. They were T1Prep's
`glued_sulci.py` and `thickness_qa.py`, which are gone; on 28 hemispheres the values are the same.
The JSON file also holds the vertices, Euler characteristic, area, barrier references and the
measures of the spherical map; what was not made is null.

What stays in T1Prep: the fsLR/MSM spheres and the fMRIPrep outputs, file names, BIDS sidecars
and the log. Dropped there with the switch:

- **`suppress_vessels_for_surface()`**, the ridge suppression in Python after the C vessel
  correction: it changed 0 voxels on all 37 hemisphere maps tried.
- **The thickness methods 1 and 2** (`CAT_SurfDistance`). `--thickness-method 3` is still accepted,
  because the Nipype interfaces of T1Prep pass it by default; 1 and 2 are an error.

**A coarse mesh does not inflate to a sphere.** `surf_to_sphere()` fails on meshes of about
1000 vertices whatever their size: tetrahedral spheres of 1280 triangles give 49% flipped
triangles at radius 7.5 and at 75 mm (20480 and 81920 triangles pass), and on a 1046-vertex
shell phantom (radius 7.5 mm) the flow fallback fails too (degree 0, 47.9% flipped); scaled
by 2-13 the inflation still fails and the flow succeeds. So the fallback *is* reachable by a
synthetic mesh, against what *A failed inflation* says. The chain reports it
(`res->sphere_failed`; exit status 2 of the tool, every other output written) instead of
failing; `tests/test_surfestimate.c` uses a shell of 18/21 mm (7111 vertices) for the full
chain and keeps the small one for that path.

### The pipeline script (`scripts/CAT_Preprocess`)

`scripts/CAT_Preprocess` is the shell front-end of the two chains: per image `CAT_VolSegment`
(label, corrected image, hemisphere maps, `mwp1`/`mwp2`, report), then `CAT_SurfEstimate` for both
hemispheres at once with `-contra`, outputs named by the CAT12 column of T1Prep's `Names.tsv`.
It follows the shell script T1Prep had before 2026-05 (`get_OS()` and `parallelize`): binaries
from `bin/{MacOS,MacOSIntel,Linux,LinuxARM64,Windows}` beside its folder, else the PATH or
`--bin-dir`; data laid out as the CAT-Templates repository; T1Prep's option names. Called with the
same arguments it writes the same bytes as the two tools called directly (IXI199; the GIfTI
metadata holds the output path). The quality measures go to `report/CATsurf_{lh,rh}_<name>.json`; a
`CAT_SurfEstimate` without `-report` is refused at the start, so older binaries in `bin/` have to be
rebuilt.

The templates and atlases come from [CAT-Templates](https://github.com/ChristianGaser/CAT-Templates), which
T1Prep uses too. `scripts/CAT_DownloadTemplates` pins a release of it (`templates_release`,
`templates_sha256`) and fills `data/`; `find_data` calls it when the default folder lacks a file, or was filled by it
(`data/templates.tsv` is there) and so has to match the pinned release. A default folder filled by
hand gets the vessel atlas if only that is missing (`get_vessel_atlas`), and no other file of it is
replaced. `--data-dir` may name the default folder; any other folder given with it is never written
to. To move to another release, publish it first, then change both pins;
`tests/test_download_templates.sh` tests the script without the network, on macOS as well: do not
check a list with `sha256sum -c` from a pipe, which did not work on a Mac with Apple's own.

The same script gets the networks (`data/networks_onnx`) from a release of T1Prep, pinned the same way
(`networks_release`, `networks_sha256`); T1Prep's `scripts/make_onnx_release.py` builds it and prints
the checksum. The set `onnxruntime` is Microsoft's library for this system
(`onnxruntime/<system>/`), pinned per system by the checksums of the archive and of the library
(`runtime_table`). 1.23.2 on purpose: the last version with a library for Intel Macs, in one file
for both processors, and on Linux it gives the label map of 1.32. To move on, download the four
archives, compare the checksums and test the networks. Both sets are among the defaults of the
script, but `CAT_Preprocess` names its four sets itself (`data_sets`; the test compares the lists)
and asks for these two only with `--networks`: otherwise every first run would download another
120 to 190 MB. Each release is asked for only when one of its sets is wanted.

Things that are easy to break:

- **bash 3.2.** `/usr/bin/env bash` is 3.2 on macOS: no `wait -n`, no associative arrays, no
  `mapfile`. The job pool polls `kill -0` every second, and the list of running PIDs is pruned in
  the main shell (`update_running`), never inside `$(...)`: a PID kept after its job ended can be
  reused by another process, which an interrupt would then stop.
- **Signals.** Background jobs of a shell without job control ignore SIGINT, so Ctrl-C reaches only
  the script; its trap sends TERM to the image jobs. Every tool is started as `cmd & wait $!`, so
  that the TERM trap of the job fires at once and stops the tool (a trap waits for a foreground
  command). A subshell's `jobs` is empty, so the PIDs are tracked by hand. Test an interrupt with
  `set -m` and `kill -INT -- -<pgid>`, as a terminal sends it: a plain `kill -INT` to a script
  started with `&` from a non-interactive shell is ignored on entry and cannot be trapped.
- **Memory.** Peak RSS on the MacBook Air M5: segmentation 5.2-6.2 GB whatever the image, because
  every stage runs on the 0.5 mm working grid (with `-grid 0`: 2.55 GB at 1 mm, 7.0 GB at 0.5 mm);
  one hemisphere 1.4 GB. `--min-memory` is 6 GB per job; `--multi -1` takes the smaller of half
  the cores and the memory divided by it.
- **AMAP is on in the script (`--no-amap`), off in `CAT_VolSegment`.** `CAT_SurfEstimate` has to
  know which it was: the thickness correction is +0.25 mm with `-amap` and -0.05 mm without, so a
  wrong flag moves the thickness by 0.3 mm. With `--no-seg` the script therefore reads
  `"amap": {"done": ...}` in `report/CATseg_<name>.json` of the run that made the hemisphere maps
  (`maps_from_amap()`) and ignores its own option; without that report it takes the option and
  says so. The `mwp` and `rp` maps are AMAP's too.
- **`--networks` turns AMAP off** unless `--amap` is given, as T1Prep segments by default; the
  thickness correction follows from `use_amap` as above. `find_runtime()` prefers `CAT_ONNXRUNTIME`
  and a library beside the binaries, where `CAT_VolSegment` looks by itself, to the one in the data
  folder. `check_runtime()` calls `CAT_VolSegment` with an image that does not exist: it opens ONNX
  Runtime before it looks for the image, so a library the system cannot load (glibc, macOS version)
  stops the script and not every image. `tests/test_preprocess.sh` tests all this with stand-ins
  for the binaries.
  **`--networks` against the default, HR075 at an RF field of 45 / 90** (WM SNR 25; left hemisphere,
  whose thickness from the true labels is 2.22 mm):

  | | soft Dice GM | soft Dice WM | WM volume | thickness | r with the truth |
  | --- | --- | --- | --- | --- | --- |
  | unified + AMAP (default) | 0.894 / 0.886 | 0.941 / 0.933 | +5.9 / +7.2% | 2.48 / 2.47 mm | 0.929 / 0.918 |
  | `--networks` | 0.889 / 0.888 | 0.933 / 0.932 | +2.9 / +3.1% | 2.30 / 2.30 mm | 0.927 / 0.926 |
  | `--networks --amap` | 0.894 / 0.893 | 0.939 / 0.937 | +4.8 / +5.2% | 2.50 / 2.50 mm | 0.925 / 0.922 |

  So neither is clearly more accurate, on one anatomy whose truth comes from SPM's unified
  segmentation. The level of the thickness is not comparable with and without AMAP (+0.25 against
  -0.05 mm, the truth without). The networks take less than half the time (156 against 355 s for a
  1 mm scan on four cores of Linux) and as much memory (3.7 against 3.5 GB).
- **The progress bar reads the logs of the tools.** On a terminal with colours the script draws one
  bar over all images with `scripts/progress_bar_multi.sh`, T1Prep's with small changes (a state
  folder of its own, a redraw does not restart the ETA). `image_progress()` finds the stage of an
  image from the last known message in its log (`Working grid`, `Template level`, `LAS: peaks`,
  `Partition: steps`, ..., the step names of `CAT_SurfEstimate`), so both tools always run with `-verbose`,
  and a changed message there leaves the bar at the stage before. `CAT_VolSegment` and
  `CAT_SurfEstimate` buffer stdout by line with `-verbose`, or a log would come in blocks of
  kilobytes. Into a pipe or a file the script prints lines without a bar.
- Exit status 2 of `CAT_SurfEstimate` (no spherical map) is a warning, not a failure; the
  hemisphere maps are removed after the surfaces unless `--hemi` is given or the surfaces failed
  (then they are kept for a rerun with `--no-seg`). In that rerun `--atlas`, `--lesions`, `--rp` and
  `--threads` have no effect: the script names them and goes on, so that the command line before
  still works with `--no-seg` added; only `--networks` is refused.

Tested with stub binaries (shell scripts that create the outputs and sleep) for the pool limit,
the summary, `--gz`/`--rp`/`--debug` and interrupts in both phases, under bash 3.2 and 5.2 on
macOS (the bar in a pseudo-terminal of 60 to 100 columns, bash 3.2 only); Linux and Windows are not tested.

## Neural networks (`CAT_BrainNet`, `CAT_NetOnnx`, `CAT_VolSkullstrip`)

The goal is T1Prep's network route without Python, in CAT26 and in a browser. The code is in
three layers, and the split is what makes both possible:

| Layer | Files | What it knows |
| --- | --- | --- |
| stages | `CAT_BrainNet.[ch]` | everything around the networks; runs them through a `CAT_Net` |
| interface | `CAT_Net.h` | "run the network called name on this tensor", one function pointer |
| runtime | `CAT_NetOnnx.[ch]` | ONNX Runtime, opened with `dlopen()` / `LoadLibrary()` |

**T1Prep runs the same stages** through the bindings (`cat_surface_cython/cat_surf/_segment.pyx`):
its `CAT_Net` is a Python function that evaluates the network with torch, tinygrad or ONNX
Runtime. T1Prep 0.9.10 was the last release with a Python implementation of its own, so a change
here changes T1Prep's results too.

- **Nothing links ONNX Runtime.** The Linux binaries run from glibc 2.14 on (see
  `binaries.yml`), the library needs a far newer one, and only the tools that run networks need
  it at all. The one symbol looked up is `OrtGetApiBase`. A browser build leaves
  `CAT_NetOnnx` out and gives `CAT_BrainNet` a `CAT_Net` that calls ONNX Runtime Web.
- **The header is that of 1.17 on purpose** (`3rdparty/onnxruntime/README.md`): the API is only
  extended, and a newer header would refuse the last libraries for Intel Macs (1.23). MinGW's
  `specstrings.h` lacks `_Frees_ptr_opt_`, which `CAT_NetOnnx.c` therefore defines.
- **The ONNX files come from T1Prep** (`python -m t1prep.nn.onnx_graph`; released as `onnx-<YYYY.MM>`,
  which `scripts/CAT_DownloadTemplates` gets). Do not export the
  networks with torch's exporter: it writes `InstanceNormalization`, whose CPU kernel in ONNX
  Runtime is too inaccurate for whole volumes (label errors up to 0.28 in the coarse
  segmentation network).
- Tensors have z as their fastest axis and run towards R, A and S. `CAT_BrainNet.c` works in that
  order throughout: one call of `CAT_SegmentGridReorder()` with the axes reversed.

### The skull-strip (`CAT_BrainNetStrip()`)

A port of `stages/skullstrip.py` of T1Prep 0.9.10, which is deepbet's. **With the trained networks the
mask is T1Prep's voxel by voxel**, with its torch and its ONNX backend, on five images: HR075
(0.75 mm, PIL), the same with 3 mm slices and with an oblique header at 1.5 mm, and two real
scans of 1 mm (LIA) and 2 mm (RAS). `tests/test_brainnet.c` holds it to T1Prep's own code with
stand-in networks, so that it needs neither ONNX Runtime nor the weights; the reference values
come from `tests/brainnet_reference/make_reference.py`. What is easy to break:

- **`nearest_index()` computes in single precision**, as torch does. In double precision another
  voxel is taken for one box size in six on the way back from 256 voxels (159, 189, 206 ...).
- The box is rounded to even (`rintf()`), also as torch does.
- **`fill_voids()` is not `fill_holes()`**: faces only, from the border of the box. `fill_holes()`
  keeps the largest background component over faces and edges.
- The mean and the standard deviation are summed in double, torch's in single precision; the
  networks' input differs in the last digits.

T1Prep filters the image with SANLM before, which the tool leaves to `CAT_VolSanlm`. T1Prep does
it in RAS storage order, `CAT_VolSanlm` in that of the file, and the filter depends on the order:
a chain that has to give T1Prep's result reorders the image first.

### The registration for the networks (`CAT_BrainNetFitSize()`)

The registration of T1Prep up to 0.9.10 (torchreg, the stripped brain onto `Template_05mm_bet`) is
**not** ported; "T1Prep's" below is that one. The networks take that of the unified segmentation,
on the whole head, and `CAT_BrainNetFitSize()` zooms it about the centre of the brain until the brain mask of `CAT_BrainNetStrip()` has the size T1Prep
gives it on the templates (`CAT_BRAINNET_BRAIN_ML`, from `tests/brainnet_reference/fit_size.py`).

**The networks depend on the size of the brain, hardly on its position.** The two registrations
aim at different templates: T1Prep's at a brain mask of 1824 ml, that of the unified segmentation
at tissue with the outer CSF, 1985 ml. Labels of T1Prep's networks on the grid of the image, 13
scans of 12 brains (8 to 89 years, 1.5 to 7 T, five storage orders; the two phantom scans count
once), against those with T1Prep's own registration:

| registration | GM, mean (largest) | WM, mean (largest) | Dice CSF / GM / WM |
| --- | --- | --- | --- |
| T1Prep's again, field of view changed | +0.2% (1.0%) | -0.1% (0.4%) | 0.967 / 0.985 / 0.990 |
| unified segmentation | -2.1% (8.2%) | -4.3% (8.7%) | 0.885 / 0.955 / 0.975 |
| ... and one fixed matrix | 0.0% (2.2%) | -0.2% (2.2%) | 0.957 / 0.982 / 0.988 |
| **... and the zoom of the scan** | +0.1% (0.8%) | 0.0% (0.4%) | 0.962 / 0.984 / 0.988 |
| ... and both | +0.1% (1.1%) | -0.1% (0.6%) | 0.965 / 0.984 / 0.989 |

- The child lost 60 ml of grey matter without the zoom. The one scan both registrations bring to
  the same size (ds000114 sub-01) had the same labels with either. T1Prep's second registration
  lay up to 3.5 mm from the first (7 T) and changed no more than 1%.
- The fixed matrix converts between the two templates and was estimated without the brain it was
  used on. It adds nothing to the zoom that would pay for twelve constants.
- **It is the more robust one.** Eight scans, each turned by 15 to 20 deg about an axis, shifted
  in the field of view or cut below the brain (56 cases): its result moved by 0.8 mm at most (RMS
  over the brain), T1Prep's by more than 4 mm in four cases and by up to 14 mm, which changed GM
  by 3 ml at most.
- The factor lay between 0.93 and 0.99 in these scans. It is bounded (0.88 to 1.05): a mask that
  asks for more is wrong, or the image cuts the brain. `scale` returns it, for a warning.
- Agreement with T1Prep is not accuracy: on the one brain with a known truth (HR075, 574 ml of
  WM) the registration without the zoom gives 571 ml, T1Prep's 595 and the one with the zoom 594.
- 4 to 5 s on four cores. Infants and large lesions are not tested.

### The segmentation (`CAT_BrainNetSegment()`)

A port of `stages/segmentation.py` of T1Prep 0.9.10, which is deepmriprep's: the coarse network, then 18
patch networks on 27 patches, on T1Prep's working grid (339 x 411 x 339 voxels,
`CAT_SegmentGridTemplate()`) and nothing else.

On HR075 (masked with its label, not registered) 13 of 14.5 million rounded labels differ from
T1Prep's with torch, as many as between T1Prep's own two backends (10); CSF, GM and WM agree to
0.0001 ml. The networks take 40 s on four cores of a 2.1 GHz Xeon, against 146-162 s with torch,
and 3.0 GB, nearly all of it for the coarse network.

- **The last nine patches run on the first nine networks, mirrored** in and out. The corners in
  `PATCHES` are `patches.csv` of T1Prep, right, anterior, superior.
- The resize has the corner voxels on each other (torch's `align_corners`), the skull-strip's has
  the edges.
- The patches are blended by the sum of the weighted labels over the sum of the weights, where
  T1Prep normalises the weights first: a volume less, and the last digits.
- **The image must keep the rim the spline leaves around the brain** (a voxel and a half, darker
  than CSF). `CAT_SegmentGridImage()` cuts it off for the unified segmentation; without it the
  0.5th percentile the image is scaled by moves, and the networks find 4% less white matter
  *inside* the brain. `segment_two_pass()` therefore hands it a `valid` image of ones.

### The bias field of the networks (`CAT_UnifiedSegBias()`)

T1Prep up to 0.9.10 corrected the bias twice with an N3-like histogram method, before and after the
networks ("T1Prep's" below). None of that is ported. The basis is the segmentation of the networks: the label map of the coarse
network says where white matter is, `CAT_UnifiedSegBias()` makes it uniform, all networks then run
on the corrected image, and the final label map gives the field that is returned.

`CAT_UnifiedSegBias()` is the bias model of the unified segmentation -- its splines, its prior, its
steps from coarse to fine, and its solver (`bias_gauss_newton()`) --
with known tissue instead of the mixture. It fits the logarithm of the intensity where the label is
within 0.1 of 3, with Tukey weights that take vessels and wrong labels out. Grey matter is left out:
its intensity differs between regions. Error of the field (SD of estimated / true field in GM and
WM) on HR075 with a known field, with the labels of the networks:

| | field of 6% | field of 12% |
| --- | --- | --- |
| T1Prep's two corrections | 2.9% | 3.1% |
| **30 mm (`CAT_USEG_LABEL_FWHM`)** | 1.8% | 2.2% |
| 45 mm, the unified segmentation's | 2.0% | 3.4% |
| 20 mm / 15 mm | 2.1% / 2.5% | 2.2% / 2.7% |

- The prior is ten times that of the unified segmentation (`BL_REG`): at 1 times the field overfits
  between the gyri, at 100 times a strong field stays (7 T).
- **The label map of the coarse network is good enough.** Its field differs from that of the final
  label map by 0.5 to 2% (13 scans); a whole first pass of all networks instead changed no Dice of GM
  or WM by more than 0.001 (6 scans) and takes twice as long.
- `correct_bias()` (`CAT_VolAmap`) is no alternative, also with the same label map: it leaves 15%
  of slow variation in the white matter of a 7 T scan where this leaves 1%.

Effect on the label map, against the truth of HR075 (Dice of GM and WM):

| image the networks see | field of 6% | field of 12% |
| --- | --- | --- |
| corrected by T1Prep | 0.930 / 0.955 | 0.929 / 0.954 |
| not corrected | 0.934 / 0.958 | 0.931 / 0.955 |
| **corrected from the coarse label** | 0.934 / 0.958 | 0.933 / 0.958 |

In the brain (GM and WM) the RMSE against that truth is 0.147 for both, 0.150 and 0.152 with
T1Prep's correction. **On real scans it does not reproduce T1Prep's volumes:** in 12 brains it finds
2.3% less grey matter (1.0 to 3.9%) and 0.2% more white matter (-1.0 to +2.0%) than the same networks
after T1Prep's first correction, Dice 0.979 / 0.985. Without any correction it is 1.6% less, so most
of it is what T1Prep's correction adds; on HR075 (696 ml of GM) T1Prep's gives 711 ml and this 703.
That is one brain. Islands and handles of the white matter are as many as before (0.98 and 0.96
times).

Thickness of the left hemisphere, every label map through the same `CAT_VolPartition` and
`CAT_SurfEstimate`:

| | HR075, field of 6% / 12% (truth 2.22 mm) | MAE against the truth | ds000030 sub-10159 |
| --- | --- | --- | --- |
| T1Prep's correction | 2.36 / 2.37 mm | 0.185 / 0.192 mm | 2.38 mm |
| **the networks' own basis** | 2.34 / 2.34 mm | 0.159 / 0.161 mm | 2.25 mm |

On the real scan the correction alone makes the cortex 0.13 mm thinner, on the phantom 0.02 to 0.03 mm;
its grey matter is also among those that change most (-3.7%). The change sits at the boundary to CSF.
A full T1Prep run gives 2.33 mm. Do not mix the results of the two routes in one study.

### The networks in the chain (`CAT_VolSegment -models`, `CAT_SegmentOpts::net`)

With `net` set `CAT_Segment()` runs the networks in place of the unified segmentation, and every
stage after it (dura, LAS, AMAP, partition, deformation) is the same code: SANLM filter in RAS
order, `CAT_BrainNetStrip()`, the registration of the unfiltered head with
`CAT_BrainNetFitSize()`, the brain on the working grid, `CAT_BrainNetSegment()`. No Python is needed. The label map of a 1 mm scan takes 79 s and 3.6 GB on four cores, the filter 18 s of it.

- The registration has two versions. The working grid lies under the one with the zoom; the
  shooting, the atlases and the affine maps (`-rp1`) take the one without, which fits the
  templates. Without that the shooting would have to deform the brain by the 5% of the zoom.
- The deformation is `CAT_VolShoot()` of the grey and white matter of the label map with the
  settings of `deform_shoot`, as the unified segmentation computes its own.
- The fractions (`-prob`) follow from the label map, which holds two tissues per voxel at most.
- `-mask` (lesions) and other grids are refused. `-skullstripped 1` takes what holds data for the
  brain.
- **Against the code of T1Prep 0.9.10 with the same steps, in grey and white matter** (one scan): 0.09% of the
  voxels differ by more than 0.1, Dice 0.998 / 0.999.
- `test_brainnet.c` (`test_chain`) runs the chain on a phantom with stand-in networks.

**Two rules of T1Prep follow the segmentation**, the second only after the networks: the unified
segmentation tells the walls of the ventricles from grey matter by its partial volume model.

- `CAT_DuraRim()` (`dura`, `-no-dura`; also after the unified segmentation, whose label map is cut to
  the largest connected brain first): the skull-strip leaves one or two voxels of dura outside the
  CSF, which count for CSF and TIV. Found by the order of the layers on a grid of about 1 mm. Not the
  same as `CAT_DuraRemove()`, which looks for strips labelled *white matter* and needs an atlas. The
  rule is that of the Python original.
- `CAT_NoncorticalGm()` (`noncortical_gm`, `-keep-noncortical-gm`): grey matter that is a partial
  volume of white matter and CSF goes to both by halves, in the fractions only. Label map, surfaces
  and thickness do not change by construction. It needs `-guard`, which names the ventricles, and is
  off with `-amap`, as in T1Prep. Voxel by voxel the mask of the Python original on a real brain at
  0.5 mm.

**Blood vessels** (`CAT_Vessels()`, `-vessels cat_angiogram.nii.gz`, with either stage 1, needs
`-atlas`): vessels labelled grey or white matter become CSF after LAS and before AMAP and the
partition. Four terms on a grid of about 1 mm (header): the vessel atlas, the way to the white
matter through the tissue times how bright the voxel is, whether it is brighter than white matter,
and the label. It replaces nothing: `blood_vessel_correction_pve_float()` before PBT sees the label
map alone and lowers white matter that is cut off.

- **Data.** Ten people with a T1 and angiograms of arteries and veins at 3 T (Midnight Scan Club,
  OpenNeuro ds000224, CC0), and nine at 7 T with vessels labelled by hand (Zenodo 3401388, "the
  Schneider data"). Weights fitted on the ten and three of the nine (`sub-02`, `-03`, `-05`), the
  threshold chosen on two of each.
- **Tissue in vessels that is removed / grey matter more than 1 mm from a vessel that is lost**:

| | T1Prep 0.9.10 (`vessels.py`) | CAT26 (`cat_vol_partvol`) | here |
| --- | --- | --- | --- |
| 7 T, `sub-02` | 15% / 0.1 ml | 56% / 4.6 ml | 65% / 1.4 ml |
| 7 T, `sub-03` | 14% / 0.1 ml | 46% / 7.5 ml | 68% / 1.5 ml |
| 7 T, not fitted (`sub-06`, `-07`) | 8%, 20% / 0.1, 0.3 ml | | 59%, 71% / 1.2, 2.2 ml |
| 7 T MP2RAGE, not fitted (`sub-001`, `-013`) | 12%, 8% / 0 ml | | 29%, 34% / 0.5, 0.3 ml |
| 3 T, `MSC01` | 0.3% / 0.1 ml | 2% / 0.9 ml, `NBVC` 11% / 3.7 ml | 22% / 1.3 ml |

  CAT26 is its own code run in Octave on our label map and LAS image. At 3 T it does not apply what
  it finds (median intensity below 0.75).
- **The atlas decides at 3 T**, where vessels are as bright as grey matter and most of the volume is
  sinuses: average precision 0.20 without an atlas, 0.33 with `cat_bloodvessels` (arteries), 0.47
  with the angiograms (gradient boosting on 26 features, each person left out). Mirrored to be
  symmetric it is worse (0.39 against 0.44 alone): the right transverse sinus is the larger one.
- **Tried and left out**: Frangi's vesselness at five scales, CAT12's divergence, texture, distance
  to white matter by itself, the largest distance nearby, hysteresis. None adds more than 0.01 to
  the average precision on both kinds of data.
- **Where the atlas is wrong** a rim of occipital cortex or cerebellum goes: a person whose sinus is
  small on one side. 0.3 to 3.8 ml of 560 to 750 ml of cortex on six scans.
- **Thickness.** 7 T `sub-02`, `-03`, `-06`, `-07` through the whole chain (networks, no AMAP),
  against the same label maps without the hand-labelled vessels, means of the four:

| | bias (mm) | MAE | more than 0.5 mm too thick / too thin |
| --- | --- | --- | --- |
| within 3 mm of a labelled vessel (6 to 10% of the vertices), vessels kept | +0.044 | 0.172 | 3.8% / 3.9% |
| ... removed | -0.011 | 0.130 | 1.6% / 1.4% |
| elsewhere, vessels kept | 0.000 | 0.036 | 0.06% / 0.46% |
| ... removed | -0.011 | 0.037 | 0.21% / 0.30% |

  The spots elsewhere that got too thick are sulci which the barrier of PBT opened before and does
  not now, several mm from any voxel that changed: its gate follows the mean thickness of the brain
  and tips over with small changes anywhere (0.47% on `sub-03`, 0.01% on `sub-02`).
- The atlas needs the deformation. Placed by the affine registration it finds 50% instead of 65% on
  `sub-02`, and takes more cortex.
- `test_vessels.c`.

**White matter hyperintensities** (`CAT_Lesions()`, `-lesions cat_wmh.nii.gz`, needs `-atlas` and
`-guard`): looked for with `-amap`, whose grey matter in them goes back to white matter, and for the
output `-wmh`. In the label map a lesion is 3 plus its probability. The rule is T1Prep's
(`_lesions.py` up to 0.10.0): discrepancy between label and image in the deep white matter less its
local level, and the lesion atlas, in a logistic model. T1Prep's `evaluation/tools/fit_wmh_calibration.py`
refits the constants of `Lib/CAT_Lesions.c`.

- The image is normalised with one scale for the whole brain for it (LAS with strength 0). The local
  scale follows a lesion and takes 40% of its contrast.
- It needs a label map that calls lesions white matter. The networks do; the unified segmentation
  does as long as a lesion is not as dark as grey matter.
- The atlases lie through the deformation, where T1Prep placed them by the affine registration alone.
- `scripts/CAT_Preprocess` looks for them with `--lesions` only: the atlas is in the set
  `templates_volumes` (20 MB), which nothing else there needs.
- `test_lesions.c`; the chain with AMAP in `test_brainnet.c`.

## Architecture rules

1. **Library-first:** All non-trivial logic belongs in `Lib/`, not `Progs/`.
2. A CLI tool in `Progs/` should only: parse args → load data → call lib →
   write results.
3. New feature → create `Include/CAT_Feature.h` + `Lib/CAT_Feature.c` first,
   then write the slim CLI.
4. **One command-line convention for every tool** (`Include/CAT_ArgvCheck.h`,
   GNU / clig.dev style):

   | call | output | stream | exit |
   | --- | --- | --- | --- |
   | no arguments | usage line, description, pointer to `-help` | stderr | 1 |
   | `-help`, `-h`, `--help` | usage line, description, all options with defaults | stdout | 0 |
   | `-version`, `--version` | `NAME (CAT-Surface) VERSION` | stdout | 0 |
   | argument error | `NAME: message`, usage line, pointer to `-help` | stderr | 1 |

   A tool describes itself with a `CAT_Usage` -- a synopsis, a description
   (`%s` is the program name) and its `ArgvInfo` table -- and calls
   `cat_parse_args(&argc, argv, &usage, min, max)` where it used to call
   `ParseArgv()`, so defaults set before it show up in `-help`. Errors found
   later go through `cat_usage_error()`. Never write a `usage()` function, an
   option list in the description, or a default in an option's help text:
   the option list and its `[default: ...]` values are generated from the
   table. `tests/test_cli_conventions.sh` checks every tool in `make check`.
   `-version` prints `PACKAGE_VERSION`, which `configure.ac` takes from
   `cat_surface_cython/pyproject.toml`.

   **Unknown options are rejected.** `ParseArgv()` leaves an argument it does
   not recognize in `argv` instead of failing, so a mistyped or removed flag
   would be taken for a file name -- which is how the examples using the
   removed `-oriented-filter` failed. `cat_parse_args()` calls
   `cat_check_unknown_options()` for that. A negative number is a value, not
   an option, so `-1` and `-0.5` positional arguments keep working.

   **So are surplus positional arguments.** `max` is the largest number the
   synopsis allows; -1 only for a tool whose last argument is a list of files.
   Where some counts in between are invalid (outputs that come in pairs, a
   count that depends on an option), the tool rejects them with
   `cat_usage_error()` right after `cat_parse_args()`. Ignoring surplus
   arguments is how a wrong call overwrote an input: `CAT_SurfDistance
   -thickness th.gii surf.gii surf.gii out.txt` took the second `surf.gii` for
   its output. Before changing what a tool accepts, check the callers: cat12
   calls the binaries (`cat12/cat_surf_*.m`; old tool names there are frozen
   binaries in `cat12/CAT.*`), T1Prep only the Python binding.
5. **A library module never shares its file name with a CLI tool.** Every
   file name in `Lib/` and `Progs/` must be unique: `Lib/CAT_VolRealign.c`
   next to `Progs/CAT_VolRealign.c` was renamed to `Lib/CAT_Realign.c` for
   this reason. Name the library after the algorithm and drop the
   `Vol`/`Surf` prefix the tool carries, as `CAT_BBReg` / `CAT_SurfBBReg`,
   `CAT_MarchingCubes` / `CAT_VolMarchingCubes` and `CAT_Realign` /
   `CAT_VolRealign` do. Where that leaves a name too generic or taken, name
   what the library computes: the libraries of `CAT_SurfInfo` and
   `CAT_VolAverage`, which also broke the rule, became `CAT_MeshInfo` and
   `CAT_VolumeStats`.

## Adding a new library module

1. Create `Include/CAT_Feature.h` and `Lib/CAT_Feature.c`, with a name that
   no tool in `Progs/` has (see *Architecture rules*, rule 5).
2. Add the `.c` to `libCAT_la_SOURCES` in `Makefile.am`.
3. Add the header to `noinst_HEADERS` in `Makefile.am`.
4. Re-run `./autogen.sh && ./configure`.  `Makefile.in` is gitignored and
   regenerated by `autogen.sh`; `NOCONFIGURE=1 ./autogen.sh` regenerates it
   without configuring in-tree, which would block out-of-tree build directories.

## Documentation — mandatory

Every public function declared in `Include/CAT_*.h` that is called from
`Progs/` **must** have Doxygen docs at **both** the header declaration and
the `Lib/` definition. Missing docs = documentation bug.

```c
/**
 * \brief One-line description.
 *
 * Longer explanation of the algorithm / edge cases.
 *
 * \param name   (in)     Description
 * \param result (out)    Description
 * \param buf    (in/out) Description
 * \return Description of return value or error codes
 */
```

## Coding style

- 4-space indentation, no tabs.
- Function opening brace on its own line (BSD style).
- No trailing whitespace; files must end with a newline.
- Keep functions small.
- Portable C99 — no compiler-specific extensions.

## Commit conventions

```
type: short summary under 50 chars

Body wrapped at 80 chars. Reference issues with (#N).
```

Types: `feat` `fix` `docs` `chore` `refactor` `test`

Commits should be small and logically atomic.

## Scope / ignore rules

Treat anything matched by `.gitignore` as out of scope unless explicitly asked.
Do not edit `3rdparty/` except when strictly necessary.
