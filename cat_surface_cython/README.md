# cat-surf — Python bindings for CAT-Surface

[![PyPI](https://img.shields.io/pypi/v/cat-surf)](https://pypi.org/project/cat-surf/)
[![Python](https://img.shields.io/pypi/pyversions/cat-surf)](https://pypi.org/project/cat-surf/)
[![License: GPL-2.0](https://img.shields.io/badge/License-GPL--2.0-blue.svg)](https://github.com/ChristianGaser/CAT-Surface/blob/master/LICENSE)

`cat-surf` provides Python access to [CAT-Surface](https://github.com/ChristianGaser/CAT-Surface),
a mature C/C++ toolkit for surface-based neuroimaging analysis, focusing on the processing and analysis of cortical surface meshes.

CAT-Surface has been used internally for more than 10 years as part of
[CAT12](https://github.com/ChristianGaser/cat12), the SPM toolbox for computational anatomy.
With this package, it is now distributed as an independent Python package for direct integration into external workflows to make CAT-Surface easier to use:

- in **T1Prep** workflows (currently relying on CAT-Surface binaries)
- in **Python-based** pipelines without subprocess-heavy wrappers
- in reproducible environments via published wheels

---

## Installation

```bash
pip install cat-surf
```

Pre-built wheels are available for:

- **macOS** — arm64 (Apple Silicon), x86_64 (Intel)
- **Linux** — x86_64, aarch64 (manylinux)
- **Python** 3.9 – 3.15

### Building from source

The extension modules are generated from the `.pyx` sources at build time;
the intermediate `.c` files are build artifacts and are not tracked in the
repository. Cython is declared in `build-system.requires`, so any PEP 517
build installs it for you:

```bash
# build libCAT first (see the CAT-Surface README), then:
pip install ./cat_surface_cython
```

The build stops if `libCAT.a` is older than the C sources in `Lib/` or
`Include/` (run `make` first), or if it lacks an architecture the extension is
built for. The universal2 Pythons from python.org build for arm64 and x86_64,
so against an arm64-only libCAT restrict the build with
`ARCHFLAGS="-arch arm64" pip install ./cat_surface_cython`.
`CAT_STRICT_BUILD=0` turns both errors into warnings.

For an in-place development build, Cython has to be in the ambient
environment and libCAT has to be findable:

```bash
pip install cython
CAT_BUILD_DIR=/path/to/CAT-Surface python setup.py build_ext --inplace
```

Note that this regenerates every `.c` file, so a Cython version that differs
from the one used elsewhere changes all of them — harmless now that they are
untracked, but it is why they are not kept in git.

---

## Basic usage

```python
import cat_surf

# Check version
print(cat_surf.__version__)

# Load a surface file (GIFTI, FreeSurfer, BIC/MNI formats)
vertices, faces = cat_surf.read_surface("lh.central.gii")

# Per-vertex area
area, total_area = cat_surf.get_area(vertices, faces)

# Euler characteristic
chi = cat_surf.euler_characteristic(vertices, faces)

# Everything at once (mirrors CAT_SurfInfo); skip the expensive
# self-intersection test with check_intersections=False
info = cat_surf.surf_info(vertices, faces)
print(info["euler"], info["genus"], info["surface_area"],
      info["n_self_intersections"])

# Smooth per-vertex data (heat kernel, FWHM in mm)
smoothed = cat_surf.smooth_heatkernel(vertices, faces, area, fwhm=20.0)
```

### Surface operations

| Function | Description | Mirrors |
| --- | --- | --- |
| `read_surface` / `write_surface` | Multi-format surface I/O (GIFTI, FreeSurfer, BIC) | — |
| `read_values` / `write_values` | Per-vertex scalar I/O | — |
| `get_area` | Per-vertex and total surface area | `CAT_SurfArea` |
| `get_area_normalized` | Area normalized by a reference sphere | `CAT_SurfArea -sphere` |
| `euler_characteristic` | Topological integrity check | — |
| `surf_info` | Full geometry/topology summary as a dict: V/F/E, Euler, genus, components, area, volume, bounding box, self-intersections | `CAT_SurfInfo` |
| `read_gifti_darrays` | List the DataArrays a `.gii` embeds next to the mesh, with value range and NaN count | — |
| `smooth_heatkernel` | Heat-kernel smoothing of per-vertex data | — |
| `smooth_mesh` | Laplacian/Taubin mesh vertex smoothing | — |
| `smoothed_curvatures` | Mean curvature estimation | — |
| `sulcus_depth` | Sulcal depth via depth potential | — |
| `reduce_mesh` | Quadric (QEM) mesh decimation (`aggressiveness`, `preserve_sharp`) | `CAT_SurfReduce` |
| `fix_self_intersect` | Self-intersection repair (topology preserving) | `CAT_SurfFixSelfIntersect` |
| `count_intersections` | Count intersecting triangle pairs | `CAT_SurfSelfIntersect` |
| `surf_average` | Vertex-wise averaging across surfaces (`return_rms` for std dev) | `CAT_SurfAverage` |
| `surf_to_sphere` | Inflate surface to sphere | `CAT_Surf2Sphere` |
| `sphere_radius` | Mean radius of a spherical surface | — |
| `correct_thickness_folding` | Folding-based thickness correction (`slope`, `max_dist` clipping) | `CAT_SurfCorrectThicknessFolding` |
| `point_distance` | Linked vertex distance between two meshes | `CAT_SurfDistance -link` |
| `point_distance_mean` | Mean (Tfs) vertex distance | `CAT_SurfDistance -mean` |
| `hausdorff_distance` | Hausdorff distance between two surfaces | — |
| `resample_to_sphere` | Resample surface/values onto a target sphere | `CAT_SurfResample` |
| `surf_deform` | Deform a surface toward a volume isovalue | `CAT_SurfDeform` |
| `surf_to_pial_white` | Estimate pial + white surfaces from a central surface; the pial surface is placed by profile search (`pial_profile`), `remove_intersect` repairs both | `CAT_Surf2PialWhite` |
| `central_to_pial` | Generate a pial surface from central + thickness | — |
| `spherical_demon` | Spherical Demons spherical registration | `CAT_SurfSphericalDemon` |
| `surf_estimate` | All of the above in one call, as T1Prep runs them: from the label map of one hemisphere to central, pial and white surface, thickness, area, sphere, registered sphere and quality measures (`surf_estimate_defaults()` reports the C defaults). A step that fails raises `SurfEstimateError`, which holds the results before it | `CAT_SurfEstimate` |
| `surf_estimate_barrier_reference` | Reference thickness of the sulcal barrier of a hemisphere, to gate both sides alike | `CAT_SurfEstimate -contra` |
| `glued_sulci` | Share of the surface that lies on another part of itself: sulci whose banks were not separated | `CAT_SurfEstimate -report` |
| `thickness_shape` | Upper tail of a thickness map: skewness and share of implausibly thick vertices | `CAT_SurfEstimate -report` |

### Volume operations

| Function | Description | Mirrors |
| --- | --- | --- |
| `vol_sanlm` | Structure-adaptive non-local means denoising | `CAT_VolSanlm` |
| `vol_ornlm_adaptive` | ORNLM denoising whose strength follows the noise of the image (CAT12's `cat_vol_ornlm`) | `CAT_VolOrnlm` |
| `vol_ornlm` | ORNLM denoising with a fixed strength and Rician correction | `CAT_VolOrnlm -h` |
| `vol_unified_seg` | Unified segmentation into six classes with geodesic shooting: class maps, label map with partial volumes, fractions, bias-corrected image, deformations (`vol_unified_seg_defaults()` reports the C defaults) | `CAT_VolUnifiedSeg` |
| `vol_las` | Local adaptive segmentation: a bias-corrected T1 image mapped onto the label scale (CSF 1/3, GM 2/3, WM 1) through tissue levels that vary over the image, estimated from a label map; optionally the global mapping, the three level maps and the samples (`vol_las_defaults()` reports the C defaults) | `CAT_VolLas` |
| `vol_las_simple` | The simplified LAS of CAT12 (`cat_main_LASsimple.m`) from three class maps, kept for comparison with CAT12 | `CAT_VolLas -simple` |
| `vol_las_atlas_to_image` | CAT's atlas of major structures on the grid of an image, through an inverse deformation (for `vol_las(subcortical=1)`) | `CAT_VolLas -atlas -iy` |
| `vol_partition` | Hemisphere partition of a label map for surface extraction: the other hemisphere, cerebellum and brainstem become CSF, deep nuclei and lateral ventricles white matter; optionally a map of what was done where (`vol_partition_defaults()` reports the C defaults) | `CAT_VolPartition` |
| `vol_partition_roles_aseg`, `vol_partition_roles_nmm` | The role of every voxel (`PARTITION_ROLES`) from an atlas in aseg numbering (IBSR) and, added to it, from the Neuromorphometrics atlas that guards cortex against the fill | `CAT_VolPartition <atlas>`, `-guard` |
| `vol_partition_atlas_to_image` | An atlas in template space on the grid of the label map, through an inverse deformation | `CAT_VolPartition -iy` |
| `vol_segment` | The whole segmentation in one call, as T1Prep runs it: from the image as it came to label map, fractions, normalised image, lesions, deformation and the maps of the hemispheres, with the unified segmentation or with networks that a function of yours evaluates; optionally the maps on its 0.5 mm grid | `CAT_VolSegment` |
| `vol_segment_amap` | AMAP started from a label map with partial volumes and limited to its tissue | `CAT_VolSegment -amap` |
| `vol_bias_from_label` | Bias field from the white matter of a label map | `CAT_VolSegment -models` |
| `vol_brainnet_strip` | Skull-strip with deepbet's networks, which a function of yours evaluates | `CAT_VolSkullstrip` |
| `vol_brainnet_fit_size` | Scale a registration until the brain has the size the segmentation networks know | `CAT_VolSegment -models` |
| `vol_brainnet_segment` | Label map and bias field from deepmriprep's networks, evaluated in the same way | `CAT_VolSegment -models` |
| `vol_dura_rim` | The rim of dura a skull-strip leaves outside the CSF | `CAT_VolSegment -models` |
| `vol_noncortical_gm` | Grey matter around the ventricles and in the brainstem that is a partial volume of white matter and CSF | `CAT_VolSegment -models` |
| `vol_vessels` | Blood vessels labelled grey or white matter, with the vessel atlas of CAT-Templates | `CAT_VolSegment -vessels` |
| `vol_lesions` | White matter hyperintensities: their probability, and the signal it is made of | `CAT_VolSegment -lesions` |
| `vol_image_qa` | Quality of an image, measured with its segmentation as CAT12 does: noise, bias field, contrast, resolution and Euler characteristic, each with a mark, and the ratings IQR and SIQR; `vol_segment` has it in `info["quality"]` | `CAT_VolSegment -report` |
| `vol_region_volumes` | Volumes of grey matter, white matter and CSF in the regions of an atlas, with the names of its table | `CAT_VolSegment -regions` |
| `vol_partition_resample` | A hemisphere map on isotropic voxels (0.5 mm for the surface tools), cropped to the hemisphere; returns the map and the lattice that gives its affine | `CAT_VolPartition -vox` |
| `vol_blood_vessel_correction` | Blood vessel intensity correction | *(no CLI; the correction `CAT_VolThicknessPbt` applies unless `-no-bvc`)* |
| `vol_thickness_pbt` | Cortical thickness via projection-based method; unlike the binary it does not apply the blood-vessel correction first (see `vol_blood_vessel_correction`) | `CAT_VolThicknessPbt` |
| `vol_amap` | Adaptive maximum a posteriori tissue segmentation | `CAT_VolAmap` (core only) |
| `vol_marching_cubes` | Isosurface extraction with genus-0 topology correction | `CAT_VolMarchingCubes` |
| `vol_smooth` | Isotropic Gaussian volume smoothing | `CAT_VolSmooth` |
| `vol_calc` | Voxel-wise image calculator (`spm_imcalc`-style formula) | `CAT_VolCalc` |
| `vol_sheetness` | Multi-scale Hessian sheetness (plate) filter | `CAT_VolSheetness` |
| `vol_oriented_median` | Median over a sheetness-oriented neighbourhood | `CAT_VolLocalStat -oriented` |
| `vol_open_ppm_sulci` | Push buried sulcal valleys in a PPM below the isovalue | `CAT_VolMarchingCubes -strength-sulci` |
| `vol2surf` | Map a volume to a surface along inward normals | `CAT_Vol2Surf` |

#### Thin structures and the shrinking bias

Every isotropic regularizer — a local median, a Potts MRF, total variation —
penalizes boundary area, and a thin structure has an extreme area-to-volume
ratio, so deleting it is always the cheaper labelling. That is why one and the
same median filter opens glued sulci in one place and closes cerebellar fissures
in another, and why tuning its strength only trades one failure for the other.

`vol_sheetness` replaces the smoothness prior with a *shape* prior read off the
Hessian eigenvalues, so it keeps thin sheets, ignores blobs, and shrinks nothing.
Everything below is built on it, and all of it is a **no-op where the sheetness is
zero** — the oriented operators are numerically identical to the isotropic ones
they replace away from thin structures, so they are safe to switch on:

```python
import cat_surf, nibabel as nib

t1  = nib.load("t1_corr.nii").get_fdata().astype("float32")
lab = nib.load("label.nii").get_fdata().astype("float32")
vx  = nib.load("label.nii").header.get_zooms()[:3]

# Inspect the evidence first: dark sheets are sulcal CSF, bright ones WM blades
sheet, normal = cat_surf.vol_sheetness(t1, voxelsize=vx, polarity=-1,
                                       return_normal=True)

# A median that cannot close a sulcus (orientation taken from the intensity)
clean = cat_surf.vol_oriented_median(lab, guide=t1, voxelsize=vx)

# the medians inside PBT are sheetness-oriented by default
gmt, ppm, _, _ = cat_surf.vol_thickness_pbt(lab, voxelsize=vx)

# The T1 is gone by the surface stage, but the PPM carries the geometry:
# a sulcus is a valley in it and a gyral blade a ridge, so the same filter
# finds buried sulci without any intensity image
ppm = cat_surf.vol_open_ppm_sulci(ppm, voxelsize=vx, isovalue=0.5)

```

#### From a label map to hemisphere maps: LAS and partition

`vol_las` and `vol_partition` continue where `vol_unified_seg` ends: they take
its bias-corrected image, its label map and its inverse deformation (the files
`CAT_VolUnifiedSeg` writes as `-corrected`, `-label` and `-iy`). Unlike the
functions under *Volume input convention* below they work on arrays and voxel
sizes alone, indexed `[x, y, z]` as nibabel returns them. Every option left at
`None` keeps the default of the C library -- `vol_las_defaults()` and
`vol_partition_defaults()` report them -- and outputs beyond the main one are
computed only when asked for.

```python
import cat_surf, nibabel as nib, numpy as np

img   = nib.load("corrected.nii")
t1    = np.asarray(img.dataobj)
label = np.asarray(nib.load("label.nii").dataobj)
vx    = img.header.get_zooms()[:3]

# Local adaptive segmentation: background 0, CSF 1/3, GM 2/3, WM 1
res = cat_surf.vol_las(t1, label, vx, fields=True, samples=True)
las    = res["las"]
levels = res["fields"]        # (X, Y, Z, 3): local level of CSF, GM, WM
peaks  = res["info"]["peaks"] # the global levels it found: CSF, GM, WM

# The simplified LAS of CAT12 for comparison; classes as 0..255 or as masks
tissue = np.floor(label + 0.5)
simple = cat_surf.vol_las_simple(t1, tissue == 2, tissue >= 3, tissue == 1)["las"]

# Hemisphere partition.  The atlases are in template space; iy holds, for
# every voxel of the label map, its position there in mm.
iy = np.asarray(nib.load("iy.nii").dataobj)

def on_label_grid(path):
    atlas = nib.load(path)
    return cat_surf.vol_partition_atlas_to_image(
        np.asarray(atlas.dataobj), iy, np.linalg.inv(atlas.affine))

roles = cat_surf.vol_partition_roles_aseg(on_label_grid("IBSR.nii.gz"))
roles = cat_surf.vol_partition_roles_nmm(
    on_label_grid("Neuromorphometrics.nii.gz"), roles)       # optional guard
part  = cat_surf.vol_partition(label, roles, vx, parts=True)
print(part["info"])           # fills in ml, Euler numbers of the white matter

# The surface tools start from 0.5 mm voxels, cropped to the hemisphere
lh, lattice = cat_surf.vol_partition_resample(part["lh"], vx, 0.5)
nib.save(nib.Nifti1Image(lh, img.affine @ lattice), "lh_05mm.nii")
```

With the dictionary `seg` that `vol_unified_seg` returns, `CAT_VolUnifiedSeg
-las` is `cat_surf.vol_las(seg["corrected"], seg["label"], vx)["las"]`, and
`-las-simple` is `cat_surf.vol_las_simple(seg["corrected"], seg["prob"][..., 0],
seg["prob"][..., 1], seg["prob"][..., 2], peaks=seg["params"]["pve_mean"])["las"]`
where `seg["params"]["pve_done"]` is true (otherwise without `peaks`).
`cat_surf.cli.vol_unified_seg` has no keyword for either.

Things to know:

- **`vol_las` needs T1 contrast** (CSF < GM < WM) and raises `RuntimeError`
  where a tissue has no samples. Voxels that are not finite are no samples and
  map to 0; `vol_las_simple` refuses them instead, because one NaN inside the
  brain changes its result far around that voxel.
- **`vol_las_simple` takes classes, not probabilities**: `uint8` 0..255 (a
  voxel belongs to a class above 128) or boolean masks, in the order GM, WM,
  CSF. Its `peaks` are CSF, GM, WM, as those of `vol_las`.
- **The partition is made for 0.5 mm voxels.** Its lengths are mm and are
  counted in steps of the mean voxel size, so a coarser or anisotropic grid
  changes the maps (measured in the repository's `CLAUDE.md`, *Hemisphere
  partition*).
- **`world2vox` is the inverse of the atlas affine** and `iy` the inverse
  deformation in the layout nibabel reads, `(X, Y, Z, 1, 3)`, or `(X, Y, Z, 3)`.
- **`lattice` is in voxels of the source**: steps on the diagonal, the first
  voxel in the last column, so `affine @ lattice` is the affine of the
  resampled map. `CAT_VolPartition -vox` writes the same matrix in single
  precision.

The file-based mirrors `cat_surf.cli.vol_las`, `vol_partition`, `vol_shoot` and
`vol_unified_seg` read and write through libCAT's own NIfTI code, so their files
are those of the binaries byte for byte, header included, and they need no
nibabel (one field differs: the slope of `-jac` of `CAT_VolShoot` is 0, that of
the mirror 1, both without scaling). `params_file` of `vol_unified_seg` is the
JSON that `-params` writes.

### Volume input convention

Every volume-consuming function accepts **three input forms** interchangeably:

```python
import cat_surf, nibabel as nib
import numpy as np

# 1. file path
v, f = cat_surf.vol_marching_cubes("brain.nii.gz", threshold=0.5)

# 2. (ndarray, affine) tuple — supply a 4×4 RAS+ affine
v, f = cat_surf.vol_marching_cubes((array, affine), threshold=0.5)

# 3. any nibabel-image-like object (.affine + .get_fdata())
v, f = cat_surf.vol_marching_cubes(nib.load("brain.nii.gz"), threshold=0.5)
```

The data is auto-converted to float32 (matching the C library's expectation),
and 4-D series default to the middle frame. No copy is made if the array is
already float32/Fortran-order. Internally a minimal `nifti_image` is built
from the affine — only the fields libCAT actually reads (`dims`, `voxel
sizes`, `sto_xyz`).

### Registration

| Function | Description |
| --- | --- |
| `bbreg` | Full BBR pipeline: optional NMI init → boundary-based surface registration, rigid or with scales / shears (`dof=9` / `dof=12`) |
| `bbreg_detect_contrast` | T1/FLAIR vs T2/BOLD from the WM/GM intensity ratio of an aligned volume (a diagnostic; `bbreg` finds the direction itself) |
| `volume_register_nmi` | Cross-modal rigid registration via Normalised Mutual Information (≈ `mri_coreg`) |
| `volume_register_robust` | Same-modality rigid registration via Tukey biweight M-estimation (≈ `mri_robust_register --iscale`) |
| `vol_realign` | Head-motion correction of a 4-D series in mcflirt's conventions (≈ `mcflirt`) |

#### Basic BBR usage

```python
import cat_surf
import nibabel as nib

# Load surfaces (GIFTI or any format supported by cat_surf.read_surface)
lh_verts, lh_faces = cat_surf.read_surface("lh.white.surf.gii")
rh_verts, rh_faces = cat_surf.read_surface("rh.white.surf.gii")

# Full pipeline: NMI init from T1w reference, then BBR
matrix, cost = cat_surf.bbreg(
    "bold_mean.nii.gz",
    lh_surface=(lh_verts, lh_faces),
    rh_surface=(rh_verts, rh_faces),
    ref_file="T1w.nii.gz",     # NMI initialisation
    verbose=True,
)
print(f"BBR cost: {cost:.4f}")
print("EPI → T1 matrix:\n", matrix)

# Save the 4×4 world-space (RAS-to-RAS) transform.  This is not the
# convention of flirt -init (FSL's scaled voxel coordinates; see
# CAT_SurfBBReg -fsl-matrix) nor an ITK transform for ANTs.
import numpy as np
np.savetxt("epi_to_t1.txt", matrix)

# Scales (dof=9) or scales and shears (dof=12) refine the rigid result, e.g.
# for distortion a rigid transform cannot absorb.  The BBR contrast peaks
# where the boundary lies midway between the WM and GM samples, so with
# wm_dist larger than the GM offset the scales come out slightly too large.
matrix, cost = cat_surf.bbreg(
    "bold_mean.nii.gz",
    lh_surface=(lh_verts, lh_faces),
    rh_surface=(rh_verts, rh_faces),
    ref_file="T1w.nii.gz",
    dof=9,
)
```

#### Standalone volume registration

```python
# Cross-modal (EPI ↔ T1w) — NMI
matrix, nmi = cat_surf.volume_register_nmi("T1w.nii.gz", "bold_mean.nii.gz")

# Same-modality (T1w ↔ T1w) — robust IRLS; a global intensity scale is
# estimated along with the motion (iscale=True)
matrix, res = cat_surf.volume_register_robust("t1_ref.nii.gz", "t1_moving.nii.gz")
```

#### Head-motion correction (mcflirt replacement)

```python
# What fMRIPrep's head-motion workflow asks of mcflirt
#   mcflirt -in bold -out bold_mcf.nii.gz -reffile boldref -mats -plots -rmsabs -rmsrel
# with the same files: bold_mcf.nii.gz, bold_mcf.nii.gz.mat/MAT_%04d,
# bold_mcf.nii.gz.par, bold_mcf.nii.gz_{abs,rel}{,_mean}.rms
from cat_surf import cli
res = cli.vol_realign("bold.nii.gz", "bold_mcf.nii.gz", reffile="boldref.nii.gz",
                      mats=True, plots=True, rmsabs=True, rmsrel=True)

# In memory: transforms (world and FSL), mcflirt's parameters, RMS displacements
res = cat_surf.vol_realign(series_4d, affine, ref=boldref, ref_affine=affine)
res["par"]       # (nt, 6) rx ry rz (rad) tx ty tz (mm), as mcflirt's .par
res["fsl"]       # (nt, 4, 4) volume -> reference, as mcflirt's MAT files
```

#### Contrast direction

The BBR cost is that of Greve & Fischl (2009), `mean(1 - tanh(slope * contrast))`,
and needs the direction of the contrast across the white surface. Give it where
the modality is known; with the wrong one the result is several mm off.

```python
# BOLD: white matter darker than grey matter
matrix, cost = cat_surf.bbreg("bold_mean.nii.gz", lh_surface=lh, rh_surface=rh,
                              invert_contrast=1)

# Unknown (the default, -1): registered first with a cost for which either
# sign counts, the direction read there, then refined with it
matrix, cost = cat_surf.bbreg("volume.nii.gz", lh_surface=lh, rh_surface=rh)
```

`bbreg_detect_contrast` reads the direction of a volume that is already aligned
(0 = T1/FLAIR, 1 = T2/BOLD, -1 = undetermined). It is a diagnostic: before the
registration its answer is right only within about 3 mm of the solution, so
`bbreg` does not use it.

```python
contrast = cat_surf.bbreg_detect_contrast(
    "bold_registered.nii.gz",
    lh_surface=(lh_verts, lh_faces),
    rh_surface=(rh_verts, rh_faces),
)
```

### Conversion utilities

| Function | Description |
| --- | --- |
| `arrays_to_polygons` | Convert NumPy vertex/face arrays to internal polygon mesh |
| `polygons_to_arrays` | Convert internal polygon mesh back to NumPy arrays |

---

## `cat_surf.cli` — drop-in replacement for the CAT binaries

The `cat_surf.cli` subpackage mirrors the `CAT_*` command-line binaries
one-to-one: same names (snake_case, `CAT_` prefix dropped), same
positional argument order, same option semantics and defaults. Each
function reads its inputs from disk, calls the in-memory numpy wrapper,
and writes the outputs — ideal for porting shell scripts to Python.

```python
from cat_surf import cli

# CAT_VolMarchingCubes brain.nii.gz brain.gii -thresh 0.5
cli.vol_marching_cubes("brain.nii.gz", "brain.gii", threshold=0.5)

# CAT_Surf2PialWhite -remove_intersect central.gii thickness.txt labels.nii \
#     pial.gii white.gii
cli.surf2pial_white("central.gii", "thickness.txt", "labels.nii",
                    "pial.gii", "white.gii", remove_intersect=True)

# CAT_SurfDistance -mean surf1.gii surf2.gii out.txt
cli.surf_distance("surf1.gii", "surf2.gii", "out.txt", mode="mean")

# CAT_SurfEstimate -contra rh.seg.nii -central lh.central.gii \
#     -thickness lh.thickness -report lh.json lh.seg.nii
cli.surf_estimate("lh.seg.nii", contra_file="rh.seg.nii",
                  central_file="lh.central.gii",
                  thickness_file="lh.thickness", report_file="lh.json")

# CAT_VolSanlm in.nii out.nii -strength 1.0
cli.vol_sanlm("in.nii", "out.nii", strength=1.0)

# CAT_VolLas -las las.nii -fields levels.nii corrected.nii label.nii
cli.vol_las("corrected.nii", "label.nii", las_file="las.nii",
            fields_file="levels.nii")

# CAT_VolPartition -lh lh.nii -rh rh.nii -vox 0.5 -iy iy.nii \
#     -guard Neuromorphometrics.nii.gz label.nii IBSR.nii.gz
cli.vol_partition("label.nii", "IBSR.nii.gz", lh_file="lh.nii",
                  rh_file="rh.nii", vox=0.5, iy_file="iy.nii",
                  guard_file="Neuromorphometrics.nii.gz")
```

The full mapping:

| CAT binary | `cat_surf.cli.<name>` |
| --- | --- |
| `CAT_Surf2PialWhite` | `surf2pial_white` |
| `CAT_Surf2Sphere` | `surf2sphere` |
| `CAT_SurfArea` | `surf_area` |
| `CAT_SurfAverage` | `surf_average` |
| `CAT_SurfCorrectThicknessFolding` | `surf_correct_thickness_folding` |
| `CAT_SurfDeform` | `surf_deform` |
| `CAT_SurfDistance` | `surf_distance` |
| `CAT_SurfEstimate` | `surf_estimate` (outputs behind `central_file`, `pial_file`, `thickness_file`, `report_file`, ... as the binary's `-central`, `-pial`, `-thickness`, `-report`) |
| `CAT_SurfInfo` | `surf_info` |
| `CAT_SurfReduce` | `surf_reduce` |
| `CAT_SurfFixSelfIntersect` | `surf_fix_self_intersect` |
| `CAT_SurfResample` | `surf_resample` |
| `CAT_SurfSphericalDemon` | `surf_spherical_demon` |
| `CAT_Vol2Surf` | `vol2surf` |
| `CAT_VolAmap` | `vol_amap` |
| `CAT_VolCalc` | `vol_calc` |
| `CAT_VolLas` | `vol_las` (outputs behind `las_file`, `global_file`, `fields_file`, `samples_file` as the binary's `-las`, `-global`, `-fields`, `-samples`; `simple=True` is `-simple`) |
| `CAT_VolLocalStat` | `vol_local_stat` (`-oriented` only) |
| `CAT_VolMarchingCubes` | `vol_marching_cubes` |
| `CAT_VolPartition` | `vol_partition` (outputs behind `lh_file`, `rh_file`, `parts_file`; `vox=0.5` is `-vox 0.5`) |
| `CAT_VolRealign` | `vol_realign` (mcflirt's flags as keywords: `reffile`, `refvol`, `mats`, `plots`, `rmsabs`, `rmsrel`) |
| `CAT_VolSanlm` | `vol_sanlm` |
| `CAT_VolOrnlm` | `vol_ornlm` |
| `CAT_VolSheetness` | `vol_sheetness` |
| `CAT_VolUnifiedSeg` | `vol_unified_seg` (outputs behind `prob_file`, `label_file`, `pve_file`, ... as the binary's `-prob`, `-label`, `-pve`) |
| `CAT_VolSmooth` | `vol_smooth` |
| `CAT_VolThicknessPbt` | `vol_thickness_pbt` (applies the blood-vessel correction like the binary; `blood_vessel_correction=False` is `-no-bvc`) |

For composable in-memory pipelines, prefer the lower-level `cat_surf`
API directly — the CLI shims are just thin convenience wrappers.

---

## Typical use cases

- Cortical mesh processing (resampling, smoothing, metrics)
- Thickness and folding related computations
- Volume-to-surface projection
- Denoising and volume preprocessing for structural MRI

---

## Citation / provenance

If you use this package in research, please cite [Dahnke et al., 2013](https://doi.org/10.1016/j.neuroimage.2012.09.050) and mention the `cat-surf` package version for reproducibility.

---

## Source

- Source: <https://github.com/ChristianGaser/CAT-Surface>
