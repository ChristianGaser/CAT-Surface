"""
cat_surf.cli — file-path mirror of the CAT_* command-line binaries.

Each function in this module mirrors exactly one ``CAT_<Tool>`` binary
in name, positional-argument order, option semantics, and defaults.
The implementation is a thin shim:

1. read inputs from disk via :mod:`cat_surf.read_surface` / ``read_values``,
2. call the in-memory numpy wrapper in :mod:`cat_surf`,
3. write the outputs back to disk.

This is the right entry point if you are porting shell scripts that
call the CAT binaries, or if you want a drop-in Python replacement
for the binaries.  For composable in-memory pipelines, use the
lower-level :mod:`cat_surf` API directly.

Naming convention
-----------------
The binary ``CAT_<X>`` maps to ``cat_surf.cli.<x>`` where ``<x>`` is
``<X>`` in snake_case with the ``CAT_`` prefix dropped::

    CAT_Surf2PialWhite                -> surf2pial_white
    CAT_Surf2Sphere                   -> surf2sphere
    CAT_SurfArea                      -> surf_area
    CAT_SurfAverage                   -> surf_average
    CAT_SurfCorrectThicknessFolding   -> surf_correct_thickness_folding
    CAT_SurfCurvature                 -> surf_curvature
    CAT_SurfDeform                    -> surf_deform
    CAT_SurfDistance                  -> surf_distance
    CAT_SurfEstimate                  -> surf_estimate
    CAT_SurfInfo                      -> surf_info
    CAT_SurfReduce                    -> surf_reduce
    CAT_SurfFixSelfIntersect          -> surf_fix_self_intersect
    CAT_SurfResample                  -> surf_resample
    CAT_SurfResample -label <annot>   -> surf_resample_annot
    CAT_SurfResampleMulti             -> surf_resample_multi
    CAT_Surf2ROIMulti                 -> surf2roi_multi
    CAT_SurfFractalDimension          -> surf_fractal_dimension
    CAT_SurfRatio                     -> surf_ratio
    CAT_SurfSulcusDepth               -> surf_sulcus_depth
    CAT_SurfSphericalDemon            -> surf_spherical_demon
    CAT_Vol2Surf                      -> vol2surf
    CAT_VolAmap                       -> vol_amap
    CAT_VolCalc                       -> vol_calc
    CAT_VolLas                        -> vol_las
    CAT_VolMarchingCubes              -> vol_marching_cubes
    CAT_VolLocalStat                  -> vol_local_stat
    CAT_VolSanlm                      -> vol_sanlm
    CAT_VolOrnlm                      -> vol_ornlm
    CAT_VolPartition                  -> vol_partition
    CAT_VolSheetness                  -> vol_sheetness
    CAT_VolSmooth                     -> vol_smooth
    CAT_VolThicknessPbt               -> vol_thickness_pbt
    CAT_VolShoot                     -> vol_shoot
    CAT_VolUnifiedSeg                -> vol_unified_seg
"""
from __future__ import annotations

import os
import tempfile
import warnings
import numpy as np

from cat_surf._io import (
    read_surface,
    write_surface,
    read_values,
    write_values,
    read_gifti_darrays,
)
from cat_surf import (
    surf_to_pial_white as _surf_to_pial_white,
    surf_to_sphere as _surf_to_sphere,
    get_area as _get_area,
    surf_info as _surf_info,
    get_area_normalized as _get_area_normalized,
    surf_average as _surf_average,
    correct_thickness_folding as _correct_thickness_folding,
    surf_deform as _surf_deform,
    point_distance as _point_distance,
    point_distance_mean as _point_distance_mean,
    reduce_mesh as _reduce_mesh,
    fix_self_intersect as _fix_self_intersect,
    count_intersections as _count_intersections,
    resample_to_sphere as _resample_to_sphere,
    resample_annot as _resample_annot,
    surf_curvature as _surf_curvature,
    spherical_demon as _spherical_demon,
    vol2surf as _vol2surf,
    vol_amap as _vol_amap,
    vol_marching_cubes as _vol_marching_cubes,
    vol_sanlm as _vol_sanlm,
    vol_ornlm as _vol_ornlm,
    vol_ornlm_adaptive as _vol_ornlm_adaptive,
    vol_thickness_pbt as _vol_thickness_pbt,
    vol_pbt_barrier_reference as _vol_pbt_barrier_reference,
    vol_blood_vessel_correction as _vol_blood_vessel_correction,
    vol_smooth as _vol_smooth,
    vol_calc as _vol_calc,
    vol_sheetness as _vol_sheetness,
    vol_realign as _vol_realign,
    vol_shoot as _vol_shoot,
    vol_unified_seg as _vol_unified_seg,
    vol_las as _vol_las,
    vol_las_simple as _vol_las_simple,
    vol_las_atlas_to_image as _vol_las_atlas_to_image,
    vol_partition as _vol_partition,
    vol_partition_defaults as _vol_partition_defaults,
    vol_partition_resample as _vol_partition_resample,
    vol_partition_roles_aseg as _vol_partition_roles_aseg,
    vol_partition_roles_nmm as _vol_partition_roles_nmm,
    vol_partition_atlas_to_image as _vol_partition_atlas_to_image,
    vol_oriented_median as _vol_oriented_median,
    surf2roi_multi as _surf2roi_multi,
    resample_multi as _resample_multi,
    sulcus_depth as _sulcus_depth,
    surf_ratio as _surf_ratio,
    surf_fractal_dimension as _surf_fractal_dimension,
    surf_estimate as _surf_estimate,
    surf_estimate_defaults as _surf_estimate_defaults,
    SurfEstimateError,
)
from cat_surf._chain import (
    _annotation_length,
    _check_output,
)
from cat_surf._vol import (
    _nifti_read_float,
    _nifti_check_output,
    _las_options,
)

# ---------------------------------------------------------------------------
# Volume I/O helpers (read float32 array + affine, write back)
# ---------------------------------------------------------------------------

def _load_volume_meta(path):
    """Load a NIfTI volume as (float32_array, affine, voxelsize)."""
    try:
        import nibabel as nib
    except ImportError as exc:  # pragma: no cover
        raise ImportError(
            "cat_surf.cli volume operations require nibabel for writing back "
            "results.  Install nibabel or use the lower-level cat_surf API."
        ) from exc
    img = nib.load(path)
    return img


def _save_volume_like(out_path, data, like_img, dtype=None):
    """Write *data* to *out_path* using *like_img*'s header and affine."""
    import nibabel as nib
    if dtype is not None:
        data = data.astype(dtype, copy=False)
    out = nib.Nifti1Image(data, like_img.affine, like_img.header)
    out.set_data_dtype(data.dtype)
    nib.save(out, out_path)


# ===========================================================================
# Surface tools
# ===========================================================================

def surf2pial_white(surface_file, thickness_file, label_file,
                    pial_file, white_file, **kwargs):
    """Mirror of ``CAT_Surf2PialWhite``.

    Estimate pial and white-matter surfaces from a central surface and
    cortical thickness, writing both surfaces to disk.

    Positional arguments
    --------------------
    surface_file : str
        Input central surface.
    thickness_file : str
        Per-vertex thickness values.
    label_file : str
        NIfTI tissue label volume.
    pial_file : str
        Output pial surface.
    white_file : str
        Output white-matter surface.

    Keyword arguments are forwarded to :func:`cat_surf.surf_to_pial_white`.
    """
    v, f = read_surface(surface_file)
    t = read_values(thickness_file)
    pv, pf, wv, wf = _surf_to_pial_white(v, f, t, label_file, **kwargs)
    write_surface(pial_file, pv, pf)
    write_surface(white_file, wv, wf)


def surf2sphere(surface_file, output_file, stop_at=5, verbose=False,
                relax=False, remove_folds=True):
    """Mirror of ``CAT_Surf2Sphere``.

    Maps a surface to a sphere using iterative inflation; ``relax=True`` is
    ``-relax``, the FreeSurfer-style metric relaxation afterwards, and
    ``remove_folds=False`` is ``-keep-folds``.  Raises
    :class:`cat_surf.SphereMapError` and writes nothing if neither the
    inflation nor the flow that replaces a failed one produced a spherical
    map (``stop_at`` >= 5), where the binary exits with status 1.
    """
    v, f = read_surface(surface_file)
    sv, sf = _surf_to_sphere(v, f, stop_at=stop_at, verbose=verbose,
                             relax=relax, remove_folds=remove_folds)
    write_surface(output_file, sv, sf)


def surf_area(surface_file, output_values_file=None, sphere_file=None,
              use_log=False):
    """Mirror of ``CAT_SurfArea``.

    Returns the total surface area.  If ``output_values_file`` is given,
    also writes per-vertex area values.
    """
    v, f = read_surface(surface_file)
    if sphere_file is not None:
        sv, sf = read_surface(sphere_file)
        area, total = _get_area_normalized(v, f, sv, sf)
    else:
        area, total = _get_area(v, f)
    if use_log:
        area = np.log10(area)
        total = float(np.log10(total))
    if output_values_file is not None:
        write_values(output_values_file, area)
    return total


def surf_info(surface_file, check_intersections=True, verbose=False):
    """Mirror of ``CAT_SurfInfo``.

    Returns a dict describing the surface: vertex, face and edge counts,
    Euler number, genus, connected components, surface area, enclosed
    volume, bounding box and self-intersections.  Pass
    ``check_intersections=False`` for the ``-no-selfintersect`` behaviour,
    which skips the expensive part.

    For a GIFTI input the DataArrays the file carries besides the mesh are
    listed under the ``gifti_darrays`` key, so embedded per-vertex data
    (thickness, curvature, labels) is visible; the key is ``None`` for any
    other format.
    """
    v, f = read_surface(surface_file)
    info = _surf_info(v, f, check_intersections=check_intersections,
                      verbose=verbose)
    info["file"] = surface_file

    if str(surface_file).endswith(".gii"):
        try:
            info["gifti_darrays"] = read_gifti_darrays(surface_file)
        except IOError:
            info["gifti_darrays"] = None
    else:
        info["gifti_darrays"] = None

    return info


# ---------------------------------------------------------------------------
# Surface chain of one hemisphere
# ---------------------------------------------------------------------------

def surf_estimate(label_file, central_file=None, pial_file=None,
                  white_file=None, thickness_file=None, pbt_file=None,
                  area_file=None, sphere_file=None, sphere_reg_file=None,
                  annots=None, gmt_file=None, ppm_file=None, report_file=None,
                  contra_file=None, initial_surf_file=None,
                  template_files=None, pre_fwhm=None, median_filter=None,
                  amap=False, vessel=None, pial_white=None,
                  correct_folding=None, step=None, verbose=False):
    """Mirror of ``CAT_SurfEstimate``.

    Cortical surfaces and thickness of one hemisphere in one call, with the
    settings and in the order of T1Prep: projection-based thickness, marching
    cubes and reduction, deformation, pial and white surfaces, folding
    correction, and with a sphere, registration or atlas asked for, the
    spherical map and its registration.

    Parameters
    ----------
    label_file : str
        Label map of one hemisphere (CSF 1, GM 2, WM 3), such as ``lh_file``
        of :func:`vol_partition` with ``vox=0.5``.
    central_file, pial_file, white_file : str, optional
        ``-central``, ``-pial``, ``-white``: the surfaces.
    thickness_file, pbt_file, area_file : str, optional
        ``-thickness`` (corrected for folding), ``-pbt`` (before that
        correction) and ``-area``: one value per vertex.
    sphere_file, sphere_reg_file : str, optional
        ``-sphere`` and ``-sphere-reg`` (needs ``template_files``).
    annots : sequence of (str, str), optional
        ``-annot``, once per pair (atlas on the template, output): atlases
        resampled onto the central surface (needs ``template_files``).
    gmt_file, ppm_file : str, optional
        ``-gmt`` and ``-ppm``: thickness volume and percentage position map of
        PBT.
    report_file : str, optional
        ``-report``: JSON file with the quality measures.
    contra_file : str, optional
        ``-contra``: label map of the other hemisphere, to gate both by the
        mean of their reference thickness.
    initial_surf_file : str, optional
        ``-initial-surf``: surface to start from instead of marching cubes.
    template_files : (str, str), optional
        ``-template``: central surface and sphere of the registration
        template.
    pre_fwhm, median_filter : optional
        ``-pre-fwhm`` and ``-median-filter``; None for the library defaults
        (:func:`cat_surf.surf_estimate_defaults`).
    amap : bool
        ``-amap``: the label map was refined by AMAP, which takes another
        additive thickness correction and gate of the sulcal barrier
        (``surf_estimate_defaults(amap=True)``).
    vessel, pial_white, correct_folding : bool, optional
        False for ``-no-vessel``, ``-no-pial-white``, ``-no-correct-folding``.
    step : callable, optional
        Called at the begin and the end of every step
        (:func:`cat_surf.surf_estimate`).
    verbose : bool
        ``-verbose``.

    Returns
    -------
    dict
        The entries of :func:`cat_surf.surf_estimate` that are no surface,
        values or volume, and ``removed``: files of an earlier run that this
        one could not make and removed.  ``sphere_failed`` is the binary's
        exit status 2: no sphere, registration or atlas was written.

    Raises
    ------
    cat_surf.SurfEstimateError
        If a step fails.  As with the binary, what was complete before it is
        written, and the files of the missing outputs are removed.
    """
    annots = [(a, b) for a, b in (annots or ())]
    surfaces = {"central": central_file, "pial": pial_file,
                "white": white_file, "sphere": sphere_file,
                "sphere_reg": sphere_reg_file}
    values = {"thickness": thickness_file, "pbt": pbt_file, "area": area_file}
    volumes = {"gmt": gmt_file, "ppm": ppm_file}
    outputs = [*surfaces.values(), *values.values(), *volumes.values(),
               report_file, *(b for _, b in annots)]
    if all(path is None for path in outputs):
        raise ValueError("No output requested.")
    if (pial_white is not None and not pial_white and
            (pial_file is not None or white_file is not None)):
        raise ValueError("pial_file and white_file exclude pial_white=False.")
    registration = sphere_reg_file is not None or bool(annots)
    if registration and template_files is None:
        raise ValueError("sphere_reg_file and annots need template_files.")
    if template_files is not None and not registration:
        raise ValueError("template_files is only used by sphere_reg_file and "
                         "annots.")

    # every output and input before minutes of work and not after them
    for path in (*surfaces.values(), *values.values(), report_file,
                 *(b for _, b in annots)):
        if path is not None:
            _check_output(path)
    _check_outputs(*volumes.values())
    label_file = os.fspath(label_file)
    for path in (label_file, contra_file, initial_surf_file,
                 *(template_files or ())):
        if path is not None and not os.path.isfile(path):
            raise FileNotFoundError(f"no such file: {path}")
    initial = (None if initial_surf_file is None
               else read_surface(os.fspath(initial_surf_file)))
    template = None
    if template_files is not None:
        tpl_central, tpl_sphere = map(os.fspath, template_files)
        template = (read_surface(tpl_central), read_surface(tpl_sphere))
    for atlas, _ in annots:
        n = _annotation_length(atlas)
        if n != len(template[1][0]):
            raise ValueError(f"{atlas} has {n} labels, but the template has "
                             f"{len(template[1][0])} vertices")

    failure = None
    refined = _surf_estimate_defaults(amap=True) if amap else {}
    try:
        res = _surf_estimate(
            label_file,
            contra=None if contra_file is None else os.fspath(contra_file),
            initial=initial, template=template, vessel=vessel,
            median_filter=median_filter, pre_fwhm=pre_fwhm,
            correct_thickness=refined.get("correct_thickness"),
            barrier_gmtfactor=refined.get("barrier_gmtfactor"),
            pial_white=pial_white,
            correct_folding=correct_folding,
            sphere=sphere_file is not None or registration,
            volumes=any(path is not None for path in volumes.values()),
            step=step, verbose=verbose,
            _report=None if report_file is None else (report_file, label_file))
    except SurfEstimateError as exc:
        if exc.result["central"] is None:
            raise
        failure, res = exc, exc.result

    removed = []

    def wanted(path, made):
        """Whether to write an output.  Without it the file of an earlier run
        is removed: it would not belong to the surface that is written."""
        if path is not None and made is None and os.path.exists(path):
            os.remove(path)
            removed.append(os.fspath(path))
        return path is not None and made is not None

    for key, path in surfaces.items():
        if wanted(path, res[key]):
            write_surface(os.fspath(path), *res[key])
    for key, path in values.items():
        if wanted(path, res[key]):
            write_values(os.fspath(path), res[key])
    hdr = None
    for key, path in volumes.items():
        if wanted(path, res[key]):
            if hdr is None:
                hdr = _nifti_read_float(label_file)[1]
                hdr.derived()
            hdr.write(path, res[key])
    todo = [(a, b) for a, b in annots if wanted(b, res["sphere_reg"])]
    if todo:
        with tempfile.TemporaryDirectory() as tmp:
            # the atlases are resampled from files
            sphere_reg = sphere_reg_file
            if sphere_reg is None:
                sphere_reg = os.path.join(tmp, "sphere.reg.gii")
                write_surface(sphere_reg, *res["sphere_reg"])
            for atlas, path in todo:
                _resample_annot(tpl_central, tpl_sphere, os.fspath(sphere_reg),
                                os.fspath(atlas), os.fspath(path))

    if failure is not None:
        raise failure
    arrays = (*surfaces, *values, *volumes)
    info = {key: value for key, value in res.items() if key not in arrays}
    info["removed"] = removed
    return info


def surf_average(output_avg_file, *surface_files, rms_file=None,
                 verbose=False):
    """Mirror of ``CAT_SurfAverage``.

    Average vertex-wise across surfaces and write the result.  All
    surfaces must share topology.  ``rms_file`` (optional) gets per-vertex
    root-mean-square deviation.
    """
    if not surface_files:
        raise ValueError("at least one surface_file is required")
    surfaces = [read_surface(p) for p in surface_files]
    if verbose:
        for i, p in enumerate(surface_files):
            print(f"{i}:  {p}")
    if rms_file is not None:
        avg_v, faces, rms = _surf_average(surfaces, return_rms=True)
        write_values(rms_file, rms)
    else:
        avg_v, faces = _surf_average(surfaces)
    write_surface(output_avg_file, avg_v, faces)


def surf_correct_thickness_folding(surface_file, thickness_file,
                                   output_thickness_file,
                                   slope=0.0, max_dist=6.0):
    """Mirror of ``CAT_SurfCorrectThicknessFolding``."""
    v, f = read_surface(surface_file)
    t = read_values(thickness_file)
    out = _correct_thickness_folding(v, f, t, slope=slope, max_dist=max_dist)
    write_values(output_thickness_file, out)


def surf_deform(volume_file, surface_file, output_surface_file, **kwargs):
    """Mirror of ``CAT_SurfDeform``.

    Note: argument order matches the binary (volume first, then surface).
    """
    v, f = read_surface(surface_file)
    nv, nf = _surf_deform(v, f, volume_file, **kwargs)
    write_surface(output_surface_file, nv, nf)


def surf_distance(surface_file, surface_file2_or_None,
                  output_values_file, thickness_file=None,
                  mode="mean", max_dist=6.0,
                  check_intersect=False, verbose=False):
    """Mirror of ``CAT_SurfDistance``.

    Two modes:
    - Two surfaces: pass both surface files.
    - Central + thickness: pass ``surface_file`` and set
      ``thickness_file``; ``surface_file2_or_None`` is ignored.

    ``mode`` is ``"mean"`` (Tfs, default) or ``"link"``.
    """
    if mode not in ("mean", "link"):
        raise ValueError("mode must be 'mean' or 'link'")
    v1, f1 = read_surface(surface_file)
    if thickness_file is not None:
        from cat_surf import central_to_pial
        t = read_values(thickness_file)
        pv, pf = central_to_pial(v1, f1, t, sigma=0.0, iterations=0,
                                  check_intersect=check_intersect,
                                  verbose=verbose)
        wv, wf = central_to_pial(v1, f1, -t, sigma=0.0, iterations=0,
                                  check_intersect=check_intersect,
                                  verbose=verbose)
        v1, f1, v2, f2 = pv, pf, wv, wf
    else:
        if surface_file2_or_None is None:
            raise ValueError("second surface required when thickness_file is None")
        v2, f2 = read_surface(surface_file2_or_None)
    if mode == "mean":
        d, _ = _point_distance_mean(v1, f1, v2, f2, symmetric=False,
                                     max_dist=max_dist)
    else:
        d, _ = _point_distance(v1, f1, v2, f2, symmetric=False,
                                max_dist=max_dist)
    write_values(output_values_file, d)


def surf_reduce(input_file, output_file, ratio=0.5, aggressiveness=7.0,
                preserve_sharp=True, verbose=False):
    """Mirror of ``CAT_SurfReduce``.

    ``ratio`` < 1 keeps that fraction of faces; ``ratio`` >= 1 is the
    absolute target face count.
    """
    v, f = read_surface(input_file)
    if ratio <= 0.0:
        raise ValueError("ratio must be > 0")
    target = int(round(ratio * f.shape[0])) if ratio < 1.0 else int(ratio)
    nv, nf = _reduce_mesh(v, f, target_faces=target,
                          aggressiveness=aggressiveness,
                          preserve_sharp=preserve_sharp, verbose=verbose)
    write_surface(output_file, nv, nf)


def surf_fix_self_intersect(input_file, output_file=None, *,
                            count_only=False, max_passes=10,
                            max_iters=50, verbose=False, reference_file=None):
    """Mirror of ``CAT_SurfFixSelfIntersect``.

    When ``count_only=True``, returns the number of intersecting triangle
    pairs without writing any output.  ``reference_file`` mirrors
    ``-reference``: a surface with the same topology that defects the
    smoothing cannot resolve retreat towards.
    """
    v, f = read_surface(input_file)
    if count_only:
        return _count_intersections(v, f)
    if output_file is None:
        raise ValueError("output_file required unless count_only=True")
    ref = read_surface(reference_file)[0] if reference_file else None
    nv, nf = _fix_self_intersect(v, f, max_passes=max_passes,
                                   max_iters=max_iters, verbose=verbose,
                                   reference=ref)
    write_surface(output_file, nv, nf)


def surf_resample(surface_file_or_None, sphere_file_or_None,
                  target_sphere_file, output_surface_file_or_None,
                  input_values_file=None, output_values_file=None,
                  label=False, areal=False):
    """Mirror of ``CAT_SurfResample``.

    Resamples a surface (and optional per-vertex values) from one
    spherical parameterization to another.  Use ``"NULL"`` or ``None``
    for unused file slots, matching the CLI.
    """
    def _is_null(p):
        return p is None or p == "NULL"

    src_v = src_f = None
    if not _is_null(surface_file_or_None):
        src_v, src_f = read_surface(surface_file_or_None)
    sph_v = sph_f = None
    if not _is_null(sphere_file_or_None):
        sph_v, sph_f = read_surface(sphere_file_or_None)
    tsph_v, tsph_f = read_surface(target_sphere_file)

    vals = None
    if input_values_file is not None:
        vals = read_values(input_values_file)

    if src_v is None or sph_v is None:
        raise ValueError(
            "resample_to_sphere requires both surface and sphere; pass them "
            "explicitly in this Python API")
    nv, nf, nvals = _resample_to_sphere(
        src_v, src_f, sph_v, sph_f, tsph_v, tsph_f,
        values=vals, label_interpolation=label, areal_interpolation=areal)

    if not _is_null(output_surface_file_or_None):
        write_surface(output_surface_file_or_None, nv, nf)
    if output_values_file is not None and nvals is not None:
        write_values(output_values_file, nvals)


def surf_spherical_demon(source_file, source_sphere_file,
                         target_file, target_sphere_file,
                         output_sphere_file, output_surface_file=None,
                         mask_file=None, **kwargs):
    """Mirror of ``CAT_SurfSphericalDemon`` (Spherical Demons registration).

    Warps the source sphere onto the template sphere by matching curvature
    features and writes the warped source sphere (the binary's ``-ws``
    output).

    Parameters
    ----------
    source_file : str
        Source cortical surface (binary ``-i``).
    source_sphere_file : str
        Spherical parameterisation of the source surface (``-is``).
    target_file : str
        Template cortical surface (``-t``).
    target_sphere_file : str
        Spherical parameterisation of the template surface (``-ts``).
    output_sphere_file : str
        Output warped source sphere (``-ws``).
    output_surface_file : str, optional
        If given, also write the (unchanged) source surface geometry
        alongside the warped sphere, mirroring the binary's ``-w`` output.
        This surface reuses the warped sphere as its new parameterisation
        for downstream resampling.
    mask_file : str, optional
        Per-vertex cortex mask on the *template* mesh (binary ``-mask``);
        forwarded to :func:`cat_surf.spherical_demon` as ``cortex_mask``.

    Keyword arguments are forwarded to :func:`cat_surf.spherical_demon`.
    """
    sv, sf = read_surface(source_file)
    ssv, ssf = read_surface(source_sphere_file)
    tv, tf = read_surface(target_file)
    tsv, tsf = read_surface(target_sphere_file)
    if mask_file is not None:
        kwargs.setdefault("cortex_mask", read_values(mask_file))
    wv, wf = _spherical_demon((sv, sf), (ssv, ssf), (tv, tf), (tsv, tsf),
                              **kwargs)
    write_surface(output_sphere_file, wv, wf)
    if output_surface_file is not None:
        write_surface(output_surface_file, sv, sf)


def surf_curvature(surface_file, output_values_file, curvtype=0,
                   fwhm=0.0, use_abs_values=False, invert_values=False):
    """Mirror of ``CAT_SurfCurvature``.

    Compute a per-vertex curvature map and write it to disk.  See
    :func:`cat_surf.surf_curvature` for the full ``curvtype`` table.
    """
    v, f = read_surface(surface_file)
    curv = _surf_curvature(v, f, curvtype=curvtype, fwhm=fwhm,
                           use_abs_values=use_abs_values,
                           invert_values=invert_values)
    write_values(output_values_file, curv)


def surf_resample_annot(source_surface_file, source_sphere_file,
                        target_sphere_file,
                        annot_in_file, annot_out_file):
    """Mirror of ``CAT_SurfResample -label … <annot_in> <annot_out>``.

    Resample a FreeSurfer ``.annot`` label file from one cortical
    spherical parameterisation to another.  Used by T1Prep's atlas
    label-resampling step.  The extension of ``annot_out_file`` picks the
    format as in the CLI: ``.annot``, a ``.gii`` label file, or plain values.
    """
    return _resample_annot(source_surface_file, source_sphere_file,
                           target_sphere_file,
                           annot_in_file, annot_out_file)


# ===========================================================================
# Volume tools
# ===========================================================================

def vol2surf(surface_file, volume_file, output_values_file,
             thickness_file=None, offset_file=None, **kwargs):
    """Mirror of ``CAT_Vol2Surf``.

    Map a volume to a surface and write per-vertex values.
    """
    v, f = read_surface(surface_file)
    t = read_values(thickness_file) if thickness_file else None
    o = read_values(offset_file) if offset_file else None
    values, _ = _vol2surf(volume_file, v, f, thickness=t, offset=o, **kwargs)
    if values.ndim == 1:
        write_values(output_values_file, values)
    else:
        # multi-grid output: write per-step file with grid value in name
        base, ext = os.path.splitext(output_values_file)
        if ext.lower() == ".txt":
            ext = ".txt"
        else:
            ext = ""
        for j in range(values.shape[1]):
            write_values(f"{base}_g{j:02d}{ext}", values[:, j])


def vol_amap(input_file, label_file, output_file=None, **kwargs):
    """Mirror of ``CAT_VolAmap``.

    Note: only the segmentation label volume is written (matching the
    binary's ``_seg`` output).  For probability maps / bias field use
    :func:`cat_surf.vol_amap` directly.
    """
    import nibabel as nib
    img = nib.load(input_file)
    label_img = nib.load(label_file)
    vol = img.get_fdata().astype(np.float32)
    # the labels are rounded by vol_amap, halves away from zero as
    # CAT_VolAmap rounds them; a cast to uint8 would truncate 2.9 to 2
    lab = label_img.get_fdata()
    vx = img.header.get_zooms()[:3]
    prob, lab_out, mean = _vol_amap(vol, lab, voxelsize=vx, **kwargs)
    if output_file is None:
        base, _ext = os.path.splitext(os.path.splitext(input_file)[0])
        output_file = base + "_seg.nii"
    _save_volume_like(output_file, lab_out, img, dtype=np.uint8)


def vol_marching_cubes(input_file, output_surface_file, label_file=None,
                       **kwargs):
    """Mirror of ``CAT_VolMarchingCubes``."""
    v, f = _vol_marching_cubes(input_file, label=label_file, **kwargs)
    write_surface(output_surface_file, v, f)


def vol_sanlm(input_file, output_file=None, is_rician=False, strength=1.0):
    """Mirror of ``CAT_VolSanlm``."""
    import nibabel as nib
    img = nib.load(input_file)
    vol = img.get_fdata().astype(np.float32)
    out = _vol_sanlm(vol, is_rician=is_rician, strength=strength)
    if output_file is None:
        d = os.path.dirname(input_file) or "."
        b = os.path.basename(input_file)
        output_file = os.path.join(d, "n" + b)
    _save_volume_like(output_file, out, img, dtype=np.float32)


def vol_ornlm(input_file, output_file=None, strength=None, noise=None,
              nsr_floor=None, clip=None, h=None, sigma=None, sigma_map=None,
              absolute=False, nan_value=None, classic=False,
              return_info=False):
    """Mirror of ``CAT_VolOrnlm``.

    Without ``h`` the strength follows the noise of the image
    (``strength``, ``noise``, ``nsr_floor``, ``clip``); with ``h`` it is fixed
    (``sigma``, ``sigma_map`` as a file, ``absolute``, ``nan_value``), and
    ``classic`` gives the estimator of earlier versions with ``h`` 0.05 unless
    given.  Zeros and non-finite values are missing in the adaptive mode.

    Returns the dict of :func:`cat_surf.vol_ornlm_adaptive` with
    ``return_info`` (``None`` in the fixed mode).
    """
    import nibabel as nib
    img = nib.load(input_file)
    vol = np.asarray(img.get_fdata(dtype=np.float32))
    if vol.ndim == 2:
        vol = vol[:, :, None]
    if vol.ndim != 3:
        raise ValueError("CAT_VolOrnlm filters one volume")
    # as the binary: a negative h or sigma counts as not given
    if h is not None and h < 0:
        h = None
    if sigma is not None and sigma < 0:
        sigma = None
    fixed = (h is not None or classic or absolute or sigma is not None
             or sigma_map is not None or nan_value is not None)
    info = None
    if fixed:
        if h is None:
            if not classic:
                raise ValueError("sigma, sigma_map, absolute and nan_value need h")
            h = 0.05
        smap = None
        if sigma_map is not None:
            smap = np.asarray(nib.load(sigma_map).get_fdata(dtype=np.float32))
            if smap.ndim == 2:
                smap = smap[:, :, None]
        out = _vol_ornlm(vol, h, sigma=sigma, sigma_map=smap, classic=classic,
                         normalize=not absolute, nan_value=nan_value)
    else:
        zero_step = None
        if np.issubdtype(img.get_data_dtype(), np.integer):
            slope = img.header["scl_slope"]
            zero_step = abs(float(slope)) if np.isfinite(slope) and slope != 0 else 1.0
        out, info = _vol_ornlm_adaptive(vol, img.header.get_zooms()[:3],
                                        strength=strength, noise=noise,
                                        nsr_floor=nsr_floor, clip=clip,
                                        zero_step=zero_step, return_info=True)
    if output_file is None:
        d = os.path.dirname(input_file) or "."
        b = os.path.basename(input_file)
        output_file = os.path.join(d, "ornlm_" + b)
    _save_volume_like(output_file, out.reshape(img.shape), img, dtype=np.float32)
    if return_info:
        return info


def vol_thickness_pbt(input_file, gmt_file=None, ppm_file=None,
                      dist_csf_file=None, dist_wm_file=None, ref_only=False,
                      blood_vessel_correction=True, **kwargs):
    """Mirror of ``CAT_VolThicknessPbt``.

    Writes any of the four outputs whose file path is provided; pass
    ``None`` to skip an output.  With ``ref_only=True`` (``-barrier-ref-only``)
    nothing is written and the reference thickness of the sulcal-barrier gate
    is returned in mm instead; pass it back as ``barrier_gmtref``.

    Like the binary, the blood-vessel correction is applied to the label map
    before anything else, the reference included;
    ``blood_vessel_correction=False`` is ``-no-blood-vessel-correction``.
    The remaining keywords are those of :func:`cat_surf.vol_thickness_pbt`.
    ``-downsample`` has no equivalent here.
    """
    import nibabel as nib
    img = nib.load(input_file)
    vol = img.get_fdata().astype(np.float32)
    vx = img.header.get_zooms()[:3]
    if blood_vessel_correction:
        vol = _vol_blood_vessel_correction(vol, voxelsize=vx)
    if ref_only:
        return _vol_pbt_barrier_reference(vol, voxelsize=vx, **kwargs)
    gmt, ppm, dcsf, dwm = _vol_thickness_pbt(vol, voxelsize=vx, **kwargs)
    if gmt_file:
        _save_volume_like(gmt_file, gmt, img, dtype=np.float32)
    if ppm_file:
        _save_volume_like(ppm_file, ppm, img, dtype=np.float32)
    if dist_csf_file:
        _save_volume_like(dist_csf_file, dcsf, img, dtype=np.float32)
    if dist_wm_file:
        _save_volume_like(dist_wm_file, dwm, img, dtype=np.float32)


def vol_smooth(input_file, output_file=None, fwhm=8.0, use_mask=False):
    """Mirror of ``CAT_VolSmooth``.

    Smooth a NIfTI volume and write the result to disk.

    Parameters
    ----------
    input_file : str
        Input NIfTI file.
    output_file : str, optional
        Output path.  Defaults to the same directory as ``input_file``
        with a ``s<fwhm>`` prefix prepended to the filename, matching the
        ``CAT_VolSmooth`` default naming convention.
    fwhm : float
        Full-width at half-maximum in mm (default 8.0).
    use_mask : bool
        Use masked smoothing (default False).
    """
    import nibabel as nib
    img = nib.load(input_file)
    vol = img.get_fdata().astype(np.float32)
    vx = img.header.get_zooms()[:3]
    out = _vol_smooth(vol, voxelsize=vx, fwhm=fwhm, use_mask=use_mask)
    default_prefix = f"s{fwhm}"
    if output_file is None:
        d = os.path.dirname(input_file) or "."
        b = os.path.basename(input_file)
        output_file = os.path.join(d, f"{default_prefix}{b}")
    _save_volume_like(output_file, out, img, dtype=np.float32)


_VOL_CALC_DTYPES = ("uint8", "int8", "uint16", "int16", "uint32", "int32",
                    "int64", "float32", "float64")


def vol_calc(input_files, output_file, expression, dt="float32",
             rescale=False, verbose=False):
    """Mirror of ``CAT_VolCalc``.

    Evaluate a voxel-wise formula over NIfTI volumes that share one grid
    and write the result.  The inputs are addressed as ``i1``, ``i2``, ...
    in the order given; see :func:`cat_surf.vol_calc` for the grammar.
    A 4-D file counts as one input per volume: its volumes take the next
    numbers in turn, and ``X`` spans all volumes of all files.  The result
    is always one 3-D image.

    Parameters
    ----------
    input_files : str or sequence of str
        Input NIfTI files, 3-D or 4-D.  The first one provides the output
        header.
    output_file : str
        Output NIfTI file.
    expression : str
        Formula to evaluate (``-expression``), e.g. ``"i2-i1"``.
    dt : str
        Output data type (``-dt``): uint8, int8, uint16, int16, uint32,
        int32, int64, float32 (default) or float64.
    rescale : bool
        Scale an integer result to fill the type's range and store the
        factor in the header (``-rescale``).  Without it the values are
        written verbatim, rounded for an integer type.  Default False.
    verbose : bool
        Print the expression and the files (``-v``).  Default False.
    """
    import nibabel as nib

    if isinstance(input_files, (str, os.PathLike)):
        input_files = [input_files]
    input_files = [os.fspath(f) for f in input_files]
    if not input_files:
        raise ValueError("at least one input file is required")
    if dt not in _VOL_CALC_DTYPES:
        raise ValueError(f"Unknown data type '{dt}'.")

    # The headers only: every volume is one input, so a 4-D file contributes
    # one per volume, and the formula is checked against that number.
    imgs = [nib.load(f) for f in input_files]
    ref = imgs[0]
    n_vols = []
    for f, img in zip(input_files, imgs):
        if int(np.prod(img.shape[4:], dtype=np.int64)) != 1:
            raise ValueError(f"{f} has more than four dimensions.")
        if (img.shape[:3] != ref.shape[:3] or not np.allclose(
                img.header.get_zooms()[:3], ref.header.get_zooms()[:3],
                atol=1e-3)):
            # No reslicing here, as in the binary: a formula evaluated
            # across grids that do not line up is meaningless.
            raise ValueError(f"{f} does not share the grid of "
                             f"{input_files[0]}.")
        n_vols.append(int(img.shape[3]) if len(img.shape) > 3 else 1)
    n_img = sum(n_vols)

    # Parse on a single voxel before loading anything, so a typo in the
    # formula does not cost the time it takes to read a long file list.
    _vol_calc([np.zeros((1, 1, 1))] * n_img, expression)

    if verbose:
        print(f"Expression: {expression}")
        print(f"Inputs:     {n_img} image{'' if n_img == 1 else 's'}")

    shape = ref.shape[:3]
    vols = []
    k = 1
    for f, img, nt in zip(input_files, imgs, n_vols):
        if verbose:
            print(f"  i{k}-i{k + nt - 1} {f} ({nt} volumes)" if nt > 1
                  else f"  i{k:<3d} {f}")
        data = img.get_fdata(dtype=np.float64).reshape(shape + (nt,), order="F")
        # The NIfTI reader behind the binary loads non-finite values as zero.
        data[~np.isfinite(data)] = 0.0
        vols.extend(data[..., t] for t in range(nt))
        k += nt
    del imgs

    result = _vol_calc(vols, expression)
    del vols

    out_dtype = np.dtype(dt)
    header = ref.header.copy()
    if out_dtype.kind == "f":
        data = result.astype(out_dtype)
    elif rescale:
        # nibabel fits float data into an integer type with slope/intercept
        data = np.nan_to_num(result, nan=0.0, posinf=0.0, neginf=0.0)
    else:
        info = np.iinfo(out_dtype)
        data = np.clip(np.rint(np.nan_to_num(result, nan=0.0)),
                       info.min, info.max).astype(out_dtype)
    header.set_data_dtype(out_dtype)

    if verbose:
        print(f"Output:     {output_file}")

    out = nib.Nifti1Image(data, ref.affine, header)
    out.set_data_dtype(out_dtype)
    nib.save(out, output_file)


def vol_local_stat(input_file, output_file=None, stat=0, dist=1, iters=1,
                   euclid=False, oriented=False, guide_file=None, **kwargs):
    """Mirror of ``CAT_VolLocalStat``.

    Parameters
    ----------
    input_file : str
        Input NIfTI file.
    output_file : str, optional
        Output path.  Defaults to ``<stat>_<basename>`` next to the input,
        matching the binary's naming convention.
    stat : int
        Statistic: 0=mean, 1=min, 2=max, 3=std, 7=median, 12=close,
        13=open (default 0).
    dist : int
        Search distance in voxels (default 1).  Ignored with ``oriented``,
        which uses a fixed 3x3x3 neighbourhood.
    iters : int
        Number of iterations (default 1).
    euclid : bool
        Euclidean instead of block distance (default False).  Ignored
        with ``oriented``.
    oriented : bool
        Run the median over a sheetness-oriented neighbourhood
        (``-oriented``; requires ``stat=7``).  An isotropic median
        penalizes boundary area and therefore removes thin structures
        whichever side of the label boundary they lie on; the oriented
        variant averages *along* a thin structure and never across it,
        and is identical to the isotropic median where no sheet is found.
    guide_file : str, optional
        Volume the orientation is estimated from (``-guide``).  Defaults
        to the input itself; pass the intensity image when filtering a
        label map.
    **kwargs
        Further sheetness parameters forwarded to
        :func:`cat_surf.vol_oriented_median` (``sigma_min``, ``sigma_max``,
        ``n_scales``, ``polarity``, ``strength``, ``verbose``).

    Notes
    -----
    Only ``oriented`` is routed through the in-memory API; the isotropic
    statistics have no array-level wrapper yet and raise
    :class:`NotImplementedError`.  Call the ``CAT_VolLocalStat`` binary
    for those.
    """
    import nibabel as nib
    _F_MEDIAN = 7
    if not oriented:
        raise NotImplementedError(
            "cat_surf.cli.vol_local_stat currently mirrors only the "
            "-oriented median; call the CAT_VolLocalStat binary for the "
            "isotropic statistics.")
    if stat != _F_MEDIAN:
        raise ValueError("oriented is only implemented for stat=7 (median)")

    img = nib.load(input_file)
    vol = img.get_fdata().astype(np.float32)
    vx = img.header.get_zooms()[:3]
    guide = None
    if guide_file is not None:
        guide = nib.load(guide_file).get_fdata().astype(np.float32)
    out = _vol_oriented_median(vol, guide=guide, voxelsize=vx, iters=iters,
                               **kwargs)
    if output_file is None:
        d = os.path.dirname(input_file) or "."
        b = os.path.basename(input_file)
        output_file = os.path.join(d, "orimedian_" + b)
    _save_volume_like(output_file, out, img, dtype=np.float32)


def vol_sheetness(input_file, output_file=None, **kwargs):
    """Mirror of ``CAT_VolSheetness``.

    Multi-scale Hessian sheetness (plate) filter.  Writes the response
    map; like the binary it does not write the sheet normals, because a
    3-vector per voxel needs a 4-D image that ``write_nifti_float`` does
    not produce.  Use :func:`cat_surf.vol_sheetness` with
    ``return_normal=True`` when the normals are needed in memory.

    Parameters
    ----------
    input_file : str
        Input NIfTI file, e.g. a bias-corrected T1.
    output_file : str, optional
        Output path.  Defaults to ``sheet_<basename>`` next to the input,
        matching the binary's naming convention.
    **kwargs
        Forwarded to :func:`cat_surf.vol_sheetness`: ``sigma_min``,
        ``sigma_max``, ``n_scales``, ``alpha``, ``beta``, ``c``,
        ``gain`` (the binary's ``-strength``), ``polarity``, ``verbose``.
    """
    import nibabel as nib
    img = nib.load(input_file)
    vol = img.get_fdata().astype(np.float32)
    vx = img.header.get_zooms()[:3]
    out = _vol_sheetness(vol, voxelsize=vx, **kwargs)
    if output_file is None:
        d = os.path.dirname(input_file) or "."
        b = os.path.basename(input_file)
        output_file = os.path.join(d, "sheet_" + b)
    _save_volume_like(output_file, out, img, dtype=np.float32)


def vol_realign(in_file, out=None, reffile=None, refvol=-1, mats=False,
                plots=False, rmsabs=False, rmsrel=False, levels=None,
                iterations=None, sat=None, iscale=None, verbose=False):
    """Mirror of ``CAT_VolRealign``, head-motion correction as mcflirt.

    Writes what the binary writes, named by appending to ``out`` as mcflirt
    does: the realigned series, and with ``mats``, ``plots``, ``rmsabs`` and
    ``rmsrel`` the files ``<out>.mat/MAT_%04d``, ``<out>.par``,
    ``<out>_abs.rms`` / ``<out>_abs_mean.rms`` and ``<out>_rel.rms`` /
    ``<out>_rel_mean.rms``.  fMRIPrep's head-motion workflow corresponds to
    ``vol_realign(bold, "bold_mcf.nii.gz", reffile=boldref, mats=True,
    plots=True, rmsabs=True, rmsrel=True)``.

    Parameters
    ----------
    in_file : str
        4-D NIfTI series (``-in``).
    out : str, optional
        Output base (``-out``); default ``<in_file>_mcf`` without the
        extension.  ``.nii.gz`` is appended for the image of a base without
        ``.nii``/``.nii.gz``.
    reffile : str, optional
        Separate 3-D reference (``-reffile``); the series is resampled into
        its grid.
    refvol : int
        Reference volume without ``reffile`` (``-refvol``); -1 is nt // 2.
    mats, plots, rmsabs, rmsrel : bool
        Write the matrices, parameters and RMS files.
    levels, iterations, sat, iscale : optional
        ``-levels``, ``-iter``, ``-sat`` and the inverse of ``-no-iscale``;
        ``None`` keeps the library defaults.
    verbose : bool

    Returns
    -------
    dict
        The result of :func:`cat_surf.vol_realign` without ``realigned``,
        plus ``out_file``, the path of the realigned series.
    """
    import nibabel as nib
    from cat_surf._bbreg import _realign_write, _realign_image_name

    img = nib.load(in_file)
    series = img.get_fdata(dtype=np.float32)
    ref = ref_img = None
    if reffile is not None:
        ref_img = nib.load(reffile)
        ref = ref_img.get_fdata(dtype=np.float32)
        if ref.ndim == 4:
            ref = ref[..., 0]
    res = _vol_realign(series, img.affine, ref=ref,
                       ref_affine=None if ref_img is None else ref_img.affine,
                       refvol=refvol, n_levels=levels, max_iter=iterations,
                       sat_k=sat, iscale=iscale, verbose=verbose)

    if out is None:
        out = in_file
        for ext in (".nii.gz", ".nii"):
            if out.endswith(ext):
                out = out[: -len(ext)]
                break
        out += "_mcf"
    out_file = _realign_image_name(out)

    like = ref_img if ref_img is not None else img
    hdr = like.header.copy()
    realigned = res.pop("realigned")
    tr = img.header.get_zooms()[3] if len(img.header.get_zooms()) > 3 else 1.0
    image = nib.Nifti1Image(realigned, like.affine, hdr)
    image.header.set_data_dtype(np.float32)
    image.header.set_zooms(tuple(like.header.get_zooms()[:3]) + (tr,))
    nib.save(image, out_file)

    _realign_write(out, res, mats, plots, rmsabs, rmsrel)
    res["out_file"] = out_file
    return res


def vol_shoot(gm_file, wm_file, template_files, y_file=None, iy_file=None,
              jac_file=None, regstr=None, nits=None, lowres=None,
              reg_scale=None, affine=None, lesion_file=None, reg_vx=None,
              hydro=True, hotspot=True, n_threads=None, verbose=False):
    """Mirror of ``CAT_VolShoot``, with SPM-format deformation output.

    *template_files* is either the ``Template_0`` path containing ``_0_``
    (the other four names are derived from it) or a sequence of five paths in
    coarse-to-fine order.  Deformation fields are written in SPM's 5-D layout
    ``(X, Y, Z, 1, 3)`` as world coordinates in millimetres.

    Parameters
    ----------
    gm_file, wm_file : str
        Input tissue-probability maps.
    template_files : str or sequence of str
        Five shooting templates, coarse to fine; each contains GM and WM as
        its first two volumes.
    y_file, iy_file, jac_file : str, optional
        Forward deformation, inverse deformation and Jacobian output paths.
        At least one must be given, as for the binary.
    regstr, nits, lowres, reg_scale, affine, lesion_file, reg_vx, hydro,
    hotspot, n_threads, verbose
        ``-regstr``, ``-nits``, ``-lowres``, ``-reg-scale``, ``-affine``,
        ``-lesion``, ``-reg-vx``, ``-no-hydro``, ``-no-hotspot``, ``-threads``
        and ``-verbose``.  ``affine`` is a 4x4 input-to-template world matrix
        or a text file containing it.  ``None`` uses the library defaults.

    Returns
    -------
    dict
        The in-memory result from :func:`cat_surf.vol_shoot`, with paths for
        any files written.
    """
    import nibabel as nib

    if not any((y_file, iy_file, jac_file)):
        raise ValueError("at least one of y_file, iy_file or jac_file is required")

    if isinstance(template_files, (str, os.PathLike)):
        first = os.fspath(template_files)
        marker = first.rfind("_0_")
        if marker < 0:
            raise ValueError("a single template path must contain '_0_'")
        template_files = [first[:marker + 1] + str(k) + first[marker + 2:]
                          for k in range(5)]
    else:
        template_files = list(template_files)
        if len(template_files) != 5:
            raise ValueError("template_files must contain five paths")

    gm_img, wm_img = nib.load(gm_file), nib.load(wm_file)
    gm = gm_img.get_fdata(dtype=np.float32)
    wm = wm_img.get_fdata(dtype=np.float32)
    template_imgs = [nib.load(path) for path in template_files]
    templates = [img.get_fdata(dtype=np.float32) for img in template_imgs]

    lesion = None
    if lesion_file is not None:
        lesion = nib.load(lesion_file).get_fdata(dtype=np.float32)
    if isinstance(affine, (str, os.PathLike)):
        affine = np.loadtxt(affine)

    res = _vol_shoot(
        gm, wm, templates, gm_img.affine, template_imgs[0].affine,
        affine=affine, reg_vx=reg_vx, lesion=lesion, regstr=regstr,
        nits=nits, lowres=lowres, reg_scale=reg_scale, hydro=hydro,
        hotspot=hotspot, n_threads=n_threads, verbose=verbose,
        inverse=iy_file is not None,
    )

    def write_deformation(path, field, grid_img, coord_affine):
        mm = np.einsum("ij,...j->...i", coord_affine[:3, :3], field)
        mm += coord_affine[:3, 3]
        image = nib.Nifti1Image(mm[..., np.newaxis, :], grid_img.affine,
                                grid_img.header.copy())
        image.header.set_data_dtype(np.float32)
        image.header.set_intent("vector")
        nib.save(image, path)

    if y_file is not None:
        write_deformation(y_file, res["y"], template_imgs[0], gm_img.affine)
        res["y_file"] = y_file
    if iy_file is not None:
        write_deformation(iy_file, res["iy"], gm_img, template_imgs[0].affine)
        res["iy_file"] = iy_file
    if jac_file is not None:
        _save_volume_like(jac_file, res["jac"], template_imgs[0], dtype=np.float32)
        res["jac_file"] = jac_file
    return res


def vol_unified_seg(image_file, template_files, prob_file=None, label_file=None,
                    pve_file=None, corrected_file=None, bias_file=None,
                    y_file=None, iy_file=None, jac_file=None, params_file=None,
                    sanlm=None, sanlm_strength=None, rician=None, noise=None,
                    noise_seed=None, ngaus=None, samp=None, bias_model=None,
                    biasfwhm=None, biasreg=None, bias_levels=None,
                    wp_reg=None, tol=None,
                    affreg=None, affine=None, affine_mode=None, mask_file=None,
                    affine_weight=None, tpl_first=None, tpl_affine=None,
                    shoot_classes=None,
                    est_noise=None, box=None, ornlm=None, ornlm_strength=None,
                    est_filtered=None, skullstripped=None,
                    mrf=None, cleanup=None, pve=None, pve_gm_tol=None,
                    pve_gm_vote=None, pve_mrf=None,
                    pve_head=None, regstr=None, reg_scale=None,
                    step_control=None, lowres=None,
                    nits=None, deform=None, deform_template_files=None,
                    deform_regstr=None, deform_reg_scale=None, resegment=None,
                    n_threads=None, verbose=0):
    """Mirror of ``CAT_VolUnifiedSeg``.

    Unified segmentation of an image into the six classes of a shooting
    template series (GM, WM, CSF, bone, soft tissue, air), with the templates
    deformed onto the image by geodesic shooting.

    *template_files* is either the ``Template_0`` path containing ``_0_``
    (the other four names are derived from it) or a sequence of five paths in
    coarse-to-fine order.

    Parameters
    ----------
    image_file : str
        The image.
    template_files : str or sequence of str
        Five shooting templates of six classes each.
    prob_file, label_file, pve_file, corrected_file, bias_file, y_file,
    iy_file, jac_file, params_file : str, optional
        ``-prob`` (the six class maps, 4-D), ``-label`` (label map with
        partial volumes), ``-pve`` (fractions of the six classes, 4-D),
        ``-corrected``, ``-bias``, ``-y``, ``-iy``, ``-jac`` and ``-params``
        (JSON).  At least one must be given, as for the binary.
    sanlm, sanlm_strength, rician, noise, noise_seed, ngaus, samp, bias_model,
    biasfwhm, biasreg, bias_levels, wp_reg, tol, affreg, affine, affine_mode,
    mask_file,
    affine_weight, tpl_first, tpl_affine, shoot_classes, est_noise, box,
    ornlm, ornlm_strength, est_filtered, skullstripped, mrf, cleanup, pve,
    pve_gm_tol, pve_gm_vote, pve_mrf, pve_head, regstr, reg_scale,
    step_control, lowres, nits, n_threads, verbose
        ``-sanlm``, ``-sanlm-strength``, ``-rician``, ``-noise``,
        ``-noise-seed``, ``-ngaus``, ``-samp``, ``-bias-model``, ``-biasfwhm``,
        ``-biasreg``, ``-bias-levels``, ``-wp-reg``, ``-tol``, ``-affreg``,
        ``-affine`` (a 4x4 matrix or a text file with it; ``affine_mode``
        ``"refine"`` and ``"fixed"`` are ``-affine-refine`` and
        ``-affine-fixed``), ``-mask``, ``-affine-weight``, ``-tpl-first``,
        ``-tpl-affine``, ``-shoot-classes``, ``-est-noise``, ``-box``,
        ``-no-ornlm``
        (``ornlm=False``; the filter is on by default), ``-ornlm-strength``,
        ``-no-est-filtered`` (``est_filtered=False``; estimating from the
        filtered image is the default), ``-skullstripped``, ``-mrf``,
        ``-cleanup``, ``-no-pve`` (``pve=False``), ``-pve-gm-tol``,
        ``-pve-gm-vote``, ``-pve-mrf``,
        ``-pve-head`` (``pve_head=True``), ``-regstr``, ``-reg-scale``,
        ``-step-control`` (``step_control=False``: ``-step-control 0``),
        ``-lowres``, ``-nits``, ``-threads`` and ``-verbose`` (2: ``-debug``).
        ``None`` uses the library defaults.
    deform, deform_template_files, deform_regstr, deform_reg_scale, resegment
        ``-deform``, ``-deform-template`` (a ``Template_0`` path with ``_0_``
        or five paths), ``-deform-regstr``, ``-deform-reg-scale`` and
        ``-resegment``.  As for the binary, without
        ``deform_template_files`` the ``Template_*_GS`` series beside a
        ``Template_*_GS_6class`` series is used if it exists, otherwise the
        GM and WM of the six-class templates.

    Returns
    -------
    dict
        The in-memory result from :func:`cat_surf.vol_unified_seg`, with
        paths for any files written.
    """
    import json
    import nibabel as nib

    outputs = (prob_file, label_file, pve_file, corrected_file, bias_file,
               y_file, iy_file, jac_file, params_file)
    if not any(outputs):
        raise ValueError("at least one output file is required")

    if isinstance(template_files, (str, os.PathLike)):
        first = os.fspath(template_files)
        marker = first.rfind("_0_")
        if marker < 0:
            raise ValueError("a single template path must contain '_0_'")
        template_files = [first[:marker + 1] + str(k) + first[marker + 2:]
                          for k in range(5)]
    else:
        template_files = list(template_files)
        if len(template_files) != 5:
            raise ValueError("template_files must contain five paths")

    deform_templates = None
    deform_on = deform is None or bool(deform)
    if deform_on and (y_file or iy_file or jac_file or resegment):
        if deform_template_files is None:
            gs = os.fspath(template_files[0])
            if "_GS_6class" in gs:
                gs = gs.replace("_GS_6class", "_GS")
                if os.path.exists(gs):
                    deform_template_files = gs
        if deform_template_files is None:
            warnings.warn("no Template_*_GS beside the templates: the deformation "
                          "uses the GM and WM of the six-class series, which "
                          "deform less like CAT's (deform_template_files)")
        else:
            if isinstance(deform_template_files, (str, os.PathLike)):
                first = os.fspath(deform_template_files)
                marker = first.rfind("_0_")
                if marker < 0:
                    raise ValueError("a single deformation template path must contain '_0_'")
                deform_template_files = [first[:marker + 1] + str(k) + first[marker + 2:]
                                         for k in range(5)]
            elif len(deform_template_files) != 5:
                raise ValueError("deform_template_files must contain five paths")
            deform_templates = [nib.load(p).get_fdata(dtype=np.float32)
                                for p in deform_template_files]

    img = nib.load(image_file)
    src = img.get_fdata(dtype=np.float32)
    template_imgs = [nib.load(path) for path in template_files]
    templates = [t.get_fdata(dtype=np.float32) for t in template_imgs]
    mask = None
    if mask_file is not None:
        mask = nib.load(mask_file).get_fdata(dtype=np.float32)
        mask = (mask != 0) & np.isfinite(mask)
    if isinstance(affine, (str, os.PathLike)):
        affine = np.loadtxt(affine)

    res = _vol_unified_seg(
        src, templates, img.affine, template_imgs[0].affine, mask=mask,
        affine=affine, affine_mode=affine_mode, affreg=affreg, ngaus=ngaus,
        samp=samp, bias_model=bias_model, biasfwhm=biasfwhm, biasreg=biasreg,
        bias_levels=bias_levels,
        wp_reg=wp_reg, tol=tol, noise=noise, noise_seed=noise_seed,
        affine_weight=affine_weight, tpl_first=tpl_first, tpl_affine=tpl_affine,
        shoot_classes=shoot_classes, est_noise=est_noise, box=box, ornlm=ornlm, ornlm_strength=ornlm_strength,
        est_filtered=est_filtered, skullstripped=skullstripped,
        sanlm=sanlm, sanlm_strength=sanlm_strength, sanlm_rician=rician,
        mrf=mrf, cleanup=cleanup, pve=pve, pve_gm_tol=pve_gm_tol,
        pve_gm_vote=pve_gm_vote, pve_mrf=pve_mrf,
        pve_head=pve_head, regstr=regstr,
        reg_scale=reg_scale, step_control=step_control, lowres=lowres,
        nits=nits, deform=deform, deform_templates=deform_templates,
        deform_regstr=deform_regstr, deform_reg_scale=deform_reg_scale,
        resegment=resegment, n_threads=n_threads, verbose=verbose,
        prob=prob_file is not None, label=label_file is not None,
        fractions=pve_file is not None, corrected=corrected_file is not None,
        bias=bias_file is not None,
        deformation=y_file is not None or jac_file is not None,
        inverse=iy_file is not None,
    )

    def write_bytes(path, data):
        header = img.header.copy()
        header.set_data_dtype(np.uint8)
        image = nib.Nifti1Image(data, img.affine, header)
        image.header.set_slope_inter(1.0 / 255.0, 0.0)
        nib.save(image, path)

    def write_deformation(path, field, grid_img, coord_affine):
        mm = np.einsum("ij,...j->...i", coord_affine[:3, :3], field)
        mm += coord_affine[:3, 3]
        image = nib.Nifti1Image(mm[..., np.newaxis, :], grid_img.affine,
                                grid_img.header.copy())
        image.header.set_data_dtype(np.float32)
        image.header.set_intent("vector")
        nib.save(image, path)

    if prob_file is not None:
        write_bytes(prob_file, res["prob"])
        res["prob_file"] = prob_file
    if pve_file is not None:
        write_bytes(pve_file, res["fractions"])
        res["pve_file"] = pve_file
    for key, path in (("label", label_file), ("corrected", corrected_file),
                      ("bias", bias_file)):
        if path is not None:
            _save_volume_like(path, res[key], img, dtype=np.float32)
            res[key + "_file"] = path
    if y_file is not None:
        write_deformation(y_file, res["y"], template_imgs[0], img.affine)
        res["y_file"] = y_file
    if iy_file is not None:
        write_deformation(iy_file, res["iy"], img, template_imgs[0].affine)
        res["iy_file"] = iy_file
    if jac_file is not None:
        _save_volume_like(jac_file, res["jac"], template_imgs[0], dtype=np.float32)
        res["jac_file"] = jac_file
    if params_file is not None:
        params = dict(res["params"], image=os.fspath(image_file),
                      template=os.fspath(template_files[0]))
        params["affine"] = np.asarray(params["affine"]).tolist()
        if params["bias_coef"] is not None:
            coef = np.asarray(params["bias_coef"])
            params["bias_dims"] = list(coef.shape)
            params["bias_coef"] = coef.ravel(order="F").tolist()
        with open(params_file, "w") as fp:
            json.dump(params, fp, indent=2)
        res["params_file"] = params_file
    return res


# ---------------------------------------------------------------------------
# CAT_VolLas and CAT_VolPartition
#
# These two read and write through libCAT's own NIfTI reader and writer
# (cat_surf._vol._nifti_read_float) instead of nibabel, so that the files
# are those of the binaries: voxels as the reader returns them (scaled in
# single precision, non-finite values as 0) and the header as the writer
# leaves it.  They need no nibabel.
# ---------------------------------------------------------------------------

def _check_outputs(*paths):
    """Every output of a mirror before the work, as the binaries check
    theirs: a missing folder or a name libCAT cannot write stops it here."""
    for path in paths:
        if path is not None:
            _nifti_check_output(path)


def _first_volume(data, path):
    """The first volume of a file, with a warning if it holds more."""
    if data.shape[3] > 1:
        warnings.warn(f"{path} holds {data.shape[3]} volumes; the first one "
                      "is used.", stacklevel=3)
    return data[..., 0]


def _require_grid(hdr, other, image_file, path):
    """Raise unless ``other`` lies on the grid of the image: the same
    voxels, not only as many (``CAT_SegmentIOSameGrid()``)."""
    differ = hdr.same_grid(other)
    if differ == 1:
        raise ValueError(f"{image_file} and {path} differ in their "
                         "dimensions.")
    if differ:
        raise ValueError(f"{image_file} and {path} have the same dimensions "
                         "but lie on different grids (orientation or "
                         "position).")


def _read_positions(iy_file, hdr, image_file):
    """An inverse deformation as the binaries read it: (X, Y, Z, 3), on the
    grid of the image with header ``hdr``."""
    iy, ihdr = _nifti_read_float(iy_file)
    differ = hdr.same_grid(ihdr)
    if differ or iy.shape[3] != 3:
        detail = (": the dimensions agree, orientation or position do not"
                  if differ == 2 and iy.shape[3] == 3 else "")
        raise ValueError(f"{iy_file} must hold three volumes on the grid of "
                         f"{image_file}{detail}.")
    # the reader returns NaN as 0, so a voxel without a position, which the
    # file holds as NaN, reads as the origin of the template
    lost = (iy[..., 0] == 0) & (iy[..., 1] == 0) & (iy[..., 2] == 0)
    iy[lost] = np.nan
    return iy


def _read_labels(path, dtype):
    """An atlas as the binaries make labels of it: rounded, and 0 for what
    does not fit the type."""
    a, hdr = _nifti_read_float(path)
    a = a[..., 0]
    top = np.float32(np.iinfo(dtype).max + 0.5)
    lab = np.where((a > 0) & (a < top), np.floor(a + np.float32(0.5)), 0)
    return lab.astype(dtype), hdr


def vol_las(t1_file, label_file, las_file=None, global_file=None,
            fields_file=None, samples_file=None, strength=None, fwhm_wm=None,
            fwhm_gm=None, fwhm_csf=None, support=None, res=None, peaks=None,
            pure=None, grad_wm=None, grad_gm=None, div_pct=None,
            subcortical=None, sub_max=None, grad_hom=None, hold_peaks=None,
            atlas_file=None,
            iy_file=None, simple=False, prob_file=None, lasstr=None,
            verbose=False):
    """Mirror of ``CAT_VolLas``.

    Local adaptive segmentation: local intensity normalisation of a
    T1-weighted image from a label map, such as ``-corrected`` and ``-label``
    of ``CAT_VolUnifiedSeg``, onto the scale background 0, CSF 1/3, GM 2/3,
    WM 1.  The files are those the binary writes, voxels and header.

    Parameters
    ----------
    t1_file, label_file : str
        The bias-corrected image and the label map (0 background, 1 CSF,
        2 GM, 3 WM with partial volumes) on its grid.
    las_file, global_file, fields_file, samples_file : str, optional
        ``-las`` (the locally normalised image), ``-global`` (the image
        divided by the relative white matter level, mapped through the global
        peaks), ``-fields`` (the local levels of CSF, GM and WM, 3 volumes)
        and ``-samples`` (the voxels the levels were estimated from, uint8).
        At least one must be given, as for the binary.
    strength, fwhm_wm, fwhm_gm, fwhm_csf, support, res, peaks, pure, grad_wm,
    grad_gm, div_pct, subcortical, sub_max, grad_hom, hold_peaks
        ``-strength``, ``-fwhm-wm``, ``-fwhm-gm``, ``-fwhm-csf``,
        ``-support``, ``-res``, ``-peaks`` (three values: CSF, GM, WM),
        ``-pure``, ``-grad-wm``, ``-grad-gm``, ``-div-pct``, ``-subcortical``,
        ``-sub-max``, ``-grad-hom`` and ``-hold-peaks``.  ``None`` uses the library defaults
        (:func:`cat_surf.vol_las_defaults`).
    atlas_file, iy_file : str, optional
        ``-atlas`` (CAT's atlas of major structures in template space,
        ``cat.nii``) and ``-iy`` (the inverse deformation of
        ``CAT_VolUnifiedSeg`` on the grid of the image), for
        ``subcortical=1``.  They belong together.
    simple : bool
        ``-simple``: the simplified LAS of CAT12
        (:func:`cat_surf.vol_las_simple`) instead; it writes ``las_file`` and
        ``fields_file`` only, and of the options above only ``peaks``
        applies.
    prob_file : str, optional
        ``-prob``, with ``simple``: the classes GM, WM and CSF as the first
        three volumes of a file, as probabilities of 0..1 or classes of
        0..255.  Without it the classes are the rounded label map.
    lasstr : float, optional
        ``-lasstr``, with ``simple``.
    verbose : bool
        ``-verbose``.

    Returns
    -------
    dict or None
        ``info`` of :func:`cat_surf.vol_las`; ``None`` with ``simple``.
    """
    if (las_file is None and global_file is None and fields_file is None
            and samples_file is None):
        raise ValueError("No output requested (las_file, global_file, "
                         "fields_file or samples_file).")
    if prob_file is not None and not simple:
        raise ValueError("prob_file is read with simple only.")
    if simple and (global_file is not None or samples_file is not None or
                   atlas_file is not None or iy_file is not None):
        raise ValueError("simple writes las_file and fields_file only and "
                         "uses no atlas.")
    opts = dict(peaks=peaks, strength=strength, fwhm_wm=fwhm_wm,
                fwhm_gm=fwhm_gm, fwhm_csf=fwhm_csf, res=res, pure=pure,
                grad_wm=grad_wm, grad_gm=grad_gm, div_pct=div_pct,
                support=support, subcortical=subcortical, sub_max=sub_max,
                grad_hom=grad_hom, hold_peaks=hold_peaks)
    # like the binary, every option is checked in either mode
    o = _las_options(lasstr=lasstr, **opts)
    if o["subcortical"] == 1 and (atlas_file is None or iy_file is None):
        raise ValueError("subcortical 1 needs atlas_file and iy_file.")
    if (atlas_file is None) != (iy_file is None):
        raise ValueError("atlas_file and iy_file belong together.")

    _check_outputs(las_file, global_file, fields_file, samples_file)

    src, hdr = _nifti_read_float(t1_file)
    src = _first_volume(src, t1_file)
    label, lhdr = _nifti_read_float(label_file)
    _require_grid(hdr, lhdr, t1_file, label_file)
    label = label[..., 0]
    vx = hdr.voxelsize
    hdr.derived()   # it is the header of the outputs from here on

    atlas = None
    if atlas_file is not None:
        a8, ahdr = _read_labels(atlas_file, np.uint8)
        iy = _read_positions(iy_file, hdr, t1_file)
        atlas = _vol_las_atlas_to_image(a8, iy, ahdr.world2vox)
        del iy

    info = None
    if simple:
        cls = []
        if prob_file is not None:
            p, phdr = _nifti_read_float(prob_file)
            _require_grid(hdr, phdr, t1_file, prob_file)
            if p.shape[3] < 3:
                raise ValueError(f"{prob_file} must hold at least 3 volumes.")
            # probabilities of 0..1 or classes of 0..255
            scale = 1.0 if p[..., :3].max() > 1.5 else 255.0
            for k in range(3):
                v = scale * p[..., k].astype(np.float64)
                cls.append(np.where(v > 0.0,
                                    np.where(v < 255.0, np.floor(v + 0.5), 255.0),
                                    0.0).astype(np.uint8))
            del p
        else:
            lab = np.floor(label.astype(np.float64) + 0.5)
            for hit in (lab == 2.0, lab >= 3.0, lab == 1.0):
                cls.append(np.where(hit, 255, 0).astype(np.uint8))
        res = _vol_las_simple(src, cls[0], cls[1], cls[2], peaks=o["peaks"],
                              lasstr=o["lasstr"], las=las_file is not None,
                              fields=fields_file is not None)
        if verbose:
            print(f"LAS: simplified LAS of CAT12 (LASstr {o['lasstr']:g})")
    else:
        res = _vol_las(src, label, vx, atlas=atlas, las=las_file is not None,
                       global_=global_file is not None,
                       fields=fields_file is not None,
                       samples=samples_file is not None, verbose=verbose,
                       **opts)
        info = res["info"]

    # in the order of the binary, through the one header of the image
    if las_file is not None:
        hdr.write(las_file, res["las"])
    if global_file is not None:
        hdr.write(global_file, res["global"])
    if fields_file is not None:
        hdr.write(fields_file, res["fields"])
    if samples_file is not None:
        hdr.write(samples_file, res["samples"], datatype="uint8")
    return info


def vol_partition(label_file, atlas_file, lh_file=None, rh_file=None,
                  parts_file=None, iy_file=None, guard_file=None,
                  fill_reach=None, ventricle_reach=None, vox=None,
                  border=None, verbose=False):
    """Mirror of ``CAT_VolPartition``.

    Splits a label map, such as ``-label`` of ``CAT_VolUnifiedSeg``, into the
    two cerebral hemispheres for surface extraction, as T1Prep does: deep
    nuclei and lateral ventricles become white matter; cerebellum, brainstem
    and the other hemisphere CSF.  The files are those the binary writes,
    voxels and header.

    Parameters
    ----------
    label_file : str
        The label map: 0 background, 1 CSF, 2 GM, 3 WM with partial volumes.
    atlas_file : str
        An atlas with the numbering of FreeSurfer's aseg (T1Prep's
        ``IBSR.nii.gz``): on the grid of the label map, or with ``iy_file``
        in template space.
    lh_file, rh_file, parts_file : str, optional
        ``-lh`` and ``-rh`` (the hemisphere maps, float32) and ``-parts``
        (what was done where, uint8; :data:`cat_surf.PARTITION_PARTS`).  At
        least one must be given, as for the binary.
    iy_file : str, optional
        ``-iy``: the inverse deformation of ``CAT_VolUnifiedSeg`` on the grid
        of the label map (3 volumes).  The atlases are then in template
        space.
    guard_file : str, optional
        ``-guard``: the Neuromorphometrics atlas, which locates the grey
        matter no fill may enter.
    fill_reach, ventricle_reach : float, optional
        ``-fill-reach`` and ``-ventricle-reach`` in mm.  ``None`` uses the
        library defaults (:func:`cat_surf.vol_partition_defaults`).
    vox : float, optional
        ``-vox``: write the hemisphere maps on isotropic voxels of this size
        in mm, cropped to the hemisphere (the surface tools work on 0.5).
        ``None`` or 0: on the grid of the label map.
    border : float, optional
        ``-border``, with ``vox``: the margin in mm kept around the
        hemisphere.
    verbose : bool
        ``-verbose``.

    Returns
    -------
    dict
        ``info`` of :func:`cat_surf.vol_partition`.
    """
    if lh_file is None and rh_file is None and parts_file is None:
        raise ValueError("No output requested (lh_file, rh_file or "
                         "parts_file).")
    for value in (fill_reach, ventricle_reach):
        if value is not None and not (np.isfinite(value) and value >= 0.0):
            raise ValueError("fill_reach and ventricle_reach must be >= 0.")
    vox = 0.0 if vox is None else float(vox)
    if border is None:
        border = _vol_partition_defaults()["border"]
    border = float(border)
    if not (np.isfinite(vox) and vox >= 0.0 and np.isfinite(border)
            and border >= 0.0):
        raise ValueError("vox and border must be >= 0.")

    _check_outputs(lh_file, rh_file, parts_file)

    label, hdr = _nifti_read_float(label_file)
    label = _first_volume(label, label_file)
    vx = hdr.voxelsize
    hdr.derived()   # it is the header of the outputs from here on
    iy = None
    if iy_file is not None:
        iy = _read_positions(iy_file, hdr, label_file)

    def on_label_grid(path):
        a16, ahdr = _read_labels(path, np.uint16)
        if iy is not None:
            return _vol_partition_atlas_to_image(a16, iy, ahdr.world2vox)
        # the same lattice, not only as many voxels
        differ = hdr.same_grid(ahdr)
        if differ:
            detail = (" (same dimensions, other orientation or position)"
                      if differ == 2 else "")
            raise ValueError(f"{path} does not lie on the grid of the label "
                             f"map{detail}; give iy_file for an atlas in "
                             "template space.")
        return a16

    roles = _vol_partition_roles_aseg(on_label_grid(atlas_file))
    if guard_file is not None:
        roles = _vol_partition_roles_nmm(on_label_grid(guard_file), roles)
    iy = None

    res = _vol_partition(label, roles, vx, fill_reach=fill_reach,
                         ventricle_reach=ventricle_reach,
                         lh=lh_file is not None, rh=rh_file is not None,
                         parts=parts_file is not None, verbose=verbose)

    for key, path in (("lh", lh_file), ("rh", rh_file)):
        if path is None:
            continue
        if vox > 0.0:
            out, lattice = _vol_partition_resample(res[key], vx, vox, border)
            hdr.write_lattice(path, out, lattice, vox)
        else:
            hdr.write(path, res[key])
    if parts_file is not None:
        hdr.write(parts_file, res["parts"], datatype="uint8")
    return res["info"]


def surf_resample_multi(units, output_file, fwhm=0.0, areal=False):
    """Mirror of ``CAT_SurfResampleMulti``.

    Resample and optionally smooth multiple surface units, concatenate
    them, and write the combined mesh (and values) to a single output
    GIfTI — matching the legacy ``-out`` flag of the C tool.

    Parameters
    ----------
    units : list of dict
        Each dict has:

        ``surf`` : str
            Source surface file path.
        ``src_sphere`` : str
            Source sphere file path (matches ``surf`` topology).
        ``trg_sphere`` : str
            Target sphere file path.
        ``vals`` : str or None, optional
            Per-vertex values file on the source sphere.
        ``mask`` : str or None, optional
            Binary mask file on the *target* sphere.
        ``fwhm`` : float, optional
            Per-unit smoothing FWHM in mm.  Overrides global *fwhm*.

    output_file : str
        Combined output file (``.gii`` or ``.dat``).  When at least one
        unit provides ``vals``, the per-vertex values are embedded in
        the same file as the mesh, mirroring ``CAT_SurfResampleMulti``.
        For ``.dat``, libCAT writes the GIfTI header to ``<base>.gii``
        and the external binary payload (coords + faces + values) to
        ``<base>.dat``.
    fwhm : float
        Global default smoothing FWHM for units without ``fwhm``.
    areal : bool
        Use areal (sum-preserving) interpolation.
    """
    loaded_units = []
    for u in units:
        sv, sf = read_surface(u["surf"])
        ssv, ssf = read_surface(u["src_sphere"])
        tsv, tsf = read_surface(u["trg_sphere"])
        vals = read_values(u["vals"]) if u.get("vals") else None
        mask = read_values(u["mask"]) if u.get("mask") else None
        loaded_units.append({
            "surf":       (sv, sf),
            "src_sphere": (ssv, ssf),
            "trg_sphere": (tsv, tsf),
            "vals":       vals,
            "mask":       mask,
            "fwhm":       u.get("fwhm", None),
        })

    cat_v, cat_f, cat_vals = _resample_multi(loaded_units, fwhm=fwhm, areal=areal)
    write_surface(output_file, cat_v, cat_f, values=cat_vals)


def surf_sulcus_depth(surface_file, sphere_file, output_values_file,
                      sqrt_transform=False):
    """Mirror of ``CAT_SurfSulcusDepth``.

    Compute sulcus depth as the Euclidean distance between each vertex on
    the central surface and the convex hull, writing per-vertex values to
    disk.

    Parameters
    ----------
    surface_file : str
        Central surface file.
    sphere_file : str or None
        Not used: the convex hull needs no sphere.  Kept so that calls in
        the older form of the binary (surface, sphere, output) still work;
        the file is not read and may be None.
    output_values_file : str
        Output per-vertex values file.
    sqrt_transform : bool
        Apply sqrt transform for a more normal distribution (default False).
    """
    v, f = read_surface(surface_file)
    depth = _sulcus_depth(v, f)
    if sqrt_transform:
        depth = np.sqrt(depth)
    write_values(output_values_file, depth)


def surf_ratio(surface_file, output_values_file,
               radius=20.0, normalize=True):
    """Mirror of ``CAT_SurfRatio``.

    Compute normalized surface ratio (local gyrification) at each vertex
    and write per-vertex values to disk.

    Parameters
    ----------
    surface_file : str
        Input surface file.
    output_values_file : str
        Output per-vertex values file.
    radius : float
        Neighbourhood radius in mm (default 20.0).  Negative values
        trigger automatic radius estimation.
    normalize : bool
        Normalize for surface area (default True).
    """
    v, f = read_surface(surface_file)
    ratio = _surf_ratio(v, f, radius=radius, normalize=normalize)
    write_values(output_values_file, ratio)


def surf_fractal_dimension(surface_file, sphere_file, output_values_file,
                           n_triangles=327680, use_sph=True,
                           maxiters=30, smooth=False, verbose=False):
    """Mirror of ``CAT_SurfFractalDimension``.

    Compute local and global fractal dimension of a cortical surface,
    writing per-vertex local FD values to disk and printing the global FD.

    Parameters
    ----------
    surface_file : str
        Input surface file.
    sphere_file : str
        Spherical parameterization of the surface.
    output_values_file : str
        Output per-vertex FD values file.
    n_triangles : int
        Resampled triangle count for the SPH method (default 327680).
    use_sph : bool
        Use spherical-harmonic bandwidth method (default True).
    maxiters : int
        Scale iterations for the non-SPH method (default 30).
    smooth : bool
        Must stay False: local FD values are not smoothed here (smooth them
        when resampling; ``-nosmooth`` of the CLI has no effect any more).
    verbose : bool
        Print progress (default False).

    Returns
    -------
    float
        Global fractal dimension.
    """
    v, f = read_surface(surface_file)
    sv, sf = read_surface(sphere_file)
    local_fd, global_fd = _surf_fractal_dimension(
        v, f, sv, sf,
        n_triangles=n_triangles, use_sph=use_sph,
        maxiters=maxiters, smooth=smooth, verbose=verbose)
    write_values(output_values_file, local_fd)
    print(f"global FD: {global_fd:.6f}")
    return global_fd


def surf2roi_multi(units, output_json_file):
    """Mirror of ``CAT_Surf2ROIMulti``.

    Resample annotation labels onto target spheres and compute per-ROI
    means, writing the results as a JSON file.

    Parameters
    ----------
    units : list of dict
        Each dict has:

        ``src_sphere`` : str
            Source sphere file path (matches annotation vertex count).
        ``trg_sphere`` : str
            Target sphere file path.
        ``annot`` : str
            FreeSurfer ``.annot`` annotation file.
        ``vals`` : str
            Per-vertex values file on the *target* sphere.
        ``hemi`` : str, optional
            ``"lh"`` or ``"rh"``; guessed from file-name patterns when
            omitted.

    output_json_file : str
        Output JSON file path.  The JSON structure mirrors the binary::

            {
              "lh": [{"id": <int>, "name": "<str>", "mean": <float>, "n": <int>}, ...],
              "rh": [...],
              "unknown": [...]
            }
    """
    import json
    roi_stats = _surf2roi_multi(units)
    with open(output_json_file, "w") as fp:
        json.dump(roi_stats, fp, indent=2)


__all__ = [
    # Surface tools
    "surf2pial_white",
    "surf2sphere",
    "surf_area",
    "surf_average",
    "surf_correct_thickness_folding",
    "surf_deform",
    "surf_distance",
    "surf_estimate",
    "surf_fractal_dimension",
    "surf_info",
    "surf_ratio",
    "surf_reduce",
    "surf_fix_self_intersect",
    "surf_resample",
    "surf_resample_annot",
    "surf_resample_multi",
    "surf_curvature",
    "surf_sulcus_depth",
    "surf_spherical_demon",
    "surf2roi_multi",
    # Volume tools
    "vol2surf",
    "vol_amap",
    "vol_marching_cubes",
    "vol_local_stat",
    "vol_sanlm",
    "vol_ornlm",
    "vol_sheetness",
    "vol_smooth",
    "vol_calc",
    "vol_thickness_pbt",
    "vol_shoot",
    "vol_unified_seg",
    "vol_las",
    "vol_partition",
]
