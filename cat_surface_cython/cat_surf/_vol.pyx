# cython: language_level=3, boundscheck=False, wraparound=False
"""
Python wrappers for libCAT volume-processing operations.

Functions that operate on 3-D volumes accept numpy arrays plus
shape/voxelsize metadata.  Functions that need full NIfTI header
information (e.g. marching cubes, vol2surf) accept a file path
and read the volume at the C level.
"""

import os

import numpy as np
cimport numpy as cnp
from libc.stdlib cimport malloc, free
from libc.stdio cimport fflush, stdout
from libc.string cimport memcpy, memset
from libc.float cimport FLT_MAX
from libc.math cimport fabs

from cat_surf._bic_types cimport (
    polygons_struct, object_struct, Object_types, POLYGONS,
    get_polygons_ptr, get_object_type, delete_object,
)
from cat_surf._nifti_types cimport (
    nifti_image, nifti_image_read, nifti_image_free,
    NIFTI_TYPE_FLOAT32, DT_FLOAT32, DT_UINT8,
)
from cat_surf._convert cimport PolygonsMesh, _wrap_object
from cat_surf._convert import polygons_to_arrays
from cat_surf._volume cimport VolumeHandle, open_volume

cimport cat_surf._cat_funcs as C

cnp.import_array()


# ===================================================================
# SA-NLM denoising  (mirrors CAT_VolSanlm)
# ===================================================================
def vol_sanlm(volume, bint is_rician=False, double strength=1.0):
    """
    Apply spatial-adaptive non-local means (SA-NLM) denoising.

    Mirrors ``CAT_VolSanlm``.

    Parameters
    ----------
    volume : array_like, 3-D, float32
        Input volume (Fortran order, as used by NIfTI).
    is_rician : bool
        Use Rician noise model (MRI magnitude images).
    strength : float
        Filter strength scale (default 1.0).  Values >1 increase
        smoothing; values <1 reduce it.

    Returns
    -------
    denoised : ndarray, 3-D, float32
        Denoised volume (same shape as input).
    """
    vol = np.asfortranarray(volume, dtype=np.float32)
    if vol.ndim != 3:
        raise ValueError("volume must be 3-D")

    cdef cnp.ndarray[cnp.float32_t, ndim=3] out = vol.copy(order='F')
    cdef int dims[3]
    dims[0] = out.shape[0]
    dims[1] = out.shape[1]
    dims[2] = out.shape[2]

    C.sanlm(<float *>out.data, 3, 1,
            1 if is_rician else 0, strength, dims)
    return out


# ===================================================================
# ORNLM denoising  (mirrors CAT_VolOrnlm)
# ===================================================================
def vol_ornlm_defaults():
    """
    Defaults of :func:`vol_ornlm` and :func:`vol_ornlm_adaptive`, as the C
    library sets them (``CAT_OrnlmOptionsInit``,
    ``CAT_OrnlmAdaptiveOptionsInit``).

    Returns
    -------
    dict
        ``sigma`` and ``normalize`` of the filter with a fixed ``h``;
        ``strength``, ``noise``, ``nsr_floor``, ``zero_step``, ``clip``,
        ``search`` and ``patch`` of the noise-adaptive one.
    """
    cdef C.CAT_OrnlmOptions o
    cdef C.CAT_OrnlmAdaptiveOptions a
    C.CAT_OrnlmOptionsInit(&o)
    C.CAT_OrnlmAdaptiveOptionsInit(&a)
    return {
        "sigma": o.sigma,
        "normalize": bool(o.normalize),
        "classic": bool(o.classic),
        "strength": a.strength,
        "noise": a.noise,
        "nsr_floor": a.nsr_floor,
        "zero_step": a.zero_step,
        "clip": a.clip,
        "search": a.v,
        "patch": a.f,
    }


def vol_ornlm(volume, double h, sigma=None, sigma_map=None, bint classic=False,
              bint normalize=True, nan_value=None, int search=3, int patch=1,
              int nthreads=0):
    """
    Optimized blockwise non-local means (ORNLM) filter with a fixed strength.

    The estimator of CAT12 (``CAT_Ornlm``): weights relative to the best
    patch, so that the filter still works at a small ``h``; the Rician estimate
    ``sqrt(min(m2 - 2 sigma^2, m1^2 - sigma^2))`` with a floor that creates no
    zeros; a result that does not depend on the number of threads.  Use
    :func:`vol_ornlm_adaptive` to let the noise of the image set the strength.

    Parameters
    ----------
    volume : array_like, 3-D
        Input volume; a single slice (``shape[2] == 1``) is filtered as an
        image.
    h : float
        Smoothing parameter, as a fraction of the image maximum (in image
        units with ``normalize=False``).  ``h <= 0`` returns the input.
    sigma : float, optional
        Noise SD of the Rician correction, in the units of ``h``.  The default
        of the library applies none (0); a negative value takes ``h``, which
        only fits an ``h`` that is the noise SD.  With ``classic`` the default
        is ``h``, as it always was.
    sigma_map : array_like, optional
        Noise SD per voxel, of the shape of ``volume``; replaces ``sigma``.
        Not with ``classic``.
    classic : bool
        The estimator of earlier versions (float weights that underflow at
        small ``h``, low intensities and NaN become 0).
    normalize : bool
        ``h``, ``sigma`` and ``sigma_map`` are fractions of the image maximum
        (default); ``False``: image units.
    nan_value : float, optional
        Value for voxels that are NaN in the input.  Default: they stay NaN
        (0 with ``classic``).
    search, patch : int
        Radius of the search volume and of the patch in voxels (3, 1).
    nthreads : int
        Threads; 0 for the default.  No effect on the result.

    Returns
    -------
    ndarray, 3-D, float32
    """
    vol = np.asfortranarray(volume, dtype=np.float32)
    if vol.ndim != 3:
        raise ValueError("volume must be 3-D")
    if search < 0 or patch < 0:
        raise ValueError("search and patch must not be negative")

    cdef cnp.ndarray[cnp.float32_t, ndim=3] out = vol.copy(order='F')
    cdef cnp.ndarray[cnp.float32_t, ndim=3] smap
    cdef C.CAT_OrnlmOptions o
    cdef int dims[3]
    cdef int rc
    dims[0] = out.shape[0]
    dims[1] = out.shape[1]
    dims[2] = out.shape[2]

    C.CAT_OrnlmOptionsInit(&o)
    o.classic = 1 if classic else 0
    o.normalize = 1 if normalize else 0
    o.nthreads = nthreads
    if sigma is not None:
        o.sigma = float(sigma)
    elif classic:
        o.sigma = -1.0
    if nan_value is not None:
        o.replace_nan = 1
        o.nan_value = float(nan_value)
    if sigma_map is not None:
        if classic:
            raise ValueError("sigma_map cannot be combined with classic")
        smap = np.asfortranarray(sigma_map, dtype=np.float32)
        if (smap.shape[0], smap.shape[1], smap.shape[2]) != (out.shape[0], out.shape[1], out.shape[2]):
            raise ValueError("sigma_map must have the shape of volume")
        o.sigma_map = <const float *>smap.data

    rc = C.CAT_Ornlm(<float *>out.data, dims, search, patch, <float>h, &o)
    if rc:
        raise ValueError("CAT_Ornlm refused its arguments")
    return out


def vol_ornlm_adaptive(volume, voxelsize=(1.0, 1.0, 1.0), strength=None,
                       noise=None, nsr_floor=None, clip=None, zero_step=None,
                       search=None, patch=None, int nthreads=0,
                       bint return_info=False):
    """
    ORNLM filter whose strength follows the noise of the image.

    The scheme of CAT12's ``cat_vol_ornlm`` (``CAT_OrnlmAdaptive``), which its
    CAT-SPM segmentation runs on the input: the image is divided by the local
    intensity of its homogeneous tissues, the noise SD is taken in the dominant
    one (white matter), and the filter runs with ``h = 2 * strength * NSR``
    and the Rician correction for the local noise.  Zeros and non-finite
    values are missing values and come back unchanged.

    Every keyword left at ``None`` keeps the default of the C library
    (:func:`vol_ornlm_defaults`).

    Parameters
    ----------
    volume : array_like, 3-D
    voxelsize : sequence of 3 floats
        Voxel size in mm.
    strength : float, optional
        0.5 makes ``h`` the noise SD; 0 only estimates the noise.
    noise : float, optional
        NSR (noise SD / intensity of the dominant tissue) to use instead of
        the estimate.
    nsr_floor : float, optional
        Noise the result keeps; an image with no more noise is not filtered.
    clip : float, optional
        The output is limited to the percentiles ``clip`` and ``100 - clip``
        of the input, also when nothing is filtered; 0 switches it off.
    zero_step : float, optional
        Value of a voxel the filter turns into 0 (for integer data: the
        scaling slope).
    search, patch : int, optional
        Radius of the search volume and of the patch in voxels.
    nthreads : int
        Threads; 0 for the default.  No effect on the result.
    return_info : bool
        Also return what was estimated.

    Returns
    -------
    ndarray, 3-D, float32
        The filtered volume; the input unchanged if the noise could not be
        estimated (``info["estimated"]`` is then ``False``).
    dict
        Only with ``return_info``: ``sigma`` (noise SD in image units),
        ``tissue``, ``nsr``, ``h``, ``blend``, ``nvox``, ``estimated``.
    """
    vol = np.asfortranarray(volume, dtype=np.float32)
    if vol.ndim != 3:
        raise ValueError("volume must be 3-D")
    if len(voxelsize) != 3:
        raise ValueError("voxelsize must have three values")

    cdef cnp.ndarray[cnp.float32_t, ndim=3] out = vol.copy(order='F')
    cdef C.CAT_OrnlmAdaptiveOptions o
    cdef C.CAT_OrnlmNoise est
    cdef int dims[3]
    cdef double vx[3]
    cdef int rc, i
    for i in range(3):
        dims[i] = out.shape[i]
        vx[i] = float(voxelsize[i])

    C.CAT_OrnlmAdaptiveOptionsInit(&o)
    o.nthreads = nthreads
    if strength is not None:
        o.strength = float(strength)
    if noise is not None:
        o.noise = float(noise)
    if nsr_floor is not None:
        o.nsr_floor = float(nsr_floor)
    if clip is not None:
        o.clip = float(clip)
    if zero_step is not None:
        o.zero_step = float(zero_step)
    if search is not None:
        o.v = int(search)
    if patch is not None:
        o.f = int(patch)

    rc = C.CAT_OrnlmAdaptive(<float *>out.data, dims, vx, &o, &est)
    if rc == 1:
        raise ValueError("CAT_OrnlmAdaptive refused its arguments")
    if not return_info:
        return out
    return out, {
        "sigma": est.sigma,
        "tissue": est.tissue,
        "nsr": est.nsr,
        "h": est.h,
        "blend": est.blend,
        "nvox": est.nvox,
        "estimated": rc == 0,
    }


# ===================================================================
# Blood-vessel correction
#
# The standalone CAT_VolBloodVesselCorrection tool was removed; this is
# still the correction CAT_VolThicknessPbt applies to its input PVE map
# (its -no-bvc switch turns it off), so the array API is kept for anyone
# who wants to inspect or apply it on its own.
# ===================================================================
def vol_blood_vessel_correction(volume, voxelsize=None):
    """
    Apply blood-vessel correction to a PVE label volume.

    Parameters
    ----------
    volume : array_like, 3-D, float32
        Input PVE label volume (Fortran order).
    voxelsize : array_like, shape (3,), float64, optional
        Voxel dimensions in mm.  Default ``[1, 1, 1]``.

    Returns
    -------
    corrected : ndarray, 3-D, float32
    """
    vol = np.asfortranarray(volume, dtype=np.float32)
    if vol.ndim != 3:
        raise ValueError("volume must be 3-D")

    cdef cnp.ndarray[cnp.float32_t, ndim=3] out = vol.copy(order='F')
    cdef int dims[3]
    dims[0] = out.shape[0]
    dims[1] = out.shape[1]
    dims[2] = out.shape[2]

    cdef double vx[3]
    if voxelsize is not None:
        vs = np.asarray(voxelsize, dtype=np.float64).ravel()
        vx[0] = vs[0]; vx[1] = vs[1]; vx[2] = vs[2]
    else:
        vx[0] = 1.0; vx[1] = 1.0; vx[2] = 1.0

    C.blood_vessel_correction_pve_float(<float *>out.data, dims, vx)
    return out


# ===================================================================
# Projection-based thickness (PBT)  (mirrors CAT_VolThicknessPbt)
# ===================================================================
# ===================================================================
# Hessian sheetness and the oriented median  (mirrors CAT_VolSheetness
# and CAT_VolLocalStat -oriented)
# ===================================================================
cdef _pack_normal(normal, int dims[3]):
    """Interleave an (X, Y, Z, 3) normal field into the layout libCAT reads.

    The C side indexes the field as ``normal[3*i + c]`` with ``i`` the
    Fortran-order voxel index, i.e. the component varies fastest.  Reading
    an (X, Y, Z, 3) array in Fortran order and reshaping to ``(nvox, 3)``
    puts voxel ``i`` on row ``i``; making that C-contiguous and ravelling
    gives exactly ``3*i + c``.
    """
    arr = np.asarray(normal, dtype=np.float32)
    if arr.ndim != 4 or arr.shape[3] != 3:
        raise ValueError("normal must have shape (X, Y, Z, 3)")
    if (arr.shape[0] != dims[0] or arr.shape[1] != dims[1]
            or arr.shape[2] != dims[2]):
        raise ValueError("normal shape must match volume shape")
    return np.ascontiguousarray(
        arr.reshape(-1, 3, order='F'), dtype=np.float32).ravel()


cdef _unpack_normal(normal_flat, int dims[3]):
    """Inverse of :func:`_pack_normal`: ``3*i + c`` back to (X, Y, Z, 3)."""
    return np.reshape(np.asarray(normal_flat).reshape(-1, 3),
                      (dims[0], dims[1], dims[2], 3), order='F')


def vol_sheetness(volume, voxelsize=None,
                  double sigma_min=0.3, double sigma_max=1.0,
                  int n_scales=3, double alpha=0.5, double beta=0.5,
                  double c=-1.0, double gain=1.0, int polarity=0,
                  double normalize=1.0, bint skeletonize=False,
                  bint signed_response=False,
                  bint return_normal=False, bint verbose=False):
    """
    Multi-scale Hessian sheetness (plate) filter.

    Mirrors ``CAT_VolSheetness``.  Defaults match
    ``CAT_SheetnessOptionsInit`` from the library.

    Isotropic regularizers -- a local median, a Potts MRF, total
    variation -- penalize boundary area.  A thin structure has an extreme
    area-to-volume ratio, so deleting it is always the cheaper labelling
    ("shrinking bias"), which is why one and the same median filter opens
    glued sulci in one place and closes cerebellar fissures in another.
    A sheetness filter escapes this by using a *shape* prior instead: from
    the Hessian eigenvalues ``|l1| <= |l2| <= |l3|`` a sheet has
    ``|l1| ~ |l2| ~ 0`` with ``|l3|`` large, a tube has ``|l2| ~ |l3|``
    large, and a blob has all three large.  It therefore keeps thin sheets
    and ignores blobs, and it shrinks nothing, because it makes no
    statement about boundary length.

    Parameters
    ----------
    volume : array_like, 3-D, float32
        Scalar volume, e.g. a bias-corrected T1.
    voxelsize : array_like, shape (3,), float64, optional
        Voxel dimensions in mm.  Default ``[1, 1, 1]``.
    sigma_min, sigma_max : float
        Smallest and largest Gaussian scale in mm (defaults 0.3 and 1.0).
        The range should bracket the structures being looked for: a sulcal
        CSF sheet or a gyral WM blade that survives at all is one to three
        voxels thick at 0.5 mm.  Larger scales start responding to the
        cortical ribbon itself.
    n_scales : int
        Number of log-spaced scales in the range (default 3).
    alpha : float
        Plate-vs-tube sensitivity (default 0.5).
    beta : float
        Blob-vs-plate sensitivity (default 0.5).
    c : float
        Structure-vs-noise sensitivity.  Negative (default) selects the
        automatic estimate, which makes the filter independent of the
        intensity units of the input.  That estimate is half the largest
        Hessian norm in the volume, so on a whole head it is set by the
        scalp/air step and the cortical response collapses towards zero;
        lowering it is the principled way to bring the response back up.
    gain : float
        Overall gain on the response (default 1.0).  The blunt alternative
        to ``c`` when the intensity units are unknown: the map is
        multiplied by this and clamped to ``[0, 1]``.  Values above 1
        amplify a response too weak to reach the thresholds the consumers
        gate on -- notably the hard 0.5 of :func:`vol_oriented_median`,
        below which it is exactly the isotropic median.  Because the map
        is linear and fixes zero, a zero response stays zero at any gain,
        so the oriented operators remain exact no-ops where no sheet was
        found.
    polarity : int
        ``1`` accepts only bright sheets (ridges, e.g. gyral WM blades),
        ``-1`` only dark sheets (valleys, e.g. sulcal CSF), ``0`` either
        (default).  This guard is what stops a WM-blade detector from
        responding to sulci and vice versa.
    signed_response : bool
        Return the polarity as a sign (default False).  With ``polarity=0``
        the filter answers on both kinds of sheet but returns a magnitude,
        so a consumer cannot tell a sulcus from a gyral blade.  This makes
        a valley (dark sheet, a dip in a PPM) come out negative and a ridge
        (bright sheet, a white-matter blade) positive, in [-1, 1] — so the
        two move in opposite directions under a single operation.  Adding
        the map to an image lowers it along sulci and raises it along blades
        at once, which a global isovalue shift cannot do.  Do not hand a
        signed map to the oriented filters: they clamp to [0, 1].
    return_normal : bool
        Also return the unit sheet normals (default False).
    verbose : bool

    Returns
    -------
    sheetness : ndarray, 3-D, float32
        Response in [0, 1], the maximum over scales.
    normal : ndarray, 4-D, float32, shape (X, Y, Z, 3)
        Unit sheet normal at the winning scale.  Only when
        ``return_normal`` is True.

    References
    ----------
    Sato et al., Med Image Anal 2(2):143-168, 1998.
    Frangi et al., MICCAI 1998, LNCS 1496:130-137.
    Descoteaux et al., Med Image Anal 10(4):638-651, 2006.
    """
    vol = np.asfortranarray(volume, dtype=np.float32)
    if vol.ndim != 3:
        raise ValueError("volume must be 3-D")

    cdef int dims[3]
    dims[0] = vol.shape[0]
    dims[1] = vol.shape[1]
    dims[2] = vol.shape[2]

    cdef double vx[3]
    if voxelsize is not None:
        vs = np.asarray(voxelsize, dtype=np.float64).ravel()
        vx[0] = vs[0]; vx[1] = vs[1]; vx[2] = vs[2]
    else:
        vx[0] = 1.0; vx[1] = 1.0; vx[2] = 1.0

    cdef int nvox = dims[0] * dims[1] * dims[2]

    cdef cnp.ndarray[cnp.float32_t, ndim=3] src = vol
    cdef cnp.ndarray[cnp.float32_t, ndim=3] sheet = np.zeros_like(vol, order='F')
    cdef cnp.ndarray[cnp.float32_t, ndim=1] nrm
    cdef float *nrm_ptr = NULL

    if return_normal:
        nrm = np.zeros(3 * nvox, dtype=np.float32)
        nrm_ptr = <float *>nrm.data

    cdef C.CAT_SheetnessOpts opts
    C.CAT_SheetnessOptionsInit(&opts)
    opts.sigma_min = sigma_min
    opts.sigma_max = sigma_max
    opts.n_scales = n_scales
    opts.alpha = alpha
    opts.beta = beta
    opts.c = c
    opts.gain = gain
    opts.polarity = polarity
    opts.normalize = normalize
    opts.skeletonize = 1 if skeletonize else 0
    opts.signed_response = 1 if signed_response else 0
    opts.verbose = 1 if verbose else 0

    cdef int rc = C.CAT_VolSheetness(<const float *>src.data,
                                     <float *>sheet.data, nrm_ptr, NULL,
                                     dims, vx, &opts)
    if rc != 0:
        raise RuntimeError(f"CAT_VolSheetness returned error code {rc}")

    if return_normal:
        return sheet, _unpack_normal(nrm, dims)
    return sheet


cdef _sheet_field(volume, guide, sheetness, normal, voxelsize,
                  double sigma_min, double sigma_max, int n_scales,
                  int polarity, double strength, bint verbose):
    """Resolve the (sheetness, normal) pair the oriented filters need.

    Estimates the field from ``guide`` (or from the volume itself) unless
    both parts were supplied.  Passing the intensity image as ``guide`` is
    what makes these filters usable on a label map: a T1 still shows the
    dip through a tight sulcus long after the label map committed to pure
    grey matter.
    """
    if sheetness is None or normal is None:
        sheetness, normal = vol_sheetness(
            volume if guide is None else guide, voxelsize=voxelsize,
            sigma_min=sigma_min, sigma_max=sigma_max, n_scales=n_scales,
            polarity=polarity, return_normal=True, verbose=verbose)
    sheetness = np.asfortranarray(sheetness, dtype=np.float32)
    if strength != 1.0:
        # Same gain the C side applies, done here so that it also reaches a
        # precomputed field, which never passes through CAT_VolSheetness.
        sheetness = np.asfortranarray(
            np.clip(sheetness * strength, 0.0, 1.0), dtype=np.float32)
    return sheetness, normal


def vol_oriented_median(volume, guide=None, sheetness=None, normal=None,
                        voxelsize=None, int iters=1, double cutoff=0.0,
                        double sigma_min=0.3, double sigma_max=1.0,
                        int n_scales=3, int polarity=0,
                        double strength=1.0, bint verbose=False):
    """
    Median filter over a sheetness-oriented neighbourhood.

    Mirrors ``CAT_VolLocalStat -stat 7 -oriented``.

    Drop-in replacement for an isotropic 3x3x3 median that cannot close a
    thin sheet.  A neighbour at offset ``d`` is admitted only when
    ``s*(dhat.n)**2 < cutoff``, with ``s`` the local sheetness and ``n``
    the local sheet normal.  At ``s = 0`` every neighbour is admitted and
    the operator is bit-identical to the plain isotropic median, so
    behaviour away from thin structures does not change at all; at
    ``s = 1`` only offsets within 45 degrees of the sheet plane survive,
    so the filter averages *along* the sheet and never across it.

    Parameters
    ----------
    volume : array_like, 3-D, float32
        Volume to filter.
    guide : array_like, 3-D, float32, optional
        Volume the orientation is estimated from.  Defaults to ``volume``.
        Pass the intensity image when filtering a label map.
    sheetness : array_like, 3-D, float32, optional
        Precomputed sheetness; estimated from ``guide`` when omitted.
    normal : array_like, 4-D, float32, shape (X, Y, Z, 3), optional
        Precomputed unit sheet normals; estimated alongside ``sheetness``.
    voxelsize : array_like, shape (3,), float64, optional
        Voxel dimensions in mm.  Default ``[1, 1, 1]``.
    iters : int
        Number of successive passes (default 1).
    cutoff : float
        Admission cutoff (default 0, which selects 0.10).  The 9 offsets
        lying in the sheet plane are always admitted; the 6 face
        neighbours drop out at ``s = cutoff``, the 12 edge neighbours at
        ``2*cutoff`` and the 8 corners at ``3*cutoff``.  A one-voxel-thick
        sheet is preserved from ``s = 2*cutoff`` upwards, where the
        in-plane offsets first make up half the admitted set, so the
        cutoff should be about half the sheetness the data reaches.
    sigma_min, sigma_max, n_scales, polarity : see :func:`vol_sheetness`
    strength : float
        Overall gain on the sheetness before the filter uses it
        (default 1.0).  0 reproduces the isotropic median exactly.
        Values above 1 amplify a response too weak to matter: this filter
        admits every neighbour while the sheetness stays below ``cutoff``,
        and only preserves a one-voxel sheet from ``2*cutoff`` upwards.
        See ``gain`` in :func:`vol_sheetness`.
    verbose : bool

    Returns
    -------
    out : ndarray, 3-D, float32
        Filtered volume.
    """
    vol = np.asfortranarray(volume, dtype=np.float32)
    if vol.ndim != 3:
        raise ValueError("volume must be 3-D")

    cdef int dims[3]
    dims[0] = vol.shape[0]
    dims[1] = vol.shape[1]
    dims[2] = vol.shape[2]

    sheetness, normal = _sheet_field(vol, guide, sheetness, normal, voxelsize,
                                     sigma_min, sigma_max, n_scales, polarity,
                                     strength, verbose)

    cdef cnp.ndarray[cnp.float32_t, ndim=3] out = vol.copy(order='F')
    cdef cnp.ndarray[cnp.float32_t, ndim=3] sheet = sheetness
    cdef cnp.ndarray[cnp.float32_t, ndim=1] nrm = _pack_normal(normal, dims)

    cdef int rc = C.CAT_VolOrientedMedian(<float *>out.data,
                                          <const float *>sheet.data,
                                          <const float *>nrm.data,
                                          NULL, dims, cutoff, iters)
    if rc != 0:
        raise RuntimeError(f"CAT_VolOrientedMedian returned error code {rc}")
    return out


# ===================================================================
# ===================================================================
def vol_open_ppm_sulci(ppm, voxelsize=None, double isovalue=0.5,
                       sheetness=None, normal=None,
                       double sigma_min=0.3, double sigma_max=1.0,
                       int n_scales=3, double sheet_normalize=1.0,
                       bint sheet_skeleton=False,
                       double sheet_strength=1.0,
                       double thresh=0.1, double band=0.25,
                       double margin=0.05, double strength=1.0,
                       bint verbose=False):
    """
    Push buried sulcal valleys in a PPM below the isovalue.

    Mirrors the correction ``CAT_VolMarchingCubes -strength-sulci`` applies
    internally; defaults match ``CAT_PpmSulciOptionsInit``.

    A buried sulcus is a valley in the percentage position map whose floor
    never drops below the isovalue, so an isosurface at that value bridges
    the two banks.  No intensity image is needed, which matters because by
    the time the surface is extracted the T1 is gone: the PPM carries the
    geometry itself.  Crossing a sulcus it runs 1 (WM) -> 0.5 -> ~0 (pial)
    -> 0.5 -> 1, and crossing a gyral blade it runs 0 -> 0.5 -> ~1 -> 0.5
    -> 0, so a sulcus is a *valley* and a blade a *ridge*, and the polarity
    guard of the sheetness filter separates them exactly.

    Three conditions must hold together, and it is the conjunction that
    makes this safe rather than just another filter: the value lies in
    ``(isovalue, isovalue + band)`` so solid white matter is never touched;
    the dark-sheet response exceeds ``thresh``; and the value is a genuine
    local minimum *along the sheet normal*, which a gyral crown can never
    satisfy.  The correction only ever lowers a value.

    Parameters
    ----------
    ppm : array_like, 3-D, float32
        Percentage position map in [0, 1].
    voxelsize : array_like, shape (3,), float64, optional
        Voxel dimensions in mm.  Default ``[1, 1, 1]``.
    isovalue : float
        Threshold the surface will be extracted at (default 0.5).
    sheetness, normal : array_like, optional
        Precomputed dark-sheet field; estimated from ``ppm`` when omitted.
    sigma_min, sigma_max, n_scales : float, float, int
        Scale range of the sheetness filter; see :func:`vol_sheetness`.
    sheet_strength : float
        Gain on the sheetness response (default 1.0).  The filter's
        automatic noise scale is half the largest Hessian norm in the
        volume, so where a strong structure dominates it the raw response
        can fall below ``thresh`` and nothing happens.  Raise this when
        that is the case; ``verbose`` reports where the response landed.
    thresh : float
        Sheetness below this is ignored (default 0.1).
    band : float
        Only values in ``(isovalue, isovalue + band)`` are touched
        (default 0.25).
    margin : float
        How far below the isovalue an opened valley is pushed
        (default 0.05).
    strength : float
        Blend towards that target, in [0, 1] (default 1.0).  0 is an
        exact no-op.
    verbose : bool

    Returns
    -------
    out : ndarray, 3-D, float32
        Corrected PPM.
    """
    vol = np.asfortranarray(ppm, dtype=np.float32)
    if vol.ndim != 3:
        raise ValueError("ppm must be 3-D")

    cdef int dims[3]
    dims[0] = vol.shape[0]
    dims[1] = vol.shape[1]
    dims[2] = vol.shape[2]

    cdef double vx[3]
    if voxelsize is not None:
        vs = np.asarray(voxelsize, dtype=np.float64).ravel()
        vx[0] = vs[0]; vx[1] = vs[1]; vx[2] = vs[2]
    else:
        vx[0] = 1.0; vx[1] = 1.0; vx[2] = 1.0

    cdef cnp.ndarray[cnp.float32_t, ndim=3] out = vol.copy(order='F')
    cdef cnp.ndarray[cnp.float32_t, ndim=3] sheet_arr
    cdef cnp.ndarray[cnp.float32_t, ndim=1] normal_flat
    cdef const float *sheet_ptr = NULL
    cdef const float *normal_ptr = NULL

    if sheetness is not None and normal is not None:
        sheet_arr = np.asfortranarray(sheetness, dtype=np.float32)
        if (sheet_arr.shape[0] != dims[0] or sheet_arr.shape[1] != dims[1]
                or sheet_arr.shape[2] != dims[2]):
            raise ValueError("sheetness shape must match ppm shape")
        normal_flat = _pack_normal(normal, dims)
        sheet_ptr = <const float *>sheet_arr.data
        normal_ptr = <const float *>normal_flat.data

    cdef C.CAT_PpmSulciOpts opts
    C.CAT_PpmSulciOptionsInit(&opts)
    opts.sigma_min = sigma_min
    opts.sigma_max = sigma_max
    opts.n_scales = n_scales
    opts.sheet_normalize = sheet_normalize
    opts.sheet_skeleton = 1 if sheet_skeleton else 0
    opts.sheet_strength = sheet_strength
    opts.thresh = thresh
    opts.band = band
    opts.margin = margin
    opts.strength = strength
    opts.verbose = 1 if verbose else 0

    cdef int rc = C.CAT_VolOpenPpmSulci(<float *>out.data, sheet_ptr, normal_ptr,
                                        dims, vx, isovalue, &opts)
    if rc != 0:
        raise RuntimeError(f"CAT_VolOpenPpmSulci returned error code {rc}")
    return out


def vol_thickness_pbt(volume, voxelsize=None,
                      int n_avgs=-1, int n_median_filter=-1,
                      int median_subsample=-1, double range_val=-1.0,
                      double fill_thresh=-1.0,
                      correct_thickness=None,
                      double sulcal_width=-1.0,
                      bint pve_distance=False,
                      bint sulcal_barrier=False,
                      double barrier_q=-1.0, double barrier_tmin=-1.0,
                      double barrier_gmtfactor=-1.0, double barrier_gmtpct=-1.0, double barrier_ramp=-1.0, double barrier_local=-1.0,
                      double barrier_gmtmax=-1.0,
                      double barrier_gmtref=-1.0,
                      double barrier_dmin=-1.0,
                      double barrier_halfwidth=-1.0,
                      oriented_filter=None,
                      double oriented_strength=-1.0, double oriented_cutoff=-1.0,
                      bint fast=False, bint verbose=False):
    """
    Compute projection-based cortical thickness (PBT).

    Runs the PBT core of ``CAT_VolThicknessPbt``.  Every argument defaults
    to a sentinel meaning "not asked for", so the value actually used comes
    from ``CAT_PbtOptionsInit`` in the library -- the single source of
    truth.  ``correct_thickness`` takes ``None`` rather than a negative
    sentinel, because a negative correction is a legitimate value.

    Unlike the binary, this function does not apply the blood-vessel
    correction to ``volume`` first: callers that preprocess the label map
    themselves must not get it twice.  To reproduce the binary, pass the
    output of :func:`vol_blood_vessel_correction`, or use
    :func:`cat_surf.cli.vol_thickness_pbt`, which applies it by default.

    Parameters
    ----------
    volume : array_like, 3-D, float32
        Tissue-label volume (PVE-style).
    voxelsize : array_like, shape (3,), float64, optional
        Voxel dimensions in mm.  Default ``[1, 1, 1]``.
    n_avgs : int
        Number of averages for distance estimation (default 5).
    n_median_filter : int
        Iterations of weighted local median filtering of the PPM
        (default 0).  Set to 0 to disable.
    median_subsample : int
        Subsampling size for the median filter (default 2).
    range_val : float
        Range extension for Euclidean distance masking (default 0.45).
    fill_thresh : float
        Hole-fill threshold for the PPM (default 0.5).  Set to 0 to
        disable filling.
    correct_thickness : float
        Additive thickness correction in mm (default 0.25), compensating
        the systematic border shift of the segmentation.  Replaces the
        former ``correct_voxelsize``, which was given in voxels and so
        scaled with ``voxelsize``; to reproduce a previous call, pass
        ``correct_voxelsize * mean(voxelsize)``.
    sulcal_width : float
        Max distance from CSF boundary for sulcal PPM correction
        (default 5.0 mm).  Set to 0 to disable.
    pve_distance : bool
        EXPERIMENTAL, default False.  Correct the WM/CSF distance maps
        for partial volume: the distance transform measures to the
        nearest source voxel *centre*, and this uses that voxel's
        partial volume to measure to the tissue boundary instead.
        Mirrors the correction in CAT12's ``cat_vol_pbtsimpleCS4``.
        Shifts the thickness calibration, so ``correct_thickness``
        has to be re-derived when enabling it.
    sulcal_barrier : bool
        Stop the CSF distance at the sulcal medial surface (default
        False).  Where the classifier lost the CSF in a sulcus there is
        no boundary for the CSF distance to stop at, so the front from
        one bank runs through the fused grey matter into the other; the
        thickness follows it, the PPM never drops below the isovalue, and
        the buried sulcus is created there — in the distance map, long
        before marching cubes is asked to draw it.  The midline the front
        should have stopped at is recovered from geometry rather than
        intensity: it is where the fronts from the two banks collide, so
        no intensity image and no per-subject threshold are involved.
        Applied as a minimum, which makes it self-limiting — where CSF
        *was* segmented it is nearer than the midline and the result is
        identical to leaving this off, and the distance can only shrink,
        so an overestimated thickness can be fixed but a correct one can
        never be inflated.
    barrier_q : float
        Shock threshold of the medial set (default 0.0, which selects
        ``CAT_MEDIAL_SET_Q``).  Lower is stricter and gives a thinner
        midline; the result is flat over a wide band and then falls off,
        so the default sits in the middle of the flat region.
    barrier_gmtfactor : float
        Multiple of the reference thickness at which the gate sits (default
        1.5; <= 0 disables the gate).  The criterion in its natural form —
        a glued sulcus is *two* cortices back to back, so the threshold
        belongs at twice the typical thickness of the brain being
        processed rather than at a fixed millimetre value that is only
        right for the cortex it was tuned on.  The median is taken over
        ``dist_WM + dist_CSF`` in the GM band, which for a band of locally
        constant thickness is that thickness exactly, and a median is
        unmoved by the glued minority the gate exists to catch.  It is the
        *pre-projection* proxy though, running ~15% high against the
        reported GMT, so 2.0 here is nearer 2.3x the final thickness.
    barrier_gmtmax : float
        Absolute gate in mm, overriding the derived one (default 0.0 =
        derive it from ``barrier_gmtfactor``).  This is the gate that matters.
        A glued sulcus does not merely look thick, it looks like *two*
        cortices back to back — 5-6 mm where 2-3 mm is normal — so the
        implied thickness at the voxel, ``dist_WM + dist_CSF``, separates
        the two populations cleanly.  Gating on the CSF distance alone
        does not: plenty of ordinary voxels sit far from CSF simply by
        being near the white matter.  Measured on an ADNI subject, the
        gate takes the capped fraction of the cortex from 20.5% to 2.4%
        and the mean thickness from 1.81 mm back to 2.28 mm against an
        unbarriered 2.31 mm.
    barrier_gmtref : float
        Reference thickness the gate is a multiple of, in mm (default 0.0 =
        estimate it from this label map).  Pass a value from
        :func:`vol_pbt_barrier_reference` -- typically the mean over both
        hemispheres -- so that both are gated by the same criterion.  The
        estimate differs by up to 10% between the hemispheres of a subject,
        mostly because they contain different amounts of fused sulci.
        ``barrier_gmtfactor`` still applies; ``barrier_gmtmax`` overrides
        both.
    barrier_dmin : float
        Only bound a CSF distance already implausible for real cortex, in
        mm (default 2.0; 0 disables).  Bounding always shrinks the
        thickness, so without this the mean thickness of the brain becomes
        a readout of how often the barrier fired and moves with
        ``barrier_q``.
    barrier_tmin : float
        Ignore collisions closer than this to the WM boundary, in mm
        (default 0.5).  Stops the barrier carving into thin cortex from
        the inside.
    barrier_halfwidth : float
        Half the width the barrier stands for, in mm (default 0.0, which
        selects one voxel).  The distance transform measures to the
        nearest medial voxel centre while the grey matter ends at the
        surface of that set.  It does not move the 0.5 crossing — it
        trades against thickness accuracy only.
    oriented_filter : bool or None
        Replace the isotropic 3x3x3 median filters by sheetness-oriented
        ones (default None, which keeps the library default: on).  An isotropic median penalizes boundary
        area, so it removes thin structures whichever side of the label
        boundary they lie on: the same filter that opens a glued sulcus
        closes a cerebellar fissure.  The oriented variant admits only
        neighbours lying in the plane of the locally detected sheet, so
        it averages along a thin structure and never across it.  Where
        no sheet is detected it is identical to the isotropic median.
    oriented_cutoff : float
        Admission cutoff of the oriented medians (default 0, which
        selects 0.10).  A one-voxel-thick sheet is preserved from a
        sheetness of ``2*cutoff`` upwards; see
        :func:`vol_oriented_median`.
    oriented_strength : float
        Overall gain on the sheetness before the filter uses it
        (default 1.0).  0 reproduces the isotropic filters exactly.
        Values above 1 amplify a response too weak to matter: the oriented
        median admits every neighbour while the sheetness stays below
        ``oriented_cutoff``, and only preserves a one-voxel sheet from
        ``2*oriented_cutoff`` upwards.  See ``gain`` in
        :func:`vol_sheetness`.
    fast : bool
        Fast/coarse thickness estimate only (default False).
    verbose : bool

    Returns
    -------
    GMT : ndarray, 3-D, float32
        Grey-matter thickness map.
    PPM : ndarray, 3-D, float32
        Percentage-position map.
    dist_CSF : ndarray, 3-D, float32
        Distance to CSF boundary.
    dist_WM : ndarray, 3-D, float32
        Distance to WM boundary.
    """
    vol = np.asfortranarray(volume, dtype=np.float32)
    if vol.ndim != 3:
        raise ValueError("volume must be 3-D")

    cdef int dims[3]
    dims[0] = vol.shape[0]
    dims[1] = vol.shape[1]
    dims[2] = vol.shape[2]

    cdef double vx[3]
    if voxelsize is not None:
        vs = np.asarray(voxelsize, dtype=np.float64).ravel()
        vx[0] = vs[0]; vx[1] = vs[1]; vx[2] = vs[2]
    else:
        vx[0] = 1.0; vx[1] = 1.0; vx[2] = 1.0

    cdef int nvox = dims[0] * dims[1] * dims[2]

    cdef cnp.ndarray[cnp.float32_t, ndim=3] gmt = np.zeros_like(vol, order='F')
    cdef cnp.ndarray[cnp.float32_t, ndim=3] ppm = np.zeros_like(vol, order='F')
    cdef cnp.ndarray[cnp.float32_t, ndim=3] dcsf = np.zeros_like(vol, order='F')
    cdef cnp.ndarray[cnp.float32_t, ndim=3] dwm = np.zeros_like(vol, order='F')

    cdef C.CAT_PbtOptions opts
    C.CAT_PbtOptionsInit(&opts)
    # CAT_PbtOptionsInit() is the single source of truth for the defaults; a
    # sentinel here means "not asked for" and the library default stands.
    # correct_thickness takes None rather than a negative sentinel because a
    # negative correction is a legitimate value.
    if n_avgs           >= 0:   opts.n_avgs = n_avgs
    if n_median_filter  >= 0:   opts.n_median_filter = n_median_filter
    if median_subsample >= 0:   opts.median_subsample = median_subsample
    if range_val        >= 0.0: opts.range = range_val
    if fill_thresh      >= 0.0: opts.fill_thresh = fill_thresh
    if correct_thickness is not None: opts.correct_thickness = correct_thickness
    if sulcal_width     >= 0.0: opts.sulcal_width = sulcal_width
    opts.pve_distance = 1 if pve_distance else 0
    opts.sulcal_barrier = 1 if sulcal_barrier else 0
    if barrier_q         >= 0.0: opts.barrier_q = barrier_q
    if barrier_gmtfactor >= 0.0: opts.barrier_gmtfactor = barrier_gmtfactor
    if barrier_gmtpct    >= 0.0: opts.barrier_gmtpct = barrier_gmtpct
    if barrier_ramp      >= 0.0: opts.barrier_ramp = barrier_ramp
    if barrier_local     >= 0.0: opts.barrier_local = barrier_local
    if barrier_gmtmax    >= 0.0: opts.barrier_gmtmax = barrier_gmtmax
    if barrier_gmtref    >= 0.0: opts.barrier_gmtref = barrier_gmtref
    if barrier_dmin      >= 0.0: opts.barrier_dmin = barrier_dmin
    if barrier_tmin      >= 0.0: opts.barrier_tmin = barrier_tmin
    if barrier_halfwidth >= 0.0: opts.barrier_halfwidth = barrier_halfwidth
    if oriented_filter is not None:
        opts.oriented_filter = 1 if oriented_filter else 0
    if oriented_strength >= 0.0: opts.oriented_strength = oriented_strength
    if oriented_cutoff   >= 0.0: opts.oriented_cutoff = oriented_cutoff
    opts.fast = 1 if fast else 0
    opts.verbose = 1 if verbose else 0

    cdef cnp.ndarray[cnp.float32_t, ndim=3] src = np.asfortranarray(vol, dtype=np.float32)

    cdef int rc = C.CAT_VolComputePbt(
        <const float *>src.data,
        <float *>gmt.data,
        <float *>ppm.data,
        <float *>dcsf.data,
        <float *>dwm.data,
        dims, vx, &opts)

    if rc != 0:
        raise RuntimeError(f"CAT_VolComputePbt returned error code {rc}")

    return gmt, ppm, dcsf, dwm


# keywords of vol_thickness_pbt that do not shape the distance maps; accepted
# by vol_pbt_barrier_reference so that one kwargs dict can drive both calls
_PBT_ONLY_KEYWORDS = frozenset((
    "n_median_filter", "median_subsample", "fill_thresh", "correct_thickness",
    "sulcal_width", "sulcal_barrier", "barrier_q", "barrier_tmin",
    "barrier_gmtfactor", "barrier_ramp", "barrier_local", "barrier_gmtmax",
    "barrier_gmtref", "barrier_dmin", "barrier_halfwidth",
))


def vol_pbt_barrier_reference(volume, voxelsize=None, int n_avgs=-1,
                              double range_val=-1.0, bint pve_distance=False,
                              double barrier_gmtpct=-1.0,
                              oriented_filter=None,
                              double oriented_strength=-1.0,
                              double oriented_cutoff=-1.0,
                              bint fast=False, bint verbose=False, **kwargs):
    """
    Reference thickness the sulcal-barrier gate is derived from, in mm.

    Mirrors ``CAT_VolThicknessPbt -barrier-ref-only``.  Runs the same
    preprocessing and distance estimation as :func:`vol_thickness_pbt`
    and returns the trimmed mean of ``dist_WM + dist_CSF`` over the GM
    band -- exactly the value a full run with the same arguments
    multiplies by ``barrier_gmtfactor``, at a fraction of the cost.

    Compute it for both hemispheres, average, and pass the mean to both
    PBT runs as ``barrier_gmtref`` so that both are gated by the same
    criterion.

    Accepts every keyword of :func:`vol_thickness_pbt`, so the same
    argument dict can drive both calls; the ones that do not affect the
    distance maps are ignored.  Defaults match :func:`vol_thickness_pbt`.
    Like it, this does not apply the blood-vessel correction; pass the
    volume the PBT run will receive.

    Parameters
    ----------
    volume : array_like, 3-D, float32
        Tissue-label volume (PVE-style), preprocessed like the input of
        the PBT run the reference is meant for.
    voxelsize : array_like, shape (3,), float64, optional
        Voxel dimensions in mm.  Default ``[1, 1, 1]``.
    n_avgs, range_val, pve_distance, barrier_gmtpct, oriented_filter,
    oriented_strength, oriented_cutoff, fast, verbose
        As in :func:`vol_thickness_pbt`.

    Returns
    -------
    float
        Reference thickness in mm.
    """
    unknown = set(kwargs) - _PBT_ONLY_KEYWORDS
    if unknown:
        raise TypeError("vol_pbt_barrier_reference() got unexpected keyword "
                        f"argument(s): {', '.join(sorted(unknown))}")

    cdef cnp.ndarray[cnp.float32_t, ndim=3] src = np.asfortranarray(volume, dtype=np.float32)
    if src.ndim != 3:
        raise ValueError("volume must be 3-D")

    cdef int dims[3]
    dims[0] = src.shape[0]
    dims[1] = src.shape[1]
    dims[2] = src.shape[2]

    cdef double vx[3]
    if voxelsize is not None:
        vs = np.asarray(voxelsize, dtype=np.float64).ravel()
        vx[0] = vs[0]; vx[1] = vs[1]; vx[2] = vs[2]
    else:
        vx[0] = 1.0; vx[1] = 1.0; vx[2] = 1.0

    cdef C.CAT_PbtOptions opts
    C.CAT_PbtOptionsInit(&opts)
    if n_avgs         >= 0:   opts.n_avgs = n_avgs
    if range_val      >= 0.0: opts.range = range_val
    if barrier_gmtpct >= 0.0: opts.barrier_gmtpct = barrier_gmtpct
    opts.pve_distance = 1 if pve_distance else 0
    if oriented_filter is not None:
        opts.oriented_filter = 1 if oriented_filter else 0
    if oriented_strength >= 0.0: opts.oriented_strength = oriented_strength
    if oriented_cutoff   >= 0.0: opts.oriented_cutoff = oriented_cutoff
    opts.fast = 1 if fast else 0
    opts.verbose = 1 if verbose else 0

    cdef double ref = C.CAT_VolPbtBarrierReference(<const float *>src.data,
                                                   dims, vx, &opts)
    if ref <= 0.0:
        raise RuntimeError("CAT_VolPbtBarrierReference failed "
                           "(empty GM band or out of memory)")
    return ref


# ===================================================================
# AMAP tissue segmentation  (mirrors CAT_VolAmap)
# ===================================================================
def vol_amap(volume, labels, voxelsize=None,
             int n_pure_classes=3, int n_iters=50, int sub=96,
             bint pve=True, double weight_mrf=0.0,
             int n_iters_icm=50, bint verbose=False,
             bint use_median=False, bint use_multistep=False,
             mrf_class_weights=None):
    """
    Adaptive MAP (AMAP) brain tissue segmentation.

    Direct binding to the libCAT ``Amap`` routine (called by
    ``CAT_VolAmap``).  This wrapper does NOT include the surrounding
    pipeline (bias correction, ORNLM, cleanup) the CLI performs - run
    those steps yourself or call the CLI for an end-to-end result.

    Parameters
    ----------
    volume : array_like, 3-D, float32
        Input intensity volume.
    labels : array_like, 3-D, uint8
        Initial tissue labels (3-class: CSF/GM/WM).
    voxelsize : array_like, shape (3,), float64, optional
        Voxel dimensions in mm.  Default ``[1, 1, 1]``.
    n_pure_classes : int
        Number of pure tissue classes (default 3: CSF, GM, WM).  The
        probability map will have ``5`` channels if ``pve`` is True,
        otherwise ``n_pure_classes`` channels.
    n_iters : int
        Number of Amap iterations (default 50).
    sub : int
        Sub-sampling factor for bias/mean estimation (default 96).
    pve : bool
        Use 5-class Partial Volume Estimation (default True).
    weight_mrf : float
        MRF prior weight in [0, 1] (default 0.0).
    n_iters_icm : int
        ICM iterations (default 50).
    verbose : bool
    use_median : bool
        Use local median instead of mean for peak estimation.
    use_multistep : bool
        Enable two-step subsampling schedule.
    mrf_class_weights : array_like, optional
        Per-class MRF weights.  Length must match the number of output
        classes (3 if ``pve`` is False, 5 otherwise).
    Returns
    -------
    prob : ndarray, 4-D, uint8, shape (X, Y, Z, n_out_classes)
        Tissue probability maps.  ``n_out_classes`` is 5 if ``pve``
        is True, else ``n_pure_classes``.
    label : ndarray, 3-D, uint8
        Final tissue labels.
    mean : ndarray, shape (n_out_classes,), float64
        Estimated class means, in the class order of ``CAT_Amap.h``.  With
        ``pve`` that is ``[CSF, CSF/GM, GM, GM/WM, WM]``, so the pure-class
        means are at indices 0, 2 and 4; without it, ``[CSF, GM, WM]``.

    Raises
    ------
    ValueError
        Labels outside ``0..n_pure_classes`` or a class without voxels; an
        unsupported class count; ``n_iters`` below 1; a voxel size that is
        not finite and positive; an intensity that is not finite in a
        labelled voxel, or a class whose mean intensity is not positive
        (a local mean of 0 stands for "no level" in ``Amap()``).
    RuntimeError
        A class lost all its voxels during the estimation, or the partial
        volume estimate left no voxel of a pure tissue.
    """
    vol = np.asfortranarray(volume, dtype=np.float32)
    if vol.ndim != 3:
        raise ValueError("volume must be 3-D")

    # Amap() indexes per-class arrays and the MRF tables with the class count
    # and every label, so out-of-range values crashed the interpreter.  It
    # checks them itself as well; here the messages are clearer, and the
    # labels are rounded like CAT_VolAmap does before they become uint8,
    # where -1 or 300 would silently wrap around.
    if n_pure_classes < 2 or n_pure_classes > 5 or (pve and n_pure_classes != 3):
        raise ValueError(
            f"n_pure_classes={n_pure_classes} is not supported "
            f"({'partial-volume estimation needs 3' if pve else '2..5'})")
    lab_in = np.asarray(labels)
    if not np.issubdtype(lab_in.dtype, np.integer):
        # halves away from zero, as round() in C; np.rint would turn 2.5
        # into 2 and accept -0.5 as background
        lab_in = lab_in.astype(np.float64)
        with np.errstate(invalid="ignore"):
            whole = np.trunc(lab_in)
            lab_in = whole + np.where(np.abs(lab_in - whole) >= 0.5,
                                      np.sign(lab_in), 0.0)
    # phrased so that NaN fails too, as in CAT_VolAmap
    valid = (lab_in >= 0) & (lab_in <= n_pure_classes)
    if not valid.all():
        bad = lab_in[~valid]
        raise ValueError(
            f"{bad.size} labels lie outside 0..{n_pure_classes} "
            f"(0 is background), e.g. {bad.flat[0]}")
    lab = np.asfortranarray(lab_in, dtype=np.uint8)
    if lab.shape != vol.shape:
        raise ValueError("labels shape must match volume shape")

    cdef int dims[3]
    dims[0] = vol.shape[0]
    dims[1] = vol.shape[1]
    dims[2] = vol.shape[2]

    cdef double vx[3]
    if voxelsize is not None:
        vs = np.asarray(voxelsize, dtype=np.float64).ravel()
        vx[0] = vs[0]; vx[1] = vs[1]; vx[2] = vs[2]
    else:
        vx[0] = 1.0; vx[1] = 1.0; vx[2] = 1.0

    cdef int n_out = 5 if pve else n_pure_classes
    cdef int pve_flag = 1 if pve else 0

    cdef cnp.ndarray[cnp.float32_t, ndim=3] src = vol.copy(order='F')
    cdef cnp.ndarray[cnp.uint8_t, ndim=3] lab_out = lab.copy(order='F')

    prob_shape = (dims[0], dims[1], dims[2], n_out)
    cdef cnp.ndarray[cnp.uint8_t, ndim=4] prob = np.zeros(
        prob_shape, dtype=np.uint8, order='F')

    # Amap() raises its class count to 5 in the PVE branch and rewrites the
    # caller's mean[0..4] there (CAT_Amap.c), so the buffer has to hold the
    # mixed classes too -- CAT_VolAmap.c sizes it the same way.  Allocating
    # only n_pure_classes overruns it by 16 bytes on every pve=True call.
    cdef cnp.ndarray[cnp.float64_t, ndim=1] mean = np.zeros(
        max(n_out, n_pure_classes), dtype=np.float64)

    cdef cnp.ndarray[cnp.float64_t, ndim=1] mrf_w
    cdef double *mrf_w_ptr = NULL
    if mrf_class_weights is not None:
        mrf_w = np.ascontiguousarray(mrf_class_weights, dtype=np.float64)
        if mrf_w.shape[0] != n_out:
            raise ValueError(
                f"mrf_class_weights length ({mrf_w.shape[0]}) != "
                f"output classes ({n_out})")
        mrf_w_ptr = <double *>mrf_w.data

    cdef int rc = C.Amap(<float *>src.data,
              <unsigned char *>lab_out.data,
              <unsigned char *>prob.data,
              <double *>mean.data,
              n_pure_classes, n_iters, sub, dims,
              pve_flag, weight_mrf, vx, n_iters_icm,
              1 if verbose else 0,
              1 if use_median else 0,
              mrf_w_ptr,
              1 if use_multistep else 0)
    if rc == -2:
        raise RuntimeError("Amap: a tissue class lost all its voxels during "
                           "the estimation (see the message on stderr)")
    if rc != 0:
        raise ValueError("Amap rejected its input: invalid arguments, a class "
                         "without voxels, an intensity that is not finite in "
                         "a labelled voxel or a class mean that is not "
                         "positive (see the message on stderr)")

    return prob, lab_out, mean


# ===================================================================
# Marching cubes  (mirrors CAT_VolMarchingCubes)
# ===================================================================
def vol_marching_cubes(volume, double threshold=0.5,
                       double pre_fwhm=2.0, int iter_laplacian=50,
                       dist_morph=None, int n_median_filter=2,
                       int n_iter=5, double strength_gyri_mask=0.1,
                       double strength_sulci=-1.0, double sulci_cutoff=-1.0,
                       double sulci_sheet_strength=-1.0,
                       double sulci_thresh=-1.0, double sulci_band=-1.0,
                       double sulci_normalize=-1.0, int sulci_skeleton=-1,
                       double sulci_sigma_factor=-1.0,
                       double sulci_sigma_min=-1.0, double sulci_sigma_max=-1.0,
                       int sulci_scales=-1, double sheet_offset=-1.0,
                       double sheet_offset_gyri=-1.0,
                       double topo_sheet=-1.0,
                       bint fast=False, label=None,
                       bint verbose=False):
    """
    Generate a surface mesh from a volume using marching cubes
    with topology correction (genus-0).

    Mirrors ``CAT_VolMarchingCubes``.

    Parameters
    ----------
    volume : str | (ndarray, affine) | nibabel-image-like
        Input volume.  Accepts a NIfTI file path, an ``(array, affine)``
        tuple, or a nibabel-image-like object.  Auto-converted to float32.
    threshold : float
        Isosurface threshold (default 0.5).
    pre_fwhm : float
        Pre-smoothing FWHM (default 2.0).
    iter_laplacian : int
        Iterations for final Laplacian smoothing (default 50).
    dist_morph : float, optional
        Morphological opening/closing distance.  None (default) lets the
        C routine auto-estimate it (FLT_MAX sentinel, matches the CLI).
        Positive values close, negative values open.
    n_median_filter : int
        Iterations of median filtering for artefact regions (default 2).
    n_iter : int
        Topology-correction iterations with the median filter (default 5);
        a surface that is not genus 0 by then gets up to 5 more without it.
    strength_sulci : float
        Strength of the buried-sulcus correction on the PPM, and its
        on/off gate (default 0 = off).  Raising it enables the
        correction; the other ``sulci_*`` arguments are the values tuned
        on real data and take effect only once this is set.  A buried sulcus is a valley in the PPM
        whose floor never drops below the isovalue, so the two banks fuse
        when the isosurface is extracted.  No intensity image is needed:
        crossing a sulcus the PPM runs 1 → 0.5 → ~0 → 0.5 → 1 and
        crossing a gyral blade it runs 0 → 0.5 → ~1 → 0.5 → 0, so a
        sulcus is a valley and a blade a ridge, and a Hessian sheetness
        filter separates them by polarity alone.  The field is used three
        times: floors just above the isovalue are pushed below it, the
        gyral boost of ``strength_gyri_mask`` is damped there (otherwise
        strengthening a thin WM finger lifts the neighbouring sulcal
        floor back over the isovalue), and the median filter is oriented
        so it cannot re-close what was opened.
    sulci_cutoff : float
        Admission cutoff of that oriented median (default 0.0, which
        selects ``CAT_ORIENTED_MEDIAN_CUTOFF``).  See
        :func:`vol_oriented_median`.
    sulci_sheet_strength : float
        Gain on the sheetness response (default 1.0).  The filter's
        automatic noise scale is half the largest Hessian norm in the
        volume, so where a strong structure dominates it the raw response
        can sit well below ``sulci_thresh`` and the whole correction goes
        inert.  Measure the response first with :func:`vol_sheetness` on
        the PPM and pick a gain that puts its p99 near twice
        ``sulci_thresh``; ``verbose=True`` reports both numbers.
    sulci_skeleton : bool
        Thin the valley field to its medial sheet before any threshold is
        applied (default False).  The plate response is as wide as the
        Gaussian that produced it, so a large ``sulci_sigma_max`` locates
        the valleys well but answers several voxels into the banks on
        either side, and the per-voxel gates then reach into that tissue
        too.  Suppressing everything that is not a maximum along its own
        normal collapses the band onto its ridge line -- one voxel at any
        scale -- and leaves the value on the ridge unchanged.  Runs before
        the percentile anchor, so p99.9 is then taken over ridge values.
    sheet_offset : float
        Signed sheetness offset added to the PPM before extraction, in map
        units (library default 0.6; 0 disables it).  A sulcus is a valley
        and a gyral blade a ridge, so the signed map is negative on one and
        positive on the other and one addition lowers sulci while raising
        blades -- which a global isovalue shift cannot do.
    topo_sheet : float
        Dark-sheet response a topological defect must run along before it is
        cut instead of filled (default 0.3; 0 disables).  A defect is
        resolved by filling it whenever that is possible, because cutting one
        that sits in a gyral blade severs the blade.  That default is wrong
        only where the two banks of a sulcus nearly touch and filling closes
        the sulcus into a bridge; such a defect is cut in advance when the
        voxels the filling would add run along a sulcal sheet of at least
        this response and cutting damages less.  The absolute levels carry no
        information -- filling always adds dark voxels and cutting always
        removes bright ones -- so the two are only ever compared with each
        other.  genus0 resolves everything else, so the surface is genus 0
        either way.
    sheet_offset_gyri : float
        The same offset for the raising half alone.  Negative (default)
        means "use ``sheet_offset``", i.e. the signed map is applied whole.
        Only this half can re-glue banks: raising a ridge protects a thin
        blade but lifts the sulcal floor beside it too, and on a real PPM
        it is the larger of the two -- at ``sheet_offset=0.6`` on an OASIS
        subject it lifted 134214 voxels over the isovalue against 85450
        pushed under.  Lowering it keeps the blade protection without the
        net inflation; it does not reduce the number of sulci opened.
        ``verbose=True`` reports both crossing counts.
    sulci_normalize : float
        Value the p99.9 of the valley response is scaled to (default 1.0);
        0 keeps the raw response.  This is what makes ``sulci_thresh``
        mean the same thing on every dataset.
    sulci_thresh : float
        Sheetness below this is ignored (default 0.1).
    sulci_band : float
        Only values in ``(threshold, threshold + band)`` are opened
        (default 0.25).
    strength_gyri_mask : float
        Isovalue-correction strength using the gyri/sulci mask
        (default 0.1).  Only effective with ``label``.
    fast : bool
        Use fast variant (no preprocessing/topology correction).
    label : str | (ndarray, affine) | nibabel-image-like, optional
        Label volume for gyri/sulci masking.  Must match ``volume`` shape.
    verbose : bool

    Returns
    -------
    vertices : ndarray, shape (V, 3), float64
    faces    : ndarray, shape (F, 3), int32
    """
    cdef VolumeHandle vh = open_volume(volume)
    cdef VolumeHandle vh_label = None
    cdef float *label_data = NULL
    cdef nifti_image *nii_label = NULL

    # apply_marching_cubes() writes the topology change map back over its input
    # -- that is the optional third output of the CLI, which writes it to a file
    # and exits.  A binding cannot do that: it would hand the caller back a
    # destroyed array, and a second call on the same array would run on the
    # change map instead of the volume and silently return the same surface
    # whatever the options were.  Work on a private copy.
    cdef cnp.ndarray[cnp.float32_t, ndim=1] _mc_scratch = np.empty(
        vh.dims[0] * vh.dims[1] * vh.dims[2], dtype=np.float32)
    memcpy(<void *>_mc_scratch.data, <const void *>vh.data,
           sizeof(float) * <size_t>(vh.dims[0] * vh.dims[1] * vh.dims[2]))

    if label is not None:
        vh_label = open_volume(label)
        if (vh_label.dims[0] != vh.dims[0]
                or vh_label.dims[1] != vh.dims[1]
                or vh_label.dims[2] != vh.dims[2]):
            vh.close()
            vh_label.close()
            raise ValueError("label volume must match input volume dimensions")
        label_data = vh_label.data

    cdef double dist_morph_val
    if dist_morph is None:
        # Sentinel matching the CLI default: apply_marching_cubes compares
        # the (double) dist_morph against FLT_MAX exactly, so the wrapper
        # must pass FLT_MAX (~3.4e38), NOT DBL_MAX (sys.float_info.max,
        # ~1.8e308) — otherwise the auto-estimate branch is skipped and
        # dist_close runs with an infinite radius, wiping the mask.
        dist_morph_val = FLT_MAX
    else:
        dist_morph_val = float(dist_morph)

    cdef object_struct *result = NULL
    cdef C.CAT_PpmSulciOpts sulci_opts
    cdef C.CAT_PpmSulciOpts *sulci_ptr = NULL
    if strength_sulci != 0.0:
        # CAT_PpmSulciOptionsInit() is the single source of truth for the
        # defaults; a negative value here means "not asked for" and the library
        # default stands.  Duplicating the numbers is how this binding and the
        # CLI drifted apart -- the binding was running the sheetness at a tenth
        # of the library's gain, which left the whole correction inert.
        C.CAT_PpmSulciOptionsInit(&sulci_opts)
        if sulci_sheet_strength >= 0.0: sulci_opts.sheet_strength = sulci_sheet_strength
        if sulci_normalize      >= 0.0: sulci_opts.sheet_normalize = sulci_normalize
        if sulci_skeleton       >= 0:   sulci_opts.sheet_skeleton = sulci_skeleton
        if sulci_thresh         >= 0.0: sulci_opts.thresh = sulci_thresh
        if sulci_band           >= 0.0: sulci_opts.band = sulci_band
        if sulci_sigma_factor   >= 0.0: sulci_opts.sigma_factor = sulci_sigma_factor
        if sulci_sigma_min      >= 0.0: sulci_opts.sigma_min = sulci_sigma_min
        if sulci_sigma_max      >= 0.0:
            sulci_opts.sigma_max = sulci_sigma_max
            # An explicit sigma_max means an explicit sigma_max: the derivation
            # from the PPM's own thickness runs whenever sigma_factor is positive
            # and would overwrite it.  Passing both keeps the factor.
            if sulci_sigma_factor < 0.0:
                sulci_opts.sigma_factor = 0.0
        if sulci_scales         >= 1:   sulci_opts.n_scales = sulci_scales
        if sheet_offset    >= 0.0: sulci_opts.offset = sheet_offset
        if sheet_offset_gyri >= 0.0: sulci_opts.offset_gyri = sheet_offset_gyri
        if strength_sulci  >= 0.0: sulci_opts.strength = strength_sulci
        if sulci_cutoff    >= 0.0: sulci_opts.cutoff = sulci_cutoff
        sulci_opts.verbose = 1 if verbose else 0
        sulci_ptr = &sulci_opts

    try:
        if fast:
            result = C.apply_marching_cubes_fast(
                <float *>_mc_scratch.data, vh.nii, threshold,
                iter_laplacian, 1 if verbose else 0)
        else:
            result = C.apply_marching_cubes(
                <float *>_mc_scratch.data, vh.nii, label_data,
                threshold, pre_fwhm, iter_laplacian,
                dist_morph_val, n_median_filter, n_iter,
                strength_gyri_mask, sulci_ptr,
                topo_sheet if topo_sheet >= 0.0 else C.CAT_TOPO_PRECUT_THRESH,
                1 if verbose else 0)
    finally:
        vh.close()
        if vh_label is not None:
            vh_label.close()

    if result == NULL:
        raise RuntimeError("apply_marching_cubes returned NULL")

    if get_object_type(result) != POLYGONS:
        delete_object(result)
        raise RuntimeError("marching cubes did not return a polygon mesh")

    cdef PolygonsMesh mesh = _wrap_object(result, owns=True)
    return polygons_to_arrays(mesh)


# ===================================================================
# Volume smoothing  (mirrors CAT_VolSmooth)
# ===================================================================
def vol_smooth(volume, voxelsize=None, double fwhm=8.0,
               bint use_mask=False):
    """
    Smooth a 3-D volume with an isotropic Gaussian kernel.

    Mirrors ``CAT_VolSmooth``.

    Parameters
    ----------
    volume : array_like, 3-D, float32
        Input volume (Fortran memory order, as used by NIfTI).
    voxelsize : array_like, shape (3,), float64, optional
        Voxel size in mm.  Default ``[1, 1, 1]``.
    fwhm : float
        Full-width at half-maximum of the Gaussian kernel in mm.
        Default 8.0.
    use_mask : bool
        If True, use masked smoothing (zero voxels are excluded and
        corrected for).  Default False.

    Returns
    -------
    smoothed : ndarray, 3-D, float32
        Smoothed volume (same shape as input).
    """
    vol = np.asfortranarray(volume, dtype=np.float32)
    if vol.ndim != 3:
        raise ValueError("volume must be 3-D")

    cdef cnp.ndarray[cnp.float32_t, ndim=3] out = vol.copy(order='F')
    cdef int dims[3]
    dims[0] = out.shape[0]
    dims[1] = out.shape[1]
    dims[2] = out.shape[2]

    cdef double vx[3]
    if voxelsize is not None:
        vs = np.asarray(voxelsize, dtype=np.float64).ravel()
        vx[0] = vs[0]; vx[1] = vs[1]; vx[2] = vs[2]
    else:
        vx[0] = 1.0; vx[1] = 1.0; vx[2] = 1.0

    cdef double s[3]
    s[0] = fwhm; s[1] = fwhm; s[2] = fwhm

    C.smooth3(<void *>out.data, dims, vx, s,
              1 if use_mask else 0, DT_FLOAT32)
    return out


# ===================================================================
# Voxel-wise image calculator  (mirrors CAT_VolCalc)
# ===================================================================
def vol_calc(volumes, expression):
    """
    Evaluate a voxel-wise formula over one or more volumes.

    Mirrors ``CAT_VolCalc``.  The volumes are addressed as ``i1``,
    ``i2``, ... in the order given, and ``X`` stands for the vector of
    all input values at a voxel, reduced with ``mean(X)``, ``median(X)``
    or ``std(X)``.  The grammar follows ``spm_imcalc``: ``.*``, ``./``
    and ``.^`` are accepted as synonyms of ``*``, ``/`` and ``^``, and
    comparisons yield 1.0 or 0.0.  See ``Include/CAT_Calc.h``.

    Parameters
    ----------
    volumes : sequence of array_like, 3-D
        Input volumes; all must share one shape.
    expression : str
        Formula to evaluate, e.g. ``"i2-i1"`` or ``"median(X)"``.

    Returns
    -------
    result : ndarray, 3-D, float64
        Result volume (same shape as the inputs).

    Raises
    ------
    ValueError
        If no volume is given, the volumes are not 3-D or differ in
        shape, or the formula does not parse.
    """
    vols = [np.asfortranarray(v, dtype=np.float64) for v in volumes]
    if not vols:
        raise ValueError("at least one volume is required")
    shape = vols[0].shape
    if len(shape) != 3:
        raise ValueError("volumes must be 3-D")
    for k, v in enumerate(vols[1:], start=2):
        if v.shape != shape:
            raise ValueError("volume i%d has shape %s, i1 has %s"
                             % (k, v.shape, shape))

    cdef int i, rc
    cdef int n_img = len(vols)
    cdef char err[256]
    err[0] = 0
    expr_bytes = expression.encode("utf-8")
    cdef C.CAT_CalcExpr *expr = C.CAT_CalcParse(expr_bytes, n_img,
                                                err, sizeof(err))
    if expr == NULL:
        raise ValueError('Error in expression "%s": %s'
                         % (expression, (<char *>err).decode("utf-8", "replace")))

    cdef double **ptrs = <double **>malloc(n_img * sizeof(double *))
    if ptrs == NULL:
        C.CAT_CalcFree(expr)
        raise MemoryError()

    cdef cnp.ndarray[cnp.float64_t, ndim=3] arr
    cdef cnp.ndarray[cnp.float64_t, ndim=3] out = np.empty(shape,
                                                           dtype=np.float64,
                                                           order='F')
    try:
        # Fortran-contiguous buffers share one memory order, so the flat
        # voxel index lines up across every input and the output.
        for i in range(n_img):
            arr = vols[i]
            ptrs[i] = <double *>arr.data
        rc = C.CAT_CalcApply(expr, ptrs, n_img, <size_t>out.size,
                             <double *>out.data)
    finally:
        free(ptrs)
        C.CAT_CalcFree(expr)

    if rc != 0:
        raise RuntimeError("CAT_CalcApply failed for expression "
                           '"%s"' % expression)
    return out




# ===================================================================
# Geodesic (region-constrained) dilation  (mirrors morph_dilate_geodesic)
# ===================================================================
def vol_dilate_geodesic(mask, region=None, int iterations=1,
                        bint alternate=True):
    """
    Grow a binary mask step by step, confined to a region.

    Same result as repeating ``scipy.ndimage.binary_dilation(mask,
    structure, 1, mask=region)``, but only the front of the growing region is
    visited rather than the whole volume once per step: about 20x faster on a
    47 million voxel brain with 10 steps.

    Parameters
    ----------
    mask : array_like, 3-D
        Non-zero voxels are the foreground to grow.  Not modified.
    region : array_like, 3-D, optional
        Growth is confined to non-zero voxels; voxels of ``mask`` outside it
        are kept.  Default: unconstrained.
    iterations : int
        Number of dilation steps.  ``<= 0`` returns the mask unchanged.
    alternate : bool
        Alternate the 6- and the 26-connected neighbourhood, starting with 6.
        That grows an octagon, within ~8% of a sphere, where a repeated
        26-connected dilation would grow a cube.  Default True.

    Returns
    -------
    grown : ndarray, 3-D, bool
        The grown mask.

    Notes
    -----
    The neighbourhoods are isotropic, so the array's memory order does not
    matter: the dimensions are handed to C in the order the array stores
    them, and C- and Fortran-ordered inputs give the same result.
    """
    arr = np.ascontiguousarray(mask)
    if arr.ndim != 3:
        raise ValueError("mask must be 3-D")
    cdef cnp.ndarray[cnp.uint8_t, ndim=3] out = np.ascontiguousarray(
        arr.astype(np.uint8, copy=False) if arr.dtype != np.bool_
        else arr.view(np.uint8)
    ).copy()

    cdef cnp.ndarray[cnp.uint8_t, ndim=3] reg
    cdef unsigned char *reg_ptr = NULL
    if region is not None:
        reg_arr = np.ascontiguousarray(region)
        if reg_arr.shape != arr.shape:
            raise ValueError("region must have the same shape as mask")
        reg = (reg_arr.view(np.uint8) if reg_arr.dtype == np.bool_
               else np.ascontiguousarray(reg_arr, dtype=np.uint8))
        reg_ptr = <unsigned char *>reg.data

    cdef int dims[3]
    dims[0] = out.shape[2]          # the fastest axis of a C-ordered array
    dims[1] = out.shape[1]
    dims[2] = out.shape[0]

    C.morph_dilate_geodesic(<unsigned char *>out.data, reg_ptr, dims,
                            iterations, 1 if alternate else 0)
    return out.view(np.bool_)


# ===================================================================
# Box morphology  (mirrors morph_box)
# ===================================================================
_BOX_OPERATIONS = {"dilate": 0, "erode": 1, "close": 2, "open": 3}


def vol_box_morph(mask, str operation="dilate", int iterations=1):
    """
    Binary dilation, erosion, closing or opening with a cubic structuring element.

    The cube has ``2 * iterations + 1`` voxels per side, so a dilation by
    ``iterations`` equals that many steps of 26-connected dilation.  Each axis
    is done with a sliding-window count, so the cost does not depend on
    ``iterations``.  Voxels outside the array are background: a dilation does
    not wrap, and an erosion removes every voxel within ``iterations`` of the
    border.

    The result is bit-identical to ``scipy.ndimage.maximum_filter`` (dilation)
    or ``minimum_filter`` (erosion) with ``size=2 * iterations + 1``,
    ``mode="constant"`` and ``cval=0`` on a boolean array.

    Parameters
    ----------
    mask : array_like, 3-D
        Non-zero voxels are foreground.  Not modified.
    operation : {"dilate", "erode", "close", "open"}
        Closing is a dilation followed by an erosion, opening an erosion
        followed by a dilation, both by ``iterations``.  Default "dilate".
    iterations : int
        Half the side of the cube, in voxels.  ``<= 0`` returns the mask as
        booleans.  Default 1.

    Returns
    -------
    out : ndarray, 3-D, bool
        The result, in the shape of ``mask``.

    Notes
    -----
    The cube is isotropic, so the array's memory order does not matter: the
    dimensions are handed to C in the order the array stores them.  No axis may
    be longer than 65535 voxels.
    """
    cdef int op
    cdef int dims[3]
    if operation not in _BOX_OPERATIONS:
        raise ValueError("operation must be one of 'dilate', 'erode', 'close' "
                         "or 'open', not %r" % (operation,))
    op = _BOX_OPERATIONS[operation]

    arr = np.ascontiguousarray(mask)
    if arr.ndim != 3:
        raise ValueError("mask must be 3-D")
    if max(arr.shape) > 65535:
        raise ValueError("an axis longer than 65535 voxels is not supported")
    if arr.dtype == np.bool_ or arr.dtype == np.uint8:
        arr = arr.view(np.uint8)
    else:
        arr = np.ascontiguousarray(arr != 0).view(np.uint8)

    cdef cnp.ndarray[cnp.uint8_t, ndim=3] src = arr
    cdef cnp.ndarray[cnp.uint8_t, ndim=3] out = np.empty(
        (src.shape[0], src.shape[1], src.shape[2]), dtype=np.uint8)

    dims[0] = src.shape[2]          # the fastest axis of a C-ordered array
    dims[1] = src.shape[1]
    dims[2] = src.shape[0]

    C.morph_box(<const unsigned char *>src.data, <unsigned char *>out.data,
                dims, iterations, op)
    return out.view(np.bool_)


# ===================================================================
# Quadratic B-spline sampling  (mirrors bspline_sample)
# ===================================================================
def vol_bspline_sample(volume, grid, bint align_corners=True,
                       bint prefilter=True, mask_value=None):
    """
    Sample a volume with a quadratic B-spline at normalised positions.

    The B-spline interpolation of ``spline_resize.grid_sample``: the volume
    is turned into B-spline coefficients by a recursive prefilter, then the
    27 coefficients around each position are weighted with the quadratic
    B-spline.  With ``align_corners=True`` the result is that of
    ``spline_resize.grid_sample`` up to float rounding; the filter and the
    sums run in double precision on up to four threads.

    Parameters
    ----------
    volume : array_like, 3-D
        Values on a (D, H, W) grid -- the order of a torch volume.
    grid : array_like, (..., 3)
        Positions normalised to [-1, 1], the last axis holding (x, y, z) with
        x along the last axis of ``volume``: the convention of
        ``torch.nn.functional.grid_sample``.
    align_corners : bool
        True: -1 and 1 are the centres of the first and last voxel; False:
        their outer edges.  Default True.
    prefilter : bool
        True: interpolate, so that the samples reproduce ``volume`` at its
        voxel centres.  False: use ``volume`` as the coefficients, which
        smooths it.  Default True.
    mask_value : float, optional
        With ``prefilter``, voxels whose value is exactly this keep it as
        their coefficient (``spline_resize``'s ``mask_value``), so that
        background stays background.  Default None.

    Returns
    -------
    out : ndarray, float32
        The samples, in the shape of ``grid`` without its last axis.  Taps
        outside the volume count as 0, and so does every tap of a non-finite
        position.

    Notes
    -----
    ``spline_resize`` itself takes ``align_corners=False`` against the wrong
    axis sizes; this follows ``torch.nn.functional.grid_sample`` there.
    """
    cdef int dims[3]
    cdef int use_mask = 0
    cdef float value = 0.0
    cdef Py_ssize_t npoints

    vol_arr = np.ascontiguousarray(volume, dtype=np.float32)
    if vol_arr.ndim != 3:
        raise ValueError("volume must be 3-D")
    grid_arr = np.ascontiguousarray(grid, dtype=np.float32)
    if grid_arr.ndim < 1 or grid_arr.shape[grid_arr.ndim - 1] != 3:
        raise ValueError("grid must hold (x, y, z) in its last axis")

    cdef cnp.ndarray[cnp.float32_t, ndim=3] vol = vol_arr
    cdef cnp.ndarray[cnp.float32_t, ndim=1] pos = grid_arr.reshape(-1)
    npoints = pos.shape[0] // 3
    cdef cnp.ndarray[cnp.float32_t, ndim=1] out = np.empty(npoints, dtype=np.float32)

    if mask_value is not None:
        use_mask = 1
        value = float(mask_value)

    dims[0] = vol.shape[2]          # the fastest axis of a C-ordered array
    dims[1] = vol.shape[1]
    dims[2] = vol.shape[0]

    if npoints:
        C.bspline_sample(<const float *>vol.data, dims, <const float *>pos.data,
                         <size_t>npoints, <float *>out.data, align_corners,
                         prefilter, use_mask, value)
    return out.reshape(grid_arr.shape[:grid_arr.ndim - 1])


# ===================================================================
# Geodesic shooting  (mirrors CAT_VolShoot)
# ===================================================================
def vol_shoot(gm, wm, templates, mat, template_mat, affine=None,
              reg_vx=None, lesion=None, regstr=None, nits=None,
              lowres=None, reg_scale=None, hydro=None, hotspot=None,
              n_threads=None,
              bint verbose=False, bint inverse=False):
    """
    Geodesic shooting of GM/WM maps onto a shooting template series.

    CAT12/CAT26's optimised shooting (``run_Shooting`` in
    ``cat_main_registration.m``) on SPM's shooting primitives: the maps are
    registered on a grid refined from ``lowres`` to the template resolution
    together with the five templates, by Gauss-Newton updates of the initial
    velocity of a geodesic.  CAT's safeguards -- a class of its own for very
    large ventricles, the filtering of Jacobian hot spots, lesion masking --
    are included.

    Arrays are indexed ``[x, y, z]`` as nibabel returns them, and matrices
    are nibabel affines (0-based voxels to mm).

    Parameters
    ----------
    gm, wm : array_like, (X, Y, Z)
        Tissue probabilities in [0, 1] on the input grid.
    templates : sequence of 5 array_like, (X', Y', Z', K)
        The shooting templates, coarse to fine (CAT's ``Template_0..4_GS``);
        GM and WM are the first two volumes (K >= 2).
    mat, template_mat : array_like, (4, 4)
        Voxel-to-world matrices of the input and template grids.
    affine : array_like, (4, 4), optional
        Input-to-template world mapping (CAT's ``res.Affine``).  None means
        identity: maps already in template space, such as CAT's ``rp*`` or
        T1Prep's affine-registered maps.
    reg_vx : float, optional
        Voxel size of the regulariser in mm.  None uses the template's; CAT
        takes its TPM's 1.5 mm at every template resolution, which equals
        the template's for its 1.5 mm series.
    lesion : array_like, (X, Y, Z), optional
        Lesion mask on the input grid; the template replaces the tissue there.
    regstr, nits, lowres, reg_scale, hydro, hotspot, n_threads : optional
        None keeps the library default of ``CAT_VolShootOptionsInit()``, the
        setting with the best label accuracy on Mindboggle-101: regstr 1
        (CAT's optimised shooting with every scheduled iteration; CAT itself
        runs 0.5, which switches levels early; 4 is SPM's default schedule),
        nits 64, lowres 2.5 mm, reg_scale 0.5 (a factor on CAT's
        regularisation; CAT: 1), hydro and hotspot on, the library's thread
        count.
    verbose : bool
        Print CAT's iteration log.
    inverse : bool
        Also return the inverse deformation.

    Returns
    -------
    dict
        ``y``: (X', Y', Z', 3) float32, for every template voxel the input
        voxel (0-based) it pulls from; ``jac``: (X', Y', Z') float32, the
        Jacobian determinant of ``y`` in voxel units; ``iy`` (with
        ``inverse``): (X, Y, Z, 3) float32, for every input voxel the
        template voxel (0-based) it maps to; ``info``: a dict with the
        iterations per level, the final matching and regularisation terms,
        the number of ventricle levels and hot-spot corrections, and the range
        of the Jacobian determinants.
    """
    cdef C.CAT_VolShootOpts opts
    cdef C.CAT_VolShootInfo info
    cdef const float *cls[2]
    cdef const float *tpl[5]
    cdef int dims[3]
    cdef int tdims[3]
    cdef int k, ret
    cdef double M[16]
    cdef double TM[16]
    cdef double A[16]
    cdef const double *aff_ptr = NULL
    cdef const float *les_ptr = NULL
    cdef float *iy_ptr = NULL
    cdef double rvx = 0.0

    C.CAT_VolShootOptionsInit(&opts)
    if regstr is not None:
        opts.regstr = float(regstr)
    if nits is not None:
        opts.nits = int(nits)
    if lowres is not None:
        opts.lowres = float(lowres)
    if reg_scale is not None:
        opts.reg_scale = float(reg_scale)
    if hydro is not None:
        opts.hydro = 1 if hydro else 0
    if hotspot is not None:
        opts.hotspot = 1 if hotspot else 0
    if n_threads is not None:
        opts.n_threads = int(n_threads)
    opts.verbose = 1 if verbose else 0
    if reg_vx is not None:
        rvx = float(reg_vx)

    g = np.asfortranarray(gm, dtype=np.float32)
    w = np.asfortranarray(wm, dtype=np.float32)
    if g.ndim != 3 or w.shape != g.shape:
        raise ValueError("gm and wm must be 3-D arrays of the same shape")
    if len(templates) != 5:
        raise ValueError("templates must hold the five shooting templates")
    # no negative indices: this module is compiled with wraparound=False
    tarrs = []
    for t in templates:
        t = np.asarray(t)
        if t.ndim != 4 or t.shape[3] < 2:
            raise ValueError("each template must be (X, Y, Z, K) with K >= 2")
        ta = np.asfortranarray(t[..., :2], dtype=np.float32)
        if tarrs and ta.shape != tarrs[0].shape:
            raise ValueError("the templates differ in size")
        tarrs.append(ta)
    for k in range(3):
        dims[k] = g.shape[k]
        tdims[k] = tarrs[0].shape[k]

    m = np.ascontiguousarray(mat, dtype=np.float64).reshape(-1)
    tm = np.ascontiguousarray(template_mat, dtype=np.float64).reshape(-1)
    if m.size != 16 or tm.size != 16:
        raise ValueError("mat and template_mat must be 4x4")
    for k in range(16):
        M[k] = m[k]
        TM[k] = tm[k]
    if affine is not None:
        a = np.ascontiguousarray(affine, dtype=np.float64).reshape(-1)
        if a.size != 16:
            raise ValueError("affine must be 4x4")
        for k in range(16):
            A[k] = a[k]
        aff_ptr = A
    if lesion is not None:
        les = np.asfortranarray(lesion, dtype=np.float32)
        if les.shape != g.shape:
            raise ValueError("lesion must be on the grid of gm")
        les_ptr = <const float *>cnp.PyArray_DATA(les)

    cls[0] = <const float *>cnp.PyArray_DATA(g)
    cls[1] = <const float *>cnp.PyArray_DATA(w)
    for k in range(5):
        tpl[k] = <const float *>cnp.PyArray_DATA(tarrs[k])

    y = np.empty(tuple(tarrs[0].shape[:3]) + (3,), dtype=np.float32, order="F")
    jac = np.empty(tuple(tarrs[0].shape[:3]), dtype=np.float32, order="F")
    iy = None
    if inverse:
        iy = np.empty(tuple(g.shape) + (3,), dtype=np.float32, order="F")
        iy_ptr = <float *>cnp.PyArray_DATA(iy)

    ret = C.CAT_VolShoot(cls, 2, dims, M, aff_ptr, tpl, tdims, TM, rvx,
                         les_ptr, &opts, <float *>cnp.PyArray_DATA(y), iy_ptr,
                         <float *>cnp.PyArray_DATA(jac), &info)
    if ret == 1:
        raise ValueError("vol_shoot: invalid input (grids, matrices or options)")
    if ret:
        raise MemoryError("vol_shoot: out of memory")

    out = {
        "y": y,
        "jac": jac,
        "info": {
            "iterations": info.iterations,
            "level_iterations": [info.level_iterations[k] for k in range(5)],
            "level_res": [info.level_res[k] for k in range(5)],
            "ll_match": info.ll_match,
            "ll_reg": info.ll_reg,
            "hydro_levels": info.hydro_levels,
            "hotspot_corrections": info.hotspot_corrections,
            "det_min": info.det_min,
            "det_max": info.det_max,
        },
    }
    if inverse:
        out["iy"] = iy
    return out


# ===================================================================
# Unified segmentation with geodesic shooting  (mirrors CAT_VolUnifiedSeg)
# ===================================================================
_USEG_AFFREG = {"none": C.CAT_USEG_AFFREG_NONE, "mni": C.CAT_USEG_AFFREG_MNI,
                "eastern": C.CAT_USEG_AFFREG_EASTERN,
                "subj": C.CAT_USEG_AFFREG_SUBJ, "rigid": C.CAT_USEG_AFFREG_RIGID}
_USEG_BIAS = {"dct": C.CAT_USEG_BIAS_DCT, "spline": C.CAT_USEG_BIAS_SPLINE}
_USEG_AFFINE = {"estimate": C.CAT_USEG_AFFINE_ESTIMATE,
                "refine": C.CAT_USEG_AFFINE_REFINE,
                "fixed": C.CAT_USEG_AFFINE_FIXED}
_USEG_CLASSES = ("GM", "WM", "CSF", "bone", "soft tissue", "air")


def vol_unified_seg_defaults():
    """
    The defaults of :func:`vol_unified_seg`, as ``CAT_UnifiedSegOptionsInit()``
    sets them.

    Returns
    -------
    dict
        One entry per keyword that :func:`vol_unified_seg` leaves to the
        library when it is None.
    """
    cdef C.CAT_UnifiedSegOpts o
    cdef int k
    C.CAT_UnifiedSegOptionsInit(&o)
    names = {v: n for n, v in _USEG_AFFREG.items()}
    bias = {v: n for n, v in _USEG_BIAS.items()}
    mode = {v: n for n, v in _USEG_AFFINE.items()}
    return {
        "ngaus": [o.ngaus[k] for k in range(6)],
        "samp": o.samp,
        "bias_model": bias[o.bias_model],
        "biasfwhm": o.biasfwhm,
        "biasreg": o.biasreg,
        "bias_levels": o.bias_levels,
        "tol": o.tol,
        "wp_reg": o.wp_reg,
        "affreg": names[o.affreg],
        "affine_mode": mode[o.affine_mode],
        "affine_weight": bool(o.affine_weight),
        "tpl_first": o.tpl_first,
        "tpl_affine": o.tpl_affine,
        "shoot_classes": o.shoot_classes,
        "noise": o.noise,
        "noise_seed": o.noise_seed,
        "est_noise": o.est_noise,
        "box": o.box,
        "ornlm": bool(o.ornlm),
        "ornlm_strength": o.ornlm_strength,
        "est_filtered": bool(o.est_filtered),
        "skullstripped": o.skullstripped,
        "sanlm": bool(o.sanlm),
        "sanlm_strength": o.sanlm_strength,
        "sanlm_rician": bool(o.sanlm_rician),
        "mrf": o.mrf,
        "cleanup": o.cleanup,
        "pve": bool(o.pve),
        "pve_gm_tol": o.pve_gm_tol,
        "pve_gm_vote": bool(o.pve_gm_vote),
        "pve_mrf": o.pve_mrf,
        "pve_head": bool(o.pve_head),
        "regstr": o.shoot.regstr,
        "reg_scale": o.shoot.reg_scale,
        "step_control": bool(o.shoot.step_control),
        "lowres": o.shoot.lowres,
        "nits": o.shoot.nits,
        "deform": bool(o.deform),
        "deform_regstr": o.deform_shoot.regstr,
        "deform_reg_scale": o.deform_shoot.reg_scale,
        "resegment": bool(o.resegment),
    }


def vol_unified_seg(src, templates, mat, template_mat, mask=None, affine=None,
                    affine_mode=None, affreg=None, affine_weight=None,
                    tpl_first=None, tpl_affine=None, shoot_classes=None,
                    ngaus=None, samp=None,
                    bias_model=None, biasfwhm=None, biasreg=None,
                    bias_levels=None, wp_reg=None,
                    tol=None, noise=None, noise_seed=None, est_noise=None,
                    box=None, ornlm=None, ornlm_strength=None,
                    est_filtered=None, skullstripped=None, sanlm=None,
                    sanlm_strength=None, sanlm_rician=None, mrf=None,
                    cleanup=None, pve=None, pve_gm_tol=None, pve_gm_vote=None,
                    pve_mrf=None, pve_head=None,
                    regstr=None, reg_scale=None, step_control=None,
                    lowres=None, nits=None,
                    deform=None, deform_templates=None, deform_regstr=None,
                    deform_reg_scale=None, resegment=None,
                    n_threads=None, int verbose=0, bint prob=True,
                    bint label=True, bint fractions=False, bint corrected=True,
                    bint bias=False, bint deformation=False,
                    bint inverse=False, bint affine_only=False, _report=None):
    """
    Unified segmentation of one image with geodesic shooting.

    The model of SPM's unified segmentation -- a mixture of Gaussians per
    class, a smooth bias field and class priors that are deformed onto the
    image -- with the priors taken from a shooting template series of six
    classes (GM, WM, CSF, bone, soft tissue, air) and deformed by geodesic
    shooting on a grid of increasing resolution.  Voxels that are zero or not
    finite carry no data and get their prior, so skull-stripped and defaced
    images can be segmented.

    Arrays are indexed ``[x, y, z]`` as nibabel returns them, and matrices
    are nibabel affines (0-based voxels to mm).

    Parameters
    ----------
    src : array_like, (X, Y, Z)
        The image.
    templates : sequence of 5 array_like, (X', Y', Z', 6)
        The shooting templates, coarse to fine, each with the six classes.
    mat, template_mat : array_like, (4, 4)
        Voxel-to-world matrices of the image and of the templates.
    mask : array_like, (X, Y, Z), optional
        Voxels where it is zero carry no data (lesions).
    affine : array_like, (4, 4), optional
        Image-to-template world mapping, used as ``affine_mode`` says:
        ``"estimate"`` (one more starting point of the registration),
        ``"refine"`` (the only starting point) or ``"fixed"`` (as it is).
    affreg : {"mni", "eastern", "subj", "rigid", "none"}, optional
        Regularisation of the affine registration.
    ngaus : sequence of 6 int, optional
        Gaussians per class.
    samp : float, optional
        Distance in mm of the voxels the parameters are estimated from.
    bias_model : {"spline", "dct"}, optional
        Basis functions of the bias field: cubic B-splines, or SPM's
        discrete cosine transform.
    biasfwhm, biasreg : float, optional
        Smoothness (FWHM in mm; 0: no bias correction; a value below twice
        ``samp`` is refused) and regularisation of the bias field.
    bias_levels : int, optional
        How often the knot spacing of the spline is halved, once per level of
        the shooting (0 to 4), until it is that of ``biasfwhm``: the bias
        field is estimated coarse to fine.  0 estimates the final spline from
        the start; the DCT always is.
    wp_reg : float, optional
        Holds the class weights near 1/6, as a multiple of the prior mass of
        a class.  0 estimates them freely as SPM does; large values fix them.
    tol : float, optional
        Stopping criterion of the EM steps.
    noise : float, optional
        Gaussian noise is added to the image the affine registration and the
        parameters are estimated from until its noise SD reaches this fraction
        of the intensity range; an image that is noisier already is left
        alone.  The segmentation is computed from the image without it (the
        filtered one with ``sanlm``).
    noise_seed : int, optional
        Seed of the added noise.
    affine_weight : bool, optional
        Weight the voxels of the affine registration by their class, 6 : 5 :
        4 : 3 : 2 : 1 for GM, WM, CSF, bone, soft tissue and air (CAT-SPM), so
        that the brain decides and not the head, whose layers can otherwise
        be matched one too far out (children: bone on the scalp, CSF on the
        skull, total intracranial volume 40% too large).
    tpl_first, tpl_affine : int, optional
        The shooting levels below ``tpl_first`` use that template instead of
        their own, and the affine registration uses template ``tpl_affine``
        of the resulting series.  Template 0 of a shooting series is very
        smooth.
    shoot_classes : int, optional
        Classes the last level of the shooting, that of the sharpest
        template, matches each by itself; the others count as one class
        there, so that their boundaries with each other exert no force.
        0 (default), or 5 and 6: all six, as on the levels before; 2: grey
        and white matter against everything else, as ``vol_shoot`` matches
        its two tissue maps; 3: CSF as well, with the head as one class.
        Merged classes are not held in place, the regulariser moves their
        boundaries back: with 2 an image with its skull loses outer CSF to
        bone and air (3-6% of the intracranial volume).
    est_noise : float, optional
        Noise added to the samples the parameters are estimated from, with an
        SD of this share of the white matter intensity; Rician for a
        magnitude image, Gaussian for one with values below zero.  The
        segmentation is computed without it.  A negative value (default) is
        CAT-SPM's 0.04 where the estimation uses the filtered image, and none
        otherwise; 0 switches it off.
    box : float, optional
        Estimate the parameters only inside the box of the templates, widened
        by this many mm; negative: the whole image.
    ornlm, ornlm_strength, est_filtered : optional
        Segment the image denoised by the noise-adaptive ORNLM filter
        (:func:`vol_ornlm_adaptive` with its defaults, as the CAT-SPM
        segmentation of CAT12 runs it) of the given strength.  On by
        default; ``ornlm=False`` segments the image as it is, which is the
        setting for unmasked R1 or MP2RAGE images, whose background the
        filter takes for tissue.  With ``est_filtered`` (default) the
        affine registration and the parameters use the filtered image too,
        with ``est_noise`` on top, as CAT-SPM does; ``est_filtered=False``
        estimates from the image as it came.  ``params["ornlm"]`` reports
        what the filter did.
    skullstripped : int, optional
        A skull-stripped image is segmented with the brain classes alone
        where it holds data and with none outside the brain; voxels without
        data that the brain encloses, or that ``mask`` took out, keep their
        prior.  -1 (default) decides from the image: it is stripped if
        fewer than half of the voxels where the registered templates have
        bone or soft tissue hold data (``params["head_coverage"]``, from
        the first affine registration; voxels beyond the template volume,
        where it has no head to compare with, do not count).  A stripped image is then registered
        a second time as a brain alone -- the voxels without data as an
        intensity of their own -- and that registration is kept if fewer
        than half of those voxels hold data under it too.  It does not
        decide whether the image is stripped: it would put a head on a
        background of zeros, cropped below the cerebellum, on the brain.
        0: never, 1: always (``head_coverage`` is then that of the second
        registration).
    sanlm, sanlm_strength, sanlm_rician : optional
        Segment the image denoised with the SANLM filter (its strength, and
        the Rician noise model).  The parameters are still estimated from the
        image as it came, whose noise gives the Gaussians their width; the
        class maps, the label map and the bias-corrected image come from the
        filtered one.
    mrf : float, optional
        Strength of the Markov random field cleanup of the class maps.
    cleanup : {0, 1, 2, 3}, optional
        SPM's cleanup of the brain classes (``clean_gwc``), after the MRF:
        grey and white matter, then CSF, that conditional dilation from white
        matter does not reach are removed.  The partial volume model follows
        it: where its mask of grey and white matter does not reach, ``label``
        and ``fractions`` hold neither, so that dura and vessels in the CSF
        are not read as mixtures with grey matter.  0 off (and no such
        limit), 1 light, 2 thorough, 3 (default) the light cleanup followed
        by CAT-SPM's brain-specific one, which moves thin grey and white
        matter to CSF, thin brain and what lies apart from its main body
        (eye balls) to bone, and thin bone inside the brain to CSF.
    pve : bool, optional
        Estimate partial volumes of CSF, GM and WM for the label map.
    pve_gm_tol : float, optional
        The intensity of pure grey matter of the partial volume model is
        held against an estimate from where grey matter lies: the voxels of
        the brain that the deformed templates call grey matter and that keep
        0.75 mm, and at least a voxel, from everything as dark as CSF and as
        bright as white matter.  If the two differ by more than this share
        of the way from pure CSF to pure white matter, the estimate replaces
        the value of the model (``params["pve_gm_corrected"]``).  With 0
        this test never replaces it, but ``pve_gm_vote`` still takes the
        middle of its three estimates: only with ``pve_gm_vote=False`` as
        well is the estimate reported (``params["pve_gm_spatial"]``) and
        nothing else.  A negative value does not compute it, and there is
        no vote then.
    pve_gm_vote : bool, optional
        The intensity of pure grey matter is the middle of three estimates:
        that of the partial volume model, the spatial one of ``pve_gm_tol``
        and one from the histogram of the brain alone
        (``params["pve_gm_hist"]``, 0 where it finds none).  They fail in
        different images: the model finds grey matter too dark in atrophy,
        the histogram fails where CSF dominates, the spatial estimate runs
        bright on motion scans and R1 maps.  Needs ``pve_gm_tol >= 0``;
        ``params["pve_gm_voted"]`` says whether it replaced the value of
        the model.
    pve_mrf : float, optional
        Markov random field inside the partial volume model (mean field, 10
        red-black sweeps over the six neighbours).  A positive value is its
        weight; a negative one gives a weight that follows the noise, up to
        its absolute value: 0 below a ratio of 0.06 of the noise SD of the
        pure voxels to the smaller tissue contrast, full from 0.15
        (``params["pve_mrf_weight"]``, ``params["pve_mrf_noise_contrast"]``).
        0 (default) switches it off.  The class maps do not change.  It
        needs 28 bytes per voxel of the image.
    pve_head : bool, optional
        Estimate partial volumes of bone, soft tissue and air (mixtures of
        soft tissue with bone and with air) for ``fractions`` as well.  Off by
        default: their fractions are then their posteriors.  Nothing else
        depends on it.
    regstr, reg_scale, lowres, nits : optional
        Settings of the shooting.
    step_control : bool, optional
        True (default): a Gauss-Newton step of the shooting is kept only if
        it does not lower the penalised log-likelihood of the image (with
        the parameters of the mixture held); otherwise it is halved, and if
        that does not help either, undone.  False takes every step, as CAT
        does, which lets the deformation run away where intensities do not
        separate two classes.  ``params["shooting"]`` counts the halved
        (``step_halvings``) and undone (``steps_reverted``) steps.
    deform : bool, optional
        Where ``y``, ``iy`` and ``jac`` come from.  True (default): a second
        registration, CAT's shooting (``CAT_VolShoot``) of the GM and WM of
        the label map onto ``deform_templates``, with ``deform_regstr`` and
        ``deform_reg_scale`` (CAT's setting: 0.5 and 1).  False: the
        registration of the segmentation itself, which matches the six class
        posteriors and compresses the cortical ribbon against the white
        matter.  The segmentation is the same either way unless
        ``resegment``.  The second registration adds 10-15 s.
    deform_templates : sequence of five arrays, optional
        The templates of that registration, coarse to fine, (X', Y', Z', n)
        on the grid of ``templates`` with GM and WM as their first two
        volumes: CAT's ``Template_*_GS``.  None: the GM and WM of
        ``templates``, which are smoother and give a deformation further from
        CAT's.
    deform_regstr, deform_reg_scale : float, optional
        Settings of the second registration.
    resegment : bool, optional
        Estimate the parameters once more and segment again with the priors
        that the second registration deforms.  Off by default.
    n_threads : int, optional
        Worker threads.
    verbose : int
        1 prints the stages and parameters, 2 every iteration.
    prob, label, fractions, corrected, bias, deformation, inverse : bool
        Which results to compute and return.
    affine_only : bool
        End after the affine registration (``CAT_UnifiedSegAffine``): of the
        results there is only ``params``, and of that only ``affine``,
        ``affine_mutual_information``, ``skullstripped``, ``head_coverage`` and
        the time are set.

    Keywords left at None keep the library default of
    ``CAT_UnifiedSegOptionsInit()`` (see :func:`vol_unified_seg_defaults`).
    ``_report`` is for :func:`cat_surf.cli.vol_unified_seg`: the file that
    ``-params`` writes, and the names of the image and the template in it.

    Returns
    -------
    dict
        ``prob``: (X, Y, Z, 6) uint8, class posteriors times 255;
        ``label``: (X, Y, Z) float32, 0 background, 1 CSF, 2 GM, 3 WM with
        partial volumes in between; ``fractions``: (X, Y, Z, 6) uint8, the
        fractions of the six classes times 255 (bone, soft tissue and air:
        their posteriors unless ``pve_head``); ``corrected``: the
        bias-corrected image; ``bias``: the bias field; ``y``: (X', Y', Z', 3)
        float32, for every template voxel the image voxel (0-based) it pulls
        from, with ``jac``, its Jacobian determinant; ``iy``: (X, Y, Z, 3),
        for every image voxel the template voxel it maps to (NaN where
        undefined); ``params``: the estimated parameters and a summary of the
        run.
    """
    cdef C.CAT_UnifiedSegOpts opts
    cdef C.CAT_UnifiedSegResult res
    cdef const float *tpl[5]
    cdef const float *dtpl[5]
    cdef const float **dtpl_ptr = NULL
    cdef int dims[3]
    cdef int tdims[3]
    cdef int k, ret, nb
    cdef double M[16]
    cdef double TM[16]
    cdef double A[16]
    cdef const double *aff_ptr = NULL
    cdef const unsigned char *mask_ptr = NULL
    cdef unsigned char *prob_ptr = NULL
    cdef unsigned char *pve_ptr = NULL
    cdef float *label_ptr = NULL
    cdef float *corr_ptr = NULL
    cdef float *bias_ptr = NULL
    cdef float *y_ptr = NULL
    cdef float *iy_ptr = NULL
    cdef float *jac_ptr = NULL

    C.CAT_UnifiedSegOptionsInit(&opts)
    if ngaus is not None:
        if len(ngaus) != 6:
            raise ValueError("ngaus must hold six values")
        for k in range(6):
            opts.ngaus[k] = int(ngaus[k])
    if samp is not None:
        opts.samp = float(samp)
    if bias_model is not None:
        if bias_model not in _USEG_BIAS:
            raise ValueError("bias_model must be 'spline' or 'dct'")
        opts.bias_model = _USEG_BIAS[bias_model]
    if biasfwhm is not None:
        opts.biasfwhm = float(biasfwhm)
    if biasreg is not None:
        opts.biasreg = float(biasreg)
    if bias_levels is not None:
        opts.bias_levels = int(bias_levels)
    if wp_reg is not None:
        opts.wp_reg = float(wp_reg)
    if tol is not None:
        opts.tol = float(tol)
    if affreg is not None:
        if affreg not in _USEG_AFFREG:
            raise ValueError("affreg must be mni, eastern, subj, rigid or none")
        opts.affreg = _USEG_AFFREG[affreg]
    if affine_mode is not None:
        if affine_mode not in _USEG_AFFINE:
            raise ValueError("affine_mode must be estimate, refine or fixed")
        opts.affine_mode = _USEG_AFFINE[affine_mode]
    if affine_weight is not None:
        opts.affine_weight = 1 if affine_weight else 0
    if tpl_first is not None:
        opts.tpl_first = int(tpl_first)
    if tpl_affine is not None:
        opts.tpl_affine = int(tpl_affine)
    if shoot_classes is not None:
        opts.shoot_classes = int(shoot_classes)
    if noise is not None:
        opts.noise = float(noise)
    if noise_seed is not None:
        opts.noise_seed = int(noise_seed)
    if est_noise is not None:
        opts.est_noise = float(est_noise)
    if box is not None:
        opts.box = float(box)
    if ornlm is not None:
        opts.ornlm = 1 if ornlm else 0
    if ornlm_strength is not None:
        opts.ornlm_strength = float(ornlm_strength)
    if skullstripped is not None:
        opts.skullstripped = int(skullstripped)
    if est_filtered is not None:
        opts.est_filtered = 1 if est_filtered else 0
    if sanlm is not None:
        opts.sanlm = 1 if sanlm else 0
    if sanlm_strength is not None:
        opts.sanlm_strength = float(sanlm_strength)
    if sanlm_rician is not None:
        opts.sanlm_rician = 1 if sanlm_rician else 0
    if mrf is not None:
        opts.mrf = float(mrf)
    if cleanup is not None:
        opts.cleanup = int(cleanup)
    if pve is not None:
        opts.pve = 1 if pve else 0
    if pve_gm_tol is not None:
        opts.pve_gm_tol = float(pve_gm_tol)
    if pve_gm_vote is not None:
        opts.pve_gm_vote = 1 if pve_gm_vote else 0
    if pve_mrf is not None:
        opts.pve_mrf = float(pve_mrf)
    if pve_head is not None:
        opts.pve_head = 1 if pve_head else 0
    if regstr is not None:
        opts.shoot.regstr = float(regstr)
    if reg_scale is not None:
        opts.shoot.reg_scale = float(reg_scale)
    if step_control is not None:
        opts.shoot.step_control = 1 if step_control else 0
    if lowres is not None:
        opts.shoot.lowres = float(lowres)
    if nits is not None:
        opts.shoot.nits = int(nits)
    if deform is not None:
        opts.deform = 1 if deform else 0
    if deform_regstr is not None:
        opts.deform_shoot.regstr = float(deform_regstr)
    if deform_reg_scale is not None:
        opts.deform_shoot.reg_scale = float(deform_reg_scale)
    if resegment is not None:
        opts.resegment = 1 if resegment else 0
    if n_threads is not None:
        opts.n_threads = int(n_threads)
    opts.verbose = verbose

    img = np.asfortranarray(src, dtype=np.float32)
    if img.ndim != 3:
        raise ValueError("src must be a 3-D array")
    if len(templates) != 5:
        raise ValueError("templates must hold the five shooting templates")
    tarrs = []
    for t in templates:
        t = np.asarray(t)
        if t.ndim != 4 or t.shape[3] != 6:
            raise ValueError("each template must be (X, Y, Z, 6)")
        ta = np.asfortranarray(t, dtype=np.float32)
        if tarrs and ta.shape != tarrs[0].shape:
            raise ValueError("the templates differ in size")
        tarrs.append(ta)
    for k in range(3):
        dims[k] = img.shape[k]
        tdims[k] = tarrs[0].shape[k]
    for k in range(5):
        tpl[k] = <const float *>cnp.PyArray_DATA(tarrs[k])
    darrs = []
    if deform_templates is not None:
        if len(deform_templates) != 5:
            raise ValueError("deform_templates must hold five templates")
        for t in deform_templates:
            t = np.asarray(t)
            if t.ndim != 4 or t.shape[3] < 2 or t.shape[:3] != tarrs[0].shape[:3]:
                raise ValueError("each of deform_templates must be (X', Y', Z', n >= 2) "
                                 "on the grid of the templates")
            darrs.append(np.asfortranarray(t, dtype=np.float32))
        for k in range(5):
            dtpl[k] = <const float *>cnp.PyArray_DATA(darrs[k])
        dtpl_ptr = dtpl

    m = np.ascontiguousarray(mat, dtype=np.float64).reshape(-1)
    tm = np.ascontiguousarray(template_mat, dtype=np.float64).reshape(-1)
    if m.size != 16 or tm.size != 16:
        raise ValueError("mat and template_mat must be 4x4")
    for k in range(16):
        M[k] = m[k]
        TM[k] = tm[k]
    if affine is not None:
        a = np.ascontiguousarray(affine, dtype=np.float64).reshape(-1)
        if a.size != 16:
            raise ValueError("affine must be 4x4")
        for k in range(16):
            A[k] = a[k]
        aff_ptr = A
    elif opts.affine_mode != C.CAT_USEG_AFFINE_ESTIMATE:
        raise ValueError("affine_mode 'refine' and 'fixed' need an affine matrix")
    msk = None
    if mask is not None:
        # as the binary: a mask value that is not finite marks no data
        msk = np.asarray(mask)
        if msk.dtype.kind == "f":
            msk = (msk != 0) & np.isfinite(msk)
        else:
            msk = msk != 0
        msk = np.asfortranarray(msk, dtype=np.uint8)
        if msk.shape != img.shape:
            raise ValueError("mask must be on the grid of src")
        mask_ptr = <const unsigned char *>cnp.PyArray_DATA(msk)

    shape = tuple(img.shape)
    tshape = tuple(tarrs[0].shape[:3])
    if affine_only:
        prob = label = fractions = corrected = bias = deformation = inverse = False
    out = {}
    if prob:
        out["prob"] = np.empty(shape + (6,), dtype=np.uint8, order="F")
        prob_ptr = <unsigned char *>cnp.PyArray_DATA(out["prob"])
    if label:
        out["label"] = np.empty(shape, dtype=np.float32, order="F")
        label_ptr = <float *>cnp.PyArray_DATA(out["label"])
    if fractions:
        out["fractions"] = np.empty(shape + (6,), dtype=np.uint8, order="F")
        pve_ptr = <unsigned char *>cnp.PyArray_DATA(out["fractions"])
    if corrected:
        out["corrected"] = np.empty(shape, dtype=np.float32, order="F")
        corr_ptr = <float *>cnp.PyArray_DATA(out["corrected"])
    if bias:
        out["bias"] = np.empty(shape, dtype=np.float32, order="F")
        bias_ptr = <float *>cnp.PyArray_DATA(out["bias"])
    if deformation:
        out["y"] = np.empty(tshape + (3,), dtype=np.float32, order="F")
        out["jac"] = np.empty(tshape, dtype=np.float32, order="F")
        y_ptr = <float *>cnp.PyArray_DATA(out["y"])
        jac_ptr = <float *>cnp.PyArray_DATA(out["jac"])
    if inverse:
        out["iy"] = np.empty(shape + (3,), dtype=np.float32, order="F")
        iy_ptr = <float *>cnp.PyArray_DATA(out["iy"])

    if affine_only:
        ret = C.CAT_UnifiedSegAffine(<const float *>cnp.PyArray_DATA(img), dims,
                                     M, tpl, tdims, TM, mask_ptr, aff_ptr,
                                     &opts, &res)
    else:
        ret = C.CAT_UnifiedSegEx(<const float *>cnp.PyArray_DATA(img), dims, M, tpl,
                                 tdims, TM, dtpl_ptr, mask_ptr, aff_ptr, &opts,
                                 prob_ptr, label_ptr, pve_ptr, corr_ptr, bias_ptr,
                                 y_ptr, iy_ptr, jac_ptr, &res)
    if ret == 1:
        raise ValueError("vol_unified_seg: invalid input (grids, matrices or options)")
    if ret == 2:
        raise MemoryError("vol_unified_seg: out of memory")
    if ret:
        raise RuntimeError("vol_unified_seg: the estimation failed "
                           "(too few voxels with data, or a degenerate model)")

    nb = res.bias_dims[0] * res.bias_dims[1] * res.bias_dims[2] if res.bias_coef != NULL else 0
    coef = np.empty(nb, dtype=np.float64)
    for k in range(nb):
        coef[k] = res.bias_coef[k]
    out["params"] = {
        "classes": list(_USEG_CLASSES),
        "affine": np.array([res.affine[k] for k in range(16)]).reshape(4, 4),
        "affine_mutual_information": res.affine_ll,
        "lkp": [res.lkp[k] for k in range(res.n_gauss)],
        "mg": [res.mg[k] for k in range(res.n_gauss)],
        "mn": [res.mn[k] for k in range(res.n_gauss)],
        "vr": [res.vr[k] for k in range(res.n_gauss)],
        "wp": [res.wp[k] for k in range(6)],
        "ll": res.ll,
        "n_samples": res.n_samples,
        "bias_model": "dct" if res.bias_model == C.CAT_USEG_BIAS_DCT else "spline",
        "bias_coef": (coef.reshape((res.bias_dims[0], res.bias_dims[1],
                                    res.bias_dims[2]), order="F")
                      if nb else None),
        "intensity_range": [res.intensity_range[0], res.intensity_range[1]],
        "noise_estimated": res.noise_estimated,
        "noise_added": res.noise_added,
        "ornlm": {"noise_to_signal": res.ornlm_nsr, "h": res.ornlm_h,
                  "weight": res.ornlm_weight},
        "skullstripped": bool(res.skullstripped),
        "head_coverage": res.head_coverage,
        "est_noise_sd": res.est_noise_sd,
        "est_noise_ref": res.est_noise_ref,
        "est_noise_type": ("none" if not res.est_noise_sd > 0 else
                           "rician" if res.est_noise_rician else "gaussian"),
        "pve_done": bool(res.pve_done),
        "pve_head_done": bool(res.pve_head_done),
        "pve_mean": [res.pve_mean[k] for k in range(3)],
        "pve_sd": res.pve_sd,
        "pve_gm_fit": res.pve_gm_fit,
        "pve_gm_spatial": res.pve_gm_spatial,
        "pve_gm_volume_ml": res.pve_gm_volume,
        "pve_gm_corrected": bool(res.pve_gm_corrected),
        "pve_gm_voted": bool(res.pve_gm_voted),
        "pve_gm_hist": res.pve_gm_hist,
        "pve_mrf_weight": res.pve_mrf_weight,
        "pve_mrf_noise_contrast": res.pve_mrf_nsr,
        "volume_ml": [res.volume[k] for k in range(6)],
        "volume_pve_ml": [res.pve_volume[k] for k in range(6)],
        "shooting": {
            "iterations": res.shoot.iterations,
            "level_iterations": [res.shoot.level_iterations[k] for k in range(5)],
            "det_min": res.shoot.det_min,
            "det_max": res.shoot.det_max,
            "hotspot_corrections": res.shoot.hotspot_corrections,
            "step_halvings": res.shoot.step_halvings,
            "steps_reverted": res.shoot.steps_reverted,
        },
        "deformation": ({
            "from_label": True,
            "iterations": res.deform_shoot.iterations,
            "level_iterations": [res.deform_shoot.level_iterations[k] for k in range(5)],
            "det_min": res.deform_shoot.det_min,
            "det_max": res.deform_shoot.det_max,
            "hotspot_corrections": res.deform_shoot.hotspot_corrections,
        } if res.deform else {"from_label": False}),
        "time_s": {"filter": res.time_filter, "affine": res.time_affine,
                   "estimation": res.time_fit, "segmentation": res.time_write,
                   "deformation": res.time_deform, "total": res.time_total},
    }
    ret = 0
    if _report is not None:
        file_name, image_name, template_name = [os.fsencode(n) for n in _report]
        ret = C.CAT_UnifiedSegWriteJson(file_name, &res, &opts, image_name, template_name)
    C.CAT_UnifiedSegResultFree(&res)
    if ret:
        raise OSError(f"cannot write {os.fsdecode(file_name)}")
    return out


# ===================================================================
# Input checks shared by the LAS and partition wrappers
#
# libCAT trusts its callers: a shape that does not match reads past the
# end of an array, a voxel size or a length that is not finite is turned
# into a voxel count by an undefined conversion, and CAT_Las.c and
# CAT_Partition.c allocate with SAFE_MALLOC, which ends the process.
# What can be checked is therefore checked here, before the call.
# ===================================================================
_INT_MAX = 2147483647


def _real_volume(arr, name):
    """A 3-D array of real numbers as float32 in Fortran order."""
    a = np.asarray(arr)
    if a.dtype.kind not in "biuf":
        raise TypeError(f"{name} must hold real numbers, not {a.dtype}")
    if a.ndim != 3:
        raise ValueError(f"{name} must be a 3-D array, not {a.ndim}-D")
    if a.size == 0:
        raise ValueError(f"{name} is empty")
    if max(a.shape) > _INT_MAX:
        raise ValueError(f"{name} is too large")
    return np.asfortranarray(a, dtype=np.float32)


def _label_volume(arr, name, dtype, shape=None, grid="the image"):
    """A 3-D array of integer labels that fit ``dtype``, in Fortran order."""
    a = np.asarray(arr)
    limit = int(np.iinfo(dtype).max)
    if a.ndim != 3:
        raise ValueError(f"{name} must be a 3-D array, not {a.ndim}-D")
    if a.size == 0:
        raise ValueError(f"{name} is empty")
    if max(a.shape) > _INT_MAX:
        raise ValueError(f"{name} is too large")
    if shape is not None and tuple(a.shape) != tuple(shape):
        raise ValueError(f"{name} must be on the grid of {grid}: "
                         f"{tuple(a.shape)} against {tuple(shape)}")
    if a.dtype.kind == "b":
        a = a.astype(dtype)
    elif a.dtype.kind == "f":
        if not np.isfinite(a).all() or (a != np.rint(a)).any():
            raise ValueError(f"{name} must hold integers, not fractions or "
                             "non-finite values")
    elif a.dtype.kind not in "iu":
        raise TypeError(f"{name} must hold integers, not {a.dtype}")
    if a.min() < 0 or a.max() > limit:
        raise ValueError(f"{name} must hold values from 0 to {limit}")
    return np.asfortranarray(a, dtype=dtype)


def _voxel_size(voxelsize):
    """Three finite voxel sizes > 0 as floats."""
    try:
        v = [float(x) for x in voxelsize]
    except (TypeError, ValueError):
        raise ValueError("voxelsize must hold three numbers (mm)") from None
    if len(v) != 3 or not all(np.isfinite(x) and x > 0.0 for x in v):
        raise ValueError("voxelsize must hold three finite values > 0 (mm), "
                         f"not {tuple(v)}")
    return v


def _finite(name, value):
    """A keyword value as a finite float.  Text is no number here: float()
    would read "0.5", and a string of digits given for three values would
    be taken apart into its characters."""
    if isinstance(value, (str, bytes, bytearray)):
        raise ValueError(f"{name} must be a number, not text")
    try:
        v = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a number") from None
    if not np.isfinite(v):
        raise ValueError(f"{name} must be a finite number, not {v}")
    return v


def _steps_fit(name, mm, vx):
    """Refuse a length whose count of voxels would overflow an int in C."""
    if mm / min(vx) > 1e9:
        raise ValueError(f"{name} of {mm:g} mm is too large for voxels of "
                         f"{min(vx):g} mm")


def _positions(iy, name="iy"):
    """Positions per voxel as float32 (X, Y, Z, 3) in Fortran order."""
    y = np.asarray(iy)
    if y.dtype.kind not in "iuf":
        raise TypeError(f"{name} must hold real numbers, not {y.dtype}")
    if y.ndim == 5 and y.shape[3] == 1:
        y = y[:, :, :, 0, :]        # as a NIfTI vector image stores it
    if y.ndim != 4 or y.shape[3] != 3:
        raise ValueError(f"{name} must be (X, Y, Z, 3): three positions per "
                         f"voxel, not {tuple(y.shape)}")
    if y.size == 0:
        raise ValueError(f"{name} is empty")
    return np.asfortranarray(y, dtype=np.float32)


def _matrix44(mat, name):
    """A finite 4x4 matrix as 16 floats, row by row."""
    m = np.asarray(mat, dtype=np.float64)
    if m.shape != (4, 4):
        raise ValueError(f"{name} must be a 4x4 matrix, not {tuple(m.shape)}")
    if not np.isfinite(m).all():
        raise ValueError(f"{name} holds non-finite values")
    return m.reshape(-1)


# ===================================================================
# Local adaptive segmentation  (mirrors CAT_VolLas)
# ===================================================================

# The one default of CAT_VolLas that is not in the library: LASstr of the
# simplified LAS is a plain argument of CAT_LasSimple(), and its default is
# set in Progs/CAT_VolLas.c ("static double lasstr").  The smoke test compares
# the two.
_LAS_SIMPLE_LASSTR = 1.0

#: Values of the sample map of :func:`vol_las`; ``region`` is added to ``gm``.
LAS_SAMPLES = {
    "csf": int(C.CAT_LAS_SAMPLE_CSF),
    "gm": int(C.CAT_LAS_SAMPLE_GM),
    "wm": int(C.CAT_LAS_SAMPLE_WM),
    "region": int(C.CAT_LAS_SAMPLE_REGION),
}

cdef dict _las_struct_read(const C.CAT_LasOptions *o):
    """The fields of the options of CAT_Las() under the names of the keywords."""
    return {
        "peaks": [o.peaks[0], o.peaks[1], o.peaks[2]],
        "strength": o.strength,
        "fwhm_wm": o.fwhm_wm,
        "fwhm_gm": o.fwhm_gm,
        "fwhm_csf": o.fwhm_csf,
        "res": o.res,
        "pure": o.pure,
        "grad_wm": o.grad_wm,
        "grad_gm": o.grad_gm,
        "div_pct": o.div_pct,
        "support": o.support,
        "subcortical": o.subcortical,
        "sub_max": o.sub_max,
        "grad_hom": o.grad_hom,
        "hold_peaks": bool(o.hold_peaks),
    }


cdef void _las_struct_fill(C.CAT_LasOptions *opt, dict o):
    """The options of :func:`_las_options` as CAT_Las() takes them."""
    cdef int k
    C.CAT_LasOptionsInit(opt)
    for k in range(3):
        opt.peaks[k] = o["peaks"][k]
    opt.strength = o["strength"]
    opt.fwhm_wm = o["fwhm_wm"]
    opt.fwhm_gm = o["fwhm_gm"]
    opt.fwhm_csf = o["fwhm_csf"]
    opt.res = o["res"]
    opt.pure = o["pure"]
    opt.grad_wm = o["grad_wm"]
    opt.grad_gm = o["grad_gm"]
    opt.div_pct = o["div_pct"]
    opt.support = o["support"]
    opt.subcortical = o["subcortical"]
    opt.sub_max = o["sub_max"]
    opt.grad_hom = o["grad_hom"]
    opt.hold_peaks = o["hold_peaks"]


def vol_las_defaults():
    """
    The defaults of :func:`vol_las` and :func:`vol_las_simple`.

    Returns
    -------
    dict
        One entry per keyword that :func:`vol_las` leaves to
        ``CAT_LasOptionsInit()`` when it is None, and ``lasstr``, the default
        of ``CAT_VolLas -lasstr`` that :func:`vol_las_simple` uses.
    """
    cdef C.CAT_LasOptions o
    C.CAT_LasOptionsInit(&o)
    d = _las_struct_read(&o)
    d["lasstr"] = _LAS_SIMPLE_LASSTR
    return d


def _las_options(peaks=None, strength=None, fwhm_wm=None, fwhm_gm=None,
                 fwhm_csf=None, res=None, pure=None, grad_wm=None,
                 grad_gm=None, div_pct=None, support=None, subcortical=None,
                 sub_max=None, grad_hom=None, hold_peaks=None, lasstr=None):
    """
    The options of the LAS with the library defaults for those left at None,
    checked as ``CAT_VolLas`` checks its arguments (and for finite values,
    which it does not check everywhere).
    """
    o = vol_las_defaults()
    given = dict(strength=strength, fwhm_wm=fwhm_wm, fwhm_gm=fwhm_gm,
                 fwhm_csf=fwhm_csf, res=res, pure=pure, grad_wm=grad_wm,
                 grad_gm=grad_gm, div_pct=div_pct, support=support,
                 sub_max=sub_max, grad_hom=grad_hom, lasstr=lasstr)
    for name, value in given.items():
        if value is not None:
            o[name] = _finite(name, value)
    if hold_peaks is not None:
        o["hold_peaks"] = bool(hold_peaks)
    if peaks is not None:
        if isinstance(peaks, (str, bytes, bytearray)):
            raise ValueError("peaks must hold three numbers: CSF, GM, WM")
        try:
            p = [_finite("peaks", v) for v in peaks]
        except TypeError:
            raise ValueError("peaks must hold three numbers: CSF, GM, WM") from None
        if len(p) != 3:
            raise ValueError("peaks must hold three numbers: CSF, GM, WM")
        o["peaks"] = p
    if subcortical is not None:
        if _finite("subcortical", subcortical) not in (0.0, 1.0, 2.0):
            raise ValueError("subcortical must be 0, 1 or 2")
        o["subcortical"] = int(subcortical)

    if not 0.0 <= o["strength"] <= 1.0:
        raise ValueError("strength must be between 0 and 1")
    if not (o["fwhm_wm"] > 0.0 and o["fwhm_gm"] > 0.0 and o["fwhm_csf"] >= 0.0):
        raise ValueError("fwhm_wm and fwhm_gm must be > 0 and fwhm_csf >= 0")
    if not 0.0 < o["pure"] <= 0.5:
        raise ValueError("pure must be above 0 and at most 0.5")
    if not (o["res"] > 0.0 and o["support"] > 0.0):
        raise ValueError("res and support must be > 0")
    if not 0.0 < o["sub_max"] < 1.0:
        raise ValueError("sub_max must lie between 0 and 1")
    if any(p < 0.0 for p in o["peaks"]):
        raise ValueError("peaks must be three numbers >= 0")
    return o


def _las_struct(**keywords):
    """
    The options that reach ``CAT_Las()`` for the keywords of :func:`vol_las`,
    read back from the C struct.  For the smoke test: a keyword must arrive
    in the field of its name and in no other.
    """
    cdef C.CAT_LasOptions opt
    _las_struct_fill(&opt, _las_options(**keywords))
    return _las_struct_read(&opt)


def vol_las(src, label, voxelsize, atlas=None, peaks=None, strength=None,
            fwhm_wm=None, fwhm_gm=None, fwhm_csf=None, res=None, pure=None,
            grad_wm=None, grad_gm=None, div_pct=None, support=None,
            subcortical=None, sub_max=None, grad_hom=None, hold_peaks=None,
            bint las=True,
            bint global_=False, bint fields=False, bint samples=False,
            bint verbose=False):
    """
    Local adaptive segmentation (LAS): local intensity normalisation of a
    T1-weighted image from a label map (``CAT_Las``).

    The image is mapped piecewise linearly onto the scale background 0, CSF
    1/3, GM 2/3, WM 1, through levels of the three tissues that vary over the
    image.  The levels are averaged from samples: voxels the label map calls
    a pure tissue that lie neither on an edge nor on a thin structure.  The
    white matter level is estimated first, those of grey matter and CSF as
    ratios to it.  Inputs are what :func:`vol_unified_seg` returns as
    ``corrected`` and ``label``.

    Every option left at ``None`` keeps the default of the C library
    (:func:`vol_las_defaults`).

    Parameters
    ----------
    src : array_like, (X, Y, Z)
        Bias-corrected T1-weighted image.  Voxels that are not finite or
        not above 0 are no samples and map to 0.
    label : array_like, (X, Y, Z)
        Label map on the grid of ``src``: 0 background, 1 CSF, 2 GM, 3 WM,
        with partial volumes in between.  Values above ``3 + pure`` are no
        samples (the code 4 of white matter hyperintensities in a label map
        of CAT); a map that lies there with more than 10% of its voxels from
        0.5 on is refused (``ValueError``).
    voxelsize : sequence of 3 floats
        Voxel size in mm, along the axes of the arrays.
    atlas : array_like, (X, Y, Z), optional
        CAT's atlas of major structures (``cat.nii``: 5/6 basal ganglia,
        9/10 thalamus) on the grid of ``src``, e.g. from
        :func:`vol_las_atlas_to_image`.  Needed for, and only used with,
        ``subcortical=1``.
    peaks : sequence of 3 floats, optional
        Intensity of pure CSF, GM and WM in the image, e.g.
        ``params["pve_mean"]`` of :func:`vol_unified_seg`; 0: the median of
        the samples of that tissue.
    strength : float, optional
        0: the global mapping through the three peaks, 1: the local levels,
        in between: their geometric blend.
    fwhm_wm, fwhm_gm, fwhm_csf : float, optional
        FWHM in mm of the kernels that average the samples of white matter,
        of grey matter and of CSF (``fwhm_csf`` 0: the global CSF level times
        the relative white matter level).
    res : float, optional
        Voxel size in mm of the grid the levels are estimated on.
    pure : float, optional
        Half width of the label window of a pure tissue around 1, 2 and 3.
    grad_wm, grad_gm : float, optional
        Largest relative gradient per mm of a white matter sample, and of a
        grey matter or CSF sample (<= 0: no limit).
    div_pct : float, optional
        Percentile of the absolute divergence of the gradient direction
        within the brain above which a voxel is no sample (<= 0 or >= 100:
        no limit).
    support : float, optional
        Gaussian-weighted volume of samples in mm^3 a local level needs; with
        less, kernels of twice the width and finally the global level take
        over.
    subcortical : {0, 1, 2}, optional
        Grey matter samples of the deep nuclei: 0 none, 1 thalamus and basal
        ganglia of ``atlas``, 2 any homogeneous tissue labelled between grey
        and white matter.
    sub_max : float, optional
        With ``subcortical``: tissue up to this share of the way from the
        global grey to the white matter level is a sample.
    grad_hom : float, optional
        With ``subcortical=2``: largest relative gradient per mm of
        homogeneous tissue.
    hold_peaks : bool, optional
        Scale the local levels of a tissue so that the median of its samples
        is the peak given with ``peaks``.
    las, global_, fields, samples : bool
        The outputs to compute and return: the locally normalised image
        (default), the image divided by the relative white matter level and
        mapped through the global peaks, the three local levels, and the
        sample map.
    verbose : bool
        Print the peaks, the sample volumes and the range of the levels.
        The library prints to the C ``stdout``, which
        ``contextlib.redirect_stdout`` does not capture.

    Returns
    -------
    dict
        ``las``, ``global`` : ndarray, (X, Y, Z), float32
            Only those asked for.
        ``fields`` : ndarray, (X, Y, Z, 3), float32
            The local levels of CSF, GM and WM in the units of ``src``.
        ``samples`` : ndarray, (X, Y, Z), uint8
            The voxels the levels were estimated from, coded as
            :data:`LAS_SAMPLES` says (1 CSF, 2 GM, 3 WM; ``region`` is added
            to a grey matter sample that ``subcortical`` made one).
        ``info`` : dict
            ``peaks`` (CSF, GM, WM in use), ``background``, ``sample_ml``
            (weighted sample volume per tissue), ``region_ml``,
            ``guards_off`` (per tissue: the gradient and divergence limits
            left too few samples and were dropped), ``level_min``,
            ``level_max`` (local level relative to the global one, over the
            voxels with a label >= 0.5), ``level_sd`` (SD of the logarithm of
            that ratio) and ``div_limit``.

    Raises
    ------
    ValueError
        Arrays that do not share a grid, a voxel size or an option that is
        not finite or out of range, ``subcortical=1`` without ``atlas``.
    RuntimeError
        A tissue has no samples, or the intensities do not increase from CSF
        to GM to WM (T1 contrast is required).
    """
    cdef C.CAT_LasOptions opt
    cdef C.CAT_LasResult est
    cdef int dims[3]
    cdef double vx[3]
    cdef int k, rc
    cdef const unsigned char *atlas_ptr = NULL
    cdef float *las_ptr = NULL
    cdef float *global_ptr = NULL
    cdef float *fields_ptr = NULL
    cdef unsigned char *samples_ptr = NULL

    o = _las_options(peaks=peaks, strength=strength, fwhm_wm=fwhm_wm,
                     fwhm_gm=fwhm_gm, fwhm_csf=fwhm_csf, res=res, pure=pure,
                     grad_wm=grad_wm, grad_gm=grad_gm, div_pct=div_pct,
                     support=support, subcortical=subcortical,
                     sub_max=sub_max, grad_hom=grad_hom, hold_peaks=hold_peaks)
    img = _real_volume(src, "src")
    lab = _real_volume(label, "label")
    if lab.shape != img.shape:
        raise ValueError("label must be on the grid of src: "
                         f"{lab.shape} against {img.shape}")
    vs = _voxel_size(voxelsize)
    for name in ("res", "fwhm_wm", "fwhm_gm", "fwhm_csf"):
        _steps_fit(name, o[name], vs)
    atl = None
    if atlas is not None:
        atl = _label_volume(atlas, "atlas", np.uint8, img.shape, "src")
        atlas_ptr = <const unsigned char *>cnp.PyArray_DATA(atl)
    elif o["subcortical"] == 1:
        raise ValueError("subcortical=1 needs the atlas on the grid of src")

    _las_struct_fill(&opt, o)
    opt.verbose = 1 if verbose else 0
    for k in range(3):
        dims[k] = img.shape[k]
        vx[k] = vs[k]

    shape = tuple(img.shape)
    out = {}
    if las:
        out["las"] = np.empty(shape, dtype=np.float32, order="F")
        las_ptr = <float *>cnp.PyArray_DATA(out["las"])
    if global_:
        out["global"] = np.empty(shape, dtype=np.float32, order="F")
        global_ptr = <float *>cnp.PyArray_DATA(out["global"])
    if fields:
        out["fields"] = np.empty(shape + (3,), dtype=np.float32, order="F")
        fields_ptr = <float *>cnp.PyArray_DATA(out["fields"])
    if samples:
        out["samples"] = np.empty(shape, dtype=np.uint8, order="F")
        samples_ptr = <unsigned char *>cnp.PyArray_DATA(out["samples"])

    rc = C.CAT_Las(<const float *>cnp.PyArray_DATA(img),
                   <const float *>cnp.PyArray_DATA(lab), atlas_ptr, dims, vx,
                   &opt, las_ptr, global_ptr, fields_ptr, samples_ptr, &est)
    if opt.verbose:
        # C stdout is block-buffered in a pipe: without this the lines of
        # the library appear after everything Python has printed
        fflush(stdout)
    if rc == 1:
        raise ValueError("vol_las: CAT_Las() refused its arguments (an option "
                         "or the voxel size is out of range, or most of the "
                         "label map lies above 3)")
    if rc:
        raise RuntimeError("vol_las: a tissue has no samples, or the "
                           "intensities do not increase from CSF to GM to WM "
                           "(T1 contrast is required)")
    out["info"] = {
        "peaks": [est.peaks[k] for k in range(3)],
        "background": est.background,
        "sample_ml": [est.sample_ml[k] for k in range(3)],
        "region_ml": est.region_ml,
        "guards_off": [bool(est.guards_off[k]) for k in range(3)],
        "level_min": [est.level_min[k] for k in range(3)],
        "level_max": [est.level_max[k] for k in range(3)],
        "level_sd": [est.level_sd[k] for k in range(3)],
        "div_limit": est.div_limit,
    }
    return out


def _class_volume(arr, name, shape):
    """A tissue class as uint8 0..255 on the grid of the image."""
    a = np.asarray(arr)
    if a.dtype.kind == "f":
        raise TypeError(f"{name} must be a class map of 0..255 (uint8) or a "
                        "boolean mask, not floating point: scale "
                        "probabilities by 255 and round them")
    c = _label_volume(a, name, np.uint8, shape, "src")
    if a.dtype.kind == "b":
        c = c * np.uint8(255)
    return np.asfortranarray(c)


def vol_las_simple(src, cls_gm, cls_wm, cls_csf, peaks=None, lasstr=None,
                   bint las=True, bint fields=False):
    """
    The simplified LAS of CAT12, ``cat_main_LASsimple.m``, step by step
    (``CAT_LasSimple``).

    One field per tissue from the voxels of its class, in single precision
    and counted in voxels as in MATLAB: the field of the class intensities,
    outliers against it dropped, the field made again, smoothed by
    ``4 * (1 - lasstr)`` voxels and scaled to the peak; then the piecewise
    linear mapping.  It has no voxel size.  :func:`vol_las` is the estimator
    to prefer; this one is kept for comparison with CAT12.

    Parameters
    ----------
    src : array_like, (X, Y, Z)
        Bias-corrected image.  It must be finite: one NaN or Inf inside the
        brain changes the result far around it without an error
        (``CAT_VolLas`` never meets one, its reader returns them as 0).
    cls_gm, cls_wm, cls_csf : array_like, (X, Y, Z)
        The classes as 0..255 (``prob[..., 0]``, ``prob[..., 1]`` and
        ``prob[..., 2]`` of :func:`vol_unified_seg`) or as boolean masks.  A
        voxel belongs to a class above 128.
    peaks : sequence of 3 floats, optional
        Intensity of CSF, GM and WM -- in that order, which is not that of
        the classes; a value that is not > 0, or ``None``: the median of the
        class.
    lasstr : float, optional
        ``LASstr`` of the MATLAB function.  ``None``: the default of
        ``CAT_VolLas -lasstr`` (:func:`vol_las_defaults`).
    las, fields : bool
        The outputs to compute and return; at least one.

    Returns
    -------
    dict
        ``las`` : ndarray, (X, Y, Z), float32
            The locally normalised image: CSF 1/3, GM 2/3, WM 1.
        ``fields`` : ndarray, (X, Y, Z, 3), float32
            The fields of the darkest, the middle and the brightest tissue.

    Raises
    ------
    ValueError, TypeError
        Arrays that do not share a grid, classes that are not 0..255, a
        non-finite image or option.
    RuntimeError
        A class has no voxels above 128, or no field could be made from it.
    """
    cdef int dims[3]
    cdef double pk[3]
    cdef const double *pk_ptr = NULL
    cdef int k, rc
    cdef float *las_ptr = NULL
    cdef float *fields_ptr = NULL

    if not las and not fields:
        raise ValueError("vol_las_simple: no output requested (las or fields)")
    o = _las_options(peaks=peaks, lasstr=lasstr)
    img = _real_volume(src, "src")
    if not np.isfinite(img).all():
        raise ValueError("src holds non-finite values, which CAT_LasSimple() "
                         "does not handle; set them to 0, as CAT_VolLas "
                         "reads them")
    shape = tuple(img.shape)
    gm = _class_volume(cls_gm, "cls_gm", shape)
    wm = _class_volume(cls_wm, "cls_wm", shape)
    csf = _class_volume(cls_csf, "cls_csf", shape)
    for k in range(3):
        dims[k] = img.shape[k]
    if peaks is not None:
        for k in range(3):
            pk[k] = o["peaks"][k]
        pk_ptr = pk

    out = {}
    if las:
        out["las"] = np.empty(shape, dtype=np.float32, order="F")
        las_ptr = <float *>cnp.PyArray_DATA(out["las"])
    if fields:
        out["fields"] = np.empty(shape + (3,), dtype=np.float32, order="F")
        fields_ptr = <float *>cnp.PyArray_DATA(out["fields"])

    rc = C.CAT_LasSimple(<const float *>cnp.PyArray_DATA(img),
                         <const unsigned char *>cnp.PyArray_DATA(gm),
                         <const unsigned char *>cnp.PyArray_DATA(wm),
                         <const unsigned char *>cnp.PyArray_DATA(csf),
                         dims, pk_ptr, o["lasstr"], las_ptr, fields_ptr)
    if rc == 1:
        raise ValueError("vol_las_simple: CAT_LasSimple() refused its arguments")
    if rc:
        raise RuntimeError("vol_las_simple: a class has no voxels above 128 "
                           "of 255 or no level above 0, no field could be "
                           "made from it, or the darkest tissue is not above "
                           "min(src) + 1 (an image as SPM writes it is "
                           "expected)")
    return out


def vol_las_atlas_to_image(atlas, iy, world2vox):
    """
    Bring CAT's atlas of major structures from template space onto the grid
    of an image (``CAT_LasAtlasToImage``), for ``subcortical=1`` of
    :func:`vol_las`.

    Nearest neighbour sampling: every voxel of the image takes the label at
    its position in the template.

    Parameters
    ----------
    atlas : array_like, (X', Y', Z')
        Atlas labels 0..255 in template space.
    iy : array_like, (X, Y, Z, 3)
        For every voxel of the image its position in template space, in
        the units ``world2vox`` starts from.  NaN: no position.  A NIfTI
        vector image as nibabel returns it, (X, Y, Z, 1, 3), is taken too.
        There are two sources, and they differ in their units:

        - the ``-iy`` file of ``CAT_VolUnifiedSeg`` (``iy_file`` of
          :func:`cat_surf.cli.vol_unified_seg`) holds positions in **mm**;
        - ``iy`` as :func:`vol_unified_seg` returns it (``inverse=True``)
          holds **voxels of the template**, counted from 0.
    world2vox : array_like, (4, 4)
        From the positions in ``iy`` to the voxels of the atlas, counted
        from 0.  For positions in mm that is the inverse of the atlas'
        nibabel affine; for voxels of the template it is
        ``inv(atlas_affine) @ template_affine``.  With the wrong one of
        the two nearly every label comes out wrong, without an error.

    Returns
    -------
    ndarray, (X, Y, Z), uint8
        The atlas on the grid of the image; 0 where the position lies
        outside the atlas or is not finite.
    """
    cdef int adims[3]
    cdef double W[16]
    cdef int k
    cdef size_t n

    a = _label_volume(atlas, "atlas", np.uint8)
    y = _positions(iy)
    w = _matrix44(world2vox, "world2vox")
    # CAT_LasAtlasToImage() rounds a position to an int before it tests the
    # range, which is undefined beyond the range of an int
    finite = np.isfinite(y)
    reach = float(np.abs(y[finite]).max()) if finite.any() else 0.0
    wabs = np.abs(w.reshape(4, 4))
    if (wabs[:3, :3].sum(axis=1) * reach + wabs[:3, 3]).max() > 1e9:
        raise ValueError("world2vox puts positions of iy beyond 1e9 voxels: "
                         "is it the inverse of the atlas' affine?")
    for k in range(3):
        adims[k] = a.shape[k]
    for k in range(16):
        W[k] = w[k]
    n = <size_t>y.shape[0] * <size_t>y.shape[1] * <size_t>y.shape[2]
    out = np.empty(y.shape[:3], dtype=np.uint8, order="F")
    C.CAT_LasAtlasToImage(<const unsigned char *>cnp.PyArray_DATA(a), adims, W,
                          <const float *>cnp.PyArray_DATA(y), n,
                          <unsigned char *>cnp.PyArray_DATA(out))
    return out


# ===================================================================
# Hemisphere partition  (mirrors CAT_VolPartition)
# ===================================================================

# Default of CAT_VolPartition -border, which is not in the library: the
# margin is a plain argument of CAT_PartitionResample() and its default is
# set in Progs/CAT_VolPartition.c ("static double out_border").  The smoke
# test compares the two.
_PARTITION_BORDER = 3.0

#: Roles of a voxel for :func:`vol_partition` (bits of ``roles``).
PARTITION_ROLES = {
    "labelled": int(C.CAT_PART_LABELLED),
    "left": int(C.CAT_PART_LEFT),
    "right": int(C.CAT_PART_RIGHT),
    "cortex": int(C.CAT_PART_CORTEX),
    "fill": int(C.CAT_PART_FILL),
    "ventricle": int(C.CAT_PART_VENTRICLE),
    "keepout": int(C.CAT_PART_KEEPOUT),
    "exclude": int(C.CAT_PART_EXCLUDE),
    "brainstem": int(C.CAT_PART_BRAINSTEM),
    "guard_cortex": int(C.CAT_PART_GUARD_CORTEX),
    "guard_mtl": int(C.CAT_PART_GUARD_MTL),
}

#: What :func:`vol_partition` did where (bits of its ``parts`` output).
PARTITION_PARTS = {
    "left": int(C.CAT_PART_OUT_LEFT),
    "right": int(C.CAT_PART_OUT_RIGHT),
    "fill": int(C.CAT_PART_OUT_FILL),
    "ventricle": int(C.CAT_PART_OUT_VENTRICLE),
    "exclude": int(C.CAT_PART_OUT_EXCLUDE),
    "guard": int(C.CAT_PART_OUT_GUARD),
    "mask": int(C.CAT_PART_OUT_MASK),
}

_PARTITION_LENGTHS = ("atlas_margin", "cortex_margin", "side_open",
                      "side_dilate", "side_close", "exclude_margin",
                      "brainstem_reach", "fill_reach", "ventricle_reach",
                      "keepout_margin", "mask_close", "mask_open",
                      "mask_dilate")


def vol_partition_defaults():
    """
    The defaults of :func:`vol_partition` and :func:`vol_partition_resample`.

    Returns
    -------
    dict
        One entry per keyword that :func:`vol_partition` leaves to
        ``CAT_PartitionOptionsInit()`` when it is None -- thirteen lengths in
        mm and ``guard`` -- and ``border``, the default of
        ``CAT_VolPartition -border`` that :func:`vol_partition_resample`
        uses.
    """
    cdef C.CAT_PartitionOptions o
    C.CAT_PartitionOptionsInit(&o)
    d = _partition_struct_read(&o)
    d["border"] = _PARTITION_BORDER
    return d


cdef dict _partition_struct_read(const C.CAT_PartitionOptions *o):
    """The fields of the options of CAT_Partition() under the names of the
    keywords."""
    return {
        "atlas_margin": o.atlas_margin,
        "cortex_margin": o.cortex_margin,
        "side_open": o.side_open,
        "side_dilate": o.side_dilate,
        "side_close": o.side_close,
        "exclude_margin": o.exclude_margin,
        "brainstem_reach": o.brainstem_reach,
        "fill_reach": o.fill_reach,
        "ventricle_reach": o.ventricle_reach,
        "keepout_margin": o.keepout_margin,
        "mask_close": o.mask_close,
        "mask_open": o.mask_open,
        "mask_dilate": o.mask_dilate,
        "guard": bool(o.guard),
    }


cdef void _partition_struct_fill(C.CAT_PartitionOptions *opt, dict o):
    """The options of :func:`_partition_options` as CAT_Partition() takes
    them."""
    C.CAT_PartitionOptionsInit(opt)
    opt.atlas_margin = o["atlas_margin"]
    opt.cortex_margin = o["cortex_margin"]
    opt.side_open = o["side_open"]
    opt.side_dilate = o["side_dilate"]
    opt.side_close = o["side_close"]
    opt.exclude_margin = o["exclude_margin"]
    opt.brainstem_reach = o["brainstem_reach"]
    opt.fill_reach = o["fill_reach"]
    opt.ventricle_reach = o["ventricle_reach"]
    opt.keepout_margin = o["keepout_margin"]
    opt.mask_close = o["mask_close"]
    opt.mask_open = o["mask_open"]
    opt.mask_dilate = o["mask_dilate"]
    opt.guard = 1 if o["guard"] else 0


def _partition_options(voxelsize=None, guard=None, **lengths):
    """
    The options of the partition with the library defaults for those left at
    None: lengths in mm that are finite, not negative and, if the voxel size
    is given, countable in voxels.
    """
    o = vol_partition_defaults()
    del o["border"]
    unknown = set(lengths) - set(_PARTITION_LENGTHS)
    if unknown:
        raise TypeError(f"unknown option(s): {sorted(unknown)}")
    for name in _PARTITION_LENGTHS:
        value = lengths.get(name)
        if value is not None:
            o[name] = _finite(name, value)
        if o[name] < 0.0:
            raise ValueError(f"{name} must be >= 0 (mm)")
        if voxelsize is not None:
            _steps_fit(name, o[name], voxelsize)
    if guard is not None:
        o["guard"] = bool(guard)
    return o


def _partition_struct(**keywords):
    """
    The options that reach ``CAT_Partition()`` for the keywords of
    :func:`vol_partition`, read back from the C struct.  For the smoke test:
    a keyword must arrive in the field of its name and in no other.
    """
    cdef C.CAT_PartitionOptions opt
    _partition_struct_fill(&opt, _partition_options(**keywords))
    return _partition_struct_read(&opt)


def _partition_roles(atlas, roles, int nmm):
    """Add the roles of an atlas to a copy of ``roles``."""
    cdef size_t n
    a = _label_volume(atlas, "atlas", np.uint16)
    if roles is None:
        r = np.zeros(a.shape, dtype=np.uint16, order="F")
    else:
        r = _label_volume(roles, "roles", np.uint16, a.shape,
                          "atlas").copy(order="F")
    n = <size_t>a.shape[0] * <size_t>a.shape[1] * <size_t>a.shape[2]
    if nmm:
        C.CAT_PartitionRolesNmm(<const unsigned short *>cnp.PyArray_DATA(a), n,
                                <unsigned short *>cnp.PyArray_DATA(r))
    else:
        C.CAT_PartitionRolesAseg(<const unsigned short *>cnp.PyArray_DATA(a), n,
                                 <unsigned short *>cnp.PyArray_DATA(r))
    return r


def vol_partition_roles_aseg(atlas, roles=None):
    """
    Roles of the labels of an atlas with FreeSurfer's aseg numbering, such as
    T1Prep's ``IBSR.nii.gz`` (``CAT_PartitionRolesAseg``).

    It names the two sides, the cortex, what is filled with white matter
    (thalamus, basal ganglia, ventral diencephalon, lateral ventricles), what
    is removed (cerebellum, third and fourth ventricle) and the brainstem.

    Parameters
    ----------
    atlas : array_like, (X, Y, Z)
        Atlas labels on the grid of the label map, e.g. from
        :func:`vol_partition_atlas_to_image`.
    roles : array_like, (X, Y, Z), optional
        Roles to add to (bitwise or); it is not changed.

    Returns
    -------
    ndarray, (X, Y, Z), uint16
        A sum of :data:`PARTITION_ROLES` per voxel.
    """
    return _partition_roles(atlas, roles, 0)


def vol_partition_roles_nmm(atlas, roles=None):
    """
    Guard roles from the Neuromorphometrics atlas
    (``CAT_PartitionRolesNmm``): the cortical parcels, and hippocampus and
    amygdala, whose grey matter no fill of :func:`vol_partition` may enter.

    Parameters
    ----------
    atlas : array_like, (X, Y, Z)
        Neuromorphometrics labels on the grid of the label map.
    roles : array_like, (X, Y, Z), optional
        Roles to add to, usually those of :func:`vol_partition_roles_aseg`;
        it is not changed.

    Returns
    -------
    ndarray, (X, Y, Z), uint16
        A sum of :data:`PARTITION_ROLES` per voxel.
    """
    return _partition_roles(atlas, roles, 1)


def vol_partition_atlas_to_image(atlas, iy, world2vox):
    """
    Bring a label atlas from template space onto the grid of an image
    (``CAT_PartitionAtlasToImage``).

    Nearest neighbour sampling: every voxel of the image takes the label at
    its position in the template.

    Parameters
    ----------
    atlas : array_like, (X', Y', Z')
        Atlas labels 0..65535 in template space.
    iy : array_like, (X, Y, Z, 3)
        For every voxel of the image its position in template space, in
        the units ``world2vox`` starts from.  NaN: no position.  A NIfTI
        vector image as nibabel returns it, (X, Y, Z, 1, 3), is taken too.
        There are two sources, and they differ in their units:

        - the ``-iy`` file of ``CAT_VolUnifiedSeg`` (``iy_file`` of
          :func:`cat_surf.cli.vol_unified_seg`) holds positions in **mm**;
        - ``iy`` as :func:`vol_unified_seg` returns it (``inverse=True``)
          holds **voxels of the template**, counted from 0.
    world2vox : array_like, (4, 4)
        From the positions in ``iy`` to the voxels of the atlas, counted
        from 0.  For positions in mm that is the inverse of the atlas'
        nibabel affine; for voxels of the template it is
        ``inv(atlas_affine) @ template_affine``.  With the wrong one of
        the two nearly every label comes out wrong, without an error.

    Returns
    -------
    ndarray, (X, Y, Z), uint16
        The atlas on the grid of the image; 0 where the position lies
        outside the atlas or is not finite.
    """
    cdef int adims[3]
    cdef double W[16]
    cdef int k
    cdef size_t n

    a = _label_volume(atlas, "atlas", np.uint16)
    y = _positions(iy)
    w = _matrix44(world2vox, "world2vox")
    for k in range(3):
        adims[k] = a.shape[k]
    for k in range(16):
        W[k] = w[k]
    n = <size_t>y.shape[0] * <size_t>y.shape[1] * <size_t>y.shape[2]
    out = np.empty(y.shape[:3], dtype=np.uint16, order="F")
    C.CAT_PartitionAtlasToImage(<const unsigned short *>cnp.PyArray_DATA(a),
                                adims, W, <const float *>cnp.PyArray_DATA(y),
                                n, <unsigned short *>cnp.PyArray_DATA(out))
    return out


def vol_partition(label, roles, voxelsize, atlas_margin=None,
                  cortex_margin=None, side_open=None, side_dilate=None,
                  side_close=None, exclude_margin=None, brainstem_reach=None,
                  fill_reach=None, ventricle_reach=None, keepout_margin=None,
                  mask_close=None, mask_open=None, mask_dilate=None,
                  guard=None, bint lh=True, bint rh=True, bint parts=False,
                  bint verbose=False):
    """
    Split a label map into the two cerebral hemispheres for surface
    extraction, as ``get_partition`` of T1Prep does (``CAT_Partition``).

    In each hemisphere map thalamus, basal ganglia, ventral diencephalon and
    the lateral ventricles are white matter, so that the white surface passes
    over them, and cerebellum, brainstem, third and fourth ventricle and the
    other hemisphere are CSF.  The structures come as ``roles``, a map of
    :data:`PARTITION_ROLES` per voxel, which :func:`vol_partition_roles_aseg`
    and :func:`vol_partition_roles_nmm` make from two atlases; another atlas
    needs another table, not other code.

    The lengths are in mm and are counted in steps of one voxel (the mean
    voxel size): the partition is made for a grid of about 0.5 mm, and on one
    coarser than about 0.75 mm the margins get crude.  Every option left at
    ``None`` keeps the default of the C library
    (:func:`vol_partition_defaults`).

    Parameters
    ----------
    label : array_like, (X, Y, Z)
        Label map: 0 background, 1 CSF, 2 GM, 3 WM, with partial volumes.
    roles : array_like, (X, Y, Z)
        :data:`PARTITION_ROLES` per voxel, on the grid of ``label``.
    voxelsize : sequence of 3 floats
        Voxel size in mm, along the axes of the arrays.
    atlas_margin, cortex_margin, side_open, side_dilate, side_close,
    exclude_margin, brainstem_reach, fill_reach, ventricle_reach,
    keepout_margin, mask_close, mask_open, mask_dilate : float, optional
        The lengths of ``CAT_PartitionOptions`` in mm (>= 0).  The two the
        binary exposes: ``fill_reach``, how far the deep nuclei and lateral
        ventricles of the atlas are grown through tissue the atlas does not
        call cortex, and ``ventricle_reach``, how far the lateral ventricles
        of the atlas are grown through the tissue of the label map that is
        not white matter.
    guard : bool, optional
        Use the guard roles (``guard_cortex``, ``guard_mtl``) if ``roles``
        holds any.
    lh, rh, parts : bool
        The outputs to compute and return.
    verbose : bool
        Print the step counts, the filled and removed volumes and the Euler
        numbers.  The library prints to the C ``stdout``, which
        ``contextlib.redirect_stdout`` does not capture.

    Returns
    -------
    dict
        ``lh``, ``rh`` : ndarray, (X, Y, Z), float32
            The hemisphere maps, values 1 to 3.
        ``parts`` : ndarray, (X, Y, Z), uint8
            What was done where, a sum of :data:`PARTITION_PARTS`.
        ``info`` : dict
            ``fill_ml``, ``fill_gm_ml``, ``ventricle_ml``, ``guard_ml``,
            ``exclude_ml``, ``island_ml``, and per hemisphere (left, right)
            ``wm_ml``, ``gm_ml`` and ``euler``, the Euler number of the
            white matter of the map (2: no handles).

    Raises
    ------
    ValueError
        Arrays that do not share a grid, roles that name no left or no right
        hemisphere, a voxel size or a length that is not finite or negative.
    RuntimeError
        No two hemispheres: a side holds no tissue (label from 1.5 on) that
        is not removed, or less of it than the atlas has deep nuclei to fill
        there, or the two sides are not connected, so that the mask keeps
        less than half of one.  A brain with one hemisphere missing is
        refused for that reason.
    """
    cdef C.CAT_PartitionOptions opt
    cdef C.CAT_PartitionResult est
    cdef int dims[3]
    cdef double vx[3]
    cdef int k, rc
    cdef float *lh_ptr = NULL
    cdef float *rh_ptr = NULL
    cdef unsigned char *parts_ptr = NULL

    lab = _real_volume(label, "label")
    rol = _label_volume(roles, "roles", np.uint16, lab.shape, "label")
    vs = _voxel_size(voxelsize)
    o = _partition_options(
        voxelsize=vs, guard=guard, atlas_margin=atlas_margin,
        cortex_margin=cortex_margin, side_open=side_open,
        side_dilate=side_dilate, side_close=side_close,
        exclude_margin=exclude_margin, brainstem_reach=brainstem_reach,
        fill_reach=fill_reach, ventricle_reach=ventricle_reach,
        keepout_margin=keepout_margin, mask_close=mask_close,
        mask_open=mask_open, mask_dilate=mask_dilate)
    for side in ("left", "right"):
        if not (rol & np.uint16(PARTITION_ROLES[side])).any():
            raise ValueError(f"roles name no voxel of the {side} hemisphere: "
                             "the atlas must have aseg numbering and lie on "
                             "the grid of the label map")

    _partition_struct_fill(&opt, o)
    opt.verbose = 1 if verbose else 0
    for k in range(3):
        dims[k] = lab.shape[k]
        vx[k] = vs[k]

    shape = tuple(lab.shape)
    out = {}
    if lh:
        out["lh"] = np.empty(shape, dtype=np.float32, order="F")
        lh_ptr = <float *>cnp.PyArray_DATA(out["lh"])
    if rh:
        out["rh"] = np.empty(shape, dtype=np.float32, order="F")
        rh_ptr = <float *>cnp.PyArray_DATA(out["rh"])
    if parts:
        out["parts"] = np.empty(shape, dtype=np.uint8, order="F")
        parts_ptr = <unsigned char *>cnp.PyArray_DATA(out["parts"])

    rc = C.CAT_Partition(<const float *>cnp.PyArray_DATA(lab),
                         <const unsigned short *>cnp.PyArray_DATA(rol), dims,
                         vx, &opt, lh_ptr, rh_ptr, parts_ptr, &est)
    if opt.verbose:
        fflush(stdout)
    if rc == 1:
        raise ValueError("vol_partition: CAT_Partition() refused its arguments")
    if rc:
        raise RuntimeError("vol_partition: no two hemispheres (a side holds "
                           "no tissue or less than the atlas has deep nuclei "
                           "there, or the two sides are not connected)")
    out["info"] = {
        "fill_ml": est.fill_ml,
        "fill_gm_ml": est.fill_gm_ml,
        "ventricle_ml": est.ventricle_ml,
        "guard_ml": est.guard_ml,
        "exclude_ml": est.exclude_ml,
        "island_ml": est.island_ml,
        "wm_ml": [est.wm_ml[0], est.wm_ml[1]],
        "gm_ml": [est.gm_ml[0], est.gm_ml[1]],
        "euler": [int(est.euler[0]), int(est.euler[1])],
    }
    return out


def vol_partition_resample(hemisphere, voxelsize, vox, border=None):
    """
    Resample a hemisphere map onto isotropic voxels, cropped to its content
    (``CAT_PartitionResample``), as ``CAT_VolPartition -vox`` writes it.

    The target lattice has voxels of ``vox`` mm whose outer edges coincide
    with those of the source volume, so both hemispheres of a brain lie on
    one lattice; the output is the part of it around the voxels above 1, with
    ``border`` mm to spare.  Small islands of such voxels do not widen the
    box.  Quadratic B-spline interpolation, limited to the range of the map.

    Parameters
    ----------
    hemisphere : array_like, (X, Y, Z)
        A hemisphere map of :func:`vol_partition`; at least two voxels along
        every axis, all finite.
    voxelsize : sequence of 3 floats
        Its voxel size in mm.
    vox : float
        Voxel size of the output in mm (> 0); the surface tools work on 0.5.
    border : float, optional
        Margin around the content in mm.  ``None``: the default of
        ``CAT_VolPartition -border`` (:func:`vol_partition_defaults`).

    Returns
    -------
    out : ndarray, float32
        The resampled map.
    lattice : ndarray, (4, 4), float64
        Voxels of ``out`` to voxels of ``hemisphere``, both counted from 0:
        the size of an output voxel on the diagonal, the position of the
        first one in the last column.  With the voxel-to-world matrix
        ``affine`` of the source, that of the output is
        ``affine @ lattice``.  (``CAT_VolPartition`` rounds the lattice to
        single precision before that product:
        ``affine @ lattice.astype(numpy.float32)`` gives the matrix in its
        header.)

    Raises
    ------
    ValueError
        A map that is too small, not finite or without a voxel above 1; a
        voxel size, ``vox`` or ``border`` that is not finite or out of range;
        an output of more than 32767 voxels along an axis or 2**28 in all
        (``vox`` too small for the map: the library refuses it before it
        allocates anything).
    MemoryError
        The buffers of the output could not be allocated.  Memory the spline
        itself fails to get still ends the process.
    """
    cdef int dims[3]
    cdef int odims[3]
    cdef double vx[3]
    cdef double start[3]
    cdef double step[3]
    cdef float *buf = NULL
    cdef int k, rc
    cdef double v, b
    cdef size_t np_out

    m = _real_volume(hemisphere, "hemisphere")
    if min(m.shape) < 2:
        raise ValueError("hemisphere needs at least two voxels along every "
                         f"axis, not {tuple(m.shape)}")
    if not np.isfinite(m).all():
        raise ValueError("hemisphere holds non-finite values")
    vs = _voxel_size(voxelsize)
    v = _finite("vox", vox)
    if not v > 0.0:
        raise ValueError("vox must be > 0 (mm)")
    b = _PARTITION_BORDER if border is None else _finite("border", border)
    if b < 0.0:
        raise ValueError("border must be >= 0 (mm)")
    _steps_fit("border", b, [v])
    for k in range(3):
        dims[k] = m.shape[k]
        vx[k] = vs[k]

    rc = C.CAT_PartitionResample(<const float *>cnp.PyArray_DATA(m), dims, vx,
                                 v, b, &buf, odims, start, step)
    if rc == 2:
        raise ValueError("hemisphere has no voxel above 1: nothing is left "
                         "of it")
    if rc == 3:
        raise MemoryError("vol_partition_resample: out of memory")
    if rc or buf == NULL:
        raise ValueError(
            "vol_partition_resample: CAT_PartitionResample() refused its "
            f"arguments; at vox = {v:g} mm the output may exceed "
            f"{int(C.CAT_PART_RESAMPLE_MAX_DIM)} voxels along an axis or "
            f"{int(C.CAT_PART_RESAMPLE_MAX)} in all")
    try:
        out = np.empty((odims[0], odims[1], odims[2]), dtype=np.float32,
                       order="F")
        np_out = <size_t>odims[0] * <size_t>odims[1] * <size_t>odims[2]
        memcpy(cnp.PyArray_DATA(out), buf, np_out * sizeof(float))
    finally:
        free(buf)
    lattice = np.eye(4)
    for k in range(3):
        lattice[k, k] = step[k]
        lattice[k, 3] = start[k]
    return out, lattice


# ===================================================================
# NIfTI files as the binaries read and write them
#
# The mirrors of CAT_VolLas, CAT_VolPartition, CAT_VolUnifiedSeg and
# CAT_VolShoot in cat_surf.cli read and write through libCAT's own reader and
# writer, so that an output has the voxels and the header the binary writes:
# the reader's scaling in single precision and its zeros for non-finite
# values, the writer's header, and for -vox the lattice header of
# CAT_SegmentIOWriteLattice().  Checks the binaries share (grid, voxel size,
# output names, derived header) and the names of a template series are the
# functions of CAT_SegmentIO.h themselves.  Private; the array API above does
# not use it.
# ===================================================================
def _nifti_check_output(path):
    """
    Whether libCAT can write a NIfTI file at ``path``, asked before the work
    as the binaries ask it (``CAT_SegmentIOCheckOutput()``): the folder
    exists, the name has a NIfTI extension and the file can be opened.  No
    existing file is changed.  Returns the path as a string.
    """
    spath = os.fspath(path)
    folder = os.path.dirname(os.path.abspath(spath))
    if not os.path.isdir(folder):
        raise FileNotFoundError(f"no such directory: {folder}")
    bpath = os.fsencode(spath)
    if C.CAT_SegmentIOCheckOutput(bpath, 1):
        raise OSError(f"cannot write {spath} (libCAT writes .nii, .nii.gz "
                      "and .hdr/.img)")
    return spath


cdef _take_name(char *name):
    """A file name that libCAT allocated, or None for NULL."""
    if name == NULL:
        return None
    try:
        return os.fsdecode(<bytes>name)
    finally:
        free(name)


def _nifti_series_names(first):
    """The five templates that the name of Template_0 stands for
    (``CAT_SegmentIOTemplateName()``); None if its file name holds no _0_."""
    bpath = os.fsencode(first)
    names = [_take_name(C.CAT_SegmentIOTemplateName(bpath, k)) for k in range(5)]
    return None if None in names else names


def _nifti_gs_beside(first):
    """Template_0 of CAT's series beside a six-class one, or None
    (``CAT_SegmentIOGsBeside()``)."""
    bpath = os.fsencode(first)
    return _take_name(C.CAT_SegmentIOGsBeside(bpath))


cdef class _NiftiHeader:
    """Header of a NIfTI file read by libCAT's ``read_nifti_float()``; made
    by :func:`_nifti_read_float` only."""
    cdef nifti_image *nii

    def __cinit__(self):
        self.nii = NULL

    def __dealloc__(self):
        if self.nii != NULL:
            nifti_image_free(self.nii)
            self.nii = NULL

    cdef int _check(self) except -1:
        if self.nii == NULL:
            raise ValueError("an empty header: _NiftiHeader comes from "
                             "_nifti_read_float()")
        return 0

    @property
    def shape(self):
        self._check()
        return (self.nii.nx, self.nii.ny, self.nii.nz)

    @property
    def voxelsize(self):
        """Voxel size as the binaries take it (``CAT_SegmentIOVoxelSize()``):
        fabs(dx), fabs(dy), fabs(dz), with a warning on stderr if the
        orientation matrix says another size."""
        cdef double vox[3]
        self._check()
        C.CAT_SegmentIOVoxelSize(self.nii, vox)
        return (vox[0], vox[1], vox[2])

    @property
    def qform_code(self):
        self._check()
        return self.nii.qform_code

    @property
    def sform_code(self):
        self._check()
        return self.nii.sform_code

    @property
    def world2vox(self):
        """World to voxel (sto_ijk): what libCAT samples an atlas with."""
        cdef int r, c
        self._check()
        m = np.empty((4, 4), dtype=np.float64)
        for r in range(4):
            for c in range(4):
                m[r, c] = self.nii.sto_ijk.m[r][c]
        return m

    @property
    def vox2world(self):
        """Voxel to world (sto_xyz): the sform, or the qform without one."""
        cdef int r, c
        self._check()
        m = np.empty((4, 4), dtype=np.float64)
        for r in range(4):
            for c in range(4):
                m[r, c] = self.nii.sto_xyz.m[r][c]
        return m

    def same_grid(self, _NiftiHeader other not None):
        """
        Whether the volume of ``other`` lies on the grid of this one
        (``CAT_SegmentIOSameGrid()``): 0 yes, 1 other dimensions, 2 the same
        dimensions with another orientation or position.
        """
        self._check()
        other._check()
        return C.CAT_SegmentIOSameGrid(self.nii, other.nii)

    def derived(self):
        """
        Make this the header of data derived from the image, as the binaries
        do before they write (``CAT_SegmentIODerivedHeader()``): the display
        range and the slice timing of the image are cleared.
        """
        self._check()
        C.CAT_SegmentIODerivedHeader(self.nii)

    cdef _write(self, path, data, int datatype, nifti_image *hdr,
                double *vox):
        cdef cnp.ndarray arr = np.asfortranarray(data, dtype=np.float32)
        cdef int dims[3]
        cdef int k, ok, nt = 1
        if arr.ndim == 4:
            nt = arr.shape[3]
        elif arr.ndim != 3:
            raise ValueError("a 3-D volume or a 4-D series is written")
        for k in range(3):
            dims[k] = arr.shape[k]
        # Asked first, and nothing is removed first: a name the writer
        # refuses must not cost the file that has it.  The writer opens
        # the file itself, as the binaries do.
        spath = _nifti_check_output(path)
        bpath = os.fsencode(spath)
        if nt > 1:
            ok = C.write_nifti_float_4d(bpath, <float *>cnp.PyArray_DATA(arr),
                                        datatype, 1.0, dims, nt, vox, hdr)
        else:
            ok = C.write_nifti_float(bpath, <float *>cnp.PyArray_DATA(arr),
                                     datatype, 1.0, dims, vox, hdr)
        if not ok:
            raise OSError(f"cannot write {spath} (libCAT writes .nii, "
                          ".nii.gz and .hdr/.img)")

    def write(self, path, data, str datatype="float32"):
        """
        Write a volume on the grid of this header, or a series of volumes
        along a fourth axis, as ``write_nifti_float()`` does with a slope of
        1.  Like the binaries, successive calls write through one header.
        """
        cdef double vox[3]
        self._check()
        if tuple(np.shape(data)[:3]) != self.shape:
            raise ValueError("the volume is not on the grid of the header")
        if datatype not in ("float32", "uint8"):
            raise ValueError("datatype must be float32 or uint8")
        vox[0] = fabs(<double>self.nii.dx)
        vox[1] = fabs(<double>self.nii.dy)
        vox[2] = fabs(<double>self.nii.dz)
        self._write(path, data, DT_FLOAT32 if datatype == "float32" else DT_UINT8,
                    self.nii, vox)

    def write_bytes(self, path, data):
        """
        Write class maps, (X, Y, Z, n) uint8, with a scaling of 1/255, as the
        binaries do (``CAT_SegmentIOWriteBytes()``).
        """
        cdef cnp.ndarray arr = np.asfortranarray(data, dtype=np.uint8)
        cdef int dims[3]
        cdef int k
        self._check()
        if arr.ndim != 4 or tuple(np.shape(data)[:3]) != self.shape:
            raise ValueError("the class maps are not on the grid of the header")
        for k in range(3):
            dims[k] = arr.shape[k]
        bpath = os.fsencode(path)
        if C.CAT_SegmentIOWriteBytes(bpath, <unsigned char *>cnp.PyArray_DATA(arr),
                                     dims, arr.shape[3], self.nii):
            raise OSError(f"cannot write {path}")

    def write_deformation(self, path, data, vox2world):
        """
        Write a deformation in SPM's y_ layout on the grid of this header, as
        the binaries do (``CAT_SegmentIOWriteDeformation()``): (X, Y, Z, 3)
        voxels, counted from 0, of another grid, which ``vox2world`` turns
        into mm.
        """
        cdef cnp.ndarray arr = _positions(data, "data")
        cdef int dims[3]
        cdef double m[16]
        cdef int k
        self._check()
        if tuple(np.shape(arr)[:3]) != self.shape:
            raise ValueError("the deformation is not on the grid of the header")
        world = _matrix44(vox2world, "vox2world")
        for k in range(3):
            dims[k] = arr.shape[k]
        for k in range(16):
            m[k] = world[k]
        bpath = os.fsencode(path)
        if C.CAT_SegmentIOWriteDeformation(bpath, <const float *>cnp.PyArray_DATA(arr),
                                           dims, m, self.nii):
            raise OSError(f"cannot write {path}")

    def write_lattice(self, path, data, lattice, double vox):
        """
        Write a float32 volume on a lattice of this header's grid, as
        ``CAT_VolPartition -vox`` does, through the function the binary
        calls (``CAT_SegmentIOWriteLattice()``): the sform is this header's
        times the lattice in single precision, the qform likewise if the
        header has one, and the voxel size is ``vox``.  A header with
        neither gets an sform, unless the lattice is that of the volume.
        """
        cdef cnp.ndarray arr = np.asfortranarray(data, dtype=np.float32)
        cdef int od[3]
        cdef double start[3]
        cdef double step[3]
        cdef double ovox[3]
        cdef int k
        self._check()
        lat = np.asarray(lattice, dtype=np.float64)
        if lat.shape != (4, 4):
            raise ValueError("lattice must be a 4x4 matrix")
        if arr.ndim != 3:
            raise ValueError("a 3-D volume is written on a lattice")
        for k in range(3):
            od[k] = arr.shape[k]
            step[k] = lat[k, k]
            start[k] = lat[k, 3]
            ovox[k] = vox
        spath = _nifti_check_output(path)
        bpath = os.fsencode(spath)
        if C.CAT_SegmentIOWriteLattice(bpath, <float *>cnp.PyArray_DATA(arr),
                                       od, start, step, ovox, self.nii):
            raise OSError(f"cannot write {spath} (libCAT writes .nii, "
                          ".nii.gz and .hdr/.img)")


def _nifti_read_float(path):
    """
    Read a NIfTI file as libCAT's ``read_nifti_float()`` does: every datatype
    as float32, scaled in single precision, non-finite values of a float
    image as 0.

    Returns
    -------
    data : ndarray, (X, Y, Z, n), float32
        The n volumes of the file (dimensions 4 to 7 multiplied).
    header : _NiftiHeader
    """
    cdef float *buf = NULL
    cdef nifti_image *nii
    cdef _NiftiHeader h
    cdef size_t n, nvol, total

    spath = os.fspath(path)
    if not os.path.isfile(spath):
        raise FileNotFoundError(f"no such file: {spath}")
    bpath = os.fsencode(spath)
    nii = C.read_nifti_float(bpath, &buf, 0)
    if nii == NULL:
        raise OSError(f"cannot read {spath} as a NIfTI file")
    h = _NiftiHeader.__new__(_NiftiHeader)
    h.nii = nii
    try:
        nvol = ((nii.nt if nii.nt > 1 else 1) * (nii.nu if nii.nu > 1 else 1) *
                (nii.nv if nii.nv > 1 else 1) * (nii.nw if nii.nw > 1 else 1))
        n = <size_t>nii.nx * <size_t>nii.ny * <size_t>nii.nz
        # the reader leaves nvox as the voxels of one volume of a 4-D file
        total = nii.nvox * (nii.nt if nii.nt > 1 else 1)
        if n < 1 or total != n * nvol:
            raise OSError(f"{spath}: the dimensions of the header do not "
                          "match its data")
        arr = np.empty((nii.nx, nii.ny, nii.nz, nvol), dtype=np.float32,
                       order="F")
        memcpy(cnp.PyArray_DATA(arr), buf, total * sizeof(float))
    finally:
        free(buf)
    return arr, h
