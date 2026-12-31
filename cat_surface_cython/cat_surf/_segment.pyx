# cython: language_level=3, boundscheck=False, wraparound=False
"""
``CAT_VolSegment`` as a whole (:func:`vol_segment`), and its stages one by one.

For the stages with T1Prep's neural networks (``CAT_BrainNet``) libCAT prepares
the input of the networks and makes masks and label maps of their output.  It
leaves running them to the caller, who hands in a function, so any framework
and any device will do.
"""

import json
import os
import tempfile

import numpy as np
cimport numpy as cnp

from libc.stdio cimport FILE, fclose, fopen
from libc.stdlib cimport free
from libc.string cimport memset

cimport cat_surf._cat_funcs as C
from cat_surf._vol import _label_volume, _matrix44, _positions, _real_volume, _voxel_size

cnp.import_array()


class _Networks:
    """The function that runs the networks, and what it raised."""

    def __init__(self, run):
        if not callable(run):
            raise TypeError("run must be a function run(name, x)")
        self.run = run
        self.error = None


cdef int _run_network(void *ctx, const char *name, const int *idims,
                      const float *input, const int *odims,
                      float *output) noexcept with gil:
    """``CAT_Net::run``: hand one tensor to Python and take the result back."""
    cdef cnp.npy_intp ishape[5]
    cdef cnp.npy_intp oshape[5]
    cdef int k
    networks = <object>ctx
    ishape[0] = oshape[0] = 1
    for k in range(4):
        ishape[k + 1] = idims[k]
        oshape[k + 1] = odims[k]
    try:
        x = cnp.PyArray_SimpleNewFromData(5, ishape, cnp.NPY_FLOAT32, <void *>input)
        out = cnp.PyArray_SimpleNewFromData(5, oshape, cnp.NPY_FLOAT32, output)
        y = np.asarray(networks.run(name.decode(), x))
        if y.shape != out.shape:
            raise ValueError(f"the network {name.decode()} gave an array of shape "
                             f"{y.shape} instead of {out.shape}")
        out[...] = y
    except BaseException as exc:
        networks.error = exc
        return 1
    return 0


cdef _check(int rc, networks, str function):
    """Raise what the return code of a CAT_BrainNet function stands for."""
    if rc == 3 and networks.error is not None:
        raise networks.error
    if rc == 1:
        raise ValueError(f"{function}: libCAT refused its arguments")
    if rc == 2:
        raise MemoryError(function)
    if rc == 4:
        raise RuntimeError(f"{function}: no brain was found in the image")
    if rc:
        raise RuntimeError(f"{function}: failed ({rc})")


def vol_brainnet_strip(volume, affine, run, double threshold=0.5):
    """
    Skull-strip an image with deepbet's networks (``CAT_BrainNetStrip``, the
    tool ``CAT_VolSkullstrip``).

    The network ``brain_extraction_bbox_model`` finds the head on the whole
    image, ``brain_extraction_model`` then gives the probability of brain in
    that box.  The mask is the largest component above ``threshold`` with its
    holes filled.

    Parameters
    ----------
    volume : array_like, (X, Y, Z)
        The image, with any orientation and voxel size.  Voxels that are not
        finite count as 0.
    affine : array_like, (4, 4)
        Its voxel-to-world matrix, as nibabel has it.
    run : callable
        ``run(name, x)`` evaluates the network called ``name`` on the float32
        array ``x`` of shape ``(1, channels, x, y, z)``, whose axes run
        towards right, anterior and superior, and returns an array of that
        kind.  ``x`` is only valid during the call.
    threshold : float
        Probability above which a voxel is brain.

    Returns
    -------
    mask : ndarray, (X, Y, Z), uint8
        1 in the brain, 0 elsewhere.
    probability : ndarray, (X, Y, Z), float32
        Probability of brain; 0 outside the box.

    Raises
    ------
    RuntimeError
        There is no head or no brain in the image.
    Whatever ``run`` raises comes through.
    """
    cdef C.CAT_Net net
    cdef int dims[3]
    cdef double mat[16]
    cdef int k, rc

    vol = _real_volume(volume, "volume")
    world = _matrix44(affine, "affine")
    networks = _Networks(run)
    net.run = _run_network
    net.ctx = <void *>networks
    for k in range(3):
        dims[k] = vol.shape[k]
    for k in range(16):
        mat[k] = world[k]
    shape = tuple(vol.shape)
    mask = np.empty(shape, dtype=np.uint8, order="F")
    probability = np.empty(shape, dtype=np.float32, order="F")
    rc = C.CAT_BrainNetStrip(<const float *>cnp.PyArray_DATA(vol), dims, mat,
                             threshold, &net,
                             <unsigned char *>cnp.PyArray_DATA(mask),
                             <float *>cnp.PyArray_DATA(probability))
    _check(rc, networks, "vol_brainnet_strip")
    return mask, probability


def vol_brainnet_fit_size(mask, affine, registration):
    """
    Give a brain the size the segmentation networks know
    (``CAT_BrainNetFitSize``).

    Scales a registration about the centre of the brain, by one factor for all
    axes, until the brain mask has the volume the networks were made for.

    Parameters
    ----------
    mask : array_like, (X, Y, Z)
        Brain mask, from :func:`vol_brainnet_strip`.
    affine : array_like, (4, 4)
        Its voxel-to-world matrix.
    registration : array_like, (4, 4)
        From its world to template millimetres, e.g. ``params["affine"]`` of
        :func:`vol_unified_seg`.

    Returns
    -------
    scaled : ndarray, (4, 4), float64
        The registration with the scale.
    scale : float
        The factor along every axis, from 0.88 to 1.05; at one of these bounds
        the mask is wrong or the image cuts the brain.
    """
    cdef int dims[3]
    cdef double mat[16]
    cdef double reg[16]
    cdef double out[16]
    cdef double scale = 1.0
    cdef int k, rc

    inside = _label_volume(np.asarray(mask) != 0, "mask", np.uint8)
    world, start = _matrix44(affine, "affine"), _matrix44(registration, "registration")
    for k in range(3):
        dims[k] = inside.shape[k]
    for k in range(16):
        mat[k] = world[k]
        reg[k] = start[k]
    rc = C.CAT_BrainNetFitSize(<const unsigned char *>cnp.PyArray_DATA(inside), dims,
                               mat, reg, out, &scale)
    if rc:
        raise ValueError("the mask is empty")
    return np.array([out[k] for k in range(16)]).reshape(4, 4), scale


def vol_brainnet_segment(brain, voxelsize, run, mask=None, bint correct_bias=False,
                         int n_threads=0):
    """
    Segment a skull-stripped image with deepmriprep's networks
    (``CAT_BrainNetSegment``, part of the tool ``CAT_VolSegment -models``).

    The network ``segmentation_model`` labels the whole brain at 1.5 times the
    voxel size, the 18 networks ``segmentation_patch_<i>_model`` refine that on
    27 overlapping patches.

    Parameters
    ----------
    brain : array_like, (339, 411, 339)
        The image on T1Prep's working grid of 0.5 mm, with its axes towards
        right, anterior and superior; 0 outside the brain.
    voxelsize : sequence of 3 floats
        Voxel size in mm.
    run : callable
        Runs the networks, see :func:`vol_brainnet_strip`.
    mask : array_like, (339, 411, 339), optional
        The label map is 0 where the mask is 0.
    correct_bias : bool
        Correct the bias field, estimated from the white matter the networks
        find, as ``CAT_VolSegment`` does; else the image is corrected already.
    n_threads : int
        Threads of the bias correction; 0: the default of libCAT.

    Returns
    -------
    label : ndarray, (339, 411, 339), float32
        Label map: 0 background, 1 CSF, 2 GM, 3 WM, with partial volumes.
    bias : ndarray, (339, 411, 339), float32, or None
        The bias field, which ``brain`` is to be multiplied by; None without
        ``correct_bias``.

    Raises
    ------
    RuntimeError
        There is no brain in the image.
    Whatever ``run`` raises comes through.
    """
    cdef C.CAT_Net net
    cdef int dims[3]
    cdef double vx[3]
    cdef const unsigned char *mask_ptr = NULL
    cdef float *bias_ptr = NULL
    cdef int k, rc

    vol = _real_volume(brain, "brain")
    grid = (C.CAT_BRAINNET_NX, C.CAT_BRAINNET_NY, C.CAT_BRAINNET_NZ)
    shape = tuple(vol.shape)
    if shape != grid:
        raise ValueError(f"brain must be on the working grid {grid}, not {shape}")
    vs = _voxel_size(voxelsize)
    networks = _Networks(run)
    net.run = _run_network
    net.ctx = <void *>networks
    for k in range(3):
        dims[k] = vol.shape[k]
        vx[k] = vs[k]
    if mask is not None:
        inside = _label_volume(np.asarray(mask) != 0, "mask", np.uint8, shape, "brain")
        mask_ptr = <const unsigned char *>cnp.PyArray_DATA(inside)
    label = np.empty(shape, dtype=np.float32, order="F")
    bias = None
    if correct_bias:
        bias = np.empty(shape, dtype=np.float32, order="F")
        bias_ptr = <float *>cnp.PyArray_DATA(bias)
    rc = C.CAT_BrainNetSegment(<const float *>cnp.PyArray_DATA(vol), mask_ptr, dims,
                               vx, correct_bias, n_threads, &net,
                               <float *>cnp.PyArray_DATA(label), bias_ptr)
    _check(rc, networks, "vol_brainnet_segment")
    return label, bias


def vol_bias_from_label(volume, label, voxelsize, int n_threads=0):
    """
    The bias field of an image whose tissues are known (``CAT_UnifiedSegBias``).

    The field makes the intensity of the white matter of ``label`` uniform.  It
    is as smooth as ``CAT_VolSegment`` has it for the label maps of networks,
    and goes on beyond the brain.

    Parameters
    ----------
    volume : array_like, (X, Y, Z)
        The image.
    label : array_like, (X, Y, Z)
        Its label map: 0 background, 1 CSF, 2 GM, 3 WM, with partial volumes.
    voxelsize : sequence of 3 floats
        Voxel size in mm.
    n_threads : int
        0: the default of libCAT.

    Returns
    -------
    ndarray, (X, Y, Z), float32
        The field, which ``volume`` is to be multiplied by; 1 if the label map
        holds less than 1 ml of pure white matter.
    """
    cdef int dims[3]
    cdef double vx[3]
    cdef int k, rc

    vol, lab = _real_volume(volume, "volume"), _real_volume(label, "label")
    if vol.shape != lab.shape:
        raise ValueError(f"label must be on the grid of the image: {lab.shape} against {vol.shape}")
    vs = _voxel_size(voxelsize)
    for k in range(3):
        dims[k] = vol.shape[k]
        vx[k] = vs[k]
    bias = np.empty(vol.shape, dtype=np.float32, order="F")
    rc = C.CAT_UnifiedSegBias(<const float *>cnp.PyArray_DATA(vol),
                              <const float *>cnp.PyArray_DATA(lab), dims, vx,
                              C.CAT_USEG_LABEL_FWHM, n_threads, NULL,
                              <float *>cnp.PyArray_DATA(bias))
    if rc == 1:
        raise ValueError("vol_bias_from_label: libCAT refused its arguments")
    if rc == 2:
        raise MemoryError("vol_bias_from_label")
    return bias


def vol_segment_amap(volume, label, voxelsize, bint verbose=False):
    """
    AMAP on a locally normalised image, as ``CAT_VolSegment -amap`` runs it
    (``CAT_SegmentAmap``).

    Unlike :func:`vol_amap` it starts from a label map with partial volumes,
    gives one with partial volumes, and changes the label only where that holds
    grey or white matter, so that dura and vessels do not become grey matter.

    Parameters
    ----------
    volume : array_like, (X, Y, Z)
        The image on the scale of :func:`vol_las`.
    label : array_like, (X, Y, Z)
        The initial label map: 0 background, 1 CSF, 2 GM, 3 WM.
    voxelsize : sequence of 3 floats
        Voxel size in mm.
    verbose : bool
        Print the iterations.

    Returns
    -------
    label : ndarray, (X, Y, Z), float32
        The label map.
    info : dict
        ``mean``, the intensity of pure CSF, GM and WM, ``changed_ml``, the
        volume whose rounded label changed, and ``limited_ml``, what AMAP
        called tissue outside the tissue of the initial label map.
    """
    cdef C.CAT_SegmentAmapOpts opts
    cdef int dims[3]
    cdef double vx[3]
    cdef double mean[3]
    cdef double changed = 0.0, limited = 0.0
    cdef int k, rc

    vol, lab = _real_volume(volume, "volume"), _real_volume(label, "label")
    if vol.shape != lab.shape:
        raise ValueError(f"label must be on the grid of the image: {lab.shape} against {vol.shape}")
    vs = _voxel_size(voxelsize)
    for k in range(3):
        dims[k] = vol.shape[k]
        vx[k] = vs[k]
    C.CAT_SegmentAmapOptionsInit(&opts)
    opts.verbose = verbose
    out = np.empty(vol.shape, dtype=np.float32, order="F")
    rc = C.CAT_SegmentAmap(<const float *>cnp.PyArray_DATA(vol),
                           <const float *>cnp.PyArray_DATA(lab), dims, vx, &opts,
                           <float *>cnp.PyArray_DATA(out), NULL, mean, &changed, &limited)
    if rc == 1:
        raise ValueError("vol_segment_amap: libCAT refused its arguments")
    if rc == 2:
        raise MemoryError("vol_segment_amap")
    if rc:
        raise RuntimeError("vol_segment_amap: a tissue has no voxels, or AMAP failed")
    return out, {"mean": [mean[0], mean[1], mean[2]], "changed_ml": changed,
                 "limited_ml": limited}


def vol_dura_rim(volume, label, voxelsize):
    """
    Find the rim of dura a skull-strip leaves outside the CSF
    (``CAT_DuraRim``).

    One or two voxels as bright as grey matter on the outer side of the CSF.
    They do not reach the surfaces, but count for the CSF and the intracranial
    volume.

    Parameters
    ----------
    volume : array_like, (X, Y, Z)
        The bias-corrected image; not above 0 outside the brain.
    label : array_like, (X, Y, Z)
        Its label map: 0 background, 1 CSF, 2 GM, 3 WM.
    voxelsize : sequence of 3 floats
        Voxel size in mm.

    Returns
    -------
    rim : ndarray, (X, Y, Z), uint8
        1 in the voxels to remove from the brain.
    info : dict
        ``ml``, the volume of the rim, ``levels``, the median intensity of
        CSF, GM and WM, and ``skipped``, whether these are too close to each
        other, or a tissue too small, to look for a rim.
    """
    cdef int dims[3]
    cdef double vx[3]
    cdef int k, rc
    cdef C.CAT_DuraRimResult res

    vol, lab = _real_volume(volume, "volume"), _real_volume(label, "label")
    if vol.shape != lab.shape:
        raise ValueError(f"label must be on the grid of the image: {lab.shape} against {vol.shape}")
    vs = _voxel_size(voxelsize)
    for k in range(3):
        dims[k] = vol.shape[k]
        vx[k] = vs[k]
    rim = np.empty(vol.shape, dtype=np.uint8, order="F")
    rc = C.CAT_DuraRim(<const float *>cnp.PyArray_DATA(vol),
                       <const float *>cnp.PyArray_DATA(lab), dims, vx,
                       <unsigned char *>cnp.PyArray_DATA(rim), &res)
    if rc == 1:
        raise ValueError("vol_dura_rim: libCAT refused its arguments")
    if rc:
        raise MemoryError("vol_dura_rim")
    return rim, {"ml": res.ml, "levels": [res.levels[0], res.levels[1], res.levels[2]],
                 "skipped": bool(res.skipped)}


def vol_noncortical_gm(label, atlas, voxelsize):
    """
    Find grey matter that is a partial volume of white matter and CSF
    (``CAT_NoncorticalGm``).

    Such voxels are as bright as grey matter: the walls of the ventricles, the
    brainstem and the white matter around the ventricles.

    Parameters
    ----------
    label : array_like, (X, Y, Z)
        Label map: 0 background, 1 CSF, 2 GM, 3 WM, with partial volumes.
    atlas : array_like, (X, Y, Z)
        The Neuromorphometrics atlas on its grid, which says where grey matter
        can only be a partial volume.
    voxelsize : sequence of 3 floats
        Voxel size in mm.

    Returns
    -------
    ndarray, (X, Y, Z), uint8
        1 in the voxels found.  Half of their grey matter is white matter and
        half CSF, which leaves the label map as it is.
    """
    cdef int dims[3]
    cdef double vx[3]
    cdef int k, rc

    lab = _real_volume(label, "label")
    names = _label_volume(atlas, "atlas", np.uint16, lab.shape, "label")
    vs = _voxel_size(voxelsize)
    for k in range(3):
        dims[k] = lab.shape[k]
        vx[k] = vs[k]
    region = np.empty(lab.shape, dtype=np.uint8, order="F")
    mask = np.empty(lab.shape, dtype=np.uint8, order="F")
    C.CAT_NoncorticalGmRegion(<const unsigned short *>cnp.PyArray_DATA(names),
                              lab.size, <unsigned char *>cnp.PyArray_DATA(region))
    rc = C.CAT_NoncorticalGm(<const float *>cnp.PyArray_DATA(lab),
                             <const unsigned char *>cnp.PyArray_DATA(region), dims,
                             vx, <unsigned char *>cnp.PyArray_DATA(mask), NULL)
    if rc == 1:
        raise ValueError("vol_noncortical_gm: libCAT refused its arguments")
    if rc:
        raise MemoryError("vol_noncortical_gm")
    return mask


def vol_vessels(volume, label, atlas, voxelsize):
    """
    Find blood vessels a label map calls grey or white matter
    (``CAT_Vessels``).

    Arteries can be brighter than white matter, veins and sinuses are often as
    bright as grey matter.  The cortex beside them comes out too thick.

    Parameters
    ----------
    volume : array_like, (X, Y, Z)
        The locally normalised image: CSF 1/3, GM 2/3, WM 1, as from
        :func:`vol_las`.
    label : array_like, (X, Y, Z)
        Its label map: 0 background, 1 CSF, 2 GM, 3 WM.
    atlas : array_like, (X, Y, Z)
        How often there is a vessel at a place, 0 to 1: the atlas
        ``cat_angiogram`` of CAT-Templates on this grid.
    voxelsize : sequence of 3 floats
        Voxel size in mm.

    Returns
    -------
    mask : ndarray, (X, Y, Z), uint8
        1 in the vessels labelled as tissue.
    info : dict
        ``ml``, their volume, and ``wm_ml``, the part labelled white matter.
    """
    cdef int dims[3]
    cdef double vx[3]
    cdef int k, rc
    cdef C.CAT_VesselResult res

    vol, lab = _real_volume(volume, "volume"), _real_volume(label, "label")
    prior = _real_volume(atlas, "atlas")
    if vol.shape != lab.shape or vol.shape != prior.shape:
        raise ValueError("volume, label and atlas must be on one grid: "
                         f"{vol.shape}, {lab.shape} and {prior.shape}")
    vs = _voxel_size(voxelsize)
    for k in range(3):
        dims[k] = vol.shape[k]
        vx[k] = vs[k]
    mask = np.empty(vol.shape, dtype=np.uint8, order="F")
    rc = C.CAT_Vessels(<const float *>cnp.PyArray_DATA(vol),
                       <const float *>cnp.PyArray_DATA(lab),
                       <const float *>cnp.PyArray_DATA(prior), dims, vx,
                       <unsigned char *>cnp.PyArray_DATA(mask), &res)
    if rc == 1:
        raise ValueError("vol_vessels: libCAT refused its arguments")
    if rc:
        raise MemoryError("vol_vessels")
    return mask, {"ml": res.ml, "wm_ml": res.wm_ml}


def vol_lesions(volume, label, atlas, voxelsize, exclude=None):
    """
    Find white matter hyperintensities (``CAT_Lesions``): white matter by its
    label that is darker than the white matter around it.

    Parameters
    ----------
    volume : array_like, (X, Y, Z)
        The image with one scale for the whole brain (CSF 1/3, GM 2/3, WM 1), as
        :func:`vol_las` gives it with ``strength=0``.
    label : array_like, (X, Y, Z)
        A label map that calls lesions white matter: 0 background, 1 CSF, 2 GM,
        3 WM.
    atlas : array_like, (X, Y, Z)
        How often there is a lesion at a place, on any scale.
    voxelsize : sequence of 3 floats
        Voxel size in mm.
    exclude : array_like, (X, Y, Z), optional
        Not 0 where lesions do not occur.

    Returns
    -------
    probability : ndarray, (X, Y, Z), float32
        Probability of a lesion inside the lesions found, 0 elsewhere.
    signal : ndarray, (X, Y, Z), float32
        What the probability is made of, together with the atlas; NaN where
        lesions are not looked for.
    ml : float
        Volume of the lesions.
    """
    cdef int dims[3]
    cdef double vx[3]
    cdef const unsigned char *exclude_ptr = NULL
    cdef double ml = 0.0
    cdef int k, rc

    vol, lab = _real_volume(volume, "volume"), _real_volume(label, "label")
    prior = _real_volume(atlas, "atlas")
    if not vol.shape == lab.shape == prior.shape:
        raise ValueError(f"label and atlas must be on the grid of the image: {lab.shape} and "
                         f"{prior.shape} against {vol.shape}")
    if exclude is not None:
        exclude = _label_volume(np.asarray(exclude) != 0, "exclude", np.uint8, vol.shape)
        exclude_ptr = <const unsigned char *>cnp.PyArray_DATA(exclude)
    vs = _voxel_size(voxelsize)
    for k in range(3):
        dims[k] = vol.shape[k]
        vx[k] = vs[k]
    probability = np.empty(vol.shape, dtype=np.float32, order="F")
    signal = np.empty(vol.shape, dtype=np.float32, order="F")
    rc = C.CAT_Lesions(<const float *>cnp.PyArray_DATA(vol), <const float *>cnp.PyArray_DATA(lab),
                       <const float *>cnp.PyArray_DATA(prior), exclude_ptr, dims, vx,
                       <float *>cnp.PyArray_DATA(probability),
                       <float *>cnp.PyArray_DATA(signal), &ml)
    if rc == 1:
        raise ValueError("vol_lesions: libCAT refused its arguments")
    if rc:
        raise MemoryError("vol_lesions")
    return probability, signal, ml


class _Callbacks(_Networks):
    """The functions :func:`vol_segment` calls, and what one of them raised."""

    def __init__(self, run, step):
        super().__init__(run if run is not None else step)
        if step is not None and not callable(step):
            raise TypeError("step must be a function step(name)")
        self.step = step


def vol_image_qa(volume, label, affine):
    """
    Measure the quality of an image with its segmentation (``CAT_ImageQA``), as
    CAT12 does.  :func:`vol_segment` has the same in its ``info["quality"]``.

    Parameters
    ----------
    volume : array_like, (X, Y, Z)
        The image as it came, neither denoised nor bias-corrected.
    label : array_like, (X, Y, Z)
        Its label map: 0 background, 1 CSF, 2 GM, 3 WM.
    affine : array_like, (4, 4)
        Voxel-to-world matrix, as nibabel has it.

    Returns
    -------
    dict
        ``{"value": ..., "mark": ...}`` of the noise (``NCR``), the bias field
        (``ICR``), the contrast (``contrastr``), the voxel size (``res_RMS``), the
        effective resolution (``res_ECR``) and the Euler characteristic of white
        matter (``FEC``), with marks from 1 (excellent) to 6 (very poor), and
        ``{"value": ..., "grade": ...}`` of the ratings ``IQR`` and ``SIQR`` made of
        them.  None: it could not be measured.
    """
    cdef int dims[3]
    cdef double vx[3]
    cdef double mat[16]
    cdef int k, rc
    cdef C.CAT_ImageQAResult res
    cdef FILE *fp

    vol, lab = _real_volume(volume, "volume"), _real_volume(label, "label")
    if vol.shape != lab.shape:
        raise ValueError(f"volume and label must be on one grid: {vol.shape} and {lab.shape}")
    world = _matrix44(affine, "affine")
    for k in range(16):
        mat[k] = world[k]
    for k in range(3):
        dims[k] = vol.shape[k]
        vx[k] = np.linalg.norm([mat[k], mat[4 + k], mat[8 + k]])
    rc = C.CAT_ImageQA(<const float *>cnp.PyArray_DATA(vol),
                       <const float *>cnp.PyArray_DATA(lab), dims, mat, vx, &res)
    if rc:
        raise ValueError("vol_image_qa: libCAT refused its arguments")
    with tempfile.TemporaryDirectory() as folder:
        report = os.path.join(folder, "quality.json")
        fp = fopen(os.fsencode(report), "w")
        if fp == NULL:
            raise OSError(f"vol_image_qa: {report} could not be written")
        C.CAT_ImageQAWriteJson(fp, &res)
        fclose(fp)
        with open(report, encoding="utf-8") as f:
            return json.load(f)


def vol_region_volumes(atlas, prob, iy, template_affine, double voxel_ml):
    """
    Volumes of grey matter, white matter and CSF in the regions of an atlas
    (``CAT_RegionVolumes``).

    Parameters
    ----------
    atlas : path
        NIfTI file of the atlas in template space, labels 1 to 65535.  The names of
        its regions come from the ``.csv`` file beside it, with columns ``ROIid``
        and ``ROIname`` separated by ``;``.
    prob : array_like, (X, Y, Z, 3), uint8
        Fractions of GM, WM and CSF times 255: ``["grid"]["prob"]`` of
        :func:`vol_segment`.
    iy : array_like, (X, Y, Z, 3)
        For every voxel the voxel of the templates it maps to: ``["grid"]["iy"]``.
    template_affine : array_like, (4, 4)
        Voxel-to-world matrix of the templates.
    voxel_ml : float
        Volume of a voxel of ``prob`` in ml of the image.

    Returns
    -------
    list of dict
        For every label of the atlas ``ROIid``, ``ROIname`` and the volumes in ml
        ``gmv_cm3``, ``wmv_cm3``, ``csfv_cm3`` and ``region_cm3``, the region as a
        whole.  Regions the table does not name are called ``Region_<id>``.

    Raises
    ------
    OSError
        The atlas cannot be read.
    """
    cdef double tmat[16]
    cdef int k, found
    cdef size_t n
    cdef C.CAT_Region *region = NULL
    cdef const unsigned char *p
    cdef const float *y
    cdef const char *name

    fractions = np.asfortranarray(prob, dtype=np.uint8)
    at = _positions(iy)
    if fractions.shape != at.shape:
        raise ValueError(f"prob and iy must be on one grid: {fractions.shape} and {at.shape}")
    world = _matrix44(template_affine, "template_affine")
    for k in range(16):
        tmat[k] = world[k]
    n = <size_t>at.shape[0] * <size_t>at.shape[1] * <size_t>at.shape[2]
    path = os.fsencode(atlas)
    name, p, y = path, <const unsigned char *>cnp.PyArray_DATA(fractions), <const float *>cnp.PyArray_DATA(at)
    with nogil:
        found = C.CAT_RegionVolumes(name, p, y, n, tmat, voxel_ml, &region)
    if found < 0:
        raise OSError(f"vol_region_volumes: {os.fsdecode(path)} could not be read")
    try:
        return [{"ROIid": region[k].id, "ROIname": region[k].name.decode("utf-8", "replace"),
                 "gmv_cm3": region[k].gm, "wmv_cm3": region[k].wm,
                 "csfv_cm3": region[k].csf, "region_cm3": region[k].all}
                for k in range(found)]
    finally:
        free(region)


cdef int _on_step(const char *name, void *ctx) noexcept with gil:
    """``CAT_SegmentOpts::step``: tell the caller that a step begins."""
    calls = <object>ctx
    try:
        calls.step(name.decode())
    except BaseException as exc:
        calls.error = exc
        return 1
    return 0


cdef object _copy_map(const void *data, shape, dtype):
    """A map that libCAT allocated, as an array of its own."""
    cdef cnp.npy_intp n = 1
    for k in shape:
        n *= k
    cdef int kind = cnp.NPY_FLOAT32 if dtype is np.float32 else cnp.NPY_UINT8
    flat = cnp.PyArray_SimpleNewFromData(1, &n, kind, <void *>data)
    return np.array(flat).reshape(shape, order="F")


cdef object _matrix(const double *m):
    return np.array([m[k] for k in range(16)]).reshape(4, 4)


cdef _place(name, atlas, dtype, int *dims, double *world2vox):
    """An atlas ``(array, affine)``: the array as libCAT reads it, its
    dimensions and the matrix from mm to its voxels."""
    try:
        data, affine = atlas
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a pair (array, affine)") from None
    if dtype is np.float32:
        data = _real_volume(data, name)
    else:
        data = _label_volume(data, name, dtype)
    inverse = np.linalg.inv(_matrix44(affine, f"affine of {name}").reshape(4, 4)).reshape(-1)
    for k in range(3):
        dims[k] = data.shape[k]
    for k in range(16):
        world2vox[k] = inverse[k]
    return data


#: Why CAT_Segment() failed, by its return code.
_SEGMENT_ERRORS = {
    1: (ValueError, "libCAT refused its arguments"),
    2: (MemoryError, "out of memory"),
    3: (RuntimeError, "the registration or the unified segmentation failed"),
    4: (RuntimeError, "no T1 contrast (CSF darker than GM darker than WM), which AMAP and the "
                      "lesions need"),
    5: (RuntimeError, "AMAP failed"),
    6: (RuntimeError, "the atlas names no left or no right side (aseg numbering is required)"),
    7: (RuntimeError, "a network could not be run"),
    8: (RuntimeError, "the networks found no brain in the image"),
    9: (RuntimeError, "stopped by step"),
}


def vol_segment(volume, affine, templates, template_affine, *, atlas=None, guard=None,
                vessels=None, lesions=None, run=None, int skullstripped=-1, bint amap=False,
                bint wmh=False, bint denoised=False, bint corrected=False, bint grid=False,
                double vox=0.5, deform_regstr=None, deform_reg_scale=None, int n_threads=0,
                step=None, int verbose=0):
    """
    Segment a T1-weighted image (``CAT_Segment``, the tool ``CAT_VolSegment``).

    Denoising, registration, the unified segmentation or T1Prep's networks, bias
    correction, removal of dura and blood vessels, local normalisation, AMAP,
    white matter hyperintensities, the deformation to the templates and the maps
    of the hemispheres, with the settings of the tool.

    Parameters
    ----------
    volume : array_like, (X, Y, Z)
        The image as it came, with any orientation and voxel size.
    affine : array_like, (4, 4)
        Its voxel-to-world matrix, as nibabel has it.
    templates : sequence of five arrays, (X', Y', Z', 6)
        The shooting templates, coarse to fine: GM, WM, CSF, bone, soft tissue
        and air (``Template_<k>_GS`` of CAT-Templates).
    template_affine : array_like, (4, 4)
        Their voxel-to-world matrix.
    atlas : (array, affine), optional
        Atlas with the numbering of FreeSurfer's aseg (IBSR of CAT-Templates);
        without it there are no hemispheres.  The other atlases need it.
    guard : (array, affine), optional
        Neuromorphometrics atlas.
    vessels : (array, affine), optional
        Atlas of blood vessels (cat_angiogram); without it they stay.
    lesions : (array, affine), optional
        Atlas of white matter hyperintensities (cat_wmh), which AMAP then does
        not call grey matter; needs ``guard``.
    run : callable, optional
        Runs T1Prep's networks (see :func:`vol_brainnet_strip`), which take the
        place of the unified segmentation.
    skullstripped : int
        1: the image is skull-stripped, 0: it is not, -1: found out.
    amap : bool
        Refine the label map with AMAP.
    wmh, denoised, corrected, grid : bool
        Return these maps as well; ``wmh`` needs ``lesions``.
    vox : float
        Voxel size in mm of the hemisphere maps; 0: that of the image.
    deform_regstr, deform_reg_scale : float, optional
        Settings of the deformation (see :func:`vol_unified_seg`).
    n_threads : int
        0: the default of libCAT.
    step : callable, optional
        ``step(name)`` is called when a step begins; what it raises ends the
        segmentation.  ``CAT_SegmentStepFn`` lists the names.
    verbose : int
        1 prints the stages.

    Returns
    -------
    dict
        On the grid of the image: ``label`` (float32: 0 background, 1 CSF, 2 GM,
        3 WM with partial volumes; in lesions plus their probability), ``prob``
        ((X, Y, Z, 3) uint8, fractions of GM, WM and CSF times 255), ``las`` (locally
        normalised image, WM 1), ``wmh`` (probability of a lesion),
        ``denoised`` and ``corrected`` (denoised and bias-corrected; with the
        networks the brain alone).
        On the grid of the templates: ``y`` ((X', Y', Z', 3), the voxel of the
        image a voxel pulls from) and ``jac``, its Jacobian determinant.
        ``lh``, ``rh``: the hemisphere maps as ``(array, affine)``; missing if
        the brain does not have two.
        ``grid``: the maps on the 0.5 mm grid in template space the image was
        segmented on: ``label``, ``prob`` and ``iy`` (the voxel of the templates
        a voxel maps to, NaN where there is none), ``affine`` (voxel to mm in
        template space, through the affine registration alone) and ``from_image``
        (voxel of the image to voxel of the grid).
        ``info``: the report of the tool.

    Raises
    ------
    RuntimeError
        A stage failed; the message says which.
    Whatever ``run`` or ``step`` raises comes through.
    """
    cdef C.CAT_SegmentOpts opts
    cdef C.CAT_SegmentPriors priors
    cdef C.CAT_SegmentOutputs maps
    cdef C.CAT_SegmentResult res
    cdef C.CAT_Net net
    cdef const C.CAT_SegmentHemi *hemi
    cdef int dims[3]
    cdef double mat[16]
    cdef int k, rc

    if (guard is not None or vessels is not None) and atlas is None:
        raise ValueError("guard and vessels need atlas")
    if lesions is not None and guard is None:
        raise ValueError("lesions need atlas and guard")
    memset(&priors, 0, sizeof(priors))
    memset(&maps, 0, sizeof(maps))
    img = _real_volume(volume, "volume")
    world = _matrix44(affine, "affine")
    for k in range(3):
        dims[k] = img.shape[k]
    for k in range(16):
        mat[k] = world[k]
    keep = []       # the templates priors points to
    if len(templates) != 5:
        raise ValueError("templates must hold the five shooting templates")
    for k, template in enumerate(templates):
        t = np.asfortranarray(template, dtype=np.float32)
        if t.ndim != 4 or t.shape[3] != 6 or (keep and t.shape != keep[0].shape):
            raise ValueError("the templates must be of one size, (X, Y, Z, 6)")
        priors.templates[k] = <const float *>cnp.PyArray_DATA(t)
        keep.append(t)
    tshape = tuple(keep[0].shape[:3])
    world = _matrix44(template_affine, "template_affine")
    for k in range(3):
        priors.tdims[k] = tshape[k]
    for k in range(16):
        priors.tmat[k] = world[k]
    if atlas is not None:
        atlas = _place("atlas", atlas, np.uint16, priors.adims, priors.a_world2vox)
        priors.atlas = <const unsigned short *>cnp.PyArray_DATA(atlas)
    if guard is not None:
        guard = _place("guard", guard, np.uint16, priors.gdims, priors.g_world2vox)
        priors.guard = <const unsigned short *>cnp.PyArray_DATA(guard)
    if vessels is not None:
        vessels = _place("vessels", vessels, np.float32, priors.vdims, priors.v_world2vox)
        priors.vessels = <const float *>cnp.PyArray_DATA(vessels)
    if lesions is not None:
        lesions = _place("lesions", lesions, np.float32, priors.wdims, priors.w_world2vox)
        priors.wmh = <const float *>cnp.PyArray_DATA(lesions)

    C.CAT_SegmentOptionsInit(&opts)
    opts.uniseg.skullstripped = skullstripped
    opts.uniseg.n_threads = n_threads
    if deform_regstr is not None:
        opts.uniseg.deform_shoot.regstr = float(deform_regstr)
    if deform_reg_scale is not None:
        opts.uniseg.deform_shoot.reg_scale = float(deform_reg_scale)
    opts.amap = amap
    opts.vox = vox
    opts.keep_grid = grid
    opts.verbose = verbose
    calls = _Callbacks(run, step) if run is not None or step is not None else None
    if run is not None:
        net.run = _run_network
        net.ctx = <void *>calls
        opts.net = &net
    if step is not None:
        opts.step = _on_step
        opts.step_data = <void *>calls

    shape = tuple(img.shape)
    out = {name: np.empty(shape, dtype=np.float32, order="F")
           for name, wanted in (("label", True), ("las", True), ("wmh", wmh),
                                ("denoised", denoised), ("corrected", corrected)) if wanted}
    out["prob"] = np.empty(shape + (3,), dtype=np.uint8, order="F")
    out["y"] = np.empty(tshape + (3,), dtype=np.float32, order="F")
    out["jac"] = np.empty(tshape, dtype=np.float32, order="F")
    maps.label = <float *>cnp.PyArray_DATA(out["label"])
    maps.las = <float *>cnp.PyArray_DATA(out["las"])
    maps.prob = <unsigned char *>cnp.PyArray_DATA(out["prob"])
    maps.y = <float *>cnp.PyArray_DATA(out["y"])
    maps.jac = <float *>cnp.PyArray_DATA(out["jac"])
    if wmh:
        maps.wmh = <float *>cnp.PyArray_DATA(out["wmh"])
    if denoised:
        maps.denoised = <float *>cnp.PyArray_DATA(out["denoised"])
    if corrected:
        maps.corrected = <float *>cnp.PyArray_DATA(out["corrected"])

    rc = C.CAT_Segment(<const float *>cnp.PyArray_DATA(img), dims, mat, NULL, &priors, NULL,
                       &opts, &maps, &res)
    if calls is not None and calls.error is not None:
        raise calls.error
    if rc:
        error, why = _SEGMENT_ERRORS.get(rc, (RuntimeError, f"failed ({rc})"))
        raise error(f"vol_segment: {why}")
    try:
        for name in ("lh", "rh"):
            hemi = &res.lh if name == "lh" else &res.rh
            if hemi.map == NULL:
                continue
            to_image = np.diag([hemi.step[0], hemi.step[1], hemi.step[2], 1.0])
            to_image[:3, 3] = [hemi.start[k] for k in range(3)]
            out[name] = (_copy_map(hemi.map, [hemi.dims[k] for k in range(3)], np.float32),
                         _matrix(mat) @ to_image)
        if grid:
            gshape = [res.grid.dims[k] for k in range(3)]
            out["grid"] = {
                "label": _copy_map(res.grid.label, gshape, np.float32),
                "prob": _copy_map(res.grid.prob, gshape + [3], np.uint8),
                "iy": _copy_map(res.grid.iy, gshape + [3], np.float32),
                "affine": _matrix(res.grid.mat),
                "from_image": _matrix(res.grid.from_image),
            }
        with tempfile.TemporaryDirectory() as folder:
            report = os.path.join(folder, "report.json")
            if C.CAT_SegmentWriteJson(os.fsencode(report), &res, &opts, b""):
                raise OSError(f"vol_segment: {report} could not be written")
            with open(report, encoding="utf-8") as f:
                out["info"] = json.load(f)
    finally:
        C.CAT_SegmentResultFree(&res)
    return out
