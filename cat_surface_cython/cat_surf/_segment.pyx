# cython: language_level=3, boundscheck=False, wraparound=False
"""
Stages of ``CAT_VolSegment`` one by one.

For the stages with T1Prep's neural networks (``CAT_BrainNet``) libCAT prepares
the input of the networks and makes masks and label maps of their output.  It
leaves running them to the caller, who hands in a function, so any framework
and any device will do.
"""

import numpy as np
cimport numpy as cnp

cimport cat_surf._cat_funcs as C
from cat_surf._vol import _label_volume, _matrix44, _real_volume, _voxel_size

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
