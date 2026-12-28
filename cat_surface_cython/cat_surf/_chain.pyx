# cython: language_level=3, boundscheck=False, wraparound=False
"""
Python wrapper for the surface chain of one hemisphere -- mirrors the
``CAT_SurfEstimate`` command-line tool -- and for the quality measures it
reports.

The chain runs the steps of T1Prep's surface estimation inside libCAT:
projection-based thickness, marching cubes, reduction, deformation, pial and
white surfaces, folding correction, spherical map and registration.
"""

import os

import numpy as np
cimport numpy as cnp
from cpython.exc cimport PyErr_CheckSignals
from libc.math cimport fabs, isfinite
from libc.stdlib cimport free
from libc.string cimport memcpy

from cat_surf._bic_types cimport object_struct, polygons_struct
from cat_surf._convert cimport PolygonsMesh, _wrap_object
from cat_surf._convert import arrays_to_polygons, polygons_to_arrays
from cat_surf._volume cimport VolumeHandle, open_volume

cimport cat_surf._cat_funcs as C

cnp.import_array()


class SurfEstimateError(RuntimeError):
    """
    A step of :func:`surf_estimate` failed.

    Attributes
    ----------
    step : str or None
        Name of the step that failed.
    result : dict
        What was complete before it, with the keys of :func:`surf_estimate`;
        an output that was not made is None.
    """

    def __init__(self, message, step=None, result=None):
        super().__init__(message)
        self.step = step
        self.result = result


cdef class _Steps:
    """What the C callback of the steps works on."""
    cdef object call       # callable(name, seconds) or None
    cdef object error      # exception raised by it
    cdef object running    # name of the step that is running, or None

    def __cinit__(self, call):
        self.call = call
        self.error = None
        self.running = None


cdef int _on_step(const char *name, double seconds, void *data) noexcept:
    """Called by libCAT at the begin and the end of every step, in the thread
    that holds the GIL.  An exception stops the chain."""
    cdef _Steps steps = <_Steps>data
    try:
        text = name.decode("utf-8")
        steps.running = text if seconds < 0.0 else None
        PyErr_CheckSignals()            # Ctrl-C, which C does not look at
        if steps.call is not None:
            steps.call(text, None if seconds < 0.0 else seconds)
    except BaseException as exc:
        steps.error = exc
        return 1
    return 0


cdef PolygonsMesh _mesh(surface, str name):
    """(vertices, faces) as a mesh of its own."""
    try:
        vertices, faces = surface
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a pair (vertices, faces)") from exc
    return arrays_to_polygons(np.ascontiguousarray(vertices, dtype=np.float64),
                              np.ascontiguousarray(faces, dtype=np.int32))


cdef object _take_mesh(object_struct **obj):
    """The arrays of a surface of the result, which is freed with them."""
    cdef PolygonsMesh mesh
    if obj[0] == NULL:
        return None
    mesh = _wrap_object(obj[0], True)
    obj[0] = NULL
    return polygons_to_arrays(mesh)


cdef object _values(const double *values, int n):
    cdef cnp.ndarray out
    if values == NULL:
        return None
    out = np.empty(n, dtype=np.float64)
    memcpy(cnp.PyArray_DATA(out), values, sizeof(double) * <size_t>n)
    return out


cdef object _volume(const float *vol, const int *dims):
    cdef cnp.ndarray out
    if vol == NULL:
        return None
    out = np.empty((dims[0], dims[1], dims[2]), dtype=np.float32, order="F")
    memcpy(cnp.PyArray_DATA(out), vol, sizeof(float) * <size_t>out.size)
    return out


cdef object _defined(double x):
    """None for a measure that is not defined."""
    return x if isfinite(x) else None


cdef dict _glued_dict(const C.CAT_GluedSulciStats *s):
    return {
        "n_vertices": s.n_vertices,
        "glued_vertices": s.glued_vertices,
        "glued_fraction": s.glued_fraction,
        "contact_pairs": s.contact_pairs,
        "area": s.area,
    }


cdef dict _shape_dict(const C.CAT_ThicknessShapeStats *s):
    return {
        "n_vertices": s.n_vertices,
        "median": _defined(s.median),
        "upper_skewness": _defined(s.upper_skewness),
        "high_fraction": _defined(s.high_fraction),
    }


cdef dict _result_dict(C.CAT_SurfEstimateResult *r, const int *dims, bint sphere):
    """The result as numpy arrays; the surfaces are taken out of it."""
    cdef bint surface = r.central != NULL
    return {
        "central": _take_mesh(&r.central),
        "pial": _take_mesh(&r.pial),
        "white": _take_mesh(&r.white),
        "sphere": _take_mesh(&r.sphere),
        "sphere_reg": _take_mesh(&r.sphere_reg),
        "thickness": _values(r.thickness, r.n_points),
        "pbt": _values(r.pbt, r.n_points),
        "area": _values(r.area, r.n_points),
        "gmt": _volume(r.gmt, dims),
        "ppm": _volume(r.ppm, dims),
        "n_vertices": r.n_points if surface else None,
        "euler": r.euler if surface else None,
        "area_total": r.area_total if r.area != NULL else None,
        "barrier_reference": r.barrier_ref if r.barrier_ref > 0.0 else None,
        "barrier_reference_shared":
            r.barrier_ref_shared if r.barrier_ref_shared > 0.0 else None,
        "glued_sulci": _glued_dict(&r.glued) if r.qa_done else None,
        "thickness_shape": _shape_dict(&r.shape) if r.qa_done else None,
        "sphere_failed": bool(r.sphere_failed),
        # all zero where the chain did not get to the sphere
        "sphere_map": {
            "degree": r.sphere_map.degree,
            "folded": r.sphere_map.folded,
            "coverage": r.sphere_map.coverage,
            "n_nonfinite": r.sphere_map.n_nonfinite,
            "n_triangles": r.sphere_map.n_triangles,
        } if sphere and r.sphere_map.n_triangles > 0 else None,
        "sphere_folds_kept": bool(r.sphere_folds_kept),
    }


cdef int _set_options(C.CAT_SurfEstimateOptions *o, vessel, median_filter,
                      pre_fwhm, correct_thickness,
                      barrier_gmtfactor=None) except -1:
    """The library defaults and the keywords that are not None."""
    C.CAT_SurfEstimateOptionsInit(o)
    if vessel is not None:
        o.vessel = bool(vessel)
    if median_filter is not None:
        if median_filter < 0:
            raise ValueError("median_filter must be 0 or more")
        o.median_filter = median_filter
    if pre_fwhm is not None:
        if not (np.isfinite(pre_fwhm) and pre_fwhm >= 0.0):
            raise ValueError("pre_fwhm must be 0 or more")
        o.pre_fwhm = pre_fwhm
    if correct_thickness is not None:
        if not np.isfinite(correct_thickness):
            raise ValueError("correct_thickness must be finite")
        o.correct_thickness = correct_thickness
    if barrier_gmtfactor is not None:
        if not (np.isfinite(barrier_gmtfactor) and barrier_gmtfactor > 0.0):
            raise ValueError("barrier_gmtfactor must be more than 0")
        o.barrier_gmtfactor = barrier_gmtfactor
    return 0


cdef double _barrier_reference(VolumeHandle vh,
                               const C.CAT_SurfEstimateOptions *o):
    cdef double vx[3]
    vx[0] = fabs(<double>vh.nii.dx)
    vx[1] = fabs(<double>vh.nii.dy)
    vx[2] = fabs(<double>vh.nii.dz)
    return C.CAT_SurfEstimateBarrierReference(vh.data, vh.dims, vx, o)


# ===================================================================
# The chain  (mirrors CAT_SurfEstimate)
# ===================================================================
def surf_estimate_defaults(amap=False):
    """
    The defaults of :func:`surf_estimate`.

    Parameters
    ----------
    amap : bool
        The settings for a label map that AMAP refined, as ``CAT_SurfEstimate
        -amap`` has them: ``correct_thickness`` is then
        ``CAT_SURFEST_CORRECT_THICKNESS_AMAP`` and ``barrier_gmtfactor``
        ``CAT_SURFEST_BARRIER_GMTFACTOR_AMAP``.  :func:`surf_estimate` does
        not know how its label map was made, so the values have to be given.

    Returns
    -------
    dict
        One entry per keyword that :func:`surf_estimate` leaves to
        ``CAT_SurfEstimateOptionsInit()`` when it is None.
    """
    cdef C.CAT_SurfEstimateOptions o
    C.CAT_SurfEstimateOptionsInit(&o)
    if amap:
        o.correct_thickness = C.CAT_SURFEST_CORRECT_THICKNESS_AMAP
        o.barrier_gmtfactor = C.CAT_SURFEST_BARRIER_GMTFACTOR_AMAP
    return {
        "vessel": bool(o.vessel),
        "median_filter": o.median_filter,
        "pre_fwhm": o.pre_fwhm,
        "correct_thickness": o.correct_thickness,
        "barrier_gmtfactor": o.barrier_gmtfactor,
        "pial_white": bool(o.pial_white),
        "correct_folding": bool(o.correct_folding),
        "sphere": bool(o.sphere),
    }


def surf_estimate_barrier_reference(label, vessel=None, median_filter=None,
                                    correct_thickness=None):
    """
    Reference thickness of the sulcal-barrier gate of a hemisphere label map,
    preprocessed as :func:`surf_estimate` preprocesses its own.

    Parameters
    ----------
    label : str | (ndarray, affine) | nibabel-image-like
        Label map of one hemisphere (CSF 1, GM 2, WM 3).
    vessel, median_filter, correct_thickness : optional
        As for :func:`surf_estimate`.

    Returns
    -------
    float
        The reference in mm, for ``barrier_ref_contra`` of
        :func:`surf_estimate` for the other hemisphere.
    """
    cdef C.CAT_SurfEstimateOptions o
    cdef VolumeHandle vh
    cdef double ref
    _set_options(&o, vessel, median_filter, None, correct_thickness)
    vh = open_volume(label)
    try:
        ref = _barrier_reference(vh, &o)
    finally:
        vh.close()
    if not ref > 0.0:
        raise RuntimeError("no barrier reference could be estimated")
    return ref


def surf_estimate(label, contra=None, initial=None, template=None, *,
                  barrier_ref_contra=None, vessel=None, median_filter=None,
                  pre_fwhm=None, correct_thickness=None,
                  barrier_gmtfactor=None, pial_white=None,
                  correct_folding=None, sphere=None, bint volumes=False,
                  step=None, bint verbose=False, _report=None):
    """
    Cortical surfaces and thickness of one hemisphere from its label map, in
    one call.

    Mirrors ``CAT_SurfEstimate``: the steps T1Prep makes its surfaces with, in
    its order and with its settings.  Whoever needs another setting of a step
    calls the functions of the steps.

    Parameters
    ----------
    label : str | (ndarray, affine) | nibabel-image-like
        Label map of one hemisphere (CSF 1, GM 2, WM 3, partial volumes in
        between), such as ``lh`` of :func:`vol_partition_resample`.
    contra : volume like ``label``, optional
        Label map of the other hemisphere: both are then gated by the mean of
        their reference thickness in the sulcal barrier of PBT.
    initial : (vertices, faces), optional
        Surface to start from instead of marching cubes, such as the central
        surface of another time point; taken without a reduction.
    template : ((vertices, faces), (vertices, faces)), optional
        Central surface and sphere of the registration template.  Without it
        there is no registered sphere.
    barrier_ref_contra : float, optional
        Instead of ``contra``: the reference of the other hemisphere in mm
        (:func:`surf_estimate_barrier_reference`).
    vessel : bool, optional
        Blood-vessel correction of the label map before PBT.
    median_filter : int, optional
        Median-filter passes of PBT and marching cubes.
    pre_fwhm : float, optional
        FWHM in mm of the smoothing before marching cubes.
    correct_thickness : float, optional
        Additive thickness correction of PBT in mm.  The default is that of
        a label map AMAP did not refine; for one it did, give
        ``surf_estimate_defaults(amap=True)["correct_thickness"]``.
    barrier_gmtfactor : float, optional
        Gate of the sulcal barrier as a multiple of the reference thickness.
        As for ``correct_thickness`` a label map that AMAP refined takes
        another value.
    pial_white : bool, optional
        Make the pial and white surfaces and replace the central surface by
        their average.
    correct_folding : bool, optional
        Correct the thickness for folding.
    sphere : bool, optional
        Make the spherical map of the central surface.
    volumes : bool
        Return the thickness volume and the percentage position map of PBT.
    step : callable, optional
        ``step(name, seconds)`` is called when a step begins, with None for
        ``seconds``, and when it is done, with its run time.  An exception it
        raises stops the chain and is passed on; so does Ctrl-C, which is
        looked for between the steps.
    verbose : bool
        Print every step and what it did.

    Every keyword that is None takes the default of the library
    (:func:`surf_estimate_defaults`).

    Returns
    -------
    dict
        ``central``, ``pial``, ``white``, ``sphere``, ``sphere_reg``
            Surfaces as (vertices, faces), all on the same vertices.
        ``thickness``, ``pbt``, ``area``
            Thickness in mm after and before the folding correction and
            vertex area in mm^2, one value per vertex.
        ``gmt``, ``ppm``
            The volumes of PBT, float32 on the grid of ``label``.
        ``n_vertices``, ``euler``, ``area_total``
            ``euler`` is the Euler characteristic of the surface the
            deformation started from (2 for genus 0).
        ``barrier_reference``, ``barrier_reference_shared``
            Reference thickness of this hemisphere and, with the other one
            given, the mean both are gated by, in mm.
        ``glued_sulci``, ``thickness_shape``
            :func:`glued_sulci` of the central surface and
            :func:`thickness_shape` of the thickness.
        ``sphere_failed``, ``sphere_map``, ``sphere_folds_kept``
            Whether the inflation gave no spherical map (then there is no
            sphere and no registration, and everything else is returned), the
            measures of the map as in :func:`sphere_map_check`, and whether
            the sphere kept its folds.

        What was not asked for or not made is None.

    Raises
    ------
    SurfEstimateError
        If a step fails; ``.step`` is its name and ``.result`` holds what was
        complete before it.
    ValueError
        For input the chain cannot use.
    """
    cdef C.CAT_SurfEstimateOptions o
    cdef C.CAT_SurfEstimateResult r
    cdef VolumeHandle vh = None
    cdef VolumeHandle vo
    cdef PolygonsMesh m_initial, m_central, m_sphere
    cdef polygons_struct *tpl_central = NULL
    cdef polygons_struct *tpl_sphere = NULL
    cdef _Steps steps = _Steps(step)
    cdef double ref
    cdef int rc

    if step is not None and not callable(step):
        raise TypeError("step must be callable")
    if contra is not None and barrier_ref_contra is not None:
        raise ValueError("give contra or barrier_ref_contra, not both")

    _set_options(&o, vessel, median_filter, pre_fwhm, correct_thickness,
                 barrier_gmtfactor)
    if pial_white is not None:
        o.pial_white = bool(pial_white)
    if correct_folding is not None:
        o.correct_folding = bool(correct_folding)
    if sphere is not None:
        o.sphere = bool(sphere)
    if barrier_ref_contra is not None:
        if not (np.isfinite(barrier_ref_contra) and barrier_ref_contra > 0.0):
            raise ValueError("barrier_ref_contra must be positive")
        o.barrier_ref_contra = barrier_ref_contra
    o.keep_volumes = volumes
    o.verbose = verbose
    o.step = _on_step
    o.step_data = <void *>steps

    if initial is not None:
        m_initial = _mesh(initial, "initial")
        o.initial = m_initial.ptr()
    if template is not None:
        if not o.sphere:
            raise ValueError("the registration to a template needs the sphere")
        try:
            t_central, t_sphere = template
        except (TypeError, ValueError) as exc:
            raise ValueError("template must be a pair of surfaces: "
                             "(central, sphere)") from exc
        m_central = _mesh(t_central, "the template surface")
        m_sphere = _mesh(t_sphere, "the template sphere")
        if m_central.n_points != m_sphere.n_points:
            raise ValueError("the surface and the sphere of the template have "
                             "different numbers of vertices")
        tpl_central = m_central.ptr()
        tpl_sphere = m_sphere.ptr()

    vh = open_volume(label)
    try:
        if contra is not None:
            vo = open_volume(contra)
            try:
                ref = _barrier_reference(vo, &o)
            finally:
                vo.close()
            # as the binary: without one this hemisphere is gated by its own
            if ref > 0.0:
                o.barrier_ref_contra = ref
        rc = C.CAT_SurfEstimate(vh.data, vh.nii, tpl_central, tpl_sphere,
                                &o, &r)
        try:
            if _report is not None and (rc == 0 or r.central != NULL):
                b_file = os.fsencode(_report[0])
                b_label = os.fsencode(_report[1])
                if C.CAT_SurfEstimateWriteJson(b_file, &r, b_label):
                    raise OSError(f"cannot write {_report[0]}")
            result = _result_dict(&r, vh.dims, o.sphere)
        finally:
            C.CAT_SurfEstimateResultFree(&r)
    finally:
        vh.close()

    if steps.error is not None:
        raise steps.error
    if rc == 0:
        return result
    if rc == 2:
        raise MemoryError("surf_estimate: out of memory")
    if rc == 1:
        raise ValueError("surf_estimate: the input cannot be used (the "
                         "message is on stderr)")
    raise SurfEstimateError(
        "surf_estimate: the step '%s' failed (the message is on stderr)"
        % (steps.running or "unknown"), step=steps.running, result=result)


def _annotation_length(path):
    """Labels in a FreeSurfer annotation, read as :func:`resample_annot`
    reads it."""
    cdef int n = 0
    cdef int n_table = 0
    cdef int *labels = NULL
    cdef C.ATABLE *table = NULL
    spath = os.fspath(path)
    if not os.path.isfile(spath):
        raise FileNotFoundError(f"no such file: {spath}")
    bpath = os.fsencode(spath)
    if C.read_annotation_table(bpath, &n, &labels, &n_table, &table) != 0:
        raise OSError(f"cannot read {spath}")
    free(labels)
    free(table)
    return n


def _check_output(path):
    """Whether a surface, values or JSON file can be written at ``path``,
    asked before the work as the binary asks it; no file is changed."""
    spath = os.fspath(path)
    folder = os.path.dirname(os.path.abspath(spath))
    if not os.path.isdir(folder):
        raise FileNotFoundError(f"no such directory: {folder}")
    bpath = os.fsencode(spath)
    if C.CAT_SegmentIOCheckOutput(bpath, 0):
        raise OSError(f"cannot write {spath}")


# ===================================================================
# Quality measures  (CAT_SurfEstimate -report)
# ===================================================================
def glued_sulci(vertices, faces, radius=None, normal_dot=None, hops=None,
                bint mask=False):
    """
    Measure how much of a surface is glued to itself.

    A glued sulcus is one whose two banks were never pulled apart: two patches
    of the surface lie a fraction of a millimetre from each other, facing one
    another, while they are far apart across the mesh.  The triangles need not
    cross, so a repair of self-intersections does not find it.

    Parameters
    ----------
    vertices, faces : mesh arrays
    radius : float, optional
        Contact distance in mm.
    normal_dot : float, optional
        Upper bound of the dot product of the two unit normals (-1: they face
        each other).
    hops : int, optional
        Pairs within so many mesh edges are the same patch; at least 1.
    mask : bool
        Return the vertices in contact as well.

    A keyword that is None takes the default of ``CAT_SurfaceQA.h`` (0.75 mm,
    -0.5, 2).

    Returns
    -------
    dict
        ``n_vertices``, ``glued_vertices``, ``glued_fraction``,
        ``contact_pairs``, ``area`` (mm^2) and with ``mask`` a boolean array
        ``mask``, one value per vertex.
    """
    cdef PolygonsMesh mesh = _mesh((vertices, faces), "the surface")
    cdef C.CAT_GluedSulciStats s
    cdef cnp.ndarray glued = None
    cdef unsigned char *p = NULL
    cdef int rc
    if mask:
        glued = np.zeros(mesh.n_points, dtype=np.uint8)
        p = <unsigned char *>cnp.PyArray_DATA(glued)
    rc = C.CAT_SurfGluedSulci(
        mesh.ptr(),
        C.CAT_GLUED_RADIUS if radius is None else radius,
        C.CAT_GLUED_NORMAL_DOT if normal_dot is None else normal_dot,
        C.CAT_GLUED_HOPS if hops is None else hops, p, &s)
    if rc == 2:
        raise MemoryError("glued_sulci: out of memory")
    if rc != 0:
        raise ValueError("glued_sulci: a surface with finite coordinates and "
                         "a positive radius are needed")
    out = _glued_dict(&s)
    if mask:
        out["mask"] = glued.astype(bool)
    return out


def thickness_shape(values, lower_cut=None, high_factor=None):
    """
    Shape of the upper tail of a thickness map, which overestimated thickness
    -- a glued sulcus, a thick blob in the insula -- stretches.

    Parameters
    ----------
    values : array_like, shape (V,)
        Thickness in mm; values that are not finite are left out.
    lower_cut : float, optional
        Smallest value that enters the skewness, which leaves out the medial
        wall.
    high_factor : float, optional
        Multiple of the median above which a vertex is implausibly thick.

    A keyword that is None takes the default of ``CAT_SurfaceQA.h`` (1 mm and
    1.6).

    Returns
    -------
    dict
        ``n_vertices`` with a finite value, their ``median`` (mm), the
        ``upper_skewness`` and ``high_fraction``, the share of the vertices
        above ``high_factor`` times the median.  A measure that is not defined
        is None.
    """
    cdef cnp.ndarray v = np.ascontiguousarray(values, dtype=np.float64).ravel()
    cdef C.CAT_ThicknessShapeStats s
    cdef int rc
    if v.shape[0] == 0:
        return {"n_vertices": 0, "median": None, "upper_skewness": None,
                "high_fraction": None}
    rc = C.CAT_ThicknessShape(
        <const double *>cnp.PyArray_DATA(v), <int>v.shape[0],
        C.CAT_THICKNESS_LOWER_CUT if lower_cut is None else lower_cut,
        C.CAT_THICKNESS_HIGH_FACTOR if high_factor is None else high_factor,
        &s)
    if rc == 2:
        raise MemoryError("thickness_shape: out of memory")
    if rc != 0:
        raise ValueError("thickness_shape: lower_cut and high_factor must be "
                         "finite")
    return _shape_dict(&s)
