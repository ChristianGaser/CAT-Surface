# cython: language_level=3, boundscheck=False, wraparound=False
"""
Python wrappers for the core libCAT surface operations.

Every function accepts numpy arrays (vertices, faces, values) and
returns numpy arrays.  The conversion to/from the C polygons_struct
is handled transparently.
"""

import os

import numpy as np
cimport numpy as cnp
from libc.stdlib cimport malloc, free
from libc.string cimport memcpy, memset

from cat_surf._bic_types cimport (
    polygons_struct, object_struct, Object_types, Status,
    create_object, get_polygons_ptr, delete_object, get_object_type,
    initialize_polygons, compute_polygon_normals, POLYGONS, OK,
    File_formats,
)
from cat_surf._nifti_types cimport nifti_image, nifti_image_read, nifti_image_free
from cat_surf._convert cimport PolygonsMesh, _wrap_object
from cat_surf._convert import arrays_to_polygons, polygons_to_arrays
from cat_surf._volume cimport VolumeHandle, open_volume

cimport cat_surf._cat_funcs as C

cnp.import_array()


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
cdef PolygonsMesh _ensure_mesh(vertices, faces):
    """Coerce (vertices, faces) into a PolygonsMesh."""
    verts = np.ascontiguousarray(vertices, dtype=np.float64)
    if verts.ndim != 2 or verts.shape[1] != 3:
        raise ValueError("vertices must have shape (V, 3)")
    tris = np.ascontiguousarray(faces, dtype=np.int32)
    if tris.ndim != 2 or tris.shape[1] != 3:
        raise ValueError("faces must have shape (F, 3)")
    return arrays_to_polygons(verts, tris)


# ===================================================================
# Surface area
# ===================================================================
def get_area(vertices, faces):
    """
    Compute per-vertex area of a triangular mesh.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)

    Returns
    -------
    area_values : ndarray, shape (V,), float64
        Per-vertex area contribution.
    total_area  : float
        Sum of all face areas.
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef polygons_struct *poly = mesh.ptr()
    cdef int n = poly.n_points

    cdef cnp.ndarray[cnp.float64_t, ndim=1] area = np.zeros(n, dtype=np.float64)
    cdef double total = C.get_area_of_points(poly, <double *>area.data)
    return area, total


# ===================================================================
# Euler characteristic
# ===================================================================
def euler_characteristic(vertices, faces, bint verbose=False):
    """
    Compute the Euler characteristic of a triangular mesh.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)
    verbose  : bool

    Returns
    -------
    int
        Euler characteristic (2 for a closed sphere).
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    return C.euler_characteristic(mesh.ptr(), 1 if verbose else 0)


# ===================================================================
# Point distance  (mirrors CAT_SurfDistance)
# ===================================================================
def point_distance(vertices1, faces1, vertices2, faces2,
                   bint symmetric=False, double max_dist=0.0):
    """
    Compute per-vertex linked (exact) distance between two meshes.

    Mirrors the ``-link`` mode of the ``CAT_SurfDistance`` CLI tool.

    Parameters
    ----------
    vertices1, faces1 : mesh 1 arrays
    vertices2, faces2 : mesh 2 arrays
    symmetric : bool
        If True, compute symmetric (bidirectional) distance.
        Default ``False`` to match the CLI.
    max_dist : float
        If > 0, clip distances at this value (mirrors ``-max``).

    Returns
    -------
    distances : ndarray, shape (V1,), float64
    max_distance : float
        Maximum distance returned by the C routine (unclipped).
    """
    cdef PolygonsMesh m1 = _ensure_mesh(vertices1, faces1)
    cdef PolygonsMesh m2 = _ensure_mesh(vertices2, faces2)
    cdef polygons_struct *p1 = m1.ptr()
    cdef int n = p1.n_points

    cdef cnp.ndarray[cnp.float64_t, ndim=1] dist = np.zeros(n, dtype=np.float64)
    cdef double maxd = C.compute_point_distance(
        p1, m2.ptr(), <double *>dist.data, 1 if symmetric else 0,
    )
    if max_dist > 0.0:
        np.minimum(dist, max_dist, out=dist)
    return dist, maxd


def point_distance_mean(vertices1, faces1, vertices2, faces2,
                        bint symmetric=False, double max_dist=0.0):
    """
    Compute mean (Freesurfer Tfs) per-vertex distances between two meshes.

    Mirrors the default ``-mean`` mode of ``CAT_SurfDistance``.

    Parameters
    ----------
    symmetric : bool
        Default ``False`` to match the CLI.
    max_dist : float
        If > 0, clip distances at this value (mirrors ``-max``).

    Returns
    -------
    distances : ndarray, shape (V1,), float64
    mean_distance : float
    """
    cdef PolygonsMesh m1 = _ensure_mesh(vertices1, faces1)
    cdef PolygonsMesh m2 = _ensure_mesh(vertices2, faces2)
    cdef polygons_struct *p1 = m1.ptr()
    cdef int n = p1.n_points

    cdef cnp.ndarray[cnp.float64_t, ndim=1] dist = np.zeros(n, dtype=np.float64)
    cdef double meand = C.compute_point_distance_mean(
        p1, m2.ptr(), <double *>dist.data, 1 if symmetric else 0,
    )
    if max_dist > 0.0:
        np.minimum(dist, max_dist, out=dist)
    return dist, meand


def hausdorff_distance(vertices1, faces1, vertices2, faces2,
                       bint symmetric=True, bint exact=False):
    """
    Compute Hausdorff distance between two meshes.

    Returns
    -------
    distances : ndarray, shape (V1,), float64
    hausdorff : float
    """
    cdef PolygonsMesh m1 = _ensure_mesh(vertices1, faces1)
    cdef PolygonsMesh m2 = _ensure_mesh(vertices2, faces2)
    cdef polygons_struct *p1 = m1.ptr()
    cdef int n = p1.n_points

    cdef cnp.ndarray[cnp.float64_t, ndim=1] dist = np.zeros(n, dtype=np.float64)
    cdef double hd
    if exact:
        hd = C.compute_exact_hausdorff(
            p1, m2.ptr(), <double *>dist.data, 1 if symmetric else 0)
    else:
        hd = C.compute_point_hausdorff(
            p1, m2.ptr(), <double *>dist.data, 1 if symmetric else 0)
    return dist, hd


# ===================================================================
# Heat-kernel smoothing of per-vertex values
# ===================================================================
def smooth_heatkernel(vertices, faces, values, double fwhm):
    """
    Smooth per-vertex scalar data using a heat-kernel approach.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)
    values   : array_like, shape (V,), float64
    fwhm     : float
        Full-width at half-maximum of the smoothing kernel in mm.

    Returns
    -------
    smoothed : ndarray, shape (V,), float64
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef polygons_struct *poly = mesh.ptr()
    cdef int n = poly.n_points

    vals = np.ascontiguousarray(values, dtype=np.float64)
    if vals.shape[0] != n:
        raise ValueError(
            f"values length ({vals.shape[0]}) != number of vertices ({n})")

    # smooth_heatkernel modifies the array in-place
    cdef cnp.ndarray[cnp.float64_t, ndim=1] out = vals.copy()
    C.smooth_heatkernel(poly, <double *>out.data, fwhm)
    return out


# ===================================================================
# Curvature
# ===================================================================
def smoothed_curvatures(vertices, faces, double fwhm=0.0, int n_iter=0):
    """
    Compute smoothed mean curvature for each vertex.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)
    fwhm     : float
        Smoothing FWHM (0 = no smoothing).
    n_iter   : int
        Number of smoothing iterations.

    Returns
    -------
    curvatures : ndarray, shape (V,), float64
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef polygons_struct *poly = mesh.ptr()
    cdef int n = poly.n_points

    cdef cnp.ndarray[cnp.float64_t, ndim=1] curv = np.zeros(n, dtype=np.float64)
    C.get_smoothed_curvatures(poly, <double *>curv.data, fwhm, n_iter)
    return curv


# ===================================================================
# Per-vertex curvature  (mirrors CAT_SurfCurvature)
# ===================================================================
def surf_curvature(vertices, faces, int curvtype=0, double fwhm=0.0,
                   bint use_abs_values=False, bint invert_values=False):
    """
    Compute per-vertex curvature.

    Mirrors ``CAT_SurfCurvature``.  ``curvtype`` is the same set of
    measures the CLI exposes:

    ===========  ==========================================================
    ``curvtype`` Description
    ===========  ==========================================================
    0            Mean curvature averaged over 3 mm, in degrees: (k1+k2)/2
    1            Gaussian curvature  k1*k2
    2            Curvedness          sqrt(0.5 * (k1^2 + k2^2))
    3            Shape index         atan((k1+k2) / (k2-k1))
    4            Mean curvature in radians: (k1+k2)/2
    5            Sulcal-depth-like estimator
    6            Bending energy      k1^2 + k2^2
    7            Sharpness           (k1 - k2)^2
    8            Folding index       |k1| * (|k1| - |k2|)
    9            Minimum curvature   k2
    10           Maximum curvature   k1
    11           Inflation-based sulcal depth (FreeSurfer sulc-style)
    > 11         Depth potential with alpha = 1 / ``curvtype``
                 (e.g. 650 = recommended)
    ===========  ==========================================================

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)
    curvtype : int
        Curvature measure to compute (default 0).
    fwhm : float
        Heat-kernel smoothing FWHM in mm (default 0 = no smoothing).
    use_abs_values : bool
        Take absolute value of every output (default False).
    invert_values : bool
        Negate every output (default False).

    Returns
    -------
    curvatures : ndarray, shape (V,), float64
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef polygons_struct *poly = mesh.ptr()
    cdef int n = poly.n_points

    cdef double distance = 3.0 if curvtype == 0 else 0.0

    cdef cnp.ndarray[cnp.float64_t, ndim=1] curv = np.zeros(n, dtype=np.float64)

    # Nothing between building and freeing the neighbour lists can raise.
    cdef int *n_neighbours = NULL
    cdef int **neighbours  = NULL
    C.get_all_polygon_point_neighbours(poly, &n_neighbours, &neighbours)
    C.get_polygon_vertex_curvatures_cg(
        poly, n_neighbours, neighbours,
        distance, curvtype, <double *>curv.data)
    C.delete_all_polygon_point_neighbours(n_neighbours, neighbours)

    # Mirror the CLI's range clip for the unit-normalised measures.
    if (0 < curvtype < 4) or curvtype == 10:
        np.clip(curv, -1.0, 1.0, out=curv)

    if use_abs_values:
        np.abs(curv, out=curv)
    if invert_values:
        np.negative(curv, out=curv)

    if fwhm > 0.0:
        C.smooth_heatkernel(poly, <double *>curv.data, fwhm)

    return curv


# ===================================================================
# Sulcus depth
# ===================================================================
def sulcus_depth(vertices, faces):
    """
    Compute sulcus depth for each vertex.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)

    Returns
    -------
    depth : ndarray, shape (V,), float64
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef polygons_struct *poly = mesh.ptr()
    cdef int n = poly.n_points

    cdef cnp.ndarray[cnp.float64_t, ndim=1] depth = np.zeros(n, dtype=np.float64)
    if C.compute_sulcus_depth(poly, <double *>depth.data) != 0:
        raise RuntimeError("sulcus_depth: the convex hull needs a triangle mesh")
    return depth


# ===================================================================
# Mesh reduction (quadric decimation)  (mirrors CAT_SurfReduce)
# ===================================================================
def reduce_mesh(vertices, faces, int target_faces,
                double aggressiveness=7.0, bint preserve_sharp=True,
                bint verbose=False):
    """
    Reduce the number of faces in a triangular mesh using
    Quadric Error Metrics (QEM) decimation.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)
    target_faces : int
        Desired number of triangles after decimation.
    aggressiveness : float
        Larger values produce stronger decimation (default 7.0).
    preserve_sharp : bool
        Prevent collapses across sharp features (default True).
    verbose  : bool

    Returns
    -------
    new_vertices : ndarray, shape (V', 3), float64
    new_faces    : ndarray, shape (F', 3), int32
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef int rc = C.reduce_mesh_quadrics(
        mesh.ptr(), target_faces, aggressiveness,
        1 if preserve_sharp else 0,
        1 if verbose else 0,
    )
    if rc != 0:
        raise RuntimeError(f"reduce_mesh_quadrics returned error code {rc}")

    from cat_surf._convert import polygons_to_arrays
    return polygons_to_arrays(mesh)


# ===================================================================
# Sphere radius
# ===================================================================
def sphere_radius(vertices, faces):
    """
    Compute the average radius of a spherical mesh.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)

    Returns
    -------
    float
        Mean radius.
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    return C.get_sphere_radius(mesh.ptr())


# ===================================================================
# Laplacian smoothing of the mesh itself
# ===================================================================
def smooth_mesh(vertices, faces, int iterations=10,
                double alpha=0.5, double beta=-0.53):
    """
    Taubin-style Laplacian smoothing of the mesh geometry.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)
    iterations : int
    alpha, beta : float
        Shrink/inflate parameters.

    Returns
    -------
    smoothed_vertices : ndarray, shape (V, 3), float64
    faces             : ndarray, shape (F, 3), int32
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    C.smooth_laplacian(mesh.ptr(), iterations, alpha, beta)
    from cat_surf._convert import polygons_to_arrays
    return polygons_to_arrays(mesh)


# ===================================================================
# Sphere mapping  (mirrors CAT_Surf2Sphere)
# ===================================================================
class SphereMapError(RuntimeError):
    """
    A mesh that should be a spherical map is not one.

    Raised by :func:`surf_to_sphere` when it did not produce a sphere that
    covers itself exactly once (``CAT_SphereMapCheck``): the inflation folded
    the surface back onto itself and the flow that then replaces it failed
    too.  The attributes carry the measures of :func:`sphere_map_check`.

    Attributes
    ----------
    degree : float
        How often the mesh covers the sphere (1 for a spherical map, 0 for a
        failed inflation).
    folded : float
        Share of flipped triangles.
    coverage : float
        Unsigned solid angle of all triangles over 4 pi.
    n_nonfinite : int
        Vertices with non-finite coordinates.
    """

    def __init__(self, message, degree=float("nan"), folded=float("nan"),
                 coverage=float("nan"), n_nonfinite=0):
        super().__init__(message)
        self.degree = degree
        self.folded = folded
        self.coverage = coverage
        self.n_nonfinite = n_nonfinite


cdef dict _sphere_map_stats(polygons_struct *sphere, centre=None):
    """Run CAT_SphereMapCheck and return its measures as a dict."""
    cdef C.CAT_SphereMapStats st
    cdef double c[3]
    cdef double *cp = NULL
    cdef char reason[256]
    cdef int bad
    if centre is not None:
        cv = np.asarray(centre, dtype=np.float64).ravel()
        if cv.shape[0] != 3:
            raise ValueError("centre must have 3 coordinates")
        c[0] = cv[0]
        c[1] = cv[1]
        c[2] = cv[2]
        cp = c
    bad = C.CAT_SphereMapCheck(sphere, cp, &st, reason, 256)
    return {
        "is_map": bad == 0,
        "reason": reason.decode("utf-8", "replace"),
        "degree": st.degree,
        "folded": st.folded,
        "coverage": st.coverage,
        "n_nonfinite": st.n_nonfinite,
        "n_triangles": st.n_triangles,
    }


cdef _require_sphere_map(polygons_struct *sphere, str when):
    """Raise SphereMapError if the mesh is not a spherical map."""
    stats = _sphere_map_stats(sphere)
    if not stats["is_map"]:
        raise SphereMapError(
            "surf_to_sphere: the sphere is not a spherical map %s: %s. "
            "Neither the inflation nor the flow that replaces it gave a "
            "sphere."
            % (when, stats["reason"]),
            degree=stats["degree"], folded=stats["folded"],
            coverage=stats["coverage"], n_nonfinite=stats["n_nonfinite"])


def sphere_map_check(sphere_vertices, faces, centre=None):
    """
    Check that a mesh is a spherical map: it covers the sphere exactly once.

    Every triangle is projected radially from ``centre`` onto the unit sphere
    and its signed solid angle summed (``CAT_SphereMapCheck``).  Over a closed
    mesh the sum is 4 pi times the degree of the map: 1 for a sphere, folds or
    not, and 0 for a mesh folded onto one cap of the sphere, as a failed
    inflation leaves it.  Either orientation of the mesh is accepted.  A mesh
    is a map if its degree is 1, at most ``CAT_SPHERE_MAX_FOLDED`` (5%) of its
    triangles are flipped and every vertex is finite.

    Parameters
    ----------
    sphere_vertices : array_like, shape (V, 3)
    faces           : array_like, shape (F, 3)
    centre          : array_like of 3 floats, optional
        Centre of the projection; default the vertex centroid.

    Returns
    -------
    dict
        ``is_map`` (bool), ``reason`` (str, empty for a map), ``degree``,
        ``folded`` (share of flipped triangles), ``coverage`` (unsigned solid
        angle over 4 pi), ``n_nonfinite``, ``n_triangles``.
    """
    cdef PolygonsMesh mesh = _ensure_mesh(sphere_vertices, faces)
    return _sphere_map_stats(mesh.ptr(), centre)


def surf_to_sphere(vertices, faces, int stop_at=5, bint verbose=False,
                   bint relax=False, bint remove_folds=True):
    """
    Map a surface to a sphere using iterative inflation.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)
    stop_at  : int
        Stopping stage (1-5+).  Higher → finer resolution.
    verbose  : bool
    relax    : bool
        Reduce the metric distortion of the sphere afterwards, as
        FreeSurfer's mris_sphere does (``CAT_Surf2Sphere -relax``): the
        distances between neighbours are pulled towards their distances on
        the input surface, with the gradient averaged over 1024 down to 0
        neighbour iterations.  Needs ``stop_at`` >= 5.  Default False.
    remove_folds : bool
        Remove the folded (negative-area) triangles of the sphere as the last
        step, once the surface is a sphere (``stop_at`` >= 5): every cluster
        of them is re-embedded on a disk of the mesh around it
        (``CAT_SphereRemoveFolds``), after the relaxation if ``relax`` is
        set.  A sphere without folds is not changed.  ``False`` is
        ``CAT_Surf2Sphere -keep-folds``.  Default True.

    Returns
    -------
    sphere_vertices : ndarray, shape (V, 3), float64
    sphere_faces    : ndarray, shape (F, 3), int32

    Raises
    ------
    SphereMapError
        For ``stop_at`` >= 5, if the result is not a spherical map
        (:func:`sphere_map_check`).  An inflation that folds the surface back
        onto itself (a hemisphere whose centroid lies in a large lesion
        cavity) is replaced by a flow of the surface to a sphere first, so
        this means that both failed.  Checked right after that, before
        the relaxation and the fold removal, which cannot change the degree of
        the map, and again at the end.  ``CAT_Surf2Sphere`` exits with status
        1 and writes nothing in that case.
    RuntimeError
        If the relaxation or the fold removal fails.
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef PolygonsMesh original
    cdef C.CAT_SphereRelaxOpts opts
    cdef bint unfold = remove_folds and stop_at >= 5
    if relax and stop_at < 5:
        raise ValueError("relax needs a sphere: stop_at must be >= 5")
    if relax or unfold:
        original = _ensure_mesh(vertices, faces)
    C.surf_to_sphere(mesh.ptr(), stop_at, 1 if verbose else 0)
    # the relaxation and the fold removal keep the degree of the map, so a
    # failed inflation is final: stop before spending time on it
    if stop_at >= 5:
        _require_sphere_map(mesh.ptr(), "after the inflation")
    if relax:
        C.CAT_SphereRelaxOptionsInit(&opts)
        opts.verbose = 1 if verbose else 0
        if C.CAT_SphereRelaxMetric(original.ptr(), mesh.ptr(), &opts) != 0:
            raise RuntimeError("CAT_SphereRelaxMetric failed")
    if unfold:
        if C.CAT_SphereRemoveFolds(original.ptr(), mesh.ptr(), 1 if verbose else 0) < 0:
            raise RuntimeError("CAT_SphereRemoveFolds failed")
    if relax or unfold:
        _require_sphere_map(mesh.ptr(), "after the relaxation or fold removal")
    return polygons_to_arrays(mesh)


def sphere_remove_folds(vertices, faces, sphere_vertices, bint verbose=False):
    """
    Remove the folded (negative-area) triangles of a spherical map.

    Every cluster of folded triangles -- or of triangles so thin that a
    single-precision write could flip them -- is re-embedded on a disk of the
    mesh around it with the rim of the disk fixed, by minimising the barrier
    energy of Garanzha et al. (2021) against the shape of the triangles on the
    surface (``CAT_SphereRemoveFolds``; ``surf_to_sphere`` runs it by default).
    A sphere without folds is returned unchanged.

    Parameters
    ----------
    vertices        : array_like, shape (V, 3)
        The surface the sphere maps (e.g. the central surface).
    faces           : array_like, shape (F, 3)
        Triangles of both meshes.
    sphere_vertices : array_like, shape (V, 3)
        The spherical map.
    verbose         : bool

    Returns
    -------
    sphere_vertices : ndarray, shape (V, 3), float64
        The map without folds.
    n_left          : int
        Folded or degenerate triangles that could not be removed (0: none).
    """
    cdef PolygonsMesh surface = _ensure_mesh(vertices, faces)
    cdef PolygonsMesh sphere = _ensure_mesh(sphere_vertices, faces)
    cdef int left = C.CAT_SphereRemoveFolds(surface.ptr(), sphere.ptr(),
                                            1 if verbose else 0)
    if left < 0:
        raise RuntimeError("CAT_SphereRemoveFolds failed")
    sv, _ = polygons_to_arrays(sphere)
    return sv, left


# ===================================================================
# Area normalized to sphere  (mirrors CAT_SurfArea -sphere)
# ===================================================================
def get_area_normalized(vertices, faces, sphere_vertices, sphere_faces):
    """
    Compute per-vertex area normalized against a reference sphere.

    Parameters
    ----------
    vertices, faces : mesh arrays
    sphere_vertices, sphere_faces : sphere mesh arrays (same topology)

    Returns
    -------
    area_values : ndarray, shape (V,), float64
    total_area  : float
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef PolygonsMesh sph  = _ensure_mesh(sphere_vertices, sphere_faces)
    cdef polygons_struct *poly = mesh.ptr()
    cdef int n = poly.n_points

    cdef cnp.ndarray[cnp.float64_t, ndim=1] area = np.zeros(n, dtype=np.float64)
    cdef double total = C.get_area_of_points_normalized_to_sphere(
        poly, sph.ptr(), <double *>area.data)
    return area, total


# ===================================================================
# Surface average  (mirrors CAT_SurfAverage)
# ===================================================================
def surf_average(list surfaces, bint return_rms=False):
    """
    Compute the vertex-wise average of multiple surfaces.

    All surfaces must share the same topology (same faces, same
    vertex count).  Mirrors ``CAT_SurfAverage -avg`` (and ``-rms``).

    Parameters
    ----------
    surfaces : list of (vertices, faces) tuples
        Each element is a pair of arrays ``(V_array, F_array)``.
    return_rms : bool
        If True, also return per-vertex root-mean-square deviation
        (sample standard deviation of the 3-D vertex positions).

    Returns
    -------
    avg_vertices : ndarray, shape (V, 3), float64
    faces        : ndarray, shape (F, 3), int32
    rms          : ndarray, shape (V,), float64
        Only returned if ``return_rms`` is True.
    """
    if len(surfaces) == 0:
        raise ValueError("surfaces list must not be empty")

    cdef int n_sets = len(surfaces)
    v0, f0 = surfaces[0]
    avg = np.ascontiguousarray(v0, dtype=np.float64).copy()
    faces_out = np.ascontiguousarray(f0, dtype=np.int32)
    cdef int n_pts = avg.shape[0]

    sqr = None
    if return_rms:
        sqr = avg * avg

    cdef int i
    for i in range(1, n_sets):
        vi, _ = surfaces[i]
        vi = np.ascontiguousarray(vi, dtype=np.float64)
        if vi.shape[0] != n_pts:
            raise ValueError(
                f"Surface {i} has {vi.shape[0]} vertices, expected {n_pts}")
        avg += vi
        if return_rms:
            sqr += vi * vi

    avg /= n_sets

    if return_rms:
        if n_sets < 2:
            raise ValueError(
                "At least 2 surfaces are required to compute RMS deviation")
        # Mirrors CAT_SurfAverage RMS:
        # rms_i = sqrt( (sqr_i / (N-1)) - (N/(N-1)) * avg_i**2 )  per axis,
        # then sum over axes inside sqrt.
        var = sqr / (n_sets - 1.0) - (n_sets / (n_sets - 1.0)) * avg * avg
        rms = np.sqrt(np.maximum(var.sum(axis=1), 0.0))
        return avg, faces_out, rms

    return avg, faces_out


# ===================================================================
# Correct thickness for folding  (mirrors CAT_SurfCorrectThicknessFolding)
# ===================================================================
def correct_thickness_folding(vertices, faces, thickness,
                              double slope=0.0, double max_dist=6.0):
    """
    Correct cortical thickness values for folding-related bias.

    Follows Demirci et al. (2025, doi.org/10.1101/2025.05.03.651968), but
    regresses thickness on the shape index only (linear and squared): the
    unbounded curvature measures of the paper are fitted to the few
    degenerate vertices of a mesh.  Mirrors the
    ``CAT_SurfCorrectThicknessFolding`` CLI tool.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)
    thickness : array_like, shape (V,), float64
        Uncorrected thickness values.
    slope : float
        Thickness-based weighting strength (default 0.0 = disabled).
        Larger thickness values are corrected more strongly when
        ``slope > 0``.  The correction is applied only for positive mean
        curvature (convex, i.e. gyral, cortex).
    max_dist : float
        Upper clip for output values (default 6.0 mm).  Values exceeding
        this are clipped.  Set to 0 or +inf to disable.

    Returns
    -------
    corrected : ndarray, shape (V,), float64
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef polygons_struct *poly = mesh.ptr()
    cdef int n = poly.n_points

    vals = np.ascontiguousarray(thickness, dtype=np.float64)
    if vals.shape[0] != n:
        raise ValueError(
            f"thickness length ({vals.shape[0]}) != vertices ({n})")

    cdef cnp.ndarray[cnp.float64_t, ndim=1] out = vals.copy()
    cdef Status st = C.CAT_CorrectThicknessFoldingWeighted(
        poly, n, <double *>out.data, slope)
    if st != OK:
        raise RuntimeError("CAT_CorrectThicknessFolding failed")

    if max_dist > 0.0:
        np.clip(out, 1e-10, max_dist, out=out)
    return out


# ===================================================================
# Repair self-intersections  (mirrors CAT_SurfFixSelfIntersect)
# ===================================================================
def fix_self_intersect(vertices, faces, int max_passes=10,
                       int max_iters=50, bint verbose=False, reference=None):
    """
    Remove self-intersections from a triangle mesh.

    Intersecting triangles are grouped into defect regions and locally
    smoothed until they no longer intersect.  The mesh topology is preserved,
    so the returned arrays have the same shape as the input and per-vertex
    data stays valid.

    Smoothing cannot separate two sheets that were driven through each other,
    e.g. the two sides of a thin gyral blade after a deformation.  With a
    ``reference`` -- typically the surface the deformation started from --
    defects that survive the smoothing are moved a quarter of the way back
    towards it, together with two rings of neighbours, and repaired again.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)
    max_passes : int
        Maximum number of detect/smooth passes.
    max_iters : int
        Maximum smoothing iterations per pass.
    verbose : bool
    reference : array_like, shape (V, 3), optional
        Vertex positions with the same topology to retreat towards where
        smoothing does not resolve a defect.

    Returns
    -------
    new_vertices : ndarray, shape (V, 3), float64
    new_faces    : ndarray, shape (F, 3), int32
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef PolygonsMesh ref_mesh

    if reference is None:
        C.remove_intersections_iter(mesh.ptr(), max_passes, max_iters,
                                    1 if verbose else 0)
    else:
        ref = np.asarray(reference, dtype=np.float64)
        if ref.shape != (mesh.ptr().n_points, 3):
            raise ValueError(
                f"reference has shape {ref.shape}, expected "
                f"({mesh.ptr().n_points}, 3)")
        ref_mesh = _ensure_mesh(ref, faces)
        C.remove_intersections_ref(mesh.ptr(), ref_mesh.ptr().points,
                                   max_passes, max_iters, 1 if verbose else 0)

    return polygons_to_arrays(mesh)


def count_intersections(vertices, faces):
    """
    Count the number of self-intersecting triangle pairs.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)

    Returns
    -------
    int
        Number of intersecting triangle pairs.
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef polygons_struct *poly = mesh.ptr()
    cdef int *defects = <int *> malloc(sizeof(int) * poly.n_points)
    cdef int *polydefects = <int *> malloc(sizeof(int) * poly.n_items)
    cdef int n

    if defects == NULL or polydefects == NULL:
        free(defects)
        free(polydefects)
        raise MemoryError("could not allocate defect arrays")

    try:
        n = C.find_selfintersections(poly, defects, polydefects, 1)
    finally:
        free(defects)
        free(polydefects)

    return n


# ===================================================================
# Surface information  (mirrors CAT_SurfInfo)
# ===================================================================
def surf_info(vertices, faces, bint check_intersections=True,
              bint verbose=False):
    """
    Summarize the geometry and topology of a triangular mesh.

    Mirrors the ``CAT_SurfInfo`` CLI tool.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)
    check_intersections : bool
        Run the self-intersection test.  It dominates the runtime on
        large meshes; set to ``False`` to skip it, in which case the
        three ``*intersect*`` keys are ``None``.
    verbose : bool
        Print progress information to stderr.

    Returns
    -------
    dict
        ``n_points``, ``n_polygons``, ``n_triangles``, ``n_nontriangular``,
        ``n_edges``, ``n_boundary_edges``, ``n_nonmanifold_edges``,
        ``n_unreferenced_points``, ``n_degenerate_polygons``, ``euler``,
        ``n_components``, ``closed``, ``genus``, ``surface_area``,
        ``volume``, ``area_min``, ``area_max``, ``area_mean``, ``edge_min``,
        ``edge_max``, ``edge_mean``, ``bounds`` (6,), ``centroid`` (3,),
        ``n_self_intersections``, ``n_triangle_hits`` and
        ``n_intersecting_polygons``.

        ``genus`` and ``volume`` are only meaningful when ``closed`` is
        True.  ``n_triangle_hits`` counts detections rather than distinct
        triangle pairs: a pair spanning several octree cells is counted
        once per shared cell, which mirrors what the CLI reports.

    Notes
    -----
    The GIFTI DataArrays a file embeds next to the mesh cannot be seen
    from arrays alone; use :func:`cat_surf.cli.surf_info` for those.
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef C.surf_info_struct info

    C.compute_surf_info(mesh.ptr(), &info,
                        1 if check_intersections else 0,
                        1 if verbose else 0)

    result = {
        "n_points": info.n_points,
        "n_polygons": info.n_polygons,
        "n_triangles": info.n_triangles,
        "n_nontriangular": info.n_nontriangular,
        "n_edges": info.n_edges,
        "n_boundary_edges": info.n_boundary_edges,
        "n_nonmanifold_edges": info.n_nonmanifold_edges,
        "n_unreferenced_points": info.n_unreferenced_points,
        "n_degenerate_polygons": info.n_degenerate_polygons,
        "euler": info.euler,
        "n_components": info.n_components,
        "closed": bool(info.closed),
        "genus": info.genus if info.closed else None,
        "surface_area": info.surface_area,
        "volume": abs(info.volume) if info.closed else None,
        "area_min": info.area_min,
        "area_max": info.area_max,
        "area_mean": info.area_mean,
        "edge_min": info.edge_min,
        "edge_max": info.edge_max,
        "edge_mean": info.edge_mean,
        "bounds": np.array([info.bounds[0], info.bounds[1], info.bounds[2],
                            info.bounds[3], info.bounds[4], info.bounds[5]],
                           dtype=np.float64),
        "centroid": np.array([info.centroid[0], info.centroid[1],
                              info.centroid[2]], dtype=np.float64),
    }

    if info.n_self_intersections == C.CAT_SURFINFO_SKIPPED:
        result["n_self_intersections"] = None
        result["n_triangle_hits"] = None
        result["n_intersecting_polygons"] = None
    else:
        result["n_self_intersections"] = info.n_self_intersections
        result["n_triangle_hits"] = info.n_triangle_hits
        result["n_intersecting_polygons"] = info.n_intersecting_polygons

    return result


# ===================================================================
# Spherical resampling  (mirrors CAT_SurfResample)
# ===================================================================
def resample_to_sphere(vertices, faces, sphere_vertices, sphere_faces,
                       target_sphere_vertices, target_sphere_faces,
                       values=None, bint label_interpolation=False,
                       bint areal_interpolation=False):
    """
    Resample a surface (and optional per-vertex data) from one
    spherical parameterization to another.

    Parameters
    ----------
    vertices, faces : source mesh arrays
    sphere_vertices, sphere_faces : source sphere arrays
    target_sphere_vertices, target_sphere_faces : target sphere arrays
    values : array_like, shape (V_src,), float64, optional
        Per-vertex data to resample.
    label_interpolation : bool
        Use nearest-neighbor (label) interpolation.
    areal_interpolation : bool
        Use sum-preserving areal interpolation, e.g. for surface area.

    Returns
    -------
    new_vertices : ndarray, shape (V', 3), float64
    new_faces    : ndarray, shape (F', 3), int32
    new_values   : ndarray or None
        Resampled values (only if ``values`` was provided).
    """
    cdef PolygonsMesh src = _ensure_mesh(vertices, faces)
    cdef PolygonsMesh src_sph = _ensure_mesh(sphere_vertices, sphere_faces)
    cdef PolygonsMesh tgt_sph = _ensure_mesh(
        target_sphere_vertices, target_sphere_faces)

    cdef int n_tgt = tgt_sph.ptr().n_points
    cdef double *in_vals = NULL
    cdef double *out_vals = NULL
    cdef cnp.ndarray[cnp.float64_t, ndim=1] in_arr
    cdef cnp.ndarray[cnp.float64_t, ndim=1] out_arr

    if values is not None:
        in_arr = np.ascontiguousarray(values, dtype=np.float64)
        in_vals = <double *>in_arr.data
        out_arr = np.zeros(n_tgt, dtype=np.float64)
        out_vals = <double *>out_arr.data

    cdef object_struct **result = C.resample_surface_to_target_sphere(
        src.ptr(), src_sph.ptr(), tgt_sph.ptr(),
        in_vals, out_vals,
        1 if label_interpolation else 0,
        1 if areal_interpolation else 0,
    )

    if result == NULL:
        raise RuntimeError("resample_surface_to_target_sphere failed")

    cdef PolygonsMesh out_mesh = _wrap_object(result[0], owns=True)
    free(result)  # free the array, not the object

    new_v, new_f = polygons_to_arrays(out_mesh)
    if values is not None:
        return new_v, new_f, out_arr
    return new_v, new_f, None


# ===================================================================
# Annotation resampling — file-to-file, mirrors:
#   CAT_SurfResample -label <src_surf> <src_sphere> <tgt_sphere> NULL \
#                            <annot_in> <annot_out>
# Used by T1Prep's atlas resampling step.
# ===================================================================
def resample_annot(str source_surface_file,
                   str source_sphere_file,
                   str target_sphere_file,
                   str annot_in_file,
                   str annot_out_file):
    """
    Resample a FreeSurfer ``.annot`` label file from one cortical
    spherical parameterisation to another.

    Mirrors the ``-label <annot_in> <annot_out>`` mode of
    ``CAT_SurfResample``.  Inputs and outputs are file paths so the
    full ATABLE round-trip stays inside libCAT.

    Parameters
    ----------
    source_surface_file : str
        Atlas surface (its topology defines the label vertex count).
    source_sphere_file : str
        Atlas sphere corresponding to ``source_surface_file``.
    target_sphere_file : str
        Subject sphere to resample onto.
    annot_in_file : str
        FreeSurfer ``.annot`` file matching ``source_surface_file``.
    annot_out_file : str
        Output for the resampled per-vertex labels; the extension picks the
        format, as in the CLI: ``.annot`` writes a FreeSurfer annotation with
        the input's colour table, ``.gii`` a GIfTI label file
        (NIFTI_INTENT_LABEL with a label table of names and colours), and
        anything else the integer annotation codes as plain values.

    Returns
    -------
    n_target_vertices : int
        Number of vertices in the resampled output (= target sphere V).
    """
    cdef bytes b_src      = source_surface_file.encode("utf-8")
    cdef bytes b_src_sph  = source_sphere_file.encode("utf-8")
    cdef bytes b_tgt_sph  = target_sphere_file.encode("utf-8")
    cdef bytes b_annot_in = annot_in_file.encode("utf-8")
    cdef bytes b_annot_o  = annot_out_file.encode("utf-8")

    cdef File_formats fmt
    cdef int n_objects = 0
    cdef object_struct **src_objs       = NULL
    cdef object_struct **src_sph_objs   = NULL
    cdef object_struct **tgt_sph_objs   = NULL
    cdef object_struct **resampled_objs = NULL

    cdef int n_values = 0
    cdef int *annot_in = NULL
    cdef int n_table = 0
    cdef C.ATABLE *atable = NULL

    cdef double *in_vals = NULL
    cdef double *out_vals = NULL
    cdef int *annot_out = NULL

    cdef polygons_struct *src_poly = NULL
    cdef polygons_struct *src_sph_poly = NULL
    cdef polygons_struct *tgt_sph_poly = NULL
    cdef int i = 0
    cdef int n_tgt = 0

    try:
        if C.input_graphics_any_format(b_src,     &fmt, &n_objects, &src_objs)     != OK:
            raise IOError(f"Cannot read source surface: {source_surface_file}")
        if n_objects != 1 or get_object_type(src_objs[0]) != POLYGONS:
            raise ValueError(f"{source_surface_file}: must contain exactly one polygons object")
        if C.input_graphics_any_format(b_src_sph, &fmt, &n_objects, &src_sph_objs) != OK:
            raise IOError(f"Cannot read source sphere: {source_sphere_file}")
        if n_objects != 1 or get_object_type(src_sph_objs[0]) != POLYGONS:
            raise ValueError(f"{source_sphere_file}: must contain exactly one polygons object")
        if C.input_graphics_any_format(b_tgt_sph, &fmt, &n_objects, &tgt_sph_objs) != OK:
            raise IOError(f"Cannot read target sphere: {target_sphere_file}")
        if n_objects != 1 or get_object_type(tgt_sph_objs[0]) != POLYGONS:
            raise ValueError(f"{target_sphere_file}: must contain exactly one polygons object")

        src_poly     = get_polygons_ptr(src_objs[0])
        src_sph_poly = get_polygons_ptr(src_sph_objs[0])
        tgt_sph_poly = get_polygons_ptr(tgt_sph_objs[0])
        n_tgt = tgt_sph_poly.n_points

        if C.read_annotation_table(b_annot_in, &n_values, &annot_in,
                                   &n_table, &atable) != 0:
            raise IOError(f"Cannot read annotation table: {annot_in_file}")
        if n_values != src_sph_poly.n_points:
            raise ValueError(
                f"{annot_in_file} has {n_values} labels, but the source sphere "
                f"has {src_sph_poly.n_points} vertices")

        in_vals  = <double *>malloc(sizeof(double) * <size_t>src_sph_poly.n_points)
        out_vals = <double *>malloc(sizeof(double) * <size_t>n_tgt)
        if in_vals == NULL or out_vals == NULL:
            raise MemoryError()
        for i in range(n_values):
            in_vals[i] = <double>annot_in[i]

        resampled_objs = C.resample_surface_to_target_sphere(
            src_poly, src_sph_poly, tgt_sph_poly,
            in_vals, out_vals,
            1,   # label_interpolation (annot => categorical)
            0,   # areal_interpolation
        )
        if resampled_objs == NULL:
            raise RuntimeError("resample_surface_to_target_sphere failed")

        annot_out = <int *>malloc(sizeof(int) * <size_t>n_tgt)
        if annot_out == NULL:
            raise MemoryError()
        for i in range(n_tgt):
            # Round-to-nearest, matching the CLI's `(int)round(...)`.
            annot_out[i] = <int>(out_vals[i] + (0.5 if out_vals[i] >= 0.0 else -0.5))

        ext = os.path.splitext(annot_out_file)[1].lower()
        if ext == ".annot":
            status = C.write_annotation_table(b_annot_o, n_tgt, annot_out,
                                              n_table, atable)
        elif ext == ".gii":
            status = C.output_gifti_label(b_annot_o, n_tgt, annot_out,
                                          n_table, atable)
        else:
            # TYPE_INTEGER = 2  (from CAT_SurfaceIO.h)
            status = C.output_values_any_format(b_annot_o, n_tgt,
                                                <void *>annot_out, 2)
        if status != 0:
            raise IOError(f"Cannot write resampled labels: {annot_out_file}")

        return n_tgt

    finally:
        if annot_in is not NULL:
            free(annot_in)
        if annot_out is not NULL:
            free(annot_out)
        if in_vals is not NULL:
            free(in_vals)
        if out_vals is not NULL:
            free(out_vals)
        if resampled_objs is not NULL:
            delete_object(resampled_objs[0])
            free(resampled_objs)
        if src_objs is not NULL:
            delete_object(src_objs[0])
            free(src_objs)
        if src_sph_objs is not NULL:
            delete_object(src_sph_objs[0])
            free(src_sph_objs)
        if tgt_sph_objs is not NULL:
            delete_object(tgt_sph_objs[0])
            free(tgt_sph_objs)


# ===================================================================
# Surface deformation  (mirrors CAT_SurfDeform)
# ===================================================================
def surf_deform(vertices, faces, volume,
                double w1=0.0, double w2=0.2, double w3=1.2,
                double sigma=0.2, float isovalue=0.5,
                int iterations=75, bint remove_intersect=False,
                bint verbose=False):
    """
    Deform a surface toward a volume isovalue.

    Parameters
    ----------
    vertices, faces : mesh arrays
    volume : str | (ndarray, affine) | nibabel-image-like
        Source volume.  Accepts a NIfTI file path, an ``(array, affine)``
        tuple, or any object with ``.affine`` and ``.get_fdata()`` (e.g.
        ``nibabel.Nifti1Image``).  Datatype is auto-converted to float32.
    w1 : float
        Internal smoothness weight (default 0.0).
    w2 : float
        Gradient alignment weight (default 0.2).
    w3 : float
        Balloon force weight (default 1.2).
    sigma : float
        Displacement smoothing sigma (default 0.2).
    isovalue : float
        Target isovalue in the volume (default 0.5).
    iterations : int
        Number of deformation iterations (default 75).
    remove_intersect : bool
        Remove self-intersections at the end (default False).  Topology
        preserving, so the vertex and face counts are unchanged.
    verbose : bool

    Returns
    -------
    new_vertices : ndarray, shape (V, 3), float64
    faces        : ndarray, shape (F, 3), int32
    """
    cdef VolumeHandle vh = open_volume(volume)
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)

    cdef double w[3]
    w[0] = w1; w[1] = w2; w[2] = w3

    try:
        C.surf_deform(mesh.ptr(), vh.data, vh.nii,
                      w, sigma, isovalue, iterations,
                      1 if remove_intersect else 0,
                      1 if verbose else 0)
    finally:
        vh.close()
    return polygons_to_arrays(mesh)


# ===================================================================
# Pial / white surface estimation  (mirrors CAT_Surf2PialWhite)
# ===================================================================
def surf_to_pial_white(vertices, faces, thickness,
                       label,
                       double w1=0.05, double w2=0.05, double w3=0.05,
                       double sigma=0.2, int iterations=100,
                       int method=2,
                       bint remove_intersect=False,
                       bint pial_profile=True,
                       double valley_depth=-1.0,
                       double pial_search=-1.0,
                       int pial_iterations=-1,
                       bint verbose=False):
    """
    Estimate pial and white matter surfaces from a central surface.

    Mirrors the ``CAT_Surf2PialWhite`` CLI tool.

    Parameters
    ----------
    vertices, faces : central surface mesh arrays
    thickness : array_like, shape (V,), float64
        Cortical thickness per vertex.
    label : str | (ndarray, affine) | nibabel-image-like
        Label volume.  See :func:`cat_surf._volume.open_volume` for
        accepted forms.  Auto-converted to float32.
    w1 : float
        Internal smoothness weight (default 0.05).
    w2 : float
        Gradient alignment weight (default 0.05).
    w3 : float
        Balloon force weight (default 0.05).
    sigma : float
        Displacement smoothing sigma (default 0.2).
    iterations : int
        Number of deformation iterations (default 100).
    method : int
        Start surfaces: 0 = central surface +/- half thickness for both,
        1 = ADE streamlines for both, 2 = ADE for the white and thickness for
        the pial surface (default).
    remove_intersect : bool
        Repair self-intersections of the resulting pial and white surfaces
        (default False).  Topology preserving, so both surfaces keep their
        vertex correspondence with the central surface and the per-vertex
        thickness stays valid.
    pial_profile : bool
        Place the pial surface by searching the label profile along each
        normal for the CSF/GM boundary, or for the valley bottom of a glued
        sulcus (default True).  False deforms it with balloon forces together
        with the white surface (``-legacy-pial``).
    valley_depth : float
        Rise above the running minimum of the profile that ends a valley
        (library default 0.05 when negative).
    pial_search : float
        Outward search distance along the normal in mm (library default 2.0
        when negative).
    pial_iterations : int
        Iterations of the profile placement (library default 60 when
        negative).
    verbose : bool

    Returns
    -------
    pial_vertices  : ndarray, shape (V, 3), float64
    pial_faces     : ndarray, shape (F, 3), int32
    white_vertices : ndarray, shape (V, 3), float64
    white_faces    : ndarray, shape (F, 3), int32
    """
    cdef VolumeHandle vh = open_volume(label)
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef polygons_struct *poly = mesh.ptr()
    cdef int n = poly.n_points

    thick = np.ascontiguousarray(thickness, dtype=np.float64)
    if thick.shape[0] != n:
        vh.close()
        raise ValueError(
            f"thickness length ({thick.shape[0]}) != vertices ({n})")
    cdef cnp.ndarray[cnp.float64_t, ndim=1] thick_arr = thick

    cdef object_struct *pial_obj = create_object(POLYGONS)
    cdef object_struct *white_obj = create_object(POLYGONS)
    cdef polygons_struct *pial_poly = get_polygons_ptr(pial_obj)
    cdef polygons_struct *white_poly = get_polygons_ptr(white_obj)

    cdef C.CAT_PialWhiteOptions opts
    C.CAT_PialWhiteOptionsInit(&opts)
    opts.w1 = w1; opts.w2 = w2; opts.w3 = w3
    opts.sigma = sigma
    opts.iterations = iterations
    opts.method = method
    opts.remove_intersect = 1 if remove_intersect else 0
    opts.pial_profile = 1 if pial_profile else 0
    if valley_depth >= 0:
        opts.profile.valley_depth = valley_depth
    if pial_search >= 0:
        opts.profile.search_out = pial_search
    if pial_iterations >= 0:
        opts.profile.iterations = pial_iterations
    opts.verbose = 1 if verbose else 0

    cdef int rc = C.CAT_SurfEstimatePialWhite(
        poly, <double *>thick_arr.data, vh.data, vh.nii,
        pial_poly, white_poly, &opts)
    vh.close()

    if rc != 0:
        delete_object(pial_obj)
        delete_object(white_obj)
        raise RuntimeError(
            f"CAT_SurfEstimatePialWhite returned error code {rc}")

    cdef PolygonsMesh pial_mesh = _wrap_object(pial_obj, owns=True)
    cdef PolygonsMesh white_mesh = _wrap_object(white_obj, owns=True)

    pv, pf = polygons_to_arrays(pial_mesh)
    wv, wf = polygons_to_arrays(white_mesh)
    return pv, pf, wv, wf


# ===================================================================
# Central → pial distance  (part of CAT_SurfDistance -thickness)
# ===================================================================
def central_to_pial(vertices, faces, thickness, double sigma=1.0,
                    int iterations=300, bint check_intersect=True,
                    bint verbose=False):
    """
    Generate a pial surface from a central surface and thickness values.

    Parameters
    ----------
    vertices, faces : central surface mesh arrays
    thickness : array_like, shape (V,), float64
    sigma : float
        Smoothing sigma.
    iterations : int
        Deformation iterations.
    check_intersect : bool
    verbose : bool

    Returns
    -------
    pial_vertices : ndarray, shape (V, 3), float64
    pial_faces    : ndarray, shape (F, 3), int32
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef polygons_struct *poly = mesh.ptr()
    cdef int n = poly.n_points

    thick = np.ascontiguousarray(thickness, dtype=np.float64)
    if thick.shape[0] != n:
        raise ValueError(
            f"thickness length ({thick.shape[0]}) != vertices ({n})")
    cdef cnp.ndarray[cnp.float64_t, ndim=1] thick_arr = thick

    # extents: use thickness as extents (half thickness each side)
    cdef cnp.ndarray[cnp.float64_t, ndim=1] extents = thick_arr * 0.5

    cdef object_struct **result = C.central_to_new_pial(
        poly, <double *>thick_arr.data, <double *>extents.data,
        1 if check_intersect else 0, sigma, iterations,
        1 if verbose else 0)

    if result == NULL:
        raise RuntimeError("central_to_new_pial failed")

    cdef PolygonsMesh out_mesh = _wrap_object(result[0], owns=True)
    free(result)

    return polygons_to_arrays(out_mesh)


# ===================================================================
# Single-unit ROI statistics  (building block for CAT_Surf2ROIMulti)
# ===================================================================
def surf2roi_unit(str src_sphere_file, str trg_sphere_file,
                  str annot_file, str vals_file):
    """
    Resample annotation labels onto a target sphere and compute
    per-ROI means from a values array.

    This is the single-unit building block for ``CAT_Surf2ROIMulti``.
    Call it once per hemisphere / atlas and aggregate the results with
    :func:`cat_surf.surf2roi_multi`.

    Parameters
    ----------
    src_sphere_file : str
        Source sphere whose vertex count matches the annotation.
    trg_sphere_file : str
        Target sphere to resample onto.
    annot_file : str
        FreeSurfer ``.annot`` annotation file on the source sphere.
    vals_file : str
        Per-vertex values file defined on the *target* sphere.

    Returns
    -------
    stats : list of dict
        Each dict has keys ``"id"`` (int), ``"name"`` (str),
        ``"sum"`` (float), and ``"n"`` (int).  The per-ROI mean is
        ``sum / n``.
    """
    cdef bytes b_src_sph  = src_sphere_file.encode("utf-8")
    cdef bytes b_trg_sph  = trg_sphere_file.encode("utf-8")
    cdef bytes b_annot    = annot_file.encode("utf-8")
    cdef bytes b_vals     = vals_file.encode("utf-8")

    cdef File_formats fmt
    cdef int n_objects = 0
    cdef object_struct **src_sph_objs = NULL
    cdef object_struct **trg_sph_objs = NULL
    cdef polygons_struct *src_sph_poly = NULL
    cdef polygons_struct *trg_sph_poly = NULL

    cdef int n_values = 0
    cdef int *annot_in = NULL
    cdef int n_table = 0
    cdef C.ATABLE *atable = NULL
    cdef int *labels_trg = NULL

    cdef int n_vals = 0
    cdef double *vals = NULL

    cdef C.CAT_ROIStat *stats = NULL
    cdef int n_stats = 0
    cdef int i
    cdef Status st

    try:
        if C.input_graphics_any_format(b_src_sph, &fmt, &n_objects,
                                        &src_sph_objs) != OK:
            raise IOError(f"Cannot read source sphere: {src_sphere_file}")
        if n_objects != 1 or get_object_type(src_sph_objs[0]) != POLYGONS:
            raise ValueError(
                f"{src_sphere_file}: must contain exactly one polygons object")
        src_sph_poly = get_polygons_ptr(src_sph_objs[0])

        if C.input_graphics_any_format(b_trg_sph, &fmt, &n_objects,
                                        &trg_sph_objs) != OK:
            raise IOError(f"Cannot read target sphere: {trg_sphere_file}")
        if n_objects != 1 or get_object_type(trg_sph_objs[0]) != POLYGONS:
            raise ValueError(
                f"{trg_sphere_file}: must contain exactly one polygons object")
        trg_sph_poly = get_polygons_ptr(trg_sph_objs[0])

        if C.read_annotation_table(b_annot, &n_values, &annot_in,
                                   &n_table, &atable) != 0:
            raise IOError(f"Cannot read annotation: {annot_file}")

        # Resample integer annotation labels src → trg
        st = C.CAT_ResampleAnnotationLabels(
            src_sph_poly, trg_sph_poly, annot_in, &labels_trg)
        if st != OK:
            raise RuntimeError("CAT_ResampleAnnotationLabels failed")

        # Read per-vertex values on target sphere
        if C.input_values_any_format(b_vals, &n_vals, &vals) != OK:
            raise IOError(f"Cannot read values: {vals_file}")
        if n_vals != trg_sph_poly.n_points:
            raise ValueError(
                f"#values ({n_vals}) != #points in target sphere "
                f"({trg_sph_poly.n_points})")

        # Compute per-label means
        st = C.CAT_ComputeROIMeansFromLabels(
            labels_trg, vals, trg_sph_poly.n_points,
            atable, n_table, &stats, &n_stats)
        if st != OK:
            raise RuntimeError("CAT_ComputeROIMeansFromLabels failed")

        result = []
        for i in range(n_stats):
            nm = stats[i].name.decode("utf-8") if stats[i].name else "unknown"
            result.append({
                "id":   stats[i].id,
                "name": nm,
                "sum":  stats[i].sum,
                "n":    stats[i].n,
            })
        return result

    finally:
        if annot_in  != NULL: free(annot_in)
        if labels_trg != NULL: free(labels_trg)
        if vals      != NULL: free(vals)
        if stats     != NULL: free(stats)
        if atable    != NULL: free(atable)
        if src_sph_objs != NULL:
            delete_object(src_sph_objs[0])
            free(src_sph_objs)
        if trg_sph_objs != NULL:
            delete_object(trg_sph_objs[0])
            free(trg_sph_objs)


# ===================================================================
# Surface ratio  (mirrors CAT_SurfRatio)
# ===================================================================
def surf_ratio(vertices, faces, double radius=20.0, bint normalize=True):
    """
    Compute per-vertex surface ratio based on the method of Toro et al. 2008.

    Mirrors ``CAT_SurfRatio``.  The ratio measures local gyrification by
    comparing the area of a geodesic disc around each vertex to the area
    of the corresponding region on the convex hull.

    Parameters
    ----------
    vertices : array_like, shape (V, 3)
    faces    : array_like, shape (F, 3)
    radius   : float
        Neighbourhood radius in mm (default 20.0).  When negative the
        radius is estimated automatically so that the global surface
        ratio is close to the global gyrification index.
    normalize : bool
        Normalize for individual surface area to make the measure
        scale-invariant (default True).

    Returns
    -------
    ratio_values : ndarray, shape (V,), float64
        Per-vertex surface ratio.
    """
    cdef PolygonsMesh mesh = _ensure_mesh(vertices, faces)
    cdef polygons_struct *poly = mesh.ptr()
    cdef int n = poly.n_points

    cdef double *ratio_ptr = C.get_surface_ratio(
        radius, poly, 1 if normalize else 0)
    if ratio_ptr == NULL:
        raise RuntimeError("get_surface_ratio returned NULL")

    cdef cnp.ndarray[cnp.float64_t, ndim=1] out = np.empty(n, dtype=np.float64)
    memcpy(<void *>out.data, ratio_ptr, sizeof(double) * <size_t>n)
    free(ratio_ptr)
    return out


# ===================================================================
# Fractal dimension  (mirrors CAT_SurfFractalDimension)
# ===================================================================
def surf_fractal_dimension(vertices, faces, sphere_vertices, sphere_faces,
                           int n_triangles=327680, bint use_sph=True,
                           int maxiters=30, bint smooth=False,
                           bint verbose=False):
    """
    Compute local and global fractal dimension of a cortical surface.

    Mirrors ``CAT_SurfFractalDimension``.  Two algorithms are
    available via ``use_sph``:

    * ``use_sph=True`` (default) — SPH bandwidth reduction method
      (Yotter et al.); produces high-quality local FD maps aligned
      to the reparameterized sphere.
    * ``use_sph=False`` — direct area-scaling resampling; faster but
      lower quality.

    Parameters
    ----------
    vertices, faces : array_like
        Central surface mesh (shape ``(V, 3)`` / ``(F, 3)``).
    sphere_vertices, sphere_faces : array_like
        Spherical parameterization of the same surface.
    n_triangles : int
        Number of triangles for the resampled sphere (SPH mode only,
        default 327680).
    use_sph : bool
        Use the spherical-harmonic method (default True).
    maxiters : int
        Number of scale iterations for the non-SPH method (default 30).
    smooth : bool
        Must stay False.  The local FD values are no longer smoothed here:
        smoothing belongs to the resampling of the values, and the old
        30 mm heat kernel ran on the unit reparameterization sphere, where
        it took hours and returned a constant map.  True raises ValueError.
    verbose : bool
        Print intermediate progress (default False).

    Returns
    -------
    local_fd  : ndarray, float64
        Per-vertex fractal dimension values.  Length equals
        ``sphere.n_points`` (SPH mode) or ``surface.n_points``
        (non-SPH mode).
    global_fd : float
        Global fractal dimension of the surface.
    """
    import tempfile
    import os as _os

    if smooth:
        raise ValueError(
            "surf_fractal_dimension no longer smooths the local FD values; "
            "smooth them when resampling")

    cdef PolygonsMesh surface = _ensure_mesh(vertices, faces)
    cdef PolygonsMesh sphere  = _ensure_mesh(sphere_vertices, sphere_faces)

    # Reparameterization sphere: copy of sphere, centred + unit-radius
    cdef PolygonsMesh reparam = _ensure_mesh(sphere_vertices, sphere_faces)
    cdef polygons_struct *reparam_ptr = reparam.ptr()
    C.translate_to_center_of_mass(reparam_ptr)
    cdef int i
    for i in range(reparam_ptr.n_points):
        C.set_vector_length(&reparam_ptr.points[i], 1.0)

    # Write local FD values to a temporary file, read back as array
    cdef double global_fd = 0.0
    cdef int n_vals = 0
    cdef double *fd_ptr = NULL
    cdef cnp.ndarray[cnp.float64_t, ndim=1] local_fd

    fd_handle, tmp_path = tempfile.mkstemp(suffix=".txt")
    _os.close(fd_handle)
    cdef bytes b_tmp = tmp_path.encode("utf-8")

    try:
        if use_sph:
            global_fd = C.fractal_dimension_sph(
                surface.ptr(), sphere.ptr(), b_tmp,
                n_triangles, reparam_ptr,
                1 if verbose else 0)
        else:
            global_fd = C.fractal_dimension(
                surface.ptr(), sphere.ptr(), maxiters, b_tmp,
                1 if verbose else 0)

        if C.input_values_any_format(b_tmp, &n_vals, &fd_ptr) != OK:
            raise RuntimeError(
                "surf_fractal_dimension: could not read output values")

        local_fd = np.empty(n_vals, dtype=np.float64)
        memcpy(<void *>local_fd.data, fd_ptr,
               sizeof(double) * <size_t>n_vals)
        free(fd_ptr)
        fd_ptr = NULL
    finally:
        if fd_ptr != NULL:
            free(fd_ptr)
        try:
            _os.remove(tmp_path)
        except OSError:
            pass

    return local_fd, global_fd

