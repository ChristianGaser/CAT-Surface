# cython: language_level=3
"""
Cython declarations for libCAT public functions.
"""
from cat_surf._bic_types cimport (
    polygons_struct, object_struct, Status, File_formats, Point, Vector,
    Colour, Object_types, Smallest_int
)
from cat_surf._nifti_types cimport nifti_image


# ---------------------------------------------------------------------------
# CAT_SurfaceIO.h — Surface and value I/O
# ---------------------------------------------------------------------------
from libc.stdio cimport FILE

cdef extern from "CAT_SurfaceIO.h":
    Status input_graphics_any_format(char *filename,
                                     File_formats *fmt,
                                     int *n_objects,
                                     object_struct ***objects)

    Status output_graphics_any_format(char *filename,
                                      File_formats fmt,
                                      int n_objects,
                                      object_struct **objects,
                                      double *opacity)

    Status input_values_any_format(char *filename,
                                   int *n_values,
                                   double **values)

    Status output_values_any_format(const char *filename,
                                    int n_values,
                                    void *values,
                                    int datatype)

    int input_freesurfer(char *, File_formats *, int *, object_struct ***)
    int output_freesurfer(char *, File_formats, int, object_struct **)
    int input_freesurfer_curv(char *, int *, double **)
    int output_freesurfer_curv(char *, int, double *)

    # ATABLE is the FreeSurfer .annot colour-table entry struct.  We
    # only ever pass it through opaquely between read_/write_annotation_table.
    ctypedef struct ATABLE:
        pass
    int read_annotation_table(char *filename, int *n_values,
                              int **annot_out, int *n_table,
                              ATABLE **atable_out)
    int write_annotation_table(char *filename, int n_values, int *annot,
                               int n_table, ATABLE *atable)
    int output_gifti_label(char *fname, int nvertices, int *annotation,
                           int n_labels, ATABLE *atable)

    int input_gifti(char *, File_formats *, int *, object_struct ***,
                    int *, double **)
    int output_gifti(char *, File_formats, int, object_struct **, double *)
    int input_gifti_curv(char *, int *, double **)
    int output_gifti_curv(char *, int, double *)

    ctypedef struct gifti_darray_info:
        int       intent
        char      intent_name[64]
        char      datatype_name[32]
        char      encoding_name[32]
        char      ext_fname[256]
        char      name[128]
        int       num_dim
        int       dims[6]
        long long n_values
        long long n_nonfinite
        int       has_range
        double    min
        double    mean
        double    max

    Status input_gifti_darrays(char *file, int *n_arrays,
                               gifti_darray_info **arrays)


# ---------------------------------------------------------------------------
# CAT_Surf.h — Core surface operations
# ---------------------------------------------------------------------------
cdef extern from "CAT_Surf.h":
    double get_area_of_points(polygons_struct *poly, double *area_values)
    double get_vertex_areas(polygons_struct *poly, double *areas)
    double get_sphere_radius(polygons_struct *poly)
    double *get_surface_ratio(double radius, polygons_struct *polygons,
                              int normalize)

    int    euler_characteristic(polygons_struct *poly, int verbose)

    double compute_point_distance(polygons_struct *s1, polygons_struct *s2,
                                  double *distances, int symmetric)
    double compute_point_distance_mean(polygons_struct *s1,
                                       polygons_struct *s2,
                                       double *distances, int symmetric)
    double compute_point_hausdorff(polygons_struct *s1, polygons_struct *s2,
                                   double *distances, int symmetric)
    double compute_exact_hausdorff(polygons_struct *s1, polygons_struct *s2,
                                   double *distances, int symmetric)

    void correct_bounds_to_target(polygons_struct *source,
                                  polygons_struct *target)
    void correct_bounds_to_target_with_scaling(polygons_struct *source,
                                               polygons_struct *target)

    void areal_smoothing(polygons_struct *poly, double fwhm,
                         int n_iter, int itertype, int *mask, int verbose)
    void distance_smoothing(polygons_struct *poly, double fwhm,
                            int n_iter, int itertype, int *mask, int verbose)

    int  reduce_mesh_quadrics(polygons_struct *poly, int target_faces,
                              double aggressiveness, int preserve_sharp,
                              int verbose)

    void central_to_pial(polygons_struct *central, double *thickness,
                         double *extents, int check_intersect,
                         double sigma, int iterations, int verbose)

    object_struct ** central_to_new_pial(polygons_struct *polygons,
                                         double *thickness,
                                         double *extents,
                                         int check_intersect,
                                         double sigma, int iterations,
                                         int verbose)

    void inflate_surface_and_smooth_fingers(
        polygons_struct *poly, const int iterations,
        const double max_thickness, const int laplace_iter,
        const double laplace_lambda, const double laplace_mu,
        const double laplace_dt, const int verbose)


# ---------------------------------------------------------------------------
# CAT_Complexity.h — Fractal dimension
# ---------------------------------------------------------------------------
cdef extern from "CAT_Complexity.h":
    double fractal_dimension(polygons_struct *surface, polygons_struct *sphere,
                             int maxiters, char *output_file,
                             int debugflag)
    double fractal_dimension_sph(polygons_struct *surface,
                                 polygons_struct *sphere,
                                 char *output_file, int n_triangles,
                                 polygons_struct *reparam,
                                 int debugflag)


# ---------------------------------------------------------------------------
# CAT_Smooth.h — Smoothing
# ---------------------------------------------------------------------------
cdef extern from "CAT_Smooth.h":
    void get_all_polygon_point_neighbours(polygons_struct *poly,
                                          int *n_neighbours_ptr[],
                                          int **neighbours_ptr[])
    void delete_all_polygon_point_neighbours(int *n_neighbours,
                                             int **neighbours)
    void smooth_heatkernel(polygons_struct *poly, double *values,
                           double kernel_size)
    int  smooth_laplacian(polygons_struct *poly, int iters,
                          double alpha, double beta)


# ---------------------------------------------------------------------------
# CAT_Curvature.h — Curvature measures
# ---------------------------------------------------------------------------
cdef extern from "CAT_Curvature.h":
    void get_smoothed_curvatures(polygons_struct *poly, double *curvatures,
                                 double fwhm, int n_iter)
    int compute_sulcus_depth(polygons_struct *poly, double *depth)
    void compute_convexity(polygons_struct *poly, int n_neighbours[],
                           int *neighbours[], double *convexity)
    void compute_local_sharpness(polygons_struct *poly, int n_neighbours[],
                                 int *neighbours[], double *sharpness)
    # Mirror of CAT_SurfCurvature's main routine.  curvtype values are
    # the same as the CLI's; distance is 3.0 for curvtype 0, else 0.0.
    void get_polygon_vertex_curvatures_cg(
        polygons_struct *poly, int n_neighbours[], int *neighbours[],
        double distance, int curvtype, double *curvatures)


# ---------------------------------------------------------------------------
# CAT_SurfUtils.h — Sphere mapping, area normalization
# ---------------------------------------------------------------------------
cdef extern from "CAT_SurfUtils.h":
    void surf_to_sphere(polygons_struct *polygons, int n_triangles,
                        int verbose)
    double get_area_of_points_normalized_to_sphere(
        polygons_struct *polygons, polygons_struct *sphere,
        double *areas)
    void translate_to_center_of_mass(polygons_struct *polygons)
    void set_vector_length(Point *p, double newLength)


# ---------------------------------------------------------------------------
# CAT_CorrectThicknessFolding.h
# ---------------------------------------------------------------------------
cdef extern from "CAT_CorrectThicknessFolding.h":
    Status CAT_CorrectThicknessFoldingWeighted(
        polygons_struct *polygons, int n_vals,
        double *thickness, double slope)
    Status CAT_CorrectThicknessFolding(
        polygons_struct *polygons, int n_vals,
        double *thickness)


# ---------------------------------------------------------------------------
# CAT_Deform.h — Surface deformation
# ---------------------------------------------------------------------------
cdef extern from "CAT_Deform.h":
    void surf_deform(polygons_struct *polygons, float *input,
                     nifti_image *nii_ptr, double w[3], double sigma,
                     float lim, int it, int remove_intersections,
                     int verbose)


# ---------------------------------------------------------------------------
# CAT_Intersect.h — Self-intersection detection and repair
# ---------------------------------------------------------------------------
cdef extern from "CAT_Intersect.h":
    int  find_selfintersections(polygons_struct *polygons, int *defects,
                                int *polydefects, int init)
    int  remove_intersections_iter(polygons_struct *polygons, int max_passes,
                                   int maxiter, int verbose)
    int  remove_intersections_ref(polygons_struct *polygons, const Point *reference,
                                  int max_passes, int maxiter, int verbose)


# ---------------------------------------------------------------------------
# CAT_Resample.h — Spherical resampling
# ---------------------------------------------------------------------------
cdef extern from "CAT_Resample.h":
    object_struct ** resample_surface_to_target_sphere(
        polygons_struct *polygons,
        polygons_struct *polygons_sphere,
        polygons_struct *target_sphere,
        double *input_values,
        double *output_values,
        int label_interpolation,
        int areal_interpolation)


# ---------------------------------------------------------------------------
# CAT_SurfPialWhite.h — Pial / white estimation
# ---------------------------------------------------------------------------
cdef extern from "CAT_SurfPialProfile.h":
    ctypedef struct CAT_PialProfileOptions:
        double isovalue
        double search_out
        double search_in
        double sample_step
        double valley_depth
        double step_fraction
        double max_step
        double max_offset
        double smooth_lambda
        int smooth_passes_start
        int smooth_passes_end
        double tangential_weight
        double concave_weight
        double contact_margin
        double fold_angle
        int iterations
        int verbose

    void CAT_PialProfileOptionsInit(CAT_PialProfileOptions *opts)

cdef extern from "CAT_SurfPialWhite.h":
    ctypedef struct CAT_PialWhiteOptions:
        double w1
        double w2
        double w3
        double sigma
        int iterations
        int method
        int pial_profile
        CAT_PialProfileOptions profile
        int remove_intersect
        int verbose

    void CAT_PialWhiteOptionsInit(CAT_PialWhiteOptions *opts)
    int  CAT_SurfEstimatePialWhite(
             polygons_struct *central,
             const double *thickness_values,
             float *labels,
             nifti_image *nii_ptr,
             polygons_struct *pial_out,
             polygons_struct *white_out,
             const CAT_PialWhiteOptions *opts)


# ---------------------------------------------------------------------------
# CAT_Warp.h — Warp/rotation primitives
# ---------------------------------------------------------------------------
cdef extern from "CAT_Warp.h":
    int INVERSE_WARPING
    void rotate_polygons(polygons_struct *src, polygons_struct *dst,
                         double *rotation_matrix)
    void rotation_to_matrix(double *matrix, double alpha, double beta,
                            double gamma)


# ---------------------------------------------------------------------------
# CAT_Vol2SurfUtils.h — helpers for CAT_Vol2Surf
# ---------------------------------------------------------------------------
cdef extern from "CAT_Vol2SurfUtils.h":
    double CAT_Vol2SurfEvaluateFunction(const double *val_array, int n_val,
                                        int map_func, const double *kernel,
                                        int *index_out)
    void   CAT_Vol2SurfBuildExpKernel(const double *length_array, int n,
                                      double exp_half, double *kernel_out)
    void   CAT_Vol2SurfBuildGaussianKernel50(int grid_steps, int grid_steps1,
                                             double *kernel_out)


# ---------------------------------------------------------------------------
# CAT_Math.h — F_* mapping function enum + clip_data
# ---------------------------------------------------------------------------
cdef extern from "CAT_Math.h":
    int F_MEAN
    int F_MIN
    int F_MAX
    int F_STD
    int F_SUM
    int F_MAXABS
    int F_EXP
    int F_MEDIAN
    int F_RANGE
    int F_WAVERAGE
    int F_MULTI


# ---------------------------------------------------------------------------
# Extras: isoval (used by Vol2Surf), surface normals & areal helpers
# ---------------------------------------------------------------------------
cdef extern from "CAT_Vol.h":
    float isoval(float vol[], float x, float y, float z, int s[],
                 nifti_image *nii_ptr)

cdef extern from "CAT_Surf.h":
    double get_area_of_points_central_to_pial(
        polygons_struct *polygons, double *area_pial_points,
        double *thickness_values, double extent)


# ---------------------------------------------------------------------------
# CAT_MarchingCubes.h — Isosurface extraction
# ---------------------------------------------------------------------------
cdef extern from "CAT_MarchingCubes.h":
    double CAT_TOPO_PRECUT_THRESH
    object_struct *apply_marching_cubes(
        float *input_float,
        nifti_image *nii_ptr,
        float *label,
        double min_threshold,
        double pre_fwhm,
        int iter_laplacian,
        double dist_morph,
        int n_median_filter,
        int n_iter,
        double strength_gyri_mask,
        const CAT_PpmSulciOpts *sulci_opts,
        double topo_sheet,
            int verbose)

    object_struct *apply_marching_cubes_fast(
        float *input_float,
        nifti_image *nii_ptr,
        double min_threshold,
        int iter_laplacian,
        int verbose)


# ---------------------------------------------------------------------------
# CAT_Nlm.h — Non-local means denoising
# ---------------------------------------------------------------------------
cdef extern from "CAT_Nlm.h":
    void sanlm(float *ima, int v, int f, int is_rician,
               double strength, const int *dims)
    void ornlm(float *ima, int v, int f, float h, float sigma,
               const int *dims)
    ctypedef struct CAT_OrnlmOptions:
        int classic
        int normalize
        float sigma
        const float *sigma_map
        int replace_nan
        float nan_value
        int nthreads
    void CAT_OrnlmOptionsInit(CAT_OrnlmOptions *opt)
    int CAT_Ornlm(float *ima, const int *dims, int v, int f, float h,
                  const CAT_OrnlmOptions *options)
    ctypedef struct CAT_OrnlmAdaptiveOptions:
        double strength
        double noise
        double nsr_floor
        double zero_step
        double clip
        int v
        int f
        int nthreads
    ctypedef struct CAT_OrnlmNoise:
        double sigma
        double tissue
        double nsr
        double h
        double blend
        int nvox
    void CAT_OrnlmAdaptiveOptionsInit(CAT_OrnlmAdaptiveOptions *opt)
    int CAT_OrnlmAdaptive(float *ima, const int *dims, const double *voxelsize,
                          const CAT_OrnlmAdaptiveOptions *options,
                          CAT_OrnlmNoise *noise)


# ---------------------------------------------------------------------------
# CAT_VolPbt.h — Projection-based thickness
# ---------------------------------------------------------------------------
cdef extern from "CAT_VolPbt.h":
    ctypedef struct CAT_PbtOptions:
        int n_avgs
        int n_median_filter
        int median_subsample
        double range
        double fill_thresh
        double correct_thickness
        double sulcal_width
        int pve_distance
        int sulcal_barrier
        double barrier_q
        double barrier_local
        double barrier_ramp
        double barrier_gmtpct
        double barrier_gmtfactor
        double barrier_gmtmax
        double barrier_gmtref
        double barrier_dmin
        double barrier_tmin
        double barrier_halfwidth
        int oriented_filter
        double oriented_strength
        double oriented_cutoff
        int fast
        int verbose

    void CAT_PbtOptionsInit(CAT_PbtOptions *opts)
    double CAT_VolPbtBarrierReference(
             const float *src,
             int dims[3],
             double voxelsize[3],
             const CAT_PbtOptions *opts)
    int  CAT_VolComputePbt(
             const float *src,
             float *GMT_out,
             float *PPM_out,
             float *dist_CSF_out,
             float *dist_WM_out,
             int dims[3],
             double voxelsize[3],
             const CAT_PbtOptions *opts)

    void blood_vessel_correction_pve_float(float *Yp0, int dims[3],
                                           double vx_vol[3])


# ---------------------------------------------------------------------------
# CAT_Amap.h / CAT_Bmap.h — Brain tissue segmentation
# ---------------------------------------------------------------------------
cdef extern from "CAT_Amap.h":
    int Amap(float *src, unsigned char *label, unsigned char *prob,
              double *mean, int nc, int niters, int sub, int *dims,
              int pve, double weight_MRF, double *voxelsize,
              int niters_ICM, int verbose, int use_median,
              const double *mrf_class_weights, int use_multistep)
    int Pve5(float *src, unsigned char *prob, unsigned char *label,
             double *mean, int *dims)

cdef extern from "CAT_Bmap.h":
    void Bmap(float *src, unsigned char *label, unsigned char *prob,
              double *mean, int n_classes, int BG, int niters,
              int a, int b, int c, float *bias, int *dims,
              int pve, int verbose)


# ---------------------------------------------------------------------------
# CAT_Sheetness.h — Hessian sheetness and the oriented filters built on it
# ---------------------------------------------------------------------------
cdef extern from "CAT_Sheetness.h":
    ctypedef struct CAT_SheetnessOpts:
        double sigma_min
        double sigma_max
        int n_scales
        double alpha
        double beta
        double c
        double gain
        double normalize
        int skeletonize
        int signed_response
        int polarity
        int verbose

    void CAT_SheetnessOptionsInit(CAT_SheetnessOpts *opts)
    int  CAT_VolSheetness(const float *src, float *sheetness, float *normal,
                          const unsigned char *mask, int dims[3],
                          double voxelsize[3], const CAT_SheetnessOpts *opts)
    int  CAT_VolOrientedMedian(float *vol, const float *sheetness,
                               const float *normal, const unsigned char *mask,
                               int dims[3], double cutoff, int iters)
    long CAT_VolSulcalMedialSet(const float *dist_wm,
                                const unsigned char *mask, float *medial,
                                int dims[3], double q, double t_min)
    void CAT_EigenSym3(const double a[6], double eval[3], double evec3[3])


# ---------------------------------------------------------------------------
# CAT_MeshInfo.h — geometric and topological summary of a mesh (CAT_SurfInfo)
# ---------------------------------------------------------------------------
cdef extern from "CAT_MeshInfo.h":
    int CAT_SURFINFO_SKIPPED

    ctypedef struct surf_info_struct:
        int    n_points
        int    n_polygons
        int    n_triangles
        int    n_nontriangular
        int    n_edges
        int    n_boundary_edges
        int    n_nonmanifold_edges
        int    n_unreferenced_points
        int    n_degenerate_polygons
        int    euler
        int    n_components
        int    closed
        int    genus
        double surface_area
        double volume
        double area_min
        double area_max
        double area_mean
        double edge_min
        double edge_max
        double edge_mean
        double bounds[6]
        double centroid[3]
        int    n_self_intersections
        int    n_triangle_hits
        int    n_intersecting_polygons

    void compute_surf_info(polygons_struct *polygons, surf_info_struct *info,
                           int check_intersections, int verbose)


# ---------------------------------------------------------------------------
# CAT_PpmSulci.h — opening buried sulci in a percentage position map
# ---------------------------------------------------------------------------
cdef extern from "CAT_PpmSulci.h":
    ctypedef struct CAT_PpmSulciOpts:
        double sigma_factor
        double sigma_min
        double sigma_max
        int n_scales
        double sheet_normalize
        int sheet_skeleton
        double sheet_strength
        double thresh
        double band
        double margin
        double strength
        double offset
        double offset_gyri
        double cutoff
        int verbose

    void CAT_PpmSulciOptionsInit(CAT_PpmSulciOpts *opts)
    int  CAT_VolOpenPpmSulci(float *ppm, const float *sheetness,
                             const float *normal, int dims[3],
                             double voxelsize[3], double isovalue,
                             const CAT_PpmSulciOpts *opts)


# ---------------------------------------------------------------------------
# CAT_NiftiLib.h — NIfTI float loader
# ---------------------------------------------------------------------------
cdef extern from "CAT_NiftiLib.h":
    nifti_image *read_nifti_float(const char *filename,
                                  float **data, int read_data)
    int write_nifti_float(const char *output_filename, float *image,
                          int data_type, double slope, int *dim, double *vox,
                          nifti_image *in_ptr)
    int write_nifti_float_4d(const char *output_filename, float *image,
                             int data_type, double slope, int *dim, int nt,
                             double *vox, nifti_image *in_ptr)


# ---------------------------------------------------------------------------
# CAT_SegmentIO.h — what the segmentation tools share for their files
# ---------------------------------------------------------------------------
cdef extern from "CAT_SegmentIO.h":
    int CAT_SegmentIOSameGrid(const nifti_image *a, const nifti_image *b)
    int CAT_SegmentIOVoxelSize(const nifti_image *hdr, double vox[3])
    void CAT_SegmentIODerivedHeader(nifti_image *hdr)
    int CAT_SegmentIOCheckOutput(const char *file, int nifti)
    char *CAT_SegmentIOTemplateName(const char *first, int k)
    char *CAT_SegmentIOGsBeside(const char *first)
    int CAT_SegmentIOWriteBytes(const char *file, unsigned char *data,
                                const int dims[3], int nvol,
                                const nifti_image *hdr)
    int CAT_SegmentIOWriteDeformation(const char *file, const float *vox,
                                      const int dims[3], const double vmat[16],
                                      const nifti_image *grid)
    int CAT_SegmentIOWriteLattice(const char *file, float *map,
                                  const int odims[3], const double start[3],
                                  const double step[3], const double vox[3],
                                  const nifti_image *hdr)


# ---------------------------------------------------------------------------
# CAT_Vol.h — Volume smoothing (partial; see full header for other funcs)
# ---------------------------------------------------------------------------
cdef extern from "CAT_Vol.h":
    void smooth3(void *vol, int dims[3], double voxelsize[3],
                 double s[3], int use_mask, int datatype)
    void morph_dilate_geodesic(unsigned char *mask, const unsigned char *region,
                               int dims[3], int niter, int alternate)
    void morph_box(const unsigned char *src, unsigned char *dst, int dims[3],
                   int radius, int op)
    void bspline_sample(const float *vol, int dims[3], const float *grid,
                        size_t npoints, float *out, int align_corners,
                        int prefilter, int use_mask, float mask_value)


# ---------------------------------------------------------------------------
# CAT_Calc.h — Voxel-wise image calculator
# ---------------------------------------------------------------------------
cdef extern from "CAT_Calc.h":
    ctypedef struct CAT_CalcExpr:
        pass

    CAT_CalcExpr *CAT_CalcParse(const char *expression, int n_img,
                                char *err, int err_len)
    void CAT_CalcFree(CAT_CalcExpr *expr)
    int  CAT_CalcUsesMatrix(const CAT_CalcExpr *expr)
    int  CAT_CalcApply(const CAT_CalcExpr *expr, double **images,
                       int n_img, size_t nvox, double *out)


# ---------------------------------------------------------------------------
# CAT_ROIStats.h — ROI statistics from resampled annotation labels
# ---------------------------------------------------------------------------
cdef extern from "CAT_ROIStats.h":
    ctypedef struct CAT_ROIStat:
        int         id
        const char *name
        double      sum
        int         n

    Status CAT_ResampleAnnotationLabels(
        polygons_struct *src_sphere,
        polygons_struct *trg_sphere,
        const int *labels_src,
        int **labels_trg)

    Status CAT_ComputeROIMeansFromLabels(
        const int *labels,
        const double *vals,
        int n_points,
        const ATABLE *atable,
        int n_labels,
        CAT_ROIStat **out_stats,
        int *out_n_stats)


# ---------------------------------------------------------------------------
# CAT_BBReg.h — Boundary-Based Registration
# ---------------------------------------------------------------------------
cdef extern from "CAT_BBReg.h":
    ctypedef struct CAT_RigidParams:
        double tx, ty, tz
        double rx, ry, rz

    ctypedef struct CAT_SurfData:
        polygons_struct *surface
        float           *cortex_mask
        float           *thickness
        double           gm_proj_frac

    double CAT_BBREG_COST_EMPTY

    ctypedef struct CAT_BBRegOpts:
        double wm_dist
        double gm_dist
        double gm_proj_frac
        double slope
        int    invert_contrast
        double grid_range_mm
        double grid_range_rad
        int    grid_steps
        int    max_iter
        double tol
        int    dof
        double fwhm
        double fwhm_bbr
        int    vol_reg_levels
        int    vol_reg_bins
        int    vol_reg_iter

    void   CAT_BBRegOptionsInit(CAT_BBRegOpts *opts)

    ctypedef struct CAT_AffineParams:
        CAT_RigidParams rigid
        double sx, sy, sz
        double hxy, hxz, hyz
        double centre[3]

    void   CAT_BBReg_params_to_matrix(const CAT_RigidParams *p,
                                      double m[16])
    void   CAT_BBReg_apply_matrix(polygons_struct *surface,
                                  const double m[16])
    void   CAT_BBReg_invert_matrix(const double m[16], double inv[16])
    void   CAT_BBReg_invert_affine(const double m[16], double inv[16])
    void   CAT_BBReg_affine_to_matrix(const CAT_AffineParams *p,
                                      double m[16])
    void   CAT_BBReg_affine_init(const CAT_RigidParams *rigid,
                                 const CAT_SurfData *surfs, int n_surfs,
                                 CAT_AffineParams *p)

    double CAT_BBReg_cost_matrix(const double m[16],
                                 const CAT_SurfData *surfs, int n_surfs,
                                 float *vol, nifti_image *nii_ptr,
                                 int dims[3],
                                 double wm_dist, double gm_dist,
                                 double slope, int invert_contrast)

    double CAT_BBReg_cost(const CAT_RigidParams *p,
                          const CAT_SurfData *surfs, int n_surfs,
                          float *vol, nifti_image *nii_ptr, int dims[3],
                          double wm_dist, double gm_dist,
                          double slope, int invert_contrast)

    double CAT_BBReg_optimise(const CAT_RigidParams *p_init,
                              CAT_RigidParams *p_best,
                              const CAT_SurfData *surfs, int n_surfs,
                              float *vol, nifti_image *nii_ptr, int dims[3],
                              double wm_dist, double gm_dist,
                              double slope, int invert_contrast,
                              double grid_range_mm, double grid_range_rad,
                              int grid_steps, int max_iter, double tol,
                              int verbose)

    double CAT_BBReg_optimise_affine(const CAT_AffineParams *p_init,
                                     CAT_AffineParams *p_best, int dof,
                                     const CAT_SurfData *surfs, int n_surfs,
                                     float *vol, nifti_image *nii_ptr,
                                     int dims[3],
                                     double wm_dist, double gm_dist,
                                     double slope, int invert_contrast,
                                     int max_iter, double tol, int verbose)

    int    CAT_BBReg_detect_contrast(const CAT_RigidParams *p,
                                     const CAT_SurfData *surfs, int n_surfs,
                                     float *vol, nifti_image *nii_ptr,
                                     int dims[3],
                                     double wm_dist, double gm_dist,
                                     int verbose)

    int    CAT_BBReg_write_matrix(const char *filename, const double m[16])


# ---------------------------------------------------------------------------
# CAT_VolumeReg.h — Volume-to-volume rigid registration
# ---------------------------------------------------------------------------
cdef extern from "CAT_VolumeReg.h":
    ctypedef struct CAT_VolumeRegOpts:
        int    n_levels
        double sat_k
        int    max_iter
        int    iscale
        int    verbose

    void   CAT_VolumeRegOptionsInit(CAT_VolumeRegOpts *opts)

    double CAT_VolumeReg_register(float *fixed_vol,
                                  nifti_image *fixed_nii,
                                  int fixed_dims[3],
                                  float *moving_vol,
                                  nifti_image *moving_nii,
                                  int moving_dims[3],
                                  CAT_RigidParams *p_out,
                                  double *scale,
                                  const CAT_VolumeRegOpts *opts)

    double CAT_VolumeReg_register_NMI(float *fixed_vol,
                                      nifti_image *fixed_nii,
                                      int fixed_dims[3],
                                      float *moving_vol,
                                      nifti_image *moving_nii,
                                      int moving_dims[3],
                                      CAT_RigidParams *p_out,
                                      int n_levels, int n_bins,
                                      int max_iter, int verbose)


# ---------------------------------------------------------------------------
# CAT_SphereRelax.h — FreeSurfer-style metric relaxation of a spherical map
# ---------------------------------------------------------------------------
cdef extern from "CAT_SphereRelax.h":
    ctypedef struct CAT_SphereRelaxOpts:
        int    n_rings
        int    max_iter
        double l_nlarea
        double tol
        int    verbose

    void CAT_SphereRelaxOptionsInit(CAT_SphereRelaxOpts *opts)
    int  CAT_SphereRelaxMetric(polygons_struct *surface, polygons_struct *sphere,
                               const CAT_SphereRelaxOpts *opts)


# ---------------------------------------------------------------------------
# CAT_SphereUntangle.h — removal of the folds of a spherical map
# ---------------------------------------------------------------------------
cdef extern from "CAT_SphereUntangle.h":
    int  CAT_SphereRemoveFolds(polygons_struct *surface, polygons_struct *sphere,
                               int verbose)

    ctypedef struct CAT_SphereMapStats:
        int    n_nonfinite
        int    n_triangles
        double folded
        double degree
        double coverage

    int  CAT_SphereMapCheck(polygons_struct *sphere, const double *centre,
                            CAT_SphereMapStats *stats, char *reason,
                            int reason_len)


# ---------------------------------------------------------------------------
# CAT_SurfaceQA.h — quality measures of a central surface and its thickness
# ---------------------------------------------------------------------------
cdef extern from "CAT_SurfaceQA.h":
    double CAT_GLUED_RADIUS
    double CAT_GLUED_NORMAL_DOT
    int    CAT_GLUED_HOPS
    double CAT_THICKNESS_LOWER_CUT
    double CAT_THICKNESS_HIGH_FACTOR

    ctypedef struct CAT_GluedSulciStats:
        int    n_vertices
        int    glued_vertices
        double glued_fraction
        long   contact_pairs
        double area

    ctypedef struct CAT_ThicknessShapeStats:
        int    n_vertices
        double median
        double upper_skewness
        double high_fraction

    int  CAT_SurfGluedSulci(const polygons_struct *poly, double radius,
                            double normal_dot, int hops, unsigned char *glued,
                            CAT_GluedSulciStats *stats)
    int  CAT_ThicknessShape(const double *values, int n, double lower_cut,
                            double high_factor, CAT_ThicknessShapeStats *shape)


# ---------------------------------------------------------------------------
# CAT_SurfaceChain.h — surfaces and thickness of one hemisphere as one chain
# ---------------------------------------------------------------------------
cdef extern from "CAT_SurfaceChain.h":
    double CAT_SURFEST_CORRECT_THICKNESS_AMAP
    double CAT_SURFEST_BARRIER_GMTFACTOR_AMAP

    ctypedef int (*CAT_SurfEstimateStepFn)(const char *name, double seconds,
                                           void *data) noexcept

    ctypedef struct CAT_SurfEstimateOptions:
        int    vessel
        int    median_filter
        double pre_fwhm
        double correct_thickness
        double barrier_gmtfactor
        double barrier_ref_contra
        polygons_struct *initial
        int    pial_white
        int    correct_folding
        int    sphere
        int    keep_volumes
        CAT_SurfEstimateStepFn step
        void  *step_data
        int    verbose

    ctypedef struct CAT_SurfEstimateResult:
        object_struct *central
        object_struct *pial
        object_struct *white
        object_struct *sphere
        object_struct *sphere_reg
        int     n_points
        double *pbt
        double *thickness
        double *area
        float  *gmt
        float  *ppm
        double  barrier_ref
        double  barrier_ref_shared
        int     euler
        int     sphere_failed
        CAT_SphereMapStats sphere_map
        int     sphere_folds_kept
        double  area_total
        int     qa_done
        CAT_GluedSulciStats glued
        CAT_ThicknessShapeStats shape

    void   CAT_SurfEstimateOptionsInit(CAT_SurfEstimateOptions *opts)
    double CAT_SurfEstimateBarrierReference(const float *label, int dims[3],
                                            double voxelsize[3],
                                            const CAT_SurfEstimateOptions *opts)
    int    CAT_SurfEstimate(float *label, nifti_image *nii,
                            polygons_struct *tpl_central,
                            polygons_struct *tpl_sphere,
                            const CAT_SurfEstimateOptions *opts,
                            CAT_SurfEstimateResult *res)
    int    CAT_SurfEstimateWriteJson(const char *file,
                                     const CAT_SurfEstimateResult *res,
                                     const char *label)
    void   CAT_SurfEstimateResultFree(CAT_SurfEstimateResult *res)


# ---------------------------------------------------------------------------
# CAT_Realign.h — Head-motion correction (mcflirt replacement, CAT_VolRealign)
# ---------------------------------------------------------------------------
cdef extern from "CAT_Realign.h":
    ctypedef struct CAT_VolRealignOpts:
        int refvol
        CAT_VolumeRegOpts reg
        int verbose

    ctypedef struct CAT_VolRealignResult:
        int     nt
        int     ref_index
        double *ras
        double *fsl
        double *par
        double *rms_abs
        double *rms_rel
        double *scale
        double  rms_abs_mean
        double  rms_rel_mean

    void CAT_VolRealignOptionsInit(CAT_VolRealignOpts *opts)
    int  CAT_VolRealignEstimate(const float *series,
                                const nifti_image *series_nii,
                                const int dims[3], int nt,
                                const float *ref, const nifti_image *ref_nii,
                                const int ref_dims[3],
                                const CAT_VolRealignOpts *opts,
                                CAT_VolRealignResult *res)
    int  CAT_VolRealignResample(const float *series,
                                const nifti_image *series_nii,
                                const int dims[3], int nt,
                                const nifti_image *ref_nii,
                                const int ref_dims[3],
                                const CAT_VolRealignResult *res, float *out)
    int  CAT_VolRealignWrite(const char *base, const CAT_VolRealignResult *res,
                             int mats, int plots, int rmsabs, int rmsrel)
    void CAT_VolRealignImageName(const char *base, char *image, size_t size)
    void CAT_VolRealignFree(CAT_VolRealignResult *res)


# ---------------------------------------------------------------------------
# CAT_GeodesicShoot.h — geodesic shooting (CAT12/CAT26's optimised shooting)
# ---------------------------------------------------------------------------
cdef extern from "CAT_GeodesicShoot.h":
    ctypedef struct CAT_VolShootOpts:
        double regstr
        int nits
        double ll1th
        double lowres
        double reg_scale
        int hydro
        int hotspot
        int step_control
        int n_threads
        int verbose
    ctypedef struct CAT_VolShootInfo:
        int iterations
        int level_iterations[5]
        double level_res[5]
        double ll_match
        double ll_reg
        int hydro_levels
        int hotspot_corrections
        int step_halvings
        int steps_reverted
        double det_min
        double det_max
    void CAT_VolShootOptionsInit(CAT_VolShootOpts *opts)
    int  CAT_VolShoot(const float **cls, int n_cls, const int *dims,
                      const double *mat, const double *affine,
                      const float **templates, const int *tdims,
                      const double *tmat, double reg_vx, const float *lesion,
                      const CAT_VolShootOpts *opts, float *y, float *iy,
                      float *jac, CAT_VolShootInfo *info)


# ---------------------------------------------------------------------------
# CAT_UnifiedSeg.h — unified segmentation with geodesic shooting
# ---------------------------------------------------------------------------
cdef extern from "CAT_UnifiedSeg.h":
    enum:
        CAT_USEG_NCLASSES
        CAT_USEG_MAXK
        CAT_USEG_AFFREG_NONE
        CAT_USEG_AFFREG_MNI
        CAT_USEG_AFFREG_EASTERN
        CAT_USEG_AFFREG_SUBJ
        CAT_USEG_AFFREG_RIGID
        CAT_USEG_BIAS_DCT
        CAT_USEG_BIAS_SPLINE
        CAT_USEG_AFFINE_ESTIMATE
        CAT_USEG_AFFINE_REFINE
        CAT_USEG_AFFINE_FIXED
    ctypedef struct CAT_UnifiedSegOpts:
        int ngaus[6]
        double samp
        int bias_model
        double biasfwhm
        double biasreg
        int bias_levels
        double tol
        double wp_reg
        int affreg
        int affine_mode
        int affine_weight
        int tpl_first
        int tpl_affine
        int shoot_classes
        double noise
        unsigned int noise_seed
        double est_noise
        double box
        int ornlm
        double ornlm_strength
        int skullstripped
        int est_filtered
        int sanlm
        double sanlm_strength
        int sanlm_rician
        double mrf
        int cleanup
        int pve
        double pve_gm_tol
        int pve_gm_vote
        double pve_mrf
        int pve_head
        CAT_VolShootOpts shoot
        int deform
        CAT_VolShootOpts deform_shoot
        int resegment
        int n_threads
        int verbose
    ctypedef struct CAT_UnifiedSegResult:
        double affine[16]
        double affine_ll
        int n_gauss
        int lkp[48]
        double mg[48]
        double mn[48]
        double vr[48]
        double wp[6]
        int bias_model
        int bias_dims[3]
        double *bias_coef
        double ll
        int n_samples
        double intensity_range[2]
        double noise_estimated
        double noise_added
        double est_noise_sd
        double est_noise_ref
        int est_noise_rician
        double ornlm_nsr
        double ornlm_h
        double ornlm_weight
        int skullstripped
        double head_coverage
        int pve_done
        int pve_head_done
        double pve_mean[3]
        double pve_sd
        double pve_gm_fit
        double pve_gm_spatial
        double pve_gm_volume
        int pve_gm_corrected
        int pve_gm_voted
        double pve_gm_hist
        double pve_mrf_weight
        double pve_mrf_nsr
        double volume[6]
        double pve_volume[6]
        CAT_VolShootInfo shoot
        int deform
        CAT_VolShootInfo deform_shoot
        double time_deform
        double time_total
        double time_filter
        double time_affine
        double time_fit
        double time_write
    void CAT_UnifiedSegOptionsInit(CAT_UnifiedSegOpts *opts)
    void CAT_UnifiedSegResultFree(CAT_UnifiedSegResult *res)
    int  CAT_UnifiedSeg(const float *src, const int *dims, const double *mat,
                        const float **templates, const int *tdims,
                        const double *tmat, const unsigned char *mask,
                        const double *affine, const CAT_UnifiedSegOpts *opts,
                        unsigned char *prob, float *label, unsigned char *pve,
                        float *corrected, float *bias, float *y, float *iy,
                        float *jac, CAT_UnifiedSegResult *res)
    int  CAT_UnifiedSegEx(const float *src, const int *dims, const double *mat,
                          const float **templates, const int *tdims,
                          const double *tmat, const float **deform_templates,
                          const unsigned char *mask, const double *affine,
                          const CAT_UnifiedSegOpts *opts, unsigned char *prob,
                          float *label, unsigned char *pve, float *corrected,
                          float *bias, float *y, float *iy, float *jac,
                          CAT_UnifiedSegResult *res)
    int  CAT_UnifiedSegAffine(const float *src, const int *dims,
                              const double *mat, const float **templates,
                              const int *tdims, const double *tmat,
                              const unsigned char *mask, const double *affine,
                              const CAT_UnifiedSegOpts *opts,
                              CAT_UnifiedSegResult *res)
    int  CAT_UnifiedSegWriteJson(const char *file,
                                 const CAT_UnifiedSegResult *res,
                                 const CAT_UnifiedSegOpts *opts,
                                 const char *image, const char *tpl)


# ---------------------------------------------------------------------------
# CAT_Las.h — local adaptive segmentation (CAT_VolLas)
# ---------------------------------------------------------------------------
cdef extern from "CAT_Las.h":
    enum:
        CAT_LAS_ATLAS_CT
        CAT_LAS_ATLAS_CB
        CAT_LAS_ATLAS_BG
        CAT_LAS_ATLAS_TH
        CAT_LAS_ATLAS_BS
        CAT_LAS_ATLAS_VT
        CAT_LAS_ATLAS_HC
        CAT_LAS_SAMPLE_CSF
        CAT_LAS_SAMPLE_GM
        CAT_LAS_SAMPLE_WM
        CAT_LAS_SAMPLE_REGION
    ctypedef struct CAT_LasOptions:
        double peaks[3]
        int hold_peaks
        double strength
        double fwhm_wm
        double fwhm_gm
        double fwhm_csf
        double res
        double pure
        double grad_wm
        double grad_gm
        double div_pct
        double support
        int subcortical
        double sub_max
        double grad_hom
        int verbose
    ctypedef struct CAT_LasResult:
        double peaks[3]
        double background
        double sample_ml[3]
        double region_ml
        int guards_off[3]
        double level_min[3]
        double level_max[3]
        double level_sd[3]
        double div_limit
    void CAT_LasOptionsInit(CAT_LasOptions *opt)
    int  CAT_Las(const float *src, const float *label,
                 const unsigned char *atlas, const int *dims,
                 const double *voxelsize, const CAT_LasOptions *opt,
                 float *las, float *global_, float *fields,
                 unsigned char *samples, CAT_LasResult *res)
    int  CAT_LasSimple(const float *src, const unsigned char *cls_gm,
                       const unsigned char *cls_wm,
                       const unsigned char *cls_csf, const int *dims,
                       const double *peaks, double lasstr, float *las,
                       float *fields)
    void CAT_LasAtlasToImage(const unsigned char *atlas, const int *adims,
                             const double *world2vox, const float *iy,
                             size_t n, unsigned char *out)


# ---------------------------------------------------------------------------
# CAT_Partition.h — hemisphere partition of a label map (CAT_VolPartition)
# ---------------------------------------------------------------------------
cdef extern from "CAT_Partition.h":
    enum:
        CAT_PART_LABELLED
        CAT_PART_LEFT
        CAT_PART_RIGHT
        CAT_PART_CORTEX
        CAT_PART_FILL
        CAT_PART_VENTRICLE
        CAT_PART_KEEPOUT
        CAT_PART_EXCLUDE
        CAT_PART_BRAINSTEM
        CAT_PART_GUARD_CORTEX
        CAT_PART_GUARD_MTL
        CAT_PART_RESAMPLE_MAX_DIM
        CAT_PART_RESAMPLE_MAX
        CAT_PART_OUT_LEFT
        CAT_PART_OUT_RIGHT
        CAT_PART_OUT_FILL
        CAT_PART_OUT_VENTRICLE
        CAT_PART_OUT_EXCLUDE
        CAT_PART_OUT_GUARD
        CAT_PART_OUT_MASK
    double CAT_PART_CROP_ISLAND
    ctypedef struct CAT_PartitionOptions:
        double atlas_margin
        double cortex_margin
        double side_open
        double side_dilate
        double side_close
        double exclude_margin
        double brainstem_reach
        double fill_reach
        double ventricle_reach
        double keepout_margin
        double mask_close
        double mask_open
        double mask_dilate
        int guard
        int verbose
    ctypedef struct CAT_PartitionResult:
        double fill_ml
        double fill_gm_ml
        double ventricle_ml
        double guard_ml
        double exclude_ml
        double island_ml
        double wm_ml[2]
        double gm_ml[2]
        long euler[2]
    void CAT_PartitionOptionsInit(CAT_PartitionOptions *opt)
    void CAT_PartitionRolesAseg(const unsigned short *atlas, size_t n,
                                unsigned short *roles)
    void CAT_PartitionRolesNmm(const unsigned short *atlas, size_t n,
                               unsigned short *roles)
    void CAT_PartitionAtlasToImage(const unsigned short *atlas,
                                   const int *adims, const double *world2vox,
                                   const float *iy, size_t n,
                                   unsigned short *out)
    int  CAT_Partition(const float *label, const unsigned short *roles,
                       const int *dims, const double *voxelsize,
                       const CAT_PartitionOptions *opt, float *lh, float *rh,
                       unsigned char *parts, CAT_PartitionResult *res)
    int  CAT_PartitionResample(const float *map, const int *dims,
                               const double *voxelsize, double vox,
                               double border, float **out, int *odims,
                               double *start, double *step)


# ---------------------------------------------------------------------------
# CAT_BrainNet.h — the stages around T1Prep's neural networks
# ---------------------------------------------------------------------------
cdef extern from "CAT_Net.h":
    ctypedef struct CAT_Net:
        int (*run)(void *ctx, const char *name, const int *idims,
                   const float *input, const int *odims, float *output) noexcept
        void *ctx

cdef extern from "CAT_BrainNet.h":
    enum:
        CAT_BRAINNET_NX
        CAT_BRAINNET_NY
        CAT_BRAINNET_NZ
    int CAT_BrainNetStrip(const float *img, const int *dims, const double *mat,
                          double threshold, const CAT_Net *net,
                          unsigned char *mask, float *prob)
    int CAT_BrainNetFitSize(const unsigned char *mask, const int *dims,
                            const double *mat, const double *affine,
                            double *scaled, double *scale)
    int CAT_BrainNetSegment(const float *brain, const unsigned char *mask,
                            const int *dims, const double *vx, int correct_bias,
                            int n_threads, const CAT_Net *net, float *label,
                            float *bias)


# ---------------------------------------------------------------------------
# CAT_Dura.h, CAT_NoncorticalGm.h, CAT_Vessels.h, CAT_UnifiedSeg.h,
# CAT_Segment.h — stages of CAT_VolSegment
# ---------------------------------------------------------------------------
cdef extern from "CAT_Dura.h":
    ctypedef struct CAT_DuraRimResult:
        double levels[3]
        double ml
        int skipped
    int CAT_DuraRim(const float *src, const float *label, const int *dims,
                    const double *voxelsize, unsigned char *rim,
                    CAT_DuraRimResult *res)

cdef extern from "CAT_NoncorticalGm.h":
    void CAT_NoncorticalGmRegion(const unsigned short *atlas, size_t n,
                                 unsigned char *region)
    int CAT_NoncorticalGm(const float *label, const unsigned char *region,
                          const int *dims, const double *voxelsize,
                          unsigned char *mask, double *ml)

cdef extern from "CAT_Vessels.h":
    ctypedef struct CAT_VesselResult:
        double ml
        double wm_ml
    int CAT_Vessels(const float *src, const float *label, const float *atlas,
                    const int *dims, const double *voxelsize,
                    unsigned char *mask, CAT_VesselResult *res)

cdef extern from "CAT_Lesions.h":
    int CAT_Lesions(const float *src, const float *label, const float *atlas,
                    const unsigned char *exclude, const int *dims,
                    const double *voxelsize, float *prob, float *signal,
                    double *ml)

cdef extern from "CAT_UnifiedSeg.h":
    double CAT_USEG_LABEL_FWHM
    int CAT_UnifiedSegBias(const float *src, const float *label, const int *dims,
                           const double *vx, double biasfwhm, int n_threads,
                           float *corrected, float *bias)

cdef extern from "CAT_ImageQA.h":
    ctypedef struct CAT_ImageQAResult:
        double iqr
    int CAT_ImageQA(const float *image, const float *label, const int *dims,
                    const double *mat, const double *voxelsize,
                    CAT_ImageQAResult *res)
    void CAT_ImageQAWriteJson(FILE *fp, const CAT_ImageQAResult *res)

cdef extern from "CAT_Regions.h":
    ctypedef struct CAT_Region:
        int id
        char *name
        double gm
        double wm
        double csf
        double all
    int CAT_RegionVolumes(const char *file, const unsigned char *prob,
                          const float *iy, size_t n, const double *tmat,
                          double voxel_ml, CAT_Region **regions) nogil

cdef extern from "CAT_Segment.h":
    ctypedef struct CAT_SegmentAmapOpts:
        int n_iters
        int sub
        double mrf
        int n_iters_icm
        int limit
        int verbose
    void CAT_SegmentAmapOptionsInit(CAT_SegmentAmapOpts *opt)
    int CAT_SegmentAmap(const float *src, const float *label0, const int *dims,
                        const double *voxelsize, const CAT_SegmentAmapOpts *opt,
                        float *label, unsigned char *prob, double *mean,
                        double *changed_ml, double *limited_ml)
    ctypedef int (*CAT_SegmentStepFn)(const char *name, void *data) noexcept
    ctypedef struct CAT_SegmentOpts:
        CAT_UnifiedSegOpts uniseg
        const CAT_Net *net
        int amap
        double vox
        int keep_grid
        CAT_SegmentStepFn step
        void *step_data
        int verbose
    ctypedef struct CAT_SegmentPriors:
        const float *templates[5]
        int tdims[3]
        double tmat[16]
        const unsigned short *atlas
        int adims[3]
        double a_world2vox[16]
        const unsigned short *guard
        int gdims[3]
        double g_world2vox[16]
        const float *vessels
        int vdims[3]
        double v_world2vox[16]
        const float *wmh
        int wdims[3]
        double w_world2vox[16]
    ctypedef struct CAT_SegmentOutputs:
        float *label
        unsigned char *prob
        float *denoised
        float *corrected
        float *las
        float *wmh
        float *y
        float *iy
        float *jac
    ctypedef struct CAT_SegmentHemi:
        float *map
        int dims[3]
        double start[3]
        double step[3]
    ctypedef struct CAT_SegmentGridMaps:
        int dims[3]
        double mat[16]
        double from_image[16]
        float *label
        unsigned char *prob
        float *iy
    ctypedef struct CAT_SegmentResult:
        CAT_SegmentGridMaps grid
        CAT_SegmentHemi lh
        CAT_SegmentHemi rh
    void CAT_SegmentOptionsInit(CAT_SegmentOpts *opt)
    void CAT_SegmentResultFree(CAT_SegmentResult *res)
    int CAT_Segment(const float *src, const int *dims, const double *mat,
                    const double *voxelsize, const CAT_SegmentPriors *priors,
                    const unsigned char *mask, const CAT_SegmentOpts *opts,
                    const CAT_SegmentOutputs *out, CAT_SegmentResult *res)
    int CAT_SegmentWriteJson(const char *file, const CAT_SegmentResult *res,
                             const CAT_SegmentOpts *opts, const char *image)
