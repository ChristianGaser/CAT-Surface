/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Cortical surfaces and thickness of one hemisphere as one chain, with
 * T1Prep's settings (surface_estimation.py).  See CAT_SurfaceChain.h.
 *
 * T1Prep runs every step through the Python binding and a file in between,
 * so every step starts from a mesh freshly built from points and triangles
 * (fresh_mesh(), as the binding's arrays_to_polygons() builds it) and values
 * that cross a file in single precision are rounded to it here as well.
 * That is what makes this chain give the files of T1Prep.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>

#include "CAT_SurfaceChain.h"
#include "CAT_CorrectThicknessFolding.h"
#include "CAT_Deform.h"
#include "CAT_Intersect.h"
#include "CAT_MarchingCubes.h"
#include "CAT_PpmSulci.h"
#include "CAT_Resample.h"
#include "CAT_SphereRelax.h"
#include "CAT_SphereUntangle.h"
#include "CAT_Surf.h"
#include "CAT_SurfPialWhite.h"
#include "CAT_SurfUtils.h"
#include "CAT_Vol.h"
#include "CAT_Vol2SurfUtils.h"
#include "CAT_WarpDemons.h"

/* ---- T1Prep's settings of the single steps (surface_estimation.py) ---- */

/* PBT (_pbt_kwargs) */
#define SE_PBT_N_AVGS          5
#define SE_PBT_MEDIAN_SUBSAMPLE 2
#define SE_PBT_RANGE           0.45
#define SE_PBT_BARRIER_GMTPCT  90.0
#define SE_PBT_BARRIER_Q       0.7
#define SE_PBT_BARRIER_RAMP    0.5
#define SE_PBT_SULCAL_WIDTH    5.0

/* marching cubes */
#define SE_MC_ISOVALUE         0.5
#define SE_MC_ITER_LAPLACIAN   50
#define SE_MC_N_ITER           5
#define SE_MC_STRENGTH_GYRI    0.1
#define SE_MC_STRENGTH_SULCI   1.0
#define SE_MC_SHEET_STRENGTH   1.0
#define SE_MC_SHEET_OFFSET     0.2
#define SE_MC_SIGMA_FACTOR     0.75
#define SE_MC_SHEET_CUTOFF     0.2

/* mesh reduction */
#define SE_REDUCE_RATIO        0.25
#define SE_REDUCE_AGGRESSIVE   7.0

/* deformation of the central surface */
#define SE_DEFORM_W1           0.1
#define SE_DEFORM_W2           0.1
#define SE_DEFORM_W3           1.0
#define SE_DEFORM_SIGMA        0.2
#define SE_DEFORM_ISOVALUE     0.5
#define SE_DEFORM_ITERATIONS   75

/* repair of self-intersections */
#define SE_FIX_PASSES          10
#define SE_FIX_ITERS           50

/* thickness along the normal: CAT_Vol2Surf -weighted-avg -start -0.4
   -end 0.4 -steps 5 */
#define SE_V2S_START           (-0.4)
#define SE_V2S_END             0.4
#define SE_V2S_STEPS           5
#define SE_V2S_MAX_STEPS       250

/* pial and white surfaces */
#define SE_PW_WEIGHT           0.05
#define SE_PW_SIGMA            0.2
#define SE_PW_ITERATIONS       100
#define SE_PW_METHOD           2

/* folding correction */
#define SE_FOLD_SLOPE          1.0
#define SE_FOLD_MIN            1e-10
#define SE_FOLD_MAX            6.0

/* spherical map */
#define SE_SPHERE_STOP_AT      6

/* Wall-clock seconds, for the timings printed under verbose. */
static double
wall_time(void)
{
    struct timeval tv;

    gettimeofday(&tv, NULL);
    return (double)tv.tv_sec + 1e-6 * (double)tv.tv_usec;
}

static void
step_done(const CAT_SurfEstimateOptions *opts, const char *name, double t0)
{
    if (opts->verbose)
        printf("CAT_SurfEstimate: %-34s %7.1f s\n", name, wall_time() - t0);
}

/**
 * \brief Build a triangle mesh from the points and triangles of another, as
 *        the binding's arrays_to_polygons() builds it from arrays.
 *
 * \param src    (in) mesh whose triangles are copied; every item must be a
 *                    triangle
 * \param points (in) vertex positions to use, src->n_points of them, or NULL
 *                    for those of src
 * \return the new object (normals computed, no neighbours or bintree), or
 *         NULL when out of memory or src is not a triangle mesh
 */
static object_struct *
fresh_mesh(polygons_struct *src, const Point *points)
{
    object_struct *obj;
    polygons_struct *p;
    Point *pts;
    Vector *nrm;
    int *idx, *end;
    int i, k, start;

    if (!src || src->n_points <= 0 || src->n_items <= 0)
        return NULL;
    for (i = 0; i < src->n_items; i++)
    {
        start = (i == 0) ? 0 : src->end_indices[i - 1];
        if (src->end_indices[i] - start != 3)
            return NULL;
    }

    obj = create_object(POLYGONS);
    if (!obj)
        return NULL;
    p = get_polygons_ptr(obj);
    initialize_polygons(p, WHITE, NULL);

    pts = (Point *)malloc(sizeof(Point) * (size_t)src->n_points);
    nrm = (Vector *)malloc(sizeof(Vector) * (size_t)src->n_points);
    idx = (int *)malloc(sizeof(int) * 3 * (size_t)src->n_items);
    end = (int *)malloc(sizeof(int) * (size_t)src->n_items);
    if (!pts || !nrm || !idx || !end)
    {
        free(pts);
        free(nrm);
        free(idx);
        free(end);
        delete_object(obj);
        return NULL;
    }

    memcpy(pts, points ? points : src->points,
           sizeof(Point) * (size_t)src->n_points);
    for (i = 0; i < src->n_items; i++)
    {
        start = (i == 0) ? 0 : src->end_indices[i - 1];
        for (k = 0; k < 3; k++)
            idx[3 * i + k] = src->indices[start + k];
        end[i] = 3 * (i + 1);
    }

    p->n_points = src->n_points;
    p->points = pts;
    p->normals = nrm;
    p->n_items = src->n_items;
    p->indices = idx;
    p->end_indices = end;
    p->neighbours = NULL;
    p->visibilities = NULL;
    p->bintree = NULL;
    compute_polygon_normals(p);

    return obj;
}

/* Replace *obj by a fresh mesh of itself, as a write and a read do. */
static int
refresh(object_struct **obj)
{
    object_struct *fresh = fresh_mesh(get_polygons_ptr(*obj), NULL);

    if (!fresh)
        return 0;
    delete_object(*obj);
    *obj = fresh;
    return 1;
}

static Point *
copy_points(polygons_struct *p)
{
    Point *pts = (Point *)malloc(sizeof(Point) * (size_t)p->n_points);

    if (pts)
        memcpy(pts, p->points, sizeof(Point) * (size_t)p->n_points);
    return pts;
}

/**
 * \brief Sample a volume along the inward normal at offsets in mm and
 *        collapse the samples by the weighted average of CAT_Vol2Surf
 *        -weighted-avg (the grid extended to cover the Gaussian tails).
 *
 * The arithmetic is that of cat_surf.vol2surf() without a thickness, so the
 * values are the binding's bit for bit.
 */
static int
sample_waverage(polygons_struct *poly, float *vol, int dims[3],
                nifti_image *nii, double grid_start, double grid_end,
                int grid_steps, double *values)
{
    double length[SE_V2S_MAX_STEPS], kernel[SE_V2S_MAX_STEPS];
    double val[SE_V2S_MAX_STEPS];
    double step_size, start1, end1, px, py, pz, nx, ny, nz, pos, v;
    int grid_increase, steps1, i, j, idx;

    if (grid_steps <= 1)
        return 1;
    grid_increase = (int)round(2.0 * (grid_steps - 1.0) / 3.0);
    if (grid_increase % 2)
        grid_increase++;
    step_size = (grid_end - grid_start) / (grid_steps - 1.0);
    steps1 = grid_steps + grid_increase;
    start1 = grid_start - grid_increase * step_size / 2.0;
    end1 = grid_end + grid_increase * step_size / 2.0;
    if (steps1 > SE_V2S_MAX_STEPS)
        return 1;

    for (j = 0; j < steps1; j++)
        length[j] = start1 + ((double)j / (steps1 - 1.0)) * (end1 - start1);
    memset(kernel, 0, sizeof(kernel));
    CAT_Vol2SurfBuildGaussianKernel50(grid_steps, steps1, kernel);

    compute_polygon_normals(poly);
    for (i = 0; i < poly->n_points; i++)
    {
        nx = -poly->normals[i].coords[0];
        ny = -poly->normals[i].coords[1];
        nz = -poly->normals[i].coords[2];
        px = poly->points[i].coords[0];
        py = poly->points[i].coords[1];
        pz = poly->points[i].coords[2];
        for (j = 0; j < steps1; j++)
        {
            pos = length[j];
            v = isoval(vol, (float)(px + pos * nx), (float)(py + pos * ny),
                       (float)(pz + pos * nz), dims, nii);
            if (isnan(v))
                v = 0.0;
            val[j] = v;
        }
        values[i] = CAT_Vol2SurfEvaluateFunction(val, steps1, F_WAVERAGE,
                                                 kernel, &idx);
    }
    return 0;
}

/**
 * \brief Set T1Prep's defaults.
 *
 * \param opts (out) options to initialise
 */
void
CAT_SurfEstimateOptionsInit(CAT_SurfEstimateOptions *opts)
{
    if (!opts)
        return;
    memset(opts, 0, sizeof(*opts));
    opts->vessel = 1;
    opts->median_filter = 1;
    opts->pre_fwhm = 2.0;
    opts->correct_thickness = CAT_SURFEST_CORRECT_THICKNESS;
    opts->barrier_ref_contra = 0.0;
    opts->pial_white = 1;
    opts->correct_folding = 1;
    opts->sphere = 1;
    opts->keep_volumes = 0;
    opts->verbose = 0;
}

/**
 * \brief PBT options of the chain: the library defaults with T1Prep's sulcal
 *        barrier, gate, median filter and thickness correction.
 *
 * \param opts (in)  options of the chain
 * \param pbt  (out) options for CAT_VolComputePbt() and
 *                   CAT_VolPbtBarrierReference()
 */
void
CAT_SurfEstimatePbtOptions(const CAT_SurfEstimateOptions *opts,
                           CAT_PbtOptions *pbt)
{
    CAT_PbtOptionsInit(pbt);
    pbt->n_avgs = SE_PBT_N_AVGS;
    pbt->n_median_filter = opts->median_filter;
    pbt->median_subsample = SE_PBT_MEDIAN_SUBSAMPLE;
    pbt->range = SE_PBT_RANGE;
    pbt->sulcal_barrier = 1;
    pbt->barrier_gmtfactor = CAT_SURFEST_BARRIER_GMTFACTOR;
    pbt->barrier_gmtpct = SE_PBT_BARRIER_GMTPCT;
    pbt->barrier_q = SE_PBT_BARRIER_Q;
    pbt->barrier_ramp = SE_PBT_BARRIER_RAMP;
    pbt->oriented_filter = 1;
    pbt->correct_thickness = opts->correct_thickness;
    pbt->sulcal_width = SE_PBT_SULCAL_WIDTH;
    pbt->pve_distance = 0;
    pbt->verbose = opts->verbose;
}

/* Copy of the label map as PBT receives it: with the vessel correction. */
static float *
pbt_input(const float *label, int dims[3], double vx[3],
          const CAT_SurfEstimateOptions *opts)
{
    size_t nvox = (size_t)dims[0] * (size_t)dims[1] * (size_t)dims[2];
    float *src = (float *)malloc(sizeof(float) * nvox);

    if (!src)
        return NULL;
    memcpy(src, label, sizeof(float) * nvox);
    if (opts->vessel)
        blood_vessel_correction_pve_float(src, dims, vx);
    return src;
}

static int
check_volume(const float *label, int dims[3], double vx[3])
{
    int k;

    if (!label)
        return 0;
    for (k = 0; k < 3; k++)
        if (dims[k] <= 0 || !isfinite(vx[k]) || vx[k] <= 0.0)
            return 0;
    return 1;
}

/**
 * \brief Reference thickness of the sulcal-barrier gate of a label map,
 *        preprocessed as CAT_SurfEstimate() preprocesses its own.
 *
 * The vessel correction runs on a copy, so the input is not changed.  Pass
 * the result for the other hemisphere as
 * CAT_SurfEstimateOptions::barrier_ref_contra.
 *
 * \param label     (in) hemisphere label map (CSF 1, GM 2, WM 3), x fastest
 * \param dims      (in) its dimensions
 * \param voxelsize (in) its voxel size in mm
 * \param opts      (in) options of the chain (vessel correction, PBT)
 * \return the reference in mm, or a negative value on error
 */
double
CAT_SurfEstimateBarrierReference(const float *label, int dims[3],
                                 double voxelsize[3],
                                 const CAT_SurfEstimateOptions *opts)
{
    CAT_SurfEstimateOptions def;
    CAT_PbtOptions pbt;
    float *src;
    double ref;

    if (!opts)
    {
        CAT_SurfEstimateOptionsInit(&def);
        opts = &def;
    }
    if (!dims || !voxelsize || !check_volume(label, dims, voxelsize))
        return -1.0;

    src = pbt_input(label, dims, voxelsize, opts);
    if (!src)
        return -1.0;
    CAT_SurfEstimatePbtOptions(opts, &pbt);
    ref = CAT_VolPbtBarrierReference(src, dims, voxelsize, &pbt);
    free(src);
    return ref;
}

/**
 * \brief Resample a template atlas onto the subject through the registered
 *        sphere (label interpolation, as CAT_SurfResample -label does).
 *
 * \param tpl_central (in)  central surface of the template
 * \param tpl_sphere  (in)  its sphere; the atlas has one label per vertex
 * \param sphere_reg  (in)  sphere of the subject registered to the template
 * \param annot_in    (in)  labels of the atlas, tpl_sphere->n_points of them
 * \param annot_out   (out) labels on the subject, sphere_reg->n_points of
 *                          them
 * \return 0 on success, non-zero on error
 */
int
CAT_SurfEstimateResampleAnnot(polygons_struct *tpl_central,
                              polygons_struct *tpl_sphere,
                              polygons_struct *sphere_reg,
                              const int *annot_in, int *annot_out)
{
    object_struct **res;
    double *in, *out;
    int i;

    if (!tpl_central || !tpl_sphere || !sphere_reg || !annot_in ||
        !annot_out || tpl_central->n_points != tpl_sphere->n_points)
        return 1;

    in = (double *)malloc(sizeof(double) * (size_t)tpl_sphere->n_points);
    out = (double *)malloc(sizeof(double) * (size_t)sphere_reg->n_points);
    if (!in || !out)
    {
        free(in);
        free(out);
        return 2;
    }
    for (i = 0; i < tpl_sphere->n_points; i++)
        in[i] = (double)annot_in[i];

    /* label interpolation, no areal interpolation (CAT_SurfResample -label) */
    res = resample_surface_to_target_sphere(tpl_central, tpl_sphere,
                                            sphere_reg, in, out, 1, 0);
    if (!res)
    {
        free(in);
        free(out);
        return 3;
    }
    for (i = 0; i < sphere_reg->n_points; i++)
        annot_out[i] = (int)(out[i] + (out[i] >= 0.0 ? 0.5 : -0.5));

    delete_object(res[0]);
    free(res);
    free(in);
    free(out);
    return 0;
}

/**
 * \brief Release what CAT_SurfEstimate() allocated and reset the result.
 *
 * \param res (in/out) result
 */
void
CAT_SurfEstimateResultFree(CAT_SurfEstimateResult *res)
{
    if (!res)
        return;
    if (res->central)
        delete_object(res->central);
    if (res->pial)
        delete_object(res->pial);
    if (res->white)
        delete_object(res->white);
    if (res->sphere)
        delete_object(res->sphere);
    if (res->sphere_reg)
        delete_object(res->sphere_reg);
    free(res->pbt);
    free(res->thickness);
    free(res->area);
    free(res->gmt);
    free(res->ppm);
    memset(res, 0, sizeof(*res));
}

/* ---- the steps of the chain ---- */

/* Spherical map of the central surface: inflation (stop_at 6), metric
   relaxation and fold removal, as cat_surf.surf_to_sphere(stop_at=6,
   relax=True) and T1Prep's _inflate_to_sphere() run them. */
static int
make_sphere(polygons_struct *central, const CAT_SurfEstimateOptions *opts,
            CAT_SurfEstimateResult *res)
{
    object_struct *original, *sphere, *before_unfold;
    CAT_SphereRelaxOpts relax;
    char reason[256];
    int rc;

    original = fresh_mesh(central, NULL);
    sphere = fresh_mesh(central, NULL);
    if (!original || !sphere)
    {
        if (original)
            delete_object(original);
        if (sphere)
            delete_object(sphere);
        return 2;
    }

    surf_to_sphere(get_polygons_ptr(sphere), SE_SPHERE_STOP_AT, opts->verbose);
    if (CAT_SphereMapCheck(get_polygons_ptr(sphere), NULL, NULL, reason,
                           (int)sizeof(reason)) != 0)
    {
        fprintf(stderr, "CAT_SurfEstimate: the sphere is not a spherical map "
                "after the inflation: %s; no spherical registration\n", reason);
        res->sphere_failed = 1;
        delete_object(original);
        delete_object(sphere);
        return 0;
    }

    CAT_SphereRelaxOptionsInit(&relax);
    relax.verbose = opts->verbose;
    if (CAT_SphereRelaxMetric(get_polygons_ptr(original),
                              get_polygons_ptr(sphere), &relax) != 0)
    {
        fprintf(stderr, "CAT_SurfEstimate: CAT_SphereRelaxMetric failed\n");
        delete_object(original);
        delete_object(sphere);
        return 3;
    }

    /* T1Prep runs the whole inflation again without the fold removal when
       that fails; both are deterministic, so the relaxed sphere is kept */
    before_unfold = fresh_mesh(get_polygons_ptr(sphere), NULL);
    if (!before_unfold)
    {
        delete_object(original);
        delete_object(sphere);
        return 2;
    }
    rc = CAT_SphereRemoveFolds(get_polygons_ptr(original),
                               get_polygons_ptr(sphere), opts->verbose);
    if (rc < 0)
    {
        fprintf(stderr, "CAT_SurfEstimate: the fold removal failed; the sphere "
                "keeps its folds\n");
        delete_object(sphere);
        sphere = before_unfold;
        res->sphere_folds_kept = 1;
    }
    else
        delete_object(before_unfold);
    delete_object(original);

    if (CAT_SphereMapCheck(get_polygons_ptr(sphere), NULL, NULL, reason,
                           (int)sizeof(reason)) != 0)
    {
        fprintf(stderr, "CAT_SurfEstimate: the sphere is not a spherical map "
                "after the relaxation or fold removal: %s; no spherical "
                "registration\n", reason);
        res->sphere_failed = 1;
        delete_object(sphere);
        return 0;
    }

    if (!refresh(&sphere))
    {
        delete_object(sphere);
        return 2;
    }
    res->sphere = sphere;
    return 0;
}

/* Spherical Demons with its defaults and -unfold, on fresh meshes of all
   four inputs, as cat_surf.cli.surf_spherical_demon() reads them. */
static int
register_sphere(polygons_struct *central, polygons_struct *sphere,
                polygons_struct *tpl_central, polygons_struct *tpl_sphere,
                const CAT_SurfEstimateOptions *opts,
                CAT_SurfEstimateResult *res)
{
    object_struct *src, *src_sph, *trg, *trg_sph, *warped;
    CAT_WarpDemonsOptions opt;
    Status st;
    int rc = 0;

    src = fresh_mesh(central, NULL);
    src_sph = fresh_mesh(sphere, NULL);
    trg = fresh_mesh(tpl_central, NULL);
    trg_sph = fresh_mesh(tpl_sphere, NULL);
    warped = create_object(POLYGONS);
    if (!src || !src_sph || !trg || !trg_sph || !warped)
    {
        rc = 2;
        goto done;
    }

    CAT_WarpDemonsDefaults(&opt);
    opt.unfold = 1;
    opt.verbose = opts->verbose;
    st = CAT_WarpDemonsRegister(get_polygons_ptr(src), get_polygons_ptr(src_sph),
                                get_polygons_ptr(trg), get_polygons_ptr(trg_sph),
                                get_polygons_ptr(warped), &opt);
    if (st != OK)
    {
        fprintf(stderr, "CAT_SurfEstimate: CAT_WarpDemonsRegister failed\n");
        rc = 3;
        goto done;
    }
    if (!refresh(&warped))
    {
        rc = 2;
        goto done;
    }
    res->sphere_reg = warped;
    warped = NULL;

done:
    if (src)
        delete_object(src);
    if (src_sph)
        delete_object(src_sph);
    if (trg)
        delete_object(trg);
    if (trg_sph)
        delete_object(trg_sph);
    if (warped)
        delete_object(warped);
    return rc;
}

/**
 * \brief Cortical surfaces and thickness of one hemisphere, in the order and
 *        with the settings of T1Prep's surface_estimation.py.
 *
 * Every step starts from a mesh built afresh from the points of the step
 * before (fresh_mesh()), as T1Prep's steps do through their file round trip,
 * and values T1Prep passes through a file are rounded to single precision
 * where it does.  A sphere that the inflation and the flow fail to make is
 * reported in res->sphere_failed, not as an error.
 *
 * \param label       (in)  hemisphere label map (CSF 1, GM 2, WM 3), x
 *                          fastest; not changed
 * \param nii         (in)  its header (dimensions, voxel size, world matrix)
 * \param tpl_central (in)  central surface of the registration template, or
 *                          NULL for no registration
 * \param tpl_sphere  (in)  its sphere, or NULL
 * \param opts_in     (in)  options; NULL for the defaults
 * \param res         (out) the result; release with
 *                          CAT_SurfEstimateResultFree(), also after a failure
 * \return 0 on success, 1 for invalid input, 2 when out of memory, 3 when a
 *         step failed (with a message on stderr)
 */
int
CAT_SurfEstimate(float *label, nifti_image *nii,
                 polygons_struct *tpl_central, polygons_struct *tpl_sphere,
                 const CAT_SurfEstimateOptions *opts_in,
                 CAT_SurfEstimateResult *res)
{
    CAT_SurfEstimateOptions opts;
    CAT_PbtOptions pbt;
    CAT_PpmSulciOpts sulci;
    CAT_PialWhiteOptions pw;
    object_struct *mesh = NULL, *obj = NULL;
    polygons_struct *poly;
    Point *ref_points = NULL;
    float *src = NULL, *gmt = NULL, *ppm = NULL, *scratch = NULL;
    double vx[3], w[3], t0, ref, v;
    size_t nvox;
    int dims[3], i, n, target, rc = 0;

    if (!res)
        return 1;
    memset(res, 0, sizeof(*res));
    if (opts_in)
        opts = *opts_in;
    else
        CAT_SurfEstimateOptionsInit(&opts);

    if (!nii)
        return 1;
    dims[0] = nii->nx;
    dims[1] = nii->ny;
    dims[2] = nii->nz;
    vx[0] = fabs((double)nii->dx);
    vx[1] = fabs((double)nii->dy);
    vx[2] = fabs((double)nii->dz);
    if (!check_volume(label, dims, vx) || opts.median_filter < 0 ||
        !isfinite(opts.pre_fwhm) || opts.pre_fwhm < 0.0 ||
        !isfinite(opts.correct_thickness) ||
        !isfinite(opts.barrier_ref_contra) || opts.barrier_ref_contra < 0.0)
    {
        fprintf(stderr, "CAT_SurfEstimate: invalid input or option\n");
        return 1;
    }
    if ((tpl_central == NULL) != (tpl_sphere == NULL) ||
        (tpl_central && tpl_central->n_points != tpl_sphere->n_points))
    {
        fprintf(stderr, "CAT_SurfEstimate: the template needs a central "
                "surface and its sphere, with the same vertices\n");
        return 1;
    }
    if (tpl_central && !opts.sphere)
    {
        fprintf(stderr, "CAT_SurfEstimate: the registration needs the "
                "sphere\n");
        return 1;
    }
    nvox = (size_t)dims[0] * (size_t)dims[1] * (size_t)dims[2];

    /* ---- 1. projection-based thickness ---- */
    t0 = wall_time();
    src = pbt_input(label, dims, vx, &opts);
    gmt = (float *)malloc(sizeof(float) * nvox);
    ppm = (float *)malloc(sizeof(float) * nvox);
    if (!src || !gmt || !ppm)
    {
        rc = 2;
        goto fail;
    }
    CAT_SurfEstimatePbtOptions(&opts, &pbt);
    if (opts.barrier_ref_contra > 0.0)
    {
        ref = CAT_VolPbtBarrierReference(src, dims, vx, &pbt);
        if (ref > 0.0)
        {
            res->barrier_ref = ref;
            res->barrier_ref_used = 0.5 * (ref + opts.barrier_ref_contra);
            pbt.barrier_gmtref = res->barrier_ref_used;
            if (opts.verbose)
                printf("CAT_SurfEstimate: barrier reference %.3f mm, other "
                       "hemisphere %.3f mm -> shared %.3f mm\n", ref,
                       opts.barrier_ref_contra, res->barrier_ref_used);
        }
        else
            fprintf(stderr, "CAT_SurfEstimate: no barrier reference of this "
                    "hemisphere; it is gated by its own\n");
    }
    if (CAT_VolComputePbt(src, gmt, ppm, NULL, NULL, dims, vx, &pbt) != 0)
    {
        fprintf(stderr, "CAT_SurfEstimate: CAT_VolComputePbt failed\n");
        rc = 3;
        goto fail;
    }
    free(src);
    src = NULL;
    step_done(&opts, "thickness (PBT)", t0);

    /* ---- 2. marching cubes on the PPM, then a quarter of the triangles ---- */
    t0 = wall_time();
    scratch = (float *)malloc(sizeof(float) * nvox);
    if (!scratch)
    {
        rc = 2;
        goto fail;
    }
    memcpy(scratch, ppm, sizeof(float) * nvox);
    CAT_PpmSulciOptionsInit(&sulci);
    sulci.strength = SE_MC_STRENGTH_SULCI;
    sulci.sheet_strength = SE_MC_SHEET_STRENGTH;
    sulci.offset = SE_MC_SHEET_OFFSET;
    sulci.sigma_factor = SE_MC_SIGMA_FACTOR;
    sulci.sheet_skeleton = 0;
    sulci.cutoff = SE_MC_SHEET_CUTOFF;
    sulci.verbose = opts.verbose;
    obj = apply_marching_cubes(scratch, nii, label, SE_MC_ISOVALUE,
                               opts.pre_fwhm, SE_MC_ITER_LAPLACIAN, FLT_MAX,
                               opts.median_filter, SE_MC_N_ITER,
                               SE_MC_STRENGTH_GYRI, &sulci,
                               CAT_TOPO_PRECUT_THRESH, opts.verbose);
    free(scratch);
    scratch = NULL;
    if (!obj || get_object_type(obj) != POLYGONS)
    {
        fprintf(stderr, "CAT_SurfEstimate: marching cubes gave no surface\n");
        rc = 3;
        goto fail;
    }
    mesh = fresh_mesh(get_polygons_ptr(obj), NULL);
    delete_object(obj);
    obj = NULL;
    if (!mesh)
    {
        fprintf(stderr, "CAT_SurfEstimate: marching cubes gave no triangle "
                "mesh\n");
        rc = 3;
        goto fail;
    }
    poly = get_polygons_ptr(mesh);
    /* closed mesh: E = 3F/2, so V - E + F = V - F/2 (T1Prep's test) */
    res->euler = poly->n_points - poly->n_items / 2;
    if (res->euler != 2)
        fprintf(stderr, "CAT_SurfEstimate: central surface is not genus 0: "
                "Euler characteristic %d (%d handles)\n", res->euler,
                (2 - res->euler) / 2);
    step_done(&opts, "marching cubes", t0);

    t0 = wall_time();
    /* Python's round() of T1Prep: halves to even, as rint() */
    target = (int)rint(SE_REDUCE_RATIO * poly->n_items);
    if (reduce_mesh_quadrics(poly, target, SE_REDUCE_AGGRESSIVE, 1,
                             opts.verbose) != 0)
    {
        fprintf(stderr, "CAT_SurfEstimate: reduce_mesh_quadrics failed\n");
        rc = 3;
        goto fail;
    }
    if (!refresh(&mesh))
    {
        rc = 2;
        goto fail;
    }
    step_done(&opts, "mesh reduction", t0);

    /* ---- 3. deformation, and the repair with the reduced mesh as the
           way back ---- */
    t0 = wall_time();
    poly = get_polygons_ptr(mesh);
    ref_points = copy_points(poly);
    if (!ref_points)
    {
        rc = 2;
        goto fail;
    }
    w[0] = SE_DEFORM_W1;
    w[1] = SE_DEFORM_W2;
    w[2] = SE_DEFORM_W3;
    surf_deform(poly, ppm, nii, w, SE_DEFORM_SIGMA, (float)SE_DEFORM_ISOVALUE,
                SE_DEFORM_ITERATIONS, 1, opts.verbose);
    if (!refresh(&mesh))
    {
        rc = 2;
        goto fail;
    }
    poly = get_polygons_ptr(mesh);
    remove_intersections_ref(poly, ref_points, SE_FIX_PASSES, SE_FIX_ITERS,
                             opts.verbose);
    free(ref_points);
    ref_points = NULL;
    if (!refresh(&mesh))
    {
        rc = 2;
        goto fail;
    }
    step_done(&opts, "deformation and repair", t0);

    /* ---- 4. thickness along the normal ---- */
    t0 = wall_time();
    poly = get_polygons_ptr(mesh);
    n = poly->n_points;
    res->n_points = n;
    res->pbt = (double *)malloc(sizeof(double) * (size_t)n);
    res->thickness = (double *)malloc(sizeof(double) * (size_t)n);
    res->area = (double *)malloc(sizeof(double) * (size_t)n);
    if (!res->pbt || !res->thickness || !res->area)
    {
        rc = 2;
        goto fail;
    }
    if (sample_waverage(poly, gmt, dims, nii, SE_V2S_START, SE_V2S_END,
                        SE_V2S_STEPS, res->pbt) != 0)
    {
        rc = 3;
        goto fail;
    }
    /* T1Prep passes the values on in a float32 file */
    for (i = 0; i < n; i++)
        res->pbt[i] = (double)(float)res->pbt[i];
    memcpy(res->thickness, res->pbt, sizeof(double) * (size_t)n);
    if (!refresh(&mesh))
    {
        rc = 2;
        goto fail;
    }
    step_done(&opts, "thickness on the surface", t0);

    /* ---- 5. pial and white surfaces; their average is the central one ---- */
    if (opts.pial_white)
    {
        object_struct *pial_obj, *white_obj, *avg;
        polygons_struct *pial, *white;
        Point *mid;

        t0 = wall_time();
        poly = get_polygons_ptr(mesh);
        pial_obj = create_object(POLYGONS);
        white_obj = create_object(POLYGONS);
        if (!pial_obj || !white_obj)
        {
            if (pial_obj)
                delete_object(pial_obj);
            if (white_obj)
                delete_object(white_obj);
            rc = 2;
            goto fail;
        }
        res->pial = pial_obj;
        res->white = white_obj;

        /* the way back of the repair after averaging: the central surface
           as it was before (T1Prep reads it from its file) */
        ref_points = copy_points(poly);
        if (!ref_points)
        {
            rc = 2;
            goto fail;
        }

        CAT_PialWhiteOptionsInit(&pw);
        pw.w1 = SE_PW_WEIGHT;
        pw.w2 = SE_PW_WEIGHT;
        pw.w3 = SE_PW_WEIGHT;
        pw.sigma = SE_PW_SIGMA;
        pw.iterations = SE_PW_ITERATIONS;
        pw.method = SE_PW_METHOD;
        pw.remove_intersect = 1;
        pw.pial_profile = 1;
        pw.verbose = opts.verbose;
        if (CAT_SurfEstimatePialWhite(poly, res->thickness, label, nii,
                                      get_polygons_ptr(pial_obj),
                                      get_polygons_ptr(white_obj), &pw) != 0)
        {
            fprintf(stderr, "CAT_SurfEstimate: CAT_SurfEstimatePialWhite "
                    "failed\n");
            rc = 3;
            goto fail;
        }
        if (!refresh(&res->pial) || !refresh(&res->white))
        {
            rc = 2;
            goto fail;
        }
        pial = get_polygons_ptr(res->pial);
        white = get_polygons_ptr(res->white);
        if (pial->n_points != n || white->n_points != n)
        {
            fprintf(stderr, "CAT_SurfEstimate: pial and white surfaces do not "
                    "match the central surface\n");
            rc = 3;
            goto fail;
        }

        /* the average in double, written in single precision, on the
           triangles of the pial surface (cat_surf.cli.surf_average) */
        mid = (Point *)malloc(sizeof(Point) * (size_t)n);
        if (!mid)
        {
            rc = 2;
            goto fail;
        }
        for (i = 0; i < n; i++)
        {
            int k;
            for (k = 0; k < 3; k++)
                mid[i].coords[k] =
                    (float)(((double)pial->points[i].coords[k] +
                             (double)white->points[i].coords[k]) / 2.0);
        }
        avg = fresh_mesh(pial, mid);
        free(mid);
        if (!avg)
        {
            rc = 2;
            goto fail;
        }
        delete_object(mesh);
        mesh = avg;
        poly = get_polygons_ptr(mesh);
        remove_intersections_ref(poly, ref_points, SE_FIX_PASSES,
                                 SE_FIX_ITERS, opts.verbose);
        free(ref_points);
        ref_points = NULL;
        if (!refresh(&mesh))
        {
            rc = 2;
            goto fail;
        }
        step_done(&opts, "pial and white surfaces", t0);
    }

    /* ---- 6. folding correction of the thickness ---- */
    if (opts.correct_folding)
    {
        t0 = wall_time();
        if (CAT_CorrectThicknessFoldingWeighted(get_polygons_ptr(mesh), n,
                                                res->thickness,
                                                SE_FOLD_SLOPE) != OK)
        {
            fprintf(stderr, "CAT_SurfEstimate: folding correction failed\n");
            rc = 3;
            goto fail;
        }
        for (i = 0; i < n; i++)
        {
            v = res->thickness[i];
            if (v < SE_FOLD_MIN)
                v = SE_FOLD_MIN;
            else if (v > SE_FOLD_MAX)
                v = SE_FOLD_MAX;
            res->thickness[i] = v;
        }
        if (!refresh(&mesh))
        {
            rc = 2;
            goto fail;
        }
        step_done(&opts, "folding correction", t0);
    }

    /* ---- 7. vertex area ---- */
    res->area_total = get_area_of_points(get_polygons_ptr(mesh), res->area);
    if (!refresh(&mesh))
    {
        rc = 2;
        goto fail;
    }

    /* ---- 8. spherical map and registration ---- */
    if (opts.sphere)
    {
        t0 = wall_time();
        rc = make_sphere(get_polygons_ptr(mesh), &opts, res);
        if (rc != 0)
            goto fail;
        step_done(&opts, "spherical map", t0);

        if (tpl_central && res->sphere)
        {
            t0 = wall_time();
            rc = register_sphere(get_polygons_ptr(mesh),
                                 get_polygons_ptr(res->sphere), tpl_central,
                                 tpl_sphere, &opts, res);
            if (rc != 0)
                goto fail;
            step_done(&opts, "spherical registration", t0);
        }
    }

    res->central = mesh;
    mesh = NULL;
    if (opts.keep_volumes)
    {
        res->gmt = gmt;
        res->ppm = ppm;
    }
    else
    {
        free(gmt);
        free(ppm);
    }
    return 0;

fail:
    if (obj)
        delete_object(obj);
    if (mesh)
        delete_object(mesh);
    free(ref_points);
    free(src);
    free(scratch);
    free(gmt);
    free(ppm);
    CAT_SurfEstimateResultFree(res);
    return rc;
}
