/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * CAT_SurfBBReg — Boundary-Based Registration of a volume to a surface.
 *
 * Registers a moving NIfTI volume to one or two WM surfaces (left and/or right
 * hemisphere) using the BBR cost function (Greve & Fischl 2009, NeuroImage
 * 48:63-72), rigidly or, with -dof 9 / 12, affinely.  Outputs a plain 4×4
 * RAS-to-RAS transform matrix and, with -fsl-matrix, the same transform in
 * FSL's convention for flirt -init.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ParseArgv.h>
#include <bicpl.h>

#include "CAT_NiftiLib.h"
#include "CAT_SurfaceIO.h"
#include "CAT_BBReg.h"
#include "CAT_VolumeReg.h"
#include "CAT_Vol.h"
#include "CAT_ArgvCheck.h"

/* -----------------------------------------------------------------------
 * Argument defaults
 * ----------------------------------------------------------------------- */
/* sampling, cost, search, smoothing and NMI initialisation; the defaults are
   CAT_BBRegOptionsInit()'s, set in main() before parsing */
static CAT_BBRegOpts opts;
static int verbose = 0;
static char *output_volume_file = NULL; /* optional coregistered volume output */

/* Surface / label / thickness file names (NULL = not provided) */
static char *lh_surf_file = NULL;
static char *rh_surf_file = NULL;
static char *lh_label_file = NULL;
static char *rh_label_file = NULL;
static char *lh_thick_file = NULL;
static char *rh_thick_file = NULL;

/* Initial parameters (identity transform) */
static double init_tx = 0.0, init_ty = 0.0, init_tz = 0.0;
static double init_rx = 0.0, init_ry = 0.0, init_rz = 0.0;

/* Volume registration (init) options beyond CAT_BBRegOpts */
static double vol_reg_sat     = 4.685;/* Tukey saturation (ROB mode only) */
static int    no_vol_reg      = 0;    /* skip volume registration init    */
static int    vol_reg_rob     = 0;    /* use IRLS/ROB instead of NMI      */
static int    vol_reg_no_iscale = 0;  /* ROB: keep the intensity scale at 1 */
static char  *ref_vol_file    = NULL; /* separate reference volume (T1w)  */
static char  *fsl_matrix_file = NULL; /* transform in FSL's convention    */

/* -----------------------------------------------------------------------
 * Argument table
 * ----------------------------------------------------------------------- */
static ArgvInfo argTable[] =
    {
        {"-lh", ARGV_STRING, (char *)1, (char *)&lh_surf_file,
         "Left-hemisphere white-matter surface file."},

        {"-rh", ARGV_STRING, (char *)1, (char *)&rh_surf_file,
         "Right-hemisphere white-matter surface file."},

        {"-lh-label", ARGV_STRING, (char *)1, (char *)&lh_label_file,
         "Left-hemisphere cortex label (scalar .txt/.mnc/.func.mgh). Vertices"
         " with value <= 0.5 are excluded from the cost. Default: all vertices."},

        {"-rh-label", ARGV_STRING, (char *)1, (char *)&rh_label_file,
         "Right-hemisphere cortex label. Default: all vertices."},

        {"-lh-thickness", ARGV_STRING, (char *)1, (char *)&lh_thick_file,
         "Left-hemisphere cortical thickness scalar file (mm).  Used with"
         " -gm-proj-frac."},

        {"-rh-thickness", ARGV_STRING, (char *)1, (char *)&rh_thick_file,
         "Right-hemisphere cortical thickness scalar file (mm).  Used with"
         " -gm-proj-frac."},

        {"-gm-proj-frac", ARGV_FLOAT, (char *)1, (char *)&opts.gm_proj_frac,
         "Fraction of cortical thickness to use as GM sampling offset."
         " Requires -lh-thickness / -rh-thickness.  0 = use -gm-dist."},

        {"-wm-dist", ARGV_FLOAT, (char *)1, (char *)&opts.wm_dist,
         "Sampling distance inside white matter along inward surface normal (mm)."},

        {"-gm-dist", ARGV_FLOAT, (char *)1, (char *)&opts.gm_dist,
         "Absolute GM sampling offset (mm); used when -gm-proj-frac is 0 or"
         " no thickness file is given."},

        {"-slope", ARGV_FLOAT, (char *)1, (char *)&opts.slope,
         "Saturation slope of the BBR cost function."},

        {"-t2", ARGV_CONSTANT, (char *)1, (char *)&opts.invert_contrast,
         "T2/BOLD contrast (WM darker than GM)."
         " Default: the direction is found at the registered position."},

        {"-t1", ARGV_CONSTANT, (char *)0, (char *)&opts.invert_contrast,
         "T1/FLAIR contrast (WM brighter than GM)."
         " Default: the direction is found at the registered position."},

        {"-grid-range-mm", ARGV_FLOAT, (char *)1, (char *)&opts.grid_range_mm,
         "Half-width of Stage-1 brute-force translation search (mm)."},

        {"-grid-range-rad", ARGV_FLOAT, (char *)1, (char *)&opts.grid_range_rad,
         "Half-width of a Stage-1 rotation search (radians); the grid searches"
         " translations only."},

        {"-grid-steps", ARGV_INT, (char *)1, (char *)&opts.grid_steps,
         "Number of grid steps per translation DOF in Stage-1 search."},

        {"-max-iter", ARGV_INT, (char *)1, (char *)&opts.max_iter,
         "Maximum Powell iterations in Stage-2 optimisation."},

        {"-tol", ARGV_FLOAT, (char *)1, (char *)&opts.tol,
         "Fractional convergence tolerance for Powell optimizer."},

        {"-dof", ARGV_INT, (char *)1, (char *)&opts.dof,
         "Degrees of freedom: 6 (rigid), 9 (+ scales) or 12 (+ shears).  9 and 12"
         " refine the rigid result; the grid search and the volume-registration"
         " initialisation stay rigid."},

        {"-init-tx", ARGV_FLOAT, (char *)1, (char *)&init_tx,
         "Initial x-translation (mm). Default: 0"},
        {"-init-ty", ARGV_FLOAT, (char *)1, (char *)&init_ty,
         "Initial y-translation (mm). Default: 0"},
        {"-init-tz", ARGV_FLOAT, (char *)1, (char *)&init_tz,
         "Initial z-translation (mm). Default: 0"},
        {"-init-rx", ARGV_FLOAT, (char *)1, (char *)&init_rx,
         "Initial x-rotation (radians). Default: 0"},
        {"-init-ry", ARGV_FLOAT, (char *)1, (char *)&init_ry,
         "Initial y-rotation (radians). Default: 0"},
        {"-init-rz", ARGV_FLOAT, (char *)1, (char *)&init_rz,
         "Initial z-rotation (radians). Default: 0"},

        {"-fwhm", ARGV_FLOAT, (char *)1, (char *)&opts.fwhm,
         "Gaussian pre-smoothing FWHM (mm) of both volumes for the volume-based"
         " initialisation.  0 = off."},

        {"-fwhm-bbr", ARGV_FLOAT, (char *)1, (char *)&opts.fwhm_bbr,
         "Gaussian pre-smoothing FWHM (mm) for BBR approach.  Applied to the"
         " moving volume (mid-frame) before the BBR optimizer starts — matching"
         " FreeSurfer mri_segreg --fwhm behaviour.  0 = off."},

        {"-verbose", ARGV_CONSTANT, (char *)1, (char *)&verbose,
         "Print optimisation progress. Default: off"},

        {"-output-volume", ARGV_STRING, (char *)1, (char *)&output_volume_file,
         "Output filename for the coregistered volume.  Only the NIfTI sform/qform"
         " header is updated to reflect the registration transform;"
         " voxel data is not resampled."},

        {"-fsl-matrix", ARGV_STRING, (char *)1, (char *)&fsl_matrix_file,
         "Also write the transform in FSL's convention (flirt -init / -applyxfm"
         " with the volume as -in and the -ref volume as -ref).  Requires -ref,"
         " which must be in the space of the surfaces."},

        /* ----- robust volume registration (init) options ----- */
        {"-ref", ARGV_STRING, (char *)1, (char *)&ref_vol_file,
         "Reference (fixed) volume for NMI-based volume registration initialisation"
         " (e.g. T1w anatomical). When surfaces are provided this initialises BBR;"
         " without surfaces only volume registration is performed."},

        {"-vol-reg-levels", ARGV_INT, (char *)1, (char *)&opts.vol_reg_levels,
         "Number of Gaussian pyramid levels for volume registration."},

        {"-vol-reg-bins", ARGV_INT, (char *)1, (char *)&opts.vol_reg_bins,
         "Number of histogram bins per axis for NMI registration."},

        {"-vol-reg-iter", ARGV_INT, (char *)1, (char *)&opts.vol_reg_iter,
         "Maximum Powell/IRLS iterations per pyramid level."},

        {"-vol-reg-sat", ARGV_FLOAT, (char *)1, (char *)&vol_reg_sat,
         "Tukey saturation multiplier used only with -vol-reg-rob (default: 4.685)."},

        {"-vol-reg-rob", ARGV_CONSTANT, (char *)1, (char *)&vol_reg_rob,
         "Use same-modality IRLS/ROB cost instead of NMI for volume registration."
         " Use this for T1w-to-T1w or EPI-to-EPI alignment."},

        {"-vol-reg-no-iscale", ARGV_CONSTANT, (char *)1, (char *)&vol_reg_no_iscale,
         "With -vol-reg-rob: do not estimate a global intensity scale between"
         " the two volumes (estimated by default)."},

        {"-no-vol-reg", ARGV_CONSTANT, (char *)1, (char *)&no_vol_reg,
         "Skip volume registration initialisation entirely; start BBR from"
         " -init-tx/ty/tz/rx/ry/rz values (or identity)."},

        {NULL, ARGV_END, NULL, NULL, NULL}};

/* -----------------------------------------------------------------------
 * Usage
 * ----------------------------------------------------------------------- */
static void
usage(const char *exe)
{
    CAT_BBRegOpts d;

    CAT_BBRegOptionsInit(&d);
    fprintf(stdout,
            "\nUsage: %s [options] volume_file output_matrix_file\n\n"
            "  Boundary-Based Registration (BBR) of a NIfTI volume to one or both\n"
            "  white-matter surfaces.  Surfaces must be in the same RAS coordinate\n"
            "  space as the volume.  The output is a plain-text 4x4 RAS-to-RAS\n"
            "  transform matrix (volume -> surface space), rigid or, with -dof 9/12,\n"
            "  affine.  This is not the convention of flirt -init; -fsl-matrix writes\n"
            "  that as well.\n\n"
            "  At least one surface must be supplied via -lh and/or -rh.\n\n"
            "  Cortex label files (-lh-label / -rh-label) should contain one float\n"
            "  value per vertex; vertices with value <= 0.5 are excluded from the\n"
            "  cost (equivalent to FreeSurfer ?h.cortex.label masking).\n\n"
            "  Thickness files (-lh-thickness / -rh-thickness) enable fractional GM\n"
            "  projection via -gm-proj-frac: d_gm = frac * thickness[i] per vertex.\n\n"
            "  The cost is that of Greve & Fischl (2009), which needs the direction\n"
            "  of the contrast: -t1 (WM brighter than GM) or -t2 (BOLD, WM darker).\n"
            "  Without either the surface is first registered with a cost for which\n"
            "  either sign counts, the direction is read there and the registration\n"
            "  refined with it.  A wrong direction ends several mm off.\n\n"
            "Options:\n",
            exe);
    fprintf(stdout,
            "  -lh <file>              Left-hemisphere WM surface\n"
            "  -rh <file>              Right-hemisphere WM surface\n"
            "  -lh-label <file>        Left cortex label (per-vertex float, 0/1)\n"
            "  -rh-label <file>        Right cortex label (per-vertex float, 0/1)\n"
            "  -lh-thickness <file>    Left cortical thickness (mm, per-vertex)\n"
            "  -rh-thickness <file>    Right cortical thickness (mm, per-vertex)\n"
            "  -gm-proj-frac <frac>    GM offset = frac * thickness (default: %g)\n"
            "  -wm-dist <mm>           WM sampling offset (default: %g)\n"
            "  -gm-dist <mm>           Absolute GM sampling offset (default: %g)\n"
            "  -slope <val>            BBR cost saturation slope (default: %g)\n"
            "  -t1                     T1/FLAIR contrast (WM > GM)\n"
            "  -t2                     T2/BOLD  contrast (WM < GM)\n"
            "  -grid-range-mm <mm>     Stage-1 translation search range (default: %g)\n"
            "  -grid-range-rad <rad>   Stage-1 rotation range; unused, the grid searches\n"
            "                          translations only (default: %g)\n"
            "  -grid-steps <n>         Stage-1 steps per DOF (default: %d)\n"
            "  -max-iter <n>           Powell max iterations (default: %d)\n"
            "  -tol <val>              Powell convergence tolerance (default: %g)\n"
            "  -dof <6|9|12>           Rigid, + scales or + shears; 9 and 12 refine\n"
            "                          the rigid result (default: %d)\n"
            "  -init-tx/ty/tz <mm>     Initial translation (default: 0)\n"
            "  -init-rx/ry/rz <rad>    Initial rotation (default: 0)\n"
            "  -fwhm <mm>              Gaussian pre-smoothing FWHM of both volumes for\n"
            "                          the vol-reg init (default: %g, 0 = off)\n"
            "  -fwhm-bbr <mm>          Gaussian pre-smoothing FWHM of the moving volume\n"
            "                          (mid-frame) for BBR (default: %g, 0 = off)\n"
            "  -verbose                Print optimisation progress\n"
            "  -output-volume <file>   Save coregistered volume (header update only)\n"
            "  -fsl-matrix <file>      Also write the transform for flirt -init\n"
            "                          (FSL convention; needs -ref)\n"
            "\n",
            d.gm_proj_frac, d.wm_dist, d.gm_dist, d.slope, d.grid_range_mm,
            d.grid_range_rad, d.grid_steps, d.max_iter, d.tol, d.dof, d.fwhm,
            d.fwhm_bbr);
    fprintf(stdout,
            "NMI volume registration (initialisation for BBR):\n"
            "  -ref <file>             T1w reference volume (fixed). Without surfaces,\n"
            "                          only volume registration is performed (no BBR).\n"
            "  -vol-reg-levels <n>     Gaussian pyramid levels (default: %d)\n"
            "  -vol-reg-bins <n>       NMI histogram bins per axis (default: %d)\n"
            "  -vol-reg-iter <n>       Powell iterations per level (default: %d)\n"
            "  -vol-reg-rob            Use IRLS/ROB cost (same-modality) instead of NMI\n"
            "  -vol-reg-sat <val>      Tukey multiplier for -vol-reg-rob (default: %g)\n"
            "  -vol-reg-no-iscale      -vol-reg-rob without the global intensity scale\n"
            "  -no-vol-reg             Skip volume-registration initialisation\n\n",
            d.vol_reg_levels, d.vol_reg_bins, d.vol_reg_iter, vol_reg_sat);
}

/* -----------------------------------------------------------------------
 * Helper: load a surface from file
 * ----------------------------------------------------------------------- */
static polygons_struct *
load_surface(const char *filename)
{
    int n_objects;
    File_formats format;
    object_struct **objects;

    if (input_graphics_any_format((char *)filename, &format, &n_objects, &objects) != OK || n_objects < 1 || get_object_type(objects[0]) != POLYGONS)
    {
        fprintf(stderr, "Error reading surface: %s\n", filename);
        return NULL;
    }
    polygons_struct *poly = get_polygons_ptr(objects[0]);
    compute_polygon_normals(poly);
    return poly;
}

/* -----------------------------------------------------------------------
 * Helper: load per-vertex scalar float array
 * ----------------------------------------------------------------------- */
static float *
load_scalars(const char *filename, int expected_n, const char *desc)
{
    int n_vals = 0;
    double *dvals = NULL;
    float *vals;
    int i;

    if (input_values_any_format((char *)filename, &n_vals, &dvals) != OK)
    {
        fprintf(stderr, "Error reading %s file: %s\n", desc, filename);
        return NULL;
    }
    if (n_vals != expected_n)
    {
        fprintf(stderr,
                "Warning: %s file has %d values but surface has %d vertices; "
                "ignoring.\n",
                desc, n_vals, expected_n);
        free(dvals);
        return NULL;
    }
    vals = (float *)malloc(n_vals * sizeof(float));
    if (!vals)
    {
        fprintf(stderr, "Out of memory loading %s\n", desc);
        free(dvals);
        return NULL;
    }
    for (i = 0; i < n_vals; i++)
        vals[i] = (float)dvals[i];
    free(dvals);
    return vals;
}

/* -----------------------------------------------------------------------
 * Helper: write the volume -> reference transform in FSL's convention
 * ----------------------------------------------------------------------- */
static int
write_fsl_output(const char *filename, const double ras[16],
                 const nifti_image *src, const char *ref_file)
{
    nifti_image *ref = nifti_image_read(ref_file, 0);
    double fsl[16];
    int ret;

    if (!ref)
    {
        fprintf(stderr, "Error reading reference header: %s\n", ref_file);
        return -1;
    }
    set_world_matrix(ref);
    ras_to_fsl_matrix(ras, src, ref, fsl);
    ret = write_fsl_matrix(filename, fsl);
    nifti_image_free(ref);
    if (ret == 0)
        printf("FSL transform written to: %s\n", filename);
    return ret;
}

/* -----------------------------------------------------------------------
 * main
 * ----------------------------------------------------------------------- */
int main(int argc, char *argv[])
{
    char *volume_file, *output_file;
    nifti_image *nii_ptr;
    float *vol = NULL;
    float *vol3d = NULL;  /* mid-frame 3-D buffer used for vol-reg and BBR */
    int dims[3];
    double vox[3];        /* voxel size, for writing -output-volume */
    int nvox3;            /* dims[0]*dims[1]*dims[2] */
    CAT_RigidParams p_init, p_best;
    double m_best[16]; /* surface(T1)→EPI; internal optimizer direction */
    double m_inv[16];  /* EPI→surface(T1); standard output / header direction */
    double final_cost;

    CAT_SurfData surfs[2];
    int n_surfs = 0;

    polygons_struct *lh_poly = NULL;
    polygons_struct *rh_poly = NULL;
    float *lh_label = NULL;
    float *rh_label = NULL;
    float *lh_thick = NULL;
    float *rh_thick = NULL;

    CAT_BBRegOptionsInit(&opts);
    if (ParseArgv(&argc, argv, argTable, 0) || argc != 3)
    {
        usage(argv[0]);
        exit(EXIT_FAILURE);
    }

    /* a leftover that looks like an option is a typo or a removed flag;
       ParseArgv() keeps it, so it would be read as a file name below */
    if (cat_check_unknown_options(argc, argv, argv[0]))
    {
        usage(argv[0]);
        exit(EXIT_FAILURE);
    }

    volume_file = argv[1];
    output_file = argv[2];

    if (opts.dof != 6 && opts.dof != 9 && opts.dof != 12)
    {
        fprintf(stderr, "Error: -dof must be 6, 9 or 12, not %d.\n", opts.dof);
        exit(EXIT_FAILURE);
    }
    if (opts.dof != 6 && !lh_surf_file && !rh_surf_file)
    {
        fprintf(stderr,
                "Error: -dof %d needs surfaces (-lh/-rh); the volume registration"
                " alone is rigid.\n", opts.dof);
        exit(EXIT_FAILURE);
    }

    /* --- The FSL convention is relative to a reference grid --- */
    if (fsl_matrix_file && !ref_vol_file)
    {
        fprintf(stderr,
                "Error: -fsl-matrix needs the reference volume (-ref) whose grid"
                " the FSL coordinates refer to.\n");
        exit(EXIT_FAILURE);
    }

    /* --- Require either at least one surface OR a reference volume --- */
    if (!lh_surf_file && !rh_surf_file && !ref_vol_file)
    {
        fprintf(stderr,
                "Error: provide at least one WM surface (-lh/-rh) for BBR, or"
                " a reference volume (-ref) for standalone volume registration.\n");
        usage(argv[0]);
        exit(EXIT_FAILURE);
    }

    /* --- Load surfaces and optional per-vertex data --- */
    if (lh_surf_file)
    {
        lh_poly = load_surface(lh_surf_file);
        if (!lh_poly)
            exit(EXIT_FAILURE);

        if (lh_label_file)
            lh_label = load_scalars(lh_label_file, lh_poly->n_points, "lh-label");

        if (lh_thick_file)
            lh_thick = load_scalars(lh_thick_file, lh_poly->n_points, "lh-thickness");

        surfs[n_surfs].surface = lh_poly;
        surfs[n_surfs].cortex_mask = lh_label;
        surfs[n_surfs].thickness = lh_thick;
        surfs[n_surfs].gm_proj_frac = (lh_thick && opts.gm_proj_frac > 0.0)
                                          ? opts.gm_proj_frac
                                          : 0.0;
        n_surfs++;
    }

    if (rh_surf_file)
    {
        rh_poly = load_surface(rh_surf_file);
        if (!rh_poly)
            exit(EXIT_FAILURE);

        if (rh_label_file)
            rh_label = load_scalars(rh_label_file, rh_poly->n_points, "rh-label");

        if (rh_thick_file)
            rh_thick = load_scalars(rh_thick_file, rh_poly->n_points, "rh-thickness");

        surfs[n_surfs].surface = rh_poly;
        surfs[n_surfs].cortex_mask = rh_label;
        surfs[n_surfs].thickness = rh_thick;
        surfs[n_surfs].gm_proj_frac = (rh_thick && opts.gm_proj_frac > 0.0)
                                          ? opts.gm_proj_frac
                                          : 0.0;
        n_surfs++;
    }

    /* --- Load volume --- */
    nii_ptr = read_nifti_float(volume_file, &vol, 0);
    if (!nii_ptr || !vol)
    {
        fprintf(stderr, "Error reading volume: %s\n", volume_file);
        exit(EXIT_FAILURE);
    }
    dims[0] = nii_ptr->nx;
    dims[1] = nii_ptr->ny;
    dims[2] = nii_ptr->nz;
    vox[0] = nii_ptr->dx;
    vox[1] = nii_ptr->dy;
    vox[2] = nii_ptr->dz;

    /* --- Extract mid-frame for registration (matches FreeSurfer fMRIframe()) ---
     * For 4-D series the mid-frame is used so that both vol-reg and BBR see a
     * representative steady-state image rather than the T1-saturated first frame.
     * vol[] (full 4-D) is kept alive only for -output-volume writing. */
    {
        int nt      = (nii_ptr->nt > 1) ? nii_ptr->nt : 1;
        int mid_frm = nt / 2;
        nvox3 = dims[0] * dims[1] * dims[2];
        vol3d = (float *)malloc((size_t)nvox3 * sizeof(float));
        if (!vol3d)
        {
            fprintf(stderr, "Error: out of memory for frame extraction.\n");
            free(vol); nii_ptr->data = NULL; nifti_image_free(nii_ptr);
            exit(EXIT_FAILURE);
        }
        memcpy(vol3d, vol + (size_t)mid_frm * nvox3,
               (size_t)nvox3 * sizeof(float));
        if (verbose && nt > 1)
            printf("4D volume: %d frames — using mid-frame %d for registration\n",
                   nt, mid_frm);
    }

    /* --- Volume registration initialisation --- */
    p_init.tx = init_tx;
    p_init.ty = init_ty;
    p_init.tz = init_tz;
    p_init.rx = init_rx;
    p_init.ry = init_ry;
    p_init.rz = init_rz;

    if (!no_vol_reg && ref_vol_file)
    {
        /* Load the reference (T1w) volume */
        float *ref_vol = NULL;
        nifti_image *ref_nii = read_nifti_float(ref_vol_file, &ref_vol, 0);
        if (!ref_nii || !ref_vol)
        {
            fprintf(stderr, "Error reading reference volume: %s\n", ref_vol_file);
            free(vol);
            nii_ptr->data = NULL;
            nifti_image_free(nii_ptr);
            exit(EXIT_FAILURE);
        }
        int ref_dims[3];
        ref_dims[0] = ref_nii->nx;
        ref_dims[1] = ref_nii->ny;
        ref_dims[2] = ref_nii->nz;

        /* --- Symmetric pre-smoothing for volume registration only ---
         * Both images are smoothed with the same FWHM so neither image is
         * penalised by noise the other does not have.  A temporary copy of the
         * mid-frame (vol3d) is used so vol3d itself stays unsmoothed for BBR.
         * ref_vol is smoothed in-place because it is freed right after registration. */
        float *vol_reg = vol3d; /* unsmoothed mid-frame; used when opts.fwhm == 0 */
        float *vol_smooth_buf = NULL;
        if (opts.fwhm > 0.0)
        {
            double mv[3], rf[3], mv_fv[3], rf_fv[3];
            mv[0] = nii_ptr->dx > 0.0 ? nii_ptr->dx : 1.0;
            mv[1] = nii_ptr->dy > 0.0 ? nii_ptr->dy : 1.0;
            mv[2] = nii_ptr->dz > 0.0 ? nii_ptr->dz : 1.0;
            rf[0] = ref_nii->dx > 0.0 ? ref_nii->dx : 1.0;
            rf[1] = ref_nii->dy > 0.0 ? ref_nii->dy : 1.0;
            rf[2] = ref_nii->dz > 0.0 ? ref_nii->dz : 1.0;
            mv_fv[0] = opts.fwhm / mv[0]; mv_fv[1] = opts.fwhm / mv[1]; mv_fv[2] = opts.fwhm / mv[2];
            rf_fv[0] = opts.fwhm / rf[0]; rf_fv[1] = opts.fwhm / rf[1]; rf_fv[2] = opts.fwhm / rf[2];

            vol_smooth_buf = (float *)malloc((size_t)nvox3 * sizeof(float));
            if (!vol_smooth_buf)
            {
                fprintf(stderr, "Error: out of memory for smoothing buffer.\n");
                free(ref_vol); ref_nii->data = NULL; nifti_image_free(ref_nii);
                free(vol3d); free(vol); nii_ptr->data = NULL; nifti_image_free(nii_ptr);
                exit(EXIT_FAILURE);
            }
            memcpy(vol_smooth_buf, vol3d, (size_t)nvox3 * sizeof(float));
            smooth3(vol_smooth_buf, dims, mv, mv_fv, 0, DT_FLOAT32);
            smooth3(ref_vol, ref_dims, rf, rf_fv, 0, DT_FLOAT32);
            vol_reg = vol_smooth_buf;

            if (verbose)
                printf("Smoothing for VolumeReg: FWHM %.2f mm"
                       " (moving %.2fx%.2fx%.2f vox,"
                       " fixed %.2fx%.2fx%.2f vox)\n",
                       opts.fwhm,
                       mv_fv[0], mv_fv[1], mv_fv[2],
                       rf_fv[0], rf_fv[1], rf_fv[2]);
        }

        if (verbose)
            printf("VolumeReg init (%s): fixed=%s (%dx%dx%d)  moving=%s"
                   " (%dx%dx%d)\n",
                   vol_reg_rob ? "ROB/IRLS" : "NMI",
                   ref_vol_file, ref_dims[0], ref_dims[1], ref_dims[2],
                   volume_file, dims[0], dims[1], dims[2]);

        double vol_res;
        if (vol_reg_rob)
        {
            /* Same-modality: linearised intensity matching + Tukey biweight */
            CAT_VolumeRegOpts vr_opts;
            double vr_scale = 0.0;
            CAT_VolumeRegOptionsInit(&vr_opts);
            vr_opts.n_levels = opts.vol_reg_levels;
            vr_opts.sat_k = vol_reg_sat;
            vr_opts.max_iter = opts.vol_reg_iter;
            vr_opts.iscale = !vol_reg_no_iscale;
            vr_opts.verbose = verbose;
            vol_res = CAT_VolumeReg_register(
                ref_vol,  ref_nii,  ref_dims,
                vol_reg,  nii_ptr,  dims,
                &p_init, &vr_scale, &vr_opts);
            if (verbose)
                printf("VolumeReg done (ROB): residual=%.4f  "
                       "tx=%.2f ty=%.2f tz=%.2f  rx=%.4f ry=%.4f rz=%.4f"
                       "  scale=%.4f\n",
                       vol_res,
                       p_init.tx, p_init.ty, p_init.tz,
                       p_init.rx, p_init.ry, p_init.rz, vr_scale);
        }
        else
        {
            /* Cross-modal (default): Normalised Mutual Information */
            vol_res = CAT_VolumeReg_register_NMI(
                ref_vol,  ref_nii,  ref_dims,
                vol_reg,  nii_ptr,  dims,
                &p_init,
                opts.vol_reg_levels, opts.vol_reg_bins, opts.vol_reg_iter, verbose);
            if (verbose)
                printf("VolumeReg done (NMI=%.4f):  "
                       "tx=%.2f ty=%.2f tz=%.2f  rx=%.4f ry=%.4f rz=%.4f\n",
                       vol_res,
                       p_init.tx, p_init.ty, p_init.tz,
                       p_init.rx, p_init.ry, p_init.rz);
        }

        free(vol_smooth_buf); /* NULL when opts.fwhm == 0; free(NULL) is safe */
        free(ref_vol);
        ref_nii->data = NULL;
        nifti_image_free(ref_nii);

        /* If no surfaces are provided, write the volume-registration result
         * directly and exit (standalone mode). */
        if (n_surfs == 0)
        {
            double m_vol[16], m_vol_inv[16];
            CAT_BBReg_params_to_matrix(&p_init, m_vol);
            CAT_BBReg_invert_matrix(m_vol, m_vol_inv);

            if (CAT_BBReg_write_matrix(output_file, m_vol_inv) != 0)
            {
                fprintf(stderr, "Error writing output matrix: %s\n", output_file);
                free(vol3d); free(vol);
                nii_ptr->data = NULL;
                nifti_image_free(nii_ptr);
                exit(EXIT_FAILURE);
            }
            if (vol_reg_rob)
                printf("VolumeReg done (standalone ROB).  Residual: %.6f\n",
                       vol_res);
            else
                printf("VolumeReg done (standalone NMI).  NMI: %.6f\n",
                       vol_res);
            printf("Transform written to: %s\n", output_file);
            printf("Parameters (ref->moving, internal): "
                   "tx=%.3f ty=%.3f tz=%.3f  rx=%.4f ry=%.4f rz=%.4f\n",
                   p_init.tx, p_init.ty, p_init.tz,
                   p_init.rx, p_init.ry, p_init.rz);

            /* before -output-volume moves the header into reference space */
            if (fsl_matrix_file &&
                write_fsl_output(fsl_matrix_file, m_vol_inv, nii_ptr,
                                 ref_vol_file) != 0)
            {
                free(vol3d); free(vol);
                nii_ptr->data = NULL;
                nifti_image_free(nii_ptr);
                exit(EXIT_FAILURE);
            }

            /* Write coregistered volume with updated sform/qform if requested */
            if (output_volume_file)
            {
                int i, j, k;
                mat44 new_sto;
                float qb, qc, qd, qx, qy, qz, dx, dy, dz, qfac;

                for (i = 0; i < 4; i++)
                    for (j = 0; j < 4; j++)
                    {
                        double sum = 0.0;
                        for (k = 0; k < 4; k++)
                            sum += m_vol_inv[i * 4 + k] *
                                   (double)nii_ptr->sto_xyz.m[k][j];
                        new_sto.m[i][j] = (float)sum;
                    }
                nii_ptr->sto_xyz = new_sto;

                if (nii_ptr->qform_code > 0)
                {
                    mat44 new_qto;
                    for (i = 0; i < 4; i++)
                        for (j = 0; j < 4; j++)
                        {
                            double sum = 0.0;
                            for (k = 0; k < 4; k++)
                                sum += m_vol_inv[i * 4 + k] *
                                       (double)nii_ptr->qto_xyz.m[k][j];
                            new_qto.m[i][j] = (float)sum;
                        }
                    nii_ptr->qto_xyz = new_qto;
                    nifti_mat44_to_quatern(new_qto,
                                           &qb, &qc, &qd,
                                           &qx, &qy, &qz,
                                           &dx, &dy, &dz, &qfac);
                    nii_ptr->quatern_b = qb;
                    nii_ptr->quatern_c = qc;
                    nii_ptr->quatern_d = qd;
                    nii_ptr->qoffset_x = qx;
                    nii_ptr->qoffset_y = qy;
                    nii_ptr->qoffset_z = qz;
                    nii_ptr->qfac = qfac;
                }

                if (write_nifti_float_4d(output_volume_file, vol, DT_FLOAT32, 0.0,
                                         dims, nii_ptr->nt > 1 ? nii_ptr->nt : 1,
                                         vox, nii_ptr))
                    printf("Coregistered volume written to: %s\n",
                           output_volume_file);
                else
                    fprintf(stderr, "Error writing output volume: %s\n",
                            output_volume_file);
            }

            free(vol3d);
            free(vol);
            nii_ptr->data = NULL;
            nifti_image_free(nii_ptr);
            return EXIT_SUCCESS;
        }
    }
    else if (!no_vol_reg && n_surfs == 0)
    {
        fprintf(stderr,
                "Error: no surfaces supplied (-lh/-rh) and no reference volume"
                " (-ref) given.\n"
                "Provide at least one surface for BBR, or supply -ref for"
                " standalone volume registration.\n");
        exit(EXIT_FAILURE);
    }

    if (verbose)
    {
        int total_verts = 0;
        int s;
        for (s = 0; s < n_surfs; s++)
            total_verts += surfs[s].surface->n_points;

        printf("Surfaces: %d hemisphere(s), %d total vertices\n",
               n_surfs, total_verts);
        if (lh_surf_file)
            printf("  LH: %s (%d verts%s%s)\n", lh_surf_file,
                   lh_poly->n_points,
                   lh_label ? ", label masked" : "",
                   lh_thick ? ", thickness proj" : "");
        if (rh_surf_file)
            printf("  RH: %s (%d verts%s%s)\n", rh_surf_file,
                   rh_poly->n_points,
                   rh_label ? ", label masked" : "",
                   rh_thick ? ", thickness proj" : "");
        printf("Volume:  %s (%dx%dx%d)\n",
               volume_file, dims[0], dims[1], dims[2]);
        printf("WM dist: %.2f mm  ", opts.wm_dist);
        if (opts.gm_proj_frac > 0.0)
            printf("GM frac: %.2f of thickness", opts.gm_proj_frac);
        else
            printf("GM dist: %.2f mm", opts.gm_dist);
        printf("  slope: %.3f  %s\n", opts.slope,
               opts.invert_contrast == 1 ? "T2/BOLD (-t2)"  :
               opts.invert_contrast == 0 ? "T1/FLAIR (-t1)" :
                                           "contrast found after stage 2");
        printf("Stage-1 grid: +/-%.1f mm, +/-%.3f rad, %d steps per DOF\n",
               opts.grid_range_mm, opts.grid_range_rad, opts.grid_steps);
    }

    /* --- Optional pre-smoothing for BBR (matches FreeSurfer mri_segreg --fwhm) ---
     * Applied once to the mid-frame before the optimizer starts; the cost
     * function then sees the same smoothed image at every iteration. */
    float *vol_bbr = vol3d;
    float *vol_bbr_buf = NULL;
    if (opts.fwhm_bbr > 0.0)
    {
        double mv[3], mv_fv[3];
        mv[0] = nii_ptr->dx > 0.0 ? nii_ptr->dx : 1.0;
        mv[1] = nii_ptr->dy > 0.0 ? nii_ptr->dy : 1.0;
        mv[2] = nii_ptr->dz > 0.0 ? nii_ptr->dz : 1.0;
        mv_fv[0] = opts.fwhm_bbr / mv[0]; mv_fv[1] = opts.fwhm_bbr / mv[1]; mv_fv[2] = opts.fwhm_bbr / mv[2];
        vol_bbr_buf = (float *)malloc((size_t)nvox3 * sizeof(float));
        if (!vol_bbr_buf)
        {
            fprintf(stderr, "Error: out of memory for BBR smoothing buffer.\n");
            free(vol3d); free(vol); nii_ptr->data = NULL; nifti_image_free(nii_ptr);
            exit(EXIT_FAILURE);
        }
        memcpy(vol_bbr_buf, vol3d, (size_t)nvox3 * sizeof(float));
        smooth3(vol_bbr_buf, dims, mv, mv_fv, 0, DT_FLOAT32);
        vol_bbr = vol_bbr_buf;
        if (verbose)
            printf("Smoothing for BBR: FWHM %.2f mm (%.2fx%.2fx%.2f vox)\n",
                   opts.fwhm_bbr, mv_fv[0], mv_fv[1], mv_fv[2]);
    }

    /* Without -t1 / -t2 opts.invert_contrast stays negative and the library
     * finds the contrast direction at the registered position: at the start
     * the mean contrast says nothing unless the start is within about 3 mm. */

    /* --- Optimise --- */
    final_cost = CAT_BBReg_optimise(&p_init, &p_best,
                                    surfs, n_surfs,
                                    vol_bbr, nii_ptr, dims,
                                    opts.wm_dist, opts.gm_dist, opts.slope, opts.invert_contrast,
                                    opts.grid_range_mm, opts.grid_range_rad, opts.grid_steps,
                                    opts.max_iter, opts.tol, verbose);

    /* No vertex inside the volume: the library has said so, and a matrix
     * written now would be the start passed off as a registration */
    if (final_cost >= CAT_BBREG_COST_EMPTY)
    {
        free(vol_bbr_buf);
        free(vol3d);
        free(vol);
        nii_ptr->data = NULL;
        nifti_image_free(nii_ptr);
        exit(EXIT_FAILURE);
    }

    /* --- Scales (and shears) refine the rigid result --- */
    CAT_AffineParams a_best;
    if (opts.dof > 6)
    {
        CAT_AffineParams a_init;
        CAT_BBReg_affine_init(&p_best, surfs, n_surfs, &a_init);
        final_cost = CAT_BBReg_optimise_affine(&a_init, &a_best, opts.dof,
                                               surfs, n_surfs,
                                               vol_bbr, nii_ptr, dims,
                                               opts.wm_dist, opts.gm_dist, opts.slope,
                                               opts.invert_contrast,
                                               opts.max_iter, opts.tol, verbose);
    }

    /* --- Convert best parameters to 4x4 matrix and write ---
     * m_best maps fixed-surface(T1) RAS → moving-volume(EPI) RAS; that is the
     * direction the optimizer uses to transform surface sample points into the
     * EPI before trilinear interpolation.  The standard output convention
     * (matching bbregister / bbreg) is the *inverse*: EPI RAS → T1 RAS.
     * Applying the inverse to the original sform (voxel→EPI RAS) then gives
     * the updated sform (voxel→T1 RAS). */
    if (opts.dof > 6)
    {
        CAT_BBReg_affine_to_matrix(&a_best, m_best);
        CAT_BBReg_invert_affine(m_best, m_inv);
    }
    else
    {
        CAT_BBReg_params_to_matrix(&p_best, m_best);
        CAT_BBReg_invert_matrix(m_best, m_inv);
    }

    free(vol_bbr_buf); /* NULL when opts.fwhm_bbr == 0; free(NULL) is safe */

    if (CAT_BBReg_write_matrix(output_file, m_inv) != 0)
    {
        fprintf(stderr, "Error writing output matrix: %s\n", output_file);
        free(vol3d); free(vol);
        nii_ptr->data = NULL;
        nifti_image_free(nii_ptr);
        exit(EXIT_FAILURE);
    }

    printf("BBReg done.  Final cost: %.6f\n", final_cost);
    printf("Transform written to: %s\n", output_file);
    if (opts.dof > 6)
        printf("Parameters (T1->EPI, internal): tx=%.3f ty=%.3f tz=%.3f"
               "  rx=%.4f ry=%.4f rz=%.4f  sx=%.4f sy=%.4f sz=%.4f"
               "  hxy=%.4f hxz=%.4f hyz=%.4f\n",
               a_best.rigid.tx, a_best.rigid.ty, a_best.rigid.tz,
               a_best.rigid.rx, a_best.rigid.ry, a_best.rigid.rz,
               a_best.sx, a_best.sy, a_best.sz,
               a_best.hxy, a_best.hxz, a_best.hyz);
    else
        printf("Parameters (T1->EPI, internal): tx=%.3f ty=%.3f tz=%.3f"
               "  rx=%.4f ry=%.4f rz=%.4f\n",
               p_best.tx, p_best.ty, p_best.tz,
               p_best.rx, p_best.ry, p_best.rz);

    /* before -output-volume moves the header into surface space */
    if (fsl_matrix_file &&
        write_fsl_output(fsl_matrix_file, m_inv, nii_ptr, ref_vol_file) != 0)
    {
        free(vol3d); free(vol);
        nii_ptr->data = NULL;
        nifti_image_free(nii_ptr);
        exit(EXIT_FAILURE);
    }

    /* --- Optionally write coregistered volume (header update only) --- */
    if (output_volume_file)
    {
        int i, j, k;
        mat44 new_sto;
        float qb, qc, qd, qx, qy, qz, dx, dy, dz, qfac;

        /* new_sto_xyz = m_inv * old_sto_xyz
         * m_inv maps EPI RAS → T1/surface RAS (standard output convention).
         * Composing it with the original sform (voxel → EPI RAS) gives the
         * updated sform (voxel → T1/surface RAS). */
        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++)
            {
                double sum = 0.0;
                for (k = 0; k < 4; k++)
                    sum += m_inv[i * 4 + k] * (double)nii_ptr->sto_xyz.m[k][j];
                new_sto.m[i][j] = (float)sum;
            }
        nii_ptr->sto_xyz = new_sto;

        /* A qform holds no scales or shears: after an affine registration
         * only the sform describes the volume */
        if (opts.dof > 6 && nii_ptr->qform_code > 0)
        {
            if (nii_ptr->sform_code <= 0)
                nii_ptr->sform_code = NIFTI_XFORM_ALIGNED_ANAT;
            nii_ptr->qform_code = NIFTI_XFORM_UNKNOWN;
            printf("qform cleared: the affine transform is in the sform only.\n");
        }

        /* Update qform with the same transform if it was set */
        if (nii_ptr->qform_code > 0)
        {
            mat44 new_qto;
            for (i = 0; i < 4; i++)
                for (j = 0; j < 4; j++)
                {
                    double sum = 0.0;
                    for (k = 0; k < 4; k++)
                        sum += m_inv[i * 4 + k] * (double)nii_ptr->qto_xyz.m[k][j];
                    new_qto.m[i][j] = (float)sum;
                }
            nii_ptr->qto_xyz = new_qto;

            /* Recompute quaternion scalar fields from the updated matrix */
            nifti_mat44_to_quatern(new_qto,
                                   &qb, &qc, &qd,
                                   &qx, &qy, &qz,
                                   &dx, &dy, &dz, &qfac);
            nii_ptr->quatern_b = qb;
            nii_ptr->quatern_c = qc;
            nii_ptr->quatern_d = qd;
            nii_ptr->qoffset_x = qx;
            nii_ptr->qoffset_y = qy;
            nii_ptr->qoffset_z = qz;
            nii_ptr->qfac = qfac;
        }

        /* Write the original (float-converted) voxel data, every volume of a
         * 4D series, with the updated header. */
        if (write_nifti_float_4d(output_volume_file, vol, DT_FLOAT32, 0.0,
                                 dims, nii_ptr->nt > 1 ? nii_ptr->nt : 1,
                                 vox, nii_ptr))
            printf("Coregistered volume written to: %s\n", output_volume_file);
        else
            fprintf(stderr, "Error writing output volume: %s\n",
                    output_volume_file);
    }

    free(vol3d);
    free(vol);
    nii_ptr->data = NULL;
    nifti_image_free(nii_ptr);
    if (lh_label)
        free(lh_label);
    if (rh_label)
        free(rh_label);
    if (lh_thick)
        free(lh_thick);
    if (rh_thick)
        free(rh_thick);
    return EXIT_SUCCESS;
}
