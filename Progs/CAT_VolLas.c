/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ParseArgv.h"
#include "CAT_NiftiLib.h"
#include "CAT_Las.h"
#include "CAT_ArgvCheck.h"

static char *las_file = NULL;
static char *global_file = NULL;
static char *fields_file = NULL;
static char *samples_file = NULL;
static char *atlas_file = NULL;
static char *iy_file = NULL;
static char *prob_file = NULL;
static int simple = 0;
static double lasstr = 1.0;
static CAT_LasOptions opt; /* set to the library defaults in main() */

static ArgvInfo argTable[] = {
    {NULL, ARGV_HELP, NULL, NULL, "Outputs (at least one):"},

    {"-las", ARGV_STRING, (char *)1, (char *)&las_file,
     "Locally normalised image: background 0, CSF 1/3, GM 2/3, WM 1."},

    {"-global", ARGV_STRING, (char *)1, (char *)&global_file,
     "Globally normalised image after division by the relative white matter level."},

    {"-fields", ARGV_STRING, (char *)1, (char *)&fields_file,
     "The local levels of CSF, GM and WM in the units of the image (3 volumes)."},

    {"-samples", ARGV_STRING, (char *)1, (char *)&samples_file,
     "The voxels the levels were estimated from: 1 CSF, 2 GM, 3 WM; +16 grey matter by -subcortical, +32 rejected as an outlier."},

    {NULL, ARGV_HELP, NULL, NULL, "Local levels:"},

    {"-strength", ARGV_FLOAT, (char *)1, (char *)&opt.strength,
     "0: the global mapping through the three peaks, 1: the local levels, in between: their geometric blend."},

    {"-fwhm-wm", ARGV_FLOAT, (char *)1, (char *)&opt.fwhm_wm,
     "FWHM in mm of the kernel that averages the white matter samples."},

    {"-fwhm-gm", ARGV_FLOAT, (char *)1, (char *)&opt.fwhm_gm,
     "The same for grey matter, whose level is estimated relative to that of white matter."},

    {"-fwhm-csf", ARGV_FLOAT, (char *)1, (char *)&opt.fwhm_csf,
     "The same for CSF (0: the global CSF level times the relative white matter level)."},

    {"-gm-max", ARGV_FLOAT, (char *)1, (char *)&opt.gm_max,
     "The local grey matter level stays below this share of the way from the global grey to the white matter level."},

    {"-support", ARGV_FLOAT, (char *)1, (char *)&opt.support,
     "Gaussian-weighted volume of samples in mm^3 a local level needs; with less, kernels of twice the width and finally the global level take over."},

    {"-res", ARGV_FLOAT, (char *)1, (char *)&opt.res,
     "Voxel size in mm of the grid the levels are estimated on."},

    {NULL, ARGV_HELP, NULL, NULL, "Samples:"},

    {"-peaks", ARGV_FLOAT, (char *)3, (char *)opt.peaks,
     "Intensity of pure CSF, GM and WM in the image, e.g. pve.mean of the -params file of CAT_VolUnifiedSeg (0: the median of the samples)."},

    {"-pure", ARGV_FLOAT, (char *)1, (char *)&opt.pure,
     "Half width of the label window of a pure tissue around 1, 2 and 3."},

    {"-grad-wm", ARGV_FLOAT, (char *)1, (char *)&opt.grad_wm,
     "Largest relative gradient per mm of a white matter sample (0: no limit)."},

    {"-grad-gm", ARGV_FLOAT, (char *)1, (char *)&opt.grad_gm,
     "The same for grey matter and CSF samples."},

    {"-div-pct", ARGV_FLOAT, (char *)1, (char *)&opt.div_pct,
     "Percentile of the absolute divergence of the gradient direction within the brain above which a voxel is no sample (0: no limit)."},

    {"-outlier", ARGV_FLOAT, (char *)1, (char *)&opt.outlier,
     "Samples that differ from a first estimate of their level by more than this factor are dropped (1: keep all)."},

    {NULL, ARGV_HELP, NULL, NULL, "Deep grey matter:"},

    {"-subcortical", ARGV_INT, (char *)1, (char *)&opt.subcortical,
     "Grey matter samples of the deep nuclei, which are brighter than cortex: 0 none, 1 thalamus and basal ganglia of the atlas (-atlas, -iy), 2 any homogeneous tissue labelled between grey and white matter."},

    {"-sub-max", ARGV_FLOAT, (char *)1, (char *)&opt.sub_max,
     "With -subcortical: tissue up to this share of the way from the global grey to the white matter level is a sample."},

    {"-grad-hom", ARGV_FLOAT, (char *)1, (char *)&opt.grad_hom,
     "With -subcortical 2: largest relative gradient per mm of homogeneous tissue."},

    {"-atlas", ARGV_STRING, (char *)1, (char *)&atlas_file,
     "CAT's atlas of major structures in template space (cat.nii: 5/6 basal ganglia, 9/10 thalamus)."},

    {"-iy", ARGV_STRING, (char *)1, (char *)&iy_file,
     "Inverse deformation of CAT_VolUnifiedSeg (-iy) on the grid of the image, which brings the atlas onto it."},

    {NULL, ARGV_HELP, NULL, NULL, "The simplified LAS of CAT12 instead:"},

    {"-simple", ARGV_CONSTANT, (char *)1, (char *)&simple,
     "Run cat_main_LASsimple.m of CAT12, step by step: one field per tissue from the voxels of its class, counted in voxels (about 8 voxels smooth). Of the options above only -peaks applies."},

    {"-prob", ARGV_STRING, (char *)1, (char *)&prob_file,
     "With -simple: the classes GM, WM and CSF as the first three volumes of a file, e.g. -prob of CAT_VolUnifiedSeg; a voxel belongs to a class above 128/255. Without it the classes are the rounded label map."},

    {"-lasstr", ARGV_FLOAT, (char *)1, (char *)&lasstr,
     "With -simple: LASstr of the MATLAB function, which smooths the fields by 4 * (1 - LASstr) voxels. CAT's default pipeline passes a value above 1, i.e. no smoothing."},

    {"-verbose", ARGV_CONSTANT, (char *)1, (char *)&opt.verbose,
     "Print the peaks, the sample volumes and the range of the local levels."},

    {NULL, ARGV_END, NULL, NULL, NULL}
};

static const char synopsis[] = "[options] -las <las.nii> <t1.nii> <label.nii>";

static const char description[] = "\
Local adaptive segmentation (LAS): local intensity normalisation of a\n\
T1-weighted image from a label map (0 background, 1 CSF, 2 GM, 3 WM with\n\
partial volumes), such as -corrected and -label of CAT_VolUnifiedSeg.\n\
\n\
The intensity of every tissue is estimated as a level that varies over the\n\
image, from the voxels the label map calls a pure tissue that lie neither on\n\
an edge nor on a thin structure.  The white matter level removes what a bias\n\
correction left; the grey matter level, estimated relative to it, follows\n\
regional differences of the cortex (motor and visual cortex are brighter).\n\
The image is then mapped piecewise linearly through the three levels, so a\n\
classification with one intensity per tissue fits everywhere.\n\
\n\
-simple runs the simplified LAS of CAT12 (cat_main_LASsimple.m) instead.\n\
\n\
Examples:\n\
    %s -las las.nii corrected.nii label.nii\n\
    %s -las las.nii -subcortical 1 -atlas cat.nii -iy iy.nii corrected.nii label.nii\n\
    %s -las las.nii -simple -prob classes.nii corrected.nii label.nii\n";

static const CAT_Usage usage = {synopsis, description, argTable};

static float *
read_volume(const char *file, int dims[3], int *nvol, nifti_image **hdr)
{
    float *data = NULL;
    nifti_image *nii = read_nifti_float(file, &data, 0);

    if (!nii)
    {
        fprintf(stderr, "Error reading %s.\n", file);
        exit(EXIT_FAILURE);
    }
    dims[0] = nii->nx;
    dims[1] = nii->ny;
    dims[2] = nii->nz;
    if (nvol)
        *nvol = (nii->nt > 1 ? nii->nt : 1) * (nii->nu > 1 ? nii->nu : 1) *
                (nii->nv > 1 ? nii->nv : 1) * (nii->nw > 1 ? nii->nw : 1);
    if (hdr)
        *hdr = nii;
    else
        nifti_image_free(nii);
    return data;
}

int main(int argc, char *argv[])
{
    nifti_image *hdr = NULL, *ahdr = NULL;
    float *src, *label, *las = NULL, *global = NULL, *fields = NULL;
    unsigned char *samples = NULL, *atlas = NULL;
    int dims[3], d2[3], rc, k;
    double vox[3];
    size_t n, i;
    CAT_LasResult res;

    CAT_LasOptionsInit(&opt);
    cat_parse_args(&argc, argv, &usage, 2, 2);

    if (!las_file && !global_file && !fields_file && !samples_file)
        cat_usage_error(argv[0], &usage,
                        "No output requested (-las, -global, -fields or -samples).");
    if (prob_file && !simple)
        cat_usage_error(argv[0], &usage, "-prob is read with -simple only.");
    if (simple && (global_file || samples_file || atlas_file || iy_file))
        cat_usage_error(argv[0], &usage,
                        "-simple writes -las and -fields only and uses no atlas.");
    if (!isfinite(lasstr))
        cat_usage_error(argv[0], &usage, "-lasstr must be a number.");
    if (opt.subcortical < 0 || opt.subcortical > 2)
        cat_usage_error(argv[0], &usage, "-subcortical must be 0, 1 or 2.");
    if (opt.subcortical == 1 && (!atlas_file || !iy_file))
        cat_usage_error(argv[0], &usage, "-subcortical 1 needs -atlas and -iy.");
    if ((atlas_file != NULL) != (iy_file != NULL))
        cat_usage_error(argv[0], &usage, "-atlas and -iy belong together.");
    if (!isfinite(opt.strength) || opt.strength < 0.0 || opt.strength > 1.0)
        cat_usage_error(argv[0], &usage, "-strength must be between 0 and 1.");
    if (!isfinite(opt.fwhm_wm) || opt.fwhm_wm <= 0.0 || !isfinite(opt.fwhm_gm) ||
        opt.fwhm_gm <= 0.0 || !isfinite(opt.fwhm_csf) || opt.fwhm_csf < 0.0)
        cat_usage_error(argv[0], &usage,
                        "-fwhm-wm and -fwhm-gm must be > 0 and -fwhm-csf >= 0.");
    if (!isfinite(opt.pure) || opt.pure <= 0.0 || opt.pure > 0.5)
        cat_usage_error(argv[0], &usage, "-pure must be above 0 and at most 0.5.");
    if (!isfinite(opt.res) || opt.res <= 0.0 || !isfinite(opt.support) || opt.support <= 0.0)
        cat_usage_error(argv[0], &usage, "-res and -support must be > 0.");
    if (!isfinite(opt.gm_max) || opt.gm_max <= 0.0 || opt.gm_max >= 1.0 ||
        !isfinite(opt.sub_max) || opt.sub_max <= 0.0 || opt.sub_max >= 1.0)
        cat_usage_error(argv[0], &usage, "-gm-max and -sub-max must lie between 0 and 1.");
    for (k = 0; k < 3; k++)
        if (!isfinite(opt.peaks[k]) || opt.peaks[k] < 0.0)
            cat_usage_error(argv[0], &usage, "-peaks must be three numbers >= 0.");

    src = read_volume(argv[1], dims, NULL, &hdr);
    label = read_volume(argv[2], d2, NULL, NULL);
    if (d2[0] != dims[0] || d2[1] != dims[1] || d2[2] != dims[2])
    {
        fprintf(stderr, "%s: %s and %s differ in their dimensions.\n", argv[0], argv[1], argv[2]);
        exit(EXIT_FAILURE);
    }
    n = (size_t)dims[0] * dims[1] * dims[2];
    vox[0] = fabs(hdr->dx);
    vox[1] = fabs(hdr->dy);
    vox[2] = fabs(hdr->dz);

    if (atlas_file)
    {
        int adims[3], nvol = 1;
        float *a = read_volume(atlas_file, adims, NULL, &ahdr);
        float *iy = read_volume(iy_file, d2, &nvol, NULL);
        const size_t an = (size_t)adims[0] * adims[1] * adims[2];
        unsigned char *a8;
        double w2v[16];
        int r, c;

        if (d2[0] != dims[0] || d2[1] != dims[1] || d2[2] != dims[2] || nvol != 3)
        {
            fprintf(stderr, "%s: %s must hold three volumes on the grid of %s.\n", argv[0],
                    iy_file, argv[1]);
            exit(EXIT_FAILURE);
        }
        a8 = (unsigned char *)malloc(an);
        atlas = (unsigned char *)malloc(n);
        if (!a8 || !atlas)
        {
            fprintf(stderr, "%s: Memory allocation error.\n", argv[0]);
            exit(EXIT_FAILURE);
        }
        for (i = 0; i < an; i++)
            a8[i] = (a[i] > 0.0f && a[i] < 255.5f) ? (unsigned char)floor(a[i] + 0.5f) : 0;
        for (r = 0; r < 4; r++)
            for (c = 0; c < 4; c++)
                w2v[4 * r + c] = (double)ahdr->sto_ijk.m[r][c];
        /* the reader returns NaN as 0, so a voxel without a position, which
           the file holds as NaN, reads as the origin of the template */
        for (i = 0; i < n; i++)
            if (iy[i] == 0.0f && iy[n + i] == 0.0f && iy[2 * n + i] == 0.0f)
                iy[i] = iy[n + i] = iy[2 * n + i] = (float)NAN;
        CAT_LasAtlasToImage(a8, adims, w2v, iy, n, atlas);
        free(a);
        free(a8);
        free(iy);
        nifti_image_free(ahdr);
    }

    if (las_file)
        las = (float *)malloc(sizeof(float) * n);
    if (global_file)
        global = (float *)malloc(sizeof(float) * n);
    if (fields_file)
        fields = (float *)malloc(sizeof(float) * 3 * n);
    if (samples_file)
        samples = (unsigned char *)malloc(n);
    if ((las_file && !las) || (global_file && !global) || (fields_file && !fields) ||
        (samples_file && !samples))
    {
        fprintf(stderr, "%s: Memory allocation error.\n", argv[0]);
        exit(EXIT_FAILURE);
    }

    if (simple)
    {
        unsigned char *cls = (unsigned char *)malloc(3 * n);

        if (!cls)
        {
            fprintf(stderr, "%s: Memory allocation error.\n", argv[0]);
            exit(EXIT_FAILURE);
        }
        if (prob_file)
        {
            int nvol = 1;
            float *p = read_volume(prob_file, d2, &nvol, NULL);
            float pmax = 0.0f;

            if (d2[0] != dims[0] || d2[1] != dims[1] || d2[2] != dims[2] || nvol < 3)
            {
                fprintf(stderr, "%s: %s must hold at least three volumes on the grid of %s.\n",
                        argv[0], prob_file, argv[1]);
                exit(EXIT_FAILURE);
            }
            /* probabilities of 0..1 or classes of 0..255 */
            for (i = 0; i < 3 * n; i++)
                if (p[i] > pmax)
                    pmax = p[i];
            for (i = 0; i < 3 * n; i++)
            {
                const double v = (pmax > 1.5f) ? (double)p[i] : 255.0 * (double)p[i];

                cls[i] = (v > 0.0) ? ((v < 255.0) ? (unsigned char)floor(v + 0.5) : 255) : 0;
            }
            free(p);
        }
        else
        {
            for (i = 0; i < n; i++)
            {
                const double l = floor((double)label[i] + 0.5);

                cls[i] = (l == 2.0) ? 255 : 0;
                cls[n + i] = (l >= 3.0) ? 255 : 0;
                cls[2 * n + i] = (l == 1.0) ? 255 : 0;
            }
        }
        rc = CAT_LasSimple(src, cls, cls + n, cls + 2 * n, dims, opt.peaks, lasstr, las, fields);
        free(cls);
        if (opt.verbose && !rc)
            printf("LAS: simplified LAS of CAT12 (LASstr %g)\n", lasstr);
    }
    else
        rc = CAT_Las(src, label, atlas, dims, vox, &opt, las, global, fields, samples, &res);
    if (rc == 2)
    {
        fprintf(stderr, "%s: A tissue has no samples, or the intensities do not increase from "
                        "CSF to GM to WM (T1 contrast is required).\n", argv[0]);
        exit(EXIT_FAILURE);
    }
    if (rc)
    {
        fprintf(stderr, "%s: Invalid arguments.\n", argv[0]);
        exit(EXIT_FAILURE);
    }

    if (las_file && !write_nifti_float(las_file, las, DT_FLOAT32, 1.0, dims, vox, hdr))
        exit(EXIT_FAILURE);
    if (global_file && !write_nifti_float(global_file, global, DT_FLOAT32, 1.0, dims, vox, hdr))
        exit(EXIT_FAILURE);
    if (fields_file &&
        !write_nifti_float_4d(fields_file, fields, DT_FLOAT32, 1.0, dims, 3, vox, hdr))
        exit(EXIT_FAILURE);
    if (samples_file)
    {
        float *s = (float *)malloc(sizeof(float) * n);

        if (!s)
        {
            fprintf(stderr, "%s: Memory allocation error.\n", argv[0]);
            exit(EXIT_FAILURE);
        }
        for (i = 0; i < n; i++)
            s[i] = (float)samples[i];
        if (!write_nifti_float(samples_file, s, DT_UINT8, 1.0, dims, vox, hdr))
            exit(EXIT_FAILURE);
        free(s);
    }

    free(src);
    free(label);
    free(las);
    free(global);
    free(fields);
    free(samples);
    free(atlas);
    nifti_image_free(hdr);
    return EXIT_SUCCESS;
}
