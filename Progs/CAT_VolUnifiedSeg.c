/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 */

/* Unified segmentation with geodesic shooting: the six classes of a shooting
 * template series (GM, WM, CSF, bone, soft tissue, air) from one image.  This
 * is a thin CLI wrapper around CAT_UnifiedSegEx().
 *
 * Input  : the image and the five shooting templates.
 * Output : whatever is asked for by an output option: class maps, a label map
 *          with partial volumes, the bias-corrected image, the deformation
 *          and the parameters as JSON.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "ParseArgv.h"
#include "CAT_NiftiLib.h"
#include "CAT_ArgvCheck.h"
#include "CAT_UnifiedSeg.h"
#include "CAT_Las.h"
#include "CAT_SegmentIO.h"

static CAT_UnifiedSegOpts opts; /* defaults set in main() before parsing */

static char *prob_file = NULL;
static char *label_file = NULL;
static char *pve_file = NULL;
static char *corrected_file = NULL;
static char *bias_file = NULL;
static char *y_file = NULL;
static char *iy_file = NULL;
static char *jac_file = NULL;
static char *params_file = NULL;
static char *las_file = NULL;
static int las_simple = 0;
static char *affine_file = NULL;
static char *mask_file = NULL;
static char *affreg_name = NULL;
static char *bias_model_name = NULL;
static char *deform_tpl_file = NULL;
static int affine_fixed = 0;
static int affine_refine = 0;
static int no_pve = 0;
static int verbose2 = 0;

static ArgvInfo argTable[] = {
    {NULL, ARGV_HELP, NULL, NULL, "Outputs (at least one):"},
    {"-prob", ARGV_STRING, (char *)1, (char *)&prob_file,
     "Write the six class maps (GM, WM, CSF, bone, soft tissue, air) as one 4-D file."},
    {"-label", ARGV_STRING, (char *)1, (char *)&label_file,
     "Write the label map: 0 background, 1 CSF, 2 GM, 3 WM, partial volumes in between."},
    {"-pve", ARGV_STRING, (char *)1, (char *)&pve_file,
     "Write the fractions of the six classes as one 4-D file: CSF, GM and WM from\n\t\t\tthe partial volume model, bone, soft tissue and air their posteriors\n\t\t\t(with -pve-head from a partial volume model of the head)."},
    {"-corrected", ARGV_STRING, (char *)1, (char *)&corrected_file,
     "Write the bias-corrected image."},
    {"-bias", ARGV_STRING, (char *)1, (char *)&bias_file,
     "Write the bias field (corrected = image * field)."},
    {"-y", ARGV_STRING, (char *)1, (char *)&y_file,
     "Write the deformation in SPM's y_ format: on the template grid, the image\n\t\t\tposition in mm of every template voxel."},
    {"-iy", ARGV_STRING, (char *)1, (char *)&iy_file,
     "Write the inverse deformation: on the image grid, the template position in mm."},
    {"-jac", ARGV_STRING, (char *)1, (char *)&jac_file,
     "Write the Jacobian determinant of the deformation (template grid)."},
    {"-params", ARGV_STRING, (char *)1, (char *)&params_file,
     "Write the estimated parameters and a summary of the run as JSON."},
    {"-las", ARGV_STRING, (char *)1, (char *)&las_file,
     "Write the locally normalised image (background 0, CSF 1/3, GM 2/3, WM 1):\n\t\t\tthe local adaptive segmentation of CAT_VolLas with its defaults, from\n\t\t\tthe bias-corrected image and the label map."},
    {"-las-simple", ARGV_CONSTANT, (char *)1, (char *)&las_simple,
     "With -las: the simplified LAS of CAT12 (cat_main_LASsimple.m) from the\n\t\t\tclass maps instead.  Its peaks are the intensities of the pure tissues\n\t\t\tof the partial volume model, as CAT hands it SPM's Gaussians;\n\t\t\tCAT_VolLas -simple estimates them from the classes unless it is given\n\t\t\t-peaks."},
    {NULL, ARGV_HELP, NULL, NULL, "Options:"},
    {"-sanlm", ARGV_CONSTANT, (char *)1, (char *)&opts.sanlm,
     "Segment the image denoised with the SANLM filter; the parameters are still\n\t\t\testimated from the image as it came."},
    {"-sanlm-strength", ARGV_FLOAT, (char *)1, (char *)&opts.sanlm_strength,
     "Strength of the SANLM filter."},
    {"-rician", ARGV_CONSTANT, (char *)1, (char *)&opts.sanlm_rician,
     "Rician noise model of the SANLM filter."},
    {"-noise", ARGV_FLOAT, (char *)1, (char *)&opts.noise,
     "Add Gaussian noise to the image the affine registration and the parameters\n\t\t\tare estimated from, until its noise SD reaches this fraction of the intensity\n\t\t\trange (e.g. 0.02).  The segmentation itself is computed without it."},
    {"-est-noise", ARGV_FLOAT, (char *)1, (char *)&opts.est_noise,
     "Noise added to the samples of the estimation, as a share of the white\n\t\t\tmatter intensity; Rician for a magnitude image.  Negative: 0.04 where\n\t\t\tthe estimation uses the filtered image, none otherwise."},
    {"-box", ARGV_FLOAT, (char *)1, (char *)&opts.box,
     "Estimate the parameters inside the box of the templates plus this margin\n\t\t\tin mm; negative: the whole image."},
    {"-ornlm", ARGV_CONSTANT, (char *)1, (char *)&opts.ornlm,
     "Segment the image denoised with the noise-adaptive ORNLM filter (default)."},
    {"-no-ornlm", ARGV_CONSTANT, (char *)0, (char *)&opts.ornlm,
     "Segment the image as it is; switch the filter off for unmasked R1 or\n"
     "MP2RAGE images, whose background it takes for tissue."},
    {"-skullstripped", ARGV_INT, (char *)1, (char *)&opts.skullstripped,
     "Skull-stripped image: brain classes alone where it holds data and none\n\t\t\toutside the brain.  -1: decided from the image, 0: never, 1: always."},
    {"-ornlm-strength", ARGV_FLOAT, (char *)1, (char *)&opts.ornlm_strength,
     "Strength of the ORNLM filter."},
    {"-est-filtered", ARGV_CONSTANT, (char *)1, (char *)&opts.est_filtered,
     "Register and estimate from the ORNLM-filtered image too (default)."},
    {"-no-est-filtered", ARGV_CONSTANT, (char *)0, (char *)&opts.est_filtered,
     "Register and estimate from the image as it came."},
    {"-noise-seed", ARGV_INT, (char *)1, (char *)&opts.noise_seed,
     "Seed of the added noise."},
    {"-ngaus", ARGV_INT, (char *)CAT_USEG_NCLASSES, (char *)opts.ngaus,
     "Gaussians per class (six values: GM, WM, CSF, bone, soft tissue, air)."},
    {"-samp", ARGV_FLOAT, (char *)1, (char *)&opts.samp,
     "Distance in mm between the voxels the parameters are estimated from."},
    {"-bias-model", ARGV_STRING, (char *)1, (char *)&bias_model_name,
     "Basis functions of the bias field: spline (cubic B-splines) or dct (as SPM)."},
    {"-biasfwhm", ARGV_FLOAT, (char *)1, (char *)&opts.biasfwhm,
     "Smoothness of the bias field as a FWHM in mm (>= 2 samp); 0: no bias\n"
     "correction."},
    {"-biasreg", ARGV_FLOAT, (char *)1, (char *)&opts.biasreg,
     "Regularisation of the bias field."},
    {"-bias-levels", ARGV_INT, (char *)1, (char *)&opts.bias_levels,
     "Estimate the spline coarse to fine: how often its knot spacing is halved,\n"
     "once per level of the shooting (0-4; 0: the final spline from the start)."},
    {"-wp-reg", ARGV_FLOAT, (char *)1, (char *)&opts.wp_reg,
     "Holds the class weights near 1/6, as a multiple of the prior mass of a class;\n\t\t\t0: free as in SPM, large: fixed."},
    {"-tol", ARGV_FLOAT, (char *)1, (char *)&opts.tol,
     "Stopping criterion of the EM steps (log-likelihood change per voxel)."},
    {"-tpl-first", ARGV_INT, (char *)1, (char *)&opts.tpl_first,
     "Template of the coarsest shooting levels: levels below this index use it\n\t\t\tinstead of their own."},
    {"-tpl-affine", ARGV_INT, (char *)1, (char *)&opts.tpl_affine,
     "Template (0-4) the affine registration uses; 0 is very smooth and lets\n"
     "the layers of the head slip."},
    {"-shoot-classes", ARGV_INT, (char *)1, (char *)&opts.shoot_classes,
     "Classes the last shooting level matches each by itself, the others as one:\n\t\t\t0 all six, 2 grey and white matter (as CAT_VolShoot; an image with its\n\t\t\tskull then loses outer CSF), 3 CSF as well."},
    {"-affine-weight", ARGV_INT, (char *)1, (char *)&opts.affine_weight,
     "1: weight the voxels of the affine registration by their class, brain\n\t\t\tfirst; 0: all alike."},
    {"-affreg", ARGV_STRING, (char *)1, (char *)&affreg_name,
     "Regularisation of the affine registration: mni, eastern, subj, rigid or none."},
    {"-affine", ARGV_STRING, (char *)1, (char *)&affine_file,
     "Text file with a 4x4 image-to-template world matrix: one more starting point\n\t\t\tof the affine registration."},
    {"-affine-refine", ARGV_CONSTANT, (char *)1, (char *)&affine_refine,
     "Refine the matrix of -affine only, without the other starting points."},
    {"-affine-fixed", ARGV_CONSTANT, (char *)1, (char *)&affine_fixed,
     "Use the matrix of -affine as it is."},
    {"-mask", ARGV_STRING, (char *)1, (char *)&mask_file,
     "Mask on the image grid: voxels where it is zero carry no data (lesions)."},
    {"-mrf", ARGV_FLOAT, (char *)1, (char *)&opts.mrf,
     "Strength of the Markov random field cleanup of the class maps (SPM: 1)."},
    {"-cleanup", ARGV_INT, (char *)1, (char *)&opts.cleanup,
     "SPM's cleanup of the brain classes: 0 off, 1 light, 2 thorough, 3 light\n\t\t\tand CAT-SPM's cleanup of thin structures.  Where its\n\t\t\tmask of grey and white matter does not reach, the label map and the\n\t\t\tfractions hold neither (dura and vessels in the CSF are not read as\n\t\t\tmixtures with grey matter)."},
    {"-no-pve", ARGV_CONSTANT, (char *)1, (char *)&no_pve,
     "No partial volume model: the label is the posterior mean."},
    {"-pve-gm-tol", ARGV_FLOAT, (char *)1, (char *)&opts.pve_gm_tol,
     "The intensity of pure grey matter of the partial volume model is held against\n\t\t\tan estimate from where grey matter lies; if they differ by more than this\n\t\t\tshare of the way from CSF to white matter, the estimate replaces it.\n\t\t\t0: never by this test (with -pve-gm-vote 0: only report the estimate),\n\t\t\tnegative: do not compute it, and no vote."},
    {"-pve-gm-vote", ARGV_INT, (char *)1, (char *)&opts.pve_gm_vote,
     "1: the intensity of pure grey matter is the middle of three estimates\n\t\t\t(model, spatial, histogram of the brain); 0: the model's."},
    {"-pve-mrf", ARGV_FLOAT, (char *)1, (char *)&opts.pve_mrf,
     "Markov random field inside the partial volume model: > 0 its weight,\n\t\t\t< 0 a weight that follows the noise (up to that value), 0 off."},
    {"-pve-head", ARGV_CONSTANT, (char *)1, (char *)&opts.pve_head,
     "Partial volume model of the head as well: the fractions of bone, soft tissue\n\t\t\tand air from mixtures of soft tissue with bone and with air, instead of\n\t\t\ttheir posteriors."},
    {"-regstr", ARGV_FLOAT, (char *)1, (char *)&opts.shoot.regstr,
     "Shooting: 1 runs every scheduled iteration, (0,1) leaves a level early."},
    {"-reg-scale", ARGV_FLOAT, (char *)1, (char *)&opts.shoot.reg_scale,
     "Shooting: factor on the regularisation; smaller values deform more."},
    {"-step-control", ARGV_INT, (char *)1, (char *)&opts.shoot.step_control,
     "Shooting: 1 keeps a Gauss-Newton step only if it does not lower the\n\t\t\tpenalised likelihood of the image, else halves it and finally\n\t\t\tundoes it; 0 takes every step, as CAT does, which can let the\n\t\t\tdeformation run away."},
    {"-lowres", ARGV_FLOAT, (char *)1, (char *)&opts.shoot.lowres,
     "Shooting: coarsest registration resolution in mm."},
    {"-nits", ARGV_INT, (char *)1, (char *)&opts.shoot.nits,
     "Shooting: maximum number of Gauss-Newton iterations."},
    {"-deform", ARGV_INT, (char *)1, (char *)&opts.deform,
     "1: -y, -iy and -jac come from a second registration, CAT's shooting\n\t\t\t(-deform-regstr, -deform-reg-scale) of the GM and WM of the label map;\n\t\t\t0: from the registration of the segmentation itself, which matches six\n\t\t\tclasses and is less regular."},
    {"-deform-template", ARGV_STRING, (char *)1, (char *)&deform_tpl_file,
     "Template_0 of the second registration (a series by _0_, or all five,\n\t\t\tcomma-separated), GM and WM first; default: the Template_*_GS series\n\t\t\tnext to a Template_*_GS_6class series (one name of it given, or all\n\t\t\tfive), else the GM and WM of the six-class templates."},
    {"-deform-regstr", ARGV_FLOAT, (char *)1, (char *)&opts.deform_shoot.regstr,
     "Second registration: 1 runs every scheduled iteration."},
    {"-deform-reg-scale", ARGV_FLOAT, (char *)1, (char *)&opts.deform_shoot.reg_scale,
     "Second registration: factor on the regularisation."},
    {"-resegment", ARGV_CONSTANT, (char *)1, (char *)&opts.resegment,
     "Estimate the parameters once more and segment again with the priors\n\t\t\tdeformed by the second registration."},
    {"-threads", ARGV_INT, (char *)1, (char *)&opts.n_threads,
     "Number of worker threads; 0 or less: the library's default."},
    {"-verbose", ARGV_CONSTANT, (char *)1, (char *)&opts.verbose,
     "Print the stages and the estimated parameters."},
    {"-debug", ARGV_CONSTANT, (char *)1, (char *)&verbose2,
     "Print every iteration."},
    {NULL, ARGV_END, NULL, NULL, NULL}};

static const char synopsis[] =
    "[options] <image> <Template_0> [<Template_1> .. <Template_4>]";

static const char description[] = "\
Unified segmentation with geodesic shooting.  The image is classified into\n\
the six classes of a shooting template series -- GM, WM, CSF, bone, soft\n\
tissue, air -- with the model of SPM's unified segmentation: a mixture of\n\
Gaussians per class, a smooth bias field, and the templates as priors, which\n\
are deformed onto the image by geodesic shooting on a grid of increasing\n\
resolution:\n\
\n\
    %s -prob c_sub.nii -label p0_sub.nii -params sub_seg8.json \\\n\
        sub.nii Template_0_GS_6class.nii\n\
\n\
A single template whose name contains _0_ names the series: the other four\n\
replace that with _1_ .. _4_.  Every template holds the six classes.\n\
Voxels that are zero or not finite carry no data and get their prior, so\n\
defaced images can be segmented.  A skull-stripped image is recognised and\n\
segmented with the brain classes alone (-skullstripped).\n";

static const CAT_Usage usage = { synopsis, description, argTable };

/* names of -affreg, indexed by CAT_USEG_AFFREG_* */
static const char *const affreg_names[] = {"none", "mni", "eastern", "subj", "rigid"};

static int
read_matrix(const char *file, double M[16])
{
    FILE *fp = fopen(file, "r");
    int i;
    if (!fp) return 1;
    for (i = 0; i < 16; i++)
        if (fscanf(fp, "%lf", &M[i]) != 1)
        {
            fclose(fp);
            return 1;
        }
    fclose(fp);
    return 0;
}

/* Read a volume or exit; the message comes from the reader. */
static float *
read_map(const char *file, int dims[3], int *nvol, nifti_image **hdr)
{
    float *data = CAT_SegmentIORead(file, dims, nvol, hdr);

    if (!data) exit(EXIT_FAILURE);
    return data;
}

static int
parse_affreg(const char *name)
{
    int i;
    for (i = 0; i < 5; i++)
        if (!strcmp(name, affreg_names[i])) return i;
    return -1;
}

int
main(int argc, char *argv[])
{
    const float *tpl[CAT_SHOOT_NTEMPLATES], *dtpl[CAT_SHOOT_NTEMPLATES] = {NULL};
    char *dfirst = NULL;
    int have_dtpl = 0;
    float *src, *label = NULL, *corrected = NULL, *bias = NULL, *y = NULL, *iy = NULL, *jac = NULL;
    unsigned char *prob = NULL, *pve = NULL, *mask = NULL;
    nifti_image *hdr_in = NULL, *hdr_tpl = NULL;
    double mat[16], tmat[16], Aff[16], vox[3], tvox[3];
    int dims[3], d2[3], tdims[3], k, nvol = 1, ret;
    CAT_UnifiedSegResult res;
    size_t n, nt, i;

    CAT_UnifiedSegOptionsInit(&opts);
    /* the library's names, so that -help shows them as defaults */
    affreg_name = (char *)affreg_names[opts.affreg];
    bias_model_name = (opts.bias_model == CAT_USEG_BIAS_DCT) ? "dct" : "spline";
    cat_parse_args(&argc, argv, &usage, 2, 1 + CAT_SHOOT_NTEMPLATES);
    if (argc != 3 && argc != 2 + CAT_SHOOT_NTEMPLATES)
        cat_usage_error(argv[0], &usage,
                        "expected the image and Template_0 or all %d templates,"
                        " got %d arguments", CAT_SHOOT_NTEMPLATES, argc - 1);
    if (!prob_file && !label_file && !pve_file && !corrected_file && !bias_file &&
        !y_file && !iy_file && !jac_file && !params_file && !las_file)
        cat_usage_error(argv[0], &usage,
                        "at least one output is required (-prob, -label, -pve,"
                        " -corrected, -bias, -y, -iy, -jac, -params or -las)");
    if (las_simple && !las_file)
        cat_usage_error(argv[0], &usage, "-las-simple needs -las");
    if (verbose2) opts.verbose = 2;
    if (no_pve) opts.pve = 0;
    if (opts.cleanup < 0 || opts.cleanup > 3)
        cat_usage_error(argv[0], &usage, "-cleanup must be 0, 1, 2 or 3");
    if (opts.deform < 0 || opts.deform > 1)
        cat_usage_error(argv[0], &usage, "-deform must be 0 or 1");
    if (opts.resegment && !opts.deform)
        cat_usage_error(argv[0], &usage, "-resegment needs -deform 1");
    if (opts.shoot_classes < 0 || opts.shoot_classes > 6)
        cat_usage_error(argv[0], &usage, "-shoot-classes must be 0 to 6");
    if ((opts.affreg = parse_affreg(affreg_name)) < 0)
        cat_usage_error(argv[0], &usage, "unknown -affreg %s", affreg_name);
    if (!strcmp(bias_model_name, "dct")) opts.bias_model = CAT_USEG_BIAS_DCT;
    else if (!strcmp(bias_model_name, "spline")) opts.bias_model = CAT_USEG_BIAS_SPLINE;
    else cat_usage_error(argv[0], &usage, "unknown -bias-model %s", bias_model_name);
    if ((affine_fixed || affine_refine) && !affine_file)
        cat_usage_error(argv[0], &usage,
                        "-affine-fixed and -affine-refine need -affine");
    opts.affine_mode = affine_fixed ? CAT_USEG_AFFINE_FIXED
                                    : (affine_refine ? CAT_USEG_AFFINE_REFINE : CAT_USEG_AFFINE_ESTIMATE);

    /* every output, before minutes of work and not after them */
    {
        const char *const volumes[] = {prob_file, label_file, pve_file, corrected_file, bias_file,
                                       y_file,    iy_file,    jac_file, las_file};

        for (k = 0; k < (int)(sizeof(volumes) / sizeof(volumes[0])); k++)
            if (volumes[k] && CAT_SegmentIOCheckOutput(volumes[k], 1))
                exit(EXIT_FAILURE);
        if (params_file && CAT_SegmentIOCheckOutput(params_file, 0))
            exit(EXIT_FAILURE);
    }

    /* the image */
    src = read_map(argv[1], dims, &nvol, &hdr_in);
    if (nvol > 1)
        fprintf(stderr, "Note: %s holds %d volumes; the first one is segmented.\n", argv[1],
                nvol);
    CAT_SegmentIOMatrix(hdr_in, mat);
    (void)CAT_SegmentIOVoxelSize(hdr_in, vox);
    CAT_SegmentIODerivedHeader(hdr_in); /* it is the header of the outputs from here on */
    n = (size_t)dims[0] * dims[1] * dims[2];

    /* the templates: all on one grid, each with the six classes */
    if (CAT_SegmentIOReadSeries((const char *const *)(argv + 2), argc - 2, CAT_SHOOT_NTEMPLATES,
                                CAT_USEG_NCLASSES, CAT_USEG_NCLASSES, tpl, tdims, tmat, &hdr_tpl,
                                0, opts.verbose ? "template" : NULL))
        exit(EXIT_FAILURE);
    CAT_SegmentIODerivedHeader(hdr_tpl); /* the header of -y and -jac */
    nt = (size_t)tdims[0] * tdims[1] * tdims[2];

    /* the templates of the second registration */
    if (opts.deform && (y_file || iy_file || jac_file || opts.resegment))
    {
        if (deform_tpl_file) dfirst = deform_tpl_file;
        else dfirst = CAT_SegmentIOGsBeside(argv[2]);
        if (!dfirst)
            fprintf(stderr, "Note: no Template_*_GS beside the templates: the deformation uses "
                            "the GM and WM of the six-class series, which deform less like "
                            "CAT's (-deform-template).\n");
        else
        {
            const char *const series[1] = {dfirst};

            if (CAT_SegmentIOReadSeries(series, 1, CAT_SHOOT_NTEMPLATES, 2, 0, dtpl, tdims, tmat,
                                        NULL, 1, opts.verbose ? "deformation template" : NULL))
                exit(EXIT_FAILURE);
        }
        have_dtpl = (dfirst != NULL);
        if (dfirst != deform_tpl_file) free(dfirst);
    }
    (void)CAT_SegmentIOVoxelSize(hdr_tpl, tvox);

    if (affine_file && read_matrix(affine_file, Aff))
    {
        fprintf(stderr, "Error reading the 4x4 matrix in %s.\n", affine_file);
        exit(EXIT_FAILURE);
    }
    if (mask_file)
    {
        nifti_image *hdr_mask = NULL;
        float *m = read_map(mask_file, d2, NULL, &hdr_mask);
        const int differ = CAT_SegmentIOSameGrid(hdr_in, hdr_mask);

        nifti_image_free(hdr_mask);
        if (differ)
        {
            fprintf(stderr, "Error: %s is not on the image grid%s.\n", mask_file,
                    (differ == 2) ? ": the dimensions agree, orientation or position do not"
                                  : "");
            exit(EXIT_FAILURE);
        }
        mask = (unsigned char *)malloc(n);
        if (!mask)
        {
            fprintf(stderr, "Error: out of memory.\n");
            exit(EXIT_FAILURE);
        }
        for (i = 0; i < n; i++) mask[i] = (m[i] != 0.0f && isfinite(m[i]));
        free(m);
    }

    /* the local normalisation reads the label map and the corrected image,
       the simplified one the class maps */
    if (prob_file || (las_file && las_simple)) prob = (unsigned char *)malloc(CAT_USEG_NCLASSES * n);
    if (label_file || las_file) label = (float *)malloc(sizeof(float) * n);
    if (pve_file) pve = (unsigned char *)malloc(CAT_USEG_NCLASSES * n);
    if (corrected_file || las_file) corrected = (float *)malloc(sizeof(float) * n);
    if (bias_file) bias = (float *)malloc(sizeof(float) * n);
    if (y_file) y = (float *)malloc(sizeof(float) * 3 * nt);
    if (iy_file) iy = (float *)malloc(sizeof(float) * 3 * n);
    if (jac_file) jac = (float *)malloc(sizeof(float) * nt);
    if (((prob_file || (las_file && las_simple)) && !prob) ||
        ((label_file || las_file) && !label) || (pve_file && !pve) ||
        ((corrected_file || las_file) && !corrected) || (bias_file && !bias) || (y_file && !y) ||
        (iy_file && !iy) || (jac_file && !jac))
    {
        fprintf(stderr, "Error: out of memory.\n");
        exit(EXIT_FAILURE);
    }

    ret = CAT_UnifiedSegEx(src, dims, mat, tpl, tdims, tmat, have_dtpl ? dtpl : NULL, mask,
                           affine_file ? Aff : NULL, &opts, prob, label, pve, corrected, bias, y,
                           iy, jac, &res);
    if (ret)
    {
        fprintf(stderr, "Error: the segmentation failed (%s).\n",
                (ret == 2) ? "out of memory" : ((ret == 3) ? "estimation failed" : "invalid input"));
        exit(EXIT_FAILURE);
    }

    if (prob_file && CAT_SegmentIOWriteBytes(prob_file, prob, dims, CAT_USEG_NCLASSES, hdr_in))
        exit(EXIT_FAILURE);
    if (pve_file && CAT_SegmentIOWriteBytes(pve_file, pve, dims, CAT_USEG_NCLASSES, hdr_in))
        exit(EXIT_FAILURE);
    if (label_file && !write_nifti_float(label_file, label, DT_FLOAT32, 1.0, dims, vox, hdr_in))
        exit(EXIT_FAILURE);
    if (corrected_file &&
        !write_nifti_float(corrected_file, corrected, DT_FLOAT32, 1.0, dims, vox, hdr_in))
        exit(EXIT_FAILURE);
    if (bias_file && !write_nifti_float(bias_file, bias, DT_FLOAT32, 1.0, dims, vox, hdr_in))
        exit(EXIT_FAILURE);
    if (y_file && CAT_SegmentIOWriteDeformation(y_file, y, tdims, mat, hdr_tpl))
        exit(EXIT_FAILURE);
    if (iy_file && CAT_SegmentIOWriteDeformation(iy_file, iy, dims, tmat, hdr_in))
        exit(EXIT_FAILURE);
    if (jac_file && !write_nifti_float(jac_file, jac, DT_FLOAT32, 1.0, tdims, tvox, hdr_tpl))
        exit(EXIT_FAILURE);
    /* the parameters before the local normalisation, which can still fail */
    if (params_file && CAT_UnifiedSegWriteJson(params_file, &res, &opts, argv[1], argv[2]))
    {
        fprintf(stderr, "Error writing %s.\n", params_file);
        exit(EXIT_FAILURE);
    }
    if (las_file)
    {
        float *las = (float *)malloc(sizeof(float) * n);
        double peaks[3] = {0.0, 0.0, 0.0};
        int rc;

        if (!las)
        {
            fprintf(stderr, "Error: out of memory.\n");
            exit(EXIT_FAILURE);
        }
        /* What the mask takes out carries no data here either, as in
           CAT_Segment(): it is no sample of a tissue level.  -corrected and
           -prob are written, so their buffers can lose those voxels: the
           image for CAT_Las(), which maps a voxel that is not finite to 0,
           the classes for the simplified LAS, which samples by class. */
        if (mask)
        {
            for (i = 0; i < n; i++)
                if (!mask[i])
                {
                    if (las_simple)
                        prob[i] = prob[n + i] = prob[2 * n + i] = 0;
                    else
                        corrected[i] = (float)NAN;
                }
        }
        if (las_simple)
        {
            /* the intensities of the pure tissues, where the model estimated
               them: what CAT hands its simple LAS from SPM's Gaussians */
            if (res.pve_done)
                for (k = 0; k < 3; k++) peaks[k] = res.pve_mean[k];
            rc = CAT_LasSimple(corrected, prob, prob + n, prob + 2 * n, dims, peaks, 1.0, las,
                               NULL);
        }
        else
        {
            /* The peaks are left to CAT_Las(), which takes them from the label
               map: this is CAT_VolLas on -corrected and -label, bit for bit.
               With the means of the partial volume model instead, pure CSF
               of a phantom came out at 0.96-0.97 of its level, not 0.99-1.00. */
            CAT_LasOptions lopt;

            CAT_LasOptionsInit(&lopt);
            lopt.verbose = opts.verbose > 0;
            rc = CAT_Las(corrected, label, NULL, dims, vox, &lopt, las, NULL, NULL, NULL, NULL);
        }
        if (rc)
        {
            fprintf(stderr, "Error: the local normalisation failed (%s).\n",
                    (rc == 2) ? "a tissue has no samples" : "invalid input");
            exit(EXIT_FAILURE);
        }
        if (!write_nifti_float(las_file, las, DT_FLOAT32, 1.0, dims, vox, hdr_in))
            exit(EXIT_FAILURE);
        free(las);
    }
    CAT_UnifiedSegResultFree(&res);
    free(src);
    for (k = 0; k < CAT_SHOOT_NTEMPLATES; k++)
    {
        free((void *)tpl[k]);
        free((void *)dtpl[k]);
    }
    free(mask);
    free(prob);
    free(pve);
    free(label);
    free(corrected);
    free(bias);
    free(y);
    free(iy);
    free(jac);
    nifti_image_free(hdr_in);
    nifti_image_free(hdr_tpl);
    return EXIT_SUCCESS;
}
