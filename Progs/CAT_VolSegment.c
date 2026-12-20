/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 */

/* Tissue segmentation of a T1-weighted image in one call: unified
 * segmentation, local adaptive segmentation, AMAP and the partition into
 * hemispheres.  This is a thin CLI wrapper around CAT_Segment(); every stage
 * has a tool of its own with all of its options (CAT_VolUnifiedSeg,
 * CAT_VolLas, CAT_VolAmap, CAT_VolPartition).
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ParseArgv.h"
#include "CAT_NiftiLib.h"
#include "CAT_ArgvCheck.h"
#include "CAT_Segment.h"
#include "CAT_SegmentIO.h"

static CAT_SegmentOpts opts; /* set to the library defaults in main() */

static char *label_file = NULL;
static char *prob_file = NULL;
static char *corrected_file = NULL;
static char *las_file = NULL;
static char *lh_file = NULL;
static char *rh_file = NULL;
static char *y_file = NULL;
static char *iy_file = NULL;
static char *report_file = NULL;
static char *params_file = NULL;
static char *atlas_file = NULL;
static char *guard_file = NULL;
static char *deform_tpl_file = NULL;
static char *mask_file = NULL;
static int no_las = 0;

static ArgvInfo argTable[] = {
    {NULL, ARGV_HELP, NULL, NULL, "Outputs (at least one):"},
    {"-label", ARGV_STRING, (char *)1, (char *)&label_file,
     "Label map: 0 background, 1 CSF, 2 GM, 3 WM, partial volumes in between."},
    {"-prob", ARGV_STRING, (char *)1, (char *)&prob_file,
     "Fractions of GM, WM and CSF as one 4-D file."},
    {"-corrected", ARGV_STRING, (char *)1, (char *)&corrected_file,
     "Bias-corrected image."},
    {"-las", ARGV_STRING, (char *)1, (char *)&las_file,
     "Locally normalised image (background 0, CSF 1/3, GM 2/3, WM 1)."},
    {"-lh", ARGV_STRING, (char *)1, (char *)&lh_file,
     "Label map of the left hemisphere for the surface tools (needs -atlas): deep\n\t\t\tnuclei and lateral ventricles filled with white matter; cerebellum,\n\t\t\tbrainstem and the right hemisphere set to CSF."},
    {"-rh", ARGV_STRING, (char *)1, (char *)&rh_file,
     "The same for the right hemisphere."},
    {"-y", ARGV_STRING, (char *)1, (char *)&y_file,
     "Deformation in SPM's y_ format: on the template grid, the image position in mm."},
    {"-iy", ARGV_STRING, (char *)1, (char *)&iy_file,
     "Inverse deformation: on the image grid, the template position in mm."},
    {"-report", ARGV_STRING, (char *)1, (char *)&report_file,
     "Summary as JSON: tissue volumes, what every stage did, run times."},
    {"-params", ARGV_STRING, (char *)1, (char *)&params_file,
     "Parameters of the unified segmentation as JSON, as CAT_VolUnifiedSeg -params."},

    {NULL, ARGV_HELP, NULL, NULL, "Atlases and templates (template space):"},
    {"-atlas", ARGV_STRING, (char *)1, (char *)&atlas_file,
     "Atlas with the numbering of FreeSurfer's aseg (T1Prep's IBSR.nii.gz): it names\n\t\t\tthe structures for -lh and -rh.  Without them the partition still runs\n\t\t\tand -report holds its summary."},
    {"-guard", ARGV_STRING, (char *)1, (char *)&guard_file,
     "Neuromorphometrics atlas: it locates the grey matter no fill of -lh and -rh\n\t\t\tmay enter."},
    {"-deform-template", ARGV_STRING, (char *)1, (char *)&deform_tpl_file,
     "Template_0 of the deformation (a series by _0_, or all five,\n\t\t\tcomma-separated), GM and WM first; default: the Template_*_GS series\n\t\t\tnext to a Template_*_GS_6class series, else the GM and WM of the\n\t\t\tsix-class templates."},

    {NULL, ARGV_HELP, NULL, NULL, "Stages:"},
    {"-no-las", ARGV_CONSTANT, (char *)1, (char *)&no_las,
     "Global instead of local intensity normalisation: one level per tissue for\n\t\t\tthe whole image."},
    {"-no-amap", ARGV_CONSTANT, (char *)0, (char *)&opts.amap,
     "No AMAP: the label map of the unified segmentation is the final one."},

    {NULL, ARGV_HELP, NULL, NULL, "Image:"},
    {"-skullstripped", ARGV_INT, (char *)1, (char *)&opts.uniseg.skullstripped,
     "Skull-stripped image: -1 decided from the image, 0 never, 1 always."},
    {"-no-ornlm", ARGV_CONSTANT, (char *)0, (char *)&opts.uniseg.ornlm,
     "Do not denoise the image first; for unmasked R1 or MP2RAGE images, whose\n\t\t\tbackground the filter takes for tissue."},
    {"-mask", ARGV_STRING, (char *)1, (char *)&mask_file,
     "Mask on the image grid: voxels where it is zero carry no data (lesions).\n\t\t\tThey take no part in any stage and keep the label of the priors."},

    {NULL, ARGV_HELP, NULL, NULL, "Other:"},
    {"-vox", ARGV_FLOAT, (char *)1, (char *)&opts.vox,
     "Voxel size in mm of -lh and -rh, which are cropped to the hemisphere; 0: the\n\t\t\tgrid of the image."},
    {"-threads", ARGV_INT, (char *)1, (char *)&opts.uniseg.n_threads,
     "Number of threads of the unified segmentation, which takes nearly all of\n\t\t\tthe time; 0 or less: the library's default."},
    {"-verbose", ARGV_CONSTANT, (char *)1, (char *)&opts.verbose,
     "Print the stages and what they estimated."},
    {NULL, ARGV_END, NULL, NULL, NULL}};

static const char synopsis[] = "[options] <image> <Template_0>";

static const char description[] = "\
Tissue segmentation of a T1-weighted image in one call, in the order CAT12\n\
runs its stages:\n\
\n\
  1. unified segmentation with geodesic shooting (CAT_VolUnifiedSeg): bias\n\
     correction, a label map with partial volumes and the deformation to\n\
     template space;\n\
  2. local adaptive segmentation (CAT_VolLas): tissue levels that vary over\n\
     the image;\n\
  3. AMAP on the locally normalised image: the final label map.  It replaces\n\
     the label of stage 1 only where that holds grey or white matter, so\n\
     that dura and vessels in the CSF do not become grey matter (CAT_VolAmap\n\
     has no such limit);\n\
  4. with -atlas: the partition into the two hemisphere maps the surface tools\n\
     start from (CAT_VolPartition), on voxels of -vox mm.\n\
\n\
<Template_0> names a series of five shooting templates with six classes (GM,\n\
WM, CSF, bone, soft tissue, air) by the _0_ in its name; a comma-separated\n\
list names all five.  The atlases lie in the space of the templates.\n\
\n\
    %s -label p0.nii -lh lh.nii -rh rh.nii -atlas IBSR.nii \\\n\
        -guard Neuromorphometrics.nii -report sub.json \\\n\
        sub.nii Template_0_GS_6class.nii\n\
\n\
The hemisphere maps go to CAT_VolThicknessPbt and CAT_VolMarchingCubes.\n\
AMAP lowers the error of that thickness; it does not make the label map\n\
more accurate against a known truth (-no-amap).  Stages 1, 2 and 4 have\n\
all of their options in the tools named above.\n";

static const CAT_Usage usage = {synopsis, description, argTable};

/* Read the five templates of a series; exits with a message on failure. */
static void
read_series(const char *first, int nmin, const float *tpl[CAT_SHOOT_NTEMPLATES], int tdims[3],
            double tmat[16], nifti_image **hdr, int same_grid, int verbose, const char *what)
{
    int k, j, d[3], nvol;

    for (k = 0; k < CAT_SHOOT_NTEMPLATES; k++)
    {
        nifti_image *h = NULL;
        double m[16];
        char *name = CAT_SegmentIOSeriesName(first, k);

        if (!name)
        {
            fprintf(stderr, "Error: %s does not name %d templates (no _0_ and no commas).\n",
                    first, CAT_SHOOT_NTEMPLATES);
            exit(EXIT_FAILURE);
        }
        tpl[k] = CAT_SegmentIORead(name, d, &nvol, &h);
        if (!tpl[k])
            exit(EXIT_FAILURE);
        CAT_SegmentIOMatrix(h, m);
        if (nvol < nmin)
        {
            fprintf(stderr, "Error: %s holds %d volumes, fewer than the %d classes needed.\n",
                    name, nvol, nmin);
            exit(EXIT_FAILURE);
        }
        if (k == 0 && !same_grid)
        {
            memcpy(tdims, d, sizeof(d));
            memcpy(tmat, m, sizeof(m));
        }
        else
        {
            int ok = d[0] == tdims[0] && d[1] == tdims[1] && d[2] == tdims[2];

            for (j = 0; ok && j < 12; j++)
                if (fabs(m[j] - tmat[j]) > 1e-3)
                    ok = 0;
            if (!ok)
            {
                fprintf(stderr, "Error: %s is not on the grid of the templates.\n", name);
                exit(EXIT_FAILURE);
            }
        }
        if (hdr && k == 0)
            *hdr = h;
        else
            nifti_image_free(h);
        if (verbose)
            printf("%s level %d: %s\n", what, k, name);
        free(name);
    }
}

int main(int argc, char *argv[])
{
    CAT_SegmentPriors priors;
    CAT_SegmentResult res;
    nifti_image *hdr_in = NULL, *hdr_tpl = NULL;
    float *src, *label = NULL, *corrected = NULL, *las = NULL, *y = NULL, *iy = NULL;
    unsigned char *prob = NULL, *mask = NULL;
    unsigned short *atlas = NULL, *guard = NULL;
    double mat[16], vox[3], ovox[3];
    int dims[3], d2[3], k, ret, need_deform;
    size_t n, nt, i;

    CAT_SegmentOptionsInit(&opts);
    cat_parse_args(&argc, argv, &usage, 2, 2);
    if (!label_file && !prob_file && !corrected_file && !las_file && !lh_file && !rh_file &&
        !y_file && !iy_file && !report_file && !params_file)
        cat_usage_error(argv[0], &usage,
                        "at least one output is required (-label, -prob, -corrected, -las, "
                        "-lh, -rh, -y, -iy, -report or -params)");
    if ((lh_file || rh_file) && !atlas_file)
        cat_usage_error(argv[0], &usage, "-lh and -rh need -atlas");
    if (guard_file && !atlas_file)
        cat_usage_error(argv[0], &usage, "-guard needs -atlas");
    if (!isfinite(opts.vox) || opts.vox < 0.0)
        cat_usage_error(argv[0], &usage, "-vox must be >= 0");
    if (opts.uniseg.skullstripped < -1 || opts.uniseg.skullstripped > 1)
        cat_usage_error(argv[0], &usage, "-skullstripped must be -1, 0 or 1");
    if (no_las)
        opts.las.strength = 0.0;

    /* the image */
    src = CAT_SegmentIORead(argv[1], dims, NULL, &hdr_in);
    if (!src)
        exit(EXIT_FAILURE);
    CAT_SegmentIOMatrix(hdr_in, mat);
    vox[0] = fabs(hdr_in->dx);
    vox[1] = fabs(hdr_in->dy);
    vox[2] = fabs(hdr_in->dz);
    n = (size_t)dims[0] * dims[1] * dims[2];

    /* templates and atlases */
    memset(&priors, 0, sizeof(priors));
    read_series(argv[2], CAT_USEG_NCLASSES, priors.templates, priors.tdims, priors.tmat, &hdr_tpl,
                0, opts.verbose, "template");
    nt = (size_t)priors.tdims[0] * priors.tdims[1] * priors.tdims[2];
    need_deform = y_file || iy_file || atlas_file;
    if (need_deform && opts.uniseg.deform)
    {
        char *beside = deform_tpl_file ? NULL : CAT_SegmentIOGsBeside(argv[2]);
        const char *dfirst = deform_tpl_file ? deform_tpl_file : beside;

        if (dfirst)
            read_series(dfirst, 2, priors.deform_templates, priors.tdims, priors.tmat, NULL, 1,
                        opts.verbose, "deformation template");
        else
            fprintf(stderr, "Note: no Template_*_GS beside the templates: the deformation uses "
                            "the GM and WM of the six-class series, which deform less like "
                            "CAT's (-deform-template).\n");
        free(beside);
    }
    if (atlas_file) /* also without -lh and -rh: the report says what the partition did */
    {
        atlas = CAT_SegmentIOReadAtlas(atlas_file, priors.adims, priors.a_world2vox);
        if (!atlas)
            exit(EXIT_FAILURE);
        priors.atlas = atlas;
        if (guard_file)
        {
            guard = CAT_SegmentIOReadAtlas(guard_file, priors.gdims, priors.g_world2vox);
            if (!guard)
                exit(EXIT_FAILURE);
            priors.guard = guard;
        }
    }
    if (mask_file)
    {
        float *m = CAT_SegmentIORead(mask_file, d2, NULL, NULL);

        if (!m)
            exit(EXIT_FAILURE);
        if (d2[0] != dims[0] || d2[1] != dims[1] || d2[2] != dims[2])
        {
            fprintf(stderr, "Error: %s is not on the image grid.\n", mask_file);
            exit(EXIT_FAILURE);
        }
        mask = (unsigned char *)malloc(n);
        if (!mask)
        {
            fprintf(stderr, "Error: out of memory.\n");
            exit(EXIT_FAILURE);
        }
        for (i = 0; i < n; i++)
            mask[i] = (m[i] != 0.0f && isfinite(m[i]));
        free(m);
    }

    if (label_file) label = (float *)malloc(sizeof(float) * n);
    if (prob_file) prob = (unsigned char *)malloc(3 * n);
    if (corrected_file) corrected = (float *)malloc(sizeof(float) * n);
    if (las_file) las = (float *)malloc(sizeof(float) * n);
    if (y_file) y = (float *)malloc(sizeof(float) * 3 * nt);
    if (iy_file) iy = (float *)malloc(sizeof(float) * 3 * n);
    if ((label_file && !label) || (prob_file && !prob) || (corrected_file && !corrected) ||
        (las_file && !las) || (y_file && !y) || (iy_file && !iy))
    {
        fprintf(stderr, "Error: out of memory.\n");
        exit(EXIT_FAILURE);
    }

    ret = CAT_Segment(src, dims, mat, vox, &priors, mask, &opts, label, prob, corrected, las, y,
                      iy, NULL, &res);
    if (ret)
    {
        static const char *const why[] = {
            "", "invalid input", "out of memory", "the unified segmentation failed",
            "the local normalisation found no samples of a tissue", "AMAP failed",
            "the atlas names no left or no right hemisphere on the image (aseg numbering is "
            "required), or nothing is left of a hemisphere"};

        fprintf(stderr, "%s: The segmentation failed: %s.\n", argv[0],
                (ret >= 1 && ret <= 6) ? why[ret] : "unknown error");
        exit(EXIT_FAILURE);
    }

    if (label_file && !write_nifti_float(label_file, label, DT_FLOAT32, 1.0, dims, vox, hdr_in))
        exit(EXIT_FAILURE);
    if (prob_file && CAT_SegmentIOWriteBytes(prob_file, prob, dims, 3, hdr_in))
        exit(EXIT_FAILURE);
    if (corrected_file &&
        !write_nifti_float(corrected_file, corrected, DT_FLOAT32, 1.0, dims, vox, hdr_in))
        exit(EXIT_FAILURE);
    if (las_file && !write_nifti_float(las_file, las, DT_FLOAT32, 1.0, dims, vox, hdr_in))
        exit(EXIT_FAILURE);
    if (y_file && CAT_SegmentIOWriteDeformation(y_file, y, priors.tdims, mat, hdr_tpl))
        exit(EXIT_FAILURE);
    if (iy_file && CAT_SegmentIOWriteDeformation(iy_file, iy, dims, priors.tmat, hdr_in))
        exit(EXIT_FAILURE);
    for (k = 0; k < 3; k++)
        ovox[k] = (opts.vox > 0.0) ? opts.vox : vox[k];
    if (lh_file && CAT_SegmentIOWriteLattice(lh_file, res.lh.map, res.lh.dims, res.lh.start,
                                             res.lh.step, ovox, hdr_in))
        exit(EXIT_FAILURE);
    if (rh_file && CAT_SegmentIOWriteLattice(rh_file, res.rh.map, res.rh.dims, res.rh.start,
                                             res.rh.step, ovox, hdr_in))
        exit(EXIT_FAILURE);
    if (report_file && CAT_SegmentWriteJson(report_file, &res, &opts, argv[1]))
    {
        fprintf(stderr, "Error writing %s.\n", report_file);
        exit(EXIT_FAILURE);
    }
    if (params_file &&
        CAT_UnifiedSegWriteJson(params_file, &res.uniseg, &opts.uniseg, argv[1], argv[2]))
    {
        fprintf(stderr, "Error writing %s.\n", params_file);
        exit(EXIT_FAILURE);
    }

    CAT_SegmentResultFree(&res);
    free(src);
    for (k = 0; k < CAT_SHOOT_NTEMPLATES; k++)
    {
        free((void *)priors.templates[k]);
        free((void *)priors.deform_templates[k]);
    }
    free(atlas);
    free(guard);
    free(mask);
    free(label);
    free(prob);
    free(corrected);
    free(las);
    free(y);
    free(iy);
    nifti_image_free(hdr_in);
    nifti_image_free(hdr_tpl);
    return EXIT_SUCCESS;
}
