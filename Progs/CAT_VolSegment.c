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
#include "CAT_NetOnnx.h"
#include "CAT_Regions.h"
#include "CAT_Segment.h"
#include "CAT_SegmentGrid.h"
#include "CAT_SegmentIO.h"

static CAT_SegmentOpts opts; /* set to the library defaults in main() */

static char *label_file = NULL;
static char *prob_file = NULL;
static char *corrected_file = NULL;
static char *las_file = NULL;
static char *wmh_file = NULL;
static char *lh_file = NULL;
static char *rh_file = NULL;
static char *y_file = NULL;
static char *iy_file = NULL;
static char *mwp1_file = NULL;
static char *mwp2_file = NULL;
static char *rp1_file = NULL;
static char *rp2_file = NULL;
static char *report_file = NULL;
static char *regions_file = NULL;
static char *params_file = NULL;
static char *atlas_file = NULL;
static char *guard_file = NULL;
static char *vessel_file = NULL;
static char *lesion_file = NULL;
static char *region_atlases = NULL;
static char *deform_tpl_file = NULL;
static char *mask_file = NULL;
static char *model_dir = NULL;
static char *onnxruntime_file = NULL;
static int no_las = 0;

static ArgvInfo argTable[] = {
    {NULL, ARGV_HELP, NULL, NULL, "Outputs (at least one):"},
    {"-label", ARGV_STRING, (char *)1, (char *)&label_file,
     "Label map: 0 background, 1 CSF, 2 GM, 3 WM, partial volumes in between."},
    {"-prob", ARGV_STRING, (char *)1, (char *)&prob_file,
     "Fractions of GM, WM and CSF as one 4-D file."},
    {"-corrected", ARGV_STRING, (char *)1, (char *)&corrected_file,
     "Bias-corrected image, denoised unless -no-sanlm is given."},
    {"-las", ARGV_STRING, (char *)1, (char *)&las_file,
     "Locally normalised image (background 0, CSF 1/3, GM 2/3, WM 1)."},
    {"-wmh", ARGV_STRING, (char *)1, (char *)&wmh_file,
     "Probability of a white matter hyperintensity, 0 outside of those found (needs "
     "-lesions). In -label it is added to the 3 of white matter."},
    {"-lh", ARGV_STRING, (char *)1, (char *)&lh_file,
     "Label map of the left hemisphere for the surface tools (needs -atlas): deep\n\t\t\tnuclei and lateral ventricles filled with white matter; cerebellum,\n\t\t\tbrainstem and the right hemisphere set to CSF."},
    {"-rh", ARGV_STRING, (char *)1, (char *)&rh_file,
     "The same for the right hemisphere."},
    {"-y", ARGV_STRING, (char *)1, (char *)&y_file,
     "Deformation in SPM's y_ format: on the template grid, the image position in mm."},
    {"-iy", ARGV_STRING, (char *)1, (char *)&iy_file,
     "Inverse deformation: on the image grid, the template position in mm."},
    {"-mwp1", ARGV_STRING, (char *)1, (char *)&mwp1_file,
     "Grey matter warped to template space and modulated, so that it keeps the "
     "volume of the image (CAT12's mwp1)."},
    {"-mwp2", ARGV_STRING, (char *)1, (char *)&mwp2_file,
     "The same for white matter (mwp2)."},
    {"-rp1", ARGV_STRING, (char *)1, (char *)&rp1_file,
     "Grey matter on the template grid through the affine registration alone, "
     "not modulated (CAT12's rp1_affine): the input of CAT_VolShoot."},
    {"-rp2", ARGV_STRING, (char *)1, (char *)&rp2_file,
     "The same for white matter (rp2_affine)."},
    {"-report", ARGV_STRING, (char *)1, (char *)&report_file,
     "Summary as JSON: tissue volumes, quality of the image with marks from 1 (best) to "
     "6 (worst), what every stage did, run times."},
    {"-regions", ARGV_STRING, (char *)1, (char *)&regions_file,
     "Volumes of GM, WM and CSF in the regions of -region-atlases, as JSON."},
    {"-params", ARGV_STRING, (char *)1, (char *)&params_file,
     "Parameters of the unified segmentation as JSON, as CAT_VolUnifiedSeg -params."},

    {NULL, ARGV_HELP, NULL, NULL, "Atlases and templates (template space):"},
    {"-atlas", ARGV_STRING, (char *)1, (char *)&atlas_file,
     "Atlas with the numbering of FreeSurfer's aseg (T1Prep's IBSR.nii.gz): it names\n\t\t\tthe structures for -lh and -rh.  Without them the partition still runs\n\t\t\tand -report holds its summary."},
    {"-guard", ARGV_STRING, (char *)1, (char *)&guard_file,
     "Neuromorphometrics atlas: it locates the grey matter no fill of -lh and -rh\n\t\t\tmay enter."},
    {"-vessels", ARGV_STRING, (char *)1, (char *)&vessel_file,
     "Vessel atlas (cat_angiogram.nii.gz of CAT-Templates): blood vessels labelled grey "
     "or white matter become CSF. It needs -atlas."},
    {"-lesions", ARGV_STRING, (char *)1, (char *)&lesion_file,
     "Lesion atlas (cat_wmh.nii.gz of CAT-Templates), for white matter hyperintensities: "
     "with -amap, which calls them grey matter, they stay white matter; -wmh writes "
     "them. It needs -atlas and -guard."},
    {"-region-atlases", ARGV_STRING, (char *)1, (char *)&region_atlases,
     "Label atlases for -regions, separated by commas. The names of the regions come from "
     "the .csv file beside each (columns ROIid and ROIname)."},
    {"-deform-template", ARGV_STRING, (char *)1, (char *)&deform_tpl_file,
     "Template_0 of the deformation (a series by _0_, or all five,\n\t\t\tcomma-separated), GM and WM first.  Without it: the Template_*_GS\n\t\t\tseries next to a Template_*_GS_6class series, else the GM and WM of\n\t\t\tthe six-class templates."},

    {NULL, ARGV_HELP, NULL, NULL, "Stages:"},
    {"-no-dura", ARGV_CONSTANT, (char *)0, (char *)&opts.dura,
     "Keep what lies around the brain: parts that are not connected with it, the rim of "
     "dura at its edge, and strips of dura and veins at the skull that are labelled "
     "white matter (without -atlas these always stay)."},
    {"-keep-noncortical-gm", ARGV_CONSTANT, (char *)0, (char *)&opts.noncortical_gm,
     "With -models: keep grey matter around the ventricles and in the brainstem that is "
     "a partial volume of white matter and CSF. It goes to these in -prob, the warped "
     "tissue maps and the volumes, if -atlas and -guard are given and -amap is not."},
    {"-no-las", ARGV_CONSTANT, (char *)1, (char *)&no_las,
     "Global instead of local intensity normalisation for -amap and -las, one of\n\t\t\twhich it needs: nothing else reads the normalised image."},
    {"-amap", ARGV_CONSTANT, (char *)1, (char *)&opts.amap,
     "AMAP: the label map of the unified segmentation is refined with AMAP."},

    {NULL, ARGV_HELP, NULL, NULL, "Networks:"},
    {"-models", ARGV_STRING, (char *)1, (char *)&model_dir,
     "Folder of T1Prep's networks (.onnx). With it they strip the skull and segment the "
     "brain in place of the unified segmentation, and the bias field comes from their "
     "label map. They need CAT's templates and -grid 0.5."},
    {"-onnxruntime", ARGV_STRING, (char *)1, (char *)&onnxruntime_file,
     "Shared library of ONNX Runtime, version 1.17 or newer, for -models. Without it: "
     "the one the environment variable CAT_ONNXRUNTIME names, else the one in the "
     "folder of this program, else one the system finds."},

    {NULL, ARGV_HELP, NULL, NULL, "Image:"},
    {"-skullstripped", ARGV_INT, (char *)1, (char *)&opts.uniseg.skullstripped,
     "Skull-stripped image: -1 decided from the image, 0 never, 1 always. The networks "
     "(-models) strip every image but with 1."},
    {"-no-sanlm", ARGV_CONSTANT, (char *)0, (char *)&opts.denoise,
     "Do not denoise the image with the SANLM filter first."},
    {"-mask", ARGV_STRING, (char *)1, (char *)&mask_file,
     "Mask on the image grid: voxels where it is zero carry no data (lesions).\n\t\t\tThey take no part in any stage and keep the label of the priors."},

    {NULL, ARGV_HELP, NULL, NULL, "Grids:"},
    {"-grid", ARGV_FLOAT, (char *)1, (char *)&opts.grid,
     "Voxel size in mm of the grid in template space on which the image is segmented, "
     "as T1Prep does; every output is brought back to the image. At least 0.1 and at "
     "most the voxel size of the templates; 0: the grid of the image, which takes "
     "less time and memory."},
    {"-vox", ARGV_FLOAT, (char *)1, (char *)&opts.vox,
     "Voxel size in mm of -lh and -rh, which are cropped to the hemisphere (at\n\t\t\tleast 0.1); 0: the grid of the image."},

    {NULL, ARGV_HELP, NULL, NULL, "Other:"},
    {"-threads", ARGV_INT, (char *)1, (char *)&opts.uniseg.n_threads,
     "Number of threads of the unified segmentation or the networks, which take\n\t\t\tmost of the time; 0 or less: the library's default."},
    {"-verbose", ARGV_CONSTANT, (char *)1, (char *)&opts.verbose,
     "Print the stages and what they estimated."},
    {NULL, ARGV_END, NULL, NULL, NULL}};

static const char synopsis[] = "[options] <image> <Template_0>";

static const char description[] = "\
Tissue segmentation of a T1-weighted image in one call, in the order CAT12\n\
runs its stages:\n\
\n\
  1. unified segmentation with geodesic shooting (CAT_VolUnifiedSeg) as T1Prep\n\
     runs it: affine registration of the image as it is, SANLM filter, and\n\
     the segmentation on a 0.5 mm grid in template space (-grid): bias\n\
     correction, a label map with partial volumes and the deformation to\n\
     template space.  With -atlas, strips of dura and veins at the skull\n\
     that are labelled white matter become CSF (-no-dura keeps them);\n\
  2. with -amap or -las: local adaptive segmentation (CAT_VolLas), tissue\n\
     levels that vary over the image;\n\
  3. with -amap: AMAP on the locally normalised image gives the final label\n\
     map.  It replaces the label of stage 1 only where that holds grey or\n\
     white matter, so that dura and vessels in the CSF do not become grey\n\
     matter (CAT_VolAmap has no such limit);\n\
  4. with -atlas: the partition into the two hemisphere maps the surface tools\n\
     start from (CAT_VolPartition), on voxels of -vox mm.\n\
\n\
With -atlas and -vessels, blood vessels labelled grey or white matter become\n\
CSF after stage 2, which runs then.  With -lesions, -amap or -wmh looks for\n\
white matter hyperintensities there.\n\
\n\
With -models the networks of T1Prep (deepmriprep) take the place of stage 1:\n\
\n\
    %s -models data/networks_onnx -label p0.nii \\\n\
        sub.nii Template_0_GS_6class.nii\n\
\n\
They are run by ONNX Runtime (https://onnxruntime.ai), which is not part of\n\
CAT; the script CAT_DownloadTemplates gets both and prints the file for\n\
-onnxruntime:\n\
\n\
    CAT_DownloadTemplates --data-dir data networks_onnx onnxruntime\n\
\n\
-corrected is the brain alone then.\n\
\n\
<Template_0> names a series of five shooting templates with six classes (GM,\n\
WM, CSF, bone, soft tissue, air) by the _0_ in its name; a comma-separated\n\
list names all five.  The atlases lie in the space of the templates.\n\
\n\
    %s -label p0.nii -lh lh.nii -rh rh.nii -atlas IBSR.nii \\\n\
        -guard Neuromorphometrics.nii -report sub.json \\\n\
        sub.nii Template_0_GS_6class.nii\n\
\n\
-mwp1, -mwp2, -rp1 and -rp2 lie on the grid of the templates, as -y does.\n\
They take the grey and white matter of -prob: the warped ones through the\n\
deformation, multiplied by its Jacobian determinant, the affine ones through\n\
the affine registration alone.\n\
\n\
The hemisphere maps go to CAT_VolThicknessPbt and CAT_VolMarchingCubes.\n\
AMAP lowers the error of that thickness; it does not make the label map\n\
more accurate against a known truth.  Stages 1, 2 and 4 have\n\
all of their options in the tools named above, whose defaults differ from\n\
those of stage 1 here (-samp 2 -pve-mrf -1 -regstr 1 -no-ornlm\n\
-est-noise 0).\n";

static const CAT_Usage usage = {synopsis, description, argTable};

int main(int argc, char *argv[])
{
    CAT_SegmentPriors priors;
    CAT_SegmentResult res;
    nifti_image *hdr_in = NULL, *hdr_tpl = NULL;
    CAT_SegmentOutputs out;
    float *src, *vessels = NULL, *lesions = NULL;
    unsigned char *mask = NULL;
    unsigned short *atlas = NULL, *guard = NULL;
    const char *atlases[64]; /* of the regions */
    double mat[16], vox[3], ovox[3], tvox[3];
    int dims[3], d2[3], k, ret, need_deform, need_warp, need_tissue, nvol = 1, n_atlas = 0;
    CAT_Net net = {NULL, NULL};
    size_t n, nt, i;

    CAT_SegmentOptionsInit(&opts);
    cat_parse_args(&argc, argv, &usage, 2, 2);
    /* line by line into a log file too: CAT_Preprocess reads the stages from
       it while the tool runs */
    if (opts.verbose)
        setvbuf(stdout, NULL, _IOLBF, BUFSIZ);
    if (!label_file && !prob_file && !corrected_file && !las_file && !wmh_file && !lh_file &&
        !rh_file && !y_file && !iy_file && !mwp1_file && !mwp2_file && !rp1_file && !rp2_file &&
        !report_file && !regions_file && !params_file)
        cat_usage_error(argv[0], &usage,
                        "at least one output is required (-label, -prob, -corrected, -las, "
                        "-wmh, -lh, -rh, -y, -iy, -mwp1, -mwp2, -rp1, -rp2, -report, -regions "
                        "or -params)");
    need_warp = mwp1_file || mwp2_file;
    need_tissue = need_warp || rp1_file || rp2_file;
    if ((lh_file || rh_file) && !atlas_file)
        cat_usage_error(argv[0], &usage, "-lh and -rh need -atlas");
    if (guard_file && !atlas_file)
        cat_usage_error(argv[0], &usage, "-guard needs -atlas");
    if (vessel_file && !atlas_file)
        cat_usage_error(argv[0], &usage, "-vessels needs -atlas");
    if (lesion_file && !guard_file)
        cat_usage_error(argv[0], &usage, "-lesions needs -atlas and -guard");
    if (lesion_file && !wmh_file && !opts.amap)
        cat_usage_error(argv[0], &usage, "-lesions needs -amap or -wmh");
    if (wmh_file && !lesion_file)
        cat_usage_error(argv[0], &usage, "-wmh needs -lesions");
    if (no_las && !opts.amap && !las_file)
        cat_usage_error(argv[0], &usage,
                        "-no-las needs -amap or -las: without them no local normalisation runs");
    if (!isfinite(opts.vox) || opts.vox < 0.0 ||
        (opts.vox > 0.0 && opts.vox < CAT_SEGMENT_VOX_MIN))
        cat_usage_error(argv[0], &usage, "-vox must be 0 or at least 0.1");
    if (!isfinite(opts.grid) || opts.grid < 0.0 ||
        (opts.grid > 0.0 && opts.grid < CAT_SEGMENT_VOX_MIN))
        cat_usage_error(argv[0], &usage, "-grid must be 0 or at least 0.1");
    if (opts.uniseg.skullstripped < -1 || opts.uniseg.skullstripped > 1)
        cat_usage_error(argv[0], &usage, "-skullstripped must be -1, 0 or 1");
    if (onnxruntime_file && !model_dir)
        cat_usage_error(argv[0], &usage, "-onnxruntime needs -models");
    if (model_dir && mask_file)
        cat_usage_error(argv[0], &usage, "-mask is not for the networks (-models)");
    if (model_dir && params_file)
        cat_usage_error(argv[0], &usage,
                        "-params describes the unified segmentation, which -models replaces");
    if (model_dir && opts.grid != 0.5)
        cat_usage_error(argv[0], &usage, "-models needs -grid 0.5");
    if (!regions_file != !region_atlases)
        cat_usage_error(argv[0], &usage, "-regions and -region-atlases need each other");
    if (regions_file && opts.grid == 0.0)
        cat_usage_error(argv[0], &usage, "-regions needs a working grid (-grid)");
    if (region_atlases)
    {
        n_atlas = CAT_SegmentIOSplitFiles(region_atlases, atlases,
                                          (int)(sizeof(atlases) / sizeof(*atlases)));
        if (n_atlas < 0)
            exit(EXIT_FAILURE);
        if (n_atlas == 0)
            cat_usage_error(argv[0], &usage, "-region-atlases names no atlas");
        opts.keep_grid = 1;
    }
    if (no_las)
        opts.las.strength = 0.0;

    /* every output, before a minute of work and not after it */
    {
        const char *const volumes[] = {label_file, prob_file, corrected_file, las_file, wmh_file,
                                       lh_file,    rh_file,   y_file,         iy_file,
                                       mwp1_file,  mwp2_file, rp1_file,       rp2_file};
        const char *const others[] = {report_file, regions_file, params_file};

        for (k = 0; k < (int)(sizeof(volumes) / sizeof(volumes[0])); k++)
            if (volumes[k] && CAT_SegmentIOCheckOutput(volumes[k], 1))
                exit(EXIT_FAILURE);
        for (k = 0; k < (int)(sizeof(others) / sizeof(others[0])); k++)
            if (others[k] && CAT_SegmentIOCheckOutput(others[k], 0))
                exit(EXIT_FAILURE);
    }

    if (model_dir)
    {
        if (CAT_NetOnnxOpen(onnxruntime_file, model_dir, opts.uniseg.n_threads, &net))
            exit(EXIT_FAILURE);
        opts.net = &net;
    }

    /* the image */
    src = CAT_SegmentIORead(argv[1], dims, &nvol, &hdr_in);
    if (!src)
        exit(EXIT_FAILURE);
    if (nvol > 1)
        fprintf(stderr, "Note: %s holds %d volumes; the first one is segmented.\n", argv[1],
                nvol);
    CAT_SegmentIOMatrix(hdr_in, mat);
    (void)CAT_SegmentIOVoxelSize(hdr_in, vox);
    CAT_SegmentIODerivedHeader(hdr_in); /* it is the header of the outputs from here on */
    n = (size_t)dims[0] * dims[1] * dims[2];

    /* templates and atlases */
    memset(&priors, 0, sizeof(priors));
    {
        const char *const series[1] = {argv[2]};

        if (CAT_SegmentIOReadSeries(series, 1, CAT_SHOOT_NTEMPLATES, CAT_USEG_NCLASSES,
                                    CAT_USEG_NCLASSES, priors.templates, priors.tdims,
                                    priors.tmat, &hdr_tpl, 0, opts.verbose ? "template" : NULL))
            exit(EXIT_FAILURE);
    }
    CAT_SegmentIODerivedHeader(hdr_tpl); /* the header of -y and the template-space maps */
    (void)CAT_SegmentIOVoxelSize(hdr_tpl, tvox);
    nt = (size_t)priors.tdims[0] * priors.tdims[1] * priors.tdims[2];
    need_deform = y_file || iy_file || atlas_file || need_warp || regions_file;
    if (need_deform && opts.uniseg.deform)
    {
        char *beside = deform_tpl_file ? NULL : CAT_SegmentIOGsBeside(argv[2]);
        const char *dfirst = deform_tpl_file ? deform_tpl_file : beside;

        if (dfirst)
        {
            const char *const series[1] = {dfirst};

            if (CAT_SegmentIOReadSeries(series, 1, CAT_SHOOT_NTEMPLATES, 2, 0,
                                        priors.deform_templates, priors.tdims, priors.tmat, NULL,
                                        1, opts.verbose ? "deformation template" : NULL))
                exit(EXIT_FAILURE);
        }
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
        if (vessel_file)
        {
            vessels = CAT_SegmentIOReadMap(vessel_file, priors.vdims, priors.v_world2vox);
            if (!vessels)
                exit(EXIT_FAILURE);
            priors.vessels = vessels;
        }
        if (lesion_file)
        {
            lesions = CAT_SegmentIOReadMap(lesion_file, priors.wdims, priors.w_world2vox);
            if (!lesions)
                exit(EXIT_FAILURE);
            priors.wmh = lesions;
        }
    }
    if (mask_file)
    {
        nifti_image *hdr_mask = NULL;
        float *m = CAT_SegmentIORead(mask_file, d2, NULL, &hdr_mask);
        int differ;

        if (!m)
            exit(EXIT_FAILURE);
        differ = CAT_SegmentIOSameGrid(hdr_in, hdr_mask);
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
        for (i = 0; i < n; i++)
            mask[i] = (m[i] != 0.0f && isfinite(m[i]));
        free(m);
    }

    memset(&out, 0, sizeof(out));
    if (label_file || report_file) out.label = (float *)malloc(sizeof(float) * n);
    if (prob_file || need_tissue) out.prob = (unsigned char *)malloc(3 * n);
    if (corrected_file) out.corrected = (float *)malloc(sizeof(float) * n);
    if (las_file) out.las = (float *)malloc(sizeof(float) * n);
    if (wmh_file) out.wmh = (float *)malloc(sizeof(float) * n);
    if (y_file || need_warp) out.y = (float *)malloc(sizeof(float) * 3 * nt);
    if (iy_file) out.iy = (float *)malloc(sizeof(float) * 3 * n);
    if (need_warp) out.jac = (float *)malloc(sizeof(float) * nt);
    if (((label_file || report_file) && !out.label) || ((prob_file || need_tissue) && !out.prob) ||
        (corrected_file && !out.corrected) || (las_file && !out.las) || (wmh_file && !out.wmh) ||
        ((y_file || need_warp) && !out.y) || (iy_file && !out.iy) || (need_warp && !out.jac))
    {
        fprintf(stderr, "Error: out of memory.\n");
        exit(EXIT_FAILURE);
    }

    ret = CAT_Segment(src, dims, mat, vox, &priors, mask, &opts, &out, &res);
    if (ret)
    {
        static const char *const why[] = {
            "",
            "invalid input (an option or a voxel size out of range, or hemisphere maps that are "
            "too large at -vox)",
            "out of memory", "the registration or the unified segmentation failed",
            "the local normalisation found no samples of a tissue", "AMAP failed",
            "the atlas names no left or no right side (aseg numbering is required)",
            "a network could not be run", "the networks found no brain in the image"};

        fprintf(stderr, "%s: The segmentation failed: %s.\n", argv[0],
                (ret >= 1 && ret <= 8) ? why[ret] : "unknown error");
        exit(EXIT_FAILURE);
    }

    {
        const struct
        {
            const char *file;
            float *map;
        } maps[] = {{label_file, out.label}, {corrected_file, out.corrected},
                    {las_file, out.las}, {wmh_file, out.wmh}};

        for (k = 0; k < (int)(sizeof(maps) / sizeof(maps[0])); k++)
            if (maps[k].file &&
                !write_nifti_float(maps[k].file, maps[k].map, DT_FLOAT32, 1.0, dims, vox, hdr_in))
                exit(EXIT_FAILURE);
    }
    if (prob_file && CAT_SegmentIOWriteBytes(prob_file, out.prob, dims, 3, hdr_in))
        exit(EXIT_FAILURE);
    if (y_file && CAT_SegmentIOWriteDeformation(y_file, out.y, priors.tdims, mat, hdr_tpl))
        exit(EXIT_FAILURE);
    if (iy_file && CAT_SegmentIOWriteDeformation(iy_file, out.iy, dims, priors.tmat, hdr_in))
        exit(EXIT_FAILURE);
    if (need_tissue)
    {
        /* grey and white matter of -prob on the template grid */
        const struct
        {
            const char *file;
            int cls; /* 0 GM, 1 WM: the volumes of prob */
            int warp;
        } maps[] = {{mwp1_file, 0, 1}, {mwp2_file, 1, 1}, {rp1_file, 0, 0}, {rp2_file, 1, 0}};
        float *tissue = (float *)malloc(sizeof(float) * n);
        float *map = (float *)malloc(sizeof(float) * nt);
        int m;

        if (!tissue || !map)
        {
            fprintf(stderr, "Error: out of memory.\n");
            exit(EXIT_FAILURE);
        }
        for (m = 0; m < (int)(sizeof(maps) / sizeof(maps[0])); m++)
        {
            if (!maps[m].file)
                continue;
            for (i = 0; i < n; i++)
                tissue[i] = out.prob[maps[m].cls * n + i] / 255.0f;
            if (maps[m].warp ? CAT_SegmentWarp(tissue, dims, mat, out.y, out.jac, priors.tdims,
                                               priors.tmat, map)
                             : CAT_SegmentAffine(tissue, dims, mat, res.uniseg.affine,
                                                 priors.tdims, priors.tmat, map))
            {
                fprintf(stderr, "Error: %s could not be computed.\n", maps[m].file);
                exit(EXIT_FAILURE);
            }
            if (opts.verbose && maps[m].warp)
            {
                double vn = 0.0, vt = 0.0;

                for (i = 0; i < n; i++)
                    vn += tissue[i];
                for (i = 0; i < nt; i++)
                    vt += map[i];
                printf("%s: %.1f ml in the image, %.1f ml modulated\n", maps[m].cls ? "WM" : "GM",
                       vn * vox[0] * vox[1] * vox[2] / 1000.0,
                       vt * tvox[0] * tvox[1] * tvox[2] / 1000.0);
            }
            if (!write_nifti_float(maps[m].file, map, DT_FLOAT32, 1.0, priors.tdims, tvox,
                                   hdr_tpl))
                exit(EXIT_FAILURE);
        }
        free(tissue);
        free(map);
    }
    for (k = 0; k < 3; k++)
        ovox[k] = (opts.vox > 0.0) ? opts.vox : vox[k];
    if (lh_file && res.lh.map &&
        CAT_SegmentIOWriteLattice(lh_file, res.lh.map, res.lh.dims, res.lh.start,
                                             res.lh.step, ovox, hdr_in))
        exit(EXIT_FAILURE);
    if (rh_file && res.rh.map &&
        CAT_SegmentIOWriteLattice(rh_file, res.rh.map, res.rh.dims, res.rh.start,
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

    if (regions_file &&
        CAT_RegionsWriteJson(regions_file, atlases, n_atlas, res.grid.prob, res.grid.iy,
                             (size_t)res.grid.dims[0] * res.grid.dims[1] * res.grid.dims[2],
                             priors.tmat,
                             fabs(CAT_AffineDet(mat) / CAT_AffineDet(res.grid.from_image)) / 1000.0))
        exit(EXIT_FAILURE);

    /* everything else is written by now */
    if ((lh_file || rh_file) && !res.part_done)
    {
        fprintf(stderr, "%s: No two hemispheres on the image: a side holds no tissue or less than "
                        "the atlas has deep nuclei there, or the two are not connected.\n",
                argv[0]);
        exit(EXIT_FAILURE);
    }

    CAT_NetOnnxClose(&net);
    CAT_SegmentResultFree(&res);
    free(src);
    for (k = 0; k < CAT_SHOOT_NTEMPLATES; k++)
    {
        free((void *)priors.templates[k]);
        free((void *)priors.deform_templates[k]);
    }
    free(atlas);
    free(guard);
    free(vessels);
    free(lesions);
    free(mask);
    free(out.label);
    free(out.prob);
    free(out.corrected);
    free(out.las);
    free(out.wmh);
    free(out.y);
    free(out.iy);
    free(out.jac);
    nifti_image_free(hdr_in);
    nifti_image_free(hdr_tpl);
    return EXIT_SUCCESS;
}
