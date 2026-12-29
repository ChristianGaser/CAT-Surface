/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 */

/* Skull-stripping with the networks of deepbet, as T1Prep does it.  This is a
 * thin CLI wrapper around CAT_BrainNetStrip(), with the networks run by ONNX
 * Runtime (CAT_NetOnnx).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "ParseArgv.h"
#include "CAT_ArgvCheck.h"
#include "CAT_BrainNet.h"
#include "CAT_NetOnnx.h"
#include "CAT_NiftiLib.h"
#include "CAT_SegmentIO.h"

static char *mask_file = NULL;
static char *prob_file = NULL;
static char *model_dir = NULL;
static char *library = NULL;
static double threshold = 0.5;
static int n_threads = 0;

static ArgvInfo argTable[] = {
    {NULL, ARGV_HELP, NULL, NULL, "Outputs (at least one, or <brain>):"},
    {"-mask", ARGV_STRING, (char *)1, (char *)&mask_file,
     "Brain mask: 1 in the brain, 0 elsewhere."},
    {"-prob", ARGV_STRING, (char *)1, (char *)&prob_file,
     "Probability of brain, 0 to 1; 0 outside the box in which the head was found."},

    {NULL, ARGV_HELP, NULL, NULL, "Networks:"},
    {"-models", ARGV_STRING, (char *)1, (char *)&model_dir,
     "Folder of the networks (.onnx). Without it the folder is taken from the "
     "environment variable CAT_MODEL_DIR."},
    {"-onnxruntime", ARGV_STRING, (char *)1, (char *)&library,
     "Shared library of ONNX Runtime, version 1.17 or newer. Without it: the one the "
     "environment variable CAT_ONNXRUNTIME names, else the one in the folder of this "
     "program, else one the system finds."},
    {"-threshold", ARGV_FLOAT, (char *)1, (char *)&threshold,
     "Probability above which a voxel is brain, from 0 to less than 1."},

    {NULL, ARGV_HELP, NULL, NULL, "Other:"},
    {"-threads", ARGV_INT, (char *)1, (char *)&n_threads,
     "Number of threads; 0 or less: the library's default. The result does not depend "
     "on it."},
    {NULL, ARGV_END, NULL, NULL, NULL}};

static const char synopsis[] = "[options] <image> [<brain>]";

static const char description[] = "\
Skull-stripping of a T1-weighted image with the two networks of deepbet, as\n\
T1Prep does it: one network finds the head, the other sees it at 256 x 256 x\n\
256 voxels and gives the probability of brain.  The mask is the largest\n\
component above -threshold, with its holes filled.  <brain> is the image with\n\
everything outside the mask set to 0.  The image may have any orientation and\n\
voxel size.\n\
\n\
T1Prep denoises the image first, with the filter of CAT_VolSanlm:\n\
\n\
    CAT_VolSanlm sub.nii nsub.nii\n\
    %s -models data/networks_onnx -mask mask.nii \\\n\
        nsub.nii brain.nii\n\
\n\
The networks are run by ONNX Runtime (https://onnxruntime.ai), which is not\n\
part of CAT.  The script CAT_DownloadTemplates gets both; it prints the file\n\
for -onnxruntime:\n\
\n\
    CAT_DownloadTemplates --data-dir data networks_onnx onnxruntime\n";

static const CAT_Usage usage = {synopsis, description, argTable};

int main(int argc, char *argv[])
{
    static const char *const why[] = {
        "", "the header of the image has no usable orientation", "out of memory",
        "a network could not be run", "no brain was found in the image"};
    const char *brain_file, *outputs[3];
    nifti_image *hdr = NULL;
    unsigned char *mask;
    CAT_NetOnnx *onnx;
    CAT_Net net;
    float *img, *out, *prob = NULL;
    double mat[16], vox[3];
    int dims[3], nvol = 1, ret, k;
    size_t n, i;

    cat_parse_args(&argc, argv, &usage, 1, 2);
    brain_file = (argc > 2) ? argv[2] : NULL;
    if (!brain_file && !mask_file && !prob_file)
        cat_usage_error(argv[0], &usage, "at least one output is required (<brain>, -mask or -prob)");
    if (!(threshold >= 0.0 && threshold < 1.0))
        cat_usage_error(argv[0], &usage, "-threshold must be at least 0 and less than 1");
    if (!model_dir)
        model_dir = getenv("CAT_MODEL_DIR");
    if (!model_dir || !*model_dir)
        cat_usage_error(argv[0], &usage, "-models is required (or the variable CAT_MODEL_DIR)");
    outputs[0] = brain_file;
    outputs[1] = mask_file;
    outputs[2] = prob_file;
    for (k = 0; k < 3; k++)
        if (outputs[k] && CAT_SegmentIOCheckOutput(outputs[k], 1))
            exit(EXIT_FAILURE);

    img = CAT_SegmentIORead(argv[1], dims, &nvol, &hdr);
    if (!img)
        exit(EXIT_FAILURE);
    if (nvol > 1)
        fprintf(stderr, "Note: %s holds %d volumes; the first one is used.\n", argv[1], nvol);
    CAT_SegmentIOMatrix(hdr, mat);
    (void)CAT_SegmentIOVoxelSize(hdr, vox);
    n = (size_t)dims[0] * dims[1] * dims[2];
    mask = (unsigned char *)malloc(n);
    out = (float *)malloc(sizeof(float) * n);
    if (prob_file)
        prob = (float *)malloc(sizeof(float) * n);
    if (!mask || !out || (prob_file && !prob))
    {
        fprintf(stderr, "Error: out of memory.\n");
        exit(EXIT_FAILURE);
    }

    onnx = CAT_NetOnnxOpen(library, model_dir, n_threads, &net);
    if (!onnx)
        exit(EXIT_FAILURE);
    ret = CAT_BrainNetStrip(img, dims, mat, threshold, &net, mask, prob);
    CAT_NetOnnxClose(onnx);
    if (ret)
    {
        fprintf(stderr, "%s: The skull-strip failed: %s.\n", argv[0], why[ret]);
        exit(EXIT_FAILURE);
    }

    for (i = 0; i < n; i++)
        out[i] = mask[i] ? img[i] : 0.0f;
    if (brain_file && !write_nifti_float(brain_file, out, DT_FLOAT32, 1.0, dims, vox, hdr))
        exit(EXIT_FAILURE);
    CAT_SegmentIODerivedHeader(hdr); /* the display range of the image is not theirs */
    for (i = 0; i < n; i++)
        out[i] = mask[i];
    if (mask_file && !write_nifti_float(mask_file, out, DT_UINT8, 1.0, dims, vox, hdr))
        exit(EXIT_FAILURE);
    if (prob_file && !write_nifti_float(prob_file, prob, DT_FLOAT32, 1.0, dims, vox, hdr))
        exit(EXIT_FAILURE);

    nifti_image_free(hdr);
    free(img);
    free(out);
    free(prob);
    free(mask);
    return EXIT_SUCCESS;
}
