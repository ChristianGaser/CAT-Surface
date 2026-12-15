/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 */

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#if !defined(_WIN32) && !defined(_WIN64)
#include <libgen.h>
#endif

#include "ParseArgv.h"
#include "CAT_NiftiLib.h"
#include "CAT_Nlm.h"
#include "CAT_ArgvCheck.h"

/* h of -classic without -h: what the program used before */
#define H_DEFAULT 0.05

double strength = 0.5;   /* replaced by the library defaults in main() */
double noise = 0.0;
double nsr_floor = 0.015;
double clip = 0.01;
double h_ornlm = -1.0;
double sigma_ornlm = -1.0;
char *nan_string = NULL;
char *sigma_map_file = NULL;
int classic = 0;
int absolute = 0;
int verbose = 0;

static ArgvInfo argTable[] = {
    {"-strength", ARGV_FLOAT, (char *) 1, (char *) &strength,
         "Filter strength relative to the noise estimated from the image: h = 2 * strength * NSR (0.5: h equals the noise SD, 0: estimate only)."},

    {"-noise", ARGV_FLOAT, (char *) 1, (char *) &noise,
         "Noise-to-signal ratio (noise SD / intensity of the dominant tissue) to use instead of the estimate, e.g. that of the original image if the input was filtered before (0: estimate it)."},

    {"-nsr-floor", ARGV_FLOAT, (char *) 1, (char *) &nsr_floor,
         "Noise (NSR) the result keeps; an image at or below it is not changed."},

    {"-clip", ARGV_FLOAT, (char *) 1, (char *) &clip,
         "Limit the output to the percentiles <clip> and 100 - <clip> of the input, which removes single extreme values (0: no limit). Applied also when the image is not filtered."},

    {"-verbose", ARGV_CONSTANT, (char *) 1, (char *) &verbose,
         "Print the noise estimate and the parameters in use."},

    {NULL, ARGV_HELP, NULL, NULL,
         "Fixed strength instead of the noise-adaptive one:"},

    {"-h", ARGV_FLOAT, (char *) 1, (char *) &h_ornlm,
         "Fixed smoothing parameter as a fraction of the image maximum, instead of the noise-adaptive one (negative: not used)."},

    {"-sigma", ARGV_FLOAT, (char *) 1, (char *) &sigma_ornlm,
         "With -h: noise SD for the Rician correction, in the units of h (negative: none, or the value of h with -classic). A sigma above the noise SD darkens the image."},

    {"-sigma-map", ARGV_STRING, (char *) 1, (char *) &sigma_map_file,
         "With -h: image of the noise SD per voxel instead of one value, on the grid of the input."},

    {"-absolute", ARGV_CONSTANT, (char *) 1, (char *) &absolute,
         "With -h: h, sigma and the sigma map are in the intensity units of the image instead of fractions of its maximum."},

    {"-nan", ARGV_STRING, (char *) 1, (char *) &nan_string,
         "With -h: value for voxels that are NaN when the filter sees them (a number or nan); the NaN of a file are read as 0, so it has no effect on them."},

    {"-classic", ARGV_CONSTANT, (char *) 1, (char *) &classic,
         "The estimator of earlier versions with a fixed h: its weights underflow at small h and low intensities become 0. Its h defaults to 0.05 and its sigma to h, which is what the program did before."},

     {NULL, ARGV_END, NULL, NULL, NULL}
};

static const char synopsis[] = "[options] <input.nii> [<output_denoised.nii>]";

static const char description[] = "\
This program applies a 3D Optimized Blockwise Non-Local Means (ORNLM) filter to\n\
reduce noise in medical images, particularly MRI scans, and removes the Rician\n\
bias of the averaged intensities.\n\
\n\
By default the strength follows the noise of the image, as in the CAT-SPM\n\
segmentation of CAT12: the image is normalised by the local intensity of its\n\
homogeneous tissues, the noise SD is estimated in the dominant one (white\n\
matter), and the filter runs with h = 2 * strength * NSR. Zeros are treated as\n\
missing and stay zero. NaN and Inf of a file are read as 0 (the NIfTI reader\n\
replaces them), so they come back as 0 in every mode.\n\
\n\
Examples:\n\
    %s input.nii output_denoised.nii\n\
    %s -h 0.05 -sigma 0.02 input.nii output_denoised.nii\n";

static const CAT_Usage usage = { synopsis, description, argTable };

/* Main program */

int main(int argc, char *argv[])
{
    char *infile, outfile[1024];
    int dims[3];
    float *input, *sigma_map = NULL;
    double voxelsize[3], nan_value = 0.0;
    nifti_image *nii_ptr, *map_ptr;
    CAT_OrnlmAdaptiveOptions defaults;
    int fixed, rc;

    /* the defaults of the adaptive filter are the library's */
    CAT_OrnlmAdaptiveOptionsInit(&defaults);
    strength = defaults.strength;
    nsr_floor = defaults.nsr_floor;
    clip = defaults.clip;

    /* an input and at most one output: a third name is a mistake */
    cat_parse_args(&argc, argv, &usage, 1, 2);

    /* ParseArgv() takes nan and inf for a number, and the library would
       read most of them as "not given" */
    if (!isfinite(strength) || strength < 0.0)
        cat_usage_error(argv[0], &usage, "-strength must be a number >= 0.");
    if (!isfinite(noise) || noise < 0.0)
        cat_usage_error(argv[0], &usage, "-noise must be a noise-to-signal ratio > 0 (0: estimate it).");
    if (!isfinite(nsr_floor) || nsr_floor < 0.0)
        cat_usage_error(argv[0], &usage, "-nsr-floor must be a number >= 0.");
    if (!isfinite(clip) || clip < 0.0 || clip >= 50.0)
        cat_usage_error(argv[0], &usage, "-clip must be a percentile from 0 (no limit) to below 50.");
    if (!isfinite(h_ornlm) || h_ornlm == 0.0)
        cat_usage_error(argv[0], &usage, "-h must be a number > 0.");
    if (!isfinite(sigma_ornlm))
        cat_usage_error(argv[0], &usage, "-sigma must be a number.");

    infile  = argv[1];

    /* if not defined use original name as basename for output */
    if (strlen(infile) > sizeof(outfile) - 16 || (argc == 3 && strlen(argv[2]) >= sizeof(outfile)))
        cat_usage_error(argv[0], &usage, "File name too long.");
    if(argc == 3)
        (void) sprintf(outfile, "%s", argv[2]);
    else {
        #if !defined(_WIN32) && !defined(_WIN64)
            /* dirname() and basename() may change the string they are given
               (glibc's dirname() cuts it at the last slash), and infile is
               still to be read */
            char dir[1024], base[1024];

            (void) strcpy(dir, infile);
            (void) strcpy(base, infile);
            (void) sprintf(outfile, "%s/ornlm_%s", dirname(dir), basename(base));
        #else
            cat_usage_error(argv[0], &usage, "<output_denoised.nii> is required on this platform");
        #endif
    }

    /* any option of the fixed mode selects it */
    fixed = (h_ornlm >= 0.0) || classic || absolute || (sigma_ornlm >= 0.0) ||
            (sigma_map_file != NULL) || (nan_string != NULL);
    if (fixed && h_ornlm < 0.0) {
        if (!classic)
            cat_usage_error(argv[0], &usage, "Options -sigma, -sigma-map, -absolute and -nan need -h.");
        h_ornlm = H_DEFAULT;
    }
    if (nan_string) {
        char *end;

        nan_value = strtod(nan_string, &end);
        if (end == nan_string || *end != '\0')
            cat_usage_error(argv[0], &usage, "-nan needs a number or nan, not \"%s\".", nan_string);
    }

    /* read first image to get image parameters */
    nii_ptr = read_nifti_float(infile, &input, 0);
    if (nii_ptr == NULL) {
        fprintf(stderr,"Error reading %s.\n", infile);
        return(EXIT_FAILURE);
    }

    voxelsize[0] = nii_ptr->dx;
    voxelsize[1] = nii_ptr->dy;
    voxelsize[2] = nii_ptr->dz;
    dims[0] = nii_ptr->nx;
    dims[1] = nii_ptr->ny;
    dims[2] = nii_ptr->nz;

    if (fixed) {
        CAT_OrnlmOptions opt;
        int v = 3, f = 1;

        CAT_OrnlmOptionsInit(&opt);
        opt.classic = classic;
        opt.normalize = !absolute;
        /* without -sigma there is no Rician correction (the default of the
           library); the classic estimator keeps its sigma = h */
        if (sigma_ornlm >= 0.0)
            opt.sigma = (float)sigma_ornlm;
        else if (classic)
            opt.sigma = -1.0f;
        if (nan_string) {
            opt.replace_nan = 1;
            opt.nan_value = (float)nan_value;
        }

        if (sigma_map_file) {
            map_ptr = read_nifti_float(sigma_map_file, &sigma_map, 0);
            if (map_ptr == NULL) {
                fprintf(stderr,"Error reading %s.\n", sigma_map_file);
                return(EXIT_FAILURE);
            }
            if (map_ptr->nx != dims[0] || map_ptr->ny != dims[1] || map_ptr->nz != dims[2]) {
                fprintf(stderr,"%s does not have the dimensions of %s.\n", sigma_map_file, infile);
                return(EXIT_FAILURE);
            }
            opt.sigma_map = sigma_map;
        }

        if (verbose)
            fprintf(stdout, "ORNLM (%s): h = %g, sigma = %s%s\n", classic ? "classic" : "fixed h",
                    h_ornlm, sigma_map_file ? "map" : (sigma_ornlm >= 0.0 ? "given" : (classic ? "h" : "none")),
                    absolute ? ", image units" : ", fractions of the image maximum");

        rc = CAT_Ornlm(input, dims, v, f, (float)h_ornlm, &opt);
        if (rc) {
            fprintf(stderr,"Error filtering %s.\n", infile);
            return(EXIT_FAILURE);
        }
    } else {
        CAT_OrnlmAdaptiveOptions opt;
        CAT_OrnlmNoise est;

        CAT_OrnlmAdaptiveOptionsInit(&opt);
        opt.strength = strength;
        opt.noise = noise;
        opt.nsr_floor = nsr_floor;
        opt.clip = clip;

        /* the smallest step of an integer image is its scaling slope */
        switch (nii_ptr->datatype) {
        case DT_UINT8: case DT_INT8: case DT_UINT16: case DT_INT16:
        case DT_UINT32: case DT_INT32: case DT_UINT64: case DT_INT64:
            opt.zero_step = fabs((double)nii_ptr->scl_slope);
            if (opt.zero_step == 0.0) opt.zero_step = 1.0;
            break;
        default:
            break;
        }

        rc = CAT_OrnlmAdaptive(input, dims, voxelsize, &opt, &est);
        if (rc == 1) {
            fprintf(stderr,"Error filtering %s.\n", infile);
            return(EXIT_FAILURE);
        }
        if (rc == 2)
            fprintf(stderr, "Warning: noise estimation failed (no homogeneous tissue), %s is not filtered.\n", infile);
        else if (verbose)
            fprintf(stdout, "ORNLM (noise-adaptive): NSR = %.4f (noise SD %g, tissue %g, %d voxels), SNR = %.1f, h = %.4f, weight = %.3f\n",
                    est.nsr, est.sigma, est.tissue, est.nvox, 1.0 / (est.nsr > DBL_EPSILON ? est.nsr : DBL_EPSILON), est.h, est.blend);
    }

    if (!write_nifti_float( outfile, input, DT_FLOAT32, 1.0, dims, voxelsize, nii_ptr))
        exit(EXIT_FAILURE);

    free(input);
    if (sigma_map) free(sigma_map);

    return(EXIT_SUCCESS);
}
