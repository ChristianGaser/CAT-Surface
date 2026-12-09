/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#include <float.h>
#include <stdlib.h>

#if !defined(_WIN32) && !defined(_WIN64)
#include <libgen.h>
#include <string.h>
#endif

#include "ParseArgv.h"
#include "CAT_NiftiLib.h"
#include "CAT_Vol.h"
#include "CAT_ArgvCheck.h"

double fwhm = 8.0;
int use_mask = 0;
int verbose = 0;

static
ArgvInfo argTable[] = {
    {"-fwhm", ARGV_FLOAT, (char *) 1, (char *) &fwhm, 
             "FWHM in mm."},
    {"-mask", ARGV_CONSTANT, (char *) 1, (char *) &use_mask,
             "Use masked smoothing (default no masking)."},
    {"-v", ARGV_CONSTANT, (char *) 1, (char *) &verbose,
             "Be verbose."},
     {NULL, ARGV_END, NULL, NULL, NULL}
};


static void usage(char *executable)
{
    char *usage_str = "\n\
Usage: %s [options] <in.nii> [<out.nii>]\n\
\n\
    Smooth a volume with an isotropic Gaussian of -fwhm mm.  The output is\n\
    written next to the input with an s<fwhm> prefix when no output name is\n\
    given.\n\
\n\
    Every option is listed with its default under 'Command-specific options'\n\
    above.\n\
\n\
Examples:\n\
    %s -fwhm 8 in.nii out.nii\n\
    %s -fwhm 4 -mask in.nii\n\n";

    fprintf(stderr, usage_str, executable, executable, executable);
}

/* Main program */
int
main(int argc, char *argv[])
{
    char *infile, outfile[1024];
    int i, dims[3];
    float *input;
    double voxelsize[3], s[3];
    nifti_image *nii_ptr;

    /* Get arguments */
#if !defined(_WIN32) && !defined(_WIN64)
    if (ParseArgv(&argc, argv, argTable, 0) ||(argc < 2)) {
#else
    if (ParseArgv(&argc, argv, argTable, 0) ||(argc < 3)) {
#endif
        usage(argv[0]);
        (void) fprintf(stderr, "     %s -help\n\n", argv[0]);
        exit(EXIT_FAILURE);
    }

    /* a leftover that looks like an option is a typo or a removed flag;
       ParseArgv() keeps it, so it would be read as a file name below */
    if (cat_check_unknown_options(argc, argv, argv[0])) {
        usage(argv[0]);
        (void) fprintf(stderr, "     %s -help\n\n", argv[0]);
        exit(EXIT_FAILURE);
    }

    infile = argv[1];
    
    if (verbose)
        fprintf(stdout,"Filtering %s with FWHM of %gmm.\n", infile, fwhm);
    
    /* read first image to get image parameters */
    nii_ptr = read_nifti_float(infile, &input, 0);
    if (nii_ptr == NULL) {
        fprintf(stderr,"Error reading %s.\n", infile);
        return(EXIT_FAILURE);
    }

    /* only allow isotropic filtering */
    for (i=0; i<3; i++) s[i] = fwhm;
    
    voxelsize[0] = nii_ptr->dx;
    voxelsize[1] = nii_ptr->dy;
    voxelsize[2] = nii_ptr->dz;
    dims[0] = nii_ptr->nx;
    dims[1] = nii_ptr->ny;
    dims[2] = nii_ptr->nz;
    
    smooth3(input, dims, voxelsize, s, use_mask, DT_FLOAT32);
    
    /* if not defined use original name as basename for output */
    if (argc == 3)
            (void) sprintf(outfile, "%s", argv[2]); 
    else {
        #if !defined(_WIN32) && !defined(_WIN64)
            {
                /* dirname() and basename() may change the string they are given
                   (glibc's dirname() cuts it at the last slash), and infile is
                   still to be read: they get copies */
                char *dir = strdup(infile), *base = strdup(infile);
                if (!dir || !base) {
                    fprintf(stderr, "Memory allocation error.\n");
                    exit(EXIT_FAILURE);
                }
                (void) sprintf(outfile, "%s/s%g%s", dirname(dir), fwhm, basename(base));
                free(dir);
                free(base);
            }
        #endif
    }

    /* write data using same data type and rescale */
    if (!write_nifti_float(outfile, input, nii_ptr->datatype, 0.0, dims, voxelsize, nii_ptr)) 
        exit(EXIT_FAILURE);

    return(EXIT_SUCCESS);

}
