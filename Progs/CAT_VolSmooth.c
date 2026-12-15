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
             "Use masked smoothing."},
    {"-v", ARGV_CONSTANT, (char *) 1, (char *) &verbose,
             "Be verbose."},
     {NULL, ARGV_END, NULL, NULL, NULL}
};


static const char synopsis[] = "[options] <in.nii> [<out.nii>]";

static const char description[] = "\
Smooth a volume with an isotropic Gaussian of -fwhm mm.  The output is\n\
written next to the input with an s<fwhm> prefix when no output name is\n\
given.\n\
\n\
Examples:\n\
    %s -fwhm 8 in.nii out.nii\n\
    %s -fwhm 4 -mask in.nii\n";

static const CAT_Usage usage = { synopsis, description, argTable };

/* Main program */
int
main(int argc, char *argv[])
{
    char *infile, outfile[1024];
    int i, dims[3];
    float *input;
    double voxelsize[3], s[3];
    nifti_image *nii_ptr;

    /* Get arguments: the output name can only be derived from the input
       where dirname() and basename() exist, elsewhere it is required.
       Positional arguments after the output are ignored. */
#if !defined(_WIN32) && !defined(_WIN64)
    cat_parse_args(&argc, argv, &usage, 1, -1);
#else
    cat_parse_args(&argc, argv, &usage, 2, -1);
#endif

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
        #else
            cat_usage_error(argv[0], &usage, "give exactly <in.nii> and <out.nii> on this platform");
        #endif
    }

    /* write data using same data type and rescale */
    if (!write_nifti_float(outfile, input, nii_ptr->datatype, 0.0, dims, voxelsize, nii_ptr)) 
        exit(EXIT_FAILURE);

    return(EXIT_SUCCESS);

}
