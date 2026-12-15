/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry, University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 * Surface Deformation Algorithm with Diffeomorphic Constraints
 */

#include <ParseArgv.h>
#include "CAT_SurfaceIO.h"
#include "CAT_Deform.h"
#include "CAT_NiftiLib.h"
#include "CAT_ArgvCheck.h"

/* Default parameter values */
double w1 = 0.0;  // Internal smoothness force
double w2 = 0.2;   // Gradient alignment force
double w3 = 1.2;   // Balloon force (expansion/contraction)
double isovalue = 0.5;  // Target isosurface value
double sigma = 0.2;
int iterations = 75;    // Number of iterations
int del_intersections = 0;
int verbose = 0;         // Verbose mode

/* Command-line argument table */
static ArgvInfo argTable[] = {
    {"-isovalue", ARGV_FLOAT, (char *) TRUE, (char *) &isovalue,
     "Define isovalue (target intensity)."},
    {"-w1", ARGV_FLOAT, (char *) TRUE, (char *) &w1,
     "Set internal smoothness weight (w1). Encourages local smoothness by\n\
     averaging neighboring vertices."},
    {"-w2", ARGV_FLOAT, (char *) TRUE, (char *) &w2,
     "Set gradient alignment weight (w2). Attracts the surface toward edges\n\
     in the image (gradient force)."},
    {"-w3", ARGV_FLOAT, (char *) TRUE, (char *) &w3,
     "Set balloon force weight (w3). Expands or contracts the surface,\n\
     assisting in volume growth/shrinkage."},
    {"-sigma", ARGV_FLOAT, (char *) TRUE, (char *) &sigma,
     "Define sigma for smoothing the displacement field at each iteration."},
    {"-iter", ARGV_INT, (char *) TRUE, (char *) &iterations,
     "Set number of deformation iterations."},
    {"-remove_intersect", ARGV_CONSTANT, (char *) TRUE, (char *) &del_intersections,
     "Remove self-intersections by locally smoothing the intersecting\n\
     regions. The mesh topology is preserved."},
    {"-verbose", ARGV_CONSTANT, (char *) TRUE, (char *) &verbose,
     "Enable verbose output."},
    {NULL, ARGV_END, NULL, NULL, NULL}
};

static const char synopsis[] =
    "[options] <volume.nii> <input_surface.gii> <output_surface.gii>";

static const char description[] = "\
Surface Deformation Tool - Mesh Adaptation Based on Image Intensity\n\
\n\
This program deforms a 3D surface mesh using an image-driven approach.\n\
It balances smoothness, edge attraction, and volume preservation while\n\
ensuring a diffeomorphic transformation (preventing self-intersections).\n\
The latter is ensured by smoothing the displacement field at each iteration.\n\
\n\
Required Arguments:\n\
  <volume.nii>         3D image file (NIfTI format) used for deformation.\n\
  <input_surface.gii>  Input mesh surface file.\n\
  <output_surface.gii> Output deformed mesh surface file.\n\
\n\
Example Usage:\n\
  %s -isovalue 0.6 -w1 0.1 -w2 0.1 -w3 1.0 -iter 150 \\\n\
     brain.nii.gz white_surface.gii white_surface_deformed.gii\n\
\n\
Expected Output:\n\
  - The output surface mesh is deformed according to the image intensities.\n\
  - A valid diffeomorphic transformation is maintained to minimize\n\
    self-intersections.\n";

static const CAT_Usage usage = { synopsis, description, argTable };

int
main(int argc, char *argv[])
{
    char *volume_file = NULL;
    char *input_file = NULL, *output_surface_file = NULL;
    float *input;
    int n_objects;
    File_formats file_format;
    object_struct **object_list;
    polygons_struct *polygons;
    nifti_image *nii_ptr;

    /* get the arguments from the command line */
    cat_parse_args(&argc, argv, &usage, 3, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &volume_file);
    get_string_argument(NULL, &input_file);
    get_string_argument(NULL, &output_surface_file);

    /* read first image to get image parameters */
    nii_ptr = read_nifti_float(volume_file, &input, 0);
    if(nii_ptr == NULL) {
        fprintf(stderr,"Error reading %s.\n", volume_file);
        return(EXIT_FAILURE);
    }

    if (input_graphics_any_format(input_file, &file_format,
              &n_objects, &object_list) == ERROR ||
              n_objects != 1 || object_list[0]->object_type != POLYGONS) {
        fprintf(stderr, "File must contain 1 polygons struct.\n");
        exit(EXIT_FAILURE);
    }

    polygons = get_polygons_ptr(object_list[0]);    

    double weights[3] = {w1, w2, w3};
    surf_deform(polygons, input, nii_ptr, weights, sigma, isovalue, iterations, del_intersections, verbose);
    
    if (output_graphics_any_format(output_surface_file, ASCII_FORMAT,
                     n_objects, object_list, NULL) == ERROR)
        exit(EXIT_FAILURE);

    return(EXIT_SUCCESS);
}
