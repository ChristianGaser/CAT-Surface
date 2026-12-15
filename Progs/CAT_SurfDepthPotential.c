/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 *   References:
 *
 *  M. Boucher, S. Whitesides, and A. Evans, "Depth potential function for 
 *    folding pattern representation, registration and analysis", Medical
 *    Image Analysis, Volume 13, Issue 2, pp 203-214, April 2009.
 *
 */

#include <bicpl.h>

#include "CAT_Smooth.h"
#include "CAT_Surf.h"
#include "CAT_DepthPotential.h"
#include "CAT_SurfaceIO.h"
#include "CAT_ArgvCheck.h"

static const char synopsis[] = "surface_file output_values_file [alpha]";

static const char description[] = "\
Computes the depth potential of a surface (Boucher et al., Medical Image\n\
Analysis 13(2):203-214, 2009) and writes it to output_values_file. alpha is\n\
the regularization weight of the Laplacian system and defaults to 0.0015.\n";

static const CAT_Usage usage = { synopsis, description, NULL };
  
int
main(int argc, char *argv[])
{
    char *object_file, *output_surface_file;
    File_formats format;
    int poly, n_objects;
    object_struct **objects;
    polygons_struct *polygons;
    double *measure, alpha;

    cat_parse_args(&argc, argv, &usage, 2, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &object_file);
    get_string_argument(NULL, &output_surface_file);
    if (!get_real_argument(0.0015, &alpha) && argc > 3)
        cat_usage_error(argv[0], &usage, "alpha must be a number, not \"%s\"", argv[3]);

    if (input_graphics_any_format(object_file, &format,
                    &n_objects, &objects) != OK) {
        fprintf(stderr, "Error reading %s.\n", object_file);
        exit(EXIT_FAILURE);
    }

    if (n_objects != 1 || get_object_type(objects[0]) != POLYGONS) {
        printf("File must contain 1 polygons object.\n");
        exit(EXIT_FAILURE);
    }

    polygons = get_polygons_ptr(objects[0]);

    measure = compute_depth_potential( polygons, alpha); 
  
    if (output_values_any_format(output_surface_file, polygons->n_points, measure,
                     TYPE_DOUBLE) != OK)
        exit(EXIT_FAILURE);
    
    free(measure);
    delete_object_list(n_objects, objects);

    return(EXIT_SUCCESS);
}
