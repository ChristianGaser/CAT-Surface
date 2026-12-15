/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#include <bicpl.h>
#include <ParseArgv.h>

#include "CAT_Surf.h"
#include "CAT_Curvature.h"
#include "CAT_SurfaceIO.h"
#include "CAT_ArgvCheck.h"
  
BOOLEAN use_sqrt = 0;

/* the argument table */
ArgvInfo argTable[] = {
  { "-sqrt", ARGV_CONSTANT, (char *) 1, (char *) &use_sqrt,
  "Obtain sqrt-transformed values to render data more normally distributed." },
  { NULL, ARGV_END, NULL, NULL, NULL }
};

static const char synopsis[] = "[options] surface_file output_values_file";

static const char description[] = "\
Calculate sulcus depth based on the euclidean distance between the central\n\
surface and its convex hull.\n\
\n\
The older form with a sphere between the two, surface_file sphere_file\n\
output_values_file, is still accepted; the sphere is not used.\n";

static const CAT_Usage usage = { synopsis, description, argTable };

int
main(int argc, char *argv[])
{
    char         *object_file, *sphere_file = NULL, *output_surface_file;
    File_formats     format;
    int          n_objects, i;
    object_struct    **objects;
    polygons_struct    *polygons;
    double         *depth_values;

    cat_parse_args(&argc, argv, &usage, 2, 3);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &object_file);
    /* the convex hull needs no sphere, so one given in the older form with
       three arguments is not read */
    if (argc == 4) {
        get_string_argument(NULL, &sphere_file);
        fprintf(stderr, "Warning: the sphere %s is not used and can be"
                " left out.\n", sphere_file);
    }
    get_string_argument(NULL, &output_surface_file);

    if (input_graphics_any_format(object_file, &format,
                    &n_objects, &objects) != OK)
        exit(EXIT_FAILURE);

    polygons = get_polygons_ptr(objects[0]);

    if (n_objects != 1 || get_object_type(objects[0]) != POLYGONS) {
        printf("File must contain 1 polygons object.\n");
        exit(EXIT_FAILURE);
    }

    depth_values = (double *) malloc(sizeof(double) * polygons->n_points);
    if (compute_sulcus_depth(polygons, depth_values) != 0)
        exit(EXIT_FAILURE);
  
    if (use_sqrt) {
        for(i=0; i<polygons->n_points; i++) 
            depth_values[i] = sqrt(depth_values[i]);
    }

    if (output_values_any_format(output_surface_file, polygons->n_points,
                         depth_values, TYPE_DOUBLE) != OK)
        exit(EXIT_FAILURE);
    
    delete_object_list(n_objects, objects);

    return(EXIT_SUCCESS);
}
