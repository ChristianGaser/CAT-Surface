/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#include <bicpl.h>

#include "CAT_Smooth.h"
#include "CAT_Surf.h"
#include "CAT_SurfaceIO.h"
#include "CAT_Curvature.h"
#include "CAT_ArgvCheck.h"

static const char synopsis[] = "surface_file output_values_file";

static const char description[] = "\
Computes the convexity of a surface at every vertex, the mean position of its\n\
neighbours relative to the vertex projected onto the vertex normal, and writes\n\
it to output_values_file. For a surface with outward normals, as CAT writes\n\
them, it is negative on gyral crowns (convex) and positive in sulcal fundi\n\
(concave).\n";

static const CAT_Usage usage = { synopsis, description, NULL };
  
int
main(int argc, char *argv[])
{
    char         *object_file, *output_surface_file;
    File_formats     format;
    int          poly, n_objects, **neighbours, *n_neighbours;
    object_struct    **objects;
    polygons_struct    *polygons;
    double         *convexity;

    cat_parse_args(&argc, argv, &usage, 2, 2);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &object_file);
    get_string_argument(NULL, &output_surface_file);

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

    create_polygon_point_neighbours(polygons, TRUE, &n_neighbours,
                    &neighbours, NULL, NULL);

    ALLOC(convexity, polygons->n_points);
    compute_convexity(polygons, n_neighbours, neighbours, convexity);
  
    if (output_values_any_format(output_surface_file, polygons->n_points, convexity,
                     TYPE_DOUBLE) != OK)
        exit(EXIT_FAILURE);
    
    delete_polygon_point_neighbours(polygons, n_neighbours,
                    neighbours, NULL, NULL);
    delete_object_list(n_objects, objects);

    return(EXIT_SUCCESS);
}
