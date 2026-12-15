/* Rachel Yotter - rachel.yotter@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#include <bicpl.h>
#include <ParseArgv.h>

#include "CAT_Curvature.h"
#include "CAT_Smooth.h"
#include "CAT_Octree.h"
#include "CAT_SurfaceIO.h"
#include "CAT_Patch.h"
#include "CAT_Intersect.h"
#include "CAT_ArgvCheck.h"

static const char synopsis[] = "surface_file output_values_file";

static const char description[] = "\
Find the number of self-intersections and mark the intersecting\n\
triangles in the output_values_file.\n";

static const CAT_Usage usage = { synopsis, description, NULL };

int
main(int argc, char** argv)
{
    char *surface_file, *out_file;
    object_struct **objects;
    polygons_struct *polygons;
    int *n_neighbours, **neighbours;
    int *defects, *polydefects;
    int n_objects, n_intersects, i;
    char str[80];
    progress_struct progress;
    FILE *fp;
    File_formats format;

    cat_parse_args(&argc, argv, &usage, 2, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &surface_file);
    get_string_argument(NULL, &out_file);

    if (input_graphics_any_format(surface_file, &format, &n_objects,
                    &objects) != OK) {
        printf("Error reading input file %s\n", surface_file);
        exit(EXIT_FAILURE);
    }

    if (n_objects != 1 || get_object_type(objects[0]) != POLYGONS) {
        printf("Input file must contain one polygon object.\n");
        exit(EXIT_FAILURE);
    }

    polygons = get_polygons_ptr(objects[0]);

    defects = (int *) malloc(sizeof(int) * polygons->n_points);
    polydefects = (int *) malloc(sizeof(int) * polygons->n_items);
  
    create_polygon_point_neighbours(polygons, TRUE, &n_neighbours,
                    &neighbours, NULL, NULL);

    n_intersects = find_selfintersections(polygons, defects, polydefects, 1);

    printf("All Triangle Intersections:  %d\n", n_intersects);

    /* consolidate intersections */
    n_intersects = join_intersections(polygons, defects, polydefects,
                      n_neighbours, neighbours);
    printf("Self Intersections:  %d\n", n_intersects);

    if (output_values_any_format(out_file, polygons->n_points,
                     defects, TYPE_INTEGER) != OK)
        exit(EXIT_FAILURE);

    free(defects);
    free(polydefects);

    delete_polygon_point_neighbours(polygons, n_neighbours,
                    neighbours, NULL, NULL);

    delete_object_list(n_objects, objects);

    return(EXIT_SUCCESS);
}
