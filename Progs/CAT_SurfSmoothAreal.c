/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#include  <bicpl.h>

#include "CAT_Curvature.h"
#include "CAT_Smooth.h"
#include "CAT_Surf.h"
#include "CAT_SurfaceIO.h"
#include "CAT_ArgvCheck.h"

static const char synopsis[] = "surface_file output_surface_file [n_iters]";

static const char description[] = "\
Areal smoothing of a surface, weighted by the local triangle areas, with\n\
n_iters iterations (default 4000). The result is projected onto a sphere\n\
with the surface area of the input surface.\n";

static const CAT_Usage usage = { synopsis, description, NULL };
  
int
main(int argc, char *argv[])
{
    STRING         object_filename, object2_filename, output_filename;
    FILE         *file;
    File_formats     format;
    int          poly, n_objects, n_iters;
    object_struct    **objects;
    polygons_struct    *polygons;
    double         surface_area, *area_values;

    cat_parse_args(&argc, argv, &usage, 2, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &object_filename);
    get_string_argument(NULL, &output_filename);

    if (!get_int_argument(4000, &n_iters) && argc > 3)
        cat_usage_error(argv[0], &usage, "n_iters must be an integer, not \"%s\"", argv[3]);
  
    if(input_graphics_any_format(object_filename, &format, &n_objects, &objects) != OK)
        exit(EXIT_FAILURE);

    if(n_objects != 1 || get_object_type(objects[0]) != POLYGONS) {
        printf("File must contain 1 polygons object.\n");
        exit(EXIT_FAILURE);
    }

    polygons = get_polygons_ptr(objects[0]);

    area_values = (double *)malloc(sizeof(double)*polygons->n_points);
    surface_area = get_area_of_points(polygons, area_values);
    free(area_values);
      
    areal_smoothing(polygons, 1.0, n_iters, 1, NULL, 0);
            
    convert_ellipsoid_to_sphere_with_surface_area(polygons, surface_area);

    compute_polygon_normals(polygons);
    if(output_graphics_any_format(output_filename, format, 1, 
            objects, NULL) != OK)
        exit(EXIT_FAILURE);

    delete_object_list(n_objects, objects);

    return(EXIT_SUCCESS);
}
