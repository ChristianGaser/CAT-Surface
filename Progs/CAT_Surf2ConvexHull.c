/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * most of the code is modified from
 * caret/caret_brain_set/BrainModelSurface.cxx.
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#include <bicpl.h>
#include <float.h>

#include "CAT_Surf.h"
#include "CAT_SurfaceIO.h"
#include "CAT_ConvexHull.h"
#include "CAT_ArgvCheck.h"

static const char synopsis[] = "surface_file sphere_file output_surface_file";

static const char description[] = "\
Extracts a convex hull of the surface.\n";

static const CAT_Usage usage = { synopsis, description, NULL };

int
main(int argc, char *argv[])
{
    char       *input_file, *sphere_file, *output_surface_file;
    int        n_objects, i;
    File_formats   format;
    object_struct  **object_list;
    polygons_struct  *polygons, *sphere, *convex;
  
    cat_parse_args(&argc, argv, &usage, 3, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &input_file);
    get_string_argument(NULL, &sphere_file);
    get_string_argument(NULL, &output_surface_file);

    if (input_graphics_any_format(input_file, &format, &n_objects,
                    &object_list) != OK || n_objects != 1 ||
      get_object_type(object_list[0]) != POLYGONS) {
        fprintf(stderr, "Error reading %s.\n", input_file);
        exit(EXIT_FAILURE);
    }
    polygons = get_polygons_ptr(object_list[0]);
    
    if (input_graphics_any_format(sphere_file, &format, &n_objects,
                    &object_list) != OK || n_objects != 1 ||
      get_object_type(object_list[0]) != POLYGONS) {
        fprintf(stderr, "Error reading %s.\n", sphere_file);
        exit(EXIT_FAILURE);
    }
    sphere = get_polygons_ptr(object_list[0]);

    /* get convex hull */
    object_list = surface_get_convex_hull(polygons, sphere);
    if (object_list == NULL)
        exit(EXIT_FAILURE);
    convex = get_polygons_ptr(object_list[0]);
   
    if(output_graphics_any_format(output_surface_file, format, 1, 
            object_list, NULL) != OK)
        exit(EXIT_FAILURE);
    return(EXIT_SUCCESS);
}
