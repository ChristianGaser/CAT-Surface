/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#include <bicpl.h>

#include "CAT_SurfaceIO.h"
#include "CAT_SafeAlloc.h"
#include "CAT_ArgvCheck.h"

static const char synopsis[] = "surface_file x y z values1.txt [values2.txt .. valuesn.txt]";

static const char description[] = "\
Plot values at coordinate x y z for each file. The object file is used to\n\
link the coordinates at the surface model to the values.\n";

static const CAT_Usage usage = { synopsis, description, NULL };

int
main(int argc, char *argv[])
{
    char *object_file, *input_file;
    FILE *infp;
    File_formats format;
    int poly, n_objects, pidx, min_index, n_files;
    int i, j;
    object_struct **objects;
    polygons_struct *polygons;
    double x, y, z;
    double dist, min_dist, value;
    Point point;
    char line[256];

    cat_parse_args(&argc, argv, &usage, 4, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &object_file);
    if (!get_real_argument(0.0, &x))
        cat_usage_error(argv[0], &usage, "x must be a number, not \"%s\"", argv[2]);
    if (!get_real_argument(0.0, &y))
        cat_usage_error(argv[0], &usage, "y must be a number, not \"%s\"", argv[3]);
    if (!get_real_argument(0.0, &z))
        cat_usage_error(argv[0], &usage, "z must be a number, not \"%s\"", argv[4]);

    if (input_graphics_any_format(object_file, &format,
                    &n_objects, &objects ) != OK)
        exit(EXIT_FAILURE);

    n_files = argc - 5;
    
    if (n_objects != 1 || get_object_type(objects[0]) != POLYGONS) {
        printf("File must contain 1 polygons object.\n");
        exit(EXIT_FAILURE);
    }

    fill_Point(point, x, y, z);
  
    polygons = get_polygons_ptr(objects[0]);
  
    min_dist = 1e15;
    for (pidx = 0; pidx <  polygons->n_points; pidx++) {
        dist = distance_between_points(&polygons->points[pidx], &point);
        if (dist < min_dist) {
            min_dist = dist;
            min_index = pidx;
        }
    }

    printf("Closest distance of %3.2f found at index %d\n",
         min_dist, min_index);
  
    for (i = 0; i < n_files; i++) {
        get_string_argument(NULL, &input_file);
        infp = SAFE_FOPEN(input_file, "r");
        for (j = 0; j <  min_index+1; j++)
            fgets(line, 256, infp);
        printf("%s",line);
        fclose(infp);
    }

    delete_object_list(n_objects, objects);
    return(EXIT_SUCCESS);
}
