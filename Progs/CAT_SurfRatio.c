/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#include <bicpl.h>

#include "CAT_Surf.h"
#include "CAT_SurfaceIO.h"
#include "CAT_ArgvCheck.h"
#include <ParseArgv.h>

/* argument defaults */
int  normalize = 1;      /* normalize surface ratio */

/* the argument table */
static ArgvInfo argTable[] = {
  {"-no_normalization", ARGV_INT, (char *) 0, (char *) &normalize,
     "Normalize radius for estimating surface ratio according to surface area\n\
     (1) or not (0). Despite its name the option takes this value: use\n\
     -no_normalization 0 to switch the normalization off."},
  { NULL, ARGV_END, NULL, NULL, NULL }
};

static const char synopsis[] = "[options] surface_file output_values_file [radius]";

static const char description[] = "\
Computes (normalized) surface ratio based on the method of Toro et al. 2008.\n\
In addition to Toros approach the radius is normalized for individual surface\n\
area so that the approach is scaling invariant.\n\
As reference total surface area the template mesh from CAT12 is used with a\n\
surface area of 90000mm^2.\n\
If the radius is < 0 then the radius is automatically estimated so that the\n\
global surface ratio is close to the global gyrification index.\n\
As default a radius of 20mm is used.\n";

static const CAT_Usage usage = { synopsis, description, argTable };

int
main(int argc, char *argv[])
{
    char *object_file, *output_surface_file;
    File_formats format;
    int n_objects;
    object_struct **objects;
    polygons_struct *polygons;
    double *area_values, radius;

    /* Call ParseArgv */
    cat_parse_args(&argc, argv, &usage, 2, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &object_file);
    get_string_argument(NULL, &output_surface_file);

    if (!get_real_argument(20, &radius) && argc > 3)
        cat_usage_error(argv[0], &usage, "radius must be a number, not \"%s\"", argv[3]);

    if (input_graphics_any_format(object_file, &format,
                    &n_objects, &objects) != OK)
        exit(EXIT_FAILURE);

    if (n_objects != 1 || get_object_type(objects[0]) != POLYGONS) {
        printf("File must contain 1 polygons object.\n");
        exit(EXIT_FAILURE);
    }

    polygons = get_polygons_ptr(objects[0]);

    area_values = get_surface_ratio(radius, polygons, normalize);
  
    if (output_values_any_format(output_surface_file, polygons->n_points,
                     area_values, TYPE_DOUBLE) != OK)
        exit(EXIT_FAILURE);

    delete_object_list(n_objects, objects);
    free(area_values);

    return(EXIT_SUCCESS);
}
