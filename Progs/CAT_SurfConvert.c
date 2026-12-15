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
#include "CAT_ArgvCheck.h"

static const char synopsis[] = "input.ext output.ext";

static const char description[] = "\
The surface format will be recognized by the file extension:\n\
   .gii - gifti object\n\
   .obj - BIC object\n\
   .off - Geomview OOGL\n\
or otherwise Freesurfer\n";

static const CAT_Usage usage = { synopsis, description, NULL };

int
main(int argc, char *argv[])
{
    char         *input_file, *output_surface_file;
    File_formats     format;
    int          status, n_objects;
    object_struct    **objects;
    polygons_struct    *polygons;
    signed char      *done_flags;

    cat_parse_args(&argc, argv, &usage, 2, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &input_file);
    get_string_argument(NULL, &output_surface_file);

    if (input_graphics_any_format(input_file, &format,
                    &n_objects, &objects) != OK)
        exit(EXIT_FAILURE);

    if (n_objects != 1 || get_object_type(objects[0]) != POLYGONS) {
        printf("File must contain 1 polygons object.\n");
        exit(EXIT_FAILURE);
    }

    if (output_graphics_any_format(output_surface_file, format,
                     n_objects, objects, NULL) != OK)
        exit(EXIT_FAILURE);

    delete_object_list(n_objects, objects);

    return(EXIT_SUCCESS);
}
