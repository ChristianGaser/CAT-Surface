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

static const char synopsis[] = "freesurfer_curv_file output_txt_file";

static const char description[] = "\
Writes the values of a FreeSurfer curvature file to a text file, one value\n\
per line.\n";

static const CAT_Usage usage = { synopsis, description, NULL };

int
main(int argc, char *argv[])
{
    char         *input_file, *output_surface_file;
    File_formats     format;
    FILE         *fp;
    int          n_values, i;
    double           *values;

    cat_parse_args(&argc, argv, &usage, 2, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &input_file);
    get_string_argument(NULL, &output_surface_file);

    if (input_freesurfer_curv( input_file, &n_values, &values) != OK) {
        printf("Error while reading %s.\n", input_file);
        exit(EXIT_FAILURE);
    }

    fp = SAFE_FOPEN(output_surface_file, "w");

    for (i = 0; i < n_values; i++) {
        if ((fprintf(fp, " %g", values[i] ) <= 0) ||
          (fprintf(fp, "\n" ) <= 0))
            break;
    }

    fclose(fp);    
    return(EXIT_SUCCESS);
}
