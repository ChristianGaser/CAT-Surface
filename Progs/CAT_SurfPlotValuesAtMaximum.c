/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#include <math.h>
#include <bicpl.h>

#include "CAT_SurfaceIO.h"
#include "CAT_SafeAlloc.h"
#include "CAT_ArgvCheck.h"

static const char synopsis[] = "values_ref.txt output_values.txt values1.txt [values2.txt .. valuesn.txt]";

static const char description[] = "Plot values at maximum of reference for each file.\n";

static const CAT_Usage usage = { synopsis, description, NULL };

int
main(int argc, char *argv[])
{
    char         *values_file, *input_file, *output_surface_file;
    FILE         *outfp;
    int          n_files, n_values, i, max_index;
    double           *values, max_value;

    cat_parse_args(&argc, argv, &usage, 3, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &values_file);
    get_string_argument(NULL, &output_surface_file);

    if (input_values_any_format(values_file, &n_values, &values) != OK) {
        fprintf(stderr, "Cannot read values in %s.\n", values_file);
        exit(EXIT_FAILURE);
    }

    n_files = argc - 3;
    
    /* find the index of the maximum; values that are not a number never
       compare greater, so they are skipped */
    max_index = -1;
    max_value = 0.0;
    for (i = 0; i < n_values; i++) {
        if (max_index < 0 ? !isnan(values[i]) : values[i] > max_value) {
            max_value = values[i];
            max_index = i;
        }
    }
    free(values);
    if (max_index < 0) {
        fprintf(stderr, "%s holds no value that is a number.\n", values_file);
        exit(EXIT_FAILURE);
    }
  
    fprintf(stderr, "Maximum value of %3.2f found at line %d.\n",
        max_value, max_index);
  
    outfp = SAFE_FOPEN(output_surface_file, "w");

    for (i = 0; i < n_files; i++) {
        get_string_argument(NULL, &input_file);
        if (input_values_any_format(input_file, &n_values, &values) != OK) {
            fprintf(stderr, "Cannot read values in %s.\n", input_file);
            exit(EXIT_FAILURE);
        }
        if (n_values <= max_index) {
            fprintf(stderr, "%s has %d values, too few for the maximum at"
                    " line %d.\n", input_file, n_values, max_index);
            exit(EXIT_FAILURE);
        }
        if ((fprintf(outfp, " %g", values[max_index] ) <= 0) ||
            (fprintf(outfp, "\n" ) <= 0))
            exit(EXIT_FAILURE);
        free(values);
    }

    fclose(outfp);
    return(EXIT_SUCCESS);
}
