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

#include "CAT_SurfaceIO.h"
#include "CAT_Math.h"
#include "CAT_CorrectThicknessFolding.h"
#include "CAT_ArgvCheck.h"

double max_dist = 6.0; /* maximal thickness */
double slope = 0.0;    /* thickness-dependent correction slope */

/* the argument table */
static ArgvInfo argTable[] = {
    {"-max", ARGV_FLOAT, (char *)TRUE, (char *)&max_dist, "Define maximum thickness, where all values exceeding that will be cut."},
    {"-slope", ARGV_FLOAT, (char *)TRUE, (char *)&slope, "Thickness-based weighting strength: larger thickness values are corrected more strongly. Applied only for positive mean curvature (convex, i.e. gyral, cortex). 0 disables weighting."},
    {NULL, ARGV_END, NULL, NULL, NULL}};

static const char synopsis[] = "[options] surface_file thickness_file output_thickness_file";

static const char description[] = "\
This program corrects cortical thickness that is influenced by folding using\n\
the ideas from that paper:\n\
Nagehan Demirci, Timothy S. Coalson, Maria A. Holland, David C. Van Essen,\n\
Matthew F. Glasser\n\
Compensating Cortical Thickness for Cortical Folding-Related Variation\n\
https://doi.org/10.1101/2025.05.03.651968.\n\
Thickness is regressed on the shape index of the surface (linear and squared,\n\
smoothed with 3 mm FWHM), and the fitted part is removed from convex, i.e.\n\
gyral, cortex. The unbounded curvature measures of the paper are not used,\n\
because a few degenerate vertices would determine their fit.\n";

static const CAT_Usage usage = { synopsis, description, argTable };

int main(int argc, char *argv[])
{
    double *thickness;
    int n_objects, n_vals;
    char *surface_file, *output_thickness_file, *thickness_file;
    File_formats format;
    object_struct **objects;
    polygons_struct *polygons;

    cat_parse_args(&argc, argv, &usage, 3, 3);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &surface_file);
    get_string_argument(NULL, &thickness_file);
    get_string_argument(NULL, &output_thickness_file);

    if (input_graphics_any_format(surface_file, &format, &n_objects,
                                  &objects) != OK)
        exit(EXIT_FAILURE);

    if (input_values_any_format(thickness_file, &n_vals, &thickness) != OK)
        exit(EXIT_FAILURE);

    polygons = get_polygons_ptr(objects[0]);

    if (CAT_CorrectThicknessFoldingWeighted(polygons, n_vals, thickness, slope) != OK)
        exit(EXIT_FAILURE);

    clip_data(thickness, n_vals, 1E-10, max_dist, DT_FLOAT64);

    if (output_values_any_format(output_thickness_file, n_vals,
                                 thickness, TYPE_DOUBLE) != OK)
        exit(EXIT_FAILURE);

    delete_object_list(n_objects, objects);
    free(thickness);

    return (OK);
}
