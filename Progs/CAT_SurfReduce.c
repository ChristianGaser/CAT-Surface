/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 */

/*
 * CAT_SurfReduce.c
 * 
 * Command-line tool to reduce mesh complexity using Quadric Error Metrics (QEM).
 * Calls reduce_mesh_quadrics() from CAT_Surf.c.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <ParseArgv.h>
#include "CAT_Surf.h"
#include "CAT_SurfaceIO.h"
#include "CAT_ArgvCheck.h"

/* Defaults */
static double ratio = 0.50;          /* target faces as ratio of input triangles */
static double aggressiveness = 7;    /* larger => stronger decimation */
static int preserve_sharp = 1;       /* prevent sharp-edge collapses */
static int verbose = 0;

/* Command-line argument table (CAT style) */
static ArgvInfo argTable[] = {
    {"-ratio", ARGV_FLOAT, (char *) TRUE, (char *) &ratio,
        "Target triangle ratio if < 1, e.g., 0.5 keeps ~50% of faces, or target\n\
        number of triangles if >= 1."},
    {"-aggr", ARGV_FLOAT, (char *) TRUE, (char *) &aggressiveness,
        "Aggressiveness of simplification; larger values decimate more strongly."},
    {"-preserve_sharp", ARGV_CONSTANT, (char *) TRUE, (char *) &preserve_sharp,
        "Preserve sharp features (default on)."},
    {"-no_preserve_sharp", ARGV_CONSTANT, (char *) FALSE, (char *) &preserve_sharp,
        "Allow collapses across sharp features."},
    {"-verbose", ARGV_CONSTANT, (char *) TRUE, (char *) &verbose,
        "Enable verbose output."},
    {NULL, ARGV_END, NULL, NULL, NULL}
};

static const char synopsis[] = "[options] <input_surface> <output_surface>";

static const char description[] = "\
Quadric Error Metrics (QEM) mesh reduction.\n\
\n\
Example:\n\
  %s -ratio 0.25 -aggr 8.0 -preserve_sharp input.gii output.gii\n";

static const CAT_Usage usage = { synopsis, description, argTable };

int
main(int argc, char *argv[])
{
    char *in_surface = NULL;
    char *out_surface = NULL;
    int n_objects = 0;
    int target_faces;
    File_formats fmt;
    object_struct **obj_list = NULL;
    polygons_struct *polygons = NULL;

    cat_parse_args(&argc, argv, &usage, 2, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &in_surface);
    get_string_argument(NULL, &out_surface);

    if (ratio <= 0.0)
        cat_usage_error(argv[0], &usage, "-ratio must be a value >0, got %g", ratio);

    /* Read input surface (must be a single POLYGONS object) */
    if (input_graphics_any_format(in_surface, &fmt, &n_objects, &obj_list) == ERROR ||
        n_objects != 1 || obj_list[0]->object_type != POLYGONS) {
        fprintf(stderr, "Error: file must contain exactly one polygons object: %s\n", in_surface);
        return EXIT_FAILURE;
    }

    polygons = get_polygons_ptr(obj_list[0]);

    /* Compute absolute target from ratio */
    int nf0 =  polygons->n_items;
    if (ratio < 1.0)
        target_faces = (int)round(ratio * nf0);
    else
        target_faces = (int)ratio;
        
    if (verbose) {
        fprintf(stderr, "[Reduce] input faces (triangulated): %d\n", nf0);
        fprintf(stderr, "[Reduce] ratio=%.6f -> target=%d faces\n", ratio, target_faces);
        fprintf(stderr, "[Reduce] aggressiveness=%.3f, preserve_sharp=%d\n", aggressiveness, preserve_sharp);
    }

    int en0 = euler_characteristic(polygons, verbose);

    if (reduce_mesh_quadrics(polygons, target_faces, aggressiveness, preserve_sharp, verbose) != 0) {
        fprintf(stderr, "Error: reduce_mesh_quadrics failed.\n");
        return EXIT_FAILURE;
    }
    
    int en = euler_characteristic(polygons, verbose);
    if (en != en0) {
        fprintf(stderr,"Euler changed from %d to %d\n",en0, en);
        return EXIT_FAILURE;
    }

    compute_polygon_normals(polygons);
        
    /* Write output surface */
    if (output_graphics_any_format(out_surface, ASCII_FORMAT,
                                   n_objects, obj_list, NULL) == ERROR) {
        fprintf(stderr, "Error: writing output surface: %s\n", out_surface);
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
