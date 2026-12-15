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

#include "CAT_Surf.h"
#include "CAT_Vol.h"
#include "CAT_SurfaceIO.h"
#include "CAT_Smooth.h"
#include "CAT_ArgvCheck.h"

/* argument defaults */
int   check_intersect = 0;
int   equivol = 0;
double weight = 1.0;
int  verbose = 0; 

/* the argument table */
static ArgvInfo argTable[] = {
  {"-equivolume", ARGV_CONSTANT, (char *) TRUE, (char *) &equivol,
   "Use equi-volume model by Bok (1929) to correct distances/layers. The correction is based on Waehnert et al. (2014)."},
  {"-weight", ARGV_FLOAT, (char *) TRUE, (char *) &weight,
   "Weight between equi-volume model (1.0) and original data (0.0)."},
  {"-check_intersect", ARGV_CONSTANT, (char *) TRUE, (char *) &check_intersect,
   "Correct self intersections."},
  {"-verbose", ARGV_CONSTANT, (char *) TRUE, (char *) &verbose,
     "Be verbose."},
   {NULL, ARGV_END, NULL, NULL, NULL}
};

static const char synopsis[] = "[options] surface_file thickness_file output_surface_file [extent]";

static const char description[] = "\
Estimate pial or white surface from central surface using cortical thickness\n\
values. In order to estimate the pial surface an extent of 0.5 (default)\n\
should be used, while an extent of -0.5 results in the estimation of the\n\
white matter surface.\n\
The equi-volume model optionally allows to correct the position of the\n\
surface around gyri and sulci. The area of the inner (white) and outer\n\
(pial) surface is used for this correction.\n\
Furthermore, you can weight the extent of equi-volume correction which is\n\
helpful to correct the initial central surface in CAT12 in highly folded\n\
areas with high mean curvature.\n";

static const CAT_Usage usage = { synopsis, description, argTable };

int
main(int argc, char *argv[])
{
    int p, n_objects, n_values;
    double *thickness_values, *area_inner, *area_outer, *extents;
    double value, surface_area, pos;
    double extent;
    char *src_file, *out_file, *values_file;
    File_formats format;
    nifti_image *nii_ptr;
    polygons_struct *polygons;
    object_struct **object_list, **objects_out;

    /* get the arguments from the command line */
    cat_parse_args(&argc, argv, &usage, 3, -1);

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &src_file);
    get_string_argument(NULL, &values_file);
    get_string_argument(NULL, &out_file);

    if (!get_real_argument(0.5, &extent) && argc > 4)
        cat_usage_error(argv[0], &usage, "extent must be a number, not \"%s\"", argv[4]);
    
    if (input_graphics_any_format(src_file, &format, &n_objects,
                    &object_list) != OK)
        exit(EXIT_FAILURE);

    if (input_values_any_format(values_file, &n_values, &thickness_values) != OK)
        exit(EXIT_FAILURE);
    
    if (n_objects > 1) {
        fprintf(stderr,"Only one object allowed.\n");
        exit(EXIT_FAILURE);
    }

    polygons = get_polygons_ptr(object_list[0]);

    if (polygons->n_points != n_values) {
        fprintf(stderr,"Number of points differs from number of values.\n");
        exit(EXIT_FAILURE);
    }

    extents = (double *) malloc(sizeof(double) * polygons->n_points);
        
    if ((equivol) && (extent > -0.5) && (extent < 0.5)) {
        area_inner = (double *) malloc(sizeof(double) * polygons->n_points);
        area_outer = (double *) malloc(sizeof(double) * polygons->n_points);
        
        /* pial (outer) surface */
        surface_area = get_area_of_points_central_to_pial(polygons, area_outer, thickness_values, 0.5);

        /* white (inner) surface */
        surface_area = get_area_of_points_central_to_pial(polygons, area_inner, thickness_values, -0.5);
        
        /* get relative position inside cortical band */
        pos = extent + 0.5;
        
        for (p = 0; p < polygons->n_points; p++) {
            /* no change needed if inner and outer area are equal */
            if (area_outer[p] == area_inner[p])
                extents[p] = extent;
            else {
                /* eq. 10 from Waehnert et al. 2014 */
                extents[p] = (1.0/(area_outer[p] - area_inner[p]))*
                       (sqrt((pos*area_outer[p]*area_outer[p]) + ((1.0 - pos)*area_inner[p]*area_inner[p])) - area_inner[p]);
                extents[p] -= 0.5; /* subtract offset of 0.5 that was added to pos */      
                extents[p] = weight*extents[p] + (1.0 - weight)*extent;        
            }        
        }
        free(area_inner);
        free(area_outer);
    } else {
        for (p = 0; p < polygons->n_points; p++)
            extents[p] = extent;
    }
    
    objects_out = central_to_new_pial(polygons, thickness_values, extents, check_intersect, 0.0, 0, verbose);

    if(output_graphics_any_format(out_file, format, 1, objects_out, NULL) != OK)
        exit(EXIT_FAILURE);
        
    free(extents);
    
    return(EXIT_SUCCESS);
}
