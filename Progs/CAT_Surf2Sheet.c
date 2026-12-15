/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 */

#include <ParseArgv.h>
#include <bicpl.h>
#include <float.h>

#include "CAT_Map.h"
#include "CAT_Curvature.h"
#include "CAT_SurfaceIO.h"
#include "CAT_ArgvCheck.h"

#define  BINTREE_FACTOR   0.5

double fwhm = 0.0;
char *values_file = NULL;
char *surface_file = NULL;
char *sphere_file = NULL;
int sz_map[2] = {512, 256};
int curvtype = 0;

static ArgvInfo argTable[] = {
  {"-values", ARGV_STRING, (char *) 1, (char *) &values_file, 
   "Optional file with values for mapping."},
  {"-surf", ARGV_STRING, (char *) 1, (char *) &surface_file, 
   "Surface for mapping."},
  {"-sphere", ARGV_STRING, (char *) 1, (char *) &sphere_file, 
   "Sphere for surface."},
  {"-type", ARGV_INT, (char *) 1, (char *) &curvtype,
   "Curvature type\n\t0 - mean curvature (averaged over 3mm, in degrees)\n\t1 - gaussian curvature\n\t2 - curvedness\n\t3 - shape index\n\t4 - mean curvature (in radians)\n\t5 - sulcal depth like estimator."},
  {"-fwhm", ARGV_FLOAT, (char *) 1, (char *) &fwhm,
   "Filter size for curvature map in FWHM."},
  {"-sz", ARGV_INT, (char *) 2, (char *) &sz_map,
   "Size of PGM-map."},
   {NULL, ARGV_END, NULL, NULL, NULL}
};

static const char synopsis[] = "-surf surface_file|-values values_file [-sphere sphere_file] output.pgm";

static const char description[] = "\
Maps a surface to a flat sheet image. If values_file is not specified\n\
then mean curvature is used as color. In this case you have to define\n\
surface_file.  Sheet image will be saved as binary PGM-file (default\n\
size 512 x 256).\n\
\n\
Without -sphere the surface, or the values, must belong to a mesh of the\n\
tetrahedral sphere, such as CAT_SurfResampleSpherical writes; any other\n\
mesh needs its sphere.\n";

static const CAT_Usage usage = { synopsis, description, argTable };

int
main(int argc, char *argv[])
{
    char         *output_surface_file;
    File_formats format;
    polygons_struct    *polygons, *sphere = NULL;
    int          i, n_objects = 0, n_sphere_objects = 0;
    int          n_values;
    int          *n_neighbours, **neighbours;
    double       *values, *data, mn, mx, distance;
    Point        centre;
    object_struct    **objects = NULL, **sphere_objects = NULL;
    object_struct    *object = NULL, *tetra_object;
    int          same_topology;

    cat_parse_args(&argc, argv, &usage, 1, 1);
    if (values_file != NULL && surface_file != NULL)
        cat_usage_error(argv[0], &usage, "-surf and -values exclude each other");
    if (values_file == NULL && surface_file == NULL)
        cat_usage_error(argv[0], &usage, "either -surf or -values is required");

    initialize_argument_processing(argc, argv);
    get_string_argument(NULL, &output_surface_file);

    if (sphere_file != NULL) {
        if (input_graphics_any_format(sphere_file, &format, &n_sphere_objects,
                                      &sphere_objects) != OK)
            exit(EXIT_FAILURE);
        if (n_sphere_objects != 1 || get_object_type(sphere_objects[0]) != POLYGONS) {
            fprintf(stderr, "%s must contain 1 polygon object.\n", sphere_file);
            exit(EXIT_FAILURE);
        }
        /* get a pointer to the sphere */
        sphere = get_polygons_ptr(sphere_objects[0]);
    } 

    if (surface_file != NULL) {
        if (input_graphics_any_format(surface_file, &format,
                        &n_objects, &objects) != OK)
            exit(EXIT_FAILURE);

        /* check that the surface file contains a polyhedron */
        if (n_objects != 1 || get_object_type(objects[0]) != POLYGONS) {
            fprintf(stderr, "%s must contain 1 polygon object.\n", surface_file);
            exit(EXIT_FAILURE);
        }
        /* get a pointer to the surface */
        polygons = get_polygons_ptr(objects[0]);
        if (sphere != NULL && sphere->n_points != polygons->n_points) {
            fprintf(stderr, "%s has %d vertices, but the sphere %d.\n",
                    surface_file, polygons->n_points, sphere->n_points);
            exit(EXIT_FAILURE);
        }
        /* without a sphere map_sphere_values_to_sheet() takes a tetrahedral
           one of the same size, which only fits a surface with its
           connectivity, vertex for vertex: a mesh of the same size from
           another tool, such as fsaverage, has its vertices in another order */
        if (sphere == NULL) {
            same_topology = 0;
            if (is_this_tetrahedral_topology(polygons)) {
                tetra_object = create_object(POLYGONS);
                fill_Point(centre, 0.0, 0.0, 0.0);
                create_tetrahedral_sphere(&centre, 1.0, 1.0, 1.0,
                                          polygons->n_items,
                                          get_polygons_ptr(tetra_object));
                same_topology = polygons_are_same_topology(polygons,
                                          get_polygons_ptr(tetra_object));
                delete_object(tetra_object);
            }
            if (!same_topology) {
                fprintf(stderr, "%s is not a mesh of a tetrahedral sphere:"
                        " give its sphere with -sphere.\n", surface_file);
                exit(EXIT_FAILURE);
            }
        }
    }
    
    if (values_file == NULL) {
        create_polygon_point_neighbours(polygons, TRUE, &n_neighbours,
                        &neighbours, FALSE, NULL);
        values = (double *) malloc(sizeof(double) * polygons->n_points);
        if (curvtype == 0)
            distance = 3.0;
        else distance = 0.0;
        get_polygon_vertex_curvatures_cg(polygons,
                        n_neighbours, neighbours,
                        distance, curvtype, values);
    } else {
        if (input_values_any_format(values_file, &n_values, &values) != OK)
            exit(EXIT_FAILURE);
        if (sphere_file == NULL) {
            /* without a sphere the values must belong to a tetrahedral
               sphere, which is created with their number of vertices */
            object = create_object(POLYGONS);
            polygons = get_polygons_ptr(object);
            fill_Point(centre, 0.0, 0.0, 0.0);
            create_tetrahedral_sphere(&centre, 1.0, 1.0, 1.0, (2 * (n_values-2)),
                  polygons);
            if (polygons->n_points != n_values) {
                fprintf(stderr, "%s has %d values, which is not the vertex count"
                        " of a tetrahedral sphere: give the sphere with -sphere.\n",
                        values_file, n_values);
                exit(EXIT_FAILURE);
            }
            sphere = polygons;
        } else if (sphere->n_points != n_values) {
            fprintf(stderr, "%s has %d values, but the sphere %d vertices.\n",
                    values_file, n_values, sphere->n_points);
            exit(EXIT_FAILURE);
        }
    }
    data = (double *) malloc(sizeof(double) * sz_map[0] * sz_map[1]);
    
    if (values_file == NULL)
        map_sphere_values_to_sheet(polygons, sphere, values, data, fwhm, sz_map, curvtype);
    else
        map_sphere_values_to_sheet(sphere, sphere, values, data, fwhm, sz_map, curvtype);

    /* scale data to uint8 range */
    mn = FLT_MAX; mx = -FLT_MAX;
    for (i = 0; i < sz_map[0]*sz_map[1]; i++) {
        if (data[i] > mx) mx = data[i];
        if (data[i] < mn) mn = data[i];
    }

    for (i = 0; i < sz_map[0]*sz_map[1]; i++) 
        data[i] = 255.0 * (data[i] - mn) / (mx - mn);

    if (write_pgm(output_surface_file, data, sz_map[0], sz_map[1]) != 0)
        exit(EXIT_FAILURE);

    if (values_file == NULL) {
        delete_polygon_point_neighbours(polygons, n_neighbours,
                    neighbours, NULL, NULL);
    }
    if (n_objects > 0)
        delete_object_list(n_objects, objects);
    if (n_sphere_objects > 0)
        delete_object_list(n_sphere_objects, sphere_objects);
    if (object != NULL)
        delete_object(object);
    free(data);

    if (values_file == NULL)
        free(values);

    return(EXIT_SUCCESS);
}
