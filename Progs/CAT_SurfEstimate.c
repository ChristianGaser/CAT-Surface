/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 * Cortical surfaces and thickness of one hemisphere in one call, as T1Prep
 * makes them: CAT_VolThicknessPbt, CAT_VolMarchingCubes, CAT_SurfReduce,
 * CAT_SurfDeform, CAT_SurfFixSelfIntersect, CAT_Vol2Surf, CAT_Surf2PialWhite,
 * CAT_SurfAverage, CAT_SurfCorrectThicknessFolding, CAT_SurfArea,
 * CAT_Surf2Sphere, CAT_SurfSphericalDemon and CAT_SurfResample.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include <bicpl.h>

#include "ParseArgv.h"
#include "CAT_ArgvCheck.h"
#include "CAT_MarchingCubes.h"
#include "CAT_NiftiLib.h"
#include "CAT_SegmentIO.h"
#include "CAT_SurfaceIO.h"
#include "CAT_SurfaceChain.h"

#define MAX_ANNOT 16

static CAT_SurfEstimateOptions opts; /* set to the library defaults in main() */

static char *central_file = NULL;
static char *pial_file = NULL;
static char *white_file = NULL;
static char *thickness_file = NULL;
static char *pbt_file = NULL;
static char *area_file = NULL;
static char *sphere_file = NULL;
static char *sphere_reg_file = NULL;
static char *gmt_file = NULL;
static char *ppm_file = NULL;
static char *report_file = NULL;
static char *contra_file = NULL;
static char *initial_file = NULL;
static char *template_files[2] = {NULL, NULL};
static char *annot_in[MAX_ANNOT];
static char *annot_out[MAX_ANNOT];
static int n_annot = 0;
static int amap = 0;
static int no_vessel = 0;
static int no_pial_white = 0;
static int no_correct_folding = 0;
static const char *prog = "CAT_SurfEstimate";

/* -annot <in.annot> <out>: may be given more than once */
static int
annot_arg(char *dst, char *key, int argc, char **argv)
{
    int i;

    (void)dst;
    if (argc < 2)
    {
        fprintf(stderr, "%s: %s needs two file names: <atlas.annot> <output>\n",
                prog, key);
        return -1;
    }
    if (n_annot >= MAX_ANNOT)
    {
        fprintf(stderr, "%s: %s can be given at most %d times\n", prog, key,
                MAX_ANNOT);
        return -1;
    }
    annot_in[n_annot] = argv[0];
    annot_out[n_annot] = argv[1];
    n_annot++;
    /* ParseArgv() goes on at argv[0]: the two names are taken out */
    for (i = 2; i < argc; i++)
        argv[i - 2] = argv[i];
    return argc - 2;
}

static ArgvInfo argTable[] = {
    {NULL, ARGV_HELP, NULL, NULL, "Outputs (at least one):"},
    {"-central", ARGV_STRING, (char *)1, (char *)&central_file,
     "Central surface."},
    {"-pial", ARGV_STRING, (char *)1, (char *)&pial_file,
     "Pial surface."},
    {"-white", ARGV_STRING, (char *)1, (char *)&white_file,
     "White surface."},
    {"-thickness", ARGV_STRING, (char *)1, (char *)&thickness_file,
     "Thickness at the central surface in mm, corrected for folding."},
    {"-pbt", ARGV_STRING, (char *)1, (char *)&pbt_file,
     "Thickness at the central surface in mm before the folding correction: "
     "the PBT thickness sampled along the normal."},
    {"-area", ARGV_STRING, (char *)1, (char *)&area_file,
     "Vertex area of the central surface in mm^2."},
    {"-sphere", ARGV_STRING, (char *)1, (char *)&sphere_file,
     "Spherical map of the central surface."},
    {"-sphere-reg", ARGV_STRING, (char *)1, (char *)&sphere_reg_file,
     "The sphere registered to the template (needs -template)."},
    {"-annot", ARGV_GENFUNC, (char *)annot_arg, NULL,
     "<atlas.annot> <output>: an atlas on the template resampled onto the "
     "central surface (needs -template); may be given more than once.  The "
     "extension of <output> picks the format: .annot, .gii (GIfTI label), "
     "else values."},
    {"-gmt", ARGV_STRING, (char *)1, (char *)&gmt_file,
     "Thickness volume of PBT."},
    {"-ppm", ARGV_STRING, (char *)1, (char *)&ppm_file,
     "Percentage position map of PBT, the volume the surfaces are made from."},
    {"-report", ARGV_STRING, (char *)1, (char *)&report_file,
     "JSON file with vertices, area, Euler characteristic, glued sulci, shape "
     "of the thickness distribution and the check of the spherical map."},

    {NULL, ARGV_HELP, NULL, NULL, "Inputs:"},
    {"-contra", ARGV_STRING, (char *)1, (char *)&contra_file,
     "Label map of the other hemisphere: both are gated by the mean of their "
     "reference thickness in the sulcal barrier of PBT, as T1Prep does. "
     "Without it this hemisphere is gated by its own."},
    {"-initial-surf", ARGV_STRING, (char *)1, (char *)&initial_file,
     "Surface to start from instead of marching cubes, such as the central "
     "surface of another time point: same space as the label map, taken "
     "without a reduction."},
    {"-template", ARGV_STRING, (char *)2, (char *)template_files,
     "Central surface and sphere of the registration template (T1Prep: "
     "templates_surfaces_32k/lh.central.freesurfer.gii and "
     "lh.sphere.freesurfer.gii)."},

    {NULL, ARGV_HELP, NULL, NULL, "Options:"},
    {"-pre-fwhm", ARGV_FLOAT, (char *)1, (char *)&opts.pre_fwhm,
     "FWHM in mm of the smoothing before marching cubes."},
    {"-median-filter", ARGV_INT, (char *)1, (char *)&opts.median_filter,
     "Median-filter passes of PBT and marching cubes against topology artefacts."},
    {"-amap", ARGV_CONSTANT, (char *)1, (char *)&amap,
     "The label map was refined by AMAP, whose cortex is thinner: additive "
     "thickness correction of 0.25 mm (-0.05 mm otherwise), sulcal barrier "
     "from 1.5 times the reference thickness (1.2 otherwise)."},
    {"-no-vessel", ARGV_CONSTANT, (char *)1, (char *)&no_vessel,
     "No blood-vessel correction of the label map before PBT."},
    {"-no-pial-white", ARGV_CONSTANT, (char *)1, (char *)&no_pial_white,
     "No pial and white surfaces: the central surface stays the deformed one."},
    {"-no-correct-folding", ARGV_CONSTANT, (char *)1, (char *)&no_correct_folding,
     "No folding correction: -thickness is the PBT thickness."},
    {"-verbose", ARGV_CONSTANT, (char *)1, (char *)&opts.verbose,
     "Print every step, its run time and what it did."},
    {NULL, ARGV_END, NULL, NULL, NULL}};

static const char synopsis[] = "[options] <hemisphere_label.nii>";

static const char description[] = "\
Cortical surfaces and thickness of one hemisphere in one call, with the\n\
settings and in the order of T1Prep, which runs the same code:\n\
\n\
  1. projection-based thickness with the sulcal barrier (CAT_VolThicknessPbt),\n\
     after the blood-vessel correction of the label map;\n\
  2. marching cubes on its percentage position map with topology correction\n\
     (CAT_VolMarchingCubes), reduced to a quarter of the triangles\n\
     (CAT_SurfReduce) -- or the surface given by -initial-surf;\n\
  3. deformation of the central surface (CAT_SurfDeform) and repair of its\n\
     self-intersections (CAT_SurfFixSelfIntersect);\n\
  4. the thickness sampled along the normal (CAT_Vol2Surf -weighted-avg);\n\
  5. pial and white surfaces (CAT_Surf2PialWhite); their average becomes the\n\
     central surface (CAT_SurfAverage), repaired again;\n\
  6. folding correction of the thickness (CAT_SurfCorrectThicknessFolding);\n\
  7. vertex area (CAT_SurfArea) and the quality measures of -report: how much\n\
     of the central surface touches itself (glued sulci) and how far the\n\
     thickness distribution reaches up;\n\
  8. when a sphere, a registration or an atlas is asked for: the spherical map\n\
     with metric relaxation and fold removal (CAT_Surf2Sphere -relax), its\n\
     registration to the template (CAT_SurfSphericalDemon -unfold) and the\n\
     atlases resampled through it (CAT_SurfResample -label).\n\
\n\
The input is the label map of one hemisphere (CSF 1, GM 2, WM 3, partial\n\
volumes in between) as CAT_VolSegment -lh / -rh or T1Prep write it.\n\
\n\
    %s -contra rh.seg.nii -central lh.central.gii \\\n\
        -pial lh.pial.gii -white lh.white.gii -thickness lh.thickness \\\n\
        -area lh.area -sphere lh.sphere.gii -sphere-reg lh.sphere.reg.gii \\\n\
        -template lh.central.freesurfer.gii lh.sphere.freesurfer.gii \\\n\
        -annot lh.aparc_DK40.freesurfer.annot lh.aparc_DK40.annot \\\n\
        lh.seg.nii\n\
\n\
If the inflation gives no spherical map (seen on brains with large lesions\n\
or failed segmentations), every other output is written, the sphere, the\n\
registration and the atlases are not -- files of those names from an\n\
earlier run are removed -- and the exit status is 2.  If a later step fails\n\
once there is a central surface, what is complete is written, files of the\n\
missing outputs are removed, and the exit status is 1.  Every step has all\n\
of its options in the tool named above.\n";

static const CAT_Usage usage = {synopsis, description, argTable};

static object_struct *
read_mesh(const char *file)
{
    File_formats format;
    object_struct **objects, *obj;
    int n_objects;

    if (input_graphics_any_format((char *)file, &format, &n_objects,
                                  &objects) != OK ||
        n_objects != 1 || get_object_type(objects[0]) != POLYGONS)
    {
        fprintf(stderr, "%s: %s holds no surface\n", prog, file);
        return NULL;
    }
    obj = objects[0];
    free(objects);
    return obj;
}

/* An output of an earlier run that this one could not make: it would not
   belong to the surface that was written. */
static void
remove_stale(const char *file)
{
    if (file && access(file, F_OK) == 0)
    {
        fprintf(stderr, "%s: removing %s of an earlier run\n", prog, file);
        remove(file);
    }
}

/* The writers do nothing without a file name.  Without the output, which a
   failed chain leaves out, they remove the file of an earlier run. */
static int
write_mesh(const char *file, object_struct *obj)
{
    if (!file || !obj)
    {
        remove_stale(file);
        return 0;
    }
    if (output_graphics_any_format((char *)file, ASCII_FORMAT, 1, &obj,
                                   NULL) != OK)
    {
        fprintf(stderr, "%s: cannot write %s\n", prog, file);
        return 1;
    }
    return 0;
}

static int
write_values(const char *file, int n, double *values)
{
    if (!file || !values)
    {
        remove_stale(file);
        return 0;
    }
    if (output_values_any_format((char *)file, n, values, TYPE_DOUBLE) != OK)
    {
        fprintf(stderr, "%s: cannot write %s\n", prog, file);
        return 1;
    }
    return 0;
}

static int
write_volume(const char *file, float *vol, nifti_image *nii)
{
    nifti_image *hdr;
    int dims[3], ok;
    double vx[3];

    if (!file || !vol)
    {
        remove_stale(file);
        return 0;
    }
    hdr = nifti_copy_nim_info(nii);
    if (!hdr)
        return 1;
    CAT_SegmentIODerivedHeader(hdr);
    dims[0] = nii->nx;
    dims[1] = nii->ny;
    dims[2] = nii->nz;
    vx[0] = nii->dx;
    vx[1] = nii->dy;
    vx[2] = nii->dz;
    ok = write_nifti_float(file, vol, DT_FLOAT32, 1.0, dims, vx, hdr);
    nifti_image_free(hdr);
    if (!ok)
    {
        fprintf(stderr, "%s: cannot write %s\n", prog, file);
        return 1;
    }
    return 0;
}

static int
write_annot(const char *file, int n, int *labels, int n_table, ATABLE *atable)
{
    int status;

    if (filename_extension_matches((char *)file, "annot"))
        status = write_annotation_table((char *)file, n, labels, n_table, atable);
    else if (filename_extension_matches((char *)file, "gii"))
        status = output_gifti_label((char *)file, n, labels, n_table, atable);
    else
        status = output_values_any_format((char *)file, n, labels, TYPE_INTEGER);
    if (status != 0)
    {
        fprintf(stderr, "%s: cannot write %s\n", prog, file);
        return 1;
    }
    return 0;
}

int main(int argc, char *argv[])
{
    CAT_SurfEstimateResult res;
    nifti_image *nii = NULL;
    object_struct *tpl_central = NULL, *tpl_sphere = NULL, *initial = NULL;
    int *labels_in[MAX_ANNOT], n_labels_in[MAX_ANNOT], n_table[MAX_ANNOT];
    ATABLE *atable[MAX_ANNOT];
    float *label = NULL;
    int k, rc, err = 0, need_sphere, no_sphere;

    prog = argv[0];
    CAT_SurfEstimateOptionsInit(&opts);
    cat_parse_args(&argc, argv, &usage, 1, 1);
    /* line by line into a log file too: CAT_Preprocess reads the stages from
       it while the tool runs */
    if (opts.verbose)
        setvbuf(stdout, NULL, _IOLBF, BUFSIZ);

    if (!central_file && !pial_file && !white_file && !thickness_file &&
        !pbt_file && !area_file && !sphere_file && !sphere_reg_file &&
        n_annot == 0 && !gmt_file && !ppm_file && !report_file)
        cat_usage_error(argv[0], &usage,
                        "at least one output is required (-central, -pial, "
                        "-white, -thickness, -pbt, -area, -sphere, -sphere-reg, "
                        "-annot, -gmt, -ppm or -report)");
    if (no_pial_white && (pial_file || white_file))
        cat_usage_error(argv[0], &usage, "-pial and -white exclude -no-pial-white");
    if ((sphere_reg_file || n_annot > 0) && !template_files[0])
        cat_usage_error(argv[0], &usage, "-sphere-reg and -annot need -template");
    if (template_files[0] && !sphere_reg_file && n_annot == 0)
        cat_usage_error(argv[0], &usage,
                        "-template is only used by -sphere-reg and -annot");
    if (!isfinite(opts.pre_fwhm) || opts.pre_fwhm < 0.0)
        cat_usage_error(argv[0], &usage, "-pre-fwhm must be 0 or more");
    if (opts.median_filter < 0)
        cat_usage_error(argv[0], &usage, "-median-filter must be 0 or more");

    if (amap)
    {
        opts.correct_thickness = CAT_SURFEST_CORRECT_THICKNESS_AMAP;
        opts.barrier_gmtfactor = CAT_SURFEST_BARRIER_GMTFACTOR_AMAP;
    }
    opts.vessel = !no_vessel;
    opts.pial_white = !no_pial_white;
    opts.correct_folding = !no_correct_folding;
    need_sphere = sphere_file || sphere_reg_file || n_annot > 0;
    opts.sphere = need_sphere;
    opts.keep_volumes = gmt_file || ppm_file;

    /* every output, before minutes of work and not after them */
    {
        const char *const surfaces[] = {central_file, pial_file, white_file,
                                        thickness_file, pbt_file, area_file,
                                        sphere_file, sphere_reg_file,
                                        report_file};
        const char *const volumes[] = {gmt_file, ppm_file};

        for (k = 0; k < (int)(sizeof(surfaces) / sizeof(surfaces[0])); k++)
            if (surfaces[k] && CAT_SegmentIOCheckOutput(surfaces[k], 0))
                exit(EXIT_FAILURE);
        for (k = 0; k < (int)(sizeof(volumes) / sizeof(volumes[0])); k++)
            if (volumes[k] && CAT_SegmentIOCheckOutput(volumes[k], 1))
                exit(EXIT_FAILURE);
        for (k = 0; k < n_annot; k++)
            if (CAT_SegmentIOCheckOutput(annot_out[k], 0))
                exit(EXIT_FAILURE);
    }

    /* initial surface, template and atlases, also before the work */
    if (initial_file)
    {
        initial = read_mesh(initial_file);
        if (!initial)
            exit(EXIT_FAILURE);
        opts.initial = get_polygons_ptr(initial);
    }
    if (template_files[0])
    {
        tpl_central = read_mesh(template_files[0]);
        tpl_sphere = read_mesh(template_files[1]);
        if (!tpl_central || !tpl_sphere)
            exit(EXIT_FAILURE);
        if (get_polygons_ptr(tpl_central)->n_points !=
            get_polygons_ptr(tpl_sphere)->n_points)
        {
            fprintf(stderr, "%s: %s and %s have different numbers of "
                    "vertices\n", prog, template_files[0], template_files[1]);
            exit(EXIT_FAILURE);
        }
    }
    for (k = 0; k < n_annot; k++)
    {
        labels_in[k] = NULL;
        atable[k] = NULL;
        if (read_annotation_table(annot_in[k], &n_labels_in[k], &labels_in[k],
                                  &n_table[k], &atable[k]) != 0)
        {
            fprintf(stderr, "%s: cannot read %s\n", prog, annot_in[k]);
            exit(EXIT_FAILURE);
        }
        if (n_labels_in[k] != get_polygons_ptr(tpl_sphere)->n_points)
        {
            fprintf(stderr, "%s: %s has %d labels, but the template has %d "
                    "vertices\n", prog, annot_in[k], n_labels_in[k],
                    get_polygons_ptr(tpl_sphere)->n_points);
            exit(EXIT_FAILURE);
        }
    }

    /* the label maps */
    nii = read_nifti_float(argv[1], &label, 0);
    if (!nii || !label)
    {
        fprintf(stderr, "%s: cannot read %s\n", prog, argv[1]);
        exit(EXIT_FAILURE);
    }
    if (nii->nt > 1)
        fprintf(stderr, "Note: %s holds %d volumes; the first one is used.\n",
                argv[1], nii->nt);

    if (contra_file)
    {
        nifti_image *nii_o;
        float *other = NULL;
        int dims_o[3];
        double vx_o[3], ref;

        nii_o = read_nifti_float(contra_file, &other, 0);
        if (!nii_o || !other)
        {
            fprintf(stderr, "%s: cannot read %s\n", prog, contra_file);
            exit(EXIT_FAILURE);
        }
        dims_o[0] = nii_o->nx;
        dims_o[1] = nii_o->ny;
        dims_o[2] = nii_o->nz;
        vx_o[0] = fabs((double)nii_o->dx);
        vx_o[1] = fabs((double)nii_o->dy);
        vx_o[2] = fabs((double)nii_o->dz);
        ref = CAT_SurfEstimateBarrierReference(other, dims_o, vx_o, &opts);
        if (ref > 0.0)
            opts.barrier_ref_contra = ref;
        else
            fprintf(stderr, "%s: no barrier reference of %s; this hemisphere "
                    "is gated by its own\n", prog, contra_file);
        free(other);
        nifti_image_free(nii_o);
    }

    rc = CAT_SurfEstimate(label, nii,
                          tpl_central ? get_polygons_ptr(tpl_central) : NULL,
                          tpl_sphere ? get_polygons_ptr(tpl_sphere) : NULL,
                          &opts, &res);
    if (rc != 0)
    {
        fprintf(stderr, "%s: surface estimation failed (%d)%s\n", prog, rc,
                res.central ? "; what was complete before is written" : "");
        if (!res.central)
            exit(EXIT_FAILURE);
        err = 1;
    }

    err |= write_mesh(central_file, res.central);
    err |= write_mesh(pial_file, res.pial);
    err |= write_mesh(white_file, res.white);
    err |= write_values(thickness_file, res.n_points, res.thickness);
    err |= write_values(pbt_file, res.n_points, res.pbt);
    err |= write_values(area_file, res.n_points, res.area);
    err |= write_volume(gmt_file, res.gmt, nii);
    err |= write_volume(ppm_file, res.ppm, nii);
    if (report_file && CAT_SurfEstimateWriteJson(report_file, &res, argv[1]) != 0)
    {
        fprintf(stderr, "%s: cannot write %s\n", prog, report_file);
        err = 1;
    }

    no_sphere = res.sphere_failed;
    if (no_sphere)
        fprintf(stderr, "%s: no spherical map: no sphere, registration or "
                "atlas written\n", prog);
    err |= write_mesh(sphere_file, res.sphere);
    err |= write_mesh(sphere_reg_file, res.sphere_reg);
    if (!res.sphere_reg)
        for (k = 0; k < n_annot; k++)
            remove_stale(annot_out[k]);
    else
    {
        for (k = 0; k < n_annot; k++)
        {
            int *out = (int *)malloc(sizeof(int) * (size_t)res.n_points);

            if (!out || CAT_SurfEstimateResampleAnnot(
                            get_polygons_ptr(tpl_central),
                            get_polygons_ptr(tpl_sphere),
                            get_polygons_ptr(res.sphere_reg), labels_in[k],
                            out) != 0)
            {
                fprintf(stderr, "%s: cannot resample %s\n", prog, annot_in[k]);
                err = 1;
            }
            else
                err |= write_annot(annot_out[k], res.n_points, out,
                                   n_table[k], atable[k]);
            free(out);
        }
    }

    if (opts.verbose && rc == 0)
        printf("%s: %d vertices, Euler characteristic %d, total area %.1f "
               "mm^2%s\n", prog, res.n_points, res.euler, res.area_total,
               res.sphere_folds_kept ? ", the sphere keeps its folds" : "");

    for (k = 0; k < n_annot; k++)
    {
        free(labels_in[k]);
        free(atable[k]);
    }
    CAT_SurfEstimateResultFree(&res);
    if (initial)
        delete_object(initial);
    if (tpl_central)
        delete_object(tpl_central);
    if (tpl_sphere)
        delete_object(tpl_sphere);
    free(label);
    nifti_image_free(nii);
    delete_marching_cubes_table();

    if (err)
        return EXIT_FAILURE;
    return no_sphere ? 2 : EXIT_SUCCESS;
}
