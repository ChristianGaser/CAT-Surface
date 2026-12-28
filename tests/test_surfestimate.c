#include "minunit.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include <bicpl.h>
#include "CAT_NiftiLib.h"
#include "CAT_SurfaceChain.h"
#include "CAT_SphereUntangle.h"
#include "test_phantoms.h"

/*
 * The surface chain of T1Prep on a spherical shell (white matter to r = 18 mm,
 * grey matter to r = 21 mm, 0.5 mm voxels): a genus-0 surface, a thickness of
 * about 3 mm, the pial and white surfaces where the shell has its borders, a
 * spherical map, and the label map left as it was.
 *
 * The shell is that large because the inflation of surf_to_sphere() fails on
 * coarse meshes whatever their size (1280 triangles: 49% flipped; 20480: a
 * sphere), and the reduction leaves a quarter of the triangles of marching
 * cubes: the 6/9 mm shell of test_phantoms.h gives 1046 vertices.
 */

#define SHELL_WHITE 18.0
#define SHELL_PIAL 21.0

static double
shell_phantom(double x, double y, double z)
{
    double r = sqrt(x * x + y * y + z * z);
    return 1.0 + ramp(SHELL_PIAL - r) + ramp(SHELL_WHITE - r);
}

static double
mean_radius(object_struct *obj)
{
    double mean, min, max;

    radius_stats(get_polygons_ptr(obj), &mean, &min, &max);
    return mean;
}

static double
mean_of(const double *v, int n)
{
    double s = 0.0;
    int i;

    for (i = 0; i < n; i++)
        s += v[i];
    return s / n;
}

/* what the step callback saw */
typedef struct
{
    int n_begin, n_end, order_ok;
    char last[64];     /* step that is running, or "" */
    char all[512];     /* names of the steps that ended, each with a '|' */
    const char *stop;  /* stop at the end of this step */
} StepLog;

static int
log_step(const char *name, double seconds, void *data)
{
    StepLog *log = (StepLog *)data;

    if (seconds < 0.0)
    {
        if (log->last[0] != '\0')
            log->order_ok = 0;
        snprintf(log->last, sizeof(log->last), "%s", name);
        log->n_begin++;
        return 0;
    }
    if (strcmp(log->last, name) != 0)
        log->order_ok = 0;
    log->last[0] = '\0';
    log->n_end++;
    strncat(log->all, name, sizeof(log->all) - strlen(log->all) - 2);
    strcat(log->all, "|");
    return log->stop && strcmp(name, log->stop) == 0;
}

static void test_shell(void)
{
    int n[3] = {104, 104, 104};
    nifti_image *nim = make_nim(n, 1);
    float *vol = fill_volume(nim, shell_phantom);
    float *copy;
    size_t nvox = (size_t)n[0] * n[1] * n[2];
    CAT_SurfEstimateOptions opts;
    CAT_SurfEstimateResult res;
    double r_c, r_p, r_w, t, t_fold, area, a_mid;
    int rc, i, clipped = 1, *labels, *back, same = 1;
    StepLog log = {0, 0, 1, "", "", NULL};

    copy = (float *)malloc(sizeof(float) * nvox);
    memcpy(copy, vol, sizeof(float) * nvox);

    CAT_SurfEstimateOptionsInit(&opts);
    opts.step = log_step;
    opts.step_data = &log;
    rc = CAT_SurfEstimate(vol, nim, NULL, NULL, &opts, &res);
    MU_ASSERT("surface estimation succeeds", rc == 0);
    MU_ASSERT("every step begins and ends", log.order_ok && log.n_begin == log.n_end);
    MU_ASSERT("the steps of the documentation",
              strcmp(log.all, "projection-based thickness|marching cubes|mesh reduction|"
                              "deformation|thickness on the surface|pial and white surfaces|"
                              "folding correction|vertex area|surface QA|spherical map|") == 0);
    if (rc != 0)
    {
        free(copy);
        free(vol);
        nifti_image_free(nim);
        return;
    }
    MU_ASSERT("label map is not changed", memcmp(copy, vol, sizeof(float) * nvox) == 0);
    MU_ASSERT("genus 0", res.euler == 2);
    MU_ASSERT("all surfaces made", res.central && res.pial && res.white && res.sphere);
    MU_ASSERT("no registration without a template", res.sphere_reg == NULL);
    if (!res.central || !res.pial || !res.white || !res.sphere)
    {
        CAT_SurfEstimateResultFree(&res);
        free(copy);
        free(vol);
        nifti_image_free(nim);
        return;
    }
    MU_ASSERT("one vertex set",
              get_polygons_ptr(res.pial)->n_points == res.n_points &&
                  get_polygons_ptr(res.white)->n_points == res.n_points &&
                  get_polygons_ptr(res.sphere)->n_points == res.n_points);

    r_c = mean_radius(res.central);
    r_p = mean_radius(res.pial);
    r_w = mean_radius(res.white);
    t = mean_of(res.pbt, res.n_points);
    t_fold = mean_of(res.thickness, res.n_points);
    area = res.area_total;
    printf("  shell: %d vertices, radius white %.2f central %.2f pial %.2f, "
           "PBT %.3f mm, corrected %.3f mm, area %.1f mm^2\n",
           res.n_points, r_w, r_c, r_p, t, t_fold, area);

    /* measured: white 18.03, central 19.51, pial 21.00 mm, PBT 2.85 mm, area
       0.1% from that of the sphere halfway */
    a_mid = PI * (SHELL_WHITE + SHELL_PIAL) * (SHELL_WHITE + SHELL_PIAL);
    MU_ASSERT("white surface at the white border", fabs(r_w - SHELL_WHITE) < 0.2);
    MU_ASSERT("pial surface at the pial border", fabs(r_p - SHELL_PIAL) < 0.2);
    MU_ASSERT("central surface halfway",
              fabs(r_c - 0.5 * (SHELL_WHITE + SHELL_PIAL)) < 0.2);
    MU_ASSERT("thickness near 3 mm", t > 2.7 && t < 3.1);
    MU_ASSERT("area near that of the sphere halfway", fabs(area - a_mid) < 0.02 * a_mid);
    for (i = 0; i < res.n_points; i++)
        if (!(res.thickness[i] >= 1e-10 && res.thickness[i] <= 6.0))
            clipped = 0;
    MU_ASSERT("corrected thickness within 1e-10..6 mm", clipped);
    for (i = 0; i < res.n_points; i++)
        if (res.pbt[i] != (double)(float)res.pbt[i])
            clipped = 0;
    MU_ASSERT("PBT thickness in single precision, as T1Prep passes it on", clipped);
    /* a smooth shell touches itself nowhere, and its thickness is even */
    MU_ASSERT("quality measures made", res.qa_done == 1);
    MU_ASSERT("nothing glued", res.glued.n_vertices == res.n_points &&
                                   res.glued.glued_vertices == 0);
    MU_ASSERT("the same area", fabs(res.glued.area - res.area_total) < 1e-4 * area);
    MU_ASSERT("median thickness", fabs(res.shape.median - t_fold) < 0.1);
    MU_ASSERT("nothing implausibly thick", res.shape.high_fraction == 0.0);
    MU_ASSERT("measures of the spherical map",
              fabs(res.sphere_map.degree - 1.0) < 1e-3 && res.sphere_map.folded == 0.0);
    MU_ASSERT("the reference of the barrier is reported", res.barrier_ref > 2.0);

    MU_ASSERT("the sphere is a spherical map",
              CAT_SphereMapCheck(get_polygons_ptr(res.sphere), NULL, NULL, NULL, 0) == 0);

    /* an atlas resampled through the sphere onto itself comes back */
    labels = (int *)malloc(sizeof(int) * res.n_points);
    back = (int *)malloc(sizeof(int) * res.n_points);
    for (i = 0; i < res.n_points; i++)
        labels[i] = Point_z(get_polygons_ptr(res.central)->points[i]) > 0.0 ? 7 : 3;
    MU_ASSERT("atlas resampling succeeds",
              CAT_SurfEstimateResampleAnnot(get_polygons_ptr(res.central),
                                            get_polygons_ptr(res.sphere),
                                            get_polygons_ptr(res.sphere), labels,
                                            back) == 0);
    for (i = 0; i < res.n_points; i++)
        if (back[i] != labels[i])
            same = 0;
    MU_ASSERT("atlas resampled onto the same sphere is unchanged", same);

    free(labels);
    free(back);
    CAT_SurfEstimateResultFree(&res);
    MU_ASSERT("result reset", res.central == NULL && res.pbt == NULL);
    free(copy);
    free(vol);
    nifti_image_free(nim);
}

/* a reference given for the other hemisphere that equals this one's gates
   exactly as the reference PBT derives itself */
static void test_shared_reference(void)
{
    int n[3] = {64, 64, 64};
    nifti_image *nim = make_nim(n, 1);
    float *vol = fill_volume(nim, sphere_phantom);
    size_t nvox = (size_t)n[0] * n[1] * n[2];
    int dims[3] = {64, 64, 64};
    double vx[3] = {VX, VX, VX}, ref;
    CAT_SurfEstimateOptions opts;
    CAT_SurfEstimateResult own, shared;
    int rc1, rc2;

    CAT_SurfEstimateOptionsInit(&opts);
    opts.pial_white = 0;
    opts.correct_folding = 0;
    opts.sphere = 0;
    opts.keep_volumes = 1;

    ref = CAT_SurfEstimateBarrierReference(vol, dims, vx, &opts);
    MU_ASSERT("barrier reference estimated", ref > 0.0);

    rc1 = CAT_SurfEstimate(vol, nim, NULL, NULL, &opts, &own);
    opts.barrier_ref_contra = ref;
    rc2 = CAT_SurfEstimate(vol, nim, NULL, NULL, &opts, &shared);
    MU_ASSERT("both runs succeed", rc1 == 0 && rc2 == 0);
    if (rc1 == 0 && rc2 == 0)
    {
        MU_ASSERT("own reference reported", fabs(shared.barrier_ref - ref) < 1e-12);
        MU_ASSERT("mean of two equal references is the reference",
                  fabs(shared.barrier_ref_shared - ref) < 1e-12);
        MU_ASSERT("nothing shared without the other hemisphere", own.barrier_ref_shared == 0.0);
        MU_ASSERT("the reference PBT derives itself is reported",
                  fabs(own.barrier_ref - ref) < 1e-6);
        MU_ASSERT("the same thickness volume",
                  memcmp(own.gmt, shared.gmt, sizeof(float) * nvox) == 0);
        MU_ASSERT("the same central surface",
                  own.n_points == shared.n_points &&
                      memcmp(get_polygons_ptr(own.central)->points,
                             get_polygons_ptr(shared.central)->points,
                             sizeof(Point) * own.n_points) == 0);
        MU_ASSERT("no pial or white surface, no sphere",
                  !shared.pial && !shared.white && !shared.sphere);
        MU_ASSERT("thickness without folding correction is the PBT thickness",
                  memcmp(shared.pbt, shared.thickness, sizeof(double) * shared.n_points) == 0);
    }
    CAT_SurfEstimateResultFree(&own);
    CAT_SurfEstimateResultFree(&shared);
    free(vol);
    nifti_image_free(nim);
}

/* a chain that starts from a surface of an earlier one keeps its mesh and ends
   at the same place, and a stop leaves what was complete */
static void test_initial_and_stop(void)
{
    int n[3] = {64, 64, 64};
    nifti_image *nim = make_nim(n, 1);
    float *vol = fill_volume(nim, sphere_phantom);
    CAT_SurfEstimateOptions opts;
    CAT_SurfEstimateResult first, second, part;
    StepLog log = {0, 0, 1, "", "", NULL};
    polygons_struct *p;
    Point *start;
    int rc, i;

    CAT_SurfEstimateOptionsInit(&opts);
    opts.sphere = 0;
    rc = CAT_SurfEstimate(vol, nim, NULL, NULL, &opts, &first);
    MU_ASSERT("first run", rc == 0);
    if (rc != 0)
        goto done;

    opts.initial = get_polygons_ptr(first.central);
    opts.step = log_step;
    opts.step_data = &log;
    start = (Point *)malloc(sizeof(Point) * first.n_points);
    memcpy(start, opts.initial->points, sizeof(Point) * first.n_points);
    rc = CAT_SurfEstimate(vol, nim, NULL, NULL, &opts, &second);
    MU_ASSERT("run from an initial surface", rc == 0);
    MU_ASSERT("no marching cubes and no reduction",
              strncmp(log.all, "projection-based thickness|deformation|", 39) == 0);
    MU_ASSERT("the initial surface is not changed",
              memcmp(start, get_polygons_ptr(first.central)->points,
                     sizeof(Point) * first.n_points) == 0);
    if (rc == 0)
    {
        p = get_polygons_ptr(second.central);
        MU_ASSERT("its triangles are kept",
                  p->n_points == first.n_points &&
                      memcmp(p->indices, get_polygons_ptr(first.central)->indices,
                             sizeof(int) * 3 * p->n_items) == 0);
        MU_ASSERT("its Euler characteristic", second.euler == 2);
        MU_ASSERT("the same central surface to 0.05 mm",
                  fabs(mean_radius(second.central) - mean_radius(first.central)) < 0.05);
    }
    CAT_SurfEstimateResultFree(&second);
    free(start);

    /* stopped after the thickness was sampled */
    opts.initial = NULL;
    memset(&log, 0, sizeof(log));
    log.order_ok = 1;
    log.stop = "thickness on the surface";
    opts.keep_volumes = 1;
    rc = CAT_SurfEstimate(vol, nim, NULL, NULL, &opts, &part);
    MU_ASSERT("stopped", rc == 4 && log.n_end == 5);
    MU_ASSERT("what was complete is there",
              part.central && part.pbt && part.thickness && part.gmt && part.ppm);
    MU_ASSERT("with the number of its vertices",
              part.central && part.n_points == get_polygons_ptr(part.central)->n_points);
    MU_ASSERT("the rest is not", !part.pial && !part.white && !part.area && !part.qa_done);
    if (part.pbt && part.n_points == first.n_points)
    {
        for (i = 0; i < part.n_points && part.pbt[i] == first.pbt[i]; i++)
            ;
        MU_ASSERT("the values of a full run", i == part.n_points);
    }
    else
        MU_ASSERT("the mesh of a full run", 0);
    CAT_SurfEstimateResultFree(&part);

    /* stopped before there is a surface */
    log.stop = "marching cubes";
    log.last[0] = '\0';
    rc = CAT_SurfEstimate(vol, nim, NULL, NULL, &opts, &part);
    MU_ASSERT("volumes only", rc == 4 && part.gmt && !part.central && part.n_points == 0);
    CAT_SurfEstimateResultFree(&part);

done:
    CAT_SurfEstimateResultFree(&first);
    free(vol);
    nifti_image_free(nim);
}

/* the report: valid text with null for what was not made */
static void test_report(void)
{
    CAT_SurfEstimateResult res;
    const char *file = "test_surfestimate_report.json";
    char text[2048];
    FILE *fp;
    size_t len = 0;

    memset(&res, 0, sizeof(res));
    res.n_points = 10;
    res.euler = 2;
    res.barrier_ref = 2.5;
    res.qa_done = 1;
    res.glued.glued_vertices = 3;
    res.glued.glued_fraction = 0.3;
    res.shape.median = 2.25;
    res.shape.upper_skewness = NAN;
    MU_ASSERT("report written", CAT_SurfEstimateWriteJson(file, &res, "a\"b.nii") == 0);
    fp = fopen(file, "r");
    if (fp)
    {
        len = fread(text, 1, sizeof(text) - 1, fp);
        fclose(fp);
    }
    text[len] = '\0';
    remove(file);
    MU_ASSERT("name escaped", strstr(text, "\"label\": \"a\\\"b.nii\"") != NULL);
    MU_ASSERT("a measure", strstr(text, "\"median_mm\": 2.25,") != NULL);
    MU_ASSERT("an undefined measure is null", strstr(text, "\"upper_skewness\": null") != NULL);
    MU_ASSERT("a missing output is null", strstr(text, "\"area_mm2\": null") != NULL);
    MU_ASSERT("no shared reference", strstr(text, "\"shared\": null") != NULL);
    MU_ASSERT("no sphere", strstr(text, "\"made\": false") != NULL &&
                               strstr(text, "\"registered\": false") != NULL);
    MU_ASSERT("no NaN in it", strstr(text, "nan") == NULL);
    MU_ASSERT("a folder that does not exist",
              CAT_SurfEstimateWriteJson("missing/x.json", &res, NULL) == 1);
}

/* where the inflation gives no spherical map the chain still succeeds, without
   a sphere; on the coarse 6/9 mm shell it does fail at present */
static void test_no_sphere(void)
{
    int n[3] = {64, 64, 64};
    nifti_image *nim = make_nim(n, 1);
    float *vol = fill_volume(nim, sphere_phantom);
    CAT_SurfEstimateOptions opts;
    CAT_SurfEstimateResult res;
    int rc;

    CAT_SurfEstimateOptionsInit(&opts);
    rc = CAT_SurfEstimate(vol, nim, NULL, NULL, &opts, &res);
    MU_ASSERT("succeeds with or without a sphere", rc == 0);
    if (rc == 0)
    {
        MU_ASSERT("a sphere or the flag that there is none",
                  (res.sphere != NULL) != (res.sphere_failed != 0));
        MU_ASSERT("measures of the map either way",
                  res.sphere_map.n_triangles > 0 &&
                      (res.sphere != NULL) == (fabs(res.sphere_map.degree - 1.0) < 1e-3 &&
                                               res.sphere_map.folded < 0.05));
        MU_ASSERT("the surfaces are there either way",
                  res.central && res.pial && res.white && res.thickness && res.area);
    }
    CAT_SurfEstimateResultFree(&res);
    free(vol);
    nifti_image_free(nim);
}

static void test_invalid_input(void)
{
    int n[3] = {16, 16, 16};
    nifti_image *nim = make_nim(n, 1);
    float *vol = fill_volume(nim, sphere_phantom);
    object_struct *obj = create_object(POLYGONS);
    CAT_SurfEstimateOptions opts;
    CAT_SurfEstimateResult res;
    CAT_PbtOptions pbt;

    make_sphere(get_polygons_ptr(obj), 8.0);
    CAT_SurfEstimateOptionsInit(&opts);

    MU_ASSERT("no header", CAT_SurfEstimate(vol, NULL, NULL, NULL, &opts, &res) == 1);
    MU_ASSERT("no volume", CAT_SurfEstimate(NULL, nim, NULL, NULL, &opts, &res) == 1);
    MU_ASSERT("template without its sphere",
              CAT_SurfEstimate(vol, nim, get_polygons_ptr(obj), NULL, &opts, &res) == 1);
    opts.sphere = 0;
    MU_ASSERT("registration without the sphere",
              CAT_SurfEstimate(vol, nim, get_polygons_ptr(obj), get_polygons_ptr(obj),
                               &opts, &res) == 1);
    CAT_SurfEstimateOptionsInit(&opts);
    opts.pre_fwhm = -1.0;
    MU_ASSERT("negative pre-smoothing", CAT_SurfEstimate(vol, nim, NULL, NULL, &opts, &res) == 1);
    CAT_SurfEstimateOptionsInit(&opts);
    opts.barrier_ref_contra = NAN;
    MU_ASSERT("reference not finite", CAT_SurfEstimate(vol, nim, NULL, NULL, &opts, &res) == 1);
    CAT_SurfEstimateOptionsInit(&opts);
    opts.barrier_gmtfactor = 0.0;
    MU_ASSERT("no barrier gate", CAT_SurfEstimate(vol, nim, NULL, NULL, &opts, &res) == 1);
    MU_ASSERT("a failed call leaves an empty result", res.central == NULL && res.pbt == NULL);

    CAT_SurfEstimateOptionsInit(&opts);
    opts.barrier_gmtfactor = CAT_SURFEST_BARRIER_GMTFACTOR_AMAP;
    CAT_SurfEstimatePbtOptions(&opts, &pbt);
    MU_ASSERT("the gate reaches PBT",
              pbt.barrier_gmtfactor == CAT_SURFEST_BARRIER_GMTFACTOR_AMAP);

    delete_object(obj);
    free(vol);
    nifti_image_free(nim);
}

int main(void)
{
    MU_RUN_TEST(test_invalid_input);
    MU_RUN_TEST(test_shell);
    MU_RUN_TEST(test_no_sphere);
    MU_RUN_TEST(test_shared_reference);
    MU_RUN_TEST(test_initial_and_stop);
    MU_RUN_TEST(test_report);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
