/* Code that lives in the tools themselves and not in libCAT: runs them on
   phantoms, as a user does.  PROGS_DIR is the build directory of the tools (set
   by tests/Makefile.am). */

#include "minunit.h"

#include <bicpl.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>

#include "CAT_NiftiLib.h"
#include "CAT_Surf.h"
#include "CAT_SurfaceIO.h"

/* A cortex of 8 mm between spheres of 6 mm (white) and 14 mm (pial); the
   volume holds the distance to the centre, so a value is the radius at which
   the tool sampled. */
#define R_PIAL 14.0
#define R_WHITE 6.0
#define R_CENTRAL 10.0
#define N_TRIANGLES 5120

#define SURF "test_tools_s.gii"
#define RADIUS "test_tools_r.nii"
#define THICK "test_tools_thick.txt"
#define ANNOT "test_tools.annot"
#define OUT "test_tools_out"

/** \brief Run a tool of PROGS_DIR without its output; returns its exit status. */
static int
run(const char *tool, const char *args)
{
    const char *dir = getenv("PROGS_DIR");
    char cmd[2048];
    int rc;

    (void)snprintf(cmd, sizeof(cmd), "\"%s/%s\" %s > test_tools.log 2>&1",
                   dir ? dir : "../Progs", tool, args);
    rc = system(cmd);
    remove("test_tools.log");
    return (rc != -1 && WIFEXITED(rc)) ? WEXITSTATUS(rc) : -1;
}

/** \brief Minimum, maximum and mean of a file of values; returns their number. */
static int
value_range(const char *file, double *low, double *high, double *mean)
{
    double *v = NULL;
    int i, n = 0;

    *low = *high = *mean = NAN;
    if (input_values_any_format((char *)file, &n, &v) != OK || n <= 0)
        return 0;
    *low = *high = v[0];
    *mean = 0.0;
    for (i = 0; i < n; i++)
    {
        *low = v[i] < *low ? v[i] : *low;
        *high = v[i] > *high ? v[i] : *high;
        *mean += v[i] / n;
    }
    free(v);
    return n;
}

/** \brief Write the sphere, its thickness, the volume and an atlas of 75 regions. */
static int
write_phantom(void)
{
    enum { N = 80, N_LABELS = 75 };
    int dims[3] = {N, N, N}, i, k, n, ok, *label;
    double vox[3] = {0.5, 0.5, 0.5}, *thick, c;
    float *vol = (float *)malloc(sizeof(float) * N * N * N);
    ATABLE *table = (ATABLE *)calloc(N_LABELS, sizeof(ATABLE));
    nifti_image nim;
    object_struct *object = create_object(POLYGONS);
    polygons_struct *p = get_polygons_ptr(object);
    Point centre;

    fill_Point(centre, 0.0, 0.0, 0.0);
    create_tetrahedral_sphere(&centre, R_CENTRAL, R_CENTRAL, R_CENTRAL, N_TRIANGLES, p);
    compute_polygon_normals(p);
    n = p->n_points;
    thick = (double *)malloc(sizeof(double) * (size_t)n);
    label = (int *)malloc(sizeof(int) * (size_t)n);
    if (!vol || !table || !thick || !label)
        return 0;

    for (i = 0; i < N_LABELS; i++)
    {
        (void)sprintf(table[i].name, "G_and_S_of_a_region_%02d", i);
        table[i].r = i + 1;
        table[i].annotation = i + 1;
    }
    for (i = 0; i < n; i++)
    {
        thick[i] = R_PIAL - R_WHITE;
        label[i] = table[i % N_LABELS].annotation;
    }
    init_nifti_header(&nim);
    nim.sform_code = 1;
    for (k = 0; k < 3; k++)
    {
        nim.sto_xyz.m[k][k] = (float)vox[k];
        nim.sto_xyz.m[k][3] = (float)(-vox[k] * (N - 1) / 2.0);
    }
    for (i = 0; i < N * N * N; i++)
    {
        double r2 = 0.0;

        for (k = 0; k < 3; k++)
        {
            c = (k == 0 ? i % N : k == 1 ? (i / N) % N : i / (N * N)) - (N - 1) / 2.0;
            r2 += c * c * vox[k] * vox[k];
        }
        vol[i] = (float)sqrt(r2);
    }

    ok = write_nifti_float(RADIUS, vol, DT_FLOAT32, 1.0, dims, vox, &nim) &&
         output_graphics_any_format(SURF, ASCII_FORMAT, 1, &object, NULL) == OK &&
         output_values_any_format(THICK, n, thick, TYPE_DOUBLE) == OK &&
         write_annotation_table(ANNOT, n, label, N_LABELS, table) == OK;
    free(nim.fname);
    free(nim.iname);
    free(vol);
    free(table);
    free(thick);
    free(label);
    delete_object(object);
    return ok;
}

/**
 * \brief The equi-volume layers of CAT_Vol2Surf lie where the volume is halved.
 *
 * The pial surface of a gyrus is larger than the white one, so the layer with
 * half of the volume on either side lies nearer to it than the middle.  The
 * tool had the two areas the wrong way round and went to the other side.
 */
static void
test_equivolume(void)
{
    const double ap = R_PIAL * R_PIAL, aw = R_WHITE * R_WHITE;
    /* volume fraction f from the pial surface, for an area that changes
       linearly from one surface to the other */
    const double at[5] = {-0.5, -0.25, 0.0, 0.25, 0.5};
    double low, high, mean, f, depth, expected;
    char args[512];
    int i;

    for (i = 0; i < 5; i++)
    {
        f = at[i] + 0.5;
        depth = (sqrt(f * aw * aw + (1.0 - f) * ap * ap) - ap) / (aw - ap);
        expected = R_PIAL - depth * (R_PIAL - R_WHITE);
        (void)snprintf(args, sizeof(args),
                       "-equivolume -avg -steps 1 -start %g -end %g -thickness %s %s %s %s.txt",
                       at[i], at[i], THICK, SURF, RADIUS, OUT);
        MU_ASSERT("CAT_Vol2Surf -equivolume runs", run("CAT_Vol2Surf", args) == 0);
        MU_ASSERT("... and writes values", value_range(OUT ".txt", &low, &high, &mean) > 0);
        if (!(fabs(mean - expected) < 0.1))
            printf("  at %g: radius %.2f mm instead of %.2f mm\n", at[i], mean, expected);
        MU_ASSERT("the layer halves the volume as it should", fabs(mean - expected) < 0.1);
    }
    remove(OUT ".txt");
}

/** \brief -range limits the single layers of -multi on both sides. */
static void
test_multi_range(void)
{
    double low, high, mean;

    MU_ASSERT("CAT_Vol2Surf -multi runs",
              run("CAT_Vol2Surf", "-multi -range 9.5 10.5 -steps 2 -start -1 -end 1 " SURF
                                  " " RADIUS " " OUT ".txt") == 0);
    MU_ASSERT("the outer layer is limited from above",
              value_range(OUT "_ed-1.00.txt", &low, &high, &mean) > 0 && high <= 10.5);
    MU_ASSERT("the inner layer is limited from below",
              value_range(OUT "_ed1.00.txt", &low, &high, &mean) > 0 && low >= 9.5);
    remove(OUT "_ed-1.00.txt");
    remove(OUT "_ed1.00.txt");
}

/**
 * \brief The table of CAT_Vol2Surf -annot has a row per volume, however long it is.
 *
 * The values of each volume were written over the open file, which destroyed
 * it from its 4096th byte on.
 */
static void
test_roi_table(void)
{
    char args[512] = "-avg -steps 1 -start 0 -end 0 -annot " ANNOT " -sphere-src " SURF
                     " -sphere-trg " SURF " " SURF;
    int i, c, rows = 0, nul = 0, commas = 0;
    long size = 0;
    char head[6] = "";
    FILE *fp;

    for (i = 0; i < 6; i++)
        strcat(args, " " RADIUS);
    strcat(args, " " OUT ".csv");
    MU_ASSERT("CAT_Vol2Surf -annot runs", run("CAT_Vol2Surf", args) == 0);
    fp = fopen(OUT ".csv", "rb");
    MU_ASSERT("... and writes a table", fp != NULL);
    if (!fp)
        return;
    while ((c = getc(fp)) != EOF)
    {
        if (size < 5)
            head[size] = (char)c;
        size++;
        rows += c == '\n';
        nul += c == 0;
        commas += c == ',';
    }
    fclose(fp);
    MU_ASSERT("the table is longer than a buffer", size > 4096);
    MU_ASSERT("it begins with its header", strcmp(head, "File,") == 0);
    MU_ASSERT("a header and one row per volume", rows == 7 && nul == 0);
    MU_ASSERT("75 columns in every row", commas == 7 * 75);
    remove(OUT ".csv");
}

/** \brief A result that could not be made or written is no success. */
static void
test_exit_status(void)
{
#define BBR "-no-vol-reg -t2 -grid-steps 1 -max-iter 2 -lh " SURF " "
#define VOL_OUT RADIUS " " OUT ".mat"
    double five[5] = {1, 1, 1, 1, 1};

    MU_ASSERT("CAT_SurfAverage writes an average",
              run("CAT_SurfAverage", "-avg " OUT ".gii " SURF " " SURF) == 0);
    MU_ASSERT("... and fails if it cannot",
              run("CAT_SurfAverage", "-avg no_such_directory/a.gii " SURF " " SURF) != 0);
    remove(OUT ".gii");

    MU_ASSERT("CAT_SurfBBReg registers", run("CAT_SurfBBReg", BBR VOL_OUT) == 0);
    MU_ASSERT("... takes one label and thickness per vertex",
              run("CAT_SurfBBReg", BBR "-lh-label " THICK " -lh-thickness " THICK " " VOL_OUT) == 0);
    MU_ASSERT("... fails without the label file it was given",
              run("CAT_SurfBBReg", BBR "-lh-label no_such_file.txt " VOL_OUT) != 0);
    MU_ASSERT("write five values",
              output_values_any_format(OUT ".txt", 5, five, TYPE_DOUBLE) == OK);
    MU_ASSERT("... fails with a label file of another surface",
              run("CAT_SurfBBReg", BBR "-lh-label " OUT ".txt " VOL_OUT) != 0);
    MU_ASSERT("... fails with a thickness file of another surface",
              run("CAT_SurfBBReg", BBR "-lh-thickness " OUT ".txt " VOL_OUT) != 0);
    MU_ASSERT("... fails if -output-volume cannot be written",
              run("CAT_SurfBBReg", BBR "-output-volume no_such_directory/v.nii " VOL_OUT) != 0);
    MU_ASSERT("... also without a surface",
              run("CAT_SurfBBReg", "-vol-reg-levels 1 -vol-reg-iter 1 -ref " RADIUS
                                   " -output-volume no_such_directory/v.nii " VOL_OUT) != 0);
    remove(OUT ".txt");
    remove(OUT ".mat");
#undef BBR
#undef VOL_OUT
}

/** \brief Centre of mass of a volume in the world space of its header. */
static int
centre_of_mass(const char *file, double com[3])
{
    float *v = NULL;
    nifti_image *nim = read_nifti_float(file, &v, 0);
    double sum = 0.0;
    int x, y, z, k;

    if (!nim)
        return 0;
    com[0] = com[1] = com[2] = 0.0;
    for (z = 0; z < nim->nz; z++)
        for (y = 0; y < nim->ny; y++)
            for (x = 0; x < nim->nx; x++)
            {
                const double w = v[x + nim->nx * (y + nim->ny * z)];

                for (k = 0; k < 3; k++)
                    com[k] += w * (nim->sto_xyz.m[k][0] * x + nim->sto_xyz.m[k][1] * y +
                                   nim->sto_xyz.m[k][2] * z + nim->sto_xyz.m[k][3]);
                sum += w;
            }
    for (k = 0; k < 3; k++)
        com[k] /= sum;
    nifti_image_free(nim);
    free(v);
    return sum > 0.0;
}

/**
 * \brief The header of CAT_VolThicknessPbt -downsample describes its voxels.
 *
 * It held the resolution asked for, but the samples divide the volume evenly:
 * they were up to 1 mm from where it said.  Anisotropic voxels with exchanged
 * axes: the matrix was scaled by rows instead of columns.
 */
static void
test_downsample(void)
{
    int d[3] = {62, 51, 48}, i, k;
    const int n = d[0] * d[1] * d[2];
    double vox[3] = {0.5, 0.6, 0.7}, full[3], small[3], r, c;
    float *lab = (float *)malloc(sizeof(float) * (size_t)n);
    nifti_image nim;

    MU_ASSERT("alloc", lab != NULL);
    if (!lab)
        return;
    for (i = 0; i < n; i++)
    {
        r = 0.0;
        for (k = 0; k < 3; k++)
        {
            c = (k == 0 ? i % d[0] : k == 1 ? (i / d[0]) % d[1] : i / (d[0] * d[1]));
            c = (c - (d[k] - 1) / 2.0) * vox[k];
            r += c * c;
        }
        r = sqrt(r);
        lab[i] = r < 7.0 ? 3.0f : (r < 10.0 ? 2.0f : 1.0f);
    }
    /* the first voxel axis runs along world y, the second along world x */
    init_nifti_header(&nim);
    nim.sform_code = 1;
    memset(&nim.sto_xyz, 0, sizeof(nim.sto_xyz));
    nim.sto_xyz.m[1][0] = (float)vox[0];
    nim.sto_xyz.m[0][1] = (float)vox[1];
    nim.sto_xyz.m[2][2] = (float)vox[2];
    nim.sto_xyz.m[3][3] = 1.0f;
    MU_ASSERT("the label map is written",
              write_nifti_float("test_tools_lab.nii", lab, DT_FLOAT32, 1.0, d, vox, &nim));
    free(nim.fname);
    free(nim.iname);
    free(lab);

    MU_ASSERT("CAT_VolThicknessPbt runs",
              run("CAT_VolThicknessPbt", "-no-bvc test_tools_lab.nii test_tools_gmt.nii "
                                         "test_tools_ppm.nii") == 0 &&
                  centre_of_mass("test_tools_ppm.nii", full));
    MU_ASSERT("... and with -downsample",
              run("CAT_VolThicknessPbt", "-no-bvc -downsample 1 test_tools_lab.nii "
                                         "test_tools_gmt.nii test_tools_ppm.nii") == 0 &&
                  centre_of_mass("test_tools_ppm.nii", small));
    for (k = 0; k < 3; k++)
    {
        if (!(fabs(full[k] - small[k]) < 0.05))
            printf("  axis %d: %.2f mm instead of %.2f mm\n", k, small[k], full[k]);
        MU_ASSERT("the ball stays where it is", fabs(full[k] - small[k]) < 0.05);
    }
    remove("test_tools_lab.nii");
    remove("test_tools_gmt.nii");
    remove("test_tools_ppm.nii");
}

int main(void)
{
    /* the tools leave what they still hold at the end to the system; the other
       checks of AddressSanitizer stay on for them */
    setenv("ASAN_OPTIONS", "detect_leaks=0", 1);

    if (!write_phantom())
    {
        printf("the phantom could not be written\n");
        return 1;
    }
    MU_RUN_TEST(test_equivolume);
    MU_RUN_TEST(test_multi_range);
    MU_RUN_TEST(test_roi_table);
    MU_RUN_TEST(test_exit_status);
    MU_RUN_TEST(test_downsample);
    remove(SURF);
    remove(RADIUS);
    remove(THICK);
    remove(ANNOT);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
