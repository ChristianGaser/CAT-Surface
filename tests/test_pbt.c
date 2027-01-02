#include "minunit.h"
#include "CAT_VolPbt.h"

#include <stdlib.h>
#include <math.h>

#define THICKNESS 3.0 /* mm */
#define VOXEL 0.5     /* mm */
#define MASK 5.0      /* voxels */

/* Label from the signed distance to a border in voxels: a ramp of one voxel. */
static double
ramp(double d)
{
    return d <= -0.5 ? 0.0 : (d >= 0.5 ? 1.0 : d + 0.5);
}

/* A shell of grey matter around a ball of white matter, both borders with
   partial volumes; fold > 0 gives the ball bumps of that amplitude in voxels.
   Beyond MASK voxels of CSF the label is 0, as outside of the brain mask in a
   hemisphere map of T1Prep or CAT_VolSegment. */
static float *
shell(const int d[3], double radius, double fold)
{
    const double pi = 3.14159265358979323846;
    float *p = (float *)malloc(sizeof(float) * (size_t)(d[0] * d[1] * d[2]));
    int x, y, z;

    if (!p)
        return NULL;
    for (z = 0; z < d[2]; z++)
        for (y = 0; y < d[1]; y++)
            for (x = 0; x < d[0]; x++)
            {
                const double cx = x - 0.5 * (d[0] - 1), cy = y - 0.5 * (d[1] - 1),
                             cz = z - 0.5 * (d[2] - 1);
                const double r = sqrt(cx * cx + cy * cy + cz * cz);
                const double w = radius + fold * sin(cx * pi / 12.0) *
                                              sin(cy * pi / 12.0) * sin(cz * pi / 12.0);

                p[x + d[0] * (y + d[1] * z)] =
                    r > w + THICKNESS / VOXEL + MASK
                        ? 0.0f
                        : (float)(1.0 + ramp(w - r) + ramp(w + THICKNESS / VOXEL - r));
            }
    return p;
}

/* The volume with n[] voxels of background on both sides of every axis. */
static float *
pad(const float *in, const int d[3], const int n[3], int e[3])
{
    float *out;
    int i, x, y, z;

    for (i = 0; i < 3; i++)
        e[i] = d[i] + 2 * n[i];
    out = (float *)malloc(sizeof(float) * (size_t)(e[0] * e[1] * e[2]));
    if (!out)
        return NULL;
    for (i = 0; i < e[0] * e[1] * e[2]; i++)
        out[i] = 1.0f;
    for (z = 0; z < d[2]; z++)
        for (y = 0; y < d[1]; y++)
            for (x = 0; x < d[0]; x++)
                out[x + n[0] + e[0] * (y + n[1] + e[1] * (z + n[2]))] =
                    in[x + d[0] * (y + d[1] * z)];
    return out;
}

/* Mean thickness of the band (label 1.5 to 2.5), negative on error. */
static double
mean_gmt(const float *lab, int d[3], int barrier)
{
    const int n = d[0] * d[1] * d[2];
    double vx[3] = {VOXEL, VOXEL, VOXEL}, sum = 0.0;
    float *gmt = (float *)malloc(sizeof(float) * (size_t)n);
    float *ppm = (float *)malloc(sizeof(float) * (size_t)n);
    CAT_PbtOptions opts;
    long k = 0;
    int i;

    CAT_PbtOptionsInit(&opts);
    opts.sulcal_barrier = barrier;
    opts.correct_thickness = 0.0;
    if (gmt && ppm && CAT_VolComputePbt(lab, gmt, ppm, NULL, NULL, d, vx, &opts) == 0)
    {
        for (i = 0; i < n; i++)
            if (lab[i] > 1.5f && lab[i] < 2.5f)
            {
                sum += gmt[i];
                k++;
            }
    }
    free(gmt);
    free(ppm);
    return k > 0 ? sum / (double)k : -1.0;
}

/* Background around the brain is not part of it: one voxel more on both sides
   of an axis must not move the thickness.  Until the ORNLM filter was taken
   out of projection_based_thickness() it did, by up to 0.12 mm in a hemisphere
   and by 0.018 mm here: the filter left a pattern of two voxels in the raw
   thickness, and the subsampled median reads every fourth voxel of it where a
   dimension can be divided by four, as here before the padding, and voxels of
   all positions where it cannot. */
static void
test_padding(void)
{
    static const int one[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    int d[3] = {96, 96, 96}, e[3], axis, barrier;
    float *lab = shell(d, 30.0, 4.0), *p;
    double ref, moved;

    MU_ASSERT("alloc", lab != NULL);
    if (!lab)
        return;
    for (barrier = 0; barrier < 2; barrier++)
    {
        ref = mean_gmt(lab, d, barrier);
        MU_ASSERT("thickness", ref > 1.0 && ref < 5.0);
        for (axis = 0; axis < 3; axis++)
        {
            p = pad(lab, d, one[axis], e);
            MU_ASSERT("alloc", p != NULL);
            if (!p)
                break;
            moved = mean_gmt(p, e, barrier) - ref;
            free(p);
            printf("  padding of axis %d, barrier %d: %+.5f mm of %.3f\n", axis,
                   barrier, moved, ref);
            MU_ASSERT("a voxel of background leaves the thickness where it is",
                      fabs(moved) < 0.002);
        }
    }
    free(lab);
}

/* A shell of known thickness, without the additive correction. */
static void
test_known_thickness(void)
{
    int d[3] = {68, 68, 68};
    float *lab = shell(d, 20.0, 0.0);
    double t;

    MU_ASSERT("alloc", lab != NULL);
    if (!lab)
        return;
    t = mean_gmt(lab, d, 0);
    printf("  shell of %.1f mm: %.3f mm\n", THICKNESS, t);
    MU_ASSERT("the thickness of the shell", fabs(t - THICKNESS) < 0.3);
    free(lab);
}

/* Outside of the brain mask a label map holds 0 or CSF; the two are the same.
   The scale of the orientation field, taken from the strongest edges of the
   volume, used to see the edge of the mask, which moved the thickness of a
   hemisphere by up to 0.007 mm with a voxel of padding in z. */
static void
test_outside_is_csf(void)
{
    int d[3] = {68, 68, 68}, i, n = 0;
    float *lab = shell(d, 20.0, 3.0);
    double zero, csf;

    MU_ASSERT("alloc", lab != NULL);
    if (!lab)
        return;
    zero = mean_gmt(lab, d, 1);
    for (i = 0; i < d[0] * d[1] * d[2]; i++)
        if (lab[i] < 1.0f)
        {
            lab[i] = 1.0f;
            n++;
        }
    csf = mean_gmt(lab, d, 1);
    printf("  %d voxels outside, label 0: %.5f mm, label 1: %.5f mm\n", n, zero, csf);
    MU_ASSERT("there is an outside", n > 1000);
    MU_ASSERT("label 0 is CSF", zero > 1.0 && zero == csf);
    free(lab);
}

/* A label map without thickness is an error, not the end of the process: T1Prep
   runs PBT in its own.  The single white matter voxel passes the first check and
   is removed by the median filter of the distance estimation. */
static void
test_no_white_matter(void)
{
    int d[3] = {24, 24, 24}, i, x, y, z;
    const int n = d[0] * d[1] * d[2];
    double vx[3] = {VOXEL, VOXEL, VOXEL};
    float *lab = (float *)malloc(sizeof(float) * (size_t)n);
    float *gmt = (float *)malloc(sizeof(float) * (size_t)n);
    float *ppm = (float *)malloc(sizeof(float) * (size_t)n);
    CAT_PbtOptions opts;

    MU_ASSERT("alloc", lab && gmt && ppm);
    if (lab && gmt && ppm)
    {
        for (i = 0; i < n; i++)
        {
            x = i % d[0] - 12;
            y = (i / d[0]) % d[1] - 12;
            z = i / (d[0] * d[1]) - 12;
            lab[i] = x * x + y * y + z * z < 64 ? 2.0f : 1.0f;
        }
        lab[12 + d[0] * (12 + d[1] * 12)] = 3.0f;
        CAT_PbtOptionsInit(&opts);
        MU_ASSERT("PBT returns an error",
                  CAT_VolComputePbt(lab, gmt, ppm, NULL, NULL, d, vx, &opts) != 0);
        for (i = 0; i < n; i++)
            lab[i] = 2.0f;
        MU_ASSERT("and so does the projection",
                  projection_based_thickness(lab, ppm, ppm, gmt, d, vx) == -1);
        MU_ASSERT("also without an output",
                  projection_based_thickness(lab, ppm, ppm, NULL, d, vx) == -1);
    }
    free(lab);
    free(gmt);
    free(ppm);
}

/* The regional gate is released when there is no collision to apply it to.  Only
   LeakSanitizer sees that it was not (the sanitizers job of ci.yml). */
static void
test_regional_gate_without_collision(void)
{
    int d[3] = {40, 40, 40};
    const int n = d[0] * d[1] * d[2];
    double vx[3] = {VOXEL, VOXEL, VOXEL};
    float *lab = shell(d, 9.0, 0.0);
    float *gmt = (float *)malloc(sizeof(float) * (size_t)n);
    float *ppm = (float *)malloc(sizeof(float) * (size_t)n);
    CAT_PbtOptions opts;

    MU_ASSERT("alloc", lab && gmt && ppm);
    if (lab && gmt && ppm)
    {
        CAT_PbtOptionsInit(&opts);
        opts.sulcal_barrier = 1;
        opts.barrier_local = 10.0;
        opts.barrier_q = 0.0;
        MU_ASSERT("PBT runs without a collision",
                  CAT_VolComputePbt(lab, gmt, ppm, NULL, NULL, d, vx, &opts) == 0);
    }
    free(lab);
    free(gmt);
    free(ppm);
}

int main(void)
{
    MU_RUN_TEST(test_padding);
    MU_RUN_TEST(test_outside_is_csf);
    MU_RUN_TEST(test_known_thickness);
    MU_RUN_TEST(test_no_white_matter);
    MU_RUN_TEST(test_regional_gate_without_collision);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
