#include "minunit.h"
#include "CAT_UnifiedSeg.h"

#include <stdio.h>

#include "useg_phantom.h"

/* The bias field from a label map (CAT_UnifiedSegBias()), on the head phantom
   of the segmentation tests at 2.2 mm, whose field and classes are known. */

#define NX 82
#define NY 95
#define NZ 82
#define VOX 2.2
#define N ((size_t)NX * NY * NZ)

static const int D[3] = {NX, NY, NZ};
static const double V[3] = {VOX, VOX, VOX};
static float *img, *label, *field, *truth; /* truth: the field to divide by */

/* The image with its field, the label map with partial volumes, and the true
   field. */
static void
make_phantom(void)
{
    double M[16], s[3], t[3], p[NCLS];
    size_t v;

    img = (float *)malloc(sizeof(float) * N);
    label = (float *)malloc(sizeof(float) * N);
    field = (float *)malloc(sizeof(float) * N);
    truth = (float *)malloc(sizeof(float) * N);
    grid_matrix(NX, NY, NZ, VOX, M);
    make_image_on(img, NULL, 1.5, 1, D, M);
    for (v = 0; v < N; v++)
    {
        s[0] = M[0] * (double)(v % NX) + M[3];
        s[1] = M[5] * (double)(v / NX % NY) + M[7];
        s[2] = M[10] * (double)(v / ((size_t)NX * NY)) + M[11];
        to_template(s, t);
        phantom(t[0], t[1], t[2], p);
        label[v] = (float)(2.0 * p[0] + 3.0 * p[1] + p[2]);
        truth[v] = (float)exp(log_bias(s));
    }
}

/* Coefficient of variation of f times g (NULL: 1) where the label is at least
   lowest. */
static double
variation(const float *f, const float *g, float lowest)
{
    double n = 0.0, m = 0.0, q = 0.0;
    size_t v;

    for (v = 0; v < N; v++)
        if (label[v] >= lowest)
        {
            const double x = (double)f[v] * (g ? g[v] : 1.0f);

            n += 1.0;
            m += x;
            q += x * x;
        }
    m /= n;
    return sqrt(q / n - m * m) / m;
}

/* Largest relative difference of two fields in the brain. */
static double
difference(const float *a, const float *b)
{
    double d = 0.0;
    size_t v;

    for (v = 0; v < N; v++)
        if (label[v] >= 1.0f && fabs((double)a[v] / b[v] - 1.0) > d)
            d = fabs((double)a[v] / b[v] - 1.0);
    return d;
}

static void
test_field(void)
{
    float *corr = (float *)malloc(sizeof(float) * N), *f1 = (float *)malloc(sizeof(float) * N);
    size_t v;

    MU_ASSERT("the phantom has a field", variation(truth, NULL, 1) > 0.1);
    MU_ASSERT("bias", CAT_UnifiedSegBias(img, label, D, V, CAT_USEG_LABEL_FWHM, 0, corr,
                                         field) == 0);
    MU_ASSERT("the field in white matter", variation(field, truth, 2.9f) < 0.006);
    MU_ASSERT("the field in grey matter", variation(field, truth, 2.0f) < 0.02);
    /* CSF lies up to 17 mm from the white matter of this phantom */
    MU_ASSERT("the field in the brain", variation(field, truth, 1.0f) < 0.05);
    for (v = 0; v < N; v++)
        MU_ASSERT("corrected is not the image times the field", corr[v] == img[v] * field[v]);

    /* threads, the outputs one by one, and in place */
    MU_ASSERT("bias", CAT_UnifiedSegBias(img, label, D, V, CAT_USEG_LABEL_FWHM, 3, NULL, f1) == 0);
    MU_ASSERT("the number of threads matters", !memcmp(field, f1, sizeof(float) * N));
    memcpy(f1, img, sizeof(float) * N);
    MU_ASSERT("bias", CAT_UnifiedSegBias(f1, label, D, V, CAT_USEG_LABEL_FWHM, 1, f1, NULL) == 0);
    MU_ASSERT("in place", !memcmp(corr, f1, sizeof(float) * N));

    /* the scale of the image does not matter, and is kept */
    for (v = 0; v < N; v++)
        f1[v] = 1000.0f * img[v];
    MU_ASSERT("bias", CAT_UnifiedSegBias(f1, label, D, V, CAT_USEG_LABEL_FWHM, 0, NULL, corr) == 0);
    MU_ASSERT("the scale of the image matters", difference(corr, field) < 1e-3);
    free(corr);
    free(f1);
}

/* Vessels labelled white matter, a wrong label, and voxels without a usable
   value. */
static void
test_outliers(void)
{
    float *x = (float *)malloc(sizeof(float) * N), *l = (float *)malloc(sizeof(float) * N);
    float *f = (float *)malloc(sizeof(float) * N), *corr = (float *)malloc(sizeof(float) * N);
    size_t v, nan = N, neg = N;

    memcpy(x, img, sizeof(float) * N);
    memcpy(l, label, sizeof(float) * N);
    for (v = 0; v < N; v++)
    {
        if (label[v] > 2.95f && v % 20 == 0) x[v] *= 1.6f;
        if (label[v] < 2.05f && label[v] > 1.95f && v % 40 == 0) l[v] = 3.0f;
        if (label[v] > 2.95f && v % 20 == 7) nan = v;
        if (label[v] > 2.95f && v % 20 == 9) neg = v;
    }
    x[nan] = NAN;
    x[neg] = -5.0f;
    MU_ASSERT("bias", CAT_UnifiedSegBias(x, l, D, V, CAT_USEG_LABEL_FWHM, 0, corr, f) == 0);
    MU_ASSERT("outliers move the field", difference(f, field) < 0.015);
    MU_ASSERT("not a number", corr[nan] == 0.0f && isfinite(f[nan]));
    MU_ASSERT("negative", corr[neg] == -5.0f * f[neg]);
    free(x);
    free(l);
    free(f);
    free(corr);
}

static void
test_errors(void)
{
    const int flat[3] = {NX, 1, NZ};
    const double bad[3] = {VOX, 0.0, VOX};
    float *l = (float *)calloc(N, sizeof(float)), *f = (float *)malloc(sizeof(float) * N);
    float *corr = (float *)malloc(sizeof(float) * N);

    MU_ASSERT("no output", CAT_UnifiedSegBias(img, label, D, V, 30, 0, NULL, NULL) == 1);
    MU_ASSERT("one slice", CAT_UnifiedSegBias(img, label, flat, V, 30, 0, NULL, f) == 1);
    MU_ASSERT("voxel size", CAT_UnifiedSegBias(img, label, D, bad, 30, 0, NULL, f) == 1);
    MU_ASSERT("too narrow", CAT_UnifiedSegBias(img, label, D, V, 1.0, 0, NULL, f) == 1);
    MU_ASSERT("not a number", CAT_UnifiedSegBias(img, label, D, V, NAN, 0, NULL, f) == 1);
    l[N / 2] = 3.0f; /* 0.01 ml */
    MU_ASSERT("no white matter", CAT_UnifiedSegBias(img, l, D, V, 30, 0, corr, f) == 3);
    MU_ASSERT("is left as it is", f[0] == 1.0f && !memcmp(corr, img, sizeof(float) * N));
    free(l);
    free(f);
    free(corr);
}

int
main(void)
{
    make_phantom();
    MU_RUN_TEST(test_field);
    MU_RUN_TEST(test_outliers);
    MU_RUN_TEST(test_errors);
    free(img);
    free(label);
    free(field);
    free(truth);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
