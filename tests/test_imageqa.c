/*
 * Unit tests for CAT_ImageQA.c: the quality of an image.
 *
 * The brain is a ball of 1 mm voxels: white matter with a wavy border at about 40 mm,
 * 4 mm of cortex, CSF to 56 mm, and a ventricle of 12 mm.  Noise, a bias field and blur
 * are added to it.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "minunit.h"
#include "CAT_ImageQA.h"

#define QN 120
#define QV ((size_t)QN * QN * QN)

static const int qd[3] = {QN, QN, QN};
static const double qmat[16] = {1, 0, 0, -60, 0, 1, 0, -60, 0, 0, 1, -60, 0, 0, 0, 1};
static const double qvox[3] = {1.0, 1.0, 1.0};

/** \brief A standard normal number, the same ones in every run. */
static double
normal(void)
{
    static unsigned int seed = 7;
    double sum = 0.0;
    int k;

    for (k = 0; k < 12; k++)
    {
        seed = seed * 1103515245u + 12345u;
        sum += ((seed >> 16) & 0x7fff) / 32768.0;
    }
    return sum - 6.0;
}

/** \brief Label map of the brain: partial volumes over a width in mm. */
static void
make_label(float *label, double width)
{
    size_t i;

    for (i = 0; i < QV; i++)
    {
        const double x = (double)(i % QN) - 59.5, y = (double)(i / QN % QN) - 59.5;
        const double z = (double)(i / QN / QN) - 59.5, r = sqrt(x * x + y * y + z * z);
        const double border = 40.0 + 3.0 * sin(x / 4.0) * sin(y / 4.0) * sin(z / 4.0);
        const double at[4] = {r - 12.0, border - r, border + 4.0 - r, 56.0 - r};
        double part[4];
        int k;

        for (k = 0; k < 4; k++)
            part[k] = fmin(fmax(at[k] / width + 0.5, 0.0), 1.0);
        label[i] = (float)(part[3] + part[2] + part[1] * part[0] - (1.0 - part[0]));
    }
}

/** \brief Measure an image of the brain: noise and bias as shares of white matter, blur
 *         in mm. */
static CAT_ImageQAResult
quality(double noise, double bias, double blur)
{
    float *label = (float *)malloc(sizeof(float) * QV), *img = (float *)malloc(sizeof(float) * QV);
    CAT_ImageQAResult r;
    size_t i;

    memset(&r, 0, sizeof(r));
    make_label(img, blur);
    make_label(label, 1.0);
    for (i = 0; i < QV; i++)
    {
        const double x = (double)(i % QN) / QN - 0.5;

        img[i] = (float)(300.0 * img[i] / 3.0 * (1.0 + bias * x) + 300.0 * noise * normal());
    }
    if (CAT_ImageQA(img, label, qd, qmat, qvox, &r))
        r.iqr = -1.0;
    free(label);
    free(img);
    return r;
}

/** \brief Every measure follows what it is there for, and the others do not. */
static void
test_measures_follow_the_image(void)
{
    const CAT_ImageQAResult good = quality(0.02, 0.1, 1.0), noisy = quality(0.08, 0.1, 1.0);
    const CAT_ImageQAResult biased = quality(0.02, 0.6, 1.0), blurred = quality(0.02, 0.1, 4.0);
    int k;

    for (k = 0; k < CAT_QA_N; k++)
        MU_ASSERT("a measure of a good image is missing", isfinite(good.value[k]));
    MU_ASSERT("contrast of equal steps is not a third",
              fabs(good.value[CAT_QA_CONTRAST] - 1.0 / 3.0) < 0.02);
    MU_ASSERT("the voxel size is wrong", fabs(good.value[CAT_QA_RES_RMS] - 1.0) < 1e-9 &&
                                             fabs(good.mark[CAT_QA_RES_RMS] - 2.0) < 1e-9);
    MU_ASSERT("four times the noise is not found",
              fabs(noisy.value[CAT_QA_NCR] / good.value[CAT_QA_NCR] - 4.0) < 0.6);
    MU_ASSERT("noise makes no worse rating", noisy.iqr > good.iqr + 0.5);
    MU_ASSERT("a stronger bias field is not found",
              biased.value[CAT_QA_ICR] > 3.0 * good.value[CAT_QA_ICR]);
    MU_ASSERT("a bias field counts as noise",
              fabs(biased.value[CAT_QA_NCR] / good.value[CAT_QA_NCR] - 1.0) < 0.15);
    MU_ASSERT("blur is not found",
              blurred.value[CAT_QA_RES_ECR] > good.value[CAT_QA_RES_ECR] + 0.02);
}

/** \brief Measure the brain with intensities per tissue; cls: labels up to it are taken as
 *         background, 0 for none. */
static CAT_ImageQAResult
levels(double csf, double gm, double wm, double cls)
{
    const double level[4] = {0.0, csf, gm, wm};
    float *label = (float *)malloc(sizeof(float) * QV), *img = (float *)malloc(sizeof(float) * QV);
    CAT_ImageQAResult r;
    size_t i;

    make_label(label, 1.0);
    for (i = 0; i < QV; i++)
    {
        const int below = (int)fmin(floor(label[i]), 2.0);
        const double part = label[i] - below;

        img[i] = (float)((1.0 - part) * level[below] + part * level[below + 1] +
                         0.02 * (wm - csf) * normal());
        if (label[i] < cls + 0.5)
            label[i] = 0.0f;
    }
    if (CAT_ImageQA(img, label, qd, qmat, qvox, &r))
        r.iqr = -1.0;
    free(label);
    free(img);
    return r;
}

/** \brief CSF below 0, as in MP2RAGE images from -0.5 to 0.5, and no CSF at all. */
static void
test_levels(void)
{
    const CAT_ImageQAResult usual = levels(100.0, 200.0, 300.0, 0.0);
    const CAT_ImageQAResult below = levels(-0.3, 0.0, 0.3, 0.0);
    const CAT_ImageQAResult none = levels(100.0, 200.0, 300.0, 1.0);

    MU_ASSERT("the contrast is not relative to all of the range",
              fabs(below.value[CAT_QA_CONTRAST] - 0.32) < 0.02);
    /* relative to white matter alone, it would be more than three times the usual */
    MU_ASSERT("another noise for CSF below 0",
              fabs(below.value[CAT_QA_NCR] / usual.value[CAT_QA_NCR] - 1.4) < 0.25);
    MU_ASSERT("a label map without CSF is not rated",
              fabs(none.value[CAT_QA_NCR] / usual.value[CAT_QA_NCR] - 1.0) < 0.15 &&
                  isfinite(none.siqr));
}

/** \brief The result does not depend on how the image is stored. */
static void
test_storage_order(void)
{
    static const double turned[16] = {0, 0, 1, -60, -1, 0, 0, 59, 0, 1, 0, -60, 0, 0, 0, 1};
    float *a = (float *)malloc(sizeof(float) * QV), *la = (float *)malloc(sizeof(float) * QV);
    float *b = (float *)malloc(sizeof(float) * QV), *lb = (float *)malloc(sizeof(float) * QV);
    CAT_ImageQAResult ra, rb;
    size_t i;
    int k, same = 1;

    make_label(la, 1.0);
    for (i = 0; i < QV; i++)
        a[i] = (float)(100.0 * la[i] + 5.0 * normal());
    for (i = 0; i < QV; i++) /* voxel (i, j, k) of b lies at (k, 119 - i, j) */
    {
        const size_t p = i % QN, q = i / QN % QN, r = i / QN / QN;
        const size_t j = r + QN * ((QN - 1 - p) + QN * q);

        b[i] = a[j];
        lb[i] = la[j];
    }
    MU_ASSERT("a call failed", !CAT_ImageQA(a, la, qd, qmat, qvox, &ra) &&
                                   !CAT_ImageQA(b, lb, qd, turned, qvox, &rb));
    for (k = 0; k < CAT_QA_N; k++)
        same = same && ra.value[k] == rb.value[k];
    MU_ASSERT("another storage order gives another quality", same);
    free(a);
    free(b);
    free(la);
    free(lb);
}

/** \brief The same brain in smaller voxels: other voxel size, much the same quality; and an
 *         extreme voxel in white matter does not stop it. */
static void
test_fine_voxels(void)
{
    static const double half[16] = {0.5, 0, 0, -30, 0, 0.5, 0, -30, 0, 0, 0.5, -30, 0, 0, 0, 1};
    static const double vox[3] = {0.5, 0.5, 0.5};
    float *label = (float *)malloc(sizeof(float) * QV), *img = (float *)malloc(sizeof(float) * QV);
    CAT_ImageQAResult r;
    size_t i;

    make_label(label, 1.0);
    for (i = 0; i < QV; i++)
        img[i] = (float)(100.0 * label[i] + 5.0 * normal());
    MU_ASSERT("voxels of 0.5 mm", !CAT_ImageQA(img, label, qd, half, vox, &r) &&
                                      r.value[CAT_QA_RES_RMS] == 0.5 &&
                                      r.mark[CAT_QA_RES_RMS] == 1.0 && isfinite(r.siqr) &&
                                      fabs(r.value[CAT_QA_CONTRAST] - 1.0 / 3.0) < 0.03);
    img[QV / 2 + QN / 2 + 20 * QN * QN] = 1e30f;
    MU_ASSERT("a voxel of 1e30", !CAT_ImageQA(img, label, qd, qmat, qvox, &r));
    free(label);
    free(img);
}

/** \brief An image without a brain has a voxel size and nothing else; null in JSON. */
static void
test_nothing_to_measure(void)
{
    float *zero = (float *)calloc(QV, sizeof(float));
    char text[1024] = "";
    CAT_ImageQAResult r;
    FILE *fp = tmpfile();
    size_t len;

    MU_ASSERT("an empty label map is refused", !CAT_ImageQA(zero, zero, qd, qmat, qvox, &r));
    MU_ASSERT("something was measured without a brain",
              isnan(r.value[CAT_QA_NCR]) && isnan(r.mark[CAT_QA_NCR]) &&
                  isnan(r.value[CAT_QA_FEC]) && r.value[CAT_QA_RES_RMS] == 1.0);
    MU_ASSERT("no temporary file", fp != NULL);
    CAT_ImageQAWriteJson(fp, &r);
    rewind(fp);
    len = fread(text, 1, sizeof(text) - 1, fp);
    text[len] = '\0';
    fclose(fp);
    MU_ASSERT("what is missing is not null",
              strstr(text, "\"NCR\": {\"value\": null, \"mark\": null}") != NULL &&
                  strstr(text, "nan") == NULL);
    MU_ASSERT("the voxel size has no mark",
              strstr(text, "\"res_RMS\": {\"value\": 1.0000, \"mark\": 2.00}") != NULL);
    MU_ASSERT("the voxel size alone is a rating",
              strstr(text, "\"IQR\": {\"value\": null, \"grade\": \"NA\"}") != NULL);
    r.iqr = 2.0;
    r.siqr = 0.2;
    rewind(fp = tmpfile());
    CAT_ImageQAWriteJson(fp, &r);
    rewind(fp);
    text[fread(text, 1, sizeof(text) - 1, fp)] = '\0';
    fclose(fp);
    MU_ASSERT("a mark of 2 is not B, or one below 1 not A+",
              strstr(text, "\"IQR\": {\"value\": 2.00, \"grade\": \"B\"}") != NULL &&
                  strstr(text, "\"SIQR\": {\"value\": 0.20, \"grade\": \"A+\"}") != NULL);
    MU_ASSERT("NULL is taken", CAT_ImageQA(NULL, zero, qd, qmat, qvox, &r) == 1);
    free(zero);
}

int main(void)
{
    MU_RUN_TEST(test_measures_follow_the_image);
    MU_RUN_TEST(test_levels);
    MU_RUN_TEST(test_fine_voxels);
    MU_RUN_TEST(test_storage_order);
    MU_RUN_TEST(test_nothing_to_measure);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
