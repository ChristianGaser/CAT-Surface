#include "minunit.h"
#include "CAT_Las.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* phantom                                                             */
/* ------------------------------------------------------------------ */

#define NX 72
#define NY 72
#define NZ 60
#define NVOX (NX * NY * NZ)

static const int dims[3] = {NX, NY, NZ};
static const double vx[3] = {1.5, 1.5, 1.5};

#define T_CSF 100.0
#define T_GM 300.0
#define T_WM 400.0

static unsigned int rng_state;

static double
urand(void)
{
    rng_state = rng_state * 1664525u + 1013904223u;
    return (double)(rng_state >> 8) / 16777216.0;
}

static double
nrand(void)
{
    const double u = urand() + 1e-12, v = urand();

    return sqrt(-2.0 * log(u)) * cos(6.283185307179586 * v);
}

/* label of a ball: white matter inside r0, then 6 voxels of grey matter and
   5 of CSF, each border one voxel wide */
static double
ball_label(int x, int y, int z)
{
    const double dx = x - NX / 2.0, dy = y - NY / 2.0, dz = z - NZ / 2.0;
    const double r = sqrt(dx * dx + dy * dy + dz * dz), r0 = 14.0, r1 = 20.0, r2 = 25.0;
    double l;

    if (r < r0 - 0.5)
        l = 3.0;
    else if (r < r0 + 0.5)
        l = 3.0 - (r - (r0 - 0.5));
    else if (r < r1 - 0.5)
        l = 2.0;
    else if (r < r1 + 0.5)
        l = 2.0 - (r - (r1 - 0.5));
    else if (r < r2 - 0.5)
        l = 1.0;
    else if (r < r2 + 0.5)
        l = 1.0 - (r - (r2 - 0.5));
    else
        l = 0.0;
    return l;
}

/* intensity of a label for the tissue intensities c, g, w */
static double
mix(double l, double c, double g, double w)
{
    if (l >= 2.0)
        return g + (l - 2.0) * (w - g);
    if (l >= 1.0)
        return c + (l - 1.0) * (g - c);
    return l * c;
}

/* The ball with a bias of +-bias along x, grey matter brighter by gm_gain
   (a share of the way to white matter) where x is in the upper half, and
   Gaussian noise. */
static void
phantom(float *img, float *label, double bias, double gm_gain, double noise, unsigned int seed)
{
    int x, y, z, i = 0;

    rng_state = seed;
    for (z = 0; z < NZ; z++)
    {
        for (y = 0; y < NY; y++)
        {
            for (x = 0; x < NX; x++, i++)
            {
                const double l = ball_label(x, y, z);
                const double g = T_GM + ((x >= NX / 2) ? gm_gain * (T_WM - T_GM) : 0.0);
                const double b = 1.0 + bias * (x - NX / 2.0) / (NX / 2.0);

                label[i] = (float)l;
                img[i] = (float)(b * mix(l, T_CSF, g, T_WM) + ((l > 0.0) ? noise * nrand() : 0.0));
                if (img[i] < 0.0f)
                    img[i] = 0.0f;
            }
        }
    }
}

/* mean of out over the voxels whose label is within 0.01 of l, in the lower
   (side 0) or upper (side 1) half along x, or everywhere (side -1) */
static double
mean_at(const float *out, const float *label, double l, int side)
{
    double sum = 0.0;
    int x, y, z, i = 0, n = 0;

    for (z = 0; z < NZ; z++)
    {
        for (y = 0; y < NY; y++)
        {
            for (x = 0; x < NX; x++, i++)
            {
                if (fabs(label[i] - l) > 0.01)
                    continue;
                if (side >= 0 && (x >= NX / 2) != side)
                    continue;
                /* away from the plane where the two halves meet */
                if (side >= 0 && abs(x - NX / 2) < 6)
                    continue;
                sum += out[i];
                n++;
            }
        }
    }
    return n ? sum / n : NAN;
}

/* ------------------------------------------------------------------ */
/* CAT_Las                                                             */
/* ------------------------------------------------------------------ */

static void
test_arguments(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    CAT_LasOptions opt;
    int i;

    phantom(img, label, 0.0, 0.0, 2.0, 1u);
    CAT_LasOptionsInit(&opt);
    MU_ASSERT("NULL image is rejected", CAT_Las(NULL, label, NULL, dims, vx, &opt, out, NULL,
                                                NULL, NULL, NULL) == 1);
    opt.subcortical = 1;
    MU_ASSERT("the atlas module needs an atlas", CAT_Las(img, label, NULL, dims, vx, &opt, out,
                                                         NULL, NULL, NULL, NULL) == 1);
    CAT_LasOptionsInit(&opt);
    opt.pure = 0.0;
    MU_ASSERT("an empty label window is rejected", CAT_Las(img, label, NULL, dims, vx, &opt, out,
                                                           NULL, NULL, NULL, NULL) == 1);

    /* no white matter in the label map */
    for (i = 0; i < NVOX; i++)
        if (label[i] > 2.0f)
            label[i] = 2.0f;
    MU_ASSERT("a tissue without samples is reported", CAT_Las(img, label, NULL, dims, vx, NULL,
                                                              out, NULL, NULL, NULL, NULL) == 2);
    free(img);
    free(label);
    free(out);
}

static void
test_global_mapping(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    CAT_LasOptions opt;
    CAT_LasResult res;
    double maxerr = 0.0;
    int i;

    phantom(img, label, 0.0, 0.0, 0.0, 1u);
    CAT_LasOptionsInit(&opt);
    opt.strength = 0.0;
    opt.peaks[0] = T_CSF;
    opt.peaks[1] = T_GM;
    opt.peaks[2] = T_WM;
    MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, &opt, out, NULL, NULL, NULL, &res) == 0);
    MU_ASSERT("the peaks given are the peaks in use",
              res.peaks[0] == T_CSF && res.peaks[1] == T_GM && res.peaks[2] == T_WM);
    /* with strength 0 and no noise the result is the label map itself */
    for (i = 0; i < NVOX; i++)
    {
        const double e = fabs(3.0 * out[i] - label[i]);

        if (e > maxerr)
            maxerr = e;
    }
    MU_ASSERT("strength 0 maps through the peaks alone", maxerr < 1e-4);
    free(img);
    free(label);
    free(out);
}

static void
test_bias(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    float *glob = (float *)malloc(sizeof(float) * NVOX);
    CAT_LasOptions opt;
    double lo, hi;

    /* +-10% from one side to the other */
    phantom(img, label, 0.10, 0.0, 3.0, 2u);
    CAT_LasOptionsInit(&opt);
    opt.strength = 0.0;
    MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, &opt, glob, NULL, NULL, NULL, NULL) == 0);
    lo = mean_at(glob, label, 3.0, 0);
    hi = mean_at(glob, label, 3.0, 1);
    MU_ASSERT("without local levels the bias is in the result", hi - lo > 0.05);

    CAT_LasOptionsInit(&opt);
    MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, &opt, out, NULL, NULL, NULL, NULL) == 0);
    lo = mean_at(out, label, 3.0, 0);
    hi = mean_at(out, label, 3.0, 1);
    MU_ASSERT("white matter is 1 on both sides", fabs(lo - 1.0) < 0.01 && fabs(hi - 1.0) < 0.01);
    lo = mean_at(out, label, 2.0, 0);
    hi = mean_at(out, label, 2.0, 1);
    MU_ASSERT("grey matter is 2/3 on both sides",
              fabs(lo - 2.0 / 3.0) < 0.015 && fabs(hi - 2.0 / 3.0) < 0.015);
    free(img);
    free(label);
    free(out);
    free(glob);
}

static void
test_regional_grey_matter(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    float *glob = (float *)malloc(sizeof(float) * NVOX);
    float *fields = (float *)malloc(sizeof(float) * 3 * NVOX);
    CAT_LasOptions opt;
    double lo, hi, wlo, whi;

    /* grey matter 30% of the way to white matter in one half */
    phantom(img, label, 0.0, 0.3, 3.0, 3u);
    CAT_LasOptionsInit(&opt);
    MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, &opt, out, glob, fields, NULL, NULL) == 0);
    lo = mean_at(glob, label, 2.0, 0);
    hi = mean_at(glob, label, 2.0, 1);
    MU_ASSERT("the white matter level alone leaves the difference", hi - lo > 0.06);
    lo = mean_at(out, label, 2.0, 0);
    hi = mean_at(out, label, 2.0, 1);
    MU_ASSERT("the grey matter level removes it",
              fabs(lo - 2.0 / 3.0) < 0.015 && fabs(hi - 2.0 / 3.0) < 0.015);
    wlo = mean_at(out, label, 3.0, 0);
    whi = mean_at(out, label, 3.0, 1);
    MU_ASSERT("white matter is not changed by it", fabs(wlo - 1.0) < 0.01 && fabs(whi - 1.0) < 0.01);
    lo = mean_at(fields + NVOX, label, 2.0, 0);
    hi = mean_at(fields + NVOX, label, 2.0, 1);
    MU_ASSERT("the grey matter level follows the tissue",
              fabs(lo - T_GM) < 5.0 && fabs(hi - (T_GM + 0.3 * (T_WM - T_GM))) < 5.0);
    free(img);
    free(label);
    free(out);
    free(glob);
    free(fields);
}

static void
test_deterministic(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *a = (float *)malloc(sizeof(float) * NVOX);
    float *b = (float *)malloc(sizeof(float) * NVOX);
    unsigned char *samples = (unsigned char *)malloc(NVOX);
    int i, nwm = 0, ngm = 0, nbad = 0;

    phantom(img, label, 0.05, 0.2, 5.0, 4u);
    MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, NULL, a, NULL, NULL, samples, NULL) == 0);
    MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, NULL, b, NULL, NULL, NULL, NULL) == 0);
    MU_ASSERT("two runs give the same bits", memcmp(a, b, sizeof(float) * NVOX) == 0);
    for (i = 0; i < NVOX; i++)
    {
        const int t = samples[i] & 15;

        nbad += t != 0 && fabs(label[i] - (double)t) > 0.25 + 1e-6;
        nwm += t == CAT_LAS_SAMPLE_WM;
        ngm += t == CAT_LAS_SAMPLE_GM;
    }
    MU_ASSERT("a sample has the label of its tissue", nbad == 0);
    MU_ASSERT("there are samples of white and grey matter", nwm > 1000 && ngm > 1000);
    free(img);
    free(label);
    free(a);
    free(b);
    free(samples);
}

/* ------------------------------------------------------------------ */
/* CAT_LasSimple                                                       */
/* ------------------------------------------------------------------ */

static void
test_simple(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    unsigned char *cls = (unsigned char *)calloc(3, NVOX);
    const double peaks[3] = {T_CSF, T_GM, T_WM};
    double lo, hi;
    int i;

    phantom(img, label, 0.10, 0.0, 3.0, 5u);
    for (i = 0; i < NVOX; i++)
    {
        const int l = (int)floor(label[i] + 0.5);

        cls[i] = (l == 2) ? 255 : 0;
        cls[NVOX + i] = (l == 3) ? 255 : 0;
        cls[2 * NVOX + i] = (l == 1) ? 255 : 0;
    }
    MU_ASSERT("runs with the peaks given",
              CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, peaks, 1.0, out, NULL) == 0);
    lo = mean_at(out, label, 3.0, 0);
    hi = mean_at(out, label, 3.0, 1);
    MU_ASSERT("white matter is 1 on both sides of a bias",
              fabs(lo - 1.0) < 0.02 && fabs(hi - 1.0) < 0.02);
    lo = mean_at(out, label, 2.0, 0);
    hi = mean_at(out, label, 2.0, 1);
    MU_ASSERT("grey matter is 2/3 on both sides",
              fabs(lo - 2.0 / 3.0) < 0.03 && fabs(hi - 2.0 / 3.0) < 0.03);

    MU_ASSERT("runs without peaks",
              CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, NULL, 1.0, out, NULL) == 0);
    lo = mean_at(out, label, 3.0, -1);
    MU_ASSERT("the estimated peaks give the same scale", fabs(lo - 1.0) < 0.02);

    memset(cls + NVOX, 0, NVOX);
    MU_ASSERT("a class without voxels is reported",
              CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, peaks, 1.0, out, NULL) == 2);
    free(img);
    free(label);
    free(out);
    free(cls);
}

/* ------------------------------------------------------------------ */
/* CAT_LasAtlasToImage                                                 */
/* ------------------------------------------------------------------ */

static void
test_atlas(void)
{
    const int ad[3] = {4, 3, 2};
    unsigned char atlas[24], out[5];
    /* positions in mm of an atlas with 2 mm voxels and its first voxel at
       (-10, 0, 0) */
    const double w2v[16] = {0.5, 0, 0, 5.0, 0, 0.5, 0, 0, 0, 0, 0.5, 0, 0, 0, 0, 1};
    float iy[15];
    int i;

    for (i = 0; i < 24; i++)
        atlas[i] = (unsigned char)(i + 1);
    /* five voxels: the first and the last voxel of the atlas, one in
       between, one outside and one without a position */
    iy[0] = -10.0f, iy[5] = 0.0f, iy[10] = 0.0f;
    iy[1] = -4.0f, iy[6] = 4.0f, iy[11] = 2.0f;
    iy[2] = -7.9f, iy[7] = 2.1f, iy[12] = 0.4f;
    iy[3] = -12.0f, iy[8] = 0.0f, iy[13] = 0.0f;
    iy[4] = (float)NAN, iy[9] = 0.0f, iy[14] = 0.0f;
    CAT_LasAtlasToImage(atlas, ad, w2v, iy, 5, out);
    MU_ASSERT("first voxel", out[0] == 1);
    MU_ASSERT("last voxel", out[1] == 24);
    MU_ASSERT("nearest voxel", out[2] == atlas[(0 * 3 + 1) * 4 + 1]);
    MU_ASSERT("outside the atlas is 0", out[3] == 0);
    MU_ASSERT("no position is 0", out[4] == 0);
}

int
main(void)
{
    MU_RUN_TEST(test_arguments);
    MU_RUN_TEST(test_global_mapping);
    MU_RUN_TEST(test_bias);
    MU_RUN_TEST(test_regional_grey_matter);
    MU_RUN_TEST(test_deterministic);
    MU_RUN_TEST(test_simple);
    MU_RUN_TEST(test_atlas);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
