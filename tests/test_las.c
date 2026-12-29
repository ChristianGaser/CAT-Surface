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

/* distance in voxels of voxel i from the centre of the ball */
static double
centre_dist(int i)
{
    const double dx = i % NX - NX / 2.0, dy = (i / NX) % NY - NY / 2.0;
    const double dz = i / (NX * NY) - NZ / 2.0;

    return sqrt(dx * dx + dy * dy + dz * dz);
}

/* mean of out within r voxels of the centre */
static double
mean_centre(const float *out, double r)
{
    double sum = 0.0;
    int i, n = 0;

    for (i = 0; i < NVOX; i++)
    {
        if (centre_dist(i) < r)
        {
            sum += out[i];
            n++;
        }
    }
    return n ? sum / n : NAN;
}

/* number of values of v that are not finite */
static long
not_finite(const float *v, size_t n)
{
    long c = 0;
    size_t i;

    for (i = 0; i < n; i++)
        c += !isfinite(v[i]);
    return c;
}

/* number of values of v that differ from the value it was filled with */
static long
not_value(const float *v, size_t n, float value)
{
    long c = 0;
    size_t i;

    for (i = 0; i < n; i++)
        c += (v[i] != value);
    return c;
}

static void
fill(float *v, size_t n, float value)
{
    size_t i;

    for (i = 0; i < n; i++)
        v[i] = value;
}

/* the three classes of CAT_LasSimple() from the rounded label: GM, WM, CSF,
   NVOX bytes each */
static void
classes(const float *label, unsigned char *cls)
{
    int i;

    for (i = 0; i < NVOX; i++)
    {
        const int l = (int)floor(label[i] + 0.5);

        cls[i] = (l == 2) ? 255 : 0;
        cls[NVOX + i] = (l == 3) ? 255 : 0;
        cls[2 * NVOX + i] = (l == 1) ? 255 : 0;
    }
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

    /* a grey matter peak 5% too high: with local levels grey matter stays at 2,
       unless the peak is held */
    opt.strength = 1.0;
    opt.peaks[1] = 1.05 * T_GM;
    for (opt.hold_peaks = 0; opt.hold_peaks < 2; opt.hold_peaks++)
    {
        const double want = opt.hold_peaks
                                ? 1.0 + (T_GM - T_CSF) / (1.05 * T_GM - T_CSF) : 2.0;

        MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, &opt, out, NULL, NULL, NULL, &res) == 0);
        for (i = 0, maxerr = 0.0; i < NVOX; i++)
            if (label[i] == 2.0f)
                maxerr = fmax(maxerr, fabs(3.0 * out[i] - want));
        MU_ASSERT("where a given peak puts its tissue", maxerr < 0.02);
    }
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

/* A label above 3 + pure is no white matter: the code 4 of a white matter
   hyperintensity in a label map of CAT, or an image passed as label map. */
static void
test_labels_above_three(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    float *fields = (float *)malloc(sizeof(float) * 3 * NVOX);
    unsigned char *samples = (unsigned char *)malloc(NVOX);
    int i, nles = 0, nsample = 0;
    double w, l;

    /* a lesion of 6 voxels radius in the white matter, at 70% of its
       intensity, with the label 4 */
    phantom(img, label, 0.0, 0.0, 2.0, 6u);
    for (i = 0; i < NVOX; i++)
    {
        if (centre_dist(i) < 6.0)
        {
            label[i] = 4.0f;
            img[i] = (float)(0.7 * T_WM);
        }
    }
    MU_ASSERT("runs with a lesion", CAT_Las(img, label, NULL, dims, vx, NULL, out, NULL, fields,
                                            samples, NULL) == 0);
    for (i = 0; i < NVOX; i++)
    {
        if (label[i] > 3.25f)
        {
            nles++;
            nsample += (samples[i] != 0);
        }
    }
    MU_ASSERT("the lesion has voxels", nles > 500);
    MU_ASSERT("a label of 4 is no sample", nsample == 0);
    w = mean_centre(fields + 2 * NVOX, 3.0);
    MU_ASSERT("the white matter level in the lesion is that around it",
              fabs(w / T_WM - 1.0) < 0.03);
    l = mean_centre(out, 3.0);
    MU_ASSERT("the lesion stays darker than white matter", l < 0.70);

    /* the image as its own label map */
    fill(out, NVOX, -7.0f);
    MU_ASSERT("an image is no label map",
              CAT_Las(img, img, NULL, dims, vx, NULL, out, NULL, NULL, NULL, NULL) == 1);
    MU_ASSERT("and nothing is written", not_value(out, NVOX, -7.0f) == 0);
    free(img);
    free(label);
    free(out);
    free(fields);
    free(samples);
}

/* Lengths and limits that are not finite are refused; large finite ones give
   the limit: one cell, one kernel over the volume. */
static void
test_option_limits(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *a = (float *)malloc(sizeof(float) * NVOX);
    float *b = (float *)malloc(sizeof(float) * NVOX);
    float *fields = (float *)malloc(sizeof(float) * 3 * NVOX);
    const double bad[4] = {NAN, INFINITY, -INFINITY, 0.0};
    CAT_LasOptions opt;
    double v[3], lo, hi;
    int i, k, fail = 0;

    phantom(img, label, 0.10, 0.0, 3.0, 7u);
    for (k = 0; k < 4; k++)
    {
        CAT_LasOptionsInit(&opt);
        opt.res = bad[k];
        fail += CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, NULL, NULL, NULL) != 1;
        CAT_LasOptionsInit(&opt);
        opt.fwhm_wm = bad[k];
        fail += CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, NULL, NULL, NULL) != 1;
        CAT_LasOptionsInit(&opt);
        opt.fwhm_gm = bad[k];
        fail += CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, NULL, NULL, NULL) != 1;
        CAT_LasOptionsInit(&opt);
        opt.support = bad[k];
        fail += CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, NULL, NULL, NULL) != 1;
        for (i = 0; i < 3; i++)
        {
            v[0] = v[1] = v[2] = 1.5;
            v[i] = bad[k];
            fail += CAT_Las(img, label, NULL, dims, v, NULL, a, NULL, NULL, NULL, NULL) != 1;
        }
        if (k < 3)
        {
            /* 0 is "no kernel of its own" for CSF */
            CAT_LasOptionsInit(&opt);
            opt.fwhm_csf = bad[k];
            fail += CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, NULL, NULL, NULL) != 1;
        }
    }
    MU_ASSERT("a length that is not finite and > 0 is refused", fail == 0);

    fail = 0;
    CAT_LasOptionsInit(&opt);
    opt.grad_wm = NAN;
    fail += CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, NULL, NULL, NULL) != 1;
    CAT_LasOptionsInit(&opt);
    opt.grad_gm = NAN;
    fail += CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, NULL, NULL, NULL) != 1;
    CAT_LasOptionsInit(&opt);
    opt.div_pct = NAN;
    fail += CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, NULL, NULL, NULL) != 1;
    CAT_LasOptionsInit(&opt);
    opt.grad_hom = NAN;
    fail += CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, NULL, NULL, NULL) != 1;
    MU_ASSERT("a limit that is NaN is refused", fail == 0);

    /* a voxel volume that leaves the range of a double */
    v[0] = v[1] = v[2] = 1e-120;
    MU_ASSERT("a voxel volume of 0 is refused",
              CAT_Las(img, label, NULL, dims, v, NULL, a, NULL, NULL, NULL, NULL) == 1);
    v[0] = v[1] = v[2] = 1e120;
    MU_ASSERT("an infinite voxel volume is refused",
              CAT_Las(img, label, NULL, dims, v, NULL, a, NULL, NULL, NULL, NULL) == 1);

    /* no limits: the gradient limits accept infinity and values <= 0 */
    CAT_LasOptionsInit(&opt);
    opt.grad_wm = INFINITY;
    opt.grad_gm = -1.0;
    opt.div_pct = 0.0;
    MU_ASSERT("limits can be switched off",
              CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, NULL, NULL, NULL) == 0);
    MU_ASSERT("and the result is finite", not_finite(a, NVOX) == 0);

    /* cells wider than the volume are one cell, whatever res is */
    CAT_LasOptionsInit(&opt);
    opt.res = 1000.0;
    MU_ASSERT("runs with one cell", CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, fields,
                                            NULL, NULL) == 0);
    opt.res = 1e10;
    MU_ASSERT("runs with res 1e10",
              CAT_Las(img, label, NULL, dims, vx, &opt, b, NULL, NULL, NULL, NULL) == 0);
    MU_ASSERT("res 1e10 is res 1000", memcmp(a, b, sizeof(float) * NVOX) == 0);
    opt.res = 1e300;
    MU_ASSERT("runs with res 1e300",
              CAT_Las(img, label, NULL, dims, vx, &opt, b, NULL, NULL, NULL, NULL) == 0);
    MU_ASSERT("res 1e300 is res 1000", memcmp(a, b, sizeof(float) * NVOX) == 0);
    lo = hi = fields[2 * NVOX];
    for (i = 0; i < NVOX; i++)
    {
        const double f = fields[2 * NVOX + i];

        if (f < lo)
            lo = f;
        if (f > hi)
            hi = f;
    }
    MU_ASSERT("one cell has one white matter level", hi - lo < 1e-3 * T_WM);
    MU_ASSERT("which is that of the image", fabs(lo / T_WM - 1.0) < 0.02);

    /* a kernel without end: one level, and the bias stays */
    CAT_LasOptionsInit(&opt);
    opt.fwhm_wm = 1e300;
    opt.fwhm_gm = 1e300;
    MU_ASSERT("runs with a kernel of 1e300 mm",
              CAT_Las(img, label, NULL, dims, vx, &opt, a, NULL, fields, NULL, NULL) == 0);
    MU_ASSERT("finite", not_finite(a, NVOX) == 0 && not_finite(fields, 3 * (size_t)NVOX) == 0);
    lo = hi = fields[2 * NVOX];
    for (i = 0; i < NVOX; i++)
    {
        const double f = fields[2 * NVOX + i];

        if (f < lo)
            lo = f;
        if (f > hi)
            hi = f;
    }
    MU_ASSERT("the widest kernel gives one level", hi - lo < 1e-3 * T_WM);
    lo = mean_at(a, label, 3.0, 0);
    hi = mean_at(a, label, 3.0, 1);
    MU_ASSERT("which leaves the bias in the result", hi - lo > 0.05);

    /* tiny voxels: every cell is the volume, every kernel wider than it */
    v[0] = v[1] = v[2] = 1e-30;
    MU_ASSERT("runs with voxels of 1e-30 mm",
              CAT_Las(img, label, NULL, dims, v, NULL, a, NULL, NULL, NULL, NULL) == 0);
    MU_ASSERT("finite", not_finite(a, NVOX) == 0);
    free(img);
    free(label);
    free(a);
    free(b);
    free(fields);
}

/* Voxels that are not finite are no data; an error leaves the outputs as
   they were. */
static void
test_not_finite(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *ref = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    float *glob = (float *)malloc(sizeof(float) * NVOX);
    float *fields = (float *)malloc(sizeof(float) * 3 * NVOX);
    unsigned char *samples = (unsigned char *)malloc(NVOX);
    unsigned char *poked = (unsigned char *)calloc(1, NVOX);
    const float bad[3] = {(float)NAN, (float)INFINITY, -(float)INFINITY};
    CAT_LasOptions opt;
    CAT_LasResult res;
    double sum = 0.0;
    int i, k = 0, nimg = 0, nzero = 0, nsample = 0, nused = 0;

    phantom(img, label, 0.05, 0.0, 3.0, 8u);
    MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, NULL, ref, NULL, NULL, NULL, NULL) == 0);
    for (i = 0; i < NVOX; i++)
    {
        if (label[i] < 0.5f)
            continue;
        k++;
        if (k % 97 == 0)
        {
            img[i] = bad[(k / 97) % 3];
            poked[i] = 1;
            nimg++;
        }
        else if (k % 89 == 0)
        {
            label[i] = bad[(k / 89) % 3];
            poked[i] = 2;
        }
    }
    MU_ASSERT("runs with voxels that are not finite",
              CAT_Las(img, label, NULL, dims, vx, NULL, out, glob, fields, samples, &res) == 0);
    MU_ASSERT("the result is finite", not_finite(out, NVOX) == 0 && not_finite(glob, NVOX) == 0 &&
                                          not_finite(fields, 3 * (size_t)NVOX) == 0);
    for (i = 0; i < NVOX; i++)
    {
        if (poked[i] == 1)
            nzero += (out[i] == 0.0f && glob[i] == 0.0f);
        if (poked[i])
            nsample += (samples[i] != 0);
        else if (ball_label(i % NX, (i / NX) % NY, i / (NX * NY)) >= 0.5)
        {
            sum += fabs((double)out[i] - (double)ref[i]);
            nused++;
        }
    }
    MU_ASSERT("there are such voxels", nimg > 500);
    MU_ASSERT("a voxel without data is mapped to 0", nzero == nimg);
    MU_ASSERT("and is no sample, nor is one without a label", nsample == 0);
    MU_ASSERT("the other voxels hardly change", sum / nused < 0.005);
    MU_ASSERT("the levels in the result are finite",
              isfinite(res.level_min[2]) && isfinite(res.level_max[2]) &&
                  isfinite(res.level_sd[2]) && isfinite(res.sample_ml[2]));

    /* errors: no white matter (2), an option out of range (1) */
    for (i = 0; i < NVOX; i++)
        if (isfinite(label[i]) && label[i] > 2.0f)
            label[i] = 2.0f;
    fill(out, NVOX, -7.0f);
    fill(glob, NVOX, -7.0f);
    fill(fields, 3 * (size_t)NVOX, -7.0f);
    memset(samples, 99, NVOX);
    memset(&res, 0, sizeof(res));
    res.div_limit = -7.0;
    MU_ASSERT("no white matter is reported",
              CAT_Las(img, label, NULL, dims, vx, NULL, out, glob, fields, samples, &res) == 2);
    CAT_LasOptionsInit(&opt);
    opt.strength = 2.0;
    MU_ASSERT("a strength of 2 is refused",
              CAT_Las(img, label, NULL, dims, vx, &opt, out, glob, fields, samples, &res) == 1);
    for (i = 0, k = 0; i < NVOX; i++)
        k += (samples[i] != 99);
    MU_ASSERT("an error leaves the images as they were",
              not_value(out, NVOX, -7.0f) == 0 && not_value(glob, NVOX, -7.0f) == 0 &&
                  not_value(fields, 3 * (size_t)NVOX, -7.0f) == 0);
    MU_ASSERT("and the sample map and the result", k == 0 && res.div_limit == -7.0);
    free(img);
    free(label);
    free(ref);
    free(out);
    free(glob);
    free(fields);
    free(samples);
    free(poked);
}

/* Voxels that are not cubes: the kernels and the cells are counted in mm
   along every axis. */
static void
test_anisotropic(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    float *iso = (float *)malloc(sizeof(float) * NVOX);
    const double va[2][3] = {{3.0, 1.5, 1.0}, {0.8, 1.5, 2.6}};
    int k;

    phantom(img, label, 0.10, 0.0, 3.0, 9u);
    MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, NULL, iso, NULL, NULL, NULL, NULL) == 0);
    for (k = 0; k < 2; k++)
    {
        double lo, hi;

        MU_ASSERT("runs with anisotropic voxels",
                  CAT_Las(img, label, NULL, dims, va[k], NULL, out, NULL, NULL, NULL, NULL) == 0);
        MU_ASSERT("finite", not_finite(out, NVOX) == 0);
        MU_ASSERT("the voxel size is used", memcmp(out, iso, sizeof(float) * NVOX) != 0);
        lo = mean_at(out, label, 3.0, 0);
        hi = mean_at(out, label, 3.0, 1);
        MU_ASSERT("white matter is 1 on both sides",
                  fabs(lo - 1.0) < 0.015 && fabs(hi - 1.0) < 0.015);
        lo = mean_at(out, label, 2.0, 0);
        hi = mean_at(out, label, 2.0, 1);
        MU_ASSERT("grey matter is 2/3 on both sides",
                  fabs(lo - 2.0 / 3.0) < 0.02 && fabs(hi - 2.0 / 3.0) < 0.02);
    }
    free(img);
    free(label);
    free(out);
    free(iso);
}

/* The grey matter samples of the deep nuclei, with and without an atlas, and
   a CSF level of its own. */
static void
test_subcortical_and_csf(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *off = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    float *fields = (float *)malloc(sizeof(float) * 3 * NVOX);
    unsigned char *atlas = (unsigned char *)calloc(1, NVOX);
    unsigned char *samples = (unsigned char *)malloc(NVOX);
    CAT_LasOptions opt;
    CAT_LasResult res;
    double lo, hi;
    int i, mode;

    /* a nucleus of 5 voxels radius in the white matter: halfway between grey
       and white matter in intensity and label */
    phantom(img, label, 0.0, 0.0, 2.0, 10u);
    for (i = 0; i < NVOX; i++)
    {
        if (centre_dist(i) < 5.0)
        {
            label[i] = 2.5f;
            img[i] = (float)(0.5 * (T_GM + T_WM));
            atlas[i] = (i & 1) ? CAT_LAS_ATLAS_TH : CAT_LAS_ATLAS_TH + 1;
        }
    }
    MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, NULL, off, NULL, NULL, NULL, &res) == 0);
    MU_ASSERT("no samples by region without the module", res.region_ml == 0.0);
    MU_ASSERT("the nucleus is a mixture without it", fabs(mean_centre(off, 3.0) - 2.5 / 3.0) < 0.02);

    for (mode = 1; mode <= 2; mode++)
    {
        int nreg = 0, nbad = 0;

        CAT_LasOptionsInit(&opt);
        opt.subcortical = mode;
        MU_ASSERT("runs with the module",
                  CAT_Las(img, label, (mode == 1) ? atlas : NULL, dims, vx, &opt, out, NULL, NULL,
                          samples, &res) == 0);
        MU_ASSERT("finite", not_finite(out, NVOX) == 0);
        for (i = 0; i < NVOX; i++)
        {
            if (samples[i] & CAT_LAS_SAMPLE_REGION)
            {
                nreg++;
                nbad += (centre_dist(i) >= 5.0) || (samples[i] & 15) != CAT_LAS_SAMPLE_GM;
            }
        }
        MU_ASSERT("the nucleus has grey matter samples by region", nreg > 100 && nbad == 0);
        MU_ASSERT("their volume is reported",
                  res.region_ml > 0.0 && res.region_ml <= nreg * 1.5 * 1.5 * 1.5 / 1000.0 + 1e-9);
        MU_ASSERT("the nucleus moves towards grey matter",
                  mean_centre(out, 3.0) < mean_centre(off, 3.0) - 0.08);
    }

    /* the CSF level from its own samples */
    phantom(img, label, 0.10, 0.0, 3.0, 11u);
    CAT_LasOptionsInit(&opt);
    opt.fwhm_csf = 12.0;
    MU_ASSERT("runs with a CSF kernel",
              CAT_Las(img, label, NULL, dims, vx, &opt, out, NULL, fields, NULL, NULL) == 0);
    MU_ASSERT("finite", not_finite(out, NVOX) == 0 && not_finite(fields, 3 * (size_t)NVOX) == 0);
    lo = mean_at(out, label, 1.0, 0);
    hi = mean_at(out, label, 1.0, 1);
    MU_ASSERT("CSF is 1/3 on both sides of a bias",
              fabs(lo - 1.0 / 3.0) < 0.02 && fabs(hi - 1.0 / 3.0) < 0.02);
    lo = mean_at(fields, label, 1.0, 0);
    hi = mean_at(fields, label, 1.0, 1);
    /* +-10% along x; the shell of CSF has its mean at about 4% on either side */
    MU_ASSERT("the CSF level follows the bias", hi / lo > 1.05 && hi / lo < 1.12);
    free(img);
    free(label);
    free(off);
    free(out);
    free(fields);
    free(atlas);
    free(samples);
}

/* What CAT_Las() reports. */
static void
test_result(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    unsigned char *samples = (unsigned char *)malloc(NVOX);
    const double voxml = 1.5 * 1.5 * 1.5 / 1000.0;
    CAT_LasOptions opt;
    CAT_LasResult res;
    double win[3] = {0, 0, 0};
    int i, t, ok;

    phantom(img, label, 0.10, 0.0, 3.0, 12u);
    memset(&res, 0xff, sizeof(res));
    MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, NULL, NULL, NULL, NULL, samples,
                              &res) == 0);
    MU_ASSERT("the peaks are those of the phantom",
              fabs(res.peaks[0] / T_CSF - 1.0) < 0.05 && fabs(res.peaks[1] / T_GM - 1.0) < 0.05 &&
                  fabs(res.peaks[2] / T_WM - 1.0) < 0.05);
    MU_ASSERT("the background is 0", res.background == 0.0);
    /* volume of the label windows: what the samples can have at most */
    for (i = 0; i < NVOX; i++)
    {
        for (t = 1; t <= 3; t++)
        {
            const double d = fabs((double)label[i] - t);

            if (d < 0.25)
                win[t - 1] += (1.0 - d / 0.25) * voxml;
        }
    }
    ok = 1;
    for (t = 0; t < 3; t++)
        ok = ok && res.sample_ml[t] > 0.2 * win[t] && res.sample_ml[t] <= win[t] * (1.0 + 1e-6);
    MU_ASSERT("the sample volumes are a part of the label windows", ok);
    MU_ASSERT("no samples by region", res.region_ml == 0.0);
    MU_ASSERT("the limits were applied",
              !res.guards_off[0] && !res.guards_off[1] && !res.guards_off[2]);
    MU_ASSERT("the divergence limit is in use", res.div_limit > 0.0 && isfinite(res.div_limit));
    ok = 1;
    for (t = 0; t < 3; t++)
        ok = ok && res.level_min[t] > 0.0 && res.level_min[t] <= res.level_max[t] &&
             isfinite(res.level_max[t]) && res.level_sd[t] >= 0.0 && isfinite(res.level_sd[t]);
    MU_ASSERT("the range of the levels is ordered and finite", ok);
    /* +-10% along x over the ball, whose white matter spans +-14 of 36 voxels */
    MU_ASSERT("the white matter level spans the bias",
              res.level_min[2] < 0.98 && res.level_min[2] > 0.88 && res.level_max[2] > 1.02 &&
                  res.level_max[2] < 1.12 && res.level_sd[2] > 0.005);

    CAT_LasOptionsInit(&opt);
    opt.div_pct = 0.0;
    opt.strength = 0.0;
    MU_ASSERT("runs", CAT_Las(img, label, NULL, dims, vx, &opt, NULL, NULL, NULL, NULL, &res) == 0);
    MU_ASSERT("no divergence limit is reported as 0", res.div_limit == 0.0);
    MU_ASSERT("with strength 0 the levels are the global ones",
              fabs(res.level_min[2] - 1.0) < 1e-6 && fabs(res.level_max[2] - 1.0) < 1e-6 &&
                  res.level_sd[2] < 1e-6);

    /* too little of a tissue for the limits: 2 mm of white matter around
       the centre are less than 500 mm^3 */
    phantom(img, label, 0.0, 0.0, 2.0, 13u);
    for (i = 0; i < NVOX; i++)
    {
        if (label[i] > 2.0f && centre_dist(i) >= 3.0)
        {
            label[i] = 2.0f;
            img[i] = (float)T_GM;
        }
    }
    MU_ASSERT("runs with little white matter",
              CAT_Las(img, label, NULL, dims, vx, NULL, NULL, NULL, NULL, NULL, &res) == 0);
    MU_ASSERT("the limits are off for a tissue below 500 mm^3",
              res.guards_off[2] == 1 && res.guards_off[1] == 0 && res.sample_ml[2] < 0.5);
    free(img);
    free(label);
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

    phantom(img, label, 0.10, 0.0, 3.0, 5u);
    classes(label, cls);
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

/* A class at the minimum of the image -- the zeros of a masked image -- has
   no level: its field cannot be scaled to a peak. */
static void
test_simple_class_at_minimum(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    float *fields = (float *)malloc(sizeof(float) * 3 * NVOX);
    unsigned char *cls = (unsigned char *)calloc(3, NVOX);
    const double given[3][3] = {{50.0, T_GM, T_WM}, {1.0, T_GM, T_WM}, {0.0, T_GM, T_WM}};
    int i, k, fail = 0;

    phantom(img, label, 0.0, 0.0, 3.0, 14u);
    classes(label, cls);
    for (i = 0; i < NVOX; i++)
        if (cls[2 * NVOX + i])
            img[i] = 0.0f;
    fill(out, NVOX, -7.0f);
    fill(fields, 3 * (size_t)NVOX, -7.0f);
    for (k = 0; k < 3; k++)
        fail += CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, given[k], 1.0, out,
                              fields) != 2;
    fail += CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, NULL, 1.0, out, fields) != 2;
    MU_ASSERT("a class at the image minimum is reported, whatever its peak", fail == 0);
    MU_ASSERT("and nothing is written", not_value(out, NVOX, -7.0f) == 0 &&
                                            not_value(fields, 3 * (size_t)NVOX, -7.0f) == 0);

    MU_ASSERT("missing arguments are refused",
              CAT_LasSimple(NULL, cls, cls + NVOX, cls + 2 * NVOX, dims, NULL, 1.0, out, NULL) ==
                      1 &&
                  CAT_LasSimple(img, cls, NULL, cls + 2 * NVOX, dims, NULL, 1.0, out, NULL) == 1 &&
                  CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, NULL, NAN, out,
                                NULL) == 1);
    free(img);
    free(label);
    free(out);
    free(fields);
    free(cls);
}

/* Peaks that are estimated: the outlier limit is taken on the scale of the
   image the class is on, so an offset does not empty the classes.  An image
   with white matter at 1 is not on the scale the function works on. */
static void
test_simple_offset(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *ref = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    float *fields = (float *)malloc(sizeof(float) * 3 * NVOX);
    unsigned char *cls = (unsigned char *)calloc(3, NVOX);
    const double unit[3] = {T_CSF / T_WM, T_GM / T_WM, 1.0};
    double sum = 0.0, lo, hi, w;
    int i, n = 0;

    phantom(img, label, 0.10, 0.0, 3.0, 15u);
    classes(label, cls);
    MU_ASSERT("runs", CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, NULL, 1.0, ref,
                                    NULL) == 0);
    for (i = 0; i < NVOX; i++)
        img[i] += 1000.0f;
    MU_ASSERT("runs with an offset of 1000",
              CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, NULL, 1.0, out, fields) ==
                  0);
    MU_ASSERT("finite", not_finite(out, NVOX) == 0 && not_finite(fields, 3 * (size_t)NVOX) == 0);
    lo = mean_at(out, label, 3.0, 0);
    hi = mean_at(out, label, 3.0, 1);
    MU_ASSERT("white matter is 1 on both sides", fabs(lo - 1.0) < 0.02 && fabs(hi - 1.0) < 0.02);
    lo = mean_at(out, label, 2.0, 0);
    hi = mean_at(out, label, 2.0, 1);
    MU_ASSERT("grey matter is 2/3 on both sides",
              fabs(lo - 2.0 / 3.0) < 0.03 && fabs(hi - 2.0 / 3.0) < 0.03);
    for (i = 0; i < NVOX; i++)
    {
        if (label[i] >= 1.0f)
        {
            sum += fabs((double)out[i] - (double)ref[i]);
            n++;
        }
    }
    MU_ASSERT("the tissues are mapped as without the offset", sum / n < 0.01);
    w = mean_at(fields + 2 * NVOX, label, 3.0, -1);
    MU_ASSERT("the white matter field has the offset", fabs(w - (T_WM + 1000.0)) < 10.0);

    /* white matter at 1: the darkest tissue lies below min + 1 */
    for (i = 0; i < NVOX; i++)
        img[i] = (img[i] - 1000.0f) / (float)T_WM;
    fill(out, NVOX, -7.0f);
    MU_ASSERT("an image with white matter at 1 is reported",
              CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, NULL, 1.0, out, NULL) ==
                      2 &&
                  CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, unit, 1.0, out, NULL) ==
                      2);
    MU_ASSERT("and nothing is written", not_value(out, NVOX, -7.0f) == 0);
    free(img);
    free(label);
    free(ref);
    free(out);
    free(fields);
    free(cls);
}

/* NaN and +Inf are no data; -Inf leaves the image without a minimum. */
static void
test_simple_not_finite(void)
{
    float *img = (float *)malloc(sizeof(float) * NVOX);
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *out = (float *)malloc(sizeof(float) * NVOX);
    float *fields = (float *)malloc(sizeof(float) * 3 * NVOX);
    unsigned char *cls = (unsigned char *)calloc(3, NVOX);
    unsigned char *poked = (unsigned char *)calloc(1, NVOX);
    const double peaks[3] = {T_CSF, T_GM, T_WM};
    int i, k = 0, npoked = 0, nzero = 0;
    double sum = 0.0;
    long n = 0;

    phantom(img, label, 0.0, 0.0, 3.0, 16u);
    classes(label, cls);
    for (i = 0; i < NVOX; i++)
    {
        if (label[i] >= 0.5f && ++k % 97 == 0)
        {
            img[i] = (k & 1) ? (float)NAN : (float)INFINITY;
            poked[i] = 1;
            npoked++;
        }
    }
    MU_ASSERT("runs with NaN and +Inf",
              CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, peaks, 1.0, out, fields) ==
                  0);
    MU_ASSERT("the result is finite",
              not_finite(out, NVOX) == 0 && not_finite(fields, 3 * (size_t)NVOX) == 0);
    for (i = 0; i < NVOX; i++)
    {
        if (poked[i])
            nzero += (out[i] == 0.0f);
        else if (fabs(label[i] - 3.0) < 0.01)
        {
            sum += out[i];
            n++;
        }
    }
    MU_ASSERT("a voxel without data is mapped to 0", npoked > 500 && nzero == npoked);
    MU_ASSERT("white matter is 1 beside them", fabs(sum / (double)n - 1.0) < 0.02);

    img[17] = -(float)INFINITY;
    fill(out, NVOX, -7.0f);
    MU_ASSERT("an image without a finite minimum is reported",
              CAT_LasSimple(img, cls, cls + NVOX, cls + 2 * NVOX, dims, peaks, 1.0, out, NULL) == 2);
    MU_ASSERT("and nothing is written", not_value(out, NVOX, -7.0f) == 0);
    free(img);
    free(label);
    free(out);
    free(fields);
    free(cls);
    free(poked);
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

/* The atlas ends half a voxel beyond the centres of its outer voxels, and a
   position has to be tested before it becomes an index. */
static void
test_atlas_range(void)
{
    const int ad[3] = {4, 3, 2};
#define NPOS 16
    unsigned char atlas[24], out[NPOS];
    const double w2v[16] = {0.5, 0, 0, 5.0, 0, 0.5, 0, 0, 0, 0, 0.5, 0, 0, 0, 0, 1};
    /* x in mm of the voxels; in voxels of the atlas that is x / 2 + 5 */
    const float x[NPOS] = {-10.98f,        /* -0.49: the first voxel */
                           -11.0f,         /* -0.5: outside */
                           -11.02f,        /* -0.51: outside */
                           -3.02f,         /* 3.49: the last voxel */
                           -3.0f,          /* 3.5: outside */
                           -2.98f,         /* 3.51: outside */
                           1e20f,
                           -1e20f, /* far outside */
                           3e38f,
                           -3e38f, /* at the end of the range of a float */
                           (float)INFINITY,
                           -(float)INFINITY,
                           4294967296.0f,  /* 2^31 voxels: no int */
                           8589934592.0f,  /* 2^32 voxels */
                           -4294967296.0f, /* -2^31 voxels */
                           -10.0f};        /* the first voxel, as a check */
    const int want[NPOS] = {1, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1};
    float iy[3 * NPOS];
    int i, k, fail = 0;

    for (i = 0; i < 24; i++)
        atlas[i] = (unsigned char)(i + 1);
    for (i = 0; i < NPOS; i++)
    {
        iy[i] = x[i];
        iy[NPOS + i] = 0.0f;
        iy[2 * NPOS + i] = 0.0f;
    }
    memset(out, 99, sizeof(out));
    CAT_LasAtlasToImage(atlas, ad, w2v, iy, NPOS, out);
    for (i = 0; i < NPOS; i++)
        fail += (out[i] != want[i]);
    MU_ASSERT("positions along x: half a voxel beyond the outer centres, and far outside",
              fail == 0);

    /* the same along y and z, where the index is multiplied */
    for (k = 1; k < 3; k++)
    {
        const float far[6] = {1e20f, -1e20f, 3e38f, -3e38f, (float)INFINITY, -(float)INFINITY};

        /* 6 voxels: iy holds x in [0, 6), y in [6, 12) and z in [12, 18) */
        for (i = 0; i < 6; i++)
        {
            iy[i] = -10.0f;
            iy[6 + i] = (k == 1) ? far[i] : 0.0f;
            iy[12 + i] = (k == 2) ? far[i] : 0.0f;
        }
        memset(out, 99, sizeof(out));
        CAT_LasAtlasToImage(atlas, ad, w2v, iy, 6, out);
        for (i = 0, fail = 0; i < 6; i++)
            fail += (out[i] != 0);
        MU_ASSERT("positions far outside along y and z are 0", fail == 0);
        MU_ASSERT("and no more voxels are written than asked for", out[6] == 99);
    }
#undef NPOS
}

int
main(void)
{
    MU_RUN_TEST(test_arguments);
    MU_RUN_TEST(test_global_mapping);
    MU_RUN_TEST(test_bias);
    MU_RUN_TEST(test_regional_grey_matter);
    MU_RUN_TEST(test_deterministic);
    MU_RUN_TEST(test_labels_above_three);
    MU_RUN_TEST(test_option_limits);
    MU_RUN_TEST(test_not_finite);
    MU_RUN_TEST(test_anisotropic);
    MU_RUN_TEST(test_subcortical_and_csf);
    MU_RUN_TEST(test_result);
    MU_RUN_TEST(test_simple);
    MU_RUN_TEST(test_simple_class_at_minimum);
    MU_RUN_TEST(test_simple_offset);
    MU_RUN_TEST(test_simple_not_finite);
    MU_RUN_TEST(test_atlas);
    MU_RUN_TEST(test_atlas_range);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
