#include "minunit.h"
#include "CAT_Nlm.h"

#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ------------------------------------------------------------------ */
/* phantoms                                                            */
/* ------------------------------------------------------------------ */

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

/* magnitude of a signal a with complex Gaussian noise of SD s */
static float
rician(double a, double s)
{
    const double re = a + s * nrand(), im = s * nrand();

    return (float)sqrt(re * re + im * im);
}

/* Three nested shells (1, 0.65, 0.2 times scale) in a background of 0, with
   a little bias and Rician noise of SD sigma * scale. */
static float *
shells(const int d[3], double sigma, double scale, unsigned int seed)
{
    const int n = d[0] * d[1] * d[2];
    float *p = (float *)malloc(sizeof(float) * (size_t)n);
    int x, y, z;

    rng_state = seed;
    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++)
            {
                const double cx = (x - d[0] / 2.0) / (d[0] / 2.0);
                const double cy = (y - d[1] / 2.0) / (d[1] / 2.0);
                const double cz = (d[2] > 1) ? (z - d[2] / 2.0) / (d[2] / 2.0) : 0.0;
                const double r = sqrt(cx * cx + cy * cy + cz * cz);
                double a = r < 0.5 ? 1.0 : r < 0.65 ? 0.65 : r < 0.8 ? 0.2 : 0.0;

                a *= 1.0 + 0.1 * cx;
                p[(z * d[1] + y) * d[0] + x] = (float)(scale * rician(a, sigma));
            }
        }
    }
    return p;
}

/* mean and SD inside the innermost shell, away from its border */
static void
core_stats(const float *p, const int d[3], double *mean, double *sd)
{
    double s = 0.0, s2 = 0.0;
    int x, y, z, n = 0;

    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++)
            {
                const double cx = (x - d[0] / 2.0) / (d[0] / 2.0);
                const double cy = (y - d[1] / 2.0) / (d[1] / 2.0);
                const double cz = (d[2] > 1) ? (z - d[2] / 2.0) / (d[2] / 2.0) : 0.0;

                if (sqrt(cx * cx + cy * cy + cz * cz) < 0.35)
                {
                    /* take the bias out, which is not noise */
                    const double v = (double)p[(z * d[1] + y) * d[0] + x] / (1.0 + 0.1 * cx);

                    s += v;
                    s2 += v * v;
                    n++;
                }
            }
        }
    }
    *mean = s / n;
    *sd = sqrt(s2 / n - (*mean) * (*mean));
}

static float *
copy_of(const float *p, int n)
{
    float *q = (float *)malloc(sizeof(float) * (size_t)n);

    memcpy(q, p, sizeof(float) * (size_t)n);
    return q;
}

/* ------------------------------------------------------------------ */
/* the classic estimator returns what it did before the Rician rework  */
/* ------------------------------------------------------------------ */

static const double REF_005[4] = {6843.25203, 0.996923268, 0.685642898, 0.201950088};
static const double REF_0005[4] = {8312.39652, 1.01677644, 0.705715477, 0.204213619};

static void test_classic_reference(void)
{
    /* ornlm() as it was before CAT_Ornlm() existed, on this phantom: the sum
       of the volume and one voxel of each shell (core, middle, dark) */
    const int d[3] = {40, 36, 34};
    const int n = d[0] * d[1] * d[2];
    const int at[3] = {25220, 25231, 25234};
    float *p = shells(d, 0.03, 1.0, 4711u);
    float *q = copy_of(p, n);
    double s = 0.0;
    int i;

    ornlm(p, 3, 1, 0.05f, 0.05f, d);
    for (i = 0; i < n; i++)
        s += (double)p[i];
#ifdef PRINT_REFERENCE
    printf("REF h 0.05: %.9g %.9g %.9g %.9g\n", s, p[at[0]], p[at[1]], p[at[2]]);
#endif
    MU_ASSERT("classic, h 0.05: sum of the volume", fabs(s - REF_005[0]) < 1e-6 * REF_005[0]);
    MU_ASSERT("classic, h 0.05: a voxel in the core", fabs(p[at[0]] - REF_005[1]) < 1e-5);
    MU_ASSERT("classic, h 0.05: a voxel in the middle shell", fabs(p[at[1]] - REF_005[2]) < 1e-5);
    MU_ASSERT("classic, h 0.05: a voxel in the dark shell", fabs(p[at[2]] - REF_005[3]) < 1e-5);

    /* the setting of projection_based_thickness() */
    ornlm(q, 3, 1, 0.005f, 0.005f, d);
    s = 0.0;
    for (i = 0; i < n; i++)
        s += (double)q[i];
#ifdef PRINT_REFERENCE
    printf("REF h 0.005: %.9g %.9g %.9g %.9g\n", s, q[at[0]], q[at[1]], q[at[2]]);
#endif
    MU_ASSERT("classic, h 0.005: sum of the volume", fabs(s - REF_0005[0]) < 1e-6 * REF_0005[0]);
    MU_ASSERT("classic, h 0.005: a voxel in the core", fabs(q[at[0]] - REF_0005[1]) < 1e-5);
    MU_ASSERT("classic, h 0.005: a voxel in the middle shell", fabs(q[at[1]] - REF_0005[2]) < 1e-5);
    MU_ASSERT("classic, h 0.005: a voxel in the dark shell", fabs(q[at[2]] - REF_0005[3]) < 1e-5);

    free(p);
    free(q);
}

/* A patch radius of 2 on a thin volume: the slabs of the classic estimator
   used to overlap there and two threads wrote the same voxels. */
static void test_classic_large_patch_repeatable(void)
{
    const int d[3] = {40, 36, 32};
    const int n = d[0] * d[1] * d[2];
    float *src = shells(d, 0.03, 1.0, 17u);
    float *first = copy_of(src, n);
    int rep, differs = 0;

    ornlm(first, 2, 2, 0.05f, 0.05f, d);
    for (rep = 0; rep < 8; rep++)
    {
        float *again = copy_of(src, n);

        ornlm(again, 2, 2, 0.05f, 0.05f, d);
        differs |= memcmp(first, again, sizeof(float) * (size_t)n) != 0;
        free(again);
    }
    MU_ASSERT("classic with f = 2 on 32 slices is repeatable", !differs);
    free(src);
    free(first);
}

/* ------------------------------------------------------------------ */
/* the estimator of CAT12                                              */
/* ------------------------------------------------------------------ */

static void test_threads_do_not_change_the_result(void)
{
    const int d[3] = {37, 41, 29};
    const int n = d[0] * d[1] * d[2];
    static const int nthreads[] = {1, 2, 3, 5, 16};
    float *src = shells(d, 0.04, 100.0, 5u);
    float *ref = copy_of(src, n);
    CAT_OrnlmOptions opt;
    int i, differs = 0;

    CAT_OrnlmOptionsInit(&opt);
    opt.sigma = 0.03f;
    CAT_Ornlm(ref, d, 3, 1, 0.05f, &opt);
    for (i = 0; i < 5; i++)
    {
        float *p = copy_of(src, n);

        opt.nthreads = nthreads[i];
        CAT_Ornlm(p, d, 3, 1, 0.05f, &opt);
        differs |= memcmp(ref, p, sizeof(float) * (size_t)n) != 0;
        free(p);
    }
    MU_ASSERT("the result is the same for 1, 2, 3, 5, 8 and 16 threads", !differs);
    free(src);
    free(ref);
}

/* At an h far below the patch distances the classic float weights underflow
   and nothing is filtered; relative to the best patch they cannot. */
static void test_small_h_still_filters(void)
{
    const int d[3] = {40, 40, 40};
    const int n = d[0] * d[1] * d[2];
    float *src = shells(d, 0.05, 1.0, 9u);
    float *cls = copy_of(src, n), *cur = copy_of(src, n);
    CAT_OrnlmOptions opt;
    double m, sd_in, sd_cls, sd_cur;

    core_stats(src, d, &m, &sd_in);
    ornlm(cls, 3, 1, 0.002f, 0.0f, d);
    CAT_OrnlmOptionsInit(&opt);
    opt.sigma = 0.0f;
    CAT_Ornlm(cur, d, 3, 1, 0.002f, &opt);
    core_stats(cls, d, &m, &sd_cls);
    core_stats(cur, d, &m, &sd_cur);

    MU_ASSERT("classic: h = 0.002 leaves the noise (weights underflow)", sd_cls > 0.97 * sd_in);
    MU_ASSERT("h = 0.002 still averages with the best patch", sd_cur < 0.85 * sd_in);
    free(src);
    free(cls);
    free(cur);
}

/* The Rician correction of a block of low intensity: the classic estimate
   max(0, m2 - 2 sigma^2) is 0 there, the new one keeps 10% of sqrt(m2). */
static void test_no_new_zeros(void)
{
    const int d[3] = {40, 40, 40};
    const int n = d[0] * d[1] * d[2];
    float *src = shells(d, 0.03, 1.0, 21u);
    float *cls, *cur;
    CAT_OrnlmOptions opt;
    int i, zeros_in = 0, zeros_cls = 0, zeros_cur = 0;

    for (i = 0; i < n; i++)
    {
        src[i] += 0.001f; /* no zeros to begin with */
        zeros_in += src[i] == 0.0f;
    }
    cls = copy_of(src, n);
    cur = copy_of(src, n);
    ornlm(cls, 3, 1, 0.05f, 0.05f, d);
    CAT_OrnlmOptionsInit(&opt);
    opt.sigma = 0.05f;
    CAT_Ornlm(cur, d, 3, 1, 0.05f, &opt);
    for (i = 0; i < n; i++)
    {
        zeros_cls += cls[i] == 0.0f;
        zeros_cur += cur[i] == 0.0f;
    }
    MU_ASSERT("the phantom has no zeros", zeros_in == 0);
    MU_ASSERT("classic: the dark background becomes 0", zeros_cls > n / 10);
    MU_ASSERT("no voxel becomes 0", zeros_cur == 0);
    free(src);
    free(cls);
    free(cur);
}

/* A block without a similar patch keeps its input, sign included: a volume
   below zero has no block with a positive local mean. */
static void test_negative_values_are_kept(void)
{
    const int d[3] = {24, 24, 24};
    const int n = d[0] * d[1] * d[2];
    float *src = shells(d, 0.03, 1.0, 3u);
    float *cls, *cur;
    CAT_OrnlmOptions opt;
    double dmax = 0.0;
    int i, positive_cls = 0;

    for (i = 0; i < n; i++)
        src[i] = -1.0f - src[i];
    cls = copy_of(src, n);
    cur = copy_of(src, n);
    CAT_OrnlmOptionsInit(&opt);
    opt.normalize = 0;
    CAT_Ornlm(cur, d, 3, 1, 0.05f, &opt);
    opt.classic = 1;
    CAT_Ornlm(cls, d, 3, 1, 0.05f, &opt);
    for (i = 0; i < n; i++)
        positive_cls += cls[i] >= 0.0f;

    /* up to rounding: a voxel is the mean of the blocks that contain it */
    for (i = 0; i < n; i++)
        dmax = (fabs((double)cur[i] - (double)src[i]) > dmax) ? fabs((double)cur[i] - (double)src[i]) : dmax;
    MU_ASSERT("a volume below zero comes back unchanged", dmax < 1e-6);
    MU_ASSERT("classic: the sign is lost", positive_cls == n);
    free(src);
    free(cls);
    free(cur);
}

/* The mean of a Rician signal lies above the signal; with the noise SD the
   filter takes most of that bias out. */
static void test_rician_bias(void)
{
    const int d[3] = {40, 40, 40};
    const int n = d[0] * d[1] * d[2];
    const double sigma = 0.3;
    float *src = (float *)malloc(sizeof(float) * (size_t)n);
    float *cur;
    CAT_OrnlmOptions opt;
    double s_in = 0.0, s_out = 0.0;
    int i;

    rng_state = 77u;
    for (i = 0; i < n; i++)
        src[i] = rician(1.0, sigma);
    cur = copy_of(src, n);

    CAT_OrnlmOptionsInit(&opt);
    opt.normalize = 0;
    opt.sigma = (float)sigma;
    CAT_Ornlm(cur, d, 3, 1, (float)sigma, &opt);
    for (i = 0; i < n; i++)
    {
        s_in += (double)src[i];
        s_out += (double)cur[i];
    }
    s_in /= n;
    s_out /= n;

    MU_ASSERT("the input mean is biased upwards", s_in > 1.03);
    MU_ASSERT("the filtered mean is within 1% of the signal", fabs(s_out - 1.0) < 0.01);
    free(src);
    free(cur);
}

static void test_sigma_map(void)
{
    const int d[3] = {32, 30, 28};
    const int n = d[0] * d[1] * d[2];
    float *src = shells(d, 0.04, 250.0, 12u);
    float *scalar = copy_of(src, n), *mapped = copy_of(src, n), *varied = copy_of(src, n);
    float *map = (float *)malloc(sizeof(float) * (size_t)n);
    CAT_OrnlmOptions opt;
    int i;

    CAT_OrnlmOptionsInit(&opt);
    opt.sigma = 0.03f;
    CAT_Ornlm(scalar, d, 3, 1, 0.05f, &opt);

    for (i = 0; i < n; i++)
        map[i] = 0.03f;
    opt.sigma_map = map;
    CAT_Ornlm(mapped, d, 3, 1, 0.05f, &opt);
    MU_ASSERT("a constant sigma map is the scalar sigma",
              memcmp(scalar, mapped, sizeof(float) * (size_t)n) == 0);

    for (i = 0; i < n; i++)
        map[i] = (i < n / 2) ? 0.03f : 0.06f;
    CAT_Ornlm(varied, d, 3, 1, 0.05f, &opt);
    MU_ASSERT("the map acts where it differs", memcmp(scalar, varied, sizeof(float) * (size_t)n) != 0);
    MU_ASSERT("and only there", memcmp(scalar, varied, sizeof(float) * (size_t)(n / 2 - 4 * d[0] * d[1])) == 0);

    free(src);
    free(scalar);
    free(mapped);
    free(varied);
    free(map);
}

static void test_nan(void)
{
    const int d[3] = {24, 24, 24};
    const int n = d[0] * d[1] * d[2];
    const int at = (12 * d[1] + 12) * d[0] + 12;
    float *src = shells(d, 0.03, 1.0, 31u);
    float *cur, *rep, *cls;
    CAT_OrnlmOptions opt;
    int i, nan_cur = 0, nan_rep = 0;

    src[at] = NAN;
    cur = copy_of(src, n);
    rep = copy_of(src, n);
    cls = copy_of(src, n);

    CAT_OrnlmOptionsInit(&opt);
    opt.sigma = 0.02f;
    CAT_Ornlm(cur, d, 3, 1, 0.05f, &opt);
    opt.replace_nan = 1;
    opt.nan_value = -3.0f;
    CAT_Ornlm(rep, d, 3, 1, 0.05f, &opt);
    ornlm(cls, 3, 1, 0.05f, 0.05f, d);
    for (i = 0; i < n; i++)
    {
        nan_cur += isnan(cur[i]) != 0;
        nan_rep += isnan(rep[i]) != 0;
    }
    MU_ASSERT("a NaN voxel stays NaN and does not spread", nan_cur == 1 && isnan(cur[at]));
    MU_ASSERT("replace_nan sets it to nan_value", nan_rep == 0 && rep[at] == -3.0f);
    MU_ASSERT("classic: NaN becomes 0", cls[at] == 0.0f);

    /* h <= 0 returns the input, with the NaN replaced if asked for */
    memcpy(rep, src, sizeof(float) * (size_t)n);
    CAT_Ornlm(rep, d, 3, 1, 0.0f, &opt);
    MU_ASSERT("h = 0 still replaces NaN", rep[at] == -3.0f);
    rep[at] = src[at];
    MU_ASSERT("and returns the input otherwise", memcmp(rep, src, sizeof(float) * (size_t)n) == 0);

    free(src);
    free(cur);
    free(rep);
    free(cls);
}

/* One slice is filtered as an image.  The classic variance has no neighbours
   there (it skips the first slice), so it filters nothing. */
static void test_single_slice(void)
{
    const int d[3] = {64, 64, 1};
    const int n = d[0] * d[1];
    float *src = shells(d, 0.05, 1.0, 41u);
    float *cur = copy_of(src, n), *big = copy_of(src, n);
    CAT_OrnlmOptions opt;
    double m, sd_in, sd_cur;
    int i, finite = 1;

    core_stats(src, d, &m, &sd_in);
    CAT_OrnlmOptionsInit(&opt);
    opt.sigma = 0.0f;
    CAT_Ornlm(cur, d, 3, 1, 0.05f, &opt);
    core_stats(cur, d, &m, &sd_cur);
    MU_ASSERT("a single slice is filtered", sd_cur < 0.7 * sd_in);

    /* a patch radius larger than the slice count must stay inside the volume */
    CAT_Ornlm(big, d, 3, 2, 0.05f, &opt);
    for (i = 0; i < n; i++)
        finite &= isfinite(big[i]) != 0;
    MU_ASSERT("a patch radius of 2 on one slice gives finite values", finite);

    free(src);
    free(cur);
    free(big);
}

/* h and sigma are fractions of the image maximum unless normalize is off,
   and the defaults apply no Rician correction */
static void test_units(void)
{
    const int d[3] = {30, 30, 30};
    const int n = d[0] * d[1] * d[2];
    float *src = shells(d, 0.04, 1.0, 51u);
    float *a = copy_of(src, n), *b = copy_of(src, n), *c;
    CAT_OrnlmOptions opt;
    float maxv = 0.0f;
    double dmax_ab = 0.0, dmax_ac = 0.0;
    int i;

    for (i = 0; i < n; i++)
    {
        if (src[i] > maxv)
            maxv = src[i];
        b[i] = src[i] * 1000.0f;
    }
    c = copy_of(b, n);

    CAT_OrnlmOptionsInit(&opt);
    opt.sigma = -1.0f; /* equal to h, in whatever units h has */
    CAT_Ornlm(a, d, 3, 1, 0.05f, &opt);
    CAT_Ornlm(b, d, 3, 1, 0.05f, &opt);
    opt.normalize = 0;
    CAT_Ornlm(c, d, 3, 1, 0.05f * maxv * 1000.0f, &opt);
    for (i = 0; i < n; i++)
    {
        const double dab = fabs((double)b[i] / 1000.0 - (double)a[i]);
        const double dac = fabs((double)c[i] / 1000.0 - (double)a[i]);

        if (dab > dmax_ab)
            dmax_ab = dab;
        if (dac > dmax_ac)
            dmax_ac = dac;
    }
    MU_ASSERT("scaling the image scales the result", dmax_ab < 1e-4);
    MU_ASSERT("image units with h * maximum give the same", dmax_ac < 1e-3);
    MU_ASSERT("invalid arguments are refused", CAT_Ornlm(a, d, -1, 1, 0.05f, NULL) == 1 &&
                                                CAT_Ornlm(NULL, d, 3, 1, 0.05f, NULL) == 1);

    /* NULL options are the defaults, and those are sigma = 0 */
    memcpy(a, src, sizeof(float) * (size_t)n);
    memcpy(b, src, sizeof(float) * (size_t)n);
    CAT_OrnlmOptionsInit(&opt);
    opt.sigma = 0.0f;
    CAT_Ornlm(a, d, 3, 1, 0.05f, &opt);
    CAT_Ornlm(b, d, 3, 1, 0.05f, NULL);
    MU_ASSERT("the default is no Rician correction", memcmp(a, b, sizeof(float) * (size_t)n) == 0);
    free(src);
    free(a);
    free(b);
    free(c);
}

/* ------------------------------------------------------------------ */
/* strength from the noise of the image                                */
/* ------------------------------------------------------------------ */

static void test_adaptive(void)
{
    const int d[3] = {72, 72, 72};
    const int n = d[0] * d[1] * d[2];
    const double vx[3] = {1.0, 1.0, 1.0};
    const double sigma = 0.05, scale = 400.0;
    float *src = shells(d, sigma, scale, 61u);
    float *cur, *again, *off;
    CAT_OrnlmAdaptiveOptions opt;
    CAT_OrnlmNoise est, est2;
    double m, sd_in, sd_cur;
    int i, rc, zeros_moved = 0;

    /* a masked corner: zeros are missing values */
    for (i = 0; i < 6 * d[0] * d[1]; i++)
        src[i] = 0.0f;
    cur = copy_of(src, n);
    again = copy_of(src, n);
    off = copy_of(src, n);

    CAT_OrnlmAdaptiveOptionsInit(&opt);
    opt.clip = 0.0; /* the limit to the percentiles has its own test */
    rc = CAT_OrnlmAdaptive(cur, d, vx, &opt, &est);
#ifdef PRINT_REFERENCE
    printf("adaptive: sigma %g (truth %g), tissue %g, nsr %g, nvox %d\n", est.sigma, sigma * scale, est.tissue, est.nsr, est.nvox);
#endif
    MU_ASSERT("the noise is estimated", rc == 0 && est.nvox > 1000);
    /* cat_vol_ornlm of CAT12 finds 20.35 and 405.1 on this phantom */
    MU_ASSERT("the noise SD is within 5% of the truth", fabs(est.sigma / (sigma * scale) - 1.0) < 0.05);
    MU_ASSERT("the dominant tissue is the bright core", fabs(est.tissue / scale - 1.0) < 0.05);
    MU_ASSERT("NSR is their ratio", fabs(est.nsr - est.sigma / est.tissue) < 1e-12);
    MU_ASSERT("strength 0.5 makes h the NSR", fabs(est.h - est.nsr) < 1e-12);
    MU_ASSERT("the weight follows the noise floor", fabs(est.blend - (1.0 - 0.015 / est.nsr)) < 1e-12);

    core_stats(src, d, &m, &sd_in);
    core_stats(cur, d, &m, &sd_cur);
    MU_ASSERT("the noise in the core is more than halved", sd_cur < 0.5 * sd_in);

    for (i = 0; i < n; i++)
        zeros_moved += (src[i] == 0.0f) != (cur[i] == 0.0f);
    MU_ASSERT("zeros stay zeros and no new ones appear", zeros_moved == 0);

    opt.nthreads = 3;
    CAT_OrnlmAdaptive(again, d, vx, &opt, &est2);
    MU_ASSERT("the result does not depend on the threads",
              memcmp(cur, again, sizeof(float) * (size_t)n) == 0 && est2.sigma == est.sigma);

    /* strength 0 estimates only */
    opt.strength = 0.0;
    rc = CAT_OrnlmAdaptive(off, d, vx, &opt, &est2);
    MU_ASSERT("strength 0 leaves the image and still reports the noise",
              rc == 0 && est2.sigma == est.sigma && est2.h == 0.0 && est2.blend == 0.0 &&
              memcmp(off, src, sizeof(float) * (size_t)n) == 0);

    /* a given noise below the floor: nothing is applied */
    CAT_OrnlmAdaptiveOptionsInit(&opt);
    opt.clip = 0.0;
    opt.noise = 0.01;
    rc = CAT_OrnlmAdaptive(off, d, vx, &opt, &est2);
    MU_ASSERT("noise below the floor leaves the image",
              rc == 0 && est2.nsr == 0.01 && est2.blend == 0.0 &&
              memcmp(off, src, sizeof(float) * (size_t)n) == 0);

    free(src);
    free(cur);
    free(again);
    free(off);
}

/* The output is limited to the 0.01 and 99.99 percentiles of the input, as
   cat_vol_ornlm does, whether the image is filtered or not. */
static void test_adaptive_clip(void)
{
    const int d[3] = {72, 72, 72};
    const int n = d[0] * d[1] * d[2];
    const double vx[3] = {1.0, 1.0, 1.0};
    float *src = shells(d, 0.05, 400.0, 61u);
    float *cut, *sorted, hi, max_in = 0.0f, max_cut = 0.0f;
    CAT_OrnlmAdaptiveOptions opt;
    int i, rc, above = 0, changed_below = 0;

    for (i = 0; i < 6 * d[0] * d[1]; i++)
        src[i] = 0.0f;
    src[n / 2] = 5000.0f; /* a spike */
    cut = copy_of(src, n);
    sorted = copy_of(src, n);

    CAT_OrnlmAdaptiveOptionsInit(&opt);
    opt.strength = 0.0; /* no filtering: only the limit acts */
    rc = CAT_OrnlmAdaptive(cut, d, vx, &opt, NULL);

    /* the 99.99 percentile of the input, by sorting (MATLAB's rule) */
    {
        int a, b;
        const double r = 0.9999 * n + 0.5;
        const int lo = (int)floor(r);

        for (a = 0; a < 40; a++) /* the largest values are all that is needed */
        {
            int m = a;

            for (b = a + 1; b < n; b++)
                m = (sorted[b] > sorted[m]) ? b : m;
            hi = sorted[a];
            sorted[a] = sorted[m];
            sorted[m] = hi;
        }
        /* sorted[0..39] descending: order statistic k (1-based ascending) is sorted[n - k] */
        hi = sorted[n - lo] + (float)(r - lo) * (sorted[n - lo - 1] - sorted[n - lo]);
    }
    for (i = 0; i < n; i++)
    {
        max_in = (src[i] > max_in) ? src[i] : max_in;
        max_cut = (cut[i] > max_cut) ? cut[i] : max_cut;
        above += src[i] > hi;
        changed_below += (src[i] <= hi) && (cut[i] != src[i]);
    }
    MU_ASSERT("the limit acts without filtering", rc == 0 && max_in == 5000.0f);
    MU_ASSERT("the maximum is the 99.99 percentile of the input", fabsf(max_cut - hi) < 1e-3f * hi);
    MU_ASSERT("about 0.01% of the voxels are above it", above > 0 && above <= n / 10000 + 1);
    MU_ASSERT("nothing below it changes", changed_below == 0);

    free(src);
    free(cut);
    free(sorted);
}

static void test_adaptive_without_tissue(void)
{
    const int d[3] = {40, 40, 40};
    const int n = d[0] * d[1] * d[2];
    float *zero = (float *)calloc((size_t)n, sizeof(float));
    float *ref = (float *)calloc((size_t)n, sizeof(float));
    CAT_OrnlmNoise est;
    int rc;

    rc = CAT_OrnlmAdaptive(zero, d, NULL, NULL, &est);
    MU_ASSERT("an empty image cannot be estimated and is left alone",
              rc == 2 && isnan(est.nsr) && est.h == 0.0 &&
              memcmp(zero, ref, sizeof(float) * (size_t)n) == 0);
    MU_ASSERT("invalid arguments are refused", CAT_OrnlmAdaptive(NULL, d, NULL, NULL, NULL) == 1);
    free(zero);
    free(ref);
}

/* A noise estimate needs enough voxels of homogeneous tissue.  A cube of 9
 * voxels leaves 19 of them after the erosions, from which cat_vol_ornlm.m
 * would still set the strength of the filter; 12 voxels leave 208. */
static void test_adaptive_few_voxels(void)
{
    const int d[3] = {40, 40, 40};
    const int n = d[0] * d[1] * d[2];
    int size;

    for (size = 9; size <= 12; size += 3)
    {
        float *img = (float *)calloc((size_t)n, sizeof(float));
        float *ref;
        CAT_OrnlmNoise est;
        int lo = 20 - size / 2, x, y, z, rc;

        rng_state = 7u;
        for (z = lo; z < lo + size; z++)
            for (y = lo; y < lo + size; y++)
                for (x = lo; x < lo + size; x++)
                    img[(z * d[1] + y) * d[0] + x] = (float)(100.0 + 4.0 * nrand());
        ref = copy_of(img, n);
        rc = CAT_OrnlmAdaptive(img, d, NULL, NULL, &est);
        if (size == 9)
            MU_ASSERT("a handful of tissue voxels is no noise estimate, and the image is left alone",
                      rc == 2 && est.nvox > 0 && est.nvox < 30 && isnan(est.nsr) &&
                      memcmp(img, ref, sizeof(float) * (size_t)n) == 0);
        else
            MU_ASSERT("a few hundred are, within a quarter of the true noise",
                      rc == 0 && est.nvox > 100 && fabs(est.nsr / 0.04 - 1.0) < 0.25 && est.blend > 0.0);
        free(img);
        free(ref);
    }
}

int main(void)
{
    MU_RUN_TEST(test_classic_reference);
    MU_RUN_TEST(test_classic_large_patch_repeatable);
    MU_RUN_TEST(test_threads_do_not_change_the_result);
    MU_RUN_TEST(test_small_h_still_filters);
    MU_RUN_TEST(test_no_new_zeros);
    MU_RUN_TEST(test_negative_values_are_kept);
    MU_RUN_TEST(test_rician_bias);
    MU_RUN_TEST(test_sigma_map);
    MU_RUN_TEST(test_nan);
    MU_RUN_TEST(test_single_slice);
    MU_RUN_TEST(test_units);
    MU_RUN_TEST(test_adaptive);
    MU_RUN_TEST(test_adaptive_clip);
    MU_RUN_TEST(test_adaptive_without_tissue);
    MU_RUN_TEST(test_adaptive_few_voxels);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
