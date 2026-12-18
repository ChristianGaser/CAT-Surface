#include "minunit.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_UnifiedSeg.h"

/*
 * Unified segmentation on an analytic head phantom.
 *
 * The phantom is a head of concentric shells: a white matter core whose
 * surface is folded by a few sinusoids, grey matter, CSF, bone, soft tissue
 * and air.  The five templates are its class maps smoothed from coarse
 * (Template_0) to fine (Template_4).  The image shows the same head at
 * another position, zoom and rotation and with a smooth deformation, with one
 * intensity per class, a smooth bias field and noise.  Class maps and the
 * image are evaluated from the formula, so the truth is known at every voxel.
 */

#define TX 45
#define TY 53
#define TZ 45
#define TVOX 4.0

#define IX 50
#define IY 58
#define IZ 50
#define IVOX 3.6

#define NCLS CAT_USEG_NCLASSES

static const size_t NT = (size_t)TX * TY * TZ;
static const size_t NI = (size_t)IX * IY * IZ;

/* intensity of GM, WM, CSF, bone, soft tissue, air; soft tissue varies by
 * +-30 around its value, as fat and muscle do */
static const double MU[NCLS] = {65.0, 100.0, 30.0, 12.0, 150.0, 3.0};

/* voxels deep in white matter that can be made brighter: every third one
 * along each axis within HOT_RADIUS mm (template) of the centre of the head,
 * too few to widen the Gaussian of white matter by much; HOT_Z is how many SD
 * of white matter they are raised by */
#define HOT_RADIUS 12.0
#define HOT_Z 5.6

/** \brief Smooth step from 1 (inside, d < 0) to 0 (outside), width w mm. */
static double
inside(double d, double w)
{
    return 0.5 * (1.0 - tanh(d / w));
}

/* an island of grey matter outside the head, in the templates and the image,
 * that the cleanup must take out of the brain classes */
static double affine_zoom(const double A[16]);
static int island = 0;
#define ISLAND_X 76.0
#define ISLAND_RADIUS 9.0

/* a sheet between CSF and grey matter in intensity inside the CSF, in the
 * image only, as dura and vessels are; with it the CSF reaches to a radius of
 * 52 mm instead of 46, so that the sheet lies more than two voxels of the
 * image from the cortex */
static int dura = 0;
#define DURA_RADIUS 48.5
#define DURA_HALF 1.0

/** \brief Radius of the ellipsoidal shells at template position (x, y, z) in mm. */
static double
phantom_radius(double x, double y, double z)
{
    return 67.0 * sqrt((x * x) / (67.0 * 67.0) + (y * y) / (80.0 * 80.0) + (z * z) / (67.0 * 67.0));
}

/** \brief Class probabilities at template position (x, y, z) in mm. */
static void
phantom(double x, double y, double z, double p[NCLS])
{
    double r = phantom_radius(x, y, z);
    double fold = 4.0 * sin(0.13 * x) * cos(0.11 * y) + 2.7 * sin(0.09 * z + 0.15 * y);
    double w = 1.9;
    double in0 = inside(r - (25.0 + fold), w);          /* white matter */
    double in1 = inside(r - 38.0, w);                   /* brain */
    double in2 = inside(r - (dura ? 52.0 : 46.0), w);   /* inside the skull */
    double in3 = inside(r - (dura ? 58.0 : 55.0), w);   /* skull */
    double in4 = inside(r - 65.0, w);                   /* head */

    p[1] = in0;
    p[0] = (in1 - in0 > 0.0) ? in1 - in0 : 0.0;
    p[2] = (in2 - in1 > 0.0) ? in2 - in1 : 0.0;
    p[3] = (in3 - in2 > 0.0) ? in3 - in2 : 0.0;
    p[4] = (in4 - in3 > 0.0) ? in4 - in3 : 0.0;
    p[5] = 1.0 - in4;
    if (island)
    {
        double d = sqrt((x - ISLAND_X) * (x - ISLAND_X) + y * y + z * z);
        double is = inside(d - ISLAND_RADIUS, w);
        int k;
        for (k = 0; k < NCLS; k++) p[k] *= 1.0 - is;
        p[0] += is;
    }
}

/** \brief NIfTI-style matrix of a grid centred on the origin. */
static void
grid_matrix(int nx, int ny, int nz, double vox, double M[16])
{
    memset(M, 0, sizeof(double) * 16);
    M[0] = M[5] = M[10] = vox;
    M[3] = -vox * (nx - 1) / 2.0;
    M[7] = -vox * (ny - 1) / 2.0;
    M[11] = -vox * (nz - 1) / 2.0;
    M[15] = 1.0;
}

/**
 * \brief The world mapping from the image to the template: a zoom of 1.1, a
 *        rotation of 0.1 rad about z and a shift.
 */
static void
true_affine(double A[16])
{
    double c = cos(0.1), s = sin(0.1), zoom = 1.1;

    memset(A, 0, sizeof(double) * 16);
    A[0] = zoom * c;
    A[1] = -zoom * s;
    A[4] = zoom * s;
    A[5] = zoom * c;
    A[10] = zoom;
    A[3] = 6.0;
    A[7] = -4.0;
    A[11] = 5.0;
    A[15] = 1.0;
}

/** \brief Template position of the image position s: affine, then a smooth deformation. */
static void
to_template(const double s[3], double t[3])
{
    double A[16], a[3];
    int r;

    true_affine(A);
    for (r = 0; r < 3; r++) a[r] = A[r * 4] * s[0] + A[r * 4 + 1] * s[1] + A[r * 4 + 2] * s[2] + A[r * 4 + 3];
    t[0] = a[0] + 3.0 * sin(0.03 * a[1] + 0.3) * cos(0.026 * a[2]);
    t[1] = a[1] + 2.4 * sin(0.026 * a[0]) * cos(0.034 * a[2] + 0.2);
    t[2] = a[2] + 1.8 * cos(0.03 * a[0] + 0.1) * sin(0.022 * a[1]);
}

/** \brief Log of the bias field at image position s. */
static double
log_bias(const double s[3])
{
    return 0.25 * sin(s[0] / 45.0 + 0.3) + 0.2 * cos(s[1] / 50.0) - 0.15 * sin(s[2] / 40.0);
}

/** \brief Box smoothing with radius r voxels along each axis, in place. */
static void
box_smooth(float *v, int r)
{
    float *t = (float *)malloc(sizeof(float) * NT);
    int d[3] = {TX, TY, TZ}, ax, i, j, k, o;

    for (ax = 0; ax < 3; ax++)
    {
        memcpy(t, v, sizeof(float) * NT);
        for (k = 0; k < TZ; k++)
            for (j = 0; j < TY; j++)
                for (i = 0; i < TX; i++)
                {
                    int c[3] = {i, j, k};
                    double s = 0.0;
                    int n = 0;
                    for (o = -r; o <= r; o++)
                    {
                        int cc[3] = {c[0], c[1], c[2]};
                        cc[ax] += o;
                        if (cc[ax] < 0 || cc[ax] >= d[ax]) continue;
                        s += t[cc[0] + (size_t)TX * (cc[1] + (size_t)TY * cc[2])];
                        n++;
                    }
                    v[i + (size_t)TX * (j + (size_t)TY * k)] = (float)(s / n);
                }
    }
    free(t);
}

/** \brief The five templates of six classes, smoothed coarse to fine. */
static float **
make_templates(void)
{
    float **tpl = (float **)malloc(sizeof(float *) * CAT_SHOOT_NTEMPLATES);
    double M[16], p[NCLS];
    int l, i, j, k, c;

    grid_matrix(TX, TY, TZ, TVOX, M);
    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++)
    {
        tpl[l] = (float *)malloc(sizeof(float) * NCLS * NT);
        for (k = 0; k < TZ; k++)
            for (j = 0; j < TY; j++)
                for (i = 0; i < TX; i++)
                {
                    size_t v = i + (size_t)TX * (j + (size_t)TY * k);
                    phantom(M[0] * i + M[3], M[5] * j + M[7], M[10] * k + M[11], p);
                    /* no class falls below 1e-4, as in CAT's templates */
                    for (c = 0; c < NCLS; c++)
                        tpl[l][c * NT + v] = (float)((p[c] + 1e-4) / (1.0 + NCLS * 1e-4));
                }
        if (l < CAT_SHOOT_NTEMPLATES - 1)
            for (c = 0; c < NCLS; c++) box_smooth(tpl[l] + c * NT, (CAT_SHOOT_NTEMPLATES - l) / 2);
    }
    return tpl;
}

static void
free_templates(float **tpl)
{
    int l;
    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) free(tpl[l]);
    free(tpl);
}

/** \brief A normal deviate from a linear congruential generator. */
static double
lcg_normal(unsigned long long *state)
{
    double u1, u2;
    *state = *state * 6364136223846793005ULL + 1442695040888963407ULL;
    u1 = ((double)((*state >> 11) & 0xFFFFFFFFFFFFFULL) + 0.5) / 4503599627370496.0;
    *state = *state * 6364136223846793005ULL + 1442695040888963407ULL;
    u2 = ((double)((*state >> 11) & 0xFFFFFFFFFFFFFULL) + 0.5) / 4503599627370496.0;
    return sqrt(-2.0 * log(u1)) * cos(6.283185307179586 * u2);
}

/** \brief Whether voxel (i, j, k) at template position t is one of the bright ones. */
static int
is_hot(int i, int j, int k, const double t[3])
{
    return i % 3 == 0 && j % 3 == 0 && k % 3 == 0 &&
           sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]) < HOT_RADIUS;
}

static double hot_factor = 1.0; /* brightness of these voxels */

/**
 * \brief The image on grid d with voxel-to-world matrix M, with noise of SD
 *        sd and the bias field, and the class of every voxel (truth).
 */
static void
make_image_on(float *img, unsigned char *truth, double sd, int with_bias, const int d[3],
              const double M[16])
{
    double p[NCLS], s[3], t[3];
    unsigned long long state = 12345ULL;
    int i, j, k, c;

    for (k = 0; k < d[2]; k++)
        for (j = 0; j < d[1]; j++)
            for (i = 0; i < d[0]; i++)
            {
                size_t v = i + (size_t)d[0] * (j + (size_t)d[1] * k);
                double val = 0.0;
                int best = 0;
                s[0] = M[0] * i + M[3];
                s[1] = M[5] * j + M[7];
                s[2] = M[10] * k + M[11];
                to_template(s, t);
                phantom(t[0], t[1], t[2], p);
                for (c = 0; c < NCLS; c++)
                {
                    double mu = MU[c];
                    if (c == 4) mu += 30.0 * sin(0.07 * t[1] + 0.05 * t[2]);
                    val += p[c] * mu;
                    if (p[c] > p[best]) best = c;
                }
                if (is_hot(i, j, k, t)) val *= hot_factor;
                if (dura)
                {
                    /* 60% of the way from CSF to grey matter: on a 0.75 mm
                     * MPRAGE such a rim lay 49% of the way (median), 72%
                     * (90th percentile) */
                    double sh = inside(fabs(phantom_radius(t[0], t[1], t[2]) - DURA_RADIUS) - DURA_HALF, 0.3);
                    val = (1.0 - sh) * val + sh * (MU[2] + 0.6 * (MU[0] - MU[2]));
                }
                if (with_bias) val *= exp(log_bias(s));
                val += sd * lcg_normal(&state);
                img[v] = (float)((val > 0.2) ? val : 0.2);
                if (truth) truth[v] = (unsigned char)best;
            }
}

/** \brief make_image_on() on the image grid of the phantom. */
static void
make_image(float *img, unsigned char *truth, double sd, int with_bias)
{
    const int d[3] = {IX, IY, IZ};
    double M[16];

    grid_matrix(IX, IY, IZ, IVOX, M);
    make_image_on(img, truth, sd, with_bias, d, M);
}

/** \brief Dice coefficient of class c between the largest posterior and the truth. */
static double
dice(const unsigned char *prob, const unsigned char *truth, int c)
{
    size_t v, a = 0, b = 0, ab = 0;
    int k;

    for (v = 0; v < NI; v++)
    {
        int best = 0;
        for (k = 1; k < NCLS; k++)
            if (prob[k * NI + v] > prob[best * NI + v]) best = k;
        a += (best == c);
        b += (truth[v] == c);
        ab += (best == c && truth[v] == c);
    }
    return (a + b) ? 2.0 * (double)ab / (double)(a + b) : 0.0;
}

/** \brief Options for the phantom: its voxels are 4 mm, one Gaussian per class. */
static void
phantom_options(CAT_UnifiedSegOpts *o)
{
    int k;

    CAT_UnifiedSegOptionsInit(o);
    for (k = 0; k < NCLS; k++) o->ngaus[k] = 1;
    o->shoot.lowres = 6.5;
    o->samp = 7.0;
}

static int
run_all(const float *img, float **tpl, const CAT_UnifiedSegOpts *o, unsigned char *prob,
        float *label, unsigned char *pve, float *bias, CAT_UnifiedSegResult *res)
{
    const float *t[CAT_SHOOT_NTEMPLATES];
    const int dims[3] = {IX, IY, IZ}, tdims[3] = {TX, TY, TZ};
    double M[16], Mt[16];
    int l;

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) t[l] = tpl[l];
    grid_matrix(IX, IY, IZ, IVOX, M);
    grid_matrix(TX, TY, TZ, TVOX, Mt);
    return CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, o, prob, label, pve, NULL,
                          bias, NULL, NULL, NULL, res);
}

static int
run(const float *img, float **tpl, const CAT_UnifiedSegOpts *o, unsigned char *prob,
    float *label, float *bias, CAT_UnifiedSegResult *res)
{
    const float *t[CAT_SHOOT_NTEMPLATES];
    const int dims[3] = {IX, IY, IZ}, tdims[3] = {TX, TY, TZ};
    double M[16], Mt[16];
    int l;

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) t[l] = tpl[l];
    grid_matrix(IX, IY, IZ, IVOX, M);
    grid_matrix(TX, TY, TZ, TVOX, Mt);
    return CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, o, prob, label, NULL, NULL,
                          bias, NULL, NULL, NULL, res);
}

/** \brief The smaller variance of the Gaussians of GM and WM (one each). */
static double
tissue_variance(const CAT_UnifiedSegResult *res)
{
    double v = HUGE_VAL;
    int g;

    for (g = 0; g < res->n_gauss; g++)
        if (res->lkp[g] < 2 && res->vr[g] < v) v = res->vr[g];
    return v;
}

/* The classes, the affine matrix, the bias field and the label map of the
 * phantom are recovered, with both bases of the bias field. */
static void
test_phantom(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    float *label = (float *)malloc(sizeof(float) * NI);
    float *bias = (float *)malloc(sizeof(float) * NI);
    unsigned char *prob = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult res;
    double A[16], M[16], s[3], t[3], d, sxy = 0, sx = 0, sy = 0, sxx = 0, syy = 0, n = 0, lw = 0, lg = 0;
    size_t v, nw = 0, ng = 0;
    int model, i, j, k, ret;

    make_image(img, truth, 2.0, 1);
    grid_matrix(IX, IY, IZ, IVOX, M);
    for (model = CAT_USEG_BIAS_SPLINE; model >= CAT_USEG_BIAS_DCT; model--)
    {
        phantom_options(&o);
        o.bias_model = model;
        ret = run(img, tpl, &o, prob, label, bias, &res);
        MU_ASSERT("segmentation of the phantom succeeds", ret == 0);
        if (ret) continue;
        MU_ASSERT("grey matter is recovered", dice(prob, truth, 0) > 0.95);
        MU_ASSERT("white matter is recovered", dice(prob, truth, 1) > 0.97);
        MU_ASSERT("CSF is recovered", dice(prob, truth, 2) > 0.90);
        MU_ASSERT("bone is recovered", dice(prob, truth, 3) > 0.75);
        MU_ASSERT("soft tissue is recovered", dice(prob, truth, 4) > 0.70);
        MU_ASSERT("air is recovered", dice(prob, truth, 5) > 0.97);

        /* the affine matrix puts the centre of the head where it belongs */
        true_affine(A);
        s[0] = s[1] = s[2] = 0.0;
        to_template(s, t);
        d = 0.0;
        for (i = 0; i < 3; i++)
        {
            double e = res.affine[i * 4 + 3] - t[i];
            d += e * e;
        }
        /* (what the affine matrix leaves, the deformation takes) */
        MU_ASSERT("the affine matrix finds the position of the head", sqrt(d) < 8.0);
        d = pow(fabs(res.affine[0] * (res.affine[5] * res.affine[10] - res.affine[6] * res.affine[9]) -
                     res.affine[1] * (res.affine[4] * res.affine[10] - res.affine[6] * res.affine[8]) +
                     res.affine[2] * (res.affine[4] * res.affine[9] - res.affine[5] * res.affine[8])),
                1.0 / 3.0);
        MU_ASSERT("the affine matrix finds the zoom of the head", fabs(d - 1.1) < 0.05);

        /* the bias field is the inverse of the one applied, up to a factor */
        sxy = sx = sy = sxx = syy = n = 0.0;
        for (k = 0; k < IZ; k++)
            for (j = 0; j < IY; j++)
                for (i = 0; i < IX; i++)
                {
                    double x, y;
                    v = i + (size_t)IX * (j + (size_t)IY * k);
                    if (truth[v] > 2) continue; /* the brain */
                    s[0] = M[0] * i + M[3];
                    s[1] = M[5] * j + M[7];
                    s[2] = M[10] * k + M[11];
                    x = -log_bias(s);
                    y = log((double)bias[v]);
                    sx += x;
                    sy += y;
                    sxx += x * x;
                    syy += y * y;
                    sxy += x * y;
                    n += 1.0;
                }
        d = (sxy - sx * sy / n) / sqrt((sxx - sx * sx / n) * (syy - sy * sy / n));
        MU_ASSERT("the bias field is recovered", d > 0.95);

        /* the label is 3 in white and 2 in grey matter */
        lw = lg = 0.0;
        nw = ng = 0;
        for (k = 0; k < IZ; k++)
            for (j = 0; j < IY; j++)
                for (i = 0; i < IX; i++)
                {
                    double p[NCLS];
                    v = i + (size_t)IX * (j + (size_t)IY * k);
                    s[0] = M[0] * i + M[3];
                    s[1] = M[5] * j + M[7];
                    s[2] = M[10] * k + M[11];
                    to_template(s, t);
                    phantom(t[0], t[1], t[2], p);
                    if (p[1] > 0.99)
                    {
                        lw += label[v];
                        nw++;
                    }
                    if (p[0] > 0.99)
                    {
                        lg += label[v];
                        ng++;
                    }
                }
        MU_ASSERT("the label of pure white matter is 3", nw > 100 && fabs(lw / (double)nw - 3.0) < 0.1);
        MU_ASSERT("the label of pure grey matter is 2", ng > 100 && fabs(lg / (double)ng - 2.0) < 0.15);
        MU_ASSERT("partial volumes were estimated", res.pve_done);
        MU_ASSERT("the bias model is reported", res.bias_model == model && res.bias_coef != NULL);
        MU_ASSERT("the volumes are positive", res.volume[0] > 0 && res.volume[1] > 0);
        CAT_UnifiedSegResultFree(&res);
    }

    free(img);
    free(label);
    free(bias);
    free(prob);
    free(truth);
    free_templates(tpl);
}

/* The result does not depend on the number of threads, and voxels without
 * data keep their prior without disturbing the rest. */
static void
test_threads_and_missing(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    unsigned char *p1 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *p2 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult r1, r2;
    size_t v, bad = 0;
    int i, j, k, c, ret1, ret2;

    make_image(img, truth, 2.0, 1);
    phantom_options(&o);
    o.n_threads = 1;
    ret1 = run(img, tpl, &o, p1, NULL, NULL, &r1);
    o.n_threads = 3;
    ret2 = run(img, tpl, &o, p2, NULL, NULL, &r2);
    MU_ASSERT("both thread counts succeed", ret1 == 0 && ret2 == 0);
    if (!ret1 && !ret2)
    {
        MU_ASSERT("the class maps do not depend on the number of threads",
                  memcmp(p1, p2, NCLS * NI) == 0);
        MU_ASSERT("the parameters do not depend on the number of threads",
                  memcmp(r1.mn, r2.mn, sizeof(r1.mn)) == 0 && r1.ll == r2.ll);
    }
    CAT_UnifiedSegResultFree(&r1);
    CAT_UnifiedSegResultFree(&r2);

    /* a block without data in the brain */
    for (k = 20; k < 26; k++)
        for (j = 24; j < 30; j++)
            for (i = 20; i < 26; i++) img[i + (size_t)IX * (j + (size_t)IY * k)] = 0.0f;
    o.n_threads = 0;
    ret1 = run(img, tpl, &o, p2, NULL, NULL, &r1);
    MU_ASSERT("an image with missing voxels is segmented", ret1 == 0);
    if (!ret1)
    {
        for (v = 0; v < NI; v++)
        {
            int s = 0;
            for (c = 0; c < NCLS; c++) s += p2[c * NI + v];
            if (s < 252 || s > 258) bad++;
        }
        MU_ASSERT("the posteriors sum to one everywhere", bad == 0);
        MU_ASSERT("white matter is recovered next to missing voxels", dice(p2, truth, 1) > 0.9);
        /* the block lies in white matter: its prior says so */
        v = 23 + (size_t)IX * (27 + (size_t)IY * 23);
        MU_ASSERT("a voxel without data gets its prior", p2[1 * NI + v] > 128);
    }
    CAT_UnifiedSegResultFree(&r1);

    free(img);
    free(p1);
    free(p2);
    free(truth);
    free_templates(tpl);
}

/* Without noise the Gaussian of white matter degenerates; noise added for
 * the estimation alone gives it a width, and the segmentation is computed
 * from the image without it. */
static void
test_noise(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    float *label = (float *)malloc(sizeof(float) * NI);
    unsigned char *prob = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult res;
    double sd_plain = 0.0, sd_noise = 0.0, est_plain = 0.0, add, excess;
    int ret, g;

    make_image(img, truth, 0.0, 0);
    phantom_options(&o);
    ret = run(img, tpl, &o, prob, NULL, NULL, &res);
    MU_ASSERT("the image without noise is segmented", ret == 0);
    if (!ret)
    {
        MU_ASSERT("no noise is added unless asked for", res.noise_added == 0.0);
        est_plain = res.noise_estimated;
        for (g = 0; g < res.n_gauss; g++)
            if (res.lkp[g] == 1) sd_plain = sqrt(res.vr[g]);
    }
    CAT_UnifiedSegResultFree(&res);

    o.noise = 0.05;
    ret = run(img, tpl, &o, prob, label, NULL, &res);
    MU_ASSERT("the image is segmented with added noise", ret == 0);
    if (!ret)
    {
        /* the noise of the image and the added noise make up the level */
        MU_ASSERT("noise is added up to the level asked for",
                  fabs(sqrt(res.noise_added * res.noise_added + est_plain * est_plain) - 0.05) < 1e-3);
        for (g = 0; g < res.n_gauss; g++)
            if (res.lkp[g] == 1) sd_noise = sqrt(res.vr[g]);
        MU_ASSERT("the added noise widens the Gaussian of white matter", sd_noise > 1.5 * sd_plain);
        MU_ASSERT("grey matter is recovered with added noise", dice(prob, truth, 0) > 0.9);
        MU_ASSERT("white matter is recovered with added noise", dice(prob, truth, 1) > 0.95);
        /* the segmented image has no added noise: the pure tissues of the
         * partial volume model are narrower by it than the Gaussians.  The
         * Gaussians live in bias-corrected intensities and the difference is
         * taken over the brain voxels of the lattice, so the two agree only
         * roughly (the ratio is 0.91 here). */
        add = res.noise_added * (res.intensity_range[1] - res.intensity_range[0]);
        excess = tissue_variance(&res) - res.pve_sd * res.pve_sd;
        MU_ASSERT("partial volumes are estimated", res.pve_done);
        MU_ASSERT("the pure tissues lose the added noise", fabs(excess / (add * add) - 1.0) < 0.25);
    }
    CAT_UnifiedSegResultFree(&res);

    /* an image that is noisy already gets none */
    make_image(img, truth, 6.0, 0);
    o.noise = 0.01;
    ret = run(img, tpl, &o, prob, NULL, NULL, &res);
    MU_ASSERT("a noisy image gets no added noise",
              ret == 0 && res.noise_added == 0.0 && res.noise_estimated > est_plain);
    CAT_UnifiedSegResultFree(&res);

    free(img);
    free(label);
    free(prob);
    free(truth);
    free_templates(tpl);
}

/* White matter that is brighter than its Gaussian allows -- a gyrus next to
 * a coil element, steeper than the bias field can follow -- must stay brain.
 * With a floor of 1e-4 under the priors of the classes outside the brain, as
 * SPM and CAT's templates have it, the broad Gaussian of soft tissue takes
 * such voxels from about 4.5 SD above white matter and the label map gets a
 * hole: at HOT_Z all bright voxels of this phantom were lost (mean label
 * 0.02). Without the floor they stay brain up to about 7 SD. */
static void
test_bright_white_matter(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    float *label = (float *)malloc(sizeof(float) * NI);
    unsigned char *prob = (unsigned char *)malloc(NCLS * NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult res;
    double M[16], s[3], t[3], lab = 0.0, cv = 0.0;
    size_t v, nhot = 0, lost = 0;
    int i, j, k, g, ret;

    grid_matrix(IX, IY, IZ, IVOX, M);
    phantom_options(&o);
    o.samp = IVOX; /* every voxel, so that a bright one counts the same wherever it lies */

    /* the spread of white matter without bright voxels sets their brightness */
    make_image(img, NULL, 2.0, 1);
    ret = run(img, tpl, &o, prob, NULL, NULL, &res);
    MU_ASSERT("the image without bright voxels is segmented", ret == 0);
    if (!ret)
        for (g = 0; g < res.n_gauss; g++)
            if (res.lkp[g] == 1) cv = sqrt(res.vr[g]) / res.mn[g];
    CAT_UnifiedSegResultFree(&res);
    MU_ASSERT("white matter has a spread", cv > 0.0);

    hot_factor = 1.0 + HOT_Z * cv;
    make_image(img, NULL, 2.0, 1);
    hot_factor = 1.0;
    ret = run(img, tpl, &o, prob, label, NULL, &res);
    MU_ASSERT("the image with bright voxels is segmented", ret == 0);
    if (!ret)
    {
        for (k = 0; k < IZ; k++)
            for (j = 0; j < IY; j++)
                for (i = 0; i < IX; i++)
                {
                    v = i + (size_t)IX * (j + (size_t)IY * k);
                    s[0] = M[0] * i + M[3];
                    s[1] = M[5] * j + M[7];
                    s[2] = M[10] * k + M[11];
                    to_template(s, t);
                    if (!is_hot(i, j, k, t)) continue;
                    nhot++;
                    lab += label[v];
                    if (prob[0 * NI + v] + prob[1 * NI + v] + prob[2 * NI + v] < 128) lost++;
                }
        MU_ASSERT("there are bright voxels", nhot >= 3);
        MU_ASSERT("white matter that is too bright stays brain", lost == 0);
        MU_ASSERT("and keeps the label of white matter", nhot && lab / (double)nhot > 2.9);
    }
    CAT_UnifiedSegResultFree(&res);

    free(img);
    free(label);
    free(prob);
    free_templates(tpl);
}

/* SPM's cleanup takes grey matter that cannot be reached from white matter
 * out of the brain classes -- an island outside the head, in the templates
 * and in the image -- and leaves the classes of the brain as they are.  (It
 * does zero grey and white matter below 5% everywhere, by design.) */
static void
test_cleanup(void)
{
    float **tpl;
    float *img = (float *)malloc(sizeof(float) * NI);
    unsigned char *p0 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *p1 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult r0, r1;
    double M[16], s[3], t[3];
    size_t v, nisl = 0, gm0 = 0, gm1 = 0, broken = 0;
    int i, j, k, ret0, ret1;

    island = 1;
    tpl = make_templates();
    make_image(img, truth, 2.0, 1);
    island = 0;
    grid_matrix(IX, IY, IZ, IVOX, M);
    phantom_options(&o);
    /* The test is about the cleanup, so it needs the island of the image on
     * that of the templates.  The class-weighted registration does not put
     * it there (all 33 voxels of the island come out as soft tissue), while
     * the brain itself is recovered better with it (Dice of grey matter
     * 0.980 against 0.953): the unweighted one is used here. */
    o.affine_weight = 0;
    o.cleanup = 0;
    ret0 = run(img, tpl, &o, p0, NULL, NULL, &r0);
    o.cleanup = 1;
    ret1 = run(img, tpl, &o, p1, NULL, NULL, &r1);
    MU_ASSERT("the phantom with an island is segmented", ret0 == 0 && ret1 == 0);
    if (!ret0 && !ret1)
    {
        for (k = 0; k < IZ; k++)
            for (j = 0; j < IY; j++)
                for (i = 0; i < IX; i++)
                {
                    double d;
                    v = i + (size_t)IX * (j + (size_t)IY * k);
                    s[0] = M[0] * i + M[3];
                    s[1] = M[5] * j + M[7];
                    s[2] = M[10] * k + M[11];
                    to_template(s, t);
                    d = sqrt((t[0] - ISLAND_X) * (t[0] - ISLAND_X) + t[1] * t[1] + t[2] * t[2]);
                    if (d < ISLAND_RADIUS - 1.0)
                    {
                        nisl++;
                        gm0 += (p0[v] > 127);
                        gm1 += (p1[NI * 0 + v] + p1[NI * 1 + v] > 127);
                    }
                    if (d < ISLAND_RADIUS + 6.0)
                        truth[v] = 255; /* the island is not brain */
                    else
                    {
                        /* a voxel the cleanup turns from its class, which it
                         * held by more than a tie, into another */
                        int c, b0 = 0, b1 = 0, second = 0;
                        for (c = 1; c < NCLS; c++)
                        {
                            if (p0[c * NI + v] > p0[b0 * NI + v]) b0 = c;
                            if (p1[c * NI + v] > p1[b1 * NI + v]) b1 = c;
                        }
                        for (c = 0; c < NCLS; c++)
                            if (c != b0 && p0[c * NI + v] > second) second = p0[c * NI + v];
                        broken += (b0 == truth[v] && b1 != truth[v] && p0[b0 * NI + v] > second + 2);
                    }
                }
        MU_ASSERT("the island has voxels", nisl >= 5);
        MU_ASSERT("without the cleanup the island is grey matter", gm0 * 2 > nisl);
        MU_ASSERT("the cleanup takes it out of grey and white matter", gm1 == 0);
        MU_ASSERT("and turns no voxel elsewhere into a wrong class", broken == 0);
        MU_ASSERT("grey and white matter are recovered as well as without it",
                  dice(p1, truth, 0) >= dice(p0, truth, 0) - 1e-3 &&
                  dice(p1, truth, 1) >= dice(p0, truth, 1) - 1e-3);
    }
    CAT_UnifiedSegResultFree(&r0);
    CAT_UnifiedSegResultFree(&r1);

    free(img);
    free(p0);
    free(p1);
    free(truth);
    free_templates(tpl);
}

/* Dura and vessels lie between CSF and grey matter in intensity.  The
 * posteriors give them to a brighter Gaussian of CSF, but the partial volume
 * model has none and reads them as mixtures of CSF and grey matter: a rim of
 * grey matter apart from the cortex.  With the cleanup a voxel that its mask
 * of grey and white matter does not reach holds neither, its label is that of
 * CSF, and the partial volumes of the cortex stay as they were. */
static void
test_cleanup_fractions(void)
{
    float **tpl;
    float *img = (float *)malloc(sizeof(float) * NI);
    float *label = (float *)malloc(sizeof(float) * NI);
    unsigned char *prob = (unsigned char *)malloc(NCLS * NI);
    unsigned char *pve0 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *pve1 = (unsigned char *)malloc(NCLS * NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult r0, r1;
    double M[16], s[3], t[3], p[NCLS], g0 = 0.0, g1 = 0.0, lmax = 0.0, eb = 0.0;
    size_t v, nsheet = 0, nedge = 0;
    int i, j, k, ret0, ret1;

    dura = 1;
    tpl = make_templates();
    make_image(img, NULL, 2.0, 1);
    grid_matrix(IX, IY, IZ, IVOX, M);
    phantom_options(&o);
    o.ngaus[2] = 2; /* CSF, as by default */
    o.cleanup = 0;
    ret0 = run_all(img, tpl, &o, prob, NULL, pve0, NULL, &r0);
    o.cleanup = 1;
    ret1 = run_all(img, tpl, &o, prob, label, pve1, NULL, &r1);
    MU_ASSERT("the phantom with a sheet in the CSF is segmented", ret0 == 0 && ret1 == 0);
    if (!ret0 && !ret1)
    {
        for (k = 0; k < IZ; k++)
            for (j = 0; j < IY; j++)
                for (i = 0; i < IX; i++)
                {
                    v = i + (size_t)IX * (j + (size_t)IY * k);
                    s[0] = M[0] * i + M[3];
                    s[1] = M[5] * j + M[7];
                    s[2] = M[10] * k + M[11];
                    to_template(s, t);
                    phantom(t[0], t[1], t[2], p);
                    if (fabs(phantom_radius(t[0], t[1], t[2]) - DURA_RADIUS) < 0.6)
                    {
                        nsheet++;
                        g0 += pve0[v] / 255.0;
                        g1 += pve1[v] / 255.0;
                        if (label[v] > lmax) lmax = label[v];
                    }
                    else if (p[0] > 0.2 && p[0] < 0.8 && p[2] > 0.1)
                    {
                        /* the boundary of cortex and CSF */
                        nedge++;
                        eb += fabs((double)pve1[v] - (double)pve0[v]) / 255.0;
                    }
                }
        MU_ASSERT("the sheet has voxels", nsheet >= 50);
        MU_ASSERT("without the cleanup the sheet is read as a mixture with grey matter",
                  nsheet && g0 / nsheet > 0.15);
        MU_ASSERT("with it the sheet holds no grey matter", nsheet && g1 / nsheet < 0.01);
        MU_ASSERT("and has the label of CSF", lmax <= 1.0 + 1e-6);
        MU_ASSERT("the partial volumes of the cortex stay", nedge > 50 && eb / nedge < 0.02);
    }
    CAT_UnifiedSegResultFree(&r0);
    CAT_UnifiedSegResultFree(&r1);
    dura = 0;

    free(img);
    free(label);
    free(prob);
    free(pve0);
    free(pve1);
    free_templates(tpl);
}

/* Bone, soft tissue and air mix where the head has its boundaries.  With
 * opts->pve_head their fractions follow the mixture the phantom image was
 * made of more closely than the posteriors do, agree with the posteriors
 * where one class is pure, and with the brain fractions they sum to one.
 * Without it, the default, they are the posteriors, and the option changes
 * nothing else: class maps, label map and brain fractions are identical. */
static void
test_head_fractions(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    float *label = (float *)malloc(sizeof(float) * NI);
    float *label0 = (float *)malloc(sizeof(float) * NI);
    unsigned char *prob = (unsigned char *)malloc(NCLS * NI);
    unsigned char *pve = (unsigned char *)malloc(NCLS * NI);
    unsigned char *prob0 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *pve0 = (unsigned char *)malloc(NCLS * NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult res, res0;
    double M[16], s[3], t[3], p[NCLS], ef = 0.0, ep = 0.0, epure = 0.0;
    size_t v, nmix = 0, npure = 0, badsum = 0;
    int i, j, k, c, ret, ret0, dmax = 0;

    make_image(img, NULL, 2.0, 1);
    grid_matrix(IX, IY, IZ, IVOX, M);
    phantom_options(&o);
    MU_ASSERT("the partial volumes of the head are off by default", o.pve_head == 0);
    ret0 = run_all(img, tpl, &o, prob0, label0, pve0, NULL, &res0);
    MU_ASSERT("the phantom is segmented without the head model", ret0 == 0);
    if (!ret0)
    {
        MU_ASSERT("no partial volumes of the head were estimated", !res0.pve_head_done);
        for (v = 0; v < NI; v++)
            for (c = 3; c < NCLS; c++)
            {
                int dd = abs((int)pve0[c * NI + v] - (int)prob0[c * NI + v]);
                if (dd > dmax) dmax = dd;
            }
        MU_ASSERT("without it the fractions of the head are its posteriors", dmax <= 1);
    }
    o.pve_head = 1;
    ret = run_all(img, tpl, &o, prob, label, pve, NULL, &res);
    MU_ASSERT("the phantom is segmented with fractions", ret == 0);
    if (!ret)
    {
        MU_ASSERT("the partial volumes of the head were estimated", res.pve_head_done);
        MU_ASSERT("the head model leaves the class maps, the label and the brain fractions alone",
                  !ret0 && memcmp(prob, prob0, NCLS * NI) == 0 &&
                  memcmp(label, label0, sizeof(float) * NI) == 0 &&
                  memcmp(pve, pve0, 3 * NI) == 0);
        MU_ASSERT("the head model changes the fractions of the head",
                  !ret0 && memcmp(pve + 3 * NI, pve0 + 3 * NI, 3 * NI) != 0);
        for (k = 0; k < IZ; k++)
            for (j = 0; j < IY; j++)
                for (i = 0; i < IX; i++)
                {
                    int sum = 0;
                    double mx = 0.0;
                    v = i + (size_t)IX * (j + (size_t)IY * k);
                    for (c = 0; c < NCLS; c++) sum += pve[c * NI + v];
                    if (abs(sum - 255) > 4) badsum++;
                    s[0] = M[0] * i + M[3];
                    s[1] = M[5] * j + M[7];
                    s[2] = M[10] * k + M[11];
                    to_template(s, t);
                    phantom(t[0], t[1], t[2], p);
                    if (p[3] + p[4] + p[5] < 0.999) continue; /* the head only */
                    for (c = 3; c < NCLS; c++)
                        if (p[c] > mx) mx = p[c];
                    if (mx > 0.99)
                    {
                        for (c = 3; c < NCLS; c++)
                            epure += fabs((double)pve[c * NI + v] - (double)prob[c * NI + v]) / 255.0;
                        npure++;
                    }
                    else if (mx < 0.9)
                    {
                        for (c = 3; c < NCLS; c++)
                        {
                            ef += fabs(pve[c * NI + v] / 255.0 - p[c]);
                            ep += fabs(prob[c * NI + v] / 255.0 - p[c]);
                        }
                        nmix++;
                    }
                }
        MU_ASSERT("the fractions of all classes sum to one", badsum == 0);
        MU_ASSERT("there are mixed voxels in the head", nmix > 100);
        MU_ASSERT("where they mix the fractions are closer to the truth than the posteriors",
                  nmix && ef < 0.8 * ep);
        MU_ASSERT("where one class is pure they agree with the posteriors",
                  npure && epure / (3.0 * npure) < 0.02);
    }
    CAT_UnifiedSegResultFree(&res);
    CAT_UnifiedSegResultFree(&res0);

    free(img);
    free(label);
    free(label0);
    free(prob);
    free(pve);
    free(prob0);
    free(pve0);
    free_templates(tpl);
}

/* With the SANLM filter the parameters still come from the image as it came:
 * they are those of a run without the filter, and only the segmentation
 * changes. */
static void
test_filter_keeps_estimation(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    unsigned char *p1 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *p2 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    float *label = (float *)malloc(sizeof(float) * NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult r1, r2;
    int ret1, ret2;

    make_image(img, truth, 4.0, 1);
    phantom_options(&o);
    ret1 = run(img, tpl, &o, p1, label, NULL, &r1);
    o.sanlm = 1;
    ret2 = run(img, tpl, &o, p2, label, NULL, &r2);
    MU_ASSERT("the runs with and without the filter succeed", ret1 == 0 && ret2 == 0);
    if (!ret1 && !ret2)
    {
        MU_ASSERT("the filter does not change the Gaussians",
                  memcmp(r1.mn, r2.mn, sizeof(r1.mn)) == 0 && memcmp(r1.vr, r2.vr, sizeof(r1.vr)) == 0);
        MU_ASSERT("the filter does not change the affine matrix",
                  memcmp(r1.affine, r2.affine, sizeof(r1.affine)) == 0);
        MU_ASSERT("the filter changes the segmentation", memcmp(p1, p2, NCLS * NI) != 0);
        MU_ASSERT("white matter is recovered from the filtered image", dice(p2, truth, 1) > 0.97);
        /* the pure tissues of the partial volume model lie in the order and
         * about the spacing of the phantom: (65 - 30) / (100 - 30) */
        MU_ASSERT("the pure tissues are ordered CSF, GM, WM",
                  r2.pve_mean[0] < r2.pve_mean[1] && r2.pve_mean[1] < r2.pve_mean[2]);
        MU_ASSERT("grey matter lies half way between CSF and white matter",
                  fabs((r2.pve_mean[1] - r2.pve_mean[0]) / (r2.pve_mean[2] - r2.pve_mean[0]) - 0.5) < 0.12);
        /* a pure tissue is as wide as the narrowest tissue Gaussian, less
         * what the filter took out of the image that is segmented */
        MU_ASSERT("without the filter a pure tissue has the width of its Gaussian",
                  fabs(r1.pve_sd * r1.pve_sd / tissue_variance(&r1) - 1.0) < 1e-6);
        MU_ASSERT("with the filter it is narrower", r2.pve_sd < 0.97 * r1.pve_sd);
    }
    CAT_UnifiedSegResultFree(&r1);
    CAT_UnifiedSegResultFree(&r2);

    free(img);
    free(p1);
    free(p2);
    free(truth);
    free(label);
    free_templates(tpl);
}

/* The SANLM filter, SPM's number of Gaussians, the MRF and the JSON file. */
/* The intensity of pure grey matter is estimated a second time, from the
 * voxels the templates call grey matter that keep a voxel from everything as
 * dark as CSF and as bright as white matter.  On the phantom, where the
 * model is right, the estimate agrees with it and with the truth, so nothing
 * is replaced and the result is the one without the check, bit for bit.  A
 * tolerance of nearly zero forces the replacement: the partial volume model
 * then holds the estimate and the label map follows it. */
static void
test_gm_level(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    float *l0 = (float *)malloc(sizeof(float) * NI);
    float *l1 = (float *)malloc(sizeof(float) * NI);
    unsigned char *p0 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *p1 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult r0, r1;
    double way, m0 = 0.0, m1 = 0.0;
    size_t v, ng = 0;
    int ret0, ret1;

    make_image(img, truth, 2.0, 1);
    phantom_options(&o);
    o.pve_gm_vote = 0; /* the check alone */
    MU_ASSERT("the check is on by default", o.pve_gm_tol > 0);
    ret0 = run(img, tpl, &o, p0, l0, NULL, &r0);
    o.pve_gm_tol = -1.0;
    ret1 = run(img, tpl, &o, p1, l1, NULL, &r1);
    MU_ASSERT("the phantom is segmented with and without the check", ret0 == 0 && ret1 == 0);
    if (!ret0 && !ret1)
    {
        way = r0.pve_mean[2] - r0.pve_mean[0];
        MU_ASSERT("the estimate is taken from enough voxels", r0.pve_gm_volume >= 10.0);
        MU_ASSERT("it agrees with the model",
                  fabs(r0.pve_gm_spatial - r0.pve_gm_fit) < 0.08 * way);
        /* as a share of the way from CSF to white matter: the bias field
         * leaves the scale of the corrected intensities open */
        MU_ASSERT("and with the intensity of grey matter in the phantom",
                  fabs((r0.pve_gm_spatial - r0.pve_mean[0]) / way -
                       (MU[0] - MU[2]) / (MU[1] - MU[2])) < 0.08);
        MU_ASSERT("so the model is kept",
                  !r0.pve_gm_corrected && r0.pve_gm_fit == r0.pve_mean[1]);
        MU_ASSERT("without the check there is no estimate",
                  r1.pve_gm_spatial == 0.0 && !r1.pve_gm_corrected);
        MU_ASSERT("and the class maps and the label map are the same",
                  !memcmp(p0, p1, NCLS * NI) && !memcmp(l0, l1, sizeof(float) * NI));
    }
    CAT_UnifiedSegResultFree(&r1);

    o.pve_gm_tol = 0.0;
    ret1 = run(img, tpl, &o, p1, l1, NULL, &r1);
    MU_ASSERT("a tolerance of zero only reports the estimate",
              ret1 == 0 && r1.pve_gm_spatial == r0.pve_gm_spatial && !r1.pve_gm_corrected &&
              !memcmp(l0, l1, sizeof(float) * NI));
    CAT_UnifiedSegResultFree(&r1);

    o.pve_gm_tol = 1e-9;
    ret1 = run(img, tpl, &o, p1, l1, NULL, &r1);
    MU_ASSERT("the phantom is segmented with a forced replacement", ret1 == 0);
    if (!ret0 && !ret1)
    {
        MU_ASSERT("the estimate replaces the value of the model",
                  r1.pve_gm_corrected && r1.pve_mean[1] == r1.pve_gm_spatial &&
                  r1.pve_gm_fit == r0.pve_gm_fit && r1.pve_gm_spatial == r0.pve_gm_spatial);
        MU_ASSERT("the other two intensities stay",
                  r1.pve_mean[0] == r0.pve_mean[0] && r1.pve_mean[2] == r0.pve_mean[2]);
        MU_ASSERT("the class maps do not depend on it", !memcmp(p0, p1, NCLS * NI));
        for (v = 0; v < NI; v++)
            if (truth[v] == 0)
            {
                ng++;
                m0 += l0[v];
                m1 += l1[v];
            }
        /* a brighter pure grey matter reads the same voxels as less white */
        MU_ASSERT("the label of grey matter follows the new intensity",
                  ng > 1000 && (m1 - m0) * (r1.pve_gm_spatial - r1.pve_gm_fit) < 0.0);
        MU_ASSERT("and stays that of grey matter", fabs(m1 / ng - 2.0) < 0.15);
    }
    CAT_UnifiedSegResultFree(&r0);
    CAT_UnifiedSegResultFree(&r1);

    free(img);
    free(l0);
    free(l1);
    free(p0);
    free(p1);
    free(truth);
    free_templates(tpl);
}

static void
test_options(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    unsigned char *prob = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult res;
    char line[512];
    FILE *fp;
    int ret, found = 0;

    make_image(img, truth, 4.0, 1);
    CAT_UnifiedSegOptionsInit(&o);
    o.shoot.lowres = 6.5;
    o.samp = 7.0;
    o.sanlm = 1;
    o.mrf = 1.0;
    ret = run(img, tpl, &o, prob, NULL, NULL, &res);
    MU_ASSERT("filter, default Gaussians and MRF run", ret == 0);
    if (!ret)
    {
        MU_ASSERT("the default has 13 Gaussians", res.n_gauss == 13);
        MU_ASSERT("white matter is recovered with the filter", dice(prob, truth, 1) > 0.9);
        MU_ASSERT("the JSON file is written",
                  CAT_UnifiedSegWriteJson("test_unifiedseg_tmp.json", &res, &o, "image", "tpl") == 0);
        fp = fopen("test_unifiedseg_tmp.json", "r");
        while (fp && fgets(line, sizeof(line), fp))
            if (strstr(line, "\"mn\"")) found = 1;
        if (fp) fclose(fp);
        remove("test_unifiedseg_tmp.json");
        MU_ASSERT("the JSON file holds the means", found);
    }
    CAT_UnifiedSegResultFree(&res);

    free(img);
    free(prob);
    free(truth);
    free_templates(tpl);
}

static void
test_invalid(void)
{
    float **tpl = make_templates();
    float *img = (float *)calloc(NI, sizeof(float));
    unsigned char *prob = (unsigned char *)malloc(NCLS * NI);
    const float *t[CAT_SHOOT_NTEMPLATES];
    const int dims[3] = {IX, IY, IZ}, tdims[3] = {TX, TY, TZ};
    CAT_UnifiedSegOpts o;
    double M[16], Mt[16];
    int l;

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) t[l] = tpl[l];
    grid_matrix(IX, IY, IZ, IVOX, M);
    grid_matrix(TX, TY, TZ, TVOX, Mt);
    phantom_options(&o);
    MU_ASSERT("an image without data is refused",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 3);
    MU_ASSERT("a missing image is refused",
              CAT_UnifiedSeg(NULL, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 1);
    t[2] = NULL;
    MU_ASSERT("a missing template is refused",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 1);
    t[2] = tpl[2];
    o.ngaus[0] = 0;
    MU_ASSERT("a class without a Gaussian is refused",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 1);
    phantom_options(&o);
    o.pve_gm_tol = NAN;
    MU_ASSERT("a tolerance that is no number is refused",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 1);
    phantom_options(&o);
    o.affine_mode = CAT_USEG_AFFINE_FIXED;
    MU_ASSERT("a fixed affine matrix must be given",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 1);
    o.affine_mode = 7;
    MU_ASSERT("an unknown affine mode is refused",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 1);
    phantom_options(&o);
    o.biasfwhm = 1e-9;
    MU_ASSERT("a bias field finer than the sampling is refused",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 1);
    phantom_options(&o);
    o.affreg = 99;
    MU_ASSERT("an unknown regularisation of the affine is refused",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 1);
    phantom_options(&o);
    M[5] = 0.0; /* the second axis has no length */
    MU_ASSERT("an image matrix without an axis is refused",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 1);
    M[5] = M[0];
    M[4] = M[0];
    M[0] = 0.0; /* axes of length, but the same direction twice */
    MU_ASSERT("a singular image matrix is refused",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 1);
    grid_matrix(IX, IY, IZ, IVOX, M);
    M[3] = NAN;
    MU_ASSERT("an image matrix that is no number is refused",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, prob, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, NULL) == 1);
    grid_matrix(IX, IY, IZ, IVOX, M);

    free(img);
    free(prob);
    free_templates(tpl);
}

/** \brief Cube root of the determinant of the affine matrix: its zoom. */
static double
affine_zoom(const double A[16])
{
    return pow(fabs(A[0] * (A[5] * A[10] - A[6] * A[9]) - A[1] * (A[4] * A[10] - A[6] * A[8]) +
                    A[2] * (A[4] * A[9] - A[5] * A[8])),
               1.0 / 3.0);
}

/* The class-weighted affine registration, the template it uses, the template
 * of the first shooting level and the box of the estimation: each recovers
 * the phantom, and the box leaves out voxels. */
static void
test_affine_and_box(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    unsigned char *prob = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult res;
    int ret, n_all = 0, variant;

    make_image(img, truth, 2.0, 1);
    phantom_options(&o);
    MU_ASSERT("the weighted affine registration on template 1 is the default",
              o.affine_weight == 1 && o.tpl_affine == 1 && o.tpl_first == 0 && o.box < 0);
    for (variant = 0; variant < 5; variant++)
    {
        phantom_options(&o);
        o.affine_weight = 0;
        o.tpl_first = o.tpl_affine = 0;
        o.box = -1.0;
        if (variant == 1) o.affine_weight = 1;
        if (variant == 2) o.tpl_affine = 1;
        if (variant == 3) o.tpl_first = 1;
        if (variant == 4) o.box = 0.0;
        ret = run(img, tpl, &o, prob, NULL, NULL, &res);
        MU_ASSERT("the phantom is segmented with every affine option", ret == 0);
        if (!ret)
        {
            MU_ASSERT("the zoom of the head is found", fabs(affine_zoom(res.affine) - 1.1) < 0.05);
            MU_ASSERT("grey matter is recovered", dice(prob, truth, 0) > 0.94);
            MU_ASSERT("white matter is recovered", dice(prob, truth, 1) > 0.96);
            MU_ASSERT("bone is recovered", dice(prob, truth, 3) > 0.70);
            if (variant == 0) n_all = res.n_samples;
            /* the image is larger than the templates under the affine: the
             * box takes voxels away, but not the head */
            if (variant == 4)
                MU_ASSERT("the box leaves out voxels outside the templates",
                          res.n_samples < n_all && res.n_samples > n_all / 2);
        }
        CAT_UnifiedSegResultFree(&res);
    }

    phantom_options(&o);
    o.tpl_first = CAT_SHOOT_NTEMPLATES;
    MU_ASSERT("a first template beyond the series is refused",
              run(img, tpl, &o, prob, NULL, NULL, &res) == 1);
    phantom_options(&o);
    o.tpl_affine = -1;
    MU_ASSERT("a negative affine template is refused", run(img, tpl, &o, prob, NULL, NULL, &res) == 1);

    free(img);
    free(prob);
    free(truth);
    free_templates(tpl);
}

/* Noise for the estimation as CAT-SPM adds it: a share of the white matter
 * intensity, Rician for a magnitude image and Gaussian for one with values
 * below zero; the segmentation is computed without it. */
static void
test_est_noise(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    float *label = (float *)malloc(sizeof(float) * NI);
    unsigned char *prob = (unsigned char *)malloc(NCLS * NI);
    unsigned char *again = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult res;
    double sd_plain = 0.0, sd_noise = 0.0, excess;
    size_t v;
    int ret, g;

    make_image(img, truth, 0.0, 0);
    phantom_options(&o);
    o.est_noise = 0.0;
    ret = run(img, tpl, &o, prob, NULL, NULL, &res);
    MU_ASSERT("the image without noise is segmented", ret == 0 && res.est_noise_sd == 0.0);
    for (g = 0; !ret && g < res.n_gauss; g++)
        if (res.lkp[g] == 1) sd_plain = sqrt(res.vr[g]);
    CAT_UnifiedSegResultFree(&res);

    o.est_noise = 0.04;
    ret = run(img, tpl, &o, prob, label, NULL, &res);
    MU_ASSERT("the image is segmented with noise in the estimation", ret == 0);
    if (!ret)
    {
        MU_ASSERT("the noise refers to white matter", fabs(res.est_noise_ref / MU[1] - 1.0) < 0.1);
        MU_ASSERT("its SD is the share asked for",
                  fabs(res.est_noise_sd / (0.04 * res.est_noise_ref) - 1.0) < 1e-9);
        MU_ASSERT("a magnitude image gets Rician noise", res.est_noise_rician == 1);
        for (g = 0; g < res.n_gauss; g++)
            if (res.lkp[g] == 1) sd_noise = sqrt(res.vr[g]);
        MU_ASSERT("the noise widens the Gaussian of white matter",
                  sd_noise > sd_plain && sd_noise > 0.7 * res.est_noise_sd);
        MU_ASSERT("grey matter is recovered", dice(prob, truth, 0) > 0.9);
        MU_ASSERT("white matter is recovered", dice(prob, truth, 1) > 0.95);
        /* the image that is segmented has none of it */
        excess = tissue_variance(&res) - res.pve_sd * res.pve_sd;
        MU_ASSERT("the pure tissues of the partial volume model lose the noise",
                  res.pve_done && fabs(excess / (res.est_noise_sd * res.est_noise_sd) - 1.0) < 0.3);
    }
    CAT_UnifiedSegResultFree(&res);

    ret = run(img, tpl, &o, again, NULL, NULL, &res);
    MU_ASSERT("the same seed gives the same segmentation",
              ret == 0 && memcmp(prob, again, NCLS * NI) == 0);
    CAT_UnifiedSegResultFree(&res);

    /* values below zero: the noise cannot be that of a magnitude */
    for (v = 0; v < NI; v++) img[v] -= 20.0f;
    ret = run(img, tpl, &o, prob, NULL, NULL, &res);
    MU_ASSERT("an image with values below zero gets Gaussian noise",
              ret == 0 && res.est_noise_sd > 0.0 && res.est_noise_rician == 0);
    CAT_UnifiedSegResultFree(&res);

    /* By default the noise follows the image the parameters come from.  On
     * the phantom with its head the filter finds no noise to estimate and
     * leaves the image alone; on its brain alone it filters. */
    make_image(img, truth, 4.0, 0);
    phantom_options(&o);
    MU_ASSERT("the noise is automatic by default", o.est_noise < 0 && o.ornlm == 1 && o.est_filtered == 1);
    ret = run(img, tpl, &o, prob, NULL, NULL, &res);
    MU_ASSERT("an image the filter leaves alone gets none",
              ret == 0 && res.ornlm_weight == 0.0 && res.est_noise_sd == 0.0);
    CAT_UnifiedSegResultFree(&res);
    for (v = 0; v < NI; v++)
        if (truth[v] > 2) img[v] = 0.0f;
    o.samp = IVOX;
    ret = run(img, tpl, &o, prob, NULL, NULL, &res);
    MU_ASSERT("a filtered image gets CAT-SPM's 4%",
              ret == 0 && res.ornlm_weight > 0 &&
              fabs(res.est_noise_sd / (0.04 * res.est_noise_ref) - 1.0) < 1e-9);
    CAT_UnifiedSegResultFree(&res);
    o.est_filtered = 0;
    ret = run(img, tpl, &o, prob, NULL, NULL, &res);
    MU_ASSERT("the image as it came gets none",
              ret == 0 && res.ornlm_weight > 0 && res.est_noise_sd == 0.0);
    CAT_UnifiedSegResultFree(&res);
    o.est_filtered = 1;
    o.ornlm = 0;
    ret = run(img, tpl, &o, prob, NULL, NULL, &res);
    MU_ASSERT("and neither does an image that is not filtered",
              ret == 0 && res.est_noise_sd == 0.0 && res.ornlm_weight == 0.0);
    CAT_UnifiedSegResultFree(&res);

    free(img);
    free(label);
    free(prob);
    free(again);
    free(truth);
    free_templates(tpl);
}

/* The Markov random field of the partial volume model acts on the label map
 * and the fractions only.  Without noise its automatic weight is 0 and the
 * result is the one without it, bit for bit; with noise it gets a weight
 * and brings the label inside white matter back towards 3. */
static void
test_pve_mrf(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    float *l0 = (float *)malloc(sizeof(float) * NI);
    float *l1 = (float *)malloc(sizeof(float) * NI);
    unsigned char *p0 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *p1 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult r0, r1;
    double s0 = 0.0, s1 = 0.0;
    size_t v, nw = 0;
    int ret0, ret1, i, j, k;

    phantom_options(&o);
    MU_ASSERT("the field is off by default", o.pve_mrf == 0.0);

    make_image(img, truth, 0.0, 0);
    ret0 = run(img, tpl, &o, p0, l0, NULL, &r0);
    o.pve_mrf = -1.0;
    ret1 = run(img, tpl, &o, p1, l1, NULL, &r1);
    MU_ASSERT("the image without noise is segmented with the field", ret0 == 0 && ret1 == 0);
    if (!ret0 && !ret1)
    {
        MU_ASSERT("without the field nothing is reported",
                  r0.pve_mrf_weight == 0.0 && r0.pve_mrf_nsr == 0.0);
        MU_ASSERT("without noise the weight is 0",
                  r1.pve_mrf_weight == 0.0 && r1.pve_mrf_nsr < 0.06);
        MU_ASSERT("and the result is the one without the field",
                  !memcmp(p0, p1, NCLS * NI) && !memcmp(l0, l1, sizeof(float) * NI));
    }
    CAT_UnifiedSegResultFree(&r0);
    CAT_UnifiedSegResultFree(&r1);

    /* noise of a sixth of the contrast of grey and white matter */
    make_image(img, truth, 6.0, 0);
    o.pve_mrf = 0.0;
    ret0 = run(img, tpl, &o, p0, l0, NULL, &r0);
    o.pve_mrf = -1.0;
    ret1 = run(img, tpl, &o, p1, l1, NULL, &r1);
    MU_ASSERT("the noisy image is segmented with the field", ret0 == 0 && ret1 == 0);
    if (!ret0 && !ret1)
    {
        MU_ASSERT("the noise over the contrast is found",
                  r1.pve_mrf_nsr > 0.08 && r1.pve_mrf_nsr < 0.3);
        MU_ASSERT("and gives a weight", r1.pve_mrf_weight > 0.2 && r1.pve_mrf_weight <= 1.0);
        MU_ASSERT("the class maps do not change", !memcmp(p0, p1, NCLS * NI));
        MU_ASSERT("the label map does", memcmp(l0, l1, sizeof(float) * NI) != 0);
        /* white matter voxels whose six neighbours are white matter too:
         * the noise takes their label off 3, their neighbours bring it back */
        for (k = 1; k < IZ - 1; k++)
            for (j = 1; j < IY - 1; j++)
                for (i = 1; i < IX - 1; i++)
                {
                    v = i + (size_t)IX * j + (size_t)IX * IY * k;
                    if (truth[v] != 1 || truth[v - 1] != 1 || truth[v + 1] != 1 ||
                        truth[v - IX] != 1 || truth[v + IX] != 1 ||
                        truth[v - (size_t)IX * IY] != 1 || truth[v + (size_t)IX * IY] != 1)
                        continue;
                    nw++;
                    s0 += fabs(l0[v] - 3.0);
                    s1 += fabs(l1[v] - 3.0);
                }
        MU_ASSERT("the label inside white matter gets closer to 3", nw > 200 && s1 < 0.8 * s0);
    }
    CAT_UnifiedSegResultFree(&r0);
    CAT_UnifiedSegResultFree(&r1);

    o.pve_mrf = 0.5;
    o.n_threads = 1;
    ret1 = run(img, tpl, &o, p1, l1, NULL, &r1);
    MU_ASSERT("a positive value is the weight itself", ret1 == 0 && r1.pve_mrf_weight == 0.5);
    CAT_UnifiedSegResultFree(&r1);
    o.n_threads = 3;
    ret0 = run(img, tpl, &o, p0, l0, NULL, &r0);
    MU_ASSERT("the field does not depend on the number of threads",
              ret0 == 0 && !memcmp(l0, l1, sizeof(float) * NI) && !memcmp(p0, p1, NCLS * NI));
    CAT_UnifiedSegResultFree(&r0);
    o.n_threads = 0;

    o.pve_mrf = NAN;
    MU_ASSERT("a weight that is no number is refused", run(img, tpl, &o, p1, NULL, NULL, &r1) == 1);

    free(img);
    free(l0);
    free(l1);
    free(p0);
    free(p1);
    free(truth);
    free_templates(tpl);
}

/* The intensity of pure grey matter as the middle of three estimates: on the
 * phantom, where the model is right, the histogram agrees with the model and
 * with the spatial estimate, the value taken is one of the three and lies
 * between the other two, and the class maps do not depend on it. */
static void
test_gm_vote(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    float *l0 = (float *)malloc(sizeof(float) * NI);
    float *l1 = (float *)malloc(sizeof(float) * NI);
    unsigned char *p0 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *p1 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult r0, r1;
    double way, lo, hi, x[3];
    int ret0, ret1, k;

    make_image(img, truth, 2.0, 1);
    phantom_options(&o);
    MU_ASSERT("the vote is on by default", o.pve_gm_vote == 1);
    o.pve_gm_vote = 0;
    ret0 = run(img, tpl, &o, p0, l0, NULL, &r0);
    o.pve_gm_vote = 1;
    ret1 = run(img, tpl, &o, p1, l1, NULL, &r1);
    MU_ASSERT("the phantom is segmented with and without the vote", ret0 == 0 && ret1 == 0);
    if (!ret0 && !ret1)
    {
        way = r1.pve_mean[2] - r1.pve_mean[0];
        MU_ASSERT("without the vote there is no histogram estimate", r0.pve_gm_hist == 0.0);
        MU_ASSERT("the histogram gives an estimate", r1.pve_gm_hist != 0.0);
        MU_ASSERT("it agrees with the model", fabs(r1.pve_gm_hist - r1.pve_gm_fit) < 0.1 * fabs(way));
        MU_ASSERT("and with the intensity of grey matter in the phantom",
                  fabs((r1.pve_gm_hist - r1.pve_mean[0]) / way - (MU[0] - MU[2]) / (MU[1] - MU[2])) < 0.1);
        x[0] = r1.pve_gm_fit;
        x[1] = r1.pve_gm_hist;
        x[2] = r1.pve_gm_spatial;
        lo = hi = x[0];
        for (k = 1; k < 3; k++)
        {
            if (x[k] < lo) lo = x[k];
            if (x[k] > hi) hi = x[k];
        }
        MU_ASSERT("the value taken is the middle one of the three",
                  (r1.pve_mean[1] == x[0] || r1.pve_mean[1] == x[1] || r1.pve_mean[1] == x[2]) &&
                  r1.pve_mean[1] >= lo && r1.pve_mean[1] <= hi &&
                  (x[0] + x[1] + x[2] - lo - hi) == r1.pve_mean[1]);
        MU_ASSERT("the model's own value is still reported", r1.pve_gm_fit == r0.pve_gm_fit);
        MU_ASSERT("the class maps do not depend on it", !memcmp(p0, p1, NCLS * NI));
    }
    CAT_UnifiedSegResultFree(&r0);
    CAT_UnifiedSegResultFree(&r1);

    free(img);
    free(l0);
    free(l1);
    free(p0);
    free(p1);
    free(truth);
    free_templates(tpl);
}

/* The last level of the shooting can match the first classes each by itself
 * and the others as one (shoot_classes).  The phantom is segmented either
 * way, the option acts, fewer than two classes to merge is no merge, and a
 * number of classes that does not exist is refused. */
static void
test_shoot_classes(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    unsigned char *p0 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *p1 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult res;
    int ret, n;

    make_image(img, truth, 2.0, 1);
    phantom_options(&o);
    MU_ASSERT("every class is matched on the last level by default", o.shoot_classes == 0);
    o.shoot_classes = 0;
    ret = run(img, tpl, &o, p0, NULL, NULL, &res);
    MU_ASSERT("every class by itself on the last level runs", ret == 0);
    CAT_UnifiedSegResultFree(&res);
    for (n = 2; n <= NCLS; n++)
    {
        phantom_options(&o);
        o.shoot_classes = n;
        ret = run(img, tpl, &o, p1, NULL, NULL, &res);
        MU_ASSERT("merged classes on the last level run", ret == 0);
        if (!ret && n < NCLS - 1)
        {
            MU_ASSERT("merging classes on the last level changes the result",
                      memcmp(p0, p1, NCLS * NI) != 0);
            MU_ASSERT("grey matter is recovered with merged classes", dice(p1, truth, 0) > 0.94);
            MU_ASSERT("white matter is recovered with merged classes", dice(p1, truth, 1) > 0.96);
        }
        if (!ret && n >= NCLS - 1)
            MU_ASSERT("fewer than two classes to merge is no merge",
                      memcmp(p0, p1, NCLS * NI) == 0);
        CAT_UnifiedSegResultFree(&res);
    }
    phantom_options(&o);
    o.shoot_classes = -1;
    MU_ASSERT("a negative number of classes is refused",
              run(img, tpl, &o, p1, NULL, NULL, &res) == 1);
    o.shoot_classes = NCLS + 1;
    MU_ASSERT("more classes than there are is refused",
              run(img, tpl, &o, p1, NULL, NULL, &res) == 1);

    free(img);
    free(p0);
    free(p1);
    free(truth);
    free_templates(tpl);
}

/* A head on a background of zeros, cut off just below the brain, holds data
 * in fewer of the voxels where the templates have bone or soft tissue than a
 * whole head, but in far more than a brain alone.  It is not stripped.  The
 * registration as a brain alone must not be asked: it puts whatever holds data
 * on the brain, and under it this head looks as empty as a stripped image --
 * the misfire of the rule that asked it for every image in between. */
static void
test_cropped_head(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    float *head = (float *)malloc(sizeof(float) * NI);
    unsigned char *p0 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult r0, r1;
    size_t v, nxy = (size_t)IX * IY;
    int kmin = IZ, ret0, ret1;

    make_image(img, truth, 2.0, 1);
    for (v = 0; v < NI; v++)
        if (truth[v] <= 2 && (int)(v / nxy) < kmin) kmin = (int)(v / nxy);
    /* no air, and nothing below 4 voxels (14 mm) above the bottom of the brain */
    for (v = 0; v < NI; v++)
        head[v] = (truth[v] == 5 || (int)(v / nxy) < kmin + 4) ? 0.0f : img[v];

    phantom_options(&o);
    o.samp = IVOX;
    ret0 = run(head, tpl, &o, p0, NULL, NULL, &r0);
    o.skullstripped = 1;
    ret1 = run(head, tpl, &o, p0, NULL, NULL, &r1);
    MU_ASSERT("the cropped head is segmented", ret0 == 0 && ret1 == 0);
    if (!ret0 && !ret1)
    {
        MU_ASSERT("it lies between a head and a brain alone",
                  r0.head_coverage > 0.5 && r0.head_coverage < 0.9);
        MU_ASSERT("the registration as a brain alone would take it for one", r1.head_coverage < 0.5);
        MU_ASSERT("it is not taken for skull-stripped", r0.skullstripped == 0);
        MU_ASSERT("and registered as a head", fabs(affine_zoom(r0.affine) - 1.1) < 0.06);
    }
    CAT_UnifiedSegResultFree(&r0);
    CAT_UnifiedSegResultFree(&r1);

    free(img);
    free(head);
    free(p0);
    free(truth);
    free_templates(tpl);
}

/* Beyond the template volume the prior is the mean of its bottom slice, and
 * that slice decides nothing about whether an image is skull-stripped.  With
 * a little more than half of bone and soft tissue in it, as in templates that
 * end in the neck, every voxel below the volume was head to the detection,
 * and a field of view that reaches far below it on a background of zeros
 * counted those zeros as head without data: a whole head came out at 29% and
 * was segmented as a brain.  The phantom's head on zeros, with the image
 * reaching 50 mm further down, is a head whichever side of one half the
 * bottom slice falls on. */
#define BELOW 14 /* slices of the image added below the phantom's grid */
static void
test_below_template_box(void)
{
    /* bone, soft tissue and air of the bottom slice: bone and soft tissue
     * just below and just above one half */
    static const double neck[2][3] = {{0.04, 0.45, 0.51}, {0.04, 0.47, 0.49}};
    float **tpl = make_templates();
    const int d[3] = {IX, IY, IZ + BELOW}, tdims[3] = {TX, TY, TZ};
    const size_t n = (size_t)d[0] * d[1] * d[2], nxy = (size_t)TX * TY;
    float *img = (float *)malloc(sizeof(float) * n);
    unsigned char *truth = (unsigned char *)malloc(n);
    const float *t[CAT_SHOOT_NTEMPLATES];
    double M[16], Mt[16], s[3], tp[3], cov[2] = {-2.0, -2.0};
    size_t v, nbelow = 0, nhead = 0;
    int i, j, k, c, l, h, ret[2] = {-1, -1}, ss[2] = {-1, -1};
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult res;

    grid_matrix(IX, IY, IZ, IVOX, M);
    M[11] -= BELOW * IVOX; /* the same top, BELOW slices further down */
    grid_matrix(TX, TY, TZ, TVOX, Mt);
    make_image_on(img, truth, 2.0, 1, d, M);
    for (k = 0; k < d[2]; k++)
        for (j = 0; j < d[1]; j++)
            for (i = 0; i < d[0]; i++)
            {
                v = i + (size_t)d[0] * (j + (size_t)d[1] * k);
                if (truth[v] == 5) img[v] = 0.0f;
                nhead += (truth[v] == 3 || truth[v] == 4);
                s[0] = M[0] * i + M[3];
                s[1] = M[5] * j + M[7];
                s[2] = M[10] * k + M[11];
                to_template(s, tp);
                nbelow += (tp[2] < Mt[11]);
            }
    /* with all of them taken for head the coverage would be below one half */
    MU_ASSERT("the image reaches further below the templates than its head is large", nbelow > nhead);

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) t[l] = tpl[l];
    for (h = 0; h < 2; h++)
    {
        for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++)
            for (v = 0; v < nxy; v++)
                for (c = 0; c < NCLS; c++)
                    tpl[l][c * NT + v] =
                        (float)(((c < 3 ? 0.0 : neck[h][c - 3]) + 1e-4) / (1.0 + NCLS * 1e-4));
        phantom_options(&o);
        ret[h] = CAT_UnifiedSeg(img, d, M, t, tdims, Mt, NULL, NULL, &o, NULL, NULL, NULL, NULL,
                                NULL, NULL, NULL, NULL, &res);
        if (!ret[h])
        {
            ss[h] = res.skullstripped;
            cov[h] = res.head_coverage;
        }
        CAT_UnifiedSegResultFree(&res);
    }
    MU_ASSERT("the head is segmented", ret[0] == 0 && ret[1] == 0);
    if (!ret[0] && !ret[1])
    {
        MU_ASSERT("it is not taken for skull-stripped", ss[0] == 0 && ss[1] == 0);
        MU_ASSERT("it holds data where a head on zeros does", cov[0] > 0.84 && cov[1] > 0.84);
        MU_ASSERT("whatever the bottom slice holds", fabs(cov[0] - cov[1]) < 0.01);
    }

    free(img);
    free(truth);
    free_templates(tpl);
}
#undef BELOW

/* A skull-stripped image is recognised, and segmented with the brain classes
 * alone where it holds data and with none outside; voxels without data that
 * the brain encloses keep their prior.  An image with its head is not taken
 * for one, and is segmented as with the detection switched off, bit for bit. */
static void
test_skullstripped(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    float *strip = (float *)malloc(sizeof(float) * NI);
    float *l0 = (float *)malloc(sizeof(float) * NI);
    float *l1 = (float *)malloc(sizeof(float) * NI);
    unsigned char *p0 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *p1 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult r0, r1;
    size_t v, ndata = 0, nout = 0, head_in = 0, brain_out = 0, hole = 0, nhole = 0;
    double lab_hole = 0.0;
    int ret0, ret1, i, j, k;

    make_image(img, truth, 2.0, 1);
    phantom_options(&o);
    MU_ASSERT("the detection is on by default", o.skullstripped == -1);

    /* with its head */
    ret0 = run(img, tpl, &o, p0, l0, NULL, &r0);
    o.skullstripped = 0;
    ret1 = run(img, tpl, &o, p1, l1, NULL, &r1);
    MU_ASSERT("the image with its head is segmented", ret0 == 0 && ret1 == 0);
    if (!ret0 && !ret1)
    {
        MU_ASSERT("it is not taken for skull-stripped",
                  r0.skullstripped == 0 && r0.head_coverage > 0.9 && r1.head_coverage == -1.0);
        MU_ASSERT("and the detection changes nothing",
                  !memcmp(p0, p1, NCLS * NI) && !memcmp(l0, l1, sizeof(float) * NI));
    }
    CAT_UnifiedSegResultFree(&r0);
    CAT_UnifiedSegResultFree(&r1);

    /* stripped: the brain classes of the phantom keep their voxels, and a
     * block inside white matter is zero as well */
    for (v = 0; v < NI; v++) strip[v] = (truth[v] <= 2) ? img[v] : 0.0f;
    for (k = IZ / 2 - 1; k <= IZ / 2 + 1; k++)
        for (j = IY / 2 - 1; j <= IY / 2 + 1; j++)
            for (i = IX / 2 - 1; i <= IX / 2 + 1; i++)
            {
                v = i + (size_t)IX * j + (size_t)IX * IY * k;
                if (truth[v] != 1) continue;
                strip[v] = 0.0f;
                nhole++;
            }
    o.skullstripped = -1;
    o.samp = IVOX; /* every voxel: the estimation needs 1000 voxels with data */
    ret0 = run(strip, tpl, &o, p0, l0, NULL, &r0);
    MU_ASSERT("the stripped image is segmented", ret0 == 0);
    if (!ret0)
    {
        MU_ASSERT("it is recognised",
                  r0.skullstripped == 1 && r0.head_coverage >= 0.0 && r0.head_coverage < 0.3);
        /* nothing but the end of the data fixes the size of a brain alone */
        MU_ASSERT("and registered at the size of the head", fabs(affine_zoom(r0.affine) - 1.1) < 0.06);
        for (v = 0; v < NI; v++)
        {
            int brain = p0[v] + p0[NI + v] + p0[2 * NI + v];
            if (strip[v] != 0.0f)
            {
                ndata++;
                head_in += (brain < 128);
            }
            else if (truth[v] > 2)
            {
                nout++;
                brain_out += (brain > 0 || l0[v] != 0.0f);
            }
            else
            {
                hole += (brain > 127);
                lab_hole += l0[v];
            }
        }
        MU_ASSERT("the phantom has a brain, an outside and a hole", ndata > 5000 && nout > 5000 && nhole >= 8);
        /* the cleanup may still take a few voxels out of the brain */
        MU_ASSERT("where it holds data there is brain", head_in * 100 < ndata);
        MU_ASSERT("outside there is none", brain_out == 0);
        MU_ASSERT("a hole inside the brain keeps its prior",
                  hole == nhole && lab_hole / (double)nhole > 2.5);
        MU_ASSERT("grey matter is recovered", dice(p0, truth, 0) > 0.94);
        MU_ASSERT("white matter is recovered", dice(p0, truth, 1) > 0.95);
        MU_ASSERT("CSF is recovered", dice(p0, truth, 2) > 0.9);
    }
    CAT_UnifiedSegResultFree(&r0);

    o.skullstripped = 2;
    MU_ASSERT("an unknown mode is refused", run(strip, tpl, &o, p0, NULL, NULL, &r0) == 1);

    free(img);
    free(strip);
    free(l0);
    free(l1);
    free(p0);
    free(p1);
    free(truth);
    free_templates(tpl);
}

/* The brain-specific cleanup (level 3) follows the light one.  Its radii are
 * 1.2 to 2.9 mm, below the 3.6 mm voxels of the phantom, so here it can only
 * show that it leaves a brain without thin structures alone and still takes
 * out the island. */
static void
test_cleanup_brain(void)
{
    float **tpl;
    float *img = (float *)malloc(sizeof(float) * NI);
    unsigned char *p1 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *p3 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult r1, r3;
    double b1 = 0.0, b3 = 0.0, isl = 0.0;
    size_t v;
    int ret1, ret3, k;

    island = 1;
    tpl = make_templates();
    make_image(img, truth, 2.0, 1);
    phantom_options(&o);
    MU_ASSERT("cleanup level 3 is the default", o.cleanup == 3);
    o.cleanup = 1;
    ret1 = run(img, tpl, &o, p1, NULL, NULL, &r1);
    o.cleanup = 3;
    ret3 = run(img, tpl, &o, p3, NULL, NULL, &r3);
    MU_ASSERT("cleanup levels 1 and 3 run", ret1 == 0 && ret3 == 0);
    if (!ret1 && !ret3)
    {
        double M[16], s[3], t[3];
        int i, j;

        grid_matrix(IX, IY, IZ, IVOX, M);
        for (k = 0; k < 3; k++)
        {
            b1 += r1.volume[k];
            b3 += r3.volume[k];
        }
        MU_ASSERT("the brain keeps its volume within 3%", fabs(b3 / b1 - 1.0) < 0.03);
        MU_ASSERT("grey matter is recovered", dice(p3, truth, 0) > dice(p1, truth, 0) - 0.02);
        MU_ASSERT("white matter is recovered", dice(p3, truth, 1) > dice(p1, truth, 1) - 0.01);
        for (k = 0; k < IZ; k++)
            for (j = 0; j < IY; j++)
                for (i = 0; i < IX; i++)
                {
                    v = i + (size_t)IX * (j + (size_t)IY * k);
                    s[0] = M[0] * i + M[3];
                    s[1] = M[5] * j + M[7];
                    s[2] = M[10] * k + M[11];
                    to_template(s, t);
                    if (sqrt((t[0] - ISLAND_X) * (t[0] - ISLAND_X) + t[1] * t[1] + t[2] * t[2]) < ISLAND_RADIUS)
                        isl += p3[v] + p3[NI + v] + p3[2 * NI + v];
                }
        MU_ASSERT("the island outside the head is still removed", isl / 255.0 < 2.0);
    }
    CAT_UnifiedSegResultFree(&r1);
    CAT_UnifiedSegResultFree(&r3);
    island = 0;

    phantom_options(&o);
    o.cleanup = 4;
    MU_ASSERT("cleanup level 4 is refused", run(img, tpl, &o, p1, NULL, NULL, &r1) == 1);

    free(img);
    free(p1);
    free(p3);
    free(truth);
    free_templates(tpl);
}

/* The deformation that y, iy and jac return comes by default from a second
 * registration: CAT_VolShoot() of the GM and WM of the label map, split as
 * CAT splits its p0, with opts->deform_shoot and the affine matrix of the
 * segmentation.  It changes the deformation only, unless resegment. */
static void
test_two_stage_deformation(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    float *l1 = (float *)malloc(sizeof(float) * NI), *l0 = (float *)malloc(sizeof(float) * NI);
    float *y1 = (float *)malloc(sizeof(float) * 3 * NT), *y0 = (float *)malloc(sizeof(float) * 3 * NT);
    float *y2 = (float *)malloc(sizeof(float) * 3 * NT), *jac = (float *)malloc(sizeof(float) * NT);
    float *iy = (float *)malloc(sizeof(float) * 3 * NI);
    float *gm = (float *)malloc(sizeof(float) * NI), *wm = (float *)malloc(sizeof(float) * NI);
    unsigned char *p1 = (unsigned char *)malloc(NCLS * NI), *p0 = (unsigned char *)malloc(NCLS * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    const float *t[CAT_SHOOT_NTEMPLATES], *bad[CAT_SHOOT_NTEMPLATES];
    const float *cls[2];
    const int dims[3] = {IX, IY, IZ}, tdims[3] = {TX, TY, TZ};
    CAT_UnifiedSegOpts o;
    CAT_UnifiedSegResult r1, r0;
    CAT_VolShootOpts so;
    double M[16], Mt[16], jmin = HUGE_VAL, jmax = 0.0;
    size_t v;
    int l, ret1, ret0;

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) t[l] = bad[l] = tpl[l];
    bad[2] = NULL;
    grid_matrix(IX, IY, IZ, IVOX, M);
    grid_matrix(TX, TY, TZ, TVOX, Mt);
    make_image(img, truth, 2.0, 1);
    phantom_options(&o);
    MU_ASSERT("the deformation comes from the label map by default, with CAT's setting",
              o.deform == 1 && o.deform_shoot.regstr == 0.5 && o.deform_shoot.reg_scale == 1.0 &&
                  o.resegment == 0);
    o.deform_shoot.lowres = 6.5;
    ret1 = CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, p1, l1, NULL, NULL, NULL, y1,
                          iy, jac, &r1);
    MU_ASSERT("the segmentation with the second registration succeeds", ret1 == 0 && r1.deform);
    if (!ret1)
    {
        for (v = 0; v < NT; v++)
        {
            if (jac[v] < jmin) jmin = jac[v];
            if (jac[v] > jmax) jmax = jac[v];
        }
        MU_ASSERT("its Jacobian determinants are positive and moderate", jmin > 0.2 && jmax < 5.0);
        /* the same registration by hand */
        for (v = 0; v < NI; v++)
        {
            double g = (l1[v] <= 2.0f) ? l1[v] - 1.0 : 3.0 - l1[v], w = l1[v] - 2.0;
            gm[v] = (float)((g < 0.0) ? 0.0 : (g > 1.0) ? 1.0 : g);
            wm[v] = (float)((w < 0.0) ? 0.0 : (w > 1.0) ? 1.0 : w);
        }
        cls[0] = gm;
        cls[1] = wm;
        so = o.deform_shoot;
        MU_ASSERT("it is CAT_VolShoot() of the GM and WM of the label map",
                  CAT_VolShoot(cls, 2, dims, M, r1.affine, t, tdims, Mt, 0.0, NULL, &so, y2, NULL,
                               NULL, NULL) == 0 &&
                      memcmp(y1, y2, sizeof(float) * 3 * NT) == 0);
    }

    phantom_options(&o);
    o.deform = 0;
    ret0 = CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, p0, l0, NULL, NULL, NULL, y0,
                          NULL, NULL, &r0);
    MU_ASSERT("the coupled deformation runs", ret0 == 0 && !r0.deform);
    if (!ret0 && !ret1)
    {
        MU_ASSERT("the second registration leaves the segmentation alone",
                  memcmp(p0, p1, NCLS * NI) == 0 && memcmp(l0, l1, sizeof(float) * NI) == 0);
        MU_ASSERT("and changes the deformation", memcmp(y0, y1, sizeof(float) * 3 * NT) != 0);
    }
    if (!ret0) CAT_UnifiedSegResultFree(&r0);
    if (!ret1) CAT_UnifiedSegResultFree(&r1);

    phantom_options(&o);
    o.deform_shoot.lowres = 6.5;
    o.resegment = 1;
    ret1 = CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, p1, l1, NULL, NULL, NULL, NULL,
                          NULL, NULL, &r1);
    MU_ASSERT("segmenting again with its priors runs without any deformation asked for",
              ret1 == 0 && r1.deform);
    if (!ret1)
    {
        MU_ASSERT("grey matter is recovered after the second segmentation", dice(p1, truth, 0) > 0.95);
        MU_ASSERT("white matter is recovered after the second segmentation", dice(p1, truth, 1) > 0.97);
        CAT_UnifiedSegResultFree(&r1);
    }

    phantom_options(&o);
    o.deform = 2;
    MU_ASSERT("an unknown deform is refused",
              CAT_UnifiedSeg(img, dims, M, t, tdims, Mt, NULL, NULL, &o, p1, NULL, NULL, NULL, NULL,
                             NULL, NULL, NULL, &r1) == 1);
    phantom_options(&o);
    MU_ASSERT("deformation templates with a level missing are refused",
              CAT_UnifiedSegEx(img, dims, M, t, tdims, Mt, bad, NULL, NULL, &o, p1, NULL, NULL,
                               NULL, NULL, y1, NULL, NULL, &r1) == 1);

    free(img);
    free(l1);
    free(l0);
    free(y1);
    free(y0);
    free(y2);
    free(jac);
    free(iy);
    free(gm);
    free(wm);
    free(p1);
    free(p0);
    free(truth);
    free_templates(tpl);
}

int main(void)
{
    MU_RUN_TEST(test_invalid);
    MU_RUN_TEST(test_phantom);
    MU_RUN_TEST(test_threads_and_missing);
    MU_RUN_TEST(test_noise);
    MU_RUN_TEST(test_bright_white_matter);
    MU_RUN_TEST(test_filter_keeps_estimation);
    MU_RUN_TEST(test_cleanup);
    MU_RUN_TEST(test_cleanup_fractions);
    MU_RUN_TEST(test_head_fractions);
    MU_RUN_TEST(test_gm_level);
    MU_RUN_TEST(test_options);
    MU_RUN_TEST(test_affine_and_box);
    MU_RUN_TEST(test_est_noise);
    MU_RUN_TEST(test_cleanup_brain);
    MU_RUN_TEST(test_pve_mrf);
    MU_RUN_TEST(test_gm_vote);
    MU_RUN_TEST(test_skullstripped);
    MU_RUN_TEST(test_cropped_head);
    MU_RUN_TEST(test_below_template_box);
    MU_RUN_TEST(test_shoot_classes);
    MU_RUN_TEST(test_two_stage_deformation);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
