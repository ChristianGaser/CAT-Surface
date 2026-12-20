/*
 * The analytic head phantom of the segmentation tests (test_unifiedseg.c,
 * test_segment.c).  Everything here is static: include it once per test.
 */
#ifndef USEG_PHANTOM_H
#define USEG_PHANTOM_H

#include <math.h>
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

#endif
