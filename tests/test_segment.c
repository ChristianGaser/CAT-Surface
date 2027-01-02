#include "minunit.h"
#include "CAT_Segment.h"
#include "CAT_SegmentIO.h"
#include "CAT_NiftiLib.h"
#include "useg_phantom.h"
#include "segment_call.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* AMAP on a ball of shells                                            */
/* ------------------------------------------------------------------ */

/*
 * A ball of white matter (to a radius of R_WM voxels) in grey matter (to
 * R_GM) in CSF (to R_CSF), every boundary a ramp one voxel wide.  The brain
 * mask of CAT_SegmentAmap(), a label of at least 0.5, reaches R_CSF voxels
 * from the centre along every axis.
 */
#define R_WM 12.0
#define R_GM 18.0
#define R_CSF 23.0
#define NOISE 0.02

static const double vx1[3] = {1.0, 1.0, 1.0};

/** \brief Label at distance r of the centre, with the white matter boundary at rwm. */
static double
shell_label(double r, double rwm)
{
    if (r <= rwm - 0.5)
        return 3.0;
    if (r < rwm + 0.5)
        return 3.0 - (r - (rwm - 0.5));
    if (r <= R_GM - 0.5)
        return 2.0;
    if (r < R_GM + 0.5)
        return 2.0 - (r - (R_GM - 0.5));
    if (r <= R_CSF - 0.5)
        return 1.0;
    if (r < R_CSF + 0.5)
        return 1.0 - (r - (R_CSF - 0.5));
    return 0.0;
}

/** \brief Noise that depends on the position in the brain only, not on the volume around it. */
static double
shell_noise(int dx, int dy, int dz)
{
    unsigned long long state = (unsigned long long)(dx + 64) + 131ULL * (unsigned long long)(dy + 64) +
                               17161ULL * (unsigned long long)(dz + 64);

    lcg_normal(&state);
    return lcg_normal(&state);
}

/**
 * \brief The ball with its centre at c in a volume d.
 *
 * \param d     (in)  dimensions
 * \param c     (in)  centre in voxels
 * \param rwm   (in)  radius of the white matter in the label map
 * \param label (out) label map; NULL to skip
 * \param img   (out) image on the scale of LAS (CSF 1/3, GM 2/3, WM 1) with
 *                    the white matter boundary at R_WM, and noise; NULL to skip
 * \param rad   (out) distance of every voxel from the centre; NULL to skip
 */
static void
shells(const int d[3], const int c[3], double rwm, float *label, float *img, float *rad)
{
    int x, y, z;
    size_t i = 0;

    for (z = 0; z < d[2]; z++)
        for (y = 0; y < d[1]; y++)
            for (x = 0; x < d[0]; x++, i++)
            {
                const int dx = x - c[0], dy = y - c[1], dz = z - c[2];
                const double r = sqrt((double)(dx * dx + dy * dy + dz * dz));

                if (label)
                    label[i] = (float)shell_label(r, rwm);
                if (img)
                {
                    const double l = shell_label(r, R_WM);

                    img[i] = (float)((l > 0.0) ? l / 3.0 + NOISE * shell_noise(dx, dy, dz) : 0.02);
                }
                if (rad)
                    rad[i] = (float)r;
            }
}

#define BN 56
static const int bd[3] = {BN, BN, BN};
static const int bc[3] = {28, 28, 28};
static const size_t BV = (size_t)BN * BN * BN;

/** \brief Mean of v where lo <= rad < hi. */
static double
shell_mean(const float *v, const float *rad, size_t n, double lo, double hi)
{
    double s = 0.0, k = 0.0;
    size_t i;

    for (i = 0; i < n; i++)
        if (rad[i] >= lo && rad[i] < hi)
        {
            s += v[i];
            k += 1.0;
        }
    return (k > 0.0) ? s / k : 0.0;
}

static void
test_amap_arguments(void)
{
    float *label = (float *)malloc(sizeof(float) * BV), *img = (float *)malloc(sizeof(float) * BV);
    float *out = (float *)malloc(sizeof(float) * BV);
    const int bad[3] = {BN, 0, BN};
    const double novox[3] = {1.0, 0.0, 1.0};
    CAT_SegmentAmapOpts opt;
    size_t i;

    shells(bd, bc, R_WM, label, img, NULL);
    MU_ASSERT("no image is rejected",
              CAT_SegmentAmap(NULL, label, bd, vx1, NULL, out, NULL, NULL, NULL, NULL) == 1);
    MU_ASSERT("no label map is rejected",
              CAT_SegmentAmap(img, NULL, bd, vx1, NULL, out, NULL, NULL, NULL, NULL) == 1);
    MU_ASSERT("no output is rejected",
              CAT_SegmentAmap(img, label, bd, vx1, NULL, NULL, NULL, NULL, NULL, NULL) == 1);
    MU_ASSERT("an empty volume is rejected",
              CAT_SegmentAmap(img, label, bad, vx1, NULL, out, NULL, NULL, NULL, NULL) == 1);
    MU_ASSERT("a voxel size of 0 is rejected",
              CAT_SegmentAmap(img, label, bd, novox, NULL, out, NULL, NULL, NULL, NULL) == 1);
    CAT_SegmentAmapOptionsInit(&opt);
    opt.n_iters = 0;
    MU_ASSERT("no iteration is rejected",
              CAT_SegmentAmap(img, label, bd, vx1, &opt, out, NULL, NULL, NULL, NULL) == 1);
    CAT_SegmentAmapOptionsInit(&opt);
    opt.sub = 0;
    MU_ASSERT("no lattice is rejected",
              CAT_SegmentAmap(img, label, bd, vx1, &opt, out, NULL, NULL, NULL, NULL) == 1);
    CAT_SegmentAmapOptionsInit(&opt);
    opt.mrf = -1.0;
    MU_ASSERT("a negative MRF weight is rejected",
              CAT_SegmentAmap(img, label, bd, vx1, &opt, out, NULL, NULL, NULL, NULL) == 1);

    /* a label map without white matter, and one without a brain */
    for (i = 0; i < BV; i++)
        if (label[i] > 2.0f)
            label[i] = 2.0f;
    MU_ASSERT("a label map without white matter is reported",
              CAT_SegmentAmap(img, label, bd, vx1, NULL, out, NULL, NULL, NULL, NULL) == 3);
    memset(label, 0, sizeof(float) * BV);
    MU_ASSERT("a label map without a brain is reported",
              CAT_SegmentAmap(img, label, bd, vx1, NULL, out, NULL, NULL, NULL, NULL) == 3);
    free(label);
    free(img);
    free(out);
}

/* The initial label map has its white matter boundary two voxels too far in. */
static void
test_amap_recovers(void)
{
    float *truth = (float *)malloc(sizeof(float) * BV), *init = (float *)malloc(sizeof(float) * BV);
    float *img = (float *)malloc(sizeof(float) * BV), *out = (float *)malloc(sizeof(float) * BV);
    float *rad = (float *)malloc(sizeof(float) * BV);
    unsigned char *prob = (unsigned char *)malloc(3 * BV);
    double mean[3], changed = -1.0, limited = -1.0, e0 = 0.0, e1 = 0.0, nb = 0.0;
    double n_pure = 0.0, n_mixed = 0.0;
    int ok = 1, pure = 1;
    size_t i;

    shells(bd, bc, R_WM, truth, img, rad);
    shells(bd, bc, R_WM - 2.0, init, NULL, NULL);
    MU_ASSERT("runs", CAT_SegmentAmap(img, init, bd, vx1, NULL, out, prob, mean, &changed,
                                      &limited) == 0);
    for (i = 0; i < BV; i++)
        if (truth[i] >= 0.5f)
        {
            e0 += ((double)init[i] - truth[i]) * ((double)init[i] - truth[i]);
            e1 += ((double)out[i] - truth[i]) * ((double)out[i] - truth[i]);
            nb += 1.0;
        }
    e0 = sqrt(e0 / nb);
    e1 = sqrt(e1 / nb);
    MU_ASSERT("the label map is far closer to the truth than the initial one", e1 < 0.25 * e0);
    MU_ASSERT("the shell that was grey matter is white matter",
              shell_mean(init, rad, BV, R_WM - 1.5, R_WM - 0.5) < 2.01 &&
                  shell_mean(out, rad, BV, R_WM - 1.5, R_WM - 0.5) > 2.95);
    MU_ASSERT("the means are those of the image", fabs(mean[0] - 1.0 / 3.0) < 0.02 &&
                                                      fabs(mean[1] - 2.0 / 3.0) < 0.02 &&
                                                      fabs(mean[2] - 1.0) < 0.02);
    MU_ASSERT("the volume that changed is that shell: 2.9 ml", changed > 2.0 && changed < 4.0);
    MU_ASSERT("nothing was limited", limited == 0.0);

    /* tissue away from the boundaries is pure: nearly all of it exactly.  A
       voxel whose noise is more than about 2.5 SD towards the neighbouring
       tissue falls into AMAP's mixed class (33 of 4945 in white matter) and
       gets a label between the two */
    for (i = 0; i < BV; i++)
    {
        const double r = rad[i];
        double want = 0.0;

        if (r < R_WM - 1.5)
            want = 3.0;
        else if (r > R_WM + 1.5 && r < R_GM - 1.5)
            want = 2.0;
        else if (r > R_GM + 1.5 && r < R_CSF - 1.5)
            want = 1.0;
        if (want == 0.0)
            continue;
        n_pure += 1.0;
        if ((double)out[i] != want)
            n_mixed += 1.0;
        if (fabs((double)out[i] - want) > 0.35)
            pure = 0;
    }
    MU_ASSERT("pure tissue is exactly 1, 2 or 3 in more than 99% of its voxels",
              n_mixed < 0.01 * n_pure);
    MU_ASSERT("... and within 0.35 of it in the rest", pure);

    /* the fractions say the label */
    for (i = 0; i < BV; i++)
    {
        const double l = out[i], g = prob[i] / 255.0, w = prob[BV + i] / 255.0,
                     c = prob[2 * BV + i] / 255.0;

        if (l >= 1.0 && (fabs(g + w + c - 1.0) > 0.005 || fabs(c + 2.0 * g + 3.0 * w - l) > 0.01))
            ok = 0;
        if (l < 1.0 && (prob[i] || prob[BV + i] || fabs(c - l) > 0.003))
            ok = 0;
    }
    MU_ASSERT("the fractions sum to 1 in the brain and give the label", ok);

    /* in place */
    MU_ASSERT("runs in place",
              CAT_SegmentAmap(img, init, bd, vx1, NULL, init, NULL, NULL, NULL, NULL) == 0);
    MU_ASSERT("in place gives the same", memcmp(init, out, sizeof(float) * BV) == 0);
    free(truth);
    free(init);
    free(img);
    free(out);
    free(rad);
    free(prob);
}

/* A sheet as bright as grey matter in the CSF, as dura and vessels are. */
static void
test_amap_limit(void)
{
    float *label = (float *)malloc(sizeof(float) * BV), *img = (float *)malloc(sizeof(float) * BV);
    float *lim = (float *)malloc(sizeof(float) * BV), *all = (float *)malloc(sizeof(float) * BV);
    float *rad = (float *)malloc(sizeof(float) * BV);
    CAT_SegmentAmapOpts opt;
    double limited = 0.0, none = -1.0, sheet = 0.0, s_lim = 0.0, s_all = 0.0;
    int x, y, z, kept = 1, edge_kept = 1, edge_gone = 1, same = 1, n_edge = 0;
    size_t i = 0;

    shells(bd, bc, R_WM, label, img, rad);
    for (z = 0; z < BN; z++)
        for (y = 0; y < BN; y++)
            for (x = 0; x < BN; x++, i++)
                if (rad[i] >= R_GM + 2.0 && rad[i] < R_GM + 3.0 && z > bc[2] + 4)
                {
                    img[i] += (float)(1.0 / 3.0);
                    sheet += 1.0;
                }

    CAT_SegmentAmapOptionsInit(&opt);
    MU_ASSERT("the limit is on by default", opt.limit == 1);
    MU_ASSERT("runs", CAT_SegmentAmap(img, label, bd, vx1, &opt, lim, NULL, NULL, NULL,
                                      &limited) == 0);
    opt.limit = 0;
    MU_ASSERT("runs without the limit",
              CAT_SegmentAmap(img, label, bd, vx1, &opt, all, NULL, NULL, NULL, &none) == 0);

    for (i = 0; i < BV; i++)
    {
        if (rad[i] >= R_GM + 2.0 && rad[i] < R_GM + 3.0 && img[i] > 0.5f)
        {
            s_lim += lim[i];
            s_all += all[i];
        }
        if (label[i] <= (float)CAT_SEGMENT_NO_TISSUE && lim[i] != label[i])
            kept = 0;
        if (label[i] > 0.0f && label[i] < 0.5f)
        {
            n_edge++;
            if (lim[i] != label[i])
                edge_kept = 0;
            if (all[i] != 0.0f)
                edge_gone = 0;
        }
        /* where the initial label map holds tissue both give AMAP's label */
        if (label[i] > (float)CAT_SEGMENT_NO_TISSUE && rad[i] < R_GM - 1.5 && lim[i] != all[i])
            same = 0;
    }
    MU_ASSERT("the phantom has a sheet and a soft edge", sheet > 100.0 && n_edge > 100);
    MU_ASSERT("with the limit the initial label stays where it holds no tissue", kept);
    MU_ASSERT("... so the sheet stays CSF", s_lim / sheet == 1.0);
    MU_ASSERT("... and is counted", fabs(limited - sheet / 1000.0) < 0.2 * sheet / 1000.0);
    MU_ASSERT("without the limit AMAP calls the sheet grey matter", s_all / sheet > 1.8);
    MU_ASSERT("... and counts nothing", none == 0.0);
    MU_ASSERT("the soft edge of the brain stays with the limit", edge_kept);
    MU_ASSERT("... and is 0 without", edge_gone);
    MU_ASSERT("inside the tissue the limit changes nothing", same);
    free(label);
    free(img);
    free(lim);
    free(all);
    free(rad);
}

/* Voxels of the brain without data keep their initial label and take no part. */
static void
test_amap_nodata(void)
{
    float *label = (float *)malloc(sizeof(float) * BV), *img = (float *)malloc(sizeof(float) * BV);
    float *out = (float *)malloc(sizeof(float) * BV);
    int x, y, z, ok = 1, n = 0;
    size_t i = 0;

    shells(bd, bc, R_WM, label, img, NULL);
    for (z = 0; z < BN; z++)
        for (y = 0; y < BN; y++)
            for (x = 0; x < BN; x++, i++)
                if (x >= 30 && x < 34 && y >= 26 && y < 30)
                {
                    if (z >= 26 && z < 30)
                        img[i] = (float)NAN; /* in white matter */
                    else if (z >= 41 && z < 44)
                        img[i] = 0.0f; /* in grey matter */
                    else if (z >= 20 && z < 22)
                        img[i] = -1.0f;
                }
    MU_ASSERT("runs", CAT_SegmentAmap(img, label, bd, vx1, NULL, out, NULL, NULL, NULL, NULL) == 0);
    for (i = 0; i < BV; i++)
    {
        if (!isfinite(out[i]))
            ok = 0;
        if (label[i] > (float)CAT_SEGMENT_NO_TISSUE && !(isfinite(img[i]) && img[i] > 0.0f))
        {
            n++;
            if (out[i] != label[i])
                ok = 0;
        }
    }
    MU_ASSERT("the phantom has tissue without data", n > 100);
    MU_ASSERT("tissue without data keeps its initial label, and no label is NaN", ok);
    free(label);
    free(img);
    free(out);
}

/* The result depends on the brain, not on the volume around it. */
static void
test_amap_field_of_view(void)
{
    const int d2[3] = {70, 64, 60}, c2[3] = {41, 30, 29};
    /* the brain touches the first voxel along x and the last along z */
    const int d3[3] = {60, 56, 52}, c3[3] = {23, 28, 28};
    const size_t n2 = (size_t)d2[0] * d2[1] * d2[2], n3 = (size_t)d3[0] * d3[1] * d3[2];
    float *label = (float *)malloc(sizeof(float) * BV), *img = (float *)malloc(sizeof(float) * BV);
    float *out = (float *)malloc(sizeof(float) * BV);
    float *l2 = (float *)malloc(sizeof(float) * n2), *i2 = (float *)malloc(sizeof(float) * n2);
    float *o2 = (float *)malloc(sizeof(float) * n2);
    float *l3 = (float *)malloc(sizeof(float) * n3), *i3 = (float *)malloc(sizeof(float) * n3);
    float *o3 = (float *)malloc(sizeof(float) * n3);
    float *wide1 = (float *)malloc(sizeof(float) * BV), *wide2 = (float *)malloc(sizeof(float) * BV);
    CAT_SegmentAmapOpts opt;
    int x, y, z, same2 = 1, same3 = 1, touches = 0;

    shells(bd, bc, R_WM, label, img, NULL);
    shells(d2, c2, R_WM, l2, i2, NULL);
    shells(d3, c3, R_WM, l3, i3, NULL);
    MU_ASSERT("runs", CAT_SegmentAmap(img, label, bd, vx1, NULL, out, NULL, NULL, NULL, NULL) == 0);
    MU_ASSERT("runs in a larger volume",
              CAT_SegmentAmap(i2, l2, d2, vx1, NULL, o2, NULL, NULL, NULL, NULL) == 0);
    MU_ASSERT("runs with the brain at the border",
              CAT_SegmentAmap(i3, l3, d3, vx1, NULL, o3, NULL, NULL, NULL, NULL) == 0);
    for (z = -24; z <= 24; z++)
        for (y = -24; y <= 24; y++)
            for (x = -24; x <= 24; x++)
            {
                const float a = out[((size_t)(z + bc[2]) * BN + (size_t)(y + bc[1])) * BN +
                                    (size_t)(x + bc[0])];
                const int x3 = x + c3[0], y3 = y + c3[1], z3 = z + c3[2];

                if (a != o2[((size_t)(z + c2[2]) * d2[1] + (size_t)(y + c2[1])) * d2[0] +
                            (size_t)(x + c2[0])])
                    same2 = 0;
                if (x3 < 0 || x3 >= d3[0] || y3 < 0 || y3 >= d3[1] || z3 < 0 || z3 >= d3[2])
                    continue;
                if (a != o3[((size_t)z3 * d3[1] + (size_t)y3) * d3[0] + (size_t)x3])
                    same3 = 0;
                if ((x3 == 0 || z3 == d3[2] - 1) && a >= 0.5f)
                    touches = 1;
            }
    MU_ASSERT("the same brain in a larger volume gets the same labels", same2);
    MU_ASSERT("the brain reaches the border of the third volume", touches);
    MU_ASSERT("... and gets the same labels there", same3);

    /* a lattice wider than the volume is one estimate for all of it */
    CAT_SegmentAmapOptionsInit(&opt);
    opt.sub = 100000;
    MU_ASSERT("runs with one lattice point",
              CAT_SegmentAmap(img, label, bd, vx1, &opt, wide1, NULL, NULL, NULL, NULL) == 0);
    opt.sub = 500;
    MU_ASSERT("runs with another width beyond the volume",
              CAT_SegmentAmap(img, label, bd, vx1, &opt, wide2, NULL, NULL, NULL, NULL) == 0);
    MU_ASSERT("which gives the same", memcmp(wide1, wide2, sizeof(float) * BV) == 0);
    free(wide1);
    free(wide2);
    free(label);
    free(img);
    free(out);
    free(l2);
    free(i2);
    free(o2);
    free(l3);
    free(i3);
    free(o3);
}

/* ------------------------------------------------------------------ */
/* the chain on the head phantom                                       */
/* ------------------------------------------------------------------ */

static const int idims[3] = {IX, IY, IZ};
static const double ivox[3] = {IVOX, IVOX, IVOX};

/** \brief An atlas on the template grid, aseg numbering: white matter and cortex of two sides. */
static unsigned short *
make_atlas(void)
{
    unsigned short *a = (unsigned short *)calloc(NT, sizeof(unsigned short));
    double M[16], p[NCLS];
    int i, j, k;

    grid_matrix(TX, TY, TZ, TVOX, M);
    for (k = 0; k < TZ; k++)
        for (j = 0; j < TY; j++)
            for (i = 0; i < TX; i++)
            {
                const double x = M[0] * i + M[3];

                phantom(x, M[5] * j + M[7], M[10] * k + M[11], p);
                if (p[0] + p[1] > 0.5)
                    a[i + (size_t)TX * (j + (size_t)TY * k)] =
                        (unsigned short)((p[1] > p[0]) ? ((x < 0.0) ? 2 : 41) : ((x < 0.0) ? 3 : 42));
            }
    return a;
}

/** \brief Templates, atlas and matrices of the phantom as priors. */
static void
phantom_priors(float **tpl, const unsigned short *atlas, CAT_SegmentPriors *pr)
{
    int l;

    memset(pr, 0, sizeof(*pr));
    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++)
        pr->templates[l] = tpl[l];
    pr->tdims[0] = TX;
    pr->tdims[1] = TY;
    pr->tdims[2] = TZ;
    grid_matrix(TX, TY, TZ, TVOX, pr->tmat);
    pr->atlas = atlas;
    pr->adims[0] = TX;
    pr->adims[1] = TY;
    pr->adims[2] = TZ;
    /* the inverse of the template matrix */
    pr->a_world2vox[0] = pr->a_world2vox[5] = pr->a_world2vox[10] = 1.0 / TVOX;
    pr->a_world2vox[3] = (TX - 1) / 2.0;
    pr->a_world2vox[7] = (TY - 1) / 2.0;
    pr->a_world2vox[11] = (TZ - 1) / 2.0;
    pr->a_world2vox[15] = 1.0;
}

/** \brief Options of the chain for the phantom: one pass on the grid of the
 *        image, which is what the single tools do. */
static void
chain_options(CAT_SegmentOpts *o)
{
    int k;

    CAT_SegmentOptionsInit(o);
    o->grid = 0.0;
    o->denoise = 0;
    for (k = 0; k < NCLS; k++)
        o->uniseg.ngaus[k] = 1;
    o->uniseg.shoot.lowres = 6.5;
    o->uniseg.samp = 7.0;
}

/** \brief Dice of the rounded label l with class c of the truth (0 GM, 1 WM, 2 CSF). */
static double
label_dice(const float *label, const unsigned char *truth, int c)
{
    const int want = (c == 0) ? 2 : ((c == 1) ? 3 : 1);
    double a = 0.0, b = 0.0, ab = 0.0;
    size_t i;

    for (i = 0; i < NI; i++)
    {
        const int is = (int)floor((double)label[i] + 0.5) == want, should = truth[i] == c;

        a += is;
        b += should;
        ab += is && should;
    }
    return (a + b > 0.0) ? 2.0 * ab / (a + b) : 0.0;
}

static void
test_chain_arguments(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI);
    CAT_SegmentPriors pr;
    CAT_SegmentOpts o;
    CAT_SegmentResult res;
    double M[16];

    make_image(img, NULL, 2.0, 1);
    grid_matrix(IX, IY, IZ, IVOX, M);
    phantom_priors(tpl, NULL, &pr);
    chain_options(&o);
    MU_ASSERT("the bias field of 45 mm is estimated coarse to fine",
              o.uniseg.biasfwhm == 45.0 && o.uniseg.bias_levels == 2);

    MU_ASSERT("no result is rejected", segment(img, idims, M, NULL, &pr, NULL, &o, NULL, NULL,
                                                   NULL, NULL, NULL, NULL, NULL, NULL) == 1);
    MU_ASSERT("no image is rejected", segment(NULL, idims, M, NULL, &pr, NULL, &o, NULL, NULL,
                                                  NULL, NULL, NULL, NULL, NULL, &res) == 1);
    MU_ASSERT("no priors are rejected", segment(img, idims, M, NULL, NULL, NULL, &o, NULL,
                                                    NULL, NULL, NULL, NULL, NULL, NULL, &res) == 1);
    pr.templates[3] = NULL;
    MU_ASSERT("a missing template is rejected",
              segment(img, idims, M, NULL, &pr, NULL, &o, NULL, NULL, NULL, NULL, NULL, NULL,
                          NULL, &res) == 1);
    phantom_priors(tpl, NULL, &pr);
    o.vox = -1.0;
    MU_ASSERT("a negative voxel size of the hemisphere maps is rejected",
              segment(img, idims, M, NULL, &pr, NULL, &o, NULL, NULL, NULL, NULL, NULL, NULL,
                          NULL, &res) == 1);
    MU_ASSERT("... and leaves a result that can be freed", res.lh.map == NULL && res.rh.map == NULL);
    CAT_SegmentResultFree(&res);
    CAT_SegmentResultFree(NULL);
    o.vox = 0.5 * CAT_SEGMENT_VOX_MIN;
    MU_ASSERT("... and one that asks for maps of billions of voxels",
              segment(img, idims, M, NULL, &pr, NULL, &o, NULL, NULL, NULL, NULL, NULL, NULL,
                          NULL, &res) == 1);
    MU_ASSERT("... before the unified segmentation has run", res.time_useg == 0.0);
    chain_options(&o);
    o.amap = 1;
    o.amap_opts.sub = 0;
    MU_ASSERT("an invalid option of AMAP is rejected",
              segment(img, idims, M, NULL, &pr, NULL, &o, NULL, NULL, NULL, NULL, NULL, NULL,
                          NULL, &res) == 1);
    MU_ASSERT("... before the unified segmentation has run", res.time_useg == 0.0);
    o.amap = 0;
    MU_ASSERT("... and is no error without AMAP",
              segment(img, idims, M, NULL, &pr, NULL, &o, NULL, NULL, NULL, NULL, NULL, NULL,
                          NULL, &res) == 0);
    CAT_SegmentResultFree(&res);
    {
        /* an atlas that names the left side only cannot be partitioned: that
           is seen in the atlas itself, before the unified segmentation */
        unsigned short *atlas = make_atlas(), *wide;
        const int WX = TX + 8;
        int i, j, k;
        size_t v;

        for (v = 0; v < NT; v++)
            if (atlas[v] == 41 || atlas[v] == 42)
                atlas[v] = (unsigned short)((atlas[v] == 41) ? 2 : 3);
        phantom_priors(tpl, atlas, &pr);
        MU_ASSERT("an atlas without a right hemisphere is refused",
                  segment(img, idims, M, NULL, &pr, NULL, &o, NULL, NULL, NULL, NULL, NULL,
                              NULL, NULL, &res) == 6);
        MU_ASSERT("... before the unified segmentation has run", res.time_useg == 0.0);
        MU_ASSERT("... and leaves nothing to free",
                  res.uniseg.bias_coef == NULL && res.lh.map == NULL && res.rh.map == NULL);

        /* an atlas whose right side lies where the image does not reach,
           120 mm from the midline: the partition finds that out, after the
           unified segmentation has filled its result */
        wide = (unsigned short *)calloc((size_t)WX * TY * TZ, sizeof(unsigned short));
        for (k = 0; k < TZ; k++)
            for (j = 0; j < TY; j++)
            {
                for (i = 0; i < TX; i++)
                {
                    const unsigned short a = atlas[i + (size_t)TX * (j + (size_t)TY * k)];

                    wide[i + (size_t)WX * (j + (size_t)TY * k)] =
                        (unsigned short)((i < TX / 2) ? a : 0);
                }
                wide[(WX - 1) + (size_t)WX * (j + (size_t)TY * k)] = 41;
            }
        phantom_priors(tpl, wide, &pr);
        pr.adims[0] = WX;
        MU_ASSERT("an atlas without a right hemisphere on the image is no failure",
                  segment(img, idims, M, NULL, &pr, NULL, &o, NULL, NULL, NULL, NULL, NULL,
                              NULL, NULL, &res) == 0);
        MU_ASSERT("... but gives no hemisphere maps",
                  res.volume[1] > 0.0 && !res.part_done && !res.lh.map && !res.rh.map);
        CAT_SegmentResultFree(&res);
        free(wide);
        free(atlas);
        phantom_priors(tpl, NULL, &pr);
    }
    MU_ASSERT("the report needs a file and a result",
              CAT_SegmentWriteJson(NULL, &res, NULL, NULL) == 1 &&
                  CAT_SegmentWriteJson("test_segment_report.json", NULL, NULL, NULL) == 1);
    free(img);
    free_templates(tpl);
}

/*
 * Without AMAP the chain is the single steps one after the other, bit for
 * bit; with it, the label map is that of CAT_SegmentAmap() on their results.
 */
static void
test_chain(void)
{
    float **tpl = make_templates();
    unsigned short *atlas = make_atlas();
    float *img = (float *)malloc(sizeof(float) * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    /* the chain without AMAP */
    float *label = (float *)malloc(sizeof(float) * NI), *cor = (float *)malloc(sizeof(float) * NI);
    float *las = (float *)malloc(sizeof(float) * NI), *iy = (float *)malloc(sizeof(float) * 3 * NI);
    unsigned char *prob = (unsigned char *)malloc(3 * NI);
    /* the single steps */
    float *rlabel = (float *)malloc(sizeof(float) * NI), *rcor = (float *)malloc(sizeof(float) * NI);
    float *rlas = (float *)malloc(sizeof(float) * NI), *riy = (float *)malloc(sizeof(float) * 3 * NI);
    float *mm = (float *)malloc(sizeof(float) * 3 * NI);
    float *rlh = (float *)malloc(sizeof(float) * NI), *rrh = (float *)malloc(sizeof(float) * NI);
    unsigned char *rpve = (unsigned char *)malloc((size_t)NCLS * NI);
    unsigned short *onimg = (unsigned short *)malloc(sizeof(unsigned short) * NI);
    unsigned short *roles = (unsigned short *)calloc(NI, sizeof(unsigned short));
    /* a guard atlas, Neuromorphometrics numbering: the cortex of the atlas
       as one parcel per side */
    unsigned short *guard = (unsigned short *)calloc(NT, sizeof(unsigned short));
    size_t nguard = 0;
    /* the chain with AMAP */
    float *alabel = (float *)malloc(sizeof(float) * NI), *ralabel = (float *)malloc(sizeof(float) * NI);
    unsigned char *aprob = (unsigned char *)malloc(3 * NI), *raprob = (unsigned char *)malloc(3 * NI);
    float *out = NULL;
    const float *t[CAT_SHOOT_NTEMPLATES];
    CAT_SegmentPriors pr;
    CAT_SegmentOpts o;
    CAT_SegmentResult res, ares;
    CAT_UnifiedSegResult ures;
    CAT_LasResult lres;
    CAT_PartitionResult part_res;
    double M[16], start[3], step[3], rmean[3], rchanged = 0.0, rlimited = 0.0, vol[3] = {0, 0, 0};
    int od[3], k, rc;
    size_t i;
    FILE *fp;

    make_image(img, truth, 2.0, 1);
    grid_matrix(IX, IY, IZ, IVOX, M);
    phantom_priors(tpl, atlas, &pr);
    for (i = 0; i < NT; i++)
        guard[i] = (unsigned short)((atlas[i] == 3) ? 101 : ((atlas[i] == 42) ? 100 : 0));
    pr.guard = guard;
    memcpy(pr.gdims, pr.adims, sizeof(pr.gdims));
    memcpy(pr.g_world2vox, pr.a_world2vox, sizeof(pr.g_world2vox));
    for (k = 0; k < CAT_SHOOT_NTEMPLATES; k++)
        t[k] = tpl[k];

    /* --- without AMAP, hemisphere maps on 1 mm voxels --- */
    chain_options(&o);
    o.amap = 0;
    o.vox = 1.0;
    /* settings of the stages that are not the defaults: they must arrive */
    o.las.fwhm_wm = 16.0;
    o.part.side_dilate *= 4.0;
    o.border = 5.0;
    o.dura = 0; /* no tool of its own does this step */
    rc = segment(img, idims, M, NULL, &pr, NULL, &o, label, prob, cor, las, NULL, iy, NULL,
                     &res);
    MU_ASSERT("the chain without AMAP runs", rc == 0);
    if (rc)
        goto done;
    MU_ASSERT("it says what it did",
              res.las_done && !res.amap_done && res.part_done && !res.dura_done);
    MU_ASSERT("grey and white matter are recovered",
              label_dice(label, truth, 0) > 0.90 && label_dice(label, truth, 1) > 0.95);

    rc = CAT_UnifiedSegEx(img, idims, M, t, pr.tdims, pr.tmat, NULL, NULL, NULL, &o.uniseg, NULL,
                          rlabel, rpve, rcor, NULL, NULL, riy, NULL, &ures);
    MU_ASSERT("the unified segmentation runs by itself", rc == 0);
    if (rc)
        goto done;
    MU_ASSERT("the label map is that of the unified segmentation",
              memcmp(label, rlabel, sizeof(float) * NI) == 0);
    MU_ASSERT("the corrected image too", memcmp(cor, rcor, sizeof(float) * NI) == 0);
    MU_ASSERT("the inverse deformation too", memcmp(iy, riy, sizeof(float) * 3 * NI) == 0);
    MU_ASSERT("the fractions are its GM, WM and CSF", memcmp(prob, rpve, 3 * NI) == 0);
    MU_ASSERT("the volumes are those of its fractions",
              res.volume[0] == ures.pve_volume[2] && res.volume[1] == ures.pve_volume[0] &&
                  res.volume[2] == ures.pve_volume[1]);

    rc = CAT_Las(rcor, rlabel, NULL, idims, ivox, &o.las, rlas, NULL, NULL, NULL, &lres);
    MU_ASSERT("the local normalisation runs by itself", rc == 0);
    MU_ASSERT("the normalised image is that of CAT_Las()",
              memcmp(las, rlas, sizeof(float) * NI) == 0);

    /* the atlas through the inverse deformation in mm, as the tools pass it */
    for (i = 0; i < NI; i++)
        for (k = 0; k < 3; k++)
            mm[k * NI + i] = (float)(pr.tmat[4 * k] * (double)riy[i] +
                                     pr.tmat[4 * k + 1] * (double)riy[NI + i] +
                                     pr.tmat[4 * k + 2] * (double)riy[2 * NI + i] +
                                     pr.tmat[4 * k + 3]);
    CAT_PartitionAtlasToImage(atlas, pr.adims, pr.a_world2vox, mm, NI, onimg);
    CAT_PartitionRolesAseg(onimg, NI, roles);
    CAT_PartitionAtlasToImage(guard, pr.gdims, pr.g_world2vox, mm, NI, onimg);
    CAT_PartitionRolesNmm(onimg, NI, roles);
    for (i = 0; i < NI; i++)
        nguard += (roles[i] & CAT_PART_GUARD_CORTEX) != 0;
    MU_ASSERT("the guard atlas names cortex on the image", nguard > 1000);
    rc = CAT_Partition(rlabel, roles, idims, ivox, &o.part, rlh, rrh, NULL, &part_res);
    MU_ASSERT("the partition runs by itself", rc == 0);
    rc = CAT_Partition(rlabel, roles, idims, ivox, NULL, rrh, NULL, NULL, NULL);
    MU_ASSERT("... with settings that change its result",
              rc == 0 && memcmp(rlh, rrh, sizeof(float) * NI) != 0);
    rc = CAT_Partition(rlabel, roles, idims, ivox, &o.part, NULL, rrh, NULL, NULL);
    MU_ASSERT("the right hemisphere map by itself", rc == 0);
    MU_ASSERT("both hemispheres have white matter",
              part_res.wm_ml[0] > 10.0 && part_res.wm_ml[1] > 10.0);
    MU_ASSERT("the summary of the partition is the same",
              res.part.wm_ml[0] == part_res.wm_ml[0] && res.part.wm_ml[1] == part_res.wm_ml[1] &&
                  res.part.euler[0] == part_res.euler[0] && res.part.euler[1] == part_res.euler[1]);
    for (k = 0; k < 2; k++)
    {
        const CAT_SegmentHemi *h = k ? &res.rh : &res.lh;

        rc = CAT_PartitionResample(k ? rrh : rlh, idims, ivox, 1.0, o.border, &out, od, start,
                                   step);
        MU_ASSERT("a hemisphere map is resampled by itself", rc == 0);
        if (rc)
            continue;
        MU_ASSERT("the hemisphere map has the same lattice",
                  h->map && h->dims[0] == od[0] && h->dims[1] == od[1] && h->dims[2] == od[2] &&
                      memcmp(h->start, start, sizeof(start)) == 0 &&
                      memcmp(h->step, step, sizeof(step)) == 0);
        MU_ASSERT("... of voxels of 1 mm", fabs(step[0] * IVOX - 1.0) < 1e-12);
        if (h->map && h->dims[0] == od[0] && h->dims[1] == od[1] && h->dims[2] == od[2])
            MU_ASSERT("... and the same values",
                      memcmp(h->map, out, sizeof(float) * (size_t)od[0] * od[1] * od[2]) == 0);
        free(out);
        out = NULL;
    }

    /* --- the same with an atlas that says there are vessels everywhere on one
           side: label map, normalised image and volumes follow CAT_Vessels() --- */
    {
        float *everywhere = (float *)malloc(sizeof(float) * NT);
        float *here = (float *)malloc(sizeof(float) * NI);
        unsigned char *gone = (unsigned char *)malloc(NI);
        CAT_SegmentResult vres;
        CAT_VesselResult found;
        size_t n_gone = 0, wrong = 0;

        for (i = 0; i < NT; i++)
            everywhere[i] = (atlas[i] == 3) ? 1.0f : 0.0f;
        pr.vessels = everywhere;
        memcpy(pr.vdims, pr.adims, sizeof(pr.vdims));
        memcpy(pr.v_world2vox, pr.a_world2vox, sizeof(pr.v_world2vox));
        rc = segment(img, idims, M, NULL, &pr, NULL, &o, label, prob, NULL, las, NULL, NULL,
                         NULL, &vres);
        MU_ASSERT("the chain with a vessel atlas runs", rc == 0);
        CAT_PartitionMapToImage(everywhere, pr.vdims, pr.v_world2vox, mm, NI, here);
        MU_ASSERT("so does the step by itself",
                  CAT_Vessels(rlas, rlabel, here, idims, ivox, gone, &found) == 0);
        for (i = 0; i < NI; i++)
        {
            n_gone += gone[i];
            wrong += gone[i] ? (label[i] != 1.0f || las[i] > 1.0f / 3.0f || prob[i] || prob[NI + i])
                             : (label[i] != rlabel[i] || las[i] != rlas[i] ||
                                prob[i] != rpve[i] || prob[2 * NI + i] != rpve[2 * NI + i]);
        }
        MU_ASSERT("vessels became CSF, and nothing else changed", n_gone > 100 && wrong == 0);
        MU_ASSERT("the result says how much",
                  !rc && vres.vessels_done && vres.vessels.ml == found.ml && !res.vessels_done);
        MU_ASSERT("grey and white matter went to the CSF",
                  !rc && vres.volume[0] > res.volume[0] &&
                      fabs(vres.volume[0] + vres.volume[1] + vres.volume[2] - res.volume[0] -
                           res.volume[1] - res.volume[2]) < 1e-6);
        CAT_SegmentResultFree(&vres);
        o.vessels = 0;
        rc = segment(img, idims, M, NULL, &pr, NULL, &o, label, NULL, NULL, NULL, NULL, NULL,
                         NULL, &vres);
        MU_ASSERT("switched off the label map stays",
                  rc == 0 && !vres.vessels_done && memcmp(label, rlabel, sizeof(float) * NI) == 0);
        CAT_SegmentResultFree(&vres);
        pr.vessels = NULL;
        free(everywhere);
        free(here);
        free(gone);
    }

    /* --- with AMAP, hemisphere maps on the grid of the image, no outputs
           but the label map and the fractions --- */
    chain_options(&o);
    o.vox = 0.0;
    MU_ASSERT("AMAP is not part of the default chain", o.amap == 0);
    o.amap = 1;
    o.dura = 0;
    o.amap_opts.sub = 40; /* not the default either */
    rc = segment(img, idims, M, ivox, &pr, NULL, &o, alabel, aprob, NULL, NULL, NULL, NULL,
                     NULL, &ares);
    MU_ASSERT("the chain with AMAP runs", rc == 0);
    if (rc)
    {
        CAT_SegmentResultFree(&res);
        CAT_UnifiedSegResultFree(&ures);
        goto done;
    }
    MU_ASSERT("it says what it did", ares.las_done && ares.amap_done && ares.part_done);
    /* the normalised image of this run: its settings are the defaults again */
    rc = CAT_Las(rcor, rlabel, NULL, idims, ivox, &o.las, rlas, NULL, NULL, NULL, NULL);
    MU_ASSERT("the local normalisation runs with the defaults", rc == 0);
    MU_ASSERT("... which are not the settings of the first run",
              memcmp(las, rlas, sizeof(float) * NI) != 0);
    rc = CAT_SegmentAmap(rlas, rlabel, idims, ivox, &o.amap_opts, ralabel, raprob, rmean,
                         &rchanged, &rlimited);
    MU_ASSERT("AMAP runs by itself", rc == 0);
    MU_ASSERT("the label map is that of CAT_SegmentAmap()",
              memcmp(alabel, ralabel, sizeof(float) * NI) == 0);
    MU_ASSERT("the fractions too", memcmp(aprob, raprob, 3 * NI) == 0);
    MU_ASSERT("no working grid was used", ares.grid.dims[0] == 0);
    MU_ASSERT("the summary of AMAP too",
              ares.amap_mean[0] == rmean[0] && ares.amap_mean[1] == rmean[1] &&
                  ares.amap_mean[2] == rmean[2] && ares.amap_changed_ml == rchanged &&
                  ares.amap_limited_ml == rlimited);
    MU_ASSERT("AMAP's means are in order on the scale of the normalised image",
              rmean[0] > 0.2 && rmean[0] < rmean[1] && rmean[1] < rmean[2] && rmean[2] < 1.1);
    MU_ASSERT("grey and white matter are still recovered",
              label_dice(alabel, truth, 0) > 0.90 && label_dice(alabel, truth, 1) > 0.95);
    for (i = 0; i < NI; i++)
    {
        vol[1] += aprob[i] / 255.0;
        vol[2] += aprob[NI + i] / 255.0;
        vol[0] += aprob[2 * NI + i] / 255.0;
    }
    for (k = 0; k < 3; k++)
        vol[k] *= IVOX * IVOX * IVOX / 1000.0;
    MU_ASSERT("the volumes are those of the label map",
              fabs(ares.volume[0] - vol[0]) < 0.01 * vol[0] &&
                  fabs(ares.volume[1] - vol[1]) < 0.01 * vol[1] &&
                  fabs(ares.volume[2] - vol[2]) < 0.01 * vol[2]);

    rc = CAT_Partition(ralabel, roles, idims, ivox, &o.part, rlh, rrh, NULL, NULL);
    MU_ASSERT("the partition of AMAP's label map runs by itself", rc == 0);
    MU_ASSERT("the hemisphere maps are on the grid of the image",
              ares.lh.map && ares.rh.map && ares.lh.dims[0] == IX && ares.lh.dims[1] == IY &&
                  ares.lh.dims[2] == IZ && ares.lh.start[0] == 0.0 && ares.lh.step[0] == 1.0);
    if (ares.lh.map && ares.rh.map)
        MU_ASSERT("... and those of CAT_Partition(), without the caller keeping the deformation",
                  memcmp(ares.lh.map, rlh, sizeof(float) * NI) == 0 &&
                      memcmp(ares.rh.map, rrh, sizeof(float) * NI) == 0);

    /* the report */
    MU_ASSERT("the report is written",
              CAT_SegmentWriteJson("test_segment_report.json", &ares, &o, "a \"phantom\"") == 0);
    MU_ASSERT("the quality of the image is rated with the label map",
              ares.quality_done && ares.quality.iqr > 0.0 && ares.time_quality > 0.0);
    fp = fopen("test_segment_report.json", "r");
    MU_ASSERT("... to the file", fp != NULL);
    if (fp)
    {
        char buf[4096];
        size_t len = fread(buf, 1, sizeof(buf) - 1, fp);

        buf[len] = '\0';
        fclose(fp);
        remove("test_segment_report.json");
        MU_ASSERT("... with the name escaped and the stages",
                  buf[0] == '{' && strstr(buf, "a \\\"phantom\\\"") && strstr(buf, "\"amap\"") &&
                      strstr(buf, "\"partition\"") && strstr(buf, "\"volume_ml\""));
    }

    CAT_SegmentResultFree(&res);
    CAT_SegmentResultFree(&ares);
    MU_ASSERT("a freed result holds no map", ares.lh.map == NULL && ares.rh.map == NULL);
    CAT_UnifiedSegResultFree(&ures);

done:
    free(img);
    free(truth);
    free(label);
    free(cor);
    free(las);
    free(iy);
    free(prob);
    free(rlabel);
    free(rcor);
    free(rlas);
    free(riy);
    free(mm);
    free(rlh);
    free(rrh);
    free(rpve);
    free(onimg);
    free(roles);
    free(guard);
    free(alabel);
    free(ralabel);
    free(aprob);
    free(raprob);
    free(atlas);
    free_templates(tpl);
}

/* Without an atlas there are no hemisphere maps, and nothing fails. */
static void
test_chain_without_atlas(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI), *label = (float *)malloc(sizeof(float) * NI);
    float *cor = (float *)malloc(sizeof(float) * NI);
    CAT_SegmentPriors pr;
    CAT_SegmentOpts o;
    CAT_SegmentResult res;
    double M[16];
    size_t i, head = 0, kept = 0;
    int rc;

    make_image(img, NULL, 2.0, 1);
    grid_matrix(IX, IY, IZ, IVOX, M);
    phantom_priors(tpl, NULL, &pr);
    chain_options(&o);
    o.amap = 0;
    rc = segment(img, idims, M, NULL, &pr, NULL, &o, label, NULL, cor, NULL, NULL, NULL,
                     NULL, &res);
    MU_ASSERT("the chain runs without an atlas", rc == 0);
    for (i = 0; i < NI && !rc; i++)
        if (img[i] > 0.0f && label[i] == 0.0f)
        {
            head++;
            kept += cor[i] > 0.0f;
        }
    MU_ASSERT("the corrected image keeps the head round the brain", head > 1000 && kept == head);
    MU_ASSERT("... and makes no hemisphere maps",
              !res.part_done && res.lh.map == NULL && res.rh.map == NULL);
    MU_ASSERT("... nor looks for dura, which it could not tell from the cerebellum",
              o.dura == 1 && !res.dura_done);
    MU_ASSERT("without AMAP and without a request for it the local normalisation is skipped",
              !res.las_done && !res.amap_done);
    if (!rc)
        CAT_SegmentResultFree(&res);
    free(img);
    free(label);
    free(cor);
    free_templates(tpl);
}

/*
 * What a mask takes out carries no data in any stage: a lesion in white
 * matter as dark as CSF keeps the label of the priors, where AMAP would
 * call it CSF by its intensity.
 */
static void
test_chain_mask(void)
{
    float **tpl = make_templates();
    float *img = (float *)malloc(sizeof(float) * NI), *label = (float *)malloc(sizeof(float) * NI);
    float *las = (float *)malloc(sizeof(float) * NI);
    unsigned char *truth = (unsigned char *)malloc(NI), *mask = (unsigned char *)malloc(NI);
    CAT_SegmentPriors pr;
    CAT_SegmentOpts o;
    CAT_SegmentResult res;
    double M[16], lmin = 3.0, lasmax = 0.0;
    int x, y, z, rc, n = 0;
    size_t i;

    make_image(img, truth, 2.0, 1);
    memset(mask, 1, NI);
    for (z = IZ / 2 - 2; z <= IZ / 2 + 2; z++)
        for (y = IY / 2 - 2; y <= IY / 2 + 2; y++)
            for (x = IX / 2 - 2; x <= IX / 2 + 2; x++)
            {
                i = x + (size_t)IX * (y + (size_t)IY * z);
                if (truth[i] == 1)
                {
                    mask[i] = 0;
                    img[i] *= 0.35f;
                    n++;
                }
            }
    MU_ASSERT("the phantom has white matter for a lesion", n >= 20);

    grid_matrix(IX, IY, IZ, IVOX, M);
    phantom_priors(tpl, NULL, &pr);
    chain_options(&o);
    o.amap = 1;
    rc = segment(img, idims, M, NULL, &pr, mask, &o, label, NULL, NULL, las, NULL, NULL, NULL,
                     &res);
    MU_ASSERT("the chain runs with a mask", rc == 0 && res.las_done && res.amap_done);
    for (i = 0; i < NI && !rc; i++)
        if (!mask[i])
        {
            if ((double)label[i] < lmin)
                lmin = (double)label[i];
            if (fabs((double)las[i]) > lasmax)
                lasmax = fabs((double)las[i]);
        }
    MU_ASSERT("the lesion keeps the white matter of the priors", !rc && lmin > 2.5);
    MU_ASSERT("... and is no data for the local normalisation", !rc && lasmax == 0.0);
    if (!rc)
        CAT_SegmentResultFree(&res);
    free(img);
    free(label);
    free(las);
    free(truth);
    free(mask);
    free_templates(tpl);
}

/*
 * The working grid: the image is segmented on a grid in template space, and
 * every output comes back to the voxels of the image.  The same image stored
 * in another order gives the same result.
 */
static void
test_chain_grid(void)
{
    float **tpl = make_templates();
    unsigned short *atlas = make_atlas();
    float *img = (float *)malloc(sizeof(float) * NI), *pimg = (float *)malloc(sizeof(float) * NI);
    unsigned char *truth = (unsigned char *)malloc(NI);
    float *label = (float *)malloc(sizeof(float) * NI), *cor = (float *)malloc(sizeof(float) * NI);
    float *las = (float *)malloc(sizeof(float) * NI), *iy = (float *)malloc(sizeof(float) * 3 * NI);
    float *y = (float *)malloc(sizeof(float) * 3 * NT), *jac = (float *)malloc(sizeof(float) * NT);
    float *plabel = (float *)malloc(sizeof(float) * NI);
    unsigned char *prob = (unsigned char *)malloc(3 * NI);
    const int pdims[3] = {IZ, IX, IY};
    CAT_SegmentPriors pr;
    CAT_SegmentOpts o;
    CAT_SegmentResult res, ores;
    double M[16], P[16], A[16], vol[3] = {0, 0, 0}, err = 0.0, cnt = 0.0, q[3];
    double sum[4] = {0, 0, 0, 0};
    int k, x, z, rc, bad, nneg = 0;
    size_t i, j;

    make_image(img, truth, 2.0, 1);
    grid_matrix(IX, IY, IZ, IVOX, M);
    phantom_priors(tpl, atlas, &pr);
    chain_options(&o);
    o.uniseg.shoot.regstr = 0.5; /* fewer iterations are enough here */
    o.grid = 6.0;
    MU_ASSERT("a grid coarser than the templates is refused",
              segment(img, idims, M, NULL, &pr, NULL, &o, NULL, NULL, NULL, NULL, NULL, NULL,
                          NULL, &res) == 1);
    o.grid = -1.0;
    MU_ASSERT("a negative one too",
              segment(img, idims, M, NULL, &pr, NULL, &o, NULL, NULL, NULL, NULL, NULL, NULL,
                          NULL, &res) == 1);
    MU_ASSERT("... before anything has run", res.time_useg == 0.0);
    /* the filter without a working grid: two passes on the image */
    o.grid = 0.0;
    o.denoise = 1;
    MU_ASSERT("the filtered image is segmented on its own grid",
              segment(img, idims, M, NULL, &pr, NULL, &o, label, NULL, NULL, NULL, NULL, NULL,
                          NULL, &res) == 0);
    MU_ASSERT("... which is no working grid", res.grid.dims[0] == 0 && res.lh.map != NULL);
    MU_ASSERT("... and grey and white matter are recovered",
              label_dice(label, truth, 0) > 0.90 && label_dice(label, truth, 1) > 0.95);
    CAT_SegmentResultFree(&res);
    o.grid = 2.0;
    o.vox = 1.0;
    rc = segment(img, idims, M, NULL, &pr, NULL, &o, label, prob, cor, las, y, iy, jac, &res);
    MU_ASSERT("the segmentation on the working grid runs", rc == 0);
    if (rc)
        goto done;
    MU_ASSERT("dura was looked for by default, and the phantom has no strips of it",
              res.dura_done && res.dura.n_strips == 0 && res.dura.tissue_ml == 0.0);
    MU_ASSERT("the working grid has the voxel size asked for",
              res.grid.dims[0] == 2 * TX && res.grid.dims[1] == 2 * TY &&
                  res.grid.dims[2] == 2 * TZ);
    MU_ASSERT("grey and white matter are recovered on the voxels of the image",
              label_dice(label, truth, 0) > 0.90 && label_dice(label, truth, 1) > 0.95);
    for (i = 0; i < NI; i++)
        for (k = 0; k < 3; k++)
            vol[k] += prob[((k + 2) % 3) * NI + i] / 255.0 * IVOX * IVOX * IVOX / 1000.0;
    MU_ASSERT("the volumes are those of the image, not of the grid",
              fabs(res.volume[0] - vol[0]) < 0.03 * vol[0] &&
                  fabs(res.volume[1] - vol[1]) < 0.03 * vol[1] &&
                  fabs(res.volume[2] - vol[2]) < 0.03 * vol[2]);
    /* position and zoom, as in test_unifiedseg.c: the head of shells hardly
       has a rotation */
    true_affine(A);
    memcpy(P, res.uniseg.affine, sizeof(P));
    MU_ASSERT("the affine has the position of the head",
              hypot(hypot(P[3] - A[3], P[7] - A[7]), P[11] - A[11]) < 8.0);
    MU_ASSERT("... and its zoom",
              fabs(cbrt(fabs(P[0] * (P[5] * P[10] - P[6] * P[9]) -
                             P[1] * (P[4] * P[10] - P[6] * P[8]) +
                             P[2] * (P[4] * P[9] - P[5] * P[8]))) - 1.1) < 0.05);

    /* y and iy: from a voxel of the image to the template and back */
    for (i = 0; i < NI; i++)
    {
        const double p[3] = {iy[i], iy[NI + i], iy[2 * NI + i]};
        const int c[3] = {(int)floor(p[0] + 0.5), (int)floor(p[1] + 0.5), (int)floor(p[2] + 0.5)};

        if (label[i] < 1.5f || c[0] < 0 || c[1] < 0 || c[2] < 0 || c[0] >= TX || c[1] >= TY ||
            c[2] >= TZ)
            continue;
        j = (size_t)c[0] + (size_t)TX * ((size_t)c[1] + (size_t)TY * c[2]);
        for (k = 0; k < 3; k++)
            q[k] = y[k * NT + j];
        x = (int)(i % IX);
        z = (int)(i / ((size_t)IX * IY));
        err += sqrt((q[0] - x) * (q[0] - x) + (q[2] - z) * (q[2] - z) +
                    pow(q[1] - (double)((i / IX) % IY), 2.0));
        cnt += 1.0;
        nneg += jac[j] <= 0.0f;
    }
    /* the nearest template voxel (4 mm) is 1.9 mm away on average, which is
       half a voxel of the image */
    MU_ASSERT("the two deformations belong together", cnt > 1000 && err / cnt < 0.75);
    MU_ASSERT("... without a fold", nneg == 0);
    for (i = 0, err = cnt = 0.0; i < NI; i++)
        if (truth[i] == 1 && label[i] > 2.9f)
        {
            err += fabs(las[i] - 1.0);
            cnt += 1.0;
            sum[0] += cor[i];
            sum[1] += cor[i] * (double)cor[i];
            sum[2] += img[i];
            sum[3] += img[i] * (double)img[i];
        }
    MU_ASSERT("the normalised image has white matter at 1", cnt > 100 && err / cnt < 0.05);
    for (k = 0; k < 4; k++)
        sum[k] /= cnt;
    /* the model leaves the scale of the bias field open: 0.81 of the image
       here, 0.84 to 0.93 with the direct estimate at 60 and 45 mm */
    MU_ASSERT("the corrected image has about the intensity of the image",
              fabs(sum[0] / sum[2] - 1.0) < 0.25);
    MU_ASSERT("... and flatter white matter",
              sqrt(sum[1] - sum[0] * sum[0]) / sum[0] <
                  0.5 * sqrt(sum[3] - sum[2] * sum[2]) / sum[2]);

    /* the hemisphere maps: 1 mm voxels along the axes of the image */
    MU_ASSERT("the hemisphere maps are there",
              res.lh.map && res.rh.map && fabs(res.lh.step[0] * IVOX - 1.0) < 1e-12);
    for (k = 0; k < 2; k++)
    {
        const CAT_SegmentHemi *h = k ? &res.rh : &res.lh;
        double wm = 0.0, cx = 0.0;

        if (!h->map)
            continue;
        i = 0;
        for (z = 0; z < h->dims[2]; z++)
            for (rc = 0; rc < h->dims[1]; rc++)
                for (x = 0; x < h->dims[0]; x++, i++)
                    if (h->map[i] > 2.5f)
                    {
                        const double vx = h->start[0] + h->step[0] * x;
                        const double vy = h->start[1] + h->step[1] * rc;

                        wm += 1.0 / 1000.0;
                        cx += A[0] * (M[0] * vx + M[3]) + A[1] * (M[5] * vy + M[7]) + A[3];
                    }
        cx /= 1000.0 * wm;
        MU_ASSERT("a hemisphere map has the white matter of its side",
                  fabs(wm - res.part.wm_ml[k]) < 0.05 * wm);
        MU_ASSERT("... on its side", k ? cx > 5.0 : cx < -5.0);
    }

    /* the same image stored with its axes as z, -x, y */
    i = 0;
    for (z = 0; z < IY; z++)
        for (rc = 0; rc < IX; rc++)
            for (x = 0; x < IZ; x++, i++)
                pimg[i] = img[(size_t)(IX - 1 - rc) + (size_t)IX * ((size_t)z + (size_t)IY * x)];
    memset(P, 0, sizeof(P));
    P[1] = -M[0];
    P[3] = M[3] + M[0] * (IX - 1);
    P[6] = M[5];
    P[7] = M[7];
    P[8] = M[10];
    P[11] = M[11];
    P[15] = 1.0;
    rc = segment(pimg, pdims, P, NULL, &pr, NULL, &o, plabel, NULL, NULL, NULL, NULL, NULL,
                     NULL, &ores);
    MU_ASSERT("the image runs in another storage order", rc == 0);
    if (!rc)
    {
        bad = 0;
        i = 0;
        for (z = 0; z < IY; z++)
            for (rc = 0; rc < IX; rc++)
                for (x = 0; x < IZ; x++, i++)
                    bad += fabsf(plabel[i] - label[(size_t)(IX - 1 - rc) +
                                                   (size_t)IX * ((size_t)z + (size_t)IY * x)]) >
                           1e-4f;
        MU_ASSERT("... and has the same label map", bad < 20);
        CAT_SegmentResultFree(&ores);
    }
    CAT_SegmentResultFree(&res);
done:
    free(img);
    free(pimg);
    free(truth);
    free(label);
    free(cor);
    free(las);
    free(iy);
    free(y);
    free(jac);
    free(plabel);
    free(prob);
    free(atlas);
    free_templates(tpl);
}

/* The writers of the tools say when they could not write. */
static void
test_io_writers(void)
{
    const int d[3] = {4, 3, 2};
    unsigned char bytes[24];
    float vox[72];
    const double I[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    const double start[3] = {2.25, 0.0, 1.0}, step[3] = {0.5, 0.5, 0.5}, mm[3] = {0.5, 0.5, 0.5};
    float map[24], *back = NULL;
    nifti_image *hdr = nifti_simple_init_nim(), *rd;
    int od[3] = {4, 3, 2}, k;

    memset(bytes, 0, sizeof(bytes));
    for (k = 0; k < 72; k++)
        vox[k] = (float)k;
    for (k = 0; k < 24; k++)
        map[k] = (float)k;
    hdr->nx = hdr->dim[1] = d[0];
    hdr->ny = hdr->dim[2] = d[1];
    hdr->nz = hdr->dim[3] = d[2];
    hdr->dx = hdr->dy = hdr->dz = hdr->pixdim[1] = hdr->pixdim[2] = hdr->pixdim[3] = 1.0f;

    MU_ASSERT("class maps into a missing folder fail",
              CAT_SegmentIOWriteBytes("no_such_directory/p.nii", bytes, d, 1, hdr) == 1);
    MU_ASSERT("a deformation into a missing folder fails",
              CAT_SegmentIOWriteDeformation("no_such_directory/y.nii", vox, d, I, hdr) == 1);
    MU_ASSERT("a lattice map into a missing folder fails",
              CAT_SegmentIOWriteLattice("no_such_directory/l.nii", map, od, start, step, mm, hdr) ==
                  1);
    MU_ASSERT("class maps into this folder are written",
              CAT_SegmentIOWriteBytes("test_segment_bytes.nii", bytes, d, 1, hdr) == 0);
    MU_ASSERT("a deformation too",
              CAT_SegmentIOWriteDeformation("test_segment_y.nii", vox, d, I, hdr) == 0);

    /* a volume without sform and qform: the lattice still says where it starts */
    hdr->sform_code = hdr->qform_code = 0;
    memset(&hdr->sto_xyz, 0, sizeof(hdr->sto_xyz));
    hdr->sto_xyz.m[0][0] = hdr->sto_xyz.m[1][1] = hdr->sto_xyz.m[2][2] = hdr->sto_xyz.m[3][3] = 1.0f;
    MU_ASSERT("a lattice map is written",
              CAT_SegmentIOWriteLattice("test_segment_lattice.nii", map, od, start, step, mm, hdr) ==
                  0);
    rd = read_nifti_float("test_segment_lattice.nii", &back, 0);
    MU_ASSERT("... and read", rd != NULL && back != NULL);
    if (rd)
    {
        MU_ASSERT("a lattice of a volume without world matrix keeps its start and step",
                  fabs(rd->sto_xyz.m[0][3] - 2.25) < 1e-6 && fabs(rd->sto_xyz.m[2][3] - 1.0) < 1e-6 &&
                      fabs(rd->sto_xyz.m[0][0] - 0.5) < 1e-6 && fabs(rd->sto_xyz.m[1][1] - 0.5) < 1e-6);
        nifti_image_free(rd);
    }
    free(back);
    back = NULL;
    {
        /* the lattice of the volume itself needs no sform, and gets none */
        const double start0[3] = {0.0, 0.0, 0.0}, step1[3] = {1.0, 1.0, 1.0},
                     mm1[3] = {1.0, 1.0, 1.0};

        MU_ASSERT("a map on the lattice of the volume is written",
                  CAT_SegmentIOWriteLattice("test_segment_lattice.nii", map, od, start0, step1, mm1,
                                            hdr) == 0);
        rd = read_nifti_float("test_segment_lattice.nii", &back, 0);
        MU_ASSERT("... without a world matrix the volume does not have",
                  rd != NULL && rd->sform_code == 0 && rd->qform_code == 0);
        if (rd)
            nifti_image_free(rd);
        free(back);
    }
    MU_ASSERT("class maps need a NIfTI name",
              CAT_SegmentIOWriteBytes("test_segment_bytes.txt", bytes, d, 1, hdr) == 1);
    MU_ASSERT("a deformation too",
              CAT_SegmentIOWriteDeformation("test_segment_y", vox, d, I, hdr) == 1);
    nifti_image_free(hdr);
    remove("test_segment_bytes.nii");
    remove("test_segment_y.nii");
    remove("test_segment_lattice.nii");
}

/** \brief Whether a file exists, and its size in bytes (-1: it does not). */
static long
file_size(const char *file)
{
    FILE *fp = fopen(file, "rb");
    long size = -1;

    if (fp)
    {
        if (!fseek(fp, 0L, SEEK_END))
            size = ftell(fp);
        fclose(fp);
    }
    return size;
}

/** \brief Write a few bytes to a file. */
static void
touch_file(const char *file, const char *text)
{
    FILE *fp = fopen(file, "wb");

    if (fp)
    {
        fputs(text, fp);
        fclose(fp);
    }
}

/* The names of a template series follow the file name, not its folders. */
static void
test_io_names(void)
{
    char *s;

    s = CAT_SegmentIOTemplateName("run_0_a/Template_0_GS.nii", 3);
    MU_ASSERT("the level is replaced in the file name, not in a folder",
              s && !strcmp(s, "run_0_a/Template_3_GS.nii"));
    free(s);
    s = CAT_SegmentIOTemplateName("run_0_a\\Template_0_GS.nii", 4);
    MU_ASSERT("... behind a backslash too", s && !strcmp(s, "run_0_a\\Template_4_GS.nii"));
    free(s);
    s = CAT_SegmentIOTemplateName("Template_0_GS_0_.nii", 1);
    MU_ASSERT("the last _0_ of the name is the level", s && !strcmp(s, "Template_0_GS_1_.nii"));
    free(s);
    MU_ASSERT("a folder with _0_ does not make a series",
              CAT_SegmentIOTemplateName("run_0_a/Template.nii", 1) == NULL);
    MU_ASSERT("a level has one digit", CAT_SegmentIOTemplateName("Template_0_GS.nii", 10) == NULL &&
                                           CAT_SegmentIOTemplateName("Template_0_GS.nii", -1) == NULL);

    s = CAT_SegmentIOSeriesName("a.nii,b.nii,c.nii,d.nii,e.nii", 3);
    MU_ASSERT("a list names its entries", s && !strcmp(s, "d.nii"));
    free(s);
    MU_ASSERT("a list that is too short names nothing",
              CAT_SegmentIOSeriesName("a.nii,b.nii", 2) == NULL);
    MU_ASSERT("an empty entry is no name", CAT_SegmentIOSeriesName("a.nii,,c.nii", 1) == NULL);
    s = CAT_SegmentIOSeriesName("Template_0_GS.nii", 2);
    MU_ASSERT("a single name is a series", s && !strcmp(s, "Template_2_GS.nii"));
    free(s);
    /* a file whose name holds a comma is one name, not a list */
    touch_file("test_segment_a,b_0_.nii", "x");
    s = CAT_SegmentIOSeriesName("test_segment_a,b_0_.nii", 1);
    MU_ASSERT("a file with a comma in its name is a single name",
              s && !strcmp(s, "test_segment_a,b_1_.nii"));
    free(s);
    remove("test_segment_a,b_0_.nii");

    MU_ASSERT("no CAT series beside a name without _GS_6class",
              CAT_SegmentIOGsBeside("test_segment_0_GS.nii") == NULL);
    MU_ASSERT("... nor beside a series whose CAT templates are not there",
              CAT_SegmentIOGsBeside("test_segment_0_GS_6class.nii") == NULL);
    touch_file("test_segment_0_GS.nii", "x");
    s = CAT_SegmentIOGsBeside("test_segment_0_GS_6class.nii");
    MU_ASSERT("the CAT series beside a six-class one", s && !strcmp(s, "test_segment_0_GS.nii"));
    free(s);
    remove("test_segment_0_GS.nii");
    touch_file("test_segment_GS.nii", "x");
    MU_ASSERT("a name without _0_ stands for no series",
              CAT_SegmentIOGsBeside("test_segment_GS_6class.nii") == NULL);
    remove("test_segment_GS.nii");
}

/** \brief A header of nx x ny x nz voxels of vox mm with an sform that starts at x0. */
static nifti_image *
grid_header(int nx, int ny, int nz, float vox, float x0)
{
    nifti_image *h = nifti_simple_init_nim();

    h->nx = h->dim[1] = nx;
    h->ny = h->dim[2] = ny;
    h->nz = h->dim[3] = nz;
    h->nvox = (size_t)nx * ny * nz;
    h->dx = h->dy = h->dz = h->pixdim[1] = h->pixdim[2] = h->pixdim[3] = vox;
    memset(&h->sto_xyz, 0, sizeof(h->sto_xyz));
    h->sto_xyz.m[0][0] = h->sto_xyz.m[1][1] = h->sto_xyz.m[2][2] = vox;
    h->sto_xyz.m[0][3] = x0;
    h->sto_xyz.m[3][3] = 1.0f;
    h->sto_ijk = nifti_mat44_inverse(h->sto_xyz);
    h->sform_code = NIFTI_XFORM_SCANNER_ANAT;
    return h;
}

/* Two volumes lie on one grid if their voxels do, not if they have as many. */
static void
test_io_grid(void)
{
    nifti_image *a = grid_header(10, 12, 8, 2.0f, -9.0f), *b = grid_header(10, 12, 8, 2.0f, -9.0f);
    nifti_image *c = grid_header(10, 12, 9, 2.0f, -9.0f);
    double vox[3];

    MU_ASSERT("the same grid", CAT_SegmentIOSameGrid(a, b) == 0);
    MU_ASSERT("other dimensions", CAT_SegmentIOSameGrid(a, c) == 1);
    MU_ASSERT("no header is no grid", CAT_SegmentIOSameGrid(a, NULL) == 1);
    b->sto_xyz.m[0][3] = -9.0f + 0.8f;
    MU_ASSERT("less than half a voxel apart is the same grid", CAT_SegmentIOSameGrid(a, b) == 0);
    b->sto_xyz.m[0][3] = -9.0f + 1.2f;
    MU_ASSERT("more than half a voxel apart is not", CAT_SegmentIOSameGrid(a, b) == 2);
    /* the same voxels stored from right to left */
    b->sto_xyz.m[0][0] = -2.0f;
    b->sto_xyz.m[0][3] = 9.0f;
    MU_ASSERT("a mirrored storage is another grid", CAT_SegmentIOSameGrid(a, b) == 2);
    b->sform_code = b->qform_code = 0;
    MU_ASSERT("a volume without world matrix is compared by its dimensions",
              CAT_SegmentIOSameGrid(a, b) == 0 && CAT_SegmentIOSameGrid(b, a) == 0);

    a->dx = a->pixdim[1] = -2.0f;
    MU_ASSERT("a voxel size is a length",
              CAT_SegmentIOVoxelSize(a, vox) == 0 && vox[0] == 2.0 && vox[1] == 2.0 && vox[2] == 2.0);
    a->dz = a->pixdim[3] = 3.0f;
    MU_ASSERT("a header whose matrix says another size is reported",
              CAT_SegmentIOVoxelSize(a, vox) == 1 && vox[2] == 3.0);
    a->sform_code = 0;
    MU_ASSERT("... not without a matrix", CAT_SegmentIOVoxelSize(a, vox) == 0);

    a->cal_min = 10.0f;
    a->cal_max = 4095.0f;
    a->slice_start = 2;
    a->slice_end = 40;
    a->slice_code = NIFTI_SLICE_SEQ_INC;
    a->slice_duration = 0.05f;
    CAT_SegmentIODerivedHeader(a);
    MU_ASSERT("a derived volume has no display range and no slice timing of its source",
              a->cal_min == 0.0f && a->cal_max == 0.0f && a->slice_start == 0 &&
                  a->slice_end == 0 && a->slice_code == 0 && a->slice_duration == 0.0f);
    CAT_SegmentIODerivedHeader(NULL);
    nifti_image_free(a);
    nifti_image_free(b);
    nifti_image_free(c);
}

/* An output is checked before the work, and the check changes no file. */
static void
test_io_outputs(void)
{
    MU_ASSERT("an output needs a name", CAT_SegmentIOCheckOutput(NULL, 1) == 1 &&
                                            CAT_SegmentIOCheckOutput("", 0) == 1);
    MU_ASSERT("a volume into a missing folder cannot be written",
              CAT_SegmentIOCheckOutput("no_such_directory/x.nii", 1) == 1);
    MU_ASSERT("a report neither", CAT_SegmentIOCheckOutput("no_such_directory/x.json", 0) == 1);
    MU_ASSERT("a volume needs a NIfTI name",
              CAT_SegmentIOCheckOutput("test_segment_out.txt", 1) == 1);
    MU_ASSERT("... and the check left no file", file_size("test_segment_out.txt") < 0);
    MU_ASSERT("a volume here can be written",
              CAT_SegmentIOCheckOutput("test_segment_out.nii", 1) == 0);
    MU_ASSERT("... and the check left no file", file_size("test_segment_out.nii") < 0);
    MU_ASSERT("a pair too", CAT_SegmentIOCheckOutput("test_segment_out.img", 1) == 0 &&
                                file_size("test_segment_out.img") < 0 &&
                                file_size("test_segment_out.hdr") < 0);
    MU_ASSERT("a compressed one too", CAT_SegmentIOCheckOutput("test_segment_out.nii.gz", 1) == 0 &&
                                          file_size("test_segment_out.nii.gz") < 0);
    MU_ASSERT("a report here can be written",
              CAT_SegmentIOCheckOutput("test_segment_out.json", 0) == 0);
    MU_ASSERT("... and the check left no file", file_size("test_segment_out.json") < 0);
    touch_file("test_segment_out.json", "abc");
    touch_file("test_segment_out.nii", "abcd");
    MU_ASSERT("files that exist can be written",
              CAT_SegmentIOCheckOutput("test_segment_out.json", 0) == 0 &&
                  CAT_SegmentIOCheckOutput("test_segment_out.nii", 1) == 0);
    MU_ASSERT("... and are left as they are", file_size("test_segment_out.json") == 3 &&
                                                  file_size("test_segment_out.nii") == 4);
    remove("test_segment_out.json");
    remove("test_segment_out.nii");
}

/* The series reader checks what the tools used to check each in its own way. */
static void
test_io_series(void)
{
    static const char *const names[5] = {"test_segment_s_0_.nii", "test_segment_s_1_.nii",
                                         "test_segment_s_2_.nii", "test_segment_s_3_.nii",
                                         "test_segment_s_4_.nii"};
    const char *const one[1] = {names[0]};
    const char *const list[1] = {"test_segment_s_0_.nii,test_segment_s_1_.nii,"
                                 "test_segment_s_2_.nii,test_segment_s_3_.nii,"
                                 "test_segment_s_4_.nii"};
    const float *tpl[5];
    nifti_image *hdr = grid_header(6, 5, 4, 2.0f, -5.0f), *first = NULL, *other;
    int dims[3] = {6, 5, 4}, td[3], k, rc;
    double vox[3] = {2.0, 2.0, 2.0}, tm[16], shifted[16];
    float data[2 * 120], iy[3 * 120], *back;
    size_t i;

    for (i = 0; i < 240; i++)
        data[i] = (float)i;
    for (k = 0; k < 5; k++)
    {
        data[0] = (float)(100 + k);
        MU_ASSERT("a template of the series is written",
                  write_nifti_float_4d(names[k], data, DT_FLOAT32, 1.0, dims, 2, vox, hdr));
    }

    rc = CAT_SegmentIOReadSeries(one, 1, 5, 2, 0, tpl, td, tm, &first, 0, NULL);
    MU_ASSERT("a series is read from its first name", rc == 0 && first != NULL);
    if (!rc)
    {
        MU_ASSERT("... with its grid",
                  td[0] == 6 && td[1] == 5 && td[2] == 4 && tm[0] == 2.0 && tm[3] == -5.0);
        MU_ASSERT("... every level from its own file",
                  tpl[0][0] == 100.0f && tpl[3][0] == 103.0f && tpl[4][239] == 239.0f);
        for (k = 0; k < 5; k++)
            free((void *)tpl[k]);
        nifti_image_free(first);
    }
    rc = CAT_SegmentIOReadSeries(list, 1, 5, 2, 2, tpl, td, tm, NULL, 0, NULL);
    MU_ASSERT("... from a list of names", rc == 0 && tpl[2][0] == 102.0f);
    if (!rc)
        for (k = 0; k < 5; k++)
            free((void *)tpl[k]);
    rc = CAT_SegmentIOReadSeries(names, 5, 5, 2, 2, tpl, td, tm, NULL, 0, NULL);
    MU_ASSERT("... and from all of its names", rc == 0 && tpl[1][0] == 101.0f);
    if (!rc)
        for (k = 0; k < 5; k++)
            free((void *)tpl[k]);

    tpl[0] = data;
    MU_ASSERT("templates with too few volumes are refused",
              CAT_SegmentIOReadSeries(one, 1, 5, 6, 6, tpl, td, tm, &first, 0, NULL) == 1);
    MU_ASSERT("... and nothing is left to free", tpl[0] == NULL && tpl[4] == NULL && first == NULL);
    MU_ASSERT("templates with too many volumes too",
              CAT_SegmentIOReadSeries(one, 1, 5, 1, 1, tpl, td, tm, NULL, 0, NULL) == 1);
    MU_ASSERT("two names are neither one nor all",
              CAT_SegmentIOReadSeries(names, 2, 5, 2, 0, tpl, td, tm, NULL, 0, NULL) == 1);
    {
        const char *const none[1] = {"test_segment_s.nii"};

        MU_ASSERT("a name that is no series is refused",
                  CAT_SegmentIOReadSeries(none, 1, 5, 2, 0, tpl, td, tm, NULL, 0, NULL) == 1);
    }

    /* a grid that is given: the same dimensions somewhere else are refused */
    memcpy(shifted, tm, sizeof(shifted));
    shifted[3] += 2.0;
    MU_ASSERT("a series on the given grid",
              CAT_SegmentIOReadSeries(one, 1, 5, 2, 0, tpl, td, tm, NULL, 1, NULL) == 0);
    for (k = 0; k < 5; k++)
        free((void *)tpl[k]);
    MU_ASSERT("a series beside the given grid is refused",
              CAT_SegmentIOReadSeries(one, 1, 5, 2, 0, tpl, td, shifted, NULL, 1, NULL) == 1);

    /* one level on another grid */
    other = grid_header(6, 5, 4, 2.0f, -3.0f);
    MU_ASSERT("a shifted level is written",
              write_nifti_float_4d(names[3], data, DT_FLOAT32, 1.0, dims, 2, vox, other));
    MU_ASSERT("a level beside the grid of the series is refused",
              CAT_SegmentIOReadSeries(one, 1, 5, 2, 0, tpl, td, tm, NULL, 0, NULL) == 1);
    MU_ASSERT("... and nothing is left to free", tpl[0] == NULL && tpl[2] == NULL);
    nifti_image_free(other);

    /* the inverse deformation */
    for (i = 0; i < 360; i++)
        iy[i] = 1.0f + (float)i;
    iy[7] = iy[120 + 7] = iy[240 + 7] = 0.0f; /* a voxel without a position, as it is read */
    iy[9] = 0.0f;                             /* a position on a plane through the origin */
    MU_ASSERT("a deformation is written",
              write_nifti_float_4d("test_segment_iy.nii", iy, DT_FLOAT32, 1.0, dims, 3, vox, hdr));
    back = CAT_SegmentIOReadInverseDeformation("test_segment_iy.nii", hdr, "the image");
    MU_ASSERT("... and read", back != NULL);
    if (back)
    {
        MU_ASSERT("a voxel without a position is not finite",
                  isnan(back[7]) && isnan(back[120 + 7]) && isnan(back[240 + 7]));
        MU_ASSERT("every other one is kept",
                  back[9] == 0.0f && back[120 + 9] == iy[120 + 9] && back[359] == iy[359]);
        free(back);
    }
    other = grid_header(6, 5, 4, 2.0f, 20.0f);
    MU_ASSERT("a deformation of another grid is refused",
              CAT_SegmentIOReadInverseDeformation("test_segment_iy.nii", other, NULL) == NULL);
    nifti_image_free(other);
    MU_ASSERT("a file with two volumes is no deformation",
              CAT_SegmentIOReadInverseDeformation(names[0], hdr, NULL) == NULL);
    MU_ASSERT("a missing file neither",
              CAT_SegmentIOReadInverseDeformation("test_segment_none.nii", hdr, NULL) == NULL);

    for (k = 0; k < 5; k++)
        remove(names[k]);
    remove("test_segment_iy.nii");
    nifti_image_free(hdr);
}

/* ------------------------------------------------------------------ */
/* Tissue maps on the template grid                                    */
/* ------------------------------------------------------------------ */

/* c = a * b, row-major 4x4 */
static void
mul44(const double a[16], const double b[16], double c[16])
{
    int r, k, j;

    for (r = 0; r < 4; r++)
        for (j = 0; j < 4; j++)
        {
            c[4 * r + j] = 0.0;
            for (k = 0; k < 4; k++)
                c[4 * r + j] += a[4 * r + k] * b[4 * k + j];
        }
}

/*
 * An image of 2 x 2 x 2.5 mm stored with x mirrored, a template of 1.5 mm
 * and an affine registration that rotates, zooms by 1.1 and shifts.  The
 * mapping from template voxels to image voxels is known in closed form, so
 * the affine map of a linear function is known exactly, a deformation that
 * is this affine must give the same map, and modulation must preserve the
 * volume of a ball.
 */
static void
test_template_maps(void)
{
    const int d[3] = {24, 28, 26}, td[3] = {64, 72, 68};
    const double mat[16] = {-2.0, 0, 0, 23.0, 0, 2.0, 0, -27.0, 0, 0, 2.5, -31.0, 0, 0, 0, 1};
    const double tmat[16] = {1.5, 0, 0, -47.0, 0, 1.5, 0, -53.0, 0, 0, 1.5, -50.0, 0, 0, 0, 1};
    const double ca = cos(0.2), sa = sin(0.2), zoom = 1.1;
    /* image mm -> template mm: rotation about z, zoom, shift */
    const double aff[16] = {zoom * ca, -zoom * sa, 0, 3.0, zoom * sa, zoom * ca, 0, -2.0,
                            0,         0,          zoom, 1.5, 0, 0, 0, 1};
    const double iaff[16] = {ca / zoom, sa / zoom, 0, 0, -sa / zoom, ca / zoom, 0, 0,
                             0,         0,         1.0 / zoom, 0, 0, 0, 0, 1};
    const size_t n = (size_t)d[0] * d[1] * d[2], nt = (size_t)td[0] * td[1] * td[2];
    float *lin = (float *)malloc(sizeof(float) * n), *ball = (float *)malloc(sizeof(float) * n);
    float *y = (float *)malloc(sizeof(float) * 3 * nt), *jac = (float *)malloc(sizeof(float) * nt);
    float *ra = (float *)malloc(sizeof(float) * nt), *wa = (float *)malloc(sizeof(float) * nt);
    float *mw = (float *)malloc(sizeof(float) * nt);
    double imat[16], ia[16], tm[16], m[16], err = 0.0, werr = 0.0, merr = 0.0, outside = 0.0;
    double vin = 0.0, vout = 0.0, jdet;
    const double singular[16] = {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    int x, yy, z, k, inside_n = 0;
    size_t i = 0, t = 0;

    /* the inverse affine, translation included: shift back, then iaff */
    memcpy(ia, iaff, sizeof(ia));
    for (k = 0; k < 3; k++)
        ia[4 * k + 3] = -(iaff[4 * k] * aff[3] + iaff[4 * k + 1] * aff[7] + iaff[4 * k + 2] * aff[11]);
    /* image voxel -> mm is mat; its inverse */
    memset(imat, 0, sizeof(imat));
    imat[0] = -0.5;
    imat[3] = 11.5;
    imat[5] = 0.5;
    imat[7] = 13.5;
    imat[10] = 0.4;
    imat[11] = 12.4;
    imat[15] = 1.0;
    mul44(ia, tmat, tm);
    mul44(imat, tm, m); /* template voxel -> image voxel */
    jdet = m[0] * (m[5] * m[10] - m[6] * m[9]) - m[1] * (m[4] * m[10] - m[6] * m[8]) +
           m[2] * (m[4] * m[9] - m[5] * m[8]);

    /* a linear function of the image's mm, and a smooth ball */
    for (z = 0; z < d[2]; z++)
        for (yy = 0; yy < d[1]; yy++)
            for (x = 0; x < d[0]; x++, i++)
            {
                const double wx = -2.0 * x + 23.0, wy = 2.0 * yy - 27.0, wz = 2.5 * z - 31.0;
                const double r = sqrt(wx * wx + wy * wy + wz * wz);

                lin[i] = (float)(0.5 + 0.01 * wx + 0.02 * wy - 0.005 * wz);
                ball[i] = (float)(0.5 * (1.0 - tanh((r - 16.0) / 2.0)));
                vin += ball[i] * 2.0 * 2.0 * 2.5;
            }
    for (z = 0; z < td[2]; z++)
        for (yy = 0; yy < td[1]; yy++)
            for (x = 0; x < td[0]; x++, t++)
            {
                for (k = 0; k < 3; k++)
                    y[k * nt + t] =
                        (float)(m[4 * k] * x + m[4 * k + 1] * yy + m[4 * k + 2] * z + m[4 * k + 3]);
                jac[t] = (float)jdet;
            }

    MU_ASSERT("the affine map runs", CAT_SegmentAffine(lin, d, mat, aff, td, tmat, ra) == 0);
    MU_ASSERT("the warped map runs", CAT_SegmentWarp(lin, d, mat, y, NULL, td, tmat, wa) == 0);
    for (t = 0; t < nt; t++)
    {
        const double p[3] = {y[t], y[nt + t], y[2 * nt + t]};

        if (p[0] >= 0 && p[0] <= d[0] - 1 && p[1] >= 0 && p[1] <= d[1] - 1 && p[2] >= 0 &&
            p[2] <= d[2] - 1)
        {
            /* the function at the image mm of that position */
            const double wx = -2.0 * p[0] + 23.0, wy = 2.0 * p[1] - 27.0, wz = 2.5 * p[2] - 31.0;
            const double e = fabs(ra[t] - (0.5 + 0.01 * wx + 0.02 * wy - 0.005 * wz));

            if (e > err) err = e;
            inside_n++;
        }
        else if (p[0] < -0.1 || p[0] > d[0] - 0.9 || p[1] < -0.1 || p[1] > d[1] - 0.9 ||
                 p[2] < -0.1 || p[2] > d[2] - 0.9)
            outside += fabs(ra[t]);
        if (fabs(wa[t] - ra[t]) > werr) werr = fabs(wa[t] - ra[t]);
    }
    MU_ASSERT("the image lies in the template's field of view", inside_n > 1000);
    MU_ASSERT("the affine map is the function at the registered position", err < 1e-5);
    MU_ASSERT("it is 0 outside the image", outside == 0.0);
    MU_ASSERT("a deformation that is the affine gives the affine map", werr < 1e-5);

    /* modulated: times |det of the registration| = image volume per template volume */
    MU_ASSERT("the modulated map runs", CAT_SegmentWarp(lin, d, mat, y, jac, td, tmat, mw) == 0);
    for (t = 0; t < nt; t++)
    {
        const double e = fabs(mw[t] - wa[t] / (zoom * zoom * zoom));

        if (e > merr) merr = e;
    }
    MU_ASSERT("modulation divides by the zoom of the registration", merr < 1e-5);
    t = (size_t)(td[0] / 2) + (size_t)td[0] * ((size_t)(td[1] / 2) + (size_t)td[1] * (td[2] / 2));
    MU_ASSERT("the mirrored axes do not flip its sign", mw[t] > 0.0f && jdet < 0.0);
    MU_ASSERT("the modulated ball runs", CAT_SegmentWarp(ball, d, mat, y, jac, td, tmat, mw) == 0);
    for (t = 0; t < nt; t++)
        vout += mw[t] * 1.5 * 1.5 * 1.5;
    printf("  modulated ball: %.1f of %.1f mm^3\n", vout, vin);
    MU_ASSERT("modulation keeps the volume", fabs(vout - vin) < 0.01 * vin);

    MU_ASSERT("no map is rejected", CAT_SegmentWarp(NULL, d, mat, y, jac, td, tmat, mw) == 1);
    MU_ASSERT("no deformation is rejected",
              CAT_SegmentWarp(lin, d, mat, NULL, jac, td, tmat, mw) == 1);
    MU_ASSERT("a singular template matrix is rejected with modulation",
              CAT_SegmentWarp(lin, d, mat, y, jac, td, singular, mw) == 1);
    MU_ASSERT("a singular affine is rejected",
              CAT_SegmentAffine(lin, d, mat, singular, td, tmat, ra) == 1);
    MU_ASSERT("no affine is rejected", CAT_SegmentAffine(lin, d, mat, NULL, td, tmat, ra) == 1);

    free(lin);
    free(ball);
    free(y);
    free(jac);
    free(ra);
    free(wa);
    free(mw);
}

int
main(void)
{
    MU_RUN_TEST(test_template_maps);
    MU_RUN_TEST(test_amap_arguments);
    MU_RUN_TEST(test_amap_recovers);
    MU_RUN_TEST(test_amap_limit);
    MU_RUN_TEST(test_amap_nodata);
    MU_RUN_TEST(test_amap_field_of_view);
    MU_RUN_TEST(test_chain_arguments);
    MU_RUN_TEST(test_chain);
    MU_RUN_TEST(test_chain_without_atlas);
    MU_RUN_TEST(test_chain_mask);
    MU_RUN_TEST(test_chain_grid);
    MU_RUN_TEST(test_io_writers);
    MU_RUN_TEST(test_io_names);
    MU_RUN_TEST(test_io_grid);
    MU_RUN_TEST(test_io_outputs);
    MU_RUN_TEST(test_io_series);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
