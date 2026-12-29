/*
 * Unit tests for CAT_Vessels.c: blood vessels labelled as brain tissue.
 *
 * The brain is a ball of 0.5 mm voxels: white matter to 14 mm, 3 mm of cortex
 * and CSF to 26 mm.  Two tubes run through the CSF: an artery brighter than
 * white matter and labelled so, and a sinus as bright as grey matter and
 * labelled so.  The atlas knows both places.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "minunit.h"
#include "CAT_Vessels.h"

#define BN 112
#define BV ((size_t)BN * BN * BN)

static const int bd[3] = {BN, BN, BN};
static const double vox[3] = {0.5, 0.5, 0.5};

typedef struct
{
    float *src, *label, *atlas;
    unsigned char *tube; /* 1 the artery, 2 the sinus */
    unsigned char *mask;
} Brain;

/** \brief Position of voxel i in mm from the centre of the ball. */
static void
position(size_t i, double p[3])
{
    const double c = 0.5 * (BN - 1);

    p[0] = 0.5 * ((double)(i % BN) - c);
    p[1] = 0.5 * ((double)(i / BN % BN) - c);
    p[2] = 0.5 * ((double)(i / BN / BN) - c);
}

/** \brief The brain; known: how often the atlas saw a vessel in the tubes. */
static Brain
brain(float known)
{
    Brain b;
    size_t i;

    b.src = (float *)malloc(sizeof(float) * BV);
    b.label = (float *)malloc(sizeof(float) * BV);
    b.atlas = (float *)malloc(sizeof(float) * BV);
    b.tube = (unsigned char *)calloc(BV, 1);
    b.mask = (unsigned char *)malloc(BV);
    for (i = 0; i < BV; i++)
    {
        double p[3], r;

        position(i, p);
        r = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        b.label[i] = (r < 14.0) ? 3.0f : (r < 17.0) ? 2.0f : (r < 26.0) ? 1.0f : 0.0f;
        b.src[i] = b.label[i] / 3.0f;
        b.atlas[i] = 0.0f;
        if (fabs(p[2]) > 8.0)
            continue;
        if (hypot(p[0] - 21.0, p[1]) < 1.5)
        {
            b.tube[i] = 1;
            b.label[i] = 3.0f;
            b.src[i] = 1.3f;
        }
        else if (hypot(p[0] + 21.5, p[1]) < 3.0)
        {
            b.tube[i] = 2;
            b.label[i] = 2.0f;
            b.src[i] = 0.62f;
        }
        if (b.tube[i])
            b.atlas[i] = known;
    }
    return b;
}

static void
brain_free(Brain *b)
{
    free(b->src);
    free(b->label);
    free(b->atlas);
    free(b->tube);
    free(b->mask);
}

/** \brief Fraction of tube k in the mask, and with k 0 that of the brain
           besides the tubes, in voxels. */
static double
found(const Brain *b, int k)
{
    size_t i, all = 0, in = 0;

    for (i = 0; i < BV; i++)
        if (b->tube[i] == k)
        {
            all++;
            in += b->mask[i];
        }
    return k ? (double)in / (double)all : (double)in;
}

static void
test_artery_and_sinus(void)
{
    Brain b = brain(0.6f);
    CAT_VesselResult res = {-1.0, -1.0};
    size_t i, n = 0;

    MU_ASSERT("runs", CAT_Vessels(b.src, b.label, b.atlas, bd, vox, b.mask, &res) == 0);
    printf("  artery %.2f, sinus %.2f, elsewhere %.0f voxels; %.3f ml, %.3f of it WM\n",
           found(&b, 1), found(&b, 2), found(&b, 0), res.ml, res.wm_ml);
    MU_ASSERT("the bright artery is found", found(&b, 1) > 0.95);
    MU_ASSERT("the grey sinus is found", found(&b, 2) > 0.7);
    MU_ASSERT("the cortex and the white matter are not", found(&b, 0) == 0.0);
    for (i = 0; i < BV; i++)
        n += b.mask[i];
    MU_ASSERT("the volume is that of the mask", fabs(res.ml - n * 0.125 / 1000.0) < 1e-9);
    MU_ASSERT("and only the artery was white matter", res.wm_ml > 0.0 && res.wm_ml < 0.5 * res.ml);
    brain_free(&b);
}

/** \brief A vessel brighter than white matter needs no atlas, a grey one does. */
static void
test_unknown_to_the_atlas(void)
{
    Brain b = brain(0.0f);

    MU_ASSERT("runs", CAT_Vessels(b.src, b.label, b.atlas, bd, vox, b.mask, NULL) == 0);
    printf("  artery %.2f, sinus %.2f\n", found(&b, 1), found(&b, 2));
    MU_ASSERT("the bright artery is found", found(&b, 1) > 0.9);
    MU_ASSERT("the grey tissue stays", found(&b, 2) == 0.0);
    brain_free(&b);
}

/** \brief Cortex on white matter stays where the atlas saw a few vessels. */
static void
test_cortex_with_some_vessels(void)
{
    Brain b = brain(0.0f);
    size_t i;

    for (i = 0; i < BV; i++)
        b.atlas[i] = 0.05f;
    MU_ASSERT("runs", CAT_Vessels(b.src, b.label, b.atlas, bd, vox, b.mask, NULL) == 0);
    MU_ASSERT("nothing but the artery", found(&b, 0) == 0.0 && found(&b, 2) == 0.0);
    brain_free(&b);
}

/** \brief Values that are not finite, a group that is too small, bad input. */
static void
test_input(void)
{
    Brain b = brain(0.6f);
    const double bad[3] = {0.5, 0.0, 0.5};
    size_t i, n = 0;

    for (i = 0; i < BV; i++)
        if (b.label[i] == 0.0f)
            b.src[i] = NAN;
    MU_ASSERT("runs with NaN outside of the brain",
              CAT_Vessels(b.src, b.label, b.atlas, bd, vox, b.mask, NULL) == 0);
    MU_ASSERT("and finds the same", found(&b, 1) > 0.95 && found(&b, 0) == 0.0);
    for (i = 0; i < BV; i++) /* 1.5 mm of the artery are left: 11 mm^3 */
    {
        double p[3];

        position(i, p);
        if (b.tube[i] && (b.tube[i] == 2 || fabs(p[2]) > 0.75))
        {
            b.label[i] = 1.0f;
            b.src[i] = 1.0f / 3.0f;
        }
    }
    MU_ASSERT("runs", CAT_Vessels(b.src, b.label, b.atlas, bd, vox, b.mask, NULL) == 0);
    for (i = 0; i < BV; i++)
        n += b.mask[i];
    MU_ASSERT("a group of less than 20 mm^3 stays", n == 0);
    MU_ASSERT("no atlas", CAT_Vessels(b.src, b.label, NULL, bd, vox, b.mask, NULL) == 1);
    MU_ASSERT("no voxel size", CAT_Vessels(b.src, b.label, b.atlas, bd, bad, b.mask, NULL) == 1);
    brain_free(&b);
}

/** \brief The atlas is sampled where the deformation points to. */
static void
test_atlas_to_image(void)
{
    const int ad[3] = {3, 4, 5};
    const double w2v[16] = {0.5, 0, 0, 1, 0, 0.5, 0, 1, 0, 0, -0.5, 2, 0, 0, 0, 1};
    const float mm[3 * 4] = {0.0f, 1.0f, 2.0f, NAN, 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 1.0f, 40.0f, 0.0f};
    float atlas[60], out[4];
    int i;

    for (i = 0; i < 60; i++) /* linear, so that the interpolation is exact */
        atlas[i] = (float)(i % 3 + 10 * (i / 3 % 4) + 100 * (i / 12));
    CAT_VesselAtlasToImage(atlas, ad, w2v, mm, 4, out);
    MU_ASSERT("at a voxel", fabs(out[0] - 211.0) < 1e-4);
    MU_ASSERT("between voxels", fabs(out[1] - 166.5) < 1e-4);
    MU_ASSERT("0 outside", out[2] == 0.0f);
    MU_ASSERT("0 without a position", out[3] == 0.0f);
}

int main(void)
{
    MU_RUN_TEST(test_artery_and_sinus);
    MU_RUN_TEST(test_unknown_to_the_atlas);
    MU_RUN_TEST(test_cortex_with_some_vessels);
    MU_RUN_TEST(test_input);
    MU_RUN_TEST(test_atlas_to_image);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
