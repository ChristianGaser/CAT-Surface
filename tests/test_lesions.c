/*
 * Unit tests for CAT_Lesions.c: white matter hyperintensities.
 *
 * The brain is a ball of 1 mm voxels: white matter to 30 mm, 4 mm of cortex and
 * CSF to 38 mm.  The label map calls all of the inner ball white matter; the
 * image is as dark as grey matter in a lesion of 4 mm radius, in one of 12 mm,
 * and in a single voxel.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "minunit.h"
#include "CAT_Lesions.h"

#define BN 80
#define BV ((size_t)BN * BN * BN)

static const int bd[3] = {BN, BN, BN};
static const double vox[3] = {1.0, 1.0, 1.0};

typedef struct
{
    float *src, *label, *atlas, *prob, *signal;
    unsigned char *lesion; /* 1 the small one, 2 the large one, 3 the voxel */
} Brain;

/** \brief Distance of voxel i from a point in mm; 0 is the centre of the ball. */
static double
distance(size_t i, double x, double y, double z)
{
    const double c = 0.5 * (BN - 1);

    x -= (double)(i % BN) - c;
    y -= (double)(i / BN % BN) - c;
    z -= (double)(i / BN / BN) - c;
    return sqrt(x * x + y * y + z * z);
}

static Brain
brain(void)
{
    Brain b;
    size_t i;

    b.src = (float *)malloc(sizeof(float) * BV);
    b.label = (float *)malloc(sizeof(float) * BV);
    b.atlas = (float *)malloc(sizeof(float) * BV);
    b.prob = (float *)malloc(sizeof(float) * BV);
    b.signal = (float *)malloc(sizeof(float) * BV);
    b.lesion = (unsigned char *)calloc(BV, 1);
    for (i = 0; i < BV; i++)
    {
        const double r = distance(i, 0.0, 0.0, 0.0);

        b.label[i] = (r < 30.0) ? 3.0f : (r < 34.0) ? 2.0f : (r < 38.0) ? 1.0f : 0.0f;
        b.atlas[i] = 7.0f; /* any scale */
        if (distance(i, 18.0, 0.0, 0.0) < 4.0)
            b.lesion[i] = 1;
        else if (distance(i, -8.0, 0.0, 0.0) < 12.0)
            b.lesion[i] = 2;
        else if (distance(i, 0.5, 18.5, 0.5) < 0.5)
            b.lesion[i] = 3;
        b.src[i] = (b.lesion[i] ? 2.0f : b.label[i]) / 3.0f;
    }
    return b;
}

static void
brain_free(Brain *b)
{
    free(b->src);
    free(b->label);
    free(b->atlas);
    free(b->prob);
    free(b->signal);
    free(b->lesion);
}

/** \brief Share of the voxels of a lesion (0: of what is none) that were found. */
static double
found(const Brain *b, int which)
{
    double n = 0.0, hit = 0.0;
    size_t i;

    for (i = 0; i < BV; i++)
        if (b->lesion[i] == which)
        {
            n += 1.0;
            hit += b->prob[i] > 0.0f;
        }
    return hit / n;
}

/** \brief Lesions of either size are found whole; a dark voxel is none. */
static void
test_found(void)
{
    Brain b = brain();
    double ml = -1.0, n = 0.0;
    int range = 1;
    size_t i;

    MU_ASSERT("runs", CAT_Lesions(b.src, b.label, b.atlas, NULL, bd, vox, b.prob, b.signal, &ml) == 0);
    MU_ASSERT("the small lesion, but for its edge", found(&b, 1) > 0.9);
    MU_ASSERT("the large one, its centre as well", found(&b, 2) > 0.98);
    MU_ASSERT("the single voxel is noise", found(&b, 3) == 0.0);
    MU_ASSERT("nothing else", found(&b, 0) < 0.0005);
    for (i = 0; i < BV; i++)
    {
        n += b.prob[i] > 0.0f;
        range = range && b.prob[i] >= 0.0f && b.prob[i] <= 1.0f;
    }
    MU_ASSERT("the volume", fabs(ml - n / 1000.0) < 1e-9);
    MU_ASSERT("probabilities", range);
    for (i = 0; i < BV; i++)
        MU_ASSERT("the signal is not known outside the white matter",
                  distance(i, 0.0, 0.0, 0.0) < 30.0 || isnan(b.signal[i]));
    brain_free(&b);
}

/** \brief What the atlas knows shifts the probability, and exclude rules it out. */
static void
test_atlas_and_exclude(void)
{
    Brain b = brain();
    unsigned char *exclude = (unsigned char *)calloc(BV, 1);
    float *known = (float *)malloc(sizeof(float) * BV);
    size_t i, at = (BN / 2 * (size_t)BN + BN / 2) * BN + BN / 2 + 17; /* in the small lesion */

    for (i = 0; i < BV; i++) /* a weaker contrast, which leaves a doubt */
        if (b.lesion[i])
            b.src[i] = 2.75f / 3.0f;
    CAT_Lesions(b.src, b.label, b.atlas, NULL, bd, vox, known, NULL, NULL);
    for (i = 0; i < BV; i++)
        if (b.lesion[i] == 1)
            b.atlas[i] = 1.0f;
    CAT_Lesions(b.src, b.label, b.atlas, NULL, bd, vox, b.prob, NULL, NULL);
    MU_ASSERT("less likely where there is seldom one", known[at] > 0.8f && b.prob[at] < 0.8f * known[at]);
    for (i = 0; i < BV; i++)
        exclude[i] = b.lesion[i] == 2;
    CAT_Lesions(b.src, b.label, b.atlas, exclude, bd, vox, b.prob, NULL, NULL);
    MU_ASSERT("an excluded lesion is not looked for", found(&b, 2) == 0.0 && found(&b, 1) > 0.5);
    free(exclude);
    free(known);
    brain_free(&b);
}

/** \brief A brain without lesions, one without white matter, and bad input. */
static void
test_input(void)
{
    const double bad[3] = {1.0, 0.0, 1.0};
    const unsigned short labels[4] = {0, 57, 62, 45};
    unsigned char exclude[4];
    Brain b = brain();
    double ml = -1.0;
    size_t i;

    for (i = 0; i < BV; i++)
        b.src[i] = b.label[i] / 3.0f;
    MU_ASSERT("a healthy brain has none",
              CAT_Lesions(b.src, b.label, b.atlas, NULL, bd, vox, b.prob, NULL, &ml) == 0 && ml == 0.0);
    memset(b.label, 0, sizeof(float) * BV);
    MU_ASSERT("no brain neither",
              CAT_Lesions(b.src, b.label, b.atlas, NULL, bd, vox, b.prob, NULL, &ml) == 0 && ml == 0.0);
    MU_ASSERT("no atlas", CAT_Lesions(b.src, b.label, NULL, NULL, bd, vox, b.prob, NULL, NULL) == 1);
    MU_ASSERT("no voxel size",
              CAT_Lesions(b.src, b.label, b.atlas, NULL, bd, bad, b.prob, NULL, NULL) == 1);
    CAT_LesionsExclude(labels, 4, exclude);
    MU_ASSERT("putamen and ventral diencephalon, not white matter",
              !exclude[0] && exclude[1] && exclude[2] && !exclude[3]);
    brain_free(&b);
}

int main(void)
{
    MU_RUN_TEST(test_found);
    MU_RUN_TEST(test_atlas_and_exclude);
    MU_RUN_TEST(test_input);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
