/*
 * Unit tests for CAT_NoncorticalGm.c: grey matter that is a partial volume of
 * white matter and CSF.
 *
 * The brain is a ball: a ventricle of 8 mm with a film of grey matter 1 mm
 * thick around it, white matter to 28 mm, 3 mm of cortex and CSF to 34 mm.
 * The film has to be found.  The cortex lies between white matter and CSF
 * too, and must not be.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "minunit.h"
#include "CAT_NoncorticalGm.h"

#define BN 80
#define BV ((size_t)BN * BN * BN)

static const int bd[3] = {BN, BN, BN};
static const double vox1[3] = {1.0, 1.0, 1.0};

/** \brief Distance in mm of voxel i from the centre of the ball. */
static double
radius(size_t i)
{
    const double c = 0.5 * (BN - 1);
    const double x = (double)(i % BN) - c, y = (double)(i / BN % BN) - c;
    const double z = (double)(i / BN / BN) - c;

    return sqrt(x * x + y * y + z * z);
}

static int
in_film(size_t i)
{
    return radius(i) >= 8.0 && radius(i) < 9.0;
}

static int
in_cortex(size_t i)
{
    return radius(i) >= 28.0 && radius(i) < 31.0;
}

static float *
phantom(void)
{
    float *label = (float *)malloc(sizeof(float) * BV);
    size_t i;

    for (i = 0; i < BV; i++)
    {
        const double r = radius(i);

        label[i] = in_film(i) || in_cortex(i) ? 2.0f
                   : (r < 8.0)                ? 1.0f
                   : (r < 28.0)               ? 3.0f
                   : (r < 34.0)               ? 1.0f
                                              : 0.0f;
    }
    return label;
}

/** \brief The film is found, the cortex is not, although the region names it. */
static void
test_film_and_cortex(void)
{
    float *label = phantom();
    unsigned char *region = (unsigned char *)malloc(BV), *mask = (unsigned char *)malloc(BV);
    size_t i, film = 0, cortex = 0, other = 0, all = 0;
    double ml = -1.0;

    memset(region, 1, BV);
    MU_ASSERT("runs", CAT_NoncorticalGm(label, region, bd, vox1, mask, &ml) == 0);
    for (i = 0; i < BV; i++)
    {
        all += in_film(i);
        film += in_film(i) && mask[i];
        cortex += in_cortex(i) && mask[i];
        other += !in_film(i) && !in_cortex(i) && mask[i];
    }
    MU_ASSERT("the film around the ventricle is found", film > 0.9 * all);
    MU_ASSERT("the cortex is not", cortex == 0);
    MU_ASSERT("only grey matter is", other == 0);
    MU_ASSERT("the volume is theirs", fabs(ml - film / 1000.0) < 1e-9);
    free(label);
    free(region);
    free(mask);
}

/** \brief Nothing further than 1.5 mm (2 voxels here) from the region, and no
 *         group of less than 20 mm^3. */
static void
test_region_and_small_groups(void)
{
    float *label = phantom();
    unsigned char *region = (unsigned char *)calloc(BV, 1), *mask = (unsigned char *)malloc(BV);
    size_t i, found = 0, beyond = 0;

    for (i = 0; i < BV; i++)
        region[i] = i % BN < BN / 2;
    MU_ASSERT("runs", CAT_NoncorticalGm(label, region, bd, vox1, mask, NULL) == 0);
    for (i = 0; i < BV; i++)
    {
        found += mask[i];
        beyond += mask[i] && i % BN >= BN / 2 + 2;
    }
    MU_ASSERT("found in the region", found > 0);
    MU_ASSERT("not beyond its margin", beyond == 0);

    /* a region of one voxel on the film: 5 x 5 x 5 voxels hold 25 or so of
       it; a corner of the film less than 20 */
    memset(region, 0, BV);
    region[(BN / 2 + 10) + (size_t)BN * (BN / 2 + 2 + (size_t)BN * (BN / 2 + 2))] = 1;
    MU_ASSERT("runs", CAT_NoncorticalGm(label, region, bd, vox1, mask, NULL) == 0);
    for (i = 0, found = 0; i < BV; i++)
        found += mask[i];
    MU_ASSERT("a small group is left out", found == 0);
    free(label);
    free(region);
    free(mask);
}

/** \brief The rule voxel by voxel on noise, where every border counts: voxels
 *         of 3 mm, so that the cube has 3^3 of them and no group is small. */
static void
test_against_the_definition(void)
{
    enum { NX = 9, NY = 7, NZ = 6, N = NX * NY * NZ };
    const int d[3] = {NX, NY, NZ};
    const double vox[3] = {3.0, 3.1, 3.2};
    float label[N];
    unsigned char region[N], mask[N];
    int i, x, y, z, k, wrong = 0, found = 0;

    srand(3);
    for (i = 0; i < N; i++)
    {
        const int r = rand() % 10;

        label[i] = (r < 4) ? 1.0f : (r < 6) ? 2.0f : 3.0f;
        region[i] = rand() % 40 == 0;
    }
    MU_ASSERT("runs", CAT_NoncorticalGm(label, region, d, vox, mask, NULL) == 0);
    for (z = 0, i = 0; z < NZ; z++)
        for (y = 0; y < NY; y++)
            for (x = 0; x < NX; x++, i++)
            {
                int count[4] = {0, 0, 0, 0}, near_region = 0, want;

                for (k = 0; k < 27; k++)
                {
                    int p[3] = {x + k % 3 - 1, y + k / 3 % 3 - 1, z + k / 9 - 1}, a, inside = 1;

                    for (a = 0; a < 3; a++)
                    {
                        inside &= p[a] >= 0 && p[a] < d[a];
                        p[a] = (p[a] < 0) ? 0 : (p[a] >= d[a]) ? d[a] - 1 : p[a];
                    }
                    count[(int)label[p[0] + NX * (p[1] + NY * p[2])]]++;
                    near_region |= inside && region[p[0] + NX * (p[1] + NY * p[2])];
                }
                want = near_region && label[i] == 2.0f && count[1] > 0.12 * 27 &&
                       count[3] > 0.12 * 27 && count[2] < 0.55 * 27;
                wrong += want != mask[i];
                found += want;
            }
    MU_ASSERT("there is something to find", found > 5);
    MU_ASSERT("every voxel is as the definition has it", wrong == 0);
}

static void
test_atlas(void)
{
    const unsigned short in[] = {4, 11, 35, 44, 45, 49, 50, 51, 52, 61, 62};
    const unsigned short out[] = {0, 31, 32, 38, 39, 40, 41, 46, 47, 48, 59, 60, 71, 100, 207};
    unsigned char r[32];
    size_t i;

    CAT_NoncorticalGmRegion(in, sizeof(in) / sizeof(in[0]), r);
    for (i = 0; i < sizeof(in) / sizeof(in[0]); i++)
        MU_ASSERT("ventricles, brainstem, ventral DC and white matter", r[i] == 1);
    CAT_NoncorticalGmRegion(out, sizeof(out) / sizeof(out[0]), r);
    for (i = 0; i < sizeof(out) / sizeof(out[0]); i++)
        MU_ASSERT("no cortex, deep nuclei or cerebellum", r[i] == 0);
}

static void
test_arguments(void)
{
    const int d[3] = {1, 1, 1}, zero[3] = {1, 0, 1};
    const double bad[3] = {1.0, 0.0, 1.0};
    const float label = 2.0f;
    const unsigned char region = 1;
    unsigned char mask = 9;

    MU_ASSERT("no label", CAT_NoncorticalGm(NULL, &region, d, vox1, &mask, NULL) == 1);
    MU_ASSERT("no region", CAT_NoncorticalGm(&label, NULL, d, vox1, &mask, NULL) == 1);
    MU_ASSERT("no mask", CAT_NoncorticalGm(&label, &region, d, vox1, NULL, NULL) == 1);
    MU_ASSERT("no volume", CAT_NoncorticalGm(&label, &region, zero, vox1, &mask, NULL) == 1);
    MU_ASSERT("no voxel size", CAT_NoncorticalGm(&label, &region, d, bad, &mask, NULL) == 1);
    MU_ASSERT("one voxel", CAT_NoncorticalGm(&label, &region, d, vox1, &mask, NULL) == 0);
    MU_ASSERT("... is no partial volume", mask == 0);
}

int main(void)
{
    MU_RUN_TEST(test_film_and_cortex);
    MU_RUN_TEST(test_region_and_small_groups);
    MU_RUN_TEST(test_against_the_definition);
    MU_RUN_TEST(test_atlas);
    MU_RUN_TEST(test_arguments);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
