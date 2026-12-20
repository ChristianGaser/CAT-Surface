#include "minunit.h"
#include "CAT_Partition.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* phantom                                                             */
/* ------------------------------------------------------------------ */

#define NX 121
#define NY 100
#define NZ 100
#define NVOX (NX * NY * NZ)

static const int dims[3] = {NX, NY, NZ};
static const double vx05[3] = {0.5, 0.5, 0.5};
static const double vx10[3] = {1.0, 1.0, 1.0};

#define IDX(x, y, z) (((size_t)(z) * NY + (y)) * NX + (x))

static double
dist(int x, int y, int z, double cx, double cy, double cz)
{
    return sqrt((x - cx) * (x - cx) + (y - cy) * (y - cy) + (z - cz) * (z - cz));
}

/*
 * Two hemispheres, the left one at low x: balls of white matter (radius 15)
 * in a shell of cortex (to 20), joined across the midline by a bar of white
 * matter.  Each holds a ventricle of CSF (radius vent, of which the atlas
 * knows a radius of 2) and a thalamus of grey matter (radius 4).  Below them
 * a cerebellum and a brainstem.  With patch, the left hemisphere has a ball
 * of grey matter beside its ventricle that the atlas calls white matter and
 * the guard atlas cortex.  Atlas: aseg numbering; guard atlas: 100 and 101
 * for the cortex of the two sides.
 */
static void
phantom(float *label, unsigned short *aseg, unsigned short *nmm, double vent, int patch)
{
    int x, y, z, s;
    size_t i = 0;

    for (z = 0; z < NZ; z++)
    {
        for (y = 0; y < NY; y++)
        {
            for (x = 0; x < NX; x++, i++)
            {
                double l = 1.0, r;
                unsigned short a = 0, g = 0;

                for (s = 0; s < 2; s++)
                {
                    const double cx = s ? 82.0 : 38.0, vcx = s ? 78.0 : 42.0;

                    r = dist(x, y, z, cx, 50.0, 58.0);
                    if (r < 20.5)
                    {
                        if (r < 14.5)
                            l = 3.0;
                        else if (r < 15.5)
                            l = 3.0 - (r - 14.5);
                        else if (r < 19.5)
                            l = 2.0;
                        else
                            l = 2.0 - (r - 19.5);
                    }
                    if (r < 15.0)
                        a = (unsigned short)(s ? 41 : 2);
                    else if (r < 20.0)
                    {
                        a = (unsigned short)(s ? 42 : 3);
                        g = (unsigned short)(100 + s);
                    }
                    r = dist(x, y, z, vcx, 50.0, 62.0);
                    if (r < vent - 0.5)
                        l = 1.0;
                    else if (r < vent + 0.5 && 1.0 + 2.0 * (r - (vent - 0.5)) < l)
                        l = 1.0 + 2.0 * (r - (vent - 0.5));
                    if (r < 2.0)
                        a = (unsigned short)(s ? 43 : 4);
                    r = dist(x, y, z, cx, 50.0, 52.0);
                    if (r < 4.0)
                    {
                        l = 2.0;
                        a = (unsigned short)(s ? 49 : 10);
                    }
                }
                /* the bar across the midline */
                if (x >= 50 && x <= 70 && y >= 44 && y <= 56 && z >= 52 && z <= 64)
                {
                    l = 3.0;
                    a = (unsigned short)((x <= 60) ? 2 : 41);
                    g = 0;
                }
                /* cerebellum and brainstem */
                r = dist(x, y, z, 60.0, 50.0, 22.0);
                if (r < 10.5)
                {
                    l = (r < 6.0) ? 3.0 : ((r < 9.5) ? 2.0 : 2.0 - (r - 9.5));
                    if (r < 10.0)
                        a = (unsigned short)((x < 60) ? ((r < 6.0) ? 7 : 8) : ((r < 6.0) ? 46 : 47));
                }
                if (dist(x, y, z, 60.0, 50.0, 36.0) < 4.0)
                {
                    l = 3.0;
                    a = 16;
                }
                if (patch && dist(x, y, z, 42.0, 58.0, 62.0) < 3.0)
                {
                    l = 2.0;
                    a = 2;
                    g = 100;
                }
                label[i] = (float)l;
                aseg[i] = a;
                if (nmm)
                    nmm[i] = g;
            }
        }
    }
}

static unsigned short *
make_roles(const unsigned short *aseg, const unsigned short *nmm)
{
    unsigned short *roles = (unsigned short *)calloc(NVOX, sizeof(unsigned short));

    CAT_PartitionRolesAseg(aseg, NVOX, roles);
    if (nmm)
        CAT_PartitionRolesNmm(nmm, NVOX, roles);
    return roles;
}

/* ------------------------------------------------------------------ */
/* tests                                                               */
/* ------------------------------------------------------------------ */

static void
test_arguments(void)
{
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *lh = (float *)malloc(sizeof(float) * NVOX);
    unsigned short *aseg = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    unsigned short *roles;
    size_t i;

    phantom(label, aseg, NULL, 5.0, 0);
    roles = make_roles(aseg, NULL);
    MU_ASSERT("NULL label map is rejected",
              CAT_Partition(NULL, roles, dims, vx05, NULL, lh, NULL, NULL, NULL) == 1);
    MU_ASSERT("NULL roles are rejected",
              CAT_Partition(label, NULL, dims, vx05, NULL, lh, NULL, NULL, NULL) == 1);
    MU_ASSERT("runs without any output",
              CAT_Partition(label, roles, dims, vx05, NULL, NULL, NULL, NULL, NULL) == 0);
    /* an atlas without a right hemisphere */
    for (i = 0; i < NVOX; i++)
        roles[i] &= (unsigned short)~CAT_PART_RIGHT;
    MU_ASSERT("an atlas without one of the sides is reported",
              CAT_Partition(label, roles, dims, vx05, NULL, lh, NULL, NULL, NULL) == 2);
    free(label);
    free(lh);
    free(aseg);
    free(roles);
}

static void
test_roles(void)
{
    const unsigned short aseg[8] = {0, 2, 42, 4, 49, 8, 16, 24};
    const unsigned short nmm[5] = {0, 31, 47, 100, 207};
    unsigned short r[8];

    memset(r, 0, sizeof(r));
    CAT_PartitionRolesAseg(aseg, 8, r);
    MU_ASSERT("background has no role", r[0] == 0);
    MU_ASSERT("left white matter", r[1] == (CAT_PART_LABELLED | CAT_PART_LEFT));
    MU_ASSERT("right cortex", r[2] == (CAT_PART_LABELLED | CAT_PART_RIGHT | CAT_PART_CORTEX));
    MU_ASSERT("left lateral ventricle", r[3] == (CAT_PART_LABELLED | CAT_PART_LEFT |
                                                 CAT_PART_FILL | CAT_PART_VENTRICLE));
    MU_ASSERT("right thalamus", r[4] == (CAT_PART_LABELLED | CAT_PART_RIGHT | CAT_PART_FILL));
    MU_ASSERT("cerebellum", r[5] == (CAT_PART_LABELLED | CAT_PART_EXCLUDE));
    MU_ASSERT("brainstem", r[6] == (CAT_PART_LABELLED | CAT_PART_BRAINSTEM));
    MU_ASSERT("a label without a role is still a label", r[7] == CAT_PART_LABELLED);

    memset(r, 0, sizeof(r));
    CAT_PartitionRolesNmm(nmm, 5, r);
    MU_ASSERT("guard: background", r[0] == 0);
    MU_ASSERT("guard: amygdala and hippocampus",
              r[1] == CAT_PART_GUARD_MTL && r[2] == CAT_PART_GUARD_MTL);
    MU_ASSERT("guard: cortical parcels",
              r[3] == CAT_PART_GUARD_CORTEX && r[4] == CAT_PART_GUARD_CORTEX);
}

static void
test_hemispheres(void)
{
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *lh = (float *)malloc(sizeof(float) * NVOX);
    float *rh = (float *)malloc(sizeof(float) * NVOX);
    float *lh2 = (float *)malloc(sizeof(float) * NVOX);
    unsigned short *aseg = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    unsigned char *parts = (unsigned char *)malloc(NVOX);
    unsigned short *roles;
    CAT_PartitionResult res;
    size_t i;
    int range = 1, changed = 0;

    phantom(label, aseg, NULL, 5.0, 0);
    roles = make_roles(aseg, NULL);
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx05, NULL, lh, rh, parts, &res) == 0);
    for (i = 0; i < NVOX; i++)
    {
        range = range && lh[i] >= 1.0f && lh[i] <= 3.0f && rh[i] >= 1.0f && rh[i] <= 3.0f;
        /* a map differs from the label map only where it is CSF or filled */
        changed += (lh[i] != label[i] && lh[i] != 1.0f && lh[i] != 3.0f);
    }
    MU_ASSERT("the maps lie between 1 and 3", range);
    MU_ASSERT("a map is the label map, CSF or white matter", changed == 0);

    MU_ASSERT("white matter of a side is in its own map only",
              lh[IDX(30, 50, 60)] == 3.0f && rh[IDX(30, 50, 60)] == 1.0f &&
                  rh[IDX(90, 50, 60)] == 3.0f && lh[IDX(90, 50, 60)] == 1.0f);
    MU_ASSERT("cortex is kept in its own map only",
              lh[IDX(38, 67, 58)] == 2.0f && rh[IDX(38, 67, 58)] == 1.0f &&
                  rh[IDX(82, 67, 58)] == 2.0f && lh[IDX(82, 67, 58)] == 1.0f);
    MU_ASSERT("the ventricle is filled where the atlas has it",
              lh[IDX(42, 50, 62)] == 3.0f && rh[IDX(78, 50, 62)] == 3.0f);
    MU_ASSERT("... and beyond, where only the label map has it",
              label[IDX(46, 50, 62)] == 1.0f && lh[IDX(46, 50, 62)] == 3.0f &&
                  rh[IDX(74, 50, 62)] == 3.0f);
    MU_ASSERT("the thalamus is filled",
              label[IDX(38, 50, 52)] == 2.0f && lh[IDX(38, 50, 52)] == 3.0f &&
                  rh[IDX(82, 50, 52)] == 3.0f);
    MU_ASSERT("the cerebellum is removed from both",
              lh[IDX(57, 50, 22)] == 1.0f && rh[IDX(57, 50, 22)] == 1.0f &&
                  lh[IDX(63, 50, 15)] == 1.0f && rh[IDX(63, 50, 15)] == 1.0f);
    MU_ASSERT("the brainstem is removed from both",
              lh[IDX(60, 50, 36)] == 1.0f && rh[IDX(60, 50, 36)] == 1.0f);

    /* a filled ball with half of the bar is a ball: Euler number 2 */
    MU_ASSERT("the white matter of each map has the topology of a ball",
              res.euler[0] == 2 && res.euler[1] == 2);
    MU_ASSERT("both maps hold the same amount of white matter",
              fabs(res.wm_ml[0] - res.wm_ml[1]) < 0.02 * res.wm_ml[0] && res.wm_ml[0] > 1.0);
    MU_ASSERT("the fill is reported", res.fill_ml > 0.1 && res.ventricle_ml > 0.1 &&
                                          res.fill_gm_ml > 0.05 && res.exclude_ml > 0.1);

    MU_ASSERT("parts: sides",
              (parts[IDX(30, 50, 60)] & CAT_PART_OUT_LEFT) &&
                  !(parts[IDX(30, 50, 60)] & CAT_PART_OUT_RIGHT) &&
                  (parts[IDX(90, 50, 60)] & CAT_PART_OUT_RIGHT));
    MU_ASSERT("parts: fills",
              (parts[IDX(46, 50, 62)] & CAT_PART_OUT_VENTRICLE) &&
                  (parts[IDX(46, 50, 62)] & CAT_PART_OUT_FILL) &&
                  (parts[IDX(38, 50, 52)] & CAT_PART_OUT_FILL) &&
                  !(parts[IDX(30, 50, 60)] & CAT_PART_OUT_VENTRICLE));
    MU_ASSERT("parts: removed and mask",
              (parts[IDX(57, 50, 22)] & CAT_PART_OUT_EXCLUDE) &&
                  !(parts[IDX(30, 50, 60)] & CAT_PART_OUT_EXCLUDE) &&
                  (parts[IDX(30, 50, 60)] & CAT_PART_OUT_MASK) && !(parts[0] & CAT_PART_OUT_MASK));

    MU_ASSERT("runs again", CAT_Partition(label, roles, dims, vx05, NULL, lh2, NULL, NULL, NULL) == 0);
    MU_ASSERT("two runs give the same map", memcmp(lh, lh2, sizeof(float) * NVOX) == 0);
    free(label);
    free(lh);
    free(rh);
    free(lh2);
    free(aseg);
    free(parts);
    free(roles);
}

/* The ventricle fill follows the ventricle of the label map, and its reach
   is a length in mm. */
static void
test_ventricle(void)
{
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *lh = (float *)malloc(sizeof(float) * NVOX);
    unsigned short *aseg = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    unsigned char *parts = (unsigned char *)malloc(NVOX);
    unsigned short *roles;
    CAT_PartitionOptions opt;
    CAT_PartitionResult res;
    const size_t far = IDX(49, 50, 62); /* CSF 7 voxels from the centre of the ventricle */

    /* a ventricle of radius 8 where the atlas has one of radius 2 */
    phantom(label, aseg, NULL, 8.0, 0);
    roles = make_roles(aseg, NULL);
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx05, NULL, lh, NULL, parts, &res) == 0);
    MU_ASSERT("an enlarged ventricle is filled to its wall",
              label[far] == 1.0f && lh[far] == 3.0f && res.euler[0] == 2);
    MU_ASSERT("the ventricle fill does not enter white matter",
              !(parts[IDX(30, 50, 50)] & CAT_PART_OUT_VENTRICLE));

    /* the same voxels twice as large: 5 mm are 5 steps and no longer reach */
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx10, NULL, lh, NULL, NULL, NULL) == 0);
    MU_ASSERT("the reach is counted in mm", lh[far] == 1.0f);
    CAT_PartitionOptionsInit(&opt);
    opt.ventricle_reach = 10.0;
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx10, &opt, lh, NULL, NULL, NULL) == 0);
    MU_ASSERT("a longer reach fills it again", lh[far] == 3.0f);
    free(label);
    free(lh);
    free(aseg);
    free(parts);
    free(roles);
}

/* Grey matter the atlas takes for white matter is filled, unless the guard
   atlas locates it as cortex. */
static void
test_guard(void)
{
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *lh = (float *)malloc(sizeof(float) * NVOX);
    unsigned short *aseg = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    unsigned short *nmm = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    unsigned char *parts = (unsigned char *)malloc(NVOX);
    unsigned short *roles;
    CAT_PartitionOptions opt;
    CAT_PartitionResult res;
    const size_t c = IDX(42, 58, 62);

    phantom(label, aseg, nmm, 5.0, 1);
    roles = make_roles(aseg, NULL);
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx05, NULL, lh, NULL, NULL, &res) == 0);
    MU_ASSERT("without a guard the fill takes the grey matter beside the ventricle",
              label[c] == 2.0f && lh[c] == 3.0f && res.guard_ml == 0.0);
    free(roles);

    roles = make_roles(aseg, nmm);
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx05, NULL, lh, NULL, parts, &res) == 0);
    MU_ASSERT("the guard keeps it",
              lh[c] == 2.0f && (parts[c] & CAT_PART_OUT_GUARD) && !(parts[c] & CAT_PART_OUT_FILL) &&
                  res.guard_ml > 0.0);
    MU_ASSERT("the ventricle beside it is still filled", lh[IDX(42, 50, 62)] == 3.0f);

    CAT_PartitionOptionsInit(&opt);
    opt.guard = 0;
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx05, &opt, lh, NULL, NULL, NULL) == 0);
    MU_ASSERT("the guard can be switched off", lh[c] == 3.0f);
    free(label);
    free(lh);
    free(aseg);
    free(nmm);
    free(parts);
    free(roles);
}

static void
test_atlas(void)
{
    const int ad[3] = {4, 3, 2};
    unsigned short atlas[24], out[5];
    /* positions in mm of an atlas with 2 mm voxels and its first voxel at
       (-10, 0, 0) */
    const double w2v[16] = {0.5, 0, 0, 5.0, 0, 0.5, 0, 0, 0, 0, 0.5, 0, 0, 0, 0, 1};
    float iy[15];
    int i;

    for (i = 0; i < 24; i++)
        atlas[i] = (unsigned short)(1000 + i);
    /* five voxels: the first and the last voxel of the atlas, one in
       between, one outside and one without a position */
    iy[0] = -10.0f, iy[5] = 0.0f, iy[10] = 0.0f;
    iy[1] = -4.0f, iy[6] = 4.0f, iy[11] = 2.0f;
    iy[2] = -7.9f, iy[7] = 2.1f, iy[12] = 0.4f;
    iy[3] = -12.0f, iy[8] = 0.0f, iy[13] = 0.0f;
    iy[4] = (float)NAN, iy[9] = 0.0f, iy[14] = 0.0f;
    CAT_PartitionAtlasToImage(atlas, ad, w2v, iy, 5, out);
    MU_ASSERT("first voxel", out[0] == 1000);
    MU_ASSERT("last voxel", out[1] == 1023);
    MU_ASSERT("nearest voxel", out[2] == atlas[(0 * 3 + 1) * 4 + 1]);
    MU_ASSERT("outside the atlas is 0", out[3] == 0);
    MU_ASSERT("no position is 0", out[4] == 0);
}

/* The resampled map holds the source where the two lattices share a voxel
   centre, stays within the range of the source and covers the content. */
static void
test_resample(void)
{
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *lh = (float *)malloc(sizeof(float) * NVOX);
    unsigned short *aseg = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    unsigned short *roles;
    float *out = NULL;
    double start[3], step[3], maxdiff = 0.0;
    int od[3], x, y, z, k, range = 1, shared = 0, covered = 1;
    size_t i;

    phantom(label, aseg, NULL, 5.0, 0);
    roles = make_roles(aseg, NULL);
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx05, NULL, lh, NULL, NULL, NULL) == 0);

    MU_ASSERT("invalid voxel size is rejected",
              CAT_PartitionResample(lh, dims, vx05, 0.0, 2.0, &out, od, start, step) == 1);
    MU_ASSERT("a negative border is rejected",
              CAT_PartitionResample(lh, dims, vx05, 0.5, -1.0, &out, od, start, step) == 1);

    /* the same voxel size: a crop of the source, 2 mm = 4 voxels around it */
    MU_ASSERT("runs", CAT_PartitionResample(lh, dims, vx05, 0.5, 2.0, &out, od, start, step) == 0);
    MU_ASSERT("steps of one voxel from a voxel centre",
              step[0] == 1.0 && step[1] == 1.0 && step[2] == 1.0 && start[0] == floor(start[0]) &&
                  start[1] == floor(start[1]) && start[2] == floor(start[2]));
    for (z = 0; z < od[2]; z++)
        for (y = 0; y < od[1]; y++)
            for (x = 0; x < od[0]; x++)
            {
                const double v = out[((size_t)z * od[1] + y) * od[0] + x];
                const double w = lh[IDX(x + (int)start[0], y + (int)start[1], z + (int)start[2])];

                if (fabs(v - w) > maxdiff)
                    maxdiff = fabs(v - w);
            }
    MU_ASSERT("at the same voxel size the map is a crop of the source", maxdiff < 1e-3);
    for (i = 0; i < NVOX; i++)
    {
        if (lh[i] > 1.0f)
        {
            const int px = (int)(i % NX), py = (int)((i / NX) % NY), pz = (int)(i / ((size_t)NX * NY));

            covered = covered && px >= (int)start[0] + 4 && px < (int)start[0] + od[0] - 4 &&
                      py >= (int)start[1] + 4 && py < (int)start[1] + od[1] - 4 &&
                      pz >= (int)start[2] + 4 && pz < (int)start[2] + od[2] - 4;
        }
    }
    MU_ASSERT("the crop keeps the content and its border", covered);
    free(out);
    out = NULL;

    /* voxels of a third: every third voxel lies on a voxel centre of the source */
    MU_ASSERT("runs", CAT_PartitionResample(lh, dims, vx05, 0.5 / 3.0, 1.0, &out, od, start, step) == 0);
    maxdiff = 0.0;
    for (z = 0; z < od[2]; z++)
        for (y = 0; y < od[1]; y++)
            for (x = 0; x < od[0]; x++)
            {
                const double p[3] = {start[0] + step[0] * x, start[1] + step[1] * y,
                                     start[2] + step[2] * z};
                const double v = out[((size_t)z * od[1] + y) * od[0] + x];
                int q[3], on = 1;

                range = range && v >= 1.0 && v <= 3.0;
                for (k = 0; k < 3; k++)
                {
                    q[k] = (int)floor(p[k] + 0.5);
                    on = on && fabs(p[k] - q[k]) < 1e-6;
                }
                if (on)
                {
                    const double w = lh[IDX(q[0], q[1], q[2])];

                    shared++;
                    if (fabs(v - w) > maxdiff)
                        maxdiff = fabs(v - w);
                }
            }
    MU_ASSERT("the finer lattice shares voxel centres with the source", shared > 1000);
    MU_ASSERT("... and holds the source there", maxdiff < 1e-3);
    MU_ASSERT("the values stay within the range of the source", range);
    free(out);
    out = NULL;

    for (i = 0; i < NVOX; i++)
        lh[i] = 1.0f;
    MU_ASSERT("a map without content is reported",
              CAT_PartitionResample(lh, dims, vx05, 0.5, 2.0, &out, od, start, step) == 2);
    free(label);
    free(lh);
    free(aseg);
    free(roles);
}

/* Islands beside the hemisphere do not widen the box; a second part of it
   does. */
static void
test_resample_islands(void)
{
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *lh = (float *)malloc(sizeof(float) * NVOX);
    float *mod = (float *)malloc(sizeof(float) * NVOX);
    unsigned short *aseg = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    unsigned short *roles;
    float *ref = NULL, *out = NULL;
    double start0[3], start[3], step[3], maxdiff = 0.0, share;
    int od0[3], od[3], x, y, z;
    size_t i, n = 0;

    phantom(label, aseg, NULL, 5.0, 0);
    roles = make_roles(aseg, NULL);
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx05, NULL, lh, NULL, NULL, NULL) == 0);
    MU_ASSERT("runs", CAT_PartitionResample(lh, dims, vx05, 0.5, 2.0, &ref, od0, start0, step) == 0);
    for (i = 0; i < NVOX; i++)
        n += lh[i] > 1.0f;
    share = CAT_PART_CROP_ISLAND * (double)n;
    MU_ASSERT("the phantom puts the limit between 27 and 64 voxels", share > 27.0 && share <= 64.0);
    MU_ASSERT("the far corner is outside the box",
              start0[0] + od0[0] < 95.0 && start0[1] > 18.0 && start0[2] > 18.0);

    /* a voxel and a cube of 27 voxels far from the hemisphere */
    memcpy(mod, lh, sizeof(float) * NVOX);
    mod[IDX(110, 90, 90)] = 2.0f;
    for (z = 10; z < 13; z++)
        for (y = 10; y < 13; y++)
            for (x = 100; x < 103; x++)
                mod[IDX(x, y, z)] = 3.0f;
    MU_ASSERT("runs", CAT_PartitionResample(mod, dims, vx05, 0.5, 2.0, &out, od, start, step) == 0);
    MU_ASSERT("islands leave the box as it is",
              od[0] == od0[0] && od[1] == od0[1] && od[2] == od0[2] && start[0] == start0[0] &&
                  start[1] == start0[1] && start[2] == start0[2]);
    for (i = 0; i < (size_t)od[0] * od[1] * od[2]; i++)
        if (fabs((double)out[i] - ref[i]) > maxdiff)
            maxdiff = fabs((double)out[i] - ref[i]);
    MU_ASSERT("... and the map in it", maxdiff < 1e-5);
    free(out);
    out = NULL;

    /* a cube of 64 voxels is a part of the hemisphere */
    memcpy(mod, lh, sizeof(float) * NVOX);
    for (z = 10; z < 14; z++)
        for (y = 10; y < 14; y++)
            for (x = 100; x < 104; x++)
                mod[IDX(x, y, z)] = 3.0f;
    MU_ASSERT("runs", CAT_PartitionResample(mod, dims, vx05, 0.5, 2.0, &out, od, start, step) == 0);
    MU_ASSERT("a second part of the hemisphere is inside the box, with its border",
              start[0] + od[0] - 1 >= 103 + 4 && start[1] <= 10 - 4 && start[2] <= 10 - 4);
    MU_ASSERT("... which still holds the hemisphere",
              start[0] <= start0[0] && start[1] + od[1] >= start0[1] + od0[1] &&
                  start[2] + od[2] >= start0[2] + od0[2]);
    free(out);
    free(ref);
    free(label);
    free(lh);
    free(mod);
    free(aseg);
    free(roles);
}

int
main(void)
{
    MU_RUN_TEST(test_arguments);
    MU_RUN_TEST(test_roles);
    MU_RUN_TEST(test_hemispheres);
    MU_RUN_TEST(test_ventricle);
    MU_RUN_TEST(test_guard);
    MU_RUN_TEST(test_atlas);
    MU_RUN_TEST(test_resample);
    MU_RUN_TEST(test_resample_islands);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
