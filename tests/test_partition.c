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

/* Cut the box of cd voxels that starts at lo out of a phantom volume. */
static void
cut_box(const void *src, size_t size, const int lo[3], const int cd[3], void *dst)
{
    int y, z;

    for (z = 0; z < cd[2]; z++)
        for (y = 0; y < cd[1]; y++)
            memcpy((char *)dst + ((size_t)z * cd[1] + y) * cd[0] * size,
                   (const char *)src + IDX(lo[0], y + lo[1], z + lo[2]) * size,
                   (size_t)cd[0] * size);
}

/* A field of view that cuts the brain.  A closing that takes what lies
   outside the volume for background in its erosion deletes the sides within
   its radius of the border: the tissue there is on neither side and so in
   both maps. */
static void
test_border(void)
{
    /* cuts both hemispheres on every face but the upper one in y, through
       white matter; cerebellum and brainstem are outside */
    const int lo[3] = {26, 38, 46}, cd[3] = {69, 30, 26};
    const size_t nc = (size_t)69 * 30 * 26;
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *lh = (float *)malloc(sizeof(float) * NVOX);
    float *rh = (float *)malloc(sizeof(float) * NVOX);
    unsigned short *aseg = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    float *clabel = (float *)malloc(sizeof(float) * nc);
    float *clh = (float *)malloc(sizeof(float) * nc);
    float *crh = (float *)malloc(sizeof(float) * nc);
    float *ulh = (float *)malloc(sizeof(float) * nc);
    float *urh = (float *)malloc(sizeof(float) * nc);
    unsigned short *croles = (unsigned short *)malloc(sizeof(unsigned short) * nc);
    unsigned char *cparts = (unsigned char *)malloc(nc);
    unsigned short *roles;
    size_t i = 0;
    int x, y, z, both = 0, neither = 0, facewm = 0, lost = 0, moved = 0, rc;

    phantom(label, aseg, NULL, 5.0, 0);
    roles = make_roles(aseg, NULL);
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx05, NULL, lh, rh, NULL, NULL) == 0);
    cut_box(label, sizeof(float), lo, cd, clabel);
    cut_box(roles, sizeof(unsigned short), lo, cd, croles);
    cut_box(lh, sizeof(float), lo, cd, ulh);
    cut_box(rh, sizeof(float), lo, cd, urh);
    rc = CAT_Partition(clabel, croles, cd, vx05, NULL, clh, crh, cparts, NULL);
    MU_ASSERT("a cut brain runs", rc == 0);
    if (rc == 0)
    {
        for (z = 0; z < cd[2]; z++)
            for (y = 0; y < cd[1]; y++)
                for (x = 0; x < cd[0]; x++, i++)
                {
                    const int face = x == 0 || x == cd[0] - 1 || y == 0 || y == cd[1] - 1 ||
                                     z == 0 || z == cd[2] - 1;
                    const int tissue = clabel[i] >= 1.5f && !(cparts[i] & CAT_PART_OUT_EXCLUDE);

                    both += clh[i] > 1.5f && crh[i] > 1.5f;
                    neither += tissue && !(cparts[i] & (CAT_PART_OUT_LEFT | CAT_PART_OUT_RIGHT));
                    if (clabel[i] >= 2.5f)
                    {
                        facewm += face;
                        lost += face && clh[i] < 2.5f && crh[i] < 2.5f;
                        moved += clh[i] != ulh[i] || crh[i] != urh[i];
                    }
                }
        MU_ASSERT("the cut goes through white matter", facewm > 1000);
        MU_ASSERT("no tissue at the border is in both maps", both == 0);
        MU_ASSERT("no tissue at the border is on neither side", neither == 0);
        MU_ASSERT("white matter on the faces stays in a map", lost == 0);
        MU_ASSERT("white matter is in the map it is in without the cut", moved == 0);
    }
    free(label);
    free(lh);
    free(rh);
    free(aseg);
    free(clabel);
    free(clh);
    free(crh);
    free(ulh);
    free(urh);
    free(croles);
    free(cparts);
    free(roles);
}

/* A voxel size of 1 mm that carries the rounding of a float32 header gives
   the steps of 1 mm: five of the defaults are 1.5 or 2.5 steps there. */
static void
test_step_tie(void)
{
    const double vx1f[3] = {(double)nextafterf(1.0f, 2.0f), (double)nextafterf(1.0f, 2.0f),
                            (double)nextafterf(1.0f, 2.0f)};
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *lh = (float *)malloc(sizeof(float) * NVOX);
    float *rh = (float *)malloc(sizeof(float) * NVOX);
    float *lh2 = (float *)malloc(sizeof(float) * NVOX);
    float *rh2 = (float *)malloc(sizeof(float) * NVOX);
    unsigned short *aseg = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    unsigned char *parts = (unsigned char *)malloc(NVOX);
    unsigned char *parts2 = (unsigned char *)malloc(NVOX);
    unsigned short *roles;
    CAT_PartitionOptions opt;
    const size_t far = IDX(49, 50, 62); /* six steps from the ventricle of the atlas */

    phantom(label, aseg, NULL, 8.0, 0);
    roles = make_roles(aseg, NULL);
    CAT_PartitionOptionsInit(&opt);
    opt.ventricle_reach = 5.5;
    MU_ASSERT("the voxel size is not 1", vx1f[0] > 1.0 && vx1f[0] < 1.000001);
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx10, &opt, lh, rh, parts, NULL) == 0);
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx1f, &opt, lh2, rh2, parts2, NULL) == 0);
    MU_ASSERT("5.5 mm are six steps of 1 mm", label[far] == 1.0f && lh[far] == 3.0f);
    MU_ASSERT("... and of 1.00000012 mm", lh2[far] == 3.0f);
    MU_ASSERT("the rounding of the voxel size does not change the maps",
              memcmp(lh, lh2, sizeof(float) * NVOX) == 0 &&
                  memcmp(rh, rh2, sizeof(float) * NVOX) == 0);
    MU_ASSERT("... nor the parts", memcmp(parts, parts2, NVOX) == 0);
    free(label);
    free(lh);
    free(rh);
    free(lh2);
    free(rh2);
    free(aseg);
    free(parts);
    free(parts2);
    free(roles);
}

/* Without tissue on a side there is no hemisphere: the fill alone, which
   the roles make without the label map, is none. */
static void
test_no_tissue(void)
{
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *mod = (float *)malloc(sizeof(float) * NVOX);
    float *lh = (float *)malloc(sizeof(float) * NVOX);
    float *rh = (float *)malloc(sizeof(float) * NVOX);
    unsigned short *aseg = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    unsigned short *roles;
    size_t i;
    int csf = 1;

    phantom(label, aseg, NULL, 5.0, 0);
    roles = make_roles(aseg, NULL);
    for (i = 0; i < NVOX; i++)
    {
        mod[i] = 0.0f;
        lh[i] = rh[i] = 7.0f;
    }
    MU_ASSERT("an empty label map is reported",
              CAT_Partition(mod, roles, dims, vx05, NULL, lh, rh, NULL, NULL) == 2);
    for (i = 0; i < NVOX; i++)
        csf = csf && lh[i] == 1.0f && rh[i] == 1.0f;
    MU_ASSERT("... with maps of CSF", csf);
    for (i = 0; i < NVOX; i++)
        mod[i] = 1.0f;
    MU_ASSERT("a label map of CSF is reported",
              CAT_Partition(mod, roles, dims, vx05, NULL, lh, rh, NULL, NULL) == 2);
    for (i = 0; i < NVOX; i++)
        mod[i] = (float)NAN;
    MU_ASSERT("a label map without a finite value is reported",
              CAT_Partition(mod, roles, dims, vx05, NULL, lh, rh, NULL, NULL) == 2);
    /* the right half of the head is CSF */
    for (i = 0; i < NVOX; i++)
        mod[i] = (i % NX > 60) ? 1.0f : label[i];
    for (i = 0; i < NVOX; i++)
        lh[i] = rh[i] = 7.0f;
    MU_ASSERT("a side without tissue is reported",
              CAT_Partition(mod, roles, dims, vx05, NULL, lh, rh, NULL, NULL) == 2);
    csf = 1;
    for (i = 0; i < NVOX; i++)
        csf = csf && lh[i] == 1.0f && rh[i] == 1.0f;
    MU_ASSERT("... with maps of CSF", csf);
    /* 27 voxels of white matter are left of the right side, fewer than the
       atlas has structures to fill there */
    for (i = 0; i < NVOX; i++)
    {
        const int x = (int)(i % NX), y = (int)((i / NX) % NY), z = (int)(i / ((size_t)NX * NY));

        mod[i] = (x > 60 && !(abs(x - 90) < 2 && abs(y - 50) < 2 && abs(z - 60) < 2)) ? 1.0f : label[i];
    }
    MU_ASSERT("a side with less tissue than the atlas fills is reported",
              CAT_Partition(mod, roles, dims, vx05, NULL, lh, rh, NULL, NULL) == 2);
    /* ... and here a ball of 6 voxels around the right thalamus and the bar
       that joins the hemispheres, more than that */
    for (i = 0; i < NVOX; i++)
    {
        const int x = (int)(i % NX), y = (int)((i / NX) % NY), z = (int)(i / ((size_t)NX * NY));
        const int bar = x <= 70 && y >= 44 && y <= 56 && z >= 52 && z <= 64;

        mod[i] = (x > 60 && !bar && dist(x, y, z, 82.0, 50.0, 52.0) >= 6.0) ? 1.0f : label[i];
    }
    MU_ASSERT("a side with more tissue than the atlas fills is returned",
              CAT_Partition(mod, roles, dims, vx05, NULL, lh, rh, NULL, NULL) == 0 &&
                  rh[IDX(82, 50, 52)] == 3.0f && lh[IDX(82, 50, 52)] == 1.0f);
    /* without the bar that tissue is an island, which the mask drops */
    for (i = 0; i < NVOX; i++)
    {
        const int x = (int)(i % NX), y = (int)((i / NX) % NY), z = (int)(i / ((size_t)NX * NY));

        mod[i] = (x > 60 && dist(x, y, z, 82.0, 50.0, 52.0) >= 6.0) ? 1.0f : label[i];
        lh[i] = rh[i] = 7.0f;
    }
    MU_ASSERT("a side of which the mask keeps nothing is reported",
              CAT_Partition(mod, roles, dims, vx05, NULL, lh, rh, NULL, NULL) == 2);
    csf = 1;
    for (i = 0; i < NVOX; i++)
        csf = csf && lh[i] == 1.0f && rh[i] == 1.0f;
    MU_ASSERT("... with maps of CSF", csf);
    /* tissue in the cerebellum only */
    for (i = 0; i < NVOX; i++)
        mod[i] = (aseg[i] == 7 || aseg[i] == 8 || aseg[i] == 46 || aseg[i] == 47) ? label[i] : 1.0f;
    MU_ASSERT("tissue that is removed is no hemisphere",
              CAT_Partition(mod, roles, dims, vx05, NULL, lh, rh, NULL, NULL) == 2);
    free(label);
    free(mod);
    free(lh);
    free(rh);
    free(aseg);
    free(roles);
}

/* Lengths and voxel sizes that are not finite or are negative are refused;
   a length of 0 switches its step off, and one beyond the volume is the
   volume. */
static void
test_options(void)
{
    const double bad[3] = {NAN, -1.0, INFINITY};
    const double badvx[4] = {NAN, 0.0, -0.5, INFINITY};
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *lh = (float *)malloc(sizeof(float) * NVOX);
    float *lh2 = (float *)malloc(sizeof(float) * NVOX);
    unsigned short *aseg = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    unsigned char *parts = (unsigned char *)malloc(NVOX);
    unsigned short *roles;
    CAT_PartitionOptions opt;
    double *len[13];
    double vx[3];
    int k, b, a, refused = 1;

    phantom(label, aseg, NULL, 8.0, 0);
    roles = make_roles(aseg, NULL);
    len[0] = &opt.atlas_margin;
    len[1] = &opt.cortex_margin;
    len[2] = &opt.side_open;
    len[3] = &opt.side_dilate;
    len[4] = &opt.side_close;
    len[5] = &opt.exclude_margin;
    len[6] = &opt.brainstem_reach;
    len[7] = &opt.fill_reach;
    len[8] = &opt.ventricle_reach;
    len[9] = &opt.keepout_margin;
    len[10] = &opt.mask_close;
    len[11] = &opt.mask_open;
    len[12] = &opt.mask_dilate;
    for (k = 0; k < 13; k++)
        for (b = 0; b < 3; b++)
        {
            CAT_PartitionOptionsInit(&opt);
            *len[k] = bad[b];
            refused = refused &&
                      CAT_Partition(label, roles, dims, vx05, &opt, lh, NULL, NULL, NULL) == 1;
        }
    MU_ASSERT("a length that is NaN, negative or infinite is refused", refused);
    refused = 1;
    for (a = 0; a < 3; a++)
        for (b = 0; b < 4; b++)
        {
            vx[0] = vx[1] = vx[2] = 0.5;
            vx[a] = badvx[b];
            refused = refused &&
                      CAT_Partition(label, roles, dims, vx, NULL, lh, NULL, NULL, NULL) == 1;
        }
    MU_ASSERT("a voxel size that is NaN, 0, negative or infinite is refused", refused);

    /* more steps than the volume has voxels are as many as it has */
    CAT_PartitionOptionsInit(&opt);
    opt.ventricle_reach = 1e12;
    opt.mask_dilate = 1e300;
    MU_ASSERT("a length beyond the volume runs",
              CAT_Partition(label, roles, dims, vx05, &opt, lh, NULL, NULL, NULL) == 0);
    opt.ventricle_reach = 0.5 * NX;
    opt.mask_dilate = 0.5 * NX;
    MU_ASSERT("runs", CAT_Partition(label, roles, dims, vx05, &opt, lh2, NULL, NULL, NULL) == 0);
    MU_ASSERT("... as the length of the volume does", memcmp(lh, lh2, sizeof(float) * NVOX) == 0);

    /* no step: the structures of the atlas are filled, nothing beyond them
       (the ventricle of the atlas is then an island in the CSF, which the
       mask drops) */
    CAT_PartitionOptionsInit(&opt);
    opt.ventricle_reach = 0.0;
    opt.fill_reach = 0.0;
    MU_ASSERT("a length of 0 runs",
              CAT_Partition(label, roles, dims, vx05, &opt, lh, NULL, parts, NULL) == 0);
    MU_ASSERT("... fills the structures of the atlas",
              (parts[IDX(42, 50, 62)] & CAT_PART_OUT_FILL) &&
                  (parts[IDX(42, 50, 62)] & CAT_PART_OUT_VENTRICLE) && lh[IDX(38, 50, 52)] == 3.0f);
    MU_ASSERT("... and nothing beyond them",
              label[IDX(46, 50, 62)] == 1.0f && lh[IDX(46, 50, 62)] == 1.0f &&
                  !(parts[IDX(46, 50, 62)] & (CAT_PART_OUT_FILL | CAT_PART_OUT_VENTRICLE)) &&
                  label[IDX(38, 50, 47)] == 3.0f && !(parts[IDX(38, 50, 47)] & CAT_PART_OUT_FILL));
    free(label);
    free(lh);
    free(lh2);
    free(aseg);
    free(parts);
    free(roles);
}

/* What is removed is not marked as filled. */
static void
test_parts_fill(void)
{
    float *label = (float *)malloc(sizeof(float) * NVOX);
    float *lh = (float *)malloc(sizeof(float) * NVOX);
    unsigned short *aseg = (unsigned short *)malloc(sizeof(unsigned short) * NVOX);
    unsigned char *parts = (unsigned char *)malloc(NVOX);
    unsigned short *roles;
    /* in the structure, in its margin and beside it: all three in the fill */
    const size_t c = IDX(38, 50, 54), m = IDX(38, 50, 52), b = IDX(38, 50, 50);
    size_t i;
    int x, y, z, marked = 0, rc;

    phantom(label, aseg, NULL, 5.0, 0);
    roles = make_roles(aseg, NULL);
    /* a removed structure in the upper half of the left thalamus */
    for (z = 53; z < 56; z++)
        for (y = 49; y < 52; y++)
            for (x = 37; x < 40; x++)
                roles[IDX(x, y, z)] = CAT_PART_LABELLED | CAT_PART_EXCLUDE;
    rc = CAT_Partition(label, roles, dims, vx05, NULL, lh, NULL, parts, NULL);
    MU_ASSERT("runs", rc == 0);
    for (i = 0; i < NVOX; i++)
        marked += (parts[i] & CAT_PART_OUT_EXCLUDE) &&
                  (parts[i] & (CAT_PART_OUT_FILL | CAT_PART_OUT_VENTRICLE));
    MU_ASSERT("the thalamus beside the removed structure is filled",
              (parts[b] & CAT_PART_OUT_FILL) && !(parts[b] & CAT_PART_OUT_EXCLUDE) && lh[b] == 3.0f);
    MU_ASSERT("the structure and its margin are removed",
              (parts[c] & CAT_PART_OUT_EXCLUDE) && lh[c] == 1.0f &&
                  (parts[m] & CAT_PART_OUT_EXCLUDE) && lh[m] == 1.0f);
    MU_ASSERT("no removed voxel is marked as filled", marked == 0);
    free(label);
    free(lh);
    free(aseg);
    free(parts);
    free(roles);
}

/* Arguments that would give an output of no or of absurd size are refused
   before anything is allocated for it, and nothing is returned. */
static void
test_resample_limits(void)
{
    enum
    {
        MX = 24,
        MY = 20,
        MZ = 16
    };
    const int md[3] = {MX, MY, MZ}, flat[3] = {1, MY, MZ};
    const double badvox[6] = {NAN, INFINITY, -1.0, 0.0, 1e-9, 1.0 / 524288.0};
    const double badvx[4] = {NAN, 0.0, -1.0, INFINITY};
    float *map = (float *)malloc(sizeof(float) * MX * MY * MZ);
    float *out = NULL;
    double start[3] = {-7.0, -7.0, -7.0}, step[3] = {-7.0, -7.0, -7.0}, vx[3];
    int od[3] = {-7, -7, -7}, x, y, z, k, a, refused = 1, rc;

    for (z = 0; z < MZ; z++)
        for (y = 0; y < MY; y++)
            for (x = 0; x < MX; x++)
                map[((size_t)z * MY + y) * MX + x] =
                    (x >= 8 && x < 16 && y >= 6 && y < 14 && z >= 4 && z < 12) ? 3.0f : 1.0f;
    for (k = 0; k < 6; k++)
        refused = refused &&
                  CAT_PartitionResample(map, md, vx10, badvox[k], 2.0, &out, od, start, step) == 1;
    MU_ASSERT("a voxel size that is NaN, infinite, not positive or absurdly small is refused",
              refused);
    MU_ASSERT("a border that is NaN or infinite is refused",
              CAT_PartitionResample(map, md, vx10, 0.5, NAN, &out, od, start, step) == 1 &&
                  CAT_PartitionResample(map, md, vx10, 0.5, INFINITY, &out, od, start, step) == 1);
    refused = 1;
    for (a = 0; a < 3; a++)
        for (k = 0; k < 4; k++)
        {
            vx[0] = vx[1] = vx[2] = 1.0;
            vx[a] = badvx[k];
            refused = refused &&
                      CAT_PartitionResample(map, md, vx, 0.5, 2.0, &out, od, start, step) == 1;
        }
    MU_ASSERT("a source voxel size that is NaN, infinite or not positive is refused", refused);
    MU_ASSERT("a volume of one slice is refused",
              CAT_PartitionResample(map, flat, vx10, 0.5, 2.0, &out, od, start, step) == 1);
    /* 12 mm of content and border: 768 voxels along each axis are allowed,
       their product is not */
    MU_ASSERT("the limit lies between these two sizes",
              768.0 < CAT_PART_RESAMPLE_MAX_DIM && 768.0 * 768.0 * 768.0 > CAT_PART_RESAMPLE_MAX);
    MU_ASSERT("an output above the limit in all is refused",
              CAT_PartitionResample(map, md, vx10, 1.0 / 64.0, 2.0, &out, od, start, step) == 1);
    map[5] = (float)NAN;
    MU_ASSERT("a map with a NaN is refused",
              CAT_PartitionResample(map, md, vx10, 0.5, 2.0, &out, od, start, step) == 1);
    map[5] = (float)INFINITY;
    MU_ASSERT("a map with an infinite value is refused",
              CAT_PartitionResample(map, md, vx10, 0.5, 2.0, &out, od, start, step) == 1);
    map[5] = 1.0f;
    MU_ASSERT("a refusal returns nothing",
              out == NULL && od[0] == -7 && od[1] == -7 && od[2] == -7 && start[0] == -7.0 &&
                  start[2] == -7.0 && step[0] == -7.0 && step[2] == -7.0);

    /* voxels larger than the volume: a lattice of one voxel */
    rc = CAT_PartitionResample(map, md, vx10, 300.0, 2.0, &out, od, start, step);
    MU_ASSERT("a voxel larger than the volume gives one voxel",
              rc == 0 && od[0] == 1 && od[1] == 1 && od[2] == 1);
    free(out);
    free(map);
}

/* Tissue that touches the field of view keeps its value: the spline takes
   what lies outside the volume for 0, which damped every position within
   half a voxel of the outer voxel centres. */
static void
test_resample_border(void)
{
    enum
    {
        BX = 32,
        BY = 12,
        BZ = 12
    };
    const int bd[3] = {BX, BY, BZ};
    float *map = (float *)malloc(sizeof(float) * BX * BY * BZ);
    float *out = NULL;
    double start[3], step[3], lowest = 3.0, maxdiff = 0.0;
    int od[3], x, y, z, k, shared = 0, rc;

    /* a slab of white matter that fills the volume up to x = 19 */
    for (z = 0; z < BZ; z++)
        for (y = 0; y < BY; y++)
            for (x = 0; x < BX; x++)
                map[((size_t)z * BY + y) * BX + x] = (x < 20) ? 3.0f : 1.0f;
    rc = CAT_PartitionResample(map, bd, vx10, 0.5, 2.0, &out, od, start, step);
    MU_ASSERT("runs", rc == 0);
    if (rc == 0)
    {
        MU_ASSERT("the lattice starts a quarter of a voxel outside the first voxel centre",
                  start[0] == -0.25 && start[1] == -0.25 && start[2] == -0.25 && od[1] == 2 * BY &&
                      od[2] == 2 * BZ);
        for (z = 0; z < od[2]; z++)
            for (y = 0; y < od[1]; y++)
                for (x = 0; x < od[0] && start[0] + step[0] * x <= 10.0; x++)
                {
                    const double v = out[((size_t)z * od[1] + y) * od[0] + x];

                    if (v < lowest)
                        lowest = v;
                }
        MU_ASSERT("white matter up to the border of the volume stays 3", lowest > 3.0 - 1e-4);
        free(out);
        out = NULL;
    }

    /* a ball around a point on a face, falling off from its centre: voxels of
       a third share every third voxel centre with the source */
    for (z = 0; z < BZ; z++)
        for (y = 0; y < BY; y++)
            for (x = 0; x < BX; x++)
            {
                const double r = sqrt((double)x * x + (y - 5.0) * (y - 5.0) + (z - 6.0) * (z - 6.0));

                map[((size_t)z * BY + y) * BX + x] = (float)((r < 8.0) ? 3.0 - 0.25 * r : 1.0);
            }
    rc = CAT_PartitionResample(map, bd, vx10, 1.0 / 3.0, 1.0, &out, od, start, step);
    MU_ASSERT("runs", rc == 0);
    if (rc == 0)
    {
        for (z = 0; z < od[2]; z++)
            for (y = 0; y < od[1]; y++)
                for (x = 0; x < od[0]; x++)
                {
                    const double p[3] = {start[0] + step[0] * x, start[1] + step[1] * y,
                                         start[2] + step[2] * z};
                    int q[3], on = 1;

                    for (k = 0; k < 3; k++)
                    {
                        q[k] = (int)floor(p[k] + 0.5);
                        on = on && fabs(p[k] - q[k]) < 1e-6 && q[k] >= 0 && q[k] < bd[k];
                    }
                    /* the voxels on the faces are the ones that were damped */
                    if (on && (q[0] == 0 || q[1] == 0 || q[2] == 0 || q[2] == BZ - 1))
                    {
                        const double v = out[((size_t)z * od[1] + y) * od[0] + x];
                        const double w = map[((size_t)q[2] * BY + q[1]) * BX + q[0]];

                        shared++;
                        if (fabs(v - w) > maxdiff)
                            maxdiff = fabs(v - w);
                    }
                }
        MU_ASSERT("the lattice shares voxel centres on the faces of the source", shared > 100);
        MU_ASSERT("... and holds the source there", maxdiff < 1e-3);
        free(out);
    }
    free(map);
}

/* The number of target voxels that cover the source does not grow by one
   through the rounding of a voxel size read from a float32 header. */
static void
test_resample_slices(void)
{
    enum
    {
        SX = 8,
        SY = 8,
        SZ = 150
    };
    const int sd[3] = {SX, SY, SZ};
    double vs[3] = {1.0, 1.0, 1.2};
    float *map = (float *)malloc(sizeof(float) * SX * SY * SZ);
    float *out = NULL;
    double start[3], step[3], lowest;
    int od[3], x, y, z, k, rc;
    size_t i;

    /* grey matter from face to face, with a hole in the middle for a range */
    for (i = 0; i < (size_t)SX * SY * SZ; i++)
        map[i] = 2.0f;
    for (z = 74; z < 76; z++)
        for (y = 3; y < 5; y++)
            for (x = 3; x < 5; x++)
                map[((size_t)z * SY + y) * SX + x] = 1.0f;
    for (k = 0; k < 2; k++)
    {
        if (k)
            vs[2] = (double)1.2f; /* 1.2000000477 */
        rc = CAT_PartitionResample(map, sd, vs, 0.5, 3.0, &out, od, start, step);
        MU_ASSERT("runs", rc == 0);
        if (rc != 0)
            continue;
        MU_ASSERT("150 slices of 1.2 mm are 360 voxels of 0.5 mm",
                  od[0] == 2 * SX && od[1] == 2 * SY && od[2] == 360);
        MU_ASSERT("the last voxel centre lies inside the volume",
                  start[2] + step[2] * (od[2] - 1) < SZ - 0.5);
        lowest = 2.0;
        for (z = 0; z < od[2]; z += od[2] - 1)
            for (y = 0; y < od[1]; y++)
                for (x = 0; x < od[0]; x++)
                {
                    const double v = out[((size_t)z * od[1] + y) * od[0] + x];

                    if (v < lowest)
                        lowest = v;
                }
        MU_ASSERT("the first and the last slice hold the tissue", lowest > 2.0 - 1e-4);
        free(out);
        out = NULL;
    }
    free(map);
}

/* Voxels of three sizes: every axis has its own step and start, and the
   content lies where it lay, in mm. */
static void
test_resample_anisotropic(void)
{
    enum
    {
        AX = 20,
        AY = 24,
        AZ = 30
    };
    const int ad[3] = {AX, AY, AZ};
    const double vs[3] = {1.0, 0.8, 1.5}, c[3] = {10.0, 9.6, 22.5}, vox = 0.5, border = 2.0;
    float *map = (float *)malloc(sizeof(float) * AX * AY * AZ);
    float *out = NULL;
    double start[3], step[3], m0 = 0.0, m1[3] = {0.0, 0.0, 0.0}, o0 = 0.0, o1[3] = {0.0, 0.0, 0.0};
    int od[3], lo[3] = {AX, AY, AZ}, hi[3] = {-1, -1, -1}, x, y, z, a, rc, lattice = 1, box = 1;

    /* a ball of 3 mm of white matter that falls off to CSF at 5 mm, around a
       point in mm */
    for (z = 0; z < AZ; z++)
        for (y = 0; y < AY; y++)
            for (x = 0; x < AX; x++)
            {
                const int p[3] = {x, y, z};
                double r = 0.0, v;

                for (a = 0; a < 3; a++)
                    r += ((p[a] + 0.5) * vs[a] - c[a]) * ((p[a] + 0.5) * vs[a] - c[a]);
                r = sqrt(r);
                v = (r < 3.0) ? 3.0 : ((r < 5.0) ? 3.0 - (r - 3.0) : 1.0);
                map[((size_t)z * AY + y) * AX + x] = (float)v;
                if (v > 1.0)
                {
                    m0 += v - 1.0;
                    for (a = 0; a < 3; a++)
                    {
                        m1[a] += (v - 1.0) * (p[a] + 0.5) * vs[a];
                        if (p[a] < lo[a])
                            lo[a] = p[a];
                        if (p[a] > hi[a])
                            hi[a] = p[a];
                    }
                }
            }
    rc = CAT_PartitionResample(map, ad, vs, vox, border, &out, od, start, step);
    MU_ASSERT("runs", rc == 0);
    if (rc == 0)
    {
        for (a = 0; a < 3; a++)
        {
            /* voxel j of the lattice lies at (step - 1) / 2 + step * j */
            const double j0 = (start[a] - (step[a] - 1.0) / 2.0) / step[a];
            const double first = lo[a] - border / vs[a], last = hi[a] + border / vs[a];
            const double end = start[a] + step[a] * (od[a] - 1);

            lattice = lattice && fabs(step[a] - vox / vs[a]) < 1e-12 && j0 > -1e-9 &&
                      fabs(j0 - floor(j0 + 0.5)) < 1e-9;
            box = box && start[a] <= first + 1e-9 && start[a] > first - step[a] - 1e-9 &&
                  end >= last - 1e-9 && end < last + step[a] + 1e-9;
        }
        MU_ASSERT("every axis has the step and the lattice of its voxel size", lattice);
        MU_ASSERT("the box is the content and its border in mm, and no more", box);
        for (z = 0; z < od[2]; z++)
            for (y = 0; y < od[1]; y++)
                for (x = 0; x < od[0]; x++)
                {
                    const int p[3] = {x, y, z};
                    const double v = out[((size_t)z * od[1] + y) * od[0] + x] - 1.0;

                    o0 += v;
                    for (a = 0; a < 3; a++)
                        o1[a] += v * (start[a] + step[a] * p[a] + 0.5) * vs[a];
                }
        MU_ASSERT("the content has its volume",
                  fabs(o0 * vox * vox * vox - m0 * vs[0] * vs[1] * vs[2]) <
                      0.02 * m0 * vs[0] * vs[1] * vs[2]);
        MU_ASSERT("... and its centre of mass in mm",
                  fabs(o1[0] / o0 - m1[0] / m0) < 0.05 && fabs(o1[1] / o0 - m1[1] / m0) < 0.05 &&
                      fabs(o1[2] / o0 - m1[2] / m0) < 0.05);
        MU_ASSERT("the centre of mass is where the ball was put",
                  fabs(m1[0] / m0 - c[0]) < 1e-6 && fabs(m1[1] / m0 - c[1]) < 1e-6 &&
                      fabs(m1[2] / m0 - c[2]) < 1e-6);
        free(out);
    }
    free(map);
}

/** \brief A map is sampled where the deformation points to. */
static void
test_map(void)
{
    const int ad[3] = {3, 4, 5};
    const double w2v[16] = {0.5, 0, 0, 1, 0, 0.5, 0, 1, 0, 0, -0.5, 2, 0, 0, 0, 1};
    const float mm[3 * 4] = {0.0f, 1.0f, 2.0f, NAN, 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 1.0f, 40.0f, 0.0f};
    float map[60], out[4];
    int i;

    for (i = 0; i < 60; i++) /* linear, so that the interpolation is exact */
        map[i] = (float)(i % 3 + 10 * (i / 3 % 4) + 100 * (i / 12));
    CAT_PartitionMapToImage(map, ad, w2v, mm, 4, out);
    MU_ASSERT("at a voxel", fabs(out[0] - 211.0) < 1e-4);
    MU_ASSERT("between voxels", fabs(out[1] - 166.5) < 1e-4);
    MU_ASSERT("0 outside", out[2] == 0.0f);
    MU_ASSERT("0 without a position", out[3] == 0.0f);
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
    MU_RUN_TEST(test_map);
    MU_RUN_TEST(test_resample);
    MU_RUN_TEST(test_resample_islands);
    MU_RUN_TEST(test_border);
    MU_RUN_TEST(test_step_tie);
    MU_RUN_TEST(test_no_tissue);
    MU_RUN_TEST(test_options);
    MU_RUN_TEST(test_parts_fill);
    MU_RUN_TEST(test_resample_limits);
    MU_RUN_TEST(test_resample_border);
    MU_RUN_TEST(test_resample_slices);
    MU_RUN_TEST(test_resample_anisotropic);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
