/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Dura and veins at the skull: strips a segmentation labelled as white matter,
 * and the rim a skull-strip left outside the CSF; see CAT_Dura.h.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_Dura.h"
#include "CAT_Math.h"
#include "CAT_NiftiLib.h"
#include "CAT_Vol.h"

/* The limits were set on ten T1 images (3 T and 7 T) by the position of what
   is removed relative to the pial surfaces of CAT26 and FreeSurfer 8, and
   checked on nine others.  The layer below the strip, the CSF of the template
   and the minimum size keep the rule off the cortex together: over the 19
   images it takes about 0.6 ml from inside CAT26's pial surfaces with all three,
   2.4 to 5.5 ml without one of them and 46 ml without any. */
#define DURA_CLOSE 8.0      /* mm by which the brain is closed to its hull */
#define DURA_LABEL 2.5      /* a strip starts from: label at least, */
#define DURA_DEPTH 3.0      /* ... mm below the hull at most, */
#define DURA_BRIGHT 0.95    /* ... intensity of white matter at least, */
#define DURA_WM 0.05        /* ... white matter of the template below, */
#define DURA_CSF 0.10       /* ... its CSF at least (here and below), */
#define DURA_GAP 2.05       /* ... lowest label underneath at most */
#define DURA_REACH 3.0      /* mm towards the inside that "underneath" is */
#define DURA_ON_LABEL 2.25  /* it goes on through: label at least, */
#define DURA_ON_DEPTH 4.0   /* ... mm below the hull at most, */
#define DURA_ON_WM 0.2      /* ... white matter of the template below, */
#define DURA_ON_GAP 2.2     /* ... lowest label underneath at most */
#define DURA_MIN_START 10.0 /* mm^3 of voxels a strip has to start from */
#define DURA_MARGIN 1.0     /* mm on the outer side that go with it */
#define DURA_SIGMA 1.0      /* mm of the Gaussian of the inward direction */

/* An offset within a ball, and its length in mm */
typedef struct
{
    int d[3];
    int i;
    double r;
} BallOffset;

static int
compare_offsets(const void *a, const void *b)
{
    const double x = ((const BallOffset *)a)->r, y = ((const BallOffset *)b)->r;

    if (x != y)
        return (x > y) - (x < y);
    return ((const BallOffset *)a)->i - ((const BallOffset *)b)->i;
}

/* The offsets of all voxels within radius mm but the centre, the nearest
   first; NULL if memory ran out. */
static BallOffset *
ball_offsets(double radius, const double vox[3], const int bd[3], int *n)
{
    int r[3], x, y, z, k, m = 0;
    BallOffset *o;

    for (k = 0; k < 3; k++)
        r[k] = (int)floor(radius / vox[k] + 1e-3);
    o = (BallOffset *)malloc(sizeof(BallOffset) * (size_t)(2 * r[0] + 1) * (2 * r[1] + 1) *
                             (2 * r[2] + 1));
    if (!o)
        return NULL;
    for (z = -r[2]; z <= r[2]; z++)
        for (y = -r[1]; y <= r[1]; y++)
            for (x = -r[0]; x <= r[0]; x++)
            {
                const double l = sqrt(x * vox[0] * x * vox[0] + y * vox[1] * y * vox[1] +
                                      z * vox[2] * z * vox[2]);

                if ((!x && !y && !z) || l > radius + 1e-3)
                    continue;
                o[m].d[0] = x;
                o[m].d[1] = y;
                o[m].d[2] = z;
                o[m].i = x + bd[0] * (y + bd[1] * z);
                o[m++].r = l;
            }
    qsort(o, (size_t)m, sizeof(BallOffset), compare_offsets);
    *n = m;
    return o;
}

/* Trilinear value at a position inside the volume; its last voxel counts */
static double
linear_at(const float *v, const int d[3], const double p[3])
{
    double f[3], s = 0.0;
    int i[3], c, k;

    for (k = 0; k < 3; k++)
    {
        i[k] = (int)floor(p[k]);
        if (i[k] > d[k] - 2)
            i[k] = d[k] - 2;
        f[k] = p[k] - i[k];
    }
    for (c = 0; c < 8; c++)
    {
        const int x = c & 1, y = (c >> 1) & 1, z = c >> 2;

        s += (x ? f[0] : 1.0 - f[0]) * (y ? f[1] : 1.0 - f[1]) * (z ? f[2] : 1.0 - f[2]) *
             v[(i[0] + x) + (size_t)d[0] * ((i[1] + y) + (size_t)d[1] * (i[2] + z))];
    }
    return s;
}

/* Whether p lies inside a volume of dimensions d; false for NaN */
static int
is_inside(const double p[3], const int d[3])
{
    int k;

    for (k = 0; k < 3; k++)
        if (!(p[k] >= 0.0 && p[k] <= d[k] - 1))
            return 0;
    return 1;
}

/* Whether position p of the box, whose corner lies at lo, is in the volume */
static int
in_volume(const int p[3], const int lo[3], const int dims[3])
{
    int k;

    for (k = 0; k < 3; k++)
        if (p[k] + lo[k] < 0 || p[k] + lo[k] >= dims[k])
            return 0;
    return 1;
}

/* The voxel of the volume there */
static size_t
volume_index(const int p[3], const int lo[3], const int dims[3])
{
    return (size_t)(p[0] + lo[0]) +
           (size_t)dims[0] *
               ((size_t)(p[1] + lo[1]) + (size_t)dims[1] * (size_t)(p[2] + lo[2]));
}

/* The depth of every voxel below the hull of the brain in mm; 0 outside of
   it.  The box has to leave more than DURA_CLOSE around the brain.  Returns 0
   or 2. */
static int
hull_depth(const float *lab, int bd[3], double vox[3], float *depth)
{
    const int n = bd[0] * bd[1] * bd[2];
    float *e = (float *)malloc(sizeof(float) * (size_t)n);
    int i;

    if (!e)
        return 2;
    for (i = 0; i < n; i++)
        depth[i] = lab[i] >= 0.5f;
    euclidean_distance(depth, NULL, bd, vox, 0);
    for (i = 0; i < n; i++)
        e[i] = depth[i] > DURA_CLOSE;
    euclidean_distance(e, NULL, bd, vox, 0);
    for (i = 0; i < n; i++)
        depth[i] = !(e[i] > DURA_CLOSE || lab[i] >= 0.5f);
    free(e);
    euclidean_distance(depth, NULL, bd, vox, 0);
    return 0;
}

/* The lowest label on the way from voxel p towards the inside: along the
   gradient of the smoothed depth, in steps of 0.5 mm up to DURA_REACH */
static double
label_below(const float *lab, const float *depth, const int bd[3], const double vox[3],
            const int p[3], const BallOffset *ball, const double *weight, int n_ball)
{
    const int i = p[0] + bd[0] * (p[1] + bd[1] * p[2]);
    double g[3] = {0.0, 0.0, 0.0}, l, s, low = 9.0;
    int j, k;

    for (j = 0; j < n_ball; j++)
    {
        const double w = weight[j] * depth[i + ball[j].i];

        for (k = 0; k < 3; k++)
            g[k] += w * ball[j].d[k] * vox[k];
    }
    l = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
    if (!(l > 0.0))
        return low;
    for (s = 0.5; s <= DURA_REACH + 1e-6; s += 0.5)
    {
        double q[3], v;

        for (k = 0; k < 3; k++)
            q[k] = p[k] + s * g[k] / (l * vox[k]);
        v = linear_at(lab, bd, q);
        if (v < low)
            low = v;
    }
    return low;
}

/**
 * \brief Remove strips of dura and veins that lie at the surface of the
 *        brain and are labelled white matter.
 *
 * Works on a box around the brain that leaves room for the hull, so the
 * result does not depend on the field of view.  The template and the way
 * towards the inside are only looked at where label and depth allow a strip.
 *
 * \param label     (in/out) label map: 0 background, 1 CSF, 2 GM, 3 WM
 * \param src       (in)  bias-corrected image on the same grid
 * \param pos       (in)  position of every voxel in template space in mm
 * \param mask      (in)  optional (NULL): zero where there is no data
 * \param region    (in)  optional (NULL): 1 cerebrum, 2 cerebellum and
 *                        brainstem, 0 not known; strips only lie where the
 *                        nearest known voxel is cerebrum
 * \param dims      (in)  {nx, ny, nz}
 * \param voxelsize (in)  voxel size in mm
 * \param tpl       (in)  template, volumes in the order GM, WM, CSF
 * \param tdims     (in)  its dimensions, at least 2
 * \param t_world2vox (in) matrix from mm to its voxels
 * \param removed   (out) optional (NULL): 1 where the label became CSF
 * \param res       (out) optional (NULL): summary
 * \return 0 on success, 1 for invalid arguments, 2 if memory ran out
 */
int CAT_DuraRemove(float *label, const float *src, const float *pos, const unsigned char *mask,
                   const unsigned char *region, const int dims[3], const double voxelsize[3],
                   const float *tpl, const int tdims[3], const double t_world2vox[16],
                   unsigned char *removed, CAT_DuraResult *res)
{
    enum { MAY = 1, START = 2, SEEN = 4, STRIP = 8, BESIDE = 16 };
    CAT_DuraResult r = {0, 0.0, 0.0};
    float *lab = NULL, *depth = NULL, *known = NULL;
    unsigned char *state = NULL;
    BallOffset *ball = NULL, *rim = NULL;
    double *weight = NULL, vox[3], wm = 0.0, voxvol;
    int *queue = NULL, lo[3], hi[3], bd[3], step[6], p[3], k, j, i, n_ball, n_rim, ret = 2;
    int head, tail, first;
    size_t n, nt, v, n_wm = 0, nb;

    if (res)
        *res = r;
    if (!label || !src || !pos || !dims || !voxelsize || !tpl || !tdims || !t_world2vox)
        return 1;
    for (k = 0; k < 3; k++)
    {
        vox[k] = fabs(voxelsize[k]);
        if (dims[k] < 1 || tdims[k] < 2 || !(vox[k] > 0.0) || !isfinite(vox[k]))
            return 1;
        lo[k] = dims[k];
        hi[k] = -1;
    }
    voxvol = vox[0] * vox[1] * vox[2];
    n = (size_t)dims[0] * dims[1] * dims[2];
    nt = (size_t)tdims[0] * tdims[1] * tdims[2];
    if (removed)
        memset(removed, 0, n);

    /* the box of the brain and the intensity of white matter */
    for (v = 0, p[2] = 0; p[2] < dims[2]; p[2]++)
        for (p[1] = 0; p[1] < dims[1]; p[1]++)
            for (p[0] = 0; p[0] < dims[0]; p[0]++, v++)
            {
                if (!(label[v] >= 0.5f))
                    continue;
                for (k = 0; k < 3; k++)
                {
                    if (p[k] < lo[k])
                        lo[k] = p[k];
                    if (p[k] > hi[k])
                        hi[k] = p[k];
                }
                if (label[v] > 2.95f && isfinite(src[v]) && (!mask || mask[v]))
                {
                    wm += src[v];
                    n_wm++;
                }
            }
    if (!n_wm)
        return 0;
    wm /= (double)n_wm;
    for (nb = 1, k = 0; k < 3; k++)
    {
        const int margin = (int)ceil(DURA_CLOSE / vox[k]) + 2;

        lo[k] -= margin;
        bd[k] = hi[k] + margin - lo[k] + 1;
        nb *= (size_t)bd[k];
    }
    if (nb > 2147483647)
        return 1;
    lab = (float *)calloc(nb, sizeof(float));
    depth = (float *)malloc(sizeof(float) * nb);
    state = (unsigned char *)calloc(nb, 1);
    ball = ball_offsets(2.5 * DURA_SIGMA, vox, bd, &n_ball);
    rim = ball_offsets(DURA_MARGIN, vox, bd, &n_rim);
    if (!lab || !depth || !state || !ball || !rim)
        goto done;
    weight = (double *)malloc(sizeof(double) * (size_t)(n_ball + 1));
    if (!weight)
        goto done;
    for (j = 0; j < n_ball; j++)
        weight[j] = exp(-0.5 * ball[j].r * ball[j].r / (DURA_SIGMA * DURA_SIGMA));

    for (i = 0, p[2] = 0; p[2] < bd[2]; p[2]++)
        for (p[1] = 0; p[1] < bd[1]; p[1]++)
            for (p[0] = 0; p[0] < bd[0]; p[0]++, i++)
                if (in_volume(p, lo, dims) && label[volume_index(p, lo, dims)] > 0.0f)
                    lab[i] = label[volume_index(p, lo, dims)];
    if (region)
    {
        /* what the nearest voxel is that the atlas names */
        float *near_to = (float *)calloc(nb, sizeof(float));

        known = (float *)calloc(nb, sizeof(float));
        if (!known || !near_to)
        {
            free(near_to);
            goto done;
        }
        for (i = 0, p[2] = 0; p[2] < bd[2]; p[2]++)
            for (p[1] = 0; p[1] < bd[1]; p[1]++)
                for (p[0] = 0; p[0] < bd[0]; p[0]++, i++)
                    if (in_volume(p, lo, dims))
                        known[i] = region[volume_index(p, lo, dims)];
        memcpy(near_to, known, sizeof(float) * nb);
        euclidean_distance_src(near_to, NULL, bd, vox, 0, known, depth);
        memcpy(known, depth, sizeof(float) * nb);
        free(near_to);
    }
    if (hull_depth(lab, bd, vox, depth))
        goto done;

    /* where a strip may be, and where it may start */
    for (tail = 0, i = 0, p[2] = 0; p[2] < bd[2]; p[2]++)
        for (p[1] = 0; p[1] < bd[1]; p[1]++)
            for (p[0] = 0; p[0] < bd[0]; p[0]++, i++)
            {
                double q[3], pwm, below;

                if (lab[i] < DURA_ON_LABEL || depth[i] > DURA_ON_DEPTH)
                    continue;
                v = volume_index(p, lo, dims);
                if ((mask && !mask[v]) || !isfinite(src[v]) || (known && known[i] != 1.0f))
                    continue;
                for (k = 0; k < 3; k++)
                    q[k] = t_world2vox[4 * k] * pos[v] + t_world2vox[4 * k + 1] * pos[n + v] +
                           t_world2vox[4 * k + 2] * pos[2 * n + v] + t_world2vox[4 * k + 3];
                if (!is_inside(q, tdims))
                    continue;
                pwm = linear_at(tpl + nt, tdims, q);
                if (pwm >= DURA_ON_WM || linear_at(tpl + 2 * nt, tdims, q) < DURA_CSF)
                    continue;
                below = label_below(lab, depth, bd, vox, p, ball, weight, n_ball);
                if (below > DURA_ON_GAP)
                    continue;
                state[i] = MAY;
                tail++;
                if (lab[i] >= DURA_LABEL && depth[i] <= DURA_DEPTH && pwm < DURA_WM &&
                    src[v] >= DURA_BRIGHT * wm && below <= DURA_GAP)
                    state[i] |= START;
            }
    queue = (int *)malloc(sizeof(int) * ((size_t)tail + 1));
    if (!queue)
        goto done;

    /* the connected strips that hold enough voxels to start from */
    step[0] = 1;
    step[2] = bd[0];
    step[4] = bd[0] * bd[1];
    for (k = 0; k < 6; k += 2)
        step[k + 1] = -step[k];
    for (tail = 0, i = 0; i < (int)nb; i++)
    {
        int n_start = 0;

        if (!(state[i] & START) || (state[i] & SEEN))
            continue;
        first = head = tail;
        state[i] |= SEEN;
        queue[tail++] = i;
        while (head < tail)
        {
            const int c = queue[head++];

            n_start += (state[c] & START) != 0;
            for (k = 0; k < 6; k++)
                if ((state[c + step[k]] & (MAY | SEEN)) == MAY)
                {
                    state[c + step[k]] |= SEEN;
                    queue[tail++] = c + step[k];
                }
        }
        if (n_start * voxvol < DURA_MIN_START)
        {
            tail = first; /* seen, and too small */
            continue;
        }
        r.n_strips++;
        for (j = first; j < tail; j++)
            state[queue[j]] |= STRIP;
    }

    /* what lies on the outer side of a strip goes with it */
    for (head = 0; head < tail; head++)
        for (j = 0; j < n_rim; j++)
        {
            const int c = queue[head] + rim[j].i;
            int m;

            if ((state[c] & (STRIP | BESIDE)) || !(lab[c] > 1.0f))
                continue;
            for (m = 0; !(state[c + rim[m].i] & STRIP); m++)
                ; /* the nearest voxel of a strip; there is one */
            if (depth[c] <= depth[c + rim[m].i])
                state[c] |= BESIDE;
        }

    for (i = 0, p[2] = 0; p[2] < bd[2]; p[2]++)
        for (p[1] = 0; p[1] < bd[1]; p[1]++)
            for (p[0] = 0; p[0] < bd[0]; p[0]++, i++)
            {
                if (!(state[i] & (STRIP | BESIDE)))
                    continue;
                v = volume_index(p, lo, dims);
                if (mask && !mask[v])
                    continue;
                r.wm_ml += lab[i] >= 2.5f;
                r.tissue_ml += lab[i] >= 1.5f;
                label[v] = 1.0f;
                if (removed)
                    removed[v] = 1;
            }
    r.wm_ml *= voxvol / 1000.0;
    r.tissue_ml *= voxvol / 1000.0;
    if (res)
        *res = r;
    ret = 0;

done:
    free(lab);
    free(depth);
    free(known);
    free(state);
    free(ball);
    free(rim);
    free(weight);
    free(queue);
    return ret;
}

/* -------------------------------------------------------------------------
 * The rim a skull-strip leaves outside the CSF
 * ------------------------------------------------------------------------- */

#define RIM_GRID 1.0         /* mm: the grid the rim is looked for on */
#define RIM_GAP 1.0          /* mm of CSF between it and the tissue */
#define RIM_BAND 4.0         /* mm it lies from the edge of the brain at most */
#define RIM_PEEL 2.0         /* mm around it that go with it on the outer side */
#define RIM_MIN_CONTRAST 0.35 /* (GM - CSF) / (WM - CSF) */
#define RIM_MIN_VOXELS 1000  /* of a tissue, for its level */
#define RIM_TISSUE 1.5f      /* label of the brain tissue: at least this */

/* Mean over blocks of f voxels of a volume in a box of it, which starts at lo;
   what a block covers beyond the volume counts as 0. */
static void
block_mean(const float *v, const int dims[3], const int lo[3], const int f[3], const int cd[3],
           float *out)
{
    const float norm = 1.0f / (float)(f[0] * f[1] * f[2]);
    int p[3], q[3];

    for (p[2] = 0; p[2] < cd[2]; p[2]++)
        for (p[1] = 0; p[1] < cd[1]; p[1]++)
            for (p[0] = 0; p[0] < cd[0]; p[0]++)
            {
                float sum = 0.0f;

                for (q[2] = 0; q[2] < f[2]; q[2]++)
                    for (q[1] = 0; q[1] < f[1]; q[1]++)
                        for (q[0] = 0; q[0] < f[0]; q[0]++)
                        {
                            const int x = lo[0] + p[0] * f[0] + q[0];
                            const int y = lo[1] + p[1] * f[1] + q[1];
                            const int z = lo[2] + p[2] * f[2] + q[2];

                            if (x < dims[0] && y < dims[1] && z < dims[2])
                                sum += v[x + (size_t)dims[0] * (y + (size_t)dims[1] * z)];
                        }
                *out++ = sum * norm;
            }
}

/* Trilinear value of a mask of blocks at a voxel of the grid the blocks were
   made from, q voxels from the start of the box. */
static double
mask_at(const unsigned char *mask, const int cd[3], const int f[3], const int q[3])
{
    double w[3], sum = 0.0;
    int c[3], k, corner;

    for (k = 0; k < 3; k++)
    {
        const double p = fmin(fmax((q[k] + 0.5) / f[k] - 0.5, 0.0), cd[k] - 1.0);

        c[k] = (int)p;
        w[k] = p - c[k];
    }
    for (corner = 0; corner < 8; corner++)
    {
        const int dx = corner & 1, dy = (corner >> 1) & 1, dz = corner >> 2;
        const double weight =
            (dx ? w[0] : 1.0 - w[0]) * (dy ? w[1] : 1.0 - w[1]) * (dz ? w[2] : 1.0 - w[2]);

        if (weight > 0.0)
            sum += weight *
                   mask[c[0] + dx + (size_t)cd[0] * (c[1] + dy + (size_t)cd[1] * (c[2] + dz))];
    }
    return sum;
}

/* Opening over faces: what a cross of seven voxels fits into. */
static int
open_faces(unsigned char *mask, int dims[3])
{
    const size_t nx = (size_t)dims[0], nxy = nx * dims[1], n = nxy * dims[2];
    unsigned char *in = (unsigned char *)malloc(n);
    size_t i;

    if (!in)
        return 2;
    memcpy(in, mask, n);
    for (i = 0; i < n; i++)
    {
        const size_t x = i % nx, y = i % nxy / nx, z = i / nxy;

        mask[i] = in[i] && x > 0 && x < nx - 1 && y > 0 && y < (size_t)dims[1] - 1 && z > 0 &&
                  z < (size_t)dims[2] - 1 && in[i - 1] && in[i + 1] && in[i - nx] && in[i + nx] &&
                  in[i - nxy] && in[i + nxy];
    }
    free(in);
    morph_dilate_geodesic(mask, NULL, dims, 1, 1);
    return 0;
}

/* The median of the voxels of src inside whose label lies between low and
   high; 0 if they are too few.  buf holds n values. */
static double
level_of(const float *src, const float *label, const unsigned char *inside, size_t n, float low,
         float high, float *buf)
{
    size_t i;
    ptrdiff_t m = 0;

    for (i = 0; i < n; i++)
        if (inside[i] && label[i] > low && label[i] < high)
            buf[m++] = src[i];
    if (m < RIM_MIN_VOXELS)
        return 0.0;
    return 0.5 * ((double)select_kth_float(buf, m, (m - 1) / 2) +
                  (double)select_kth_float(buf, m, m / 2));
}

/* Distance in mm of every voxel to the nearest one where mask is value. */
static void
distance_to(const unsigned char *mask, int value, int dims[3], double vox[3], float *dist)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    size_t i;

    for (i = 0; i < n; i++)
        dist[i] = mask[i] == value;
    euclidean_distance(dist, NULL, dims, vox, 0);
}

/* The rim on the grid it is looked for on: found becomes 1 there.  The return
   value is 0 or 2, and res gets the levels. */
static int
find_rim(const float *src, const float *label, const unsigned char *inside, int dims[3],
         double vox[3], unsigned char *found, CAT_DuraRimResult *res)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    unsigned char *tissue = (unsigned char *)malloc(n), *kept = (unsigned char *)malloc(n);
    unsigned char *dura = (unsigned char *)malloc(n);
    float *d_tissue = (float *)malloc(sizeof(float) * n);
    float *d_edge = (float *)malloc(sizeof(float) * n);
    float *d_dura = (float *)malloc(sizeof(float) * n);
    float *depth = (float *)malloc(sizeof(float) * n);
    const double *lev = res->levels;
    size_t i, m = 0;
    int ret = (tissue && kept && dura && d_tissue && d_edge && d_dura && depth) ? 0 : 2;

    memset(found, 0, n);
    if (ret)
        goto done;
    res->levels[0] = level_of(src, label, inside, n, 0.9f, 1.1f, depth);
    res->levels[1] = level_of(src, label, inside, n, 1.9f, 2.1f, depth);
    res->levels[2] = level_of(src, label, inside, n, 2.9f, INFINITY, depth);
    if (!(lev[0] > 0.0 && lev[1] > 0.0 && lev[2] > lev[0]) ||
        (lev[1] - lev[0]) < RIM_MIN_CONTRAST * (lev[2] - lev[0]))
    {
        res->skipped = 1;
        goto done;
    }

    /* opened, so that a sheet of dura labelled grey matter is no tissue */
    for (i = 0; i < n; i++)
        tissue[i] = label[i] >= RIM_TISSUE;
    ret = open_faces(tissue, dims);
    if (ret)
        goto done;
    keep_largest_cluster(tissue, 0.5, dims, DT_UINT8, 0, 1, 26);
    for (i = 0; i < n; i++)
        m += (tissue[i] = tissue[i] != 0);
    if (!m)
        goto done;
    distance_to(tissue, 1, dims, vox, d_tissue);
    distance_to(inside, 0, dims, vox, d_edge);
    for (i = 0, m = 0; i < n; i++)
    {
        dura[i] = inside[i] && src[i] > 0.5 * (lev[0] + lev[1]) && d_tissue[i] > RIM_GAP &&
                  d_edge[i] < d_tissue[i] && d_edge[i] < RIM_BAND;
        m += dura[i];
    }
    if (!m)
        goto done;

    /* what lies outside of a dura voxel: close to it, and no deeper */
    for (i = 0; i < n; i++)
        d_dura[i] = dura[i];
    euclidean_distance_src(d_dura, NULL, dims, vox, 0, d_edge, depth);
    for (i = 0; i < n; i++)
        kept[i] = inside[i] && (tissue[i] || d_dura[i] > RIM_PEEL || d_edge[i] > depth[i]);

    /* the slivers this leaves, and pieces it cut off, near the dura */
    ret = open_faces(kept, dims);
    if (ret)
        goto done;
    keep_largest_cluster(kept, 0.5, dims, DT_UINT8, 0, 1, 26);
    for (i = 0; i < n; i++)
        kept[i] = kept[i] != 0;
    ret = fill_voids(kept, dims);
    for (i = 0; !ret && i < n; i++)
        found[i] = inside[i] && !kept[i] && !tissue[i] && d_dura[i] <= 2.0 * RIM_PEEL;

done:
    free(tissue);
    free(kept);
    free(dura);
    free(d_tissue);
    free(d_edge);
    free(d_dura);
    free(depth);
    return ret;
}

/**
 * \brief Find the rim of dura that a skull-strip leaves outside the CSF.
 *
 * See the header.
 *
 * \param src       (in)  bias-corrected image, not above 0 outside of the brain
 * \param label     (in)  label map: 0 background, 1 CSF, 2 GM, 3 WM
 * \param dims      (in)  {nx, ny, nz}
 * \param voxelsize (in)  voxel size in mm
 * \param rim       (out) 1 in the voxels of the rim, 0 elsewhere
 * \param res       (out) optional (NULL): summary
 * \return 0 on success, 1 for invalid arguments, 2 if memory ran out
 */
int CAT_DuraRim(const float *src, const float *label, const int dims[3],
                const double voxelsize[3], unsigned char *rim, CAT_DuraRimResult *res)
{
    CAT_DuraRimResult r = {{0.0, 0.0, 0.0}, 0.0, 0};
    unsigned char *inside = NULL, *found = NULL, *near_rim = NULL, *bright = NULL;
    float *csrc = NULL, *clabel = NULL, *share = NULL;
    double cvox[3], threshold;
    int lo[3], hi[3], f[3], cd[3], bd[3], q[3], k, ret = 0, steps = 1;
    size_t n, cn, bn, i;

    if (!src || !label || !dims || !voxelsize || !rim)
        return 1;
    for (k = 0; k < 3; k++)
        if (dims[k] < 1 || !isfinite(voxelsize[k]) || !(voxelsize[k] > 0.0))
            return 1;
    n = (size_t)dims[0] * dims[1] * dims[2];
    memset(rim, 0, n);
    if (res)
        *res = r;

    /* the box of the brain, with a margin, in whole blocks of voxels */
    for (k = 0; k < 3; k++)
    {
        lo[k] = dims[k];
        hi[k] = -1;
        f[k] = (int)fmin(dims[k], fmax(1.0, rint(RIM_GRID / voxelsize[k])));
        steps = (f[k] > steps) ? f[k] : steps;
    }
    for (i = 0; i < n; i++)
    {
        const int p[3] = {(int)(i % dims[0]), (int)(i / dims[0] % dims[1]),
                          (int)(i / dims[0] / dims[1])};

        for (k = 0; src[i] > 0.0f && k < 3; k++)
        {
            lo[k] = (p[k] < lo[k]) ? p[k] : lo[k];
            hi[k] = (p[k] > hi[k]) ? p[k] : hi[k];
        }
    }
    if (hi[0] < 0)
        return 0;
    for (k = 0; k < 3; k++)
    {
        lo[k] = (lo[k] > 2 * steps) ? lo[k] - 2 * steps : 0;
        hi[k] = (hi[k] + 2 * steps < dims[k]) ? hi[k] + 2 * steps : dims[k] - 1;
        bd[k] = hi[k] - lo[k] + 1;
        cd[k] = (bd[k] + f[k] - 1) / f[k];
        cvox[k] = voxelsize[k] * f[k];
    }
    cn = (size_t)cd[0] * cd[1] * cd[2];
    bn = (size_t)bd[0] * bd[1] * bd[2];
    csrc = (float *)malloc(sizeof(float) * cn);
    clabel = (float *)malloc(sizeof(float) * cn);
    share = (float *)malloc(sizeof(float) * n);
    inside = (unsigned char *)malloc(cn);
    found = (unsigned char *)malloc(cn);
    if (!csrc || !clabel || !share || !inside || !found)
    {
        ret = 2;
        goto done;
    }
    for (i = 0; i < n; i++)
        share[i] = src[i] > 0.0f;
    block_mean(share, dims, lo, f, cd, clabel);
    for (i = 0; i < cn; i++)
        inside[i] = clabel[i] > 0.5f;
    free(share);
    share = NULL;
    block_mean(src, dims, lo, f, cd, csrc);
    block_mean(label, dims, lo, f, cd, clabel);
    ret = find_rim(csrc, clabel, inside, cd, cvox, found, &r);
    if (ret)
        goto done;
    threshold = 0.5 * (r.levels[0] + r.levels[1]);
    for (i = 0, k = 0; i < cn; i++)
        k |= found[i];
    if (!k)
        goto done;

    /* the edge on the grid of the image, within a block of the rim: what the
       blocks do not keep, which also takes the fringe outside of them */
    for (i = 0; i < cn; i++)
        inside[i] = inside[i] && !found[i]; /* now what is kept */
    morph_box(found, found, cd, 1, MORPH_BOX_DILATE);
    near_rim = (unsigned char *)malloc(bn);
    bright = (unsigned char *)malloc(bn);
    if (!near_rim || !bright)
    {
        ret = 2;
        goto done;
    }
    for (q[2] = 0, i = 0; q[2] < bd[2]; q[2]++)
        for (q[1] = 0; q[1] < bd[1]; q[1]++)
            for (q[0] = 0; q[0] < bd[0]; q[0]++, i++)
            {
                const size_t j = lo[0] + q[0] + (size_t)dims[0] * (lo[1] + q[1] +
                                                                  (size_t)dims[1] * (lo[2] + q[2]));
                const int zone = src[j] > 0.0f && mask_at(found, cd, f, q) > 0.5;

                near_rim[i] = zone && !(mask_at(inside, cd, f, q) > 0.5);
                /* a block mixes the inner fringe of the dura with the CSF
                   below it, so the rim grows back into what is bright */
                bright[i] = near_rim[i] || (zone && src[j] > threshold && label[j] < RIM_TISSUE);
            }
    for (k = 0; steps > 1 && k < steps; k++)
        morph_dilate_geodesic(near_rim, bright, bd, 1, 1); /* over faces */
    for (q[2] = 0, i = 0; q[2] < bd[2]; q[2]++)
        for (q[1] = 0; q[1] < bd[1]; q[1]++)
            for (q[0] = 0; q[0] < bd[0]; q[0]++, i++)
                if (near_rim[i])
                {
                    rim[lo[0] + q[0] +
                        (size_t)dims[0] * (lo[1] + q[1] + (size_t)dims[1] * (lo[2] + q[2]))] = 1;
                    r.ml += voxelsize[0] * voxelsize[1] * voxelsize[2] / 1000.0;
                }

done:
    if (!ret && res)
        *res = r;
    free(csrc);
    free(clabel);
    free(share);
    free(inside);
    free(found);
    free(near_rim);
    free(bright);
    return ret;
}
