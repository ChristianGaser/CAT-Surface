/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Bright dura and veins at the skull that a segmentation labelled as white
 * matter; see CAT_Dura.h.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_Dura.h"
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
