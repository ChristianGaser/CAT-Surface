/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * The network stages of T1Prep without the networks.  See CAT_BrainNet.h.
 *
 * Inside this file a volume is in the order of the networks: its first axis,
 * the fastest one, runs towards superior, the second towards anterior and the
 * third towards right.
 *
 * Copyright Christian Gaser, University of Jena.
 *
 * The skull-strip is a port of deepbet (https://github.com/wwu-mmll/deepbet),
 * the segmentation one of deepmriprep (https://github.com/wwu-mmll/deepmriprep).
 * Their licence requires this notice:
 *
 * MIT License
 *
 * Copyright (c) 2023, 2024 Medical Machine Learning Lab - University of Muenster
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_BrainNet.h"
#include "CAT_Math.h"
#include "CAT_SegmentGrid.h"
#include "CAT_UnifiedSeg.h"
#include "CAT_Vol.h"

#define BOX_SIZE 128   /* the box network sees the image at 128^3 */
#define BRAIN_SIZE 256 /* the brain network sees the box at 256^3 */

/* The static functions below return what the CAT_BrainNet functions return: 0,
   2 if memory ran out, 3 if a network failed, 4 if there is no brain. */

/* =========================================================================
 * Sampling and intensities
 * ========================================================================= */

/* The input voxel that output voxel i takes when n_in voxels become n_out:
   torch's mode "nearest-exact".  Single precision is part of the definition:
   on the way back from 256 voxels, double precision takes another voxel for one
   box size in six (159, 189 and 206 are among them). */
static int
nearest_index(int n_in, int n_out, int i)
{
    const float scale = (float)n_in / (float)n_out;
    const int k = (int)floorf(((float)i + 0.5f) * scale);

    return (k < n_in) ? k : n_in - 1;
}

/* Table of nearest_index() for the three axes, each with an offset; NULL if
   memory ran out.  The axes follow one another. */
static int *
nearest_indices(const int idims[3], const int start[3], const int odims[3])
{
    int *index = (int *)malloc(sizeof(int) * ((size_t)odims[0] + odims[1] + odims[2]));
    int a, i, n = 0;

    if (!index)
        return NULL;
    for (a = 0; a < 3; a++)
        for (i = 0; i < odims[a]; i++)
            index[n++] = start[a] + nearest_index(idims[a], odims[a], i);
    return index;
}

/* Resample the box of vol that begins at start and has bdims voxels to size^3
   voxels. */
static int
resample_box(const float *vol, const int dims[3], const int start[3], const int bdims[3],
           int size, float *out)
{
    const int odims[3] = {size, size, size};
    int *index = nearest_indices(bdims, start, odims);
    int i, j, k;

    if (!index)
        return 2;
    for (k = 0; k < size; k++)
        for (j = 0; j < size; j++)
        {
            const float *row = vol + (size_t)dims[0] *
                                         (index[size + j] + (size_t)dims[1] * index[2 * size + k]);

            for (i = 0; i < size; i++)
                *out++ = row[index[i]];
        }
    free(index);
    return 0;
}

/* Quantile q (0..1) of the n values, which are reordered: torch.quantile,
   linear between the two values around the rank. */
static float
quantile(float *a, size_t n, float q)
{
    const float rank = q * (float)(n - 1);
    const size_t k = (size_t)rank;
    const float w = rank - (float)k, low = select_kth_float(a, n, k);
    float high = low;
    size_t i;

    if (k + 1 < n)
        for (high = a[k + 1], i = k + 2; i < n; i++)
            if (a[i] < high)
                high = a[i];
    return (w < 0.5f) ? low + w * (high - low) : high - (high - low) * (1.0f - w);
}

/* The intensities between which the networks see an image: the percentiles 0.5
   and 99.5 of the n values, which are reordered. */
static int
robust_range(float *values, size_t n, float *low, float *high)
{
    if (!n)
        return 4;
    *low = quantile(values, n, 0.005f);
    *high = quantile(values, n, 0.995f);
    return (*high > *low) ? 0 : 4;
}

/* deepbet's scaling: clip to [low, high], standardise, and shift to the mean
   and standard deviation of ImageNet. */
static int
standardise(float *x, size_t n, float low, float high)
{
    double sum = 0.0, sum2 = 0.0, sd;
    float mean;
    size_t i;

    for (i = 0; i < n; i++)
    {
        const float v = (x[i] - low) / (high - low);

        x[i] = (v > 1.0f) ? 1.0f : (v > 0.0f) ? v : 0.0f;
        sum += x[i];
    }
    sum /= (double)n;
    for (i = 0; i < n; i++)
        sum2 += (x[i] - sum) * (x[i] - sum);
    sd = sqrt(sum2 / (double)(n - 1));
    if (!(sd > 0.0))
        return 4;
    mean = (float)sum;
    for (i = 0; i < n; i++)
        x[i] = 0.226f * ((x[i] - mean) / (float)sd) + 0.449f;
    return 0;
}

/* =========================================================================
 * Masks
 * ========================================================================= */

/* Keep the largest component (26 neighbours) of a mask of 0 and 1; of equally
   large ones the first, where keep_largest_cluster() of CAT_Vol keeps all. */
static int
largest_component(unsigned char *mask, const int dims[3])
{
    const int nx = dims[0], ny = dims[1], nz = dims[2], nxy = nx * ny, n = nxy * nz;
    int *queue, count = 0, end = 0, first = 0, size = 0, i;

    for (i = 0; i < n; i++)
        count += mask[i];
    if (!count)
        return 4;
    /* the voxels of all components, one component after the other */
    queue = (int *)malloc(sizeof(int) * (size_t)count);
    if (!queue)
        return 2;
    for (i = 0; i < n; i++)
    {
        const int begin = end;
        int cur;

        if (!mask[i])
            continue;
        mask[i] = 0;
        queue[end++] = i;
        for (cur = begin; cur < end; cur++)
        {
            const int x = queue[cur] % nx, y = (queue[cur] / nx) % ny, z = queue[cur] / nxy;
            int u, v, w;

            for (w = (z > 0) ? z - 1 : 0; w <= z + 1 && w < nz; w++)
                for (v = (y > 0) ? y - 1 : 0; v <= y + 1 && v < ny; v++)
                    for (u = (x > 0) ? x - 1 : 0; u <= x + 1 && u < nx; u++)
                    {
                        const int m = u + nx * v + nxy * w;

                        if (mask[m])
                        {
                            mask[m] = 0;
                            queue[end++] = m;
                        }
                    }
        }
        if (end - begin > size)
        {
            size = end - begin;
            first = begin;
        }
    }
    for (i = 0; i < size; i++)
        mask[queue[first + i]] = 1;
    free(queue);
    return 0;
}

/* =========================================================================
 * Skull-stripping
 * ========================================================================= */

/* The box of the head on a grid of dims, from the head mask of the box
   network: along each axis the range in which more than 2% of the mask's
   planes are head, 10% wider on both sides.  Single precision and rounding to
   even, as deepbet computes it. */
static int
head_box(const unsigned char *head, const int dims[3], int start[3], int bdims[3])
{
    const float margin = 0.1f;
    int count[3][BOX_SIZE], a, i, j, k;

    memset(count, 0, sizeof(count));
    for (k = 0; k < BOX_SIZE; k++)
        for (j = 0; j < BOX_SIZE; j++)
            for (i = 0; i < BOX_SIZE; i++)
                if (*head++)
                {
                    count[0][i]++;
                    count[1][j]++;
                    count[2][k]++;
                }
    for (a = 0; a < 3; a++)
    {
        const float scale = (float)dims[a] / (float)BOX_SIZE;
        int first = -1, last = -1, end;
        float centre, size;

        for (i = 0; i < BOX_SIZE; i++)
            if ((float)count[a][i] / (float)(BOX_SIZE * BOX_SIZE) > 0.02f)
            {
                first = (first < 0) ? i : first;
                last = i;
            }
        if (first < 0)
            return 4;
        centre = rintf(scale * ((float)(last + 1 + first) / 2.0f));
        size = rintf((1.0f + 2.0f * margin) * (scale * (float)(last + 1 - first)));
        start[a] = (int)(centre - size / 2.0f);
        start[a] = (start[a] > 0) ? start[a] : 0;
        end = (int)(centre + size / 2.0f);
        end = (end < dims[a]) ? end : dims[a];
        bdims[a] = end - start[a];
        if (bdims[a] < 1)
            return 4;
    }
    return 0;
}

/* The first part of the skull-strip: the box of the head, and the intensities
   low and high between which the networks see the image.  in holds one volume
   of the box network, out two. */
static int
find_head(const float *x, const int dims[3], const CAT_Net *net, float *in, float *out,
          int start[3], int bdims[3], float *low, float *high)
{
    const int idims[4] = {1, BOX_SIZE, BOX_SIZE, BOX_SIZE};
    const int odims[4] = {2, BOX_SIZE, BOX_SIZE, BOX_SIZE};
    const int zero[3] = {0, 0, 0};
    const size_t n = (size_t)BOX_SIZE * BOX_SIZE * BOX_SIZE;
    const int size[3] = {BOX_SIZE, BOX_SIZE, BOX_SIZE};
    unsigned char *head;
    size_t i;
    int ret;

    if (resample_box(x, dims, zero, dims, BOX_SIZE, in))
        return 2;
    memcpy(out, in, sizeof(float) * n);
    if (robust_range(out, n, low, high) || standardise(in, n, *low, *high))
        return 4;
    if (net->run(net->ctx, "brain_extraction_bbox_model", idims, in, odims, out))
        return 3;

    head = (unsigned char *)malloc(n);
    if (!head)
        return 2;
    for (i = 0; i < n; i++)
        head[i] = (out[n + i] > 0.5f);
    ret = largest_component(head, size);
    if (!ret)
        ret = head_box(head, dims, start, bdims);
    free(head);
    return ret;
}

/* The second part: the probability of brain at 256^3 voxels of the box, in the
   second volume of out. */
static int
find_brain(const float *x, const int dims[3], const CAT_Net *net, float *in, float *out,
           const int start[3], const int bdims[3], float low, float high)
{
    const int idims[4] = {1, BRAIN_SIZE, BRAIN_SIZE, BRAIN_SIZE};
    const int odims[4] = {2, BRAIN_SIZE, BRAIN_SIZE, BRAIN_SIZE};

    if (resample_box(x, dims, start, bdims, BRAIN_SIZE, in))
        return 2;
    if (standardise(in, (size_t)BRAIN_SIZE * BRAIN_SIZE * BRAIN_SIZE, low, high))
        return 4;
    return net->run(net->ctx, "brain_extraction_model", idims, in, odims, out) ? 3 : 0;
}

/* The last part: from the probability of the brain network to the mask on the
   whole grid (both in the order of the networks), and with prob the
   probability there. */
static int
brain_mask(const float *brain, float threshold, const int dims[3], const int start[3],
           const int bdims[3], unsigned char *mask, float *prob)
{
    const int size[3] = {BRAIN_SIZE, BRAIN_SIZE, BRAIN_SIZE}, zero[3] = {0, 0, 0};
    const size_t nb = (size_t)bdims[0] * bdims[1] * bdims[2];
    unsigned char *box = (unsigned char *)malloc(nb), *b = box;
    int *ix = nearest_indices(size, zero, bdims);
    int i, j, k, ret = 2;

    if (box && ix)
    {
        const int *iy = ix + bdims[0], *iz = iy + bdims[1];

        for (k = 0; k < bdims[2]; k++)
            for (j = 0; j < bdims[1]; j++)
            {
                const float *row = brain + (size_t)BRAIN_SIZE *
                                               (iy[j] + (size_t)BRAIN_SIZE * iz[k]);
                const size_t o = start[0] + (size_t)dims[0] *
                                                (start[1] + j + (size_t)dims[1] * (start[2] + k));

                for (i = 0; i < bdims[0]; i++)
                {
                    *b++ = (row[ix[i]] > threshold);
                    if (prob)
                        prob[o + i] = row[ix[i]];
                }
            }
        ret = largest_component(box, bdims);
        if (!ret)
            ret = fill_voids(box, bdims);
        for (k = 0, b = box; k < bdims[2] && !ret; k++)
            for (j = 0; j < bdims[1]; j++, b += bdims[0])
                memcpy(mask + start[0] + (size_t)dims[0] * (start[1] + j +
                                                            (size_t)dims[1] * (start[2] + k)),
                       b, (size_t)bdims[0]);
    }
    free(box);
    free(ix);
    return ret;
}

/**
 * \brief Skull-strip an image with deepbet's networks.
 *
 * See CAT_BrainNet.h.
 *
 * \param img       (in)  image, x fastest; voxels that are not finite count
 *                        as 0
 * \param dims      (in)  its dimensions
 * \param mat       (in)  its voxel-to-world matrix (row-major, 0-based)
 * \param threshold (in)  probability above which a voxel is brain
 * \param net       (in)  runs the two networks
 * \param mask      (out) 1 in the brain, 0 elsewhere, on the grid of img
 * \param prob      (out) optional (NULL): probability of brain, 0 outside
 *                        the box
 * \return 0 on success, 1 for invalid arguments, 2 if memory ran out, 3 if a
 *         network failed, 4 if there is no head or no brain in the image
 */
int
CAT_BrainNetStrip(const float *img, const int dims[3], const double mat[16], double threshold,
                  const CAT_Net *net, unsigned char *mask, float *prob)
{
    const size_t nbrain = (size_t)BRAIN_SIZE * BRAIN_SIZE * BRAIN_SIZE;
    int perm[3], flip[3], nperm[3], nflip[3], rdims[3], ndims[3], start[3], bdims[3], a, ret;
    float *x, *in, *out, *p = NULL, low, high;
    unsigned char *m;
    double rmat[16];
    size_t n, i;

    if (!img || !net || !net->run || !mask || !isfinite(threshold) || dims[0] < 1 ||
        dims[1] < 1 || dims[2] < 1 ||
        (double)dims[0] * dims[1] * dims[2] > (double)INT_MAX ||
        CAT_SegmentGridRas(mat, dims, perm, flip, rdims, rmat))
        return 1;
    n = (size_t)dims[0] * dims[1] * dims[2];
    for (a = 0; a < 3; a++) /* the order of the networks: superior first */
    {
        nperm[a] = perm[2 - a];
        nflip[a] = flip[2 - a];
        ndims[a] = rdims[2 - a];
    }

    x = (float *)malloc(sizeof(float) * n);
    in = (float *)malloc(sizeof(float) * nbrain);
    out = (float *)malloc(sizeof(float) * nbrain * 2);
    m = (unsigned char *)calloc(n, 1);
    if (prob)
        p = (float *)calloc(n, sizeof(float));
    ret = (x && in && out && m && (p || !prob)) ? 0 : 2;
    if (!ret)
    {
        CAT_SegmentGridReorder(img, dims, nperm, nflip, 0, sizeof(float), x);
        for (i = 0; i < n; i++)
            if (!isfinite(x[i]))
                x[i] = 0.0f;
        ret = find_head(x, ndims, net, in, out, start, bdims, &low, &high);
    }
    if (!ret)
        ret = find_brain(x, ndims, net, in, out, start, bdims, low, high);
    if (!ret)
        ret = brain_mask(out + nbrain, (float)threshold, ndims, start, bdims, m, p);
    if (!ret)
    {
        CAT_SegmentGridReorder(m, dims, nperm, nflip, 1, 1, mask);
        if (prob)
            CAT_SegmentGridReorder(p, dims, nperm, nflip, 1, sizeof(float), prob);
    }
    free(x);
    free(in);
    free(out);
    free(m);
    free(p);
    return ret;
}

/* =========================================================================
 * Size
 * ========================================================================= */

/**
 * \brief Give a brain the size the segmentation networks know.
 *
 * See CAT_BrainNet.h.
 *
 * \param mask   (in)  brain mask, x fastest
 * \param dims   (in)  its dimensions
 * \param mat    (in)  its voxel-to-world matrix (row-major, 0-based)
 * \param affine (in)  registration, from its world to template millimetres
 * \param scaled (out) affine with the scale; may be affine
 * \param scale  (out) the factor along every axis
 * \return 0 on success, 4 if the mask is empty
 */
int
CAT_BrainNetFitSize(const unsigned char *mask, const int dims[3], const double mat[16],
                    const double affine[16], double scaled[16], double *scale)
{
    double sum[3] = {0.0, 0.0, 0.0}, m[16], n = 0.0, f;
    int i, j, k, r;

    for (k = 0; k < dims[2]; k++)
        for (j = 0; j < dims[1]; j++)
            for (i = 0; i < dims[0]; i++)
                if (*mask++)
                {
                    sum[0] += i;
                    sum[1] += j;
                    sum[2] += k;
                    n += 1.0;
                }
    if (!(n > 0.0))
        return 4;
    CAT_AffineMul(affine, mat, m); /* from voxels to template mm */
    f = cbrt(1000.0 * CAT_BRAINNET_BRAIN_ML / (n * fabs(CAT_AffineDet(m))));
    f = (f < CAT_BRAINNET_SCALE_MIN) ? CAT_BRAINNET_SCALE_MIN
                                     : (f > CAT_BRAINNET_SCALE_MAX) ? CAT_BRAINNET_SCALE_MAX : f;
    memmove(scaled, affine, 16 * sizeof(double));
    for (r = 0; r < 3; r++) /* about the centre of the mask */
    {
        const double c = (m[4 * r] * sum[0] + m[4 * r + 1] * sum[1] + m[4 * r + 2] * sum[2]) / n +
                         m[4 * r + 3];

        for (i = 0; i < 4; i++)
            scaled[4 * r + i] *= f;
        scaled[4 * r + 3] += (1.0 - f) * c;
    }
    *scale = f;
    return 0;
}

/* =========================================================================
 * Segmentation
 * ========================================================================= */

#define PATCH 128     /* a patch has 128^3 voxels */
#define N_PATCHES 27  /* the last N_MIRRORED ones mirror the first */
#define N_MIRRORED 9
#define N_MODELS (N_PATCHES - N_MIRRORED)

#define PATCH_SIGMA 30.0f /* voxels: of the Gaussian that blends the patches */
#define IN_BRAIN 0.9f /* label above which a voxel is brain, for its holes */

/* The working grid, x fastest */
static const int GRID[3] = {CAT_BRAINNET_NX, CAT_BRAINNET_NY, CAT_BRAINNET_NZ};
#define N_GRID ((size_t)CAT_BRAINNET_NX * CAT_BRAINNET_NY * CAT_BRAINNET_NZ)

/* The part of it the networks see, in their order (superior, anterior, right),
   and the grid of the coarse network */
static const int NET[3] = {336, 384, 336};
static const int NET_START[3] = {0, 15, 1};
static const int COARSE[3] = {224, 256, 224};
#define N_NET ((size_t)336 * 384 * 336)

/* First voxel of every patch, right, anterior and superior (patches.csv of
   T1Prep). */
static const int PATCHES[N_PATCHES][3] = {
    {27, 27, 0}, {16, 16, 104}, {34, 34, 174}, {18, 124, 0}, {15, 128, 104},
    {23, 128, 185}, {20, 228, 0}, {11, 245, 104}, {43, 213, 165}, {104, 14, 0},
    {104, 0, 104}, {104, 19, 189}, {104, 124, 0}, {104, 126, 104}, {104, 128, 200},
    {104, 242, 0}, {104, 252, 104}, {104, 231, 183}, {181, 27, 0}, {192, 16, 104},
    {174, 34, 174}, {190, 124, 0}, {193, 128, 104}, {185, 128, 185}, {188, 228, 0},
    {197, 245, 104}, {165, 213, 165}};

/* deepmriprep's scaling: the percentiles 0.5 and 99.5 of what is above 0
   become 0 and 1, and what exceeds 1 is compressed.  work holds n values. */
static int
scale_intensity(float *x, size_t n, float *work)
{
    size_t i, m = 0;
    float low, high;

    for (i = 0; i < n; i++)
        if (x[i] > 0.0f)
            work[m++] = x[i];
    if (robust_range(work, m, &low, &high))
        return 4;
    for (i = 0; i < n; i++)
    {
        x[i] = (x[i] - low) / (high - low);
        if (x[i] > 1.0f)
            x[i] = 1.0f + log10f(x[i]);
    }
    return 0;
}

/* Trilinear resize with the corner voxels on each other (torch's
   align_corners). */
static int
resize_linear(const float *in, const int idims[3], const int odims[3], float *out)
{
    const size_t room = (size_t)odims[0] + odims[1] + odims[2];
    int *t = (int *)malloc(sizeof(int) * 2 * room);
    float *w = (float *)malloc(sizeof(float) * room);
    int a, i, j, k, n = 0;

    if (!t || !w)
    {
        free(t);
        free(w);
        return 2;
    }
    for (a = 0; a < 3; a++)
    {
        const float scale = (float)(idims[a] - 1) / (float)(odims[a] - 1);

        for (i = 0; i < odims[a]; i++, n++)
        {
            const float p = scale * (float)i;

            t[2 * n] = (int)floorf(p);
            t[2 * n + 1] = (t[2 * n] + 1 < idims[a]) ? t[2 * n] + 1 : idims[a] - 1;
            w[n] = p - (float)t[2 * n];
        }
    }
    for (k = 0; k < odims[2]; k++)
    {
        const int nk = odims[0] + odims[1] + k;

        for (j = 0; j < odims[1]; j++)
        {
            const int nj = odims[0] + j;
            const float wy = w[nj], wz = w[nk];
            const float *r[4];

            for (a = 0; a < 4; a++)
                r[a] = in + (size_t)idims[0] *
                                (t[2 * nj + (a & 1)] + (size_t)idims[1] * t[2 * nk + (a >> 1)]);
            for (i = 0; i < odims[0]; i++)
            {
                const int l = t[2 * i], h = t[2 * i + 1];
                const float b = w[i], c = 1.0f - b;

                *out++ = (1.0f - wz) * ((1.0f - wy) * (c * r[0][l] + b * r[0][h]) +
                                        wy * (c * r[1][l] + b * r[1][h])) +
                         wz * ((1.0f - wy) * (c * r[2][l] + b * r[2][h]) +
                               wy * (c * r[3][l] + b * r[3][h]));
            }
        }
    }
    free(t);
    free(w);
    return 0;
}

/* The label map of the coarse network, on the grid of x. */
static int
coarse_label(const float *x, const CAT_Net *net, float *label)
{
    const int cdims[4] = {1, COARSE[2], COARSE[1], COARSE[0]};
    const size_t n = (size_t)COARSE[0] * COARSE[1] * COARSE[2];
    float *in = (float *)malloc(sizeof(float) * n), *out = (float *)malloc(sizeof(float) * n);
    int ret = (in && out) ? resize_linear(x, NET, COARSE, in) : 2;

    if (!ret && net->run(net->ctx, "segmentation_model", cdims, in, cdims, out))
        ret = 3;
    if (!ret)
        ret = resize_linear(out, COARSE, NET, label);
    free(in);
    free(out);
    return ret;
}

/* Position in the volume of the first voxel of row (j, k) of a patch. */
static size_t
patch_row(const int patch[3], int j, int k)
{
    return patch[2] + (size_t)NET[0] * (patch[1] + j + (size_t)NET[1] * (patch[0] + k));
}

/* One patch: the network sees the image and the coarse label, and its result is
   added to sum with the Gaussian weights g, which are added to weight. */
static int
refine_patch(const float *x, const float *coarse, const CAT_Net *net, int p, const float *g,
             float *in, float *out, float *sum, float *weight)
{
    const int idims[4] = {2, PATCH, PATCH, PATCH}, odims[4] = {1, PATCH, PATCH, PATCH};
    const size_t n = (size_t)PATCH * PATCH * PATCH, row = sizeof(float) * PATCH;
    const int mirrored = p >= N_MODELS;
    char name[48];
    int i, j, k;

    for (k = 0; k < PATCH; k++)
        for (j = 0; j < PATCH; j++)
        {
            const int kk = mirrored ? PATCH - 1 - k : k;
            const size_t to = (size_t)PATCH * (j + (size_t)PATCH * kk);
            const size_t from = patch_row(PATCHES[p], j, k);

            memcpy(in + to, x + from, row);
            memcpy(in + n + to, coarse + from, row);
        }
    snprintf(name, sizeof(name), "segmentation_patch_%d_model", p % N_MODELS);
    if (net->run(net->ctx, name, idims, in, odims, out))
        return 3;
    for (k = 0; k < PATCH; k++)
        for (j = 0; j < PATCH; j++)
        {
            const int kk = mirrored ? PATCH - 1 - k : k;
            const float *o = out + (size_t)PATCH * (j + (size_t)PATCH * kk);
            const size_t to = patch_row(PATCHES[p], j, k);
            const float gjk = g[j] * g[k];

            for (i = 0; i < PATCH; i++)
            {
                sum[to + i] += o[i] * (gjk * g[i]);
                weight[to + i] += gjk * g[i];
            }
        }
    return 0;
}

/* The label map refined patch by patch: sum on return. */
static int
refine(const float *x, const float *coarse, const CAT_Net *net, float *sum)
{
    const size_t np = (size_t)PATCH * PATCH * PATCH;
    float *in = (float *)malloc(sizeof(float) * np * 2);
    float *out = (float *)malloc(sizeof(float) * np);
    float *weight = (float *)calloc(N_NET, sizeof(float));
    int ret = (in && out && weight) ? 0 : 2, p;
    float g[PATCH];
    size_t i;

    for (p = 0; p < PATCH; p++)
    {
        const float d = ((float)p - 0.5f * (PATCH - 1)) / PATCH_SIGMA;

        g[p] = expf(-0.5f * d * d);
    }
    memset(sum, 0, sizeof(float) * N_NET);
    for (p = 0; p < N_PATCHES && !ret; p++)
        ret = refine_patch(x, coarse, net, p, g, in, out, sum, weight);
    for (i = 0; i < N_NET && !ret; i++)
        if (weight[i] > 0.0f)
            sum[i] /= weight[i];
    free(in);
    free(out);
    free(weight);
    return ret;
}

/* CSF in the holes of the brain. */
static int
fill_label_holes(float *label)
{
    unsigned char *brain = (unsigned char *)malloc(N_NET);
    size_t i;
    int ret;

    if (!brain)
        return 2;
    for (i = 0; i < N_NET; i++)
        brain[i] = (label[i] > IN_BRAIN);
    ret = fill_voids(brain, NET);
    for (i = 0; i < N_NET && !ret; i++)
        if (brain[i] && !(label[i] > IN_BRAIN))
            label[i] = 1.0f;
    free(brain);
    return ret;
}

/* Position on the working grid of the first voxel of row (j, k) of what the
   networks see; the next ones lie a slice apart. */
static size_t
grid_row(int j, int k)
{
    return NET_START[2] + k +
           (size_t)GRID[0] * (NET_START[1] + j + (size_t)GRID[1] * NET_START[0]);
}

static void
grid_to_net(const float *grid, float *seen)
{
    const size_t slice = (size_t)GRID[0] * GRID[1];
    int i, j, k;

    for (k = 0; k < NET[2]; k++)
        for (j = 0; j < NET[1]; j++)
            for (i = 0; i < NET[0]; i++)
                *seen++ = grid[grid_row(j, k) + slice * i];
}

/* A label map back onto the working grid: 0 beside what the networks see, and
   where mask is 0. */
static void
label_to_grid(const float *seen, const unsigned char *mask, float *label)
{
    const size_t slice = (size_t)GRID[0] * GRID[1];
    size_t v;
    int i, j, k;

    memset(label, 0, sizeof(float) * N_GRID);
    for (k = 0; k < NET[2]; k++)
        for (j = 0; j < NET[1]; j++)
            for (i = 0; i < NET[0]; i++)
                label[grid_row(j, k) + slice * i] = *seen++;
    if (mask)
        for (v = 0; v < N_GRID; v++)
            if (!mask[v])
                label[v] = 0.0f;
}

/* The first network on a brain on the working grid: x becomes the scaled image
   all networks see, coarse the label map.  work holds a working grid. */
static int
coarse_pass(const float *brain, const CAT_Net *net, float *work, float *x, float *coarse)
{
    size_t i;
    int ret;

    /* a spline that brought the image here may have left values below 0 */
    for (i = 0; i < N_GRID; i++)
        work[i] = (isfinite(brain[i]) && brain[i] > 0.0f) ? brain[i] : 0.0f;
    grid_to_net(work, x);
    ret = scale_intensity(x, N_NET, coarse);
    return ret ? ret : coarse_label(x, net, coarse);
}

/* The first network once more, on the brain corrected with the white matter it
   has found; without white matter x and coarse stay as they are. */
static int
corrected_pass(const float *brain, const unsigned char *mask, const double vx[3], int n_threads,
               const CAT_Net *net, float *work, float *x, float *coarse)
{
    float *corrected = (float *)malloc(sizeof(float) * N_GRID);
    int ret = 2;

    if (corrected)
    {
        label_to_grid(coarse, mask, work);
        ret = CAT_UnifiedSegBias(brain, work, GRID, vx, CAT_USEG_LABEL_FWHM, n_threads, corrected,
                                 NULL);
        if (!ret)
            ret = coarse_pass(corrected, net, work, x, coarse);
        else if (ret == 3)
            ret = 0;
    }
    free(corrected);
    return ret;
}

/**
 * \brief Segment a brain on the working grid with deepmriprep's networks.
 *
 * See CAT_BrainNet.h.
 *
 * \param brain        (in)  skull-stripped image on the working grid, x fastest
 * \param mask         (in)  optional (NULL): the label is 0 where it is 0
 * \param dims         (in)  its dimensions, those of the working grid
 * \param vx           (in)  its voxel size in mm
 * \param correct_bias (in)  1: estimate the bias field and correct it; 0:
 *                           brain is corrected already
 * \param n_threads    (in)  worker threads of the bias correction; <= 0: the
 *                           library default
 * \param net          (in)  runs the networks
 * \param label        (out) label map with partial volumes: 0 background, 1
 *                           CSF, 2 GM, 3 WM
 * \param bias         (out) optional (NULL): the bias field, which brain is to
 *                           be multiplied by; 1 without correct_bias
 * \return 0 on success, 1 for invalid arguments, 2 if memory ran out, 3 if a
 *         network failed, 4 if there is no brain in the image
 */
int
CAT_BrainNetSegment(const float *brain, const unsigned char *mask, const int dims[3],
                    const double vx[3], int correct_bias, int n_threads, const CAT_Net *net,
                    float *label, float *bias)
{
    float *x, *coarse, *refined = NULL;
    size_t i;
    int ret;

    if (!brain || !net || !net->run || !label || dims[0] != GRID[0] || dims[1] != GRID[1] ||
        dims[2] != GRID[2] || (correct_bias && !(vx[0] > 0 && vx[1] > 0 && vx[2] > 0)))
        return 1;
    x = (float *)malloc(sizeof(float) * N_NET);
    coarse = (float *)malloc(sizeof(float) * N_NET);
    ret = (x && coarse) ? coarse_pass(brain, net, label, x, coarse) : 2;
    if (!ret && correct_bias)
        ret = corrected_pass(brain, mask, vx, n_threads, net, label, x, coarse);
    if (!ret)
    {
        refined = (float *)malloc(sizeof(float) * N_NET);
        ret = refined ? refine(x, coarse, net, refined) : 2;
    }
    free(x);
    free(coarse);
    if (!ret)
        ret = fill_label_holes(refined);
    if (!ret)
        label_to_grid(refined, mask, label);
    free(refined);
    if (ret || !bias)
        return ret;
    if (correct_bias) /* 3: no white matter, and bias is 1 */
        ret = CAT_UnifiedSegBias(brain, label, dims, vx, CAT_USEG_LABEL_FWHM, n_threads, NULL,
                                 bias);
    else
        for (i = 0; i < N_GRID; i++)
            bias[i] = 1.0f;
    return (ret == 3) ? 0 : ret;
}
