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
 * whose licence requires this notice:
 *
 * MIT License
 *
 * Copyright (c) 2023 Medical Machine Learning Lab - University of Muenster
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
#include <stdlib.h>
#include <string.h>

#include "CAT_BrainNet.h"
#include "CAT_SegmentGrid.h"

#define BOX_SIZE 128   /* the box network sees the image at 128^3 */
#define BRAIN_SIZE 256 /* the brain network sees the box at 256^3 */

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
nearest_table(const int idims[3], const int start[3], const int odims[3])
{
    int *t = (int *)malloc(sizeof(int) * ((size_t)odims[0] + odims[1] + odims[2]));
    int a, i, n = 0;

    if (!t)
        return NULL;
    for (a = 0; a < 3; a++)
        for (i = 0; i < odims[a]; i++)
            t[n++] = start[a] + nearest_index(idims[a], odims[a], i);
    return t;
}

/* Resample the box of vol that begins at start and has bdims voxels to size^3
   voxels.  Returns 2 if memory ran out. */
static int
sample_box(const float *vol, const int dims[3], const int start[3], const int bdims[3],
           int size, float *out)
{
    const int odims[3] = {size, size, size};
    int *t = nearest_table(bdims, start, odims);
    int i, j, k;

    if (!t)
        return 2;
    for (k = 0; k < size; k++)
        for (j = 0; j < size; j++)
        {
            const float *row = vol + (size_t)dims[0] *
                                         (t[size + j] + (size_t)dims[1] * t[2 * size + k]);

            for (i = 0; i < size; i++)
                *out++ = row[t[i]];
        }
    free(t);
    return 0;
}

/* k-th smallest of a[0..n-1]; on return a[k+1..n-1] are not smaller.  No NaN. */
static float
select_kth(float *a, size_t n, size_t k)
{
    size_t lo = 0, hi = n - 1;

    while (lo < hi)
    {
        const float pivot = a[lo + (hi - lo) / 2];
        size_t i = lo, j = hi;

        for (;;)
        {
            while (a[i] < pivot)
                i++;
            while (a[j] > pivot)
                j--;
            if (i >= j)
                break;
            {
                const float t = a[i];

                a[i++] = a[j];
                a[j--] = t;
            }
        }
        /* a[lo..j] <= pivot <= a[j+1..hi] */
        if (k <= j)
            hi = j;
        else
            lo = j + 1;
    }
    return a[k];
}

/* Quantile q (0..1) of the n values, which are reordered: torch.quantile,
   linear between the two values around the rank. */
static float
quantile(float *a, size_t n, float q)
{
    const float rank = q * (float)(n - 1);
    const size_t k = (size_t)rank;
    const float w = rank - (float)k, low = select_kth(a, n, k);
    float high = low;
    size_t i;

    if (k + 1 < n)
        for (high = a[k + 1], i = k + 2; i < n; i++)
            if (a[i] < high)
                high = a[i];
    return (w < 0.5f) ? low + w * (high - low) : high - (high - low) * (1.0f - w);
}

/* deepbet's scaling: clip to [low, high], standardise, and shift to the mean
   and standard deviation of ImageNet.  Returns 1 if the values are constant. */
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
        return 1;
    mean = (float)sum;
    for (i = 0; i < n; i++)
        x[i] = 0.226f * ((x[i] - mean) / (float)sd) + 0.449f;
    return 0;
}

/* =========================================================================
 * Masks
 * ========================================================================= */

/* Keep the largest component (26 neighbours) of a mask of 0 and 1; of equally
   large ones the first.  Returns its number of voxels, or -1 if memory ran
   out. */
static int
largest_component(unsigned char *mask, const int dims[3])
{
    const int nx = dims[0], ny = dims[1], nz = dims[2], nxy = nx * ny, n = nxy * nz;
    int *queue, count = 0, end = 0, first = 0, size = 0, i;

    for (i = 0; i < n; i++)
        count += mask[i];
    if (!count)
        return 0;
    /* the voxels of all components, one component after the other */
    queue = (int *)malloc(sizeof(int) * (size_t)count);
    if (!queue)
        return -1;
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
    return size;
}

/* A growing list of voxels. */
typedef struct
{
    int *v;
    size_t n, room;
} voxel_list;

/* Mark a background voxel as outside and remember it.  Returns 1 if memory ran
   out. */
static int
reach(unsigned char *mask, int m, voxel_list *list)
{
    if (mask[m])
        return 0;
    if (list->n == list->room)
    {
        const size_t room = 2 * list->room + 1024;
        int *v = (int *)realloc(list->v, sizeof(int) * room);

        if (!v)
            return 1;
        list->v = v;
        list->room = room;
    }
    mask[m] = 2;
    list->v[list->n++] = m;
    return 0;
}

/* Fill the holes of a mask of 0 and 1: background that no path over faces
   connects with the border of the volume (fill_voids.fill()).  fill_holes()
   of CAT_Vol keeps the largest background component over faces and edges
   instead, and would leave a hole open that leaks through an edge.  Returns 1
   if memory ran out. */
static int
fill_voids(unsigned char *mask, const int dims[3])
{
    const int nx = dims[0], ny = dims[1], nz = dims[2], nxy = nx * ny, n = nxy * nz;
    voxel_list now = {NULL, 0, 0}, next = {NULL, 0, 0};
    int x, y, z, i, failed = 0;

    for (z = 0; z < nz; z++)
        for (y = 0; y < ny; y++)
        {
            const int whole = (z == 0 || z == nz - 1 || y == 0 || y == ny - 1);

            for (x = 0; x < nx; x += (whole || nx == 1) ? 1 : nx - 1)
                failed |= reach(mask, x + nx * y + nxy * z, &now);
        }
    /* from one front to the next, so that only two fronts are held */
    while (now.n && !failed)
    {
        voxel_list t;
        size_t k;

        next.n = 0;
        for (k = 0; k < now.n && !failed; k++)
        {
            const int m = now.v[k];

            x = m % nx;
            y = (m / nx) % ny;
            z = m / nxy;
            if (x > 0) failed |= reach(mask, m - 1, &next);
            if (x < nx - 1) failed |= reach(mask, m + 1, &next);
            if (y > 0) failed |= reach(mask, m - nx, &next);
            if (y < ny - 1) failed |= reach(mask, m + nx, &next);
            if (z > 0) failed |= reach(mask, m - nxy, &next);
            if (z < nz - 1) failed |= reach(mask, m + nxy, &next);
        }
        t = now;
        now = next;
        next = t;
    }
    free(now.v);
    free(next.v);
    for (i = 0; i < n; i++)
        mask[i] = (mask[i] != 2);
    return failed;
}

/* =========================================================================
 * Skull-stripping
 * ========================================================================= */

/* The box of the head on a grid of dims, from the head mask of the box
   network: along each axis the range in which more than 2% of the mask's
   planes are head, 10% wider on both sides.  Single precision and rounding to
   even, as deepbet computes it.  Returns 4 if there is no head. */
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

    if (sample_box(x, dims, zero, dims, BOX_SIZE, in))
        return 2;
    memcpy(out, in, sizeof(float) * n);
    *low = quantile(out, n, 0.005f);
    *high = quantile(out, n, 0.995f);
    if (!(*high > *low) || standardise(in, n, *low, *high))
        return 4;
    if (net->run(net->ctx, "brain_extraction_bbox_model", idims, in, odims, out))
        return 3;

    head = (unsigned char *)malloc(n);
    if (!head)
        return 2;
    for (i = 0; i < n; i++)
        head[i] = (out[n + i] > 0.5f);
    ret = largest_component(head, size);
    ret = (ret < 0) ? 2 : (ret == 0) ? 4 : head_box(head, dims, start, bdims);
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

    if (sample_box(x, dims, start, bdims, BRAIN_SIZE, in))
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
    int *t = nearest_table(size, zero, bdims);
    int i, j, k, ret = 2;

    if (box && t)
    {
        const int *ty = t + bdims[0], *tz = ty + bdims[1];

        for (k = 0; k < bdims[2]; k++)
            for (j = 0; j < bdims[1]; j++)
            {
                const float *row = brain + (size_t)BRAIN_SIZE *
                                               (ty[j] + (size_t)BRAIN_SIZE * tz[k]);
                const size_t o = start[0] + (size_t)dims[0] *
                                                (start[1] + j + (size_t)dims[1] * (start[2] + k));

                for (i = 0; i < bdims[0]; i++)
                {
                    *b++ = (row[t[i]] > threshold);
                    if (prob)
                        prob[o + i] = row[t[i]];
                }
            }
        ret = largest_component(box, bdims);
        ret = (ret < 0) ? 2 : (ret == 0) ? 4 : fill_voids(box, bdims) ? 2 : 0;
        for (k = 0, b = box; k < bdims[2] && !ret; k++)
            for (j = 0; j < bdims[1]; j++, b += bdims[0])
                memcpy(mask + start[0] + (size_t)dims[0] * (start[1] + j +
                                                            (size_t)dims[1] * (start[2] + k)),
                       b, (size_t)bdims[0]);
    }
    free(box);
    free(t);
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
