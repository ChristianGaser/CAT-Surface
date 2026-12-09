/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 */

/*
 * ORNLM filter whose strength follows the noise of the image.
 *
 * A port of cat_vol_ornlm.m of CAT12 (Robert Dahnke), which the CAT-SPM
 * segmentation runs on its input, together with the parts of cat_vol_resize,
 * cat_vol_approx, cat_vol_grad, cat_vol_morph and cat_vol_median3 it uses.
 * They are kept static here: they follow the MATLAB originals step by step
 * and differ from the functions of the same purpose in libCAT (vol_approx(),
 * median3(), morph_box()), so they are not meant for other callers.
 *
 * On 20 T1 images and a phantom the noise mask is the same voxel for voxel
 * and the intensity field, the intensity of the dominant tissue and the
 * noise SD agree with MATLAB to the printed digits.
 */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include "CAT_Nlm.h"
#include "CAT_SafeAlloc.h"
#include "CAT_Vol.h"
#include "CAT_Cat12Utils.h"

#define ORNLM_FIELD_RES 2.0     /* mm, grid the intensity field is estimated on */
#define ORNLM_FIELD_MINSIZE 32  /* and its smallest size in voxels */
#define ORNLM_APPROX_STEP 4.0   /* voxels of that grid per voxel of the grid the
                                   field is approximated on (cat_vol_approx) */
#define ORNLM_APPROX_MINSIZE 16 /* and its smallest size in voxels */
#define ORNLM_HIST_BINS 64      /* bins of the log-intensity histogram */
#define ORNLM_EPS 2.220446049250313e-16
/* Fewest voxels of homogeneous tissue a noise estimate is taken from.
 * cat_vol_ornlm.m takes any number; with 2 to 10 voxels (small or heavily
 * masked volumes) the estimate was off by a factor of up to 100 and still
 * set the strength of the filter. */
#define ORNLM_MIN_NOISE_VOXELS 30

/* k-th smallest value (0-based) by Hoare selection.  Reorders a so that no
   value before k is larger and none after it is smaller.  No NaN allowed. */
static float
ornlm_select(float *a, int n, int k)
{
    int lo = 0, hi = n - 1;

    while (lo < hi)
    {
        const float pivot = a[lo + (hi - lo) / 2];
        int i = lo, j = hi;

        while (i <= j)
        {
            while (a[i] < pivot)
                i++;
            while (a[j] > pivot)
                j--;
            if (i <= j)
            {
                const float t = a[i];

                a[i] = a[j];
                a[j] = t;
                i++;
                j--;
            }
        }
        if (k <= j)
            hi = j;
        else if (k >= i)
            lo = i;
        else
            break;
    }
    return a[k];
}

/* Percentile as cat_stat_prctile: linear interpolation between the order
   statistics at p/100 * n + 0.5; p = 50 is the median.  Reorders a. */
static double
ornlm_prctile(float *a, int n, double p)
{
    double r, w, vlo, vhi;
    int lo, i;

    if (n < 1)
        return NAN;

    r = p / 100.0 * (double)n + 0.5;
    if (r < 1.0)
        r = 1.0;
    if (r > (double)n)
        r = (double)n;
    lo = (int)floor(r);
    w = r - (double)lo;

    vlo = (double)ornlm_select(a, n, lo - 1);
    if (w <= 0.0 || lo >= n)
        return vlo;

    vhi = (double)a[lo];
    for (i = lo + 1; i < n; i++)
    {
        if ((double)a[i] < vhi)
            vhi = (double)a[i];
    }
    return vlo + w * (vhi - vlo);
}

/**
 * \brief Mean of the non-zero voxels in blocks of ss voxels.
 *
 * cat_vol_resize(Y, 'reduceV', vx, res, minsize, 'meanm'): the block size is
 * the largest that keeps the voxels at or below res and the volume at
 * minsize voxels or more.  An odd dimension is completed by repeating its
 * last plane; a block with fewer than max(2, mean(ss) / 2) non-zero voxels
 * is 0.
 *
 * \param Y       (in)  volume
 * \param dims    (in)  its dimensions
 * \param vx      (in)  its voxel size
 * \param res     (in)  voxel size to reduce to, in the units of vx
 * \param minsize (in)  smallest size of the result in voxels
 * \param ss      (out) block size per axis
 * \param rd      (out) dimensions of the result
 * \param vxr     (out) voxel size of the result
 * \return newly allocated volume of size rd
 */
static float *
ornlm_reduce(const float *Y, const int dims[3], const double vx[3], double res,
             int minsize, int ss[3], int rd[3], double vxr[3])
{
    int pd[3], a, x, y, z, i, j, k;
    double minvox;
    float *R;

    for (a = 0; a < 3; a++)
    {
        const double v = floor(vx[a] * 100.0 + 0.5) / 100.0;
        const double vr = (v > res) ? v : res;
        const int msz = (dims[a] < minsize) ? dims[a] : minsize;
        int s = (v > 0.0) ? (int)floor(vr / v) : 1;
        int nr;

        if (s < 1)
            s = 1;
        nr = dims[a] / s;
        s = dims[a] / ((nr > msz) ? nr : msz);
        if (s < 1)
            s = 1;
        ss[a] = s;
        vxr[a] = ((v > 0.0) ? v : 1.0) * (double)s;
    }

    for (a = 0; a < 3; a++)
    {
        pd[a] = dims[a];
        if ((ss[0] > 1 || ss[1] > 1 || ss[2] > 1) && ss[a] > 1 && (dims[a] & 1))
            pd[a]++;
        rd[a] = pd[a] / ss[a];
        if (rd[a] < 1)
            rd[a] = 1;
    }

    R = SAFE_MALLOC(float, (size_t)rd[0] * rd[1] * rd[2]);
    if (ss[0] == 1 && ss[1] == 1 && ss[2] == 1)
    {
        memcpy(R, Y, sizeof(float) * (size_t)dims[0] * dims[1] * dims[2]);
        return R;
    }

    minvox = (double)(ss[0] + ss[1] + ss[2]) / 6.0;
    if (minvox < 2.0)
        minvox = 2.0;

    for (z = 0; z < rd[2]; z++)
    {
        for (y = 0; y < rd[1]; y++)
        {
            for (x = 0; x < rd[0]; x++)
            {
                double sum = 0.0;
                int cnt = 0;

                for (k = 0; k < ss[2]; k++)
                {
                    const int zz = (z * ss[2] + k < dims[2]) ? z * ss[2] + k : dims[2] - 1;

                    for (j = 0; j < ss[1]; j++)
                    {
                        const int yy = (y * ss[1] + j < dims[1]) ? y * ss[1] + j : dims[1] - 1;

                        for (i = 0; i < ss[0]; i++)
                        {
                            const int xx = (x * ss[0] + i < dims[0]) ? x * ss[0] + i : dims[0] - 1;
                            const float val = Y[((size_t)zz * dims[1] + yy) * dims[0] + xx];

                            if (val != 0.0f && isfinite(val))
                            {
                                sum += (double)val;
                                cnt++;
                            }
                        }
                    }
                }
                R[((size_t)z * rd[1] + y) * rd[0] + x] =
                    ((double)cnt >= minvox) ? (float)(sum / (double)cnt) : 0.0f;
            }
        }
    }
    return R;
}

/**
 * \brief Bring a block-reduced volume back to the full grid, trilinearly.
 *
 * cat_vol_resize(Yr, 'dereduceV', res): every voxel is sampled at its centre
 * in the reduced grid, with the border values continued outwards.
 *
 * \param R    (in)  reduced volume
 * \param rd   (in)  its dimensions
 * \param ss   (in)  block size per axis
 * \param dims (in)  dimensions of the full grid
 * \param out  (out) volume on the full grid
 */
static void
ornlm_expand(const float *R, const int rd[3], const int ss[3], const int dims[3],
             float *out)
{
    int *i0[3], *i1[3], a, t, x, y, z;
    float *w1[3];

    for (a = 0; a < 3; a++)
    {
        i0[a] = SAFE_MALLOC(int, dims[a]);
        i1[a] = SAFE_MALLOC(int, dims[a]);
        w1[a] = SAFE_MALLOC(float, dims[a]);
        for (t = 0; t < dims[a]; t++)
        {
            /* position in reduced voxels, 0 at the centre of the first one */
            const double c = ((double)t + 0.5) / (double)ss[a] - 0.5;
            const double fl = floor(c);
            int lo = (int)fl, hi = (int)fl + 1;

            if (lo < 0)
                lo = 0;
            if (lo > rd[a] - 1)
                lo = rd[a] - 1;
            if (hi < 0)
                hi = 0;
            if (hi > rd[a] - 1)
                hi = rd[a] - 1;
            i0[a][t] = lo;
            i1[a][t] = hi;
            w1[a][t] = (float)(c - fl);
        }
    }

    for (z = 0; z < dims[2]; z++)
    {
        const float wz = w1[2][z];
        const float *R0 = R + (size_t)i0[2][z] * rd[0] * rd[1];
        const float *R1 = R + (size_t)i1[2][z] * rd[0] * rd[1];

        for (y = 0; y < dims[1]; y++)
        {
            const float wy = w1[1][y];
            const size_t y0 = (size_t)i0[1][y] * rd[0], y1 = (size_t)i1[1][y] * rd[0];
            float *o = out + ((size_t)z * dims[1] + y) * dims[0];

            for (x = 0; x < dims[0]; x++)
            {
                const float wx = w1[0][x];
                const int x0 = i0[0][x], x1 = i1[0][x];
                const float a00 = R0[y0 + x0] + wx * (R0[y0 + x1] - R0[y0 + x0]);
                const float a01 = R0[y1 + x0] + wx * (R0[y1 + x1] - R0[y1 + x0]);
                const float a10 = R1[y0 + x0] + wx * (R1[y0 + x1] - R1[y0 + x0]);
                const float a11 = R1[y1 + x0] + wx * (R1[y1 + x1] - R1[y1 + x0]);
                const float b0 = a00 + wy * (a01 - a00);
                const float b1 = a10 + wy * (a11 - a10);

                o[x] = b0 + wz * (b1 - b0);
            }
        }
    }

    for (a = 0; a < 3; a++)
    {
        free(i0[a]);
        free(i1[a]);
        free(w1[a]);
    }
}

/* Relative gradient per voxel, (|gx| + |gy| + |gz|) / max(eps, Y), with
   central differences that are one-sided (and halved) at the border, as
   cat_vol_grad(Y) ./ max(eps, Y). */
static void
ornlm_relgrad(const float *Y, const int d[3], float *G)
{
    const size_t sx = 1, sy = (size_t)d[0], sz = (size_t)d[0] * d[1];
    int x, y, z;

    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++)
            {
                const size_t i = ((size_t)z * d[1] + y) * d[0] + x;
                const float gx = (Y[i + (x < d[0] - 1 ? sx : 0)] - Y[i - (x > 0 ? sx : 0)]) / 2.0f;
                const float gy = (Y[i + (y < d[1] - 1 ? sy : 0)] - Y[i - (y > 0 ? sy : 0)]) / 2.0f;
                const float gz = (Y[i + (z < d[2] - 1 ? sz : 0)] - Y[i - (z > 0 ? sz : 0)]) / 2.0f;
                const float den = (Y[i] > (float)ORNLM_EPS) ? Y[i] : (float)ORNLM_EPS;

                G[i] = (fabsf(gx) + fabsf(gy) + fabsf(gz)) / den;
            }
        }
    }
}

/* Convolve along every axis with a symmetric kernel of odd length, the
   border values continued outwards (MATLAB's smooth3). */
static void
ornlm_convolve(float *vol, const int d[3], const double *kern, int klen)
{
    const int r = klen / 2;
    const size_t stride[3] = {1, (size_t)d[0], (size_t)d[0] * d[1]};
    int a, maxn = d[0];
    double *line;

    if (d[1] > maxn)
        maxn = d[1];
    if (d[2] > maxn)
        maxn = d[2];
    line = SAFE_MALLOC(double, maxn);

    for (a = 0; a < 3; a++)
    {
        const int n = d[a], n1 = d[(a + 1) % 3], n2 = d[(a + 2) % 3];
        const size_t s = stride[a], s1 = stride[(a + 1) % 3], s2 = stride[(a + 2) % 3];
        int u, w, t, k;

        for (w = 0; w < n2; w++)
        {
            for (u = 0; u < n1; u++)
            {
                float *p = vol + (size_t)u * s1 + (size_t)w * s2;

                for (t = 0; t < n; t++)
                    line[t] = (double)p[(size_t)t * s];
                for (t = 0; t < n; t++)
                {
                    double sum = 0.0;

                    for (k = -r; k <= r; k++)
                    {
                        int q = t + k;

                        if (q < 0)
                            q = 0;
                        if (q > n - 1)
                            q = n - 1;
                        sum += kern[k + r] * line[q];
                    }
                    p[(size_t)t * s] = (float)sum;
                }
            }
        }
    }
    free(line);
}

/* Box morphology on a volume padded by its radius with pad, so that the
   outside counts as background (pad 0) or as foreground (pad 1), which
   morph_box() alone does not offer. */
static void
ornlm_morph(unsigned char *m, const int d[3], int r, int op, unsigned char pad)
{
    int pd[3] = {d[0] + 2 * r, d[1] + 2 * r, d[2] + 2 * r};
    const size_t np = (size_t)pd[0] * pd[1] * pd[2];
    unsigned char *p = SAFE_MALLOC(unsigned char, np);
    int y, z;

    memset(p, pad, np);
    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
            memcpy(p + ((size_t)(z + r) * pd[1] + (y + r)) * pd[0] + r,
                   m + ((size_t)z * d[1] + y) * d[0], (size_t)d[0]);
    }
    morph_box(p, p, pd, r, op);
    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
            memcpy(m + ((size_t)z * d[1] + y) * d[0],
                   p + ((size_t)(z + r) * pd[1] + (y + r)) * pd[0] + r, (size_t)d[0]);
    }
    free(p);
}

/**
 * \brief The 3x3x3 "median" of cat_vol_median3.
 *
 * Of the n neighbours inside the volume, sorted: the mean of the values at
 * floor(n / 2) and ceil(n / 2), counted from 0 -- for the 27 voxels of a full
 * neighbourhood the mean of the 14th and 15th smallest, not the 14th.
 *
 * \param D    (in/out) volume, filtered in place
 * \param Bi   (in)     voxels to filter (non-zero), NULL for all
 * \param d    (in)     dimensions
 */
static void
ornlm_median3(float *D, const unsigned char *Bi, const int d[3])
{
    const int n3 = d[0] * d[1] * d[2];
    float *M = SAFE_MALLOC(float, n3);
    int x, y, z, i, j, k, a, b;

    memcpy(M, D, sizeof(float) * n3);
    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++)
            {
                const int ind = (z * d[1] + y) * d[0] + x;
                float nv[27];
                int n = 0;

                if (Bi && !Bi[ind])
                    continue;
                for (k = -1; k <= 1; k++)
                {
                    for (j = -1; j <= 1; j++)
                    {
                        for (i = -1; i <= 1; i++)
                        {
                            if (x + i >= 0 && x + i < d[0] && y + j >= 0 && y + j < d[1] &&
                                z + k >= 0 && z + k < d[2])
                                nv[n++] = D[((z + k) * d[1] + (y + j)) * d[0] + (x + i)];
                        }
                    }
                }
                /* insertion sort of at most 27 values */
                for (a = 1; a < n; a++)
                {
                    const float t = nv[a];

                    for (b = a - 1; b >= 0 && nv[b] > t; b--)
                        nv[b + 1] = nv[b];
                    nv[b + 1] = t;
                }
                if (n > 1)
                    M[ind] = (nv[n / 2] + nv[(n + 1) / 2]) / 2.0f;
                else
                    M[ind] = 0.0f;
            }
        }
    }
    memcpy(D, M, sizeof(float) * n3);
    free(M);
}

/**
 * \brief Closing by 20 voxels as cat_vol_morph(B, 'distclose', 20).
 *
 * In a volume padded by 20 voxels: everything that is not farther than 20
 * from the object and at least 20 away from what is farther.
 *
 * \param B (in/out) binary volume
 * \param d (in)     dimensions
 */
static void
ornlm_distclose(unsigned char *B, const int d[3])
{
    const int r = 20;
    const int pd[3] = {d[0] + 2 * r, d[1] + 2 * r, d[2] + 2 * r};
    const int np = pd[0] * pd[1] * pd[2];
    float *vol = SAFE_CALLOC(float, np);
    float *dist = SAFE_MALLOC(float, np);
    unsigned char *inside = SAFE_MALLOC(unsigned char, np);
    int x, y, z, i;

    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++)
                vol[((z + r) * pd[1] + (y + r)) * pd[0] + (x + r)] =
                    B[(z * d[1] + y) * d[0] + x] ? 1.0f : 0.0f;
        }
    }
    cat12_vbdist(vol, NULL, pd, NULL, dist, NULL);
    for (i = 0; i < np; i++)
    {
        vol[i] = (dist[i] > (float)r) ? 1.0f : 0.0f;
        inside[i] = vol[i] == 0.0f;
    }
    cat12_vbdist(vol, inside, pd, NULL, dist, NULL);
    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++)
            {
                i = ((z + r) * pd[1] + (y + r)) * pd[0] + (x + r);
                if (inside[i] && dist[i] >= (float)r)
                    B[(z * d[1] + y) * d[0] + x] = 1;
            }
        }
    }
    free(vol);
    free(dist);
    free(inside);
}

/* Replace every voxel by the value of its nearest voxel > 0 (cat_vbdist). */
static void
ornlm_nearest(float *T, const int d[3], const double vx[3])
{
    const int n = d[0] * d[1] * d[2];
    float *obj = SAFE_MALLOC(float, n), *dist = SAFE_MALLOC(float, n);
    float *src = SAFE_MALLOC(float, n);
    unsigned char *mask = SAFE_MALLOC(unsigned char, n);
    unsigned int *idx = SAFE_MALLOC(unsigned int, n);
    int i;

    for (i = 0; i < n; i++)
    {
        obj[i] = (T[i] > 0.0f) ? 1.0f : 0.0f;
        mask[i] = T[i] == 0.0f;
    }
    cat12_vbdist(obj, mask, d, vx, dist, idx);
    memcpy(src, T, sizeof(float) * n);
    for (i = 0; i < n; i++)
    {
        if (mask[i])
            T[i] = src[idx[i]];
    }
    free(obj);
    free(dist);
    free(src);
    free(mask);
    free(idx);
}

/**
 * \brief Fill the gaps of a sparse field as cat_vol_approx(T) of CAT12.
 *
 * The 'nn' method of cat_vol_approx2479 with its defaults.  On a grid four
 * times coarser the mean of the given voxels is continued to its nearest
 * neighbours, smoothed outside the hull of the data (a closing by 20 voxels
 * of a mask reduced once more), and passed through Laplace and median
 * filters that also act on the given voxels: the result is a smooth field in
 * which neighbouring tissues mix, not an interpolation that keeps the data.
 *
 * \param T (in/out) field with 0 for missing values, filled in place
 * \param d (in)     dimensions
 * \return 0 on success, 1 if no value is left on the coarse grid
 */
static int
ornlm_approx(float *T, const int d[3])
{
    const double unit[3] = {1.0, 1.0, 1.0};
    const double lf = 0.4;
    const int n = d[0] * d[1] * d[2];
    int ss[3], rd[3], ss2[3], rd2[3], nr, nr2, i, any = 0;
    double vxr[3], vx2[3];
    float maxT = (float)ORNLM_EPS;
    float *Tr, *TA, *TAS, *Brr, *BMf;
    unsigned char *B2, *BM, *mask;

    for (i = 0; i < n; i++)
    {
        if (!isfinite(T[i]))
            T[i] = 0.0f;
        if (T[i] != 0.0f && T[i] > maxT)
            maxT = T[i];
    }
    for (i = 0; i < n; i++)
        T[i] /= maxT;

    Tr = ornlm_reduce(T, d, unit, ORNLM_APPROX_STEP, ORNLM_APPROX_MINSIZE, ss, rd, vxr);
    nr = rd[0] * rd[1] * rd[2];
    for (i = 0; i < nr; i++)
        any |= Tr[i] > 0.0f;
    if (!any)
    {
        free(Tr);
        return 1;
    }

    /* hull of the data: reduced again, closed, brought back */
    TA = SAFE_MALLOC(float, nr);
    for (i = 0; i < nr; i++)
        TA[i] = (Tr[i] > 0.0f) ? 1.0f : 0.0f;
    Brr = ornlm_reduce(TA, rd, vxr, 16.0, 16, ss2, rd2, vx2);
    nr2 = rd2[0] * rd2[1] * rd2[2];
    B2 = SAFE_MALLOC(unsigned char, nr2);
    for (i = 0; i < nr2; i++)
        B2[i] = Brr[i] > 0.5f;
    ornlm_distclose(B2, rd2);
    for (i = 0; i < nr2; i++)
        Brr[i] = (float)B2[i];
    BMf = SAFE_MALLOC(float, nr);
    ornlm_expand(Brr, rd2, ss2, rd, BMf);
    BM = SAFE_MALLOC(unsigned char, nr);
    if (ss2[0] > 1 || ss2[1] > 1 || ss2[2] > 1)
    {
        cat12_vol_smooth3X(BMf, rd, (double)(ss2[0] + ss2[1] + ss2[2]) / 3.0);
        for (i = 0; i < nr; i++)
            BM[i] = BMf[i] > 0.5f;
    }
    else
    {
        for (i = 0; i < nr; i++)
            BM[i] = BMf[i] != 0.0f;
    }
    free(Brr);
    free(B2);
    free(BMf);

    /* nearest neighbours, smoothed outside the hull */
    TAS = SAFE_MALLOC(float, nr);
    mask = SAFE_MALLOC(unsigned char, nr);
    memcpy(TA, Tr, sizeof(float) * nr);
    ornlm_nearest(TA, rd, vxr);
    memcpy(TAS, TA, sizeof(float) * nr);
    cat12_vol_smooth3X(TAS, rd, 2.0);
    for (i = 0; i < nr; i++)
    {
        if (!BM[i])
            TA[i] = TAS[i];
        mask[i] = BM[i] && Tr[i] != 0.0f;
    }
    cat12_vol_laplace3R(TA, mask, rd, lf);
    ornlm_median3(TA, NULL, rd);
    cat12_vol_laplace3R(TA, mask, rd, lf);

    /* once more from what lies inside the hull or was given */
    for (i = 0; i < nr; i++)
    {
        if (!(BM[i] || Tr[i] != 0.0f))
            TA[i] = 0.0f;
    }
    ornlm_nearest(TA, rd, vxr);
    memcpy(TAS, TA, sizeof(float) * nr);
    cat12_vol_smooth3X(TAS, rd, 4.0);
    for (i = 0; i < nr; i++)
    {
        if (!BM[i])
            TA[i] = TAS[i];
        mask[i] = !BM[i];
    }
    cat12_vol_laplace3R(TA, BM, rd, lf);
    ornlm_median3(TA, mask, rd);
    for (i = 0; i < nr; i++)
        mask[i] = Tr[i] != 0.0f;
    cat12_vol_laplace3R(TA, mask, rd, lf);

    ornlm_expand(TA, rd, ss, d, T);
    for (i = 0; i < n; i++)
        T[i] *= maxT;

    free(Tr);
    free(TA);
    free(TAS);
    free(BM);
    free(mask);
    return 0;
}

/**
 * \brief Peak of the log-intensity histogram, as MATLAB's histcounts bins it.
 *
 * ORNLM_HIST_BINS bins of a width rounded up to a "nice" number, the counts
 * smoothed with [1 2 3 2 1] / 9; returns exp of the centre of the first
 * highest bin.  The edges follow histcounts(x, 64) for single input, so that
 * the value is the one CAT12 finds.
 *
 * \param lg (in) log intensities
 * \param n  (in) their number, > 0
 * \return intensity at the peak
 */
static double
ornlm_log_peak(const float *lg, int n)
{
    const float nb = (float)ORNLM_HIST_BINS;
    float xmin = lg[0], xmax = lg[0], xscale, raw, p10, bw, left, ll, ul;
    double cnt[ORNLM_HIST_BINS], best = -1.0;
    int i, b, ib = 0;

    for (i = 1; i < n; i++)
    {
        if (lg[i] < xmin)
            xmin = lg[i];
        if (lg[i] > xmax)
            xmax = lg[i];
    }
    xscale = (fabsf(xmin) > fabsf(xmax)) ? fabsf(xmin) : fabsf(xmax);
    if (!(xmax - xmin > sqrtf(nextafterf(xscale, INFINITY) - xscale)))
        return exp((double)xmin);

    raw = (xmax - xmin) / nb;
    p10 = powf(10.0f, floorf(log10f(raw)));
    bw = p10 * floorf(raw / p10);
    left = bw * floorf(xmin / bw);
    if (left > xmin)
        left = xmin;
    ll = (xmax - left) / nb;
    ul = (xmax - left) / (nb - 1.0f);
    p10 = powf(10.0f, floorf(log10f(ul - ll)));
    bw = p10 * ceilf(ll / p10);

    for (b = 0; b < ORNLM_HIST_BINS; b++)
        cnt[b] = 0.0;
    for (i = 0; i < n; i++)
    {
        b = (int)floorf((lg[i] - left) / bw);
        if (b < 0)
            b = 0;
        if (b > ORNLM_HIST_BINS - 1)
            b = ORNLM_HIST_BINS - 1;
        cnt[b] += 1.0;
    }

    for (b = 0; b < ORNLM_HIST_BINS; b++)
    {
        static const double kern[5] = {1.0, 2.0, 3.0, 2.0, 1.0};
        double s = 0.0;
        int k;

        for (k = -2; k <= 2; k++)
        {
            if (b + k >= 0 && b + k < ORNLM_HIST_BINS)
                s += kern[k + 2] * cnt[b + k];
        }
        if (s > best)
        {
            best = s;
            ib = b;
        }
    }

    {
        const float e0 = left + (float)ib * bw;
        float e1 = left + (float)(ib + 1) * bw;

        if (ib == ORNLM_HIST_BINS - 1 && e1 < xmax)
            e1 = xmax;
        return exp((double)((e0 + e1) / 2.0f));
    }
}

/**
 * \brief Local intensity of the homogeneous tissues and the dominant one.
 *
 * cat_vol_ornlm_bias of CAT12.  On a grid of about 2 mm: the head is what is
 * brighter than min(0.5 p90, max(0.2 p90, 2 bg)), p90 the 90th percentile of
 * the image and bg the median of its border (the background noise); the
 * homogeneous voxels are those of the head with a relative gradient below
 * twice its 30th percentile.  The intensity of the dominant tissue is the peak
 * of their log-intensity histogram (white matter in T1, T2 and PD images).
 * The field is their intensity where the relative gradient is also below 0.3,
 * approximated in between on a grid of about 8 mm (ornlm_approx()), smoothed
 * by 2 mm and interpolated to the full grid: image / field is about 1 inside
 * the homogeneous tissues, and not at their borders.
 *
 * \param Y      (in)  image, zeros are missing values
 * \param dims   (in)  its dimensions
 * \param vx     (in)  its voxel size in mm
 * \param Yw     (out) the field, > 0
 * \param tissue (out) intensity of the dominant homogeneous tissue
 * \return 0 on success, 1 if the image has no homogeneous tissue
 */
static int
ornlm_field(const float *Y, const int dims[3], const double vx[3], float *Yw,
            double *tissue)
{
    int ss[3], rd[3], nr, i, x, y, z, n, nf, nh, ok = 0;
    double vxr[3], p90, bg, thr, p30;
    float *Yr, *Yg, *buf;
    unsigned char *Yf;

    *tissue = NAN;
    Yr = ornlm_reduce(Y, dims, vx, ORNLM_FIELD_RES, ORNLM_FIELD_MINSIZE, ss, rd, vxr);
    nr = rd[0] * rd[1] * rd[2];
    Yg = SAFE_MALLOC(float, nr);
    buf = SAFE_MALLOC(float, nr + 1);
    Yf = SAFE_CALLOC(unsigned char, nr);
    ornlm_relgrad(Yr, rd, Yg);

    /* 90th percentile of the image and the level of its border */
    n = 0;
    for (i = 0; i < nr; i++)
    {
        if (Yr[i] > 0.0f)
            buf[n++] = Yr[i];
    }
    if (n > 0)
    {
        p90 = ornlm_prctile(buf, n, 90.0);

        n = 0;
        buf[n++] = 0.0f;
        for (z = 0; z < rd[2]; z++)
        {
            for (y = 0; y < rd[1]; y++)
            {
                for (x = 0; x < rd[0]; x++)
                {
                    i = (z * rd[1] + y) * rd[0] + x;
                    if ((x == 0 || x == rd[0] - 1 || y == 0 || y == rd[1] - 1 ||
                         z == 0 || z == rd[2] - 1) && Yr[i] > 0.0f)
                        buf[n++] = Yr[i];
                }
            }
        }
        bg = ornlm_prctile(buf, n, 50.0);

        /* head, and its homogeneous voxels */
        thr = (0.2 * p90 > 2.0 * bg) ? 0.2 * p90 : 2.0 * bg;
        if (0.5 * p90 < thr)
            thr = 0.5 * p90;
        nf = 0;
        for (i = 0; i < nr; i++)
        {
            Yf[i] = (double)Yr[i] > thr;
            if (Yf[i])
                buf[nf++] = Yg[i];
        }
        if (nf > 0)
        {
            p30 = ornlm_prctile(buf, nf, 30.0);
            nh = 0;
            for (i = 0; i < nr; i++)
            {
                Yf[i] = Yf[i] && (double)Yg[i] < 2.0 * p30;
                if (Yf[i])
                    buf[nh++] = logf(Yr[i]);
            }
            if (nh > 0)
            {
                *tissue = ornlm_log_peak(buf, nh);
                ok = 1;
            }
        }
    }

    if (ok)
    {
        int nw = 0;

        for (i = 0; i < nr; i++)
        {
            if (!(Yf[i] && Yg[i] < 0.3f))
                Yr[i] = 0.0f;
            else
                nw++;
        }
        ok = nw > 0;
    }
    if (ok)
        ok = ornlm_approx(Yr, rd) == 0;
    if (ok)
    {
        cat12_vol_smooth3X(Yr, rd, ORNLM_FIELD_RES / ((vxr[0] + vxr[1] + vxr[2]) / 3.0));
        ornlm_expand(Yr, rd, ss, dims, Yw);
        n = dims[0] * dims[1] * dims[2];
        for (i = 0; i < n; i++)
        {
            if (!(Yw[i] > (float)ORNLM_EPS))
                Yw[i] = (float)ORNLM_EPS;
        }
    }

    free(Yr);
    free(Yg);
    free(buf);
    free(Yf);
    return !ok;
}

/**
 * \brief Noise SD of an image from its homogeneous dominant tissue.
 *
 * cat_vol_ornlm_noise of CAT12.  The residual of the image to its 3x3x3 mean
 * holds 26/27 of the noise variance and nothing of a smooth signal.  Its
 * robust SD (1.4826 MAD) is taken where the normalised image, smoothed with
 * a Gaussian of 1.5 voxels, is within 10% of 1 and has a relative gradient
 * below 0.15 per voxel, two voxels away from missing values; the mask is
 * closed and eroded by one voxel.  A Rician SD is close to the Gaussian one
 * at the SNR of such tissue.
 *
 * \param Y    (in)  image, zeros are missing values
 * \param Ym   (in)  image / local intensity field
 * \param dims (in)  dimensions
 * \param nvox (out) voxels of that tissue
 * \return noise SD in the units of Y, NaN with fewer than
 *         ORNLM_MIN_NOISE_VOXELS voxels of such tissue
 */
static double
ornlm_noise_sd(const float *Y, const float *Ym, const int dims[3], int *nvox)
{
    const int n = dims[0] * dims[1] * dims[2];
    const double g[5] = {exp(-4.0 / 4.5), exp(-1.0 / 4.5), 1.0, exp(-1.0 / 4.5), exp(-4.0 / 4.5)};
    const double gs = g[0] + g[1] + g[2] + g[3] + g[4];
    const double gauss[5] = {g[0] / gs, g[1] / gs, g[2] / gs, g[3] / gs, g[4] / gs};
    const double box[3] = {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};
    float *Ys, *Yg;
    unsigned char *Yh, *Y1;
    double med, sd = NAN;
    int i, nh = 0;

    Ys = SAFE_MALLOC(float, n);
    Yg = SAFE_MALLOC(float, n);
    Yh = SAFE_MALLOC(unsigned char, n);
    Y1 = SAFE_MALLOC(unsigned char, n);

    memcpy(Ys, Ym, sizeof(float) * n);
    ornlm_convolve(Ys, dims, gauss, 5);
    ornlm_relgrad(Ys, dims, Yg);

    for (i = 0; i < n; i++)
        Y1[i] = Y[i] != 0.0f;
    ornlm_morph(Y1, dims, 2, MORPH_BOX_ERODE, 1);
    for (i = 0; i < n; i++)
        Yh[i] = Yg[i] < 0.15f && fabsf(Ys[i] - 1.0f) < 0.1f && Y1[i];
    ornlm_morph(Yh, dims, 1, MORPH_BOX_CLOSE, 0);
    ornlm_morph(Yh, dims, 1, MORPH_BOX_ERODE, 1);
    free(Y1);

    /* residual to the local mean in that tissue */
    memcpy(Ys, Y, sizeof(float) * n);
    ornlm_convolve(Ys, dims, box, 3);
    for (i = 0; i < n; i++)
    {
        if (Yh[i])
            Yg[nh++] = Y[i] - Ys[i];
    }
    if (nh >= ORNLM_MIN_NOISE_VOXELS)
    {
        med = ornlm_prctile(Yg, nh, 50.0);
        for (i = 0; i < nh; i++)
            Yg[i] = (float)fabs((double)Yg[i] - med);
        sd = 1.4826 * ornlm_prctile(Yg, nh, 50.0) * sqrt(27.0 / 26.0);
    }
    *nvox = nh;

    free(Ys);
    free(Yg);
    free(Yh);
    return sd;
}

/**
 * \brief Set the options of CAT_OrnlmAdaptive() to their defaults.
 *
 * Those of cat_vol_ornlm.m: strength 0.5 (h equal to the noise SD), the noise
 * estimated from the image, a noise floor of 0.015, the output limited to the
 * 0.01 and 99.99 percentiles of the input, search radius 3 and patch radius 1.
 *
 * \param opt (out) options to initialise
 */
void CAT_OrnlmAdaptiveOptionsInit(CAT_OrnlmAdaptiveOptions *opt)
{
    if (!opt)
        return;

    opt->strength = 0.5;
    opt->noise = 0.0;
    opt->nsr_floor = 0.015;
    opt->zero_step = 0.0;
    opt->clip = 0.01;
    opt->v = 3;
    opt->f = 1;
    opt->nthreads = 0;
}

/**
 * \brief ORNLM filter whose strength follows the noise of the image.
 *
 * What cat_vol_ornlm.m of CAT12 does for the CAT-SPM segmentation:
 *
 *  1. the image is divided by the local intensity of its homogeneous tissues,
 *     which takes out the bias field (ornlm_field());
 *  2. the noise SD sigma is the robust SD of the residual to the 3x3x3 mean
 *     in the homogeneous dominant tissue (ornlm_noise_sd()), and
 *     NSR = sigma / T with the intensity T of that tissue;
 *  3. the normalised image is filtered with h = 2 strength NSR and the
 *     Rician correction for its local noise SD, sigma / field (at most
 *     10 NSR, where the field runs out);
 *  4. the change is applied with the weight
 *     min(1, 2 strength (1 - nsr_floor / NSR)), raised to the power 1.05
 *     in the units of the normalised image: an image with as little noise as
 *     nsr_floor stays as it is, a noisy one gets nearly the full filter.
 *
 * Zeros and non-finite values are missing values and come back unchanged; a
 * voxel the filter turns into 0 gets zero_step instead, so that a mask of
 * exact zeros neither grows nor shrinks.  Without homogeneous tissue
 * (fewer than ORNLM_MIN_NOISE_VOXELS voxels of it) the noise cannot be
 * estimated and the image is returned as it came.  The Rician correction is
 * always on, so values below zero in filtered tissue can come out positive.
 *
 * The output is limited to the 0.01 and 99.99 percentiles of the input
 * (CAT_OrnlmAdaptiveOptions::clip), also when nothing is filtered.
 *
 * Differences to cat_vol_ornlm.m: an image that gets a weight of 0 is not
 * passed through the filter, an image whose noise cannot be estimated is not
 * clipped either, and there is no handling of 4D data.
 *
 * \param ima       (in/out) image volume, filtered in place
 * \param dims      (in)     volume dimensions {nx, ny, nz}
 * \param voxelsize (in)     voxel size in mm, NULL for 1 mm
 * \param options   (in)     options, NULL for the defaults of
 *                           CAT_OrnlmAdaptiveOptionsInit()
 * \param noise     (out)    what was estimated and used, or NULL
 * \return 0 on success, 1 for invalid arguments, 2 if the noise could not be
 *         estimated (the image is unchanged): fewer than 30 voxels of
 *         homogeneous tissue, as in an empty or constant image or a label map
 *         of integers.  A label map with partial volumes is not such a case:
 *         its white matter gives a tiny estimate, 0 is returned, nothing is
 *         filtered, and the percentile limit cuts its largest values
 */
int CAT_OrnlmAdaptive(float *ima, const int *dims, const double *voxelsize,
                      const CAT_OrnlmAdaptiveOptions *options, CAT_OrnlmNoise *noise)
{
    CAT_OrnlmAdaptiveOptions opt;
    CAT_OrnlmNoise est;
    const double one[3] = {1.0, 1.0, 1.0};
    const double *vx = voxelsize ? voxelsize : one;
    int bb[6], cd[3], a, x, y, z, i, n, nvox = 0, rc = 0;
    float *Y, *Yw, *Ym;
    float vmin = FLT_MAX, vmax = -FLT_MAX, zstep;
    float clip_lo = -FLT_MAX, clip_hi = FLT_MAX;
    double tissue = NAN, sigma = NAN, nsr = NAN, h = 0.0, fb = 0.0;

    est.sigma = est.tissue = est.nsr = NAN;
    est.h = est.blend = 0.0;
    est.nvox = 0;
    if (noise)
        *noise = est;

    if (!ima || !dims || dims[0] < 1 || dims[1] < 1 || dims[2] < 1)
        return 1;

    if (options)
        opt = *options;
    else
        CAT_OrnlmAdaptiveOptionsInit(&opt);
    if (opt.v < 0 || opt.f < 0 || !(opt.strength >= 0.0))
        return 1;

    /* box around the voxels that carry data, with a margin of 2 mm */
    for (a = 0; a < 3; a++)
    {
        bb[2 * a] = dims[a];
        bb[2 * a + 1] = -1;
    }
    for (z = 0; z < dims[2]; z++)
    {
        for (y = 0; y < dims[1]; y++)
        {
            const float *p = ima + ((size_t)z * dims[1] + y) * dims[0];

            for (x = 0; x < dims[0]; x++)
            {
                if (p[x] != 0.0f && isfinite(p[x]))
                {
                    if (x < bb[0])
                        bb[0] = x;
                    if (x > bb[1])
                        bb[1] = x;
                    if (y < bb[2])
                        bb[2] = y;
                    if (y > bb[3])
                        bb[3] = y;
                    if (z < bb[4])
                        bb[4] = z;
                    if (z > bb[5])
                        bb[5] = z;
                    if (p[x] < vmin)
                        vmin = p[x];
                    if (p[x] > vmax)
                        vmax = p[x];
                }
            }
        }
    }
    if (bb[1] < 0)
        return 2; /* nothing but missing values */

    for (a = 0; a < 3; a++)
    {
        int d = (int)floor(2.0 / ((vx[a] > 0.0) ? vx[a] : 1.0) + 0.5);

        if (d < 1)
            d = 1;
        bb[2 * a] = (bb[2 * a] - d > 0) ? bb[2 * a] - d : 0;
        bb[2 * a + 1] = (bb[2 * a + 1] + d < dims[a] - 1) ? bb[2 * a + 1] + d : dims[a] - 1;
        cd[a] = bb[2 * a + 1] - bb[2 * a] + 1;
    }
    n = cd[0] * cd[1] * cd[2];

    Y = SAFE_MALLOC(float, n);
    Yw = SAFE_MALLOC(float, n);
    Ym = SAFE_MALLOC(float, n);
    for (z = 0; z < cd[2]; z++)
    {
        for (y = 0; y < cd[1]; y++)
        {
            const float *p = ima + ((size_t)(z + bb[4]) * dims[1] + (y + bb[2])) * dims[0] + bb[0];
            float *q = Y + ((size_t)z * cd[1] + y) * cd[0];

            for (x = 0; x < cd[0]; x++)
                q[x] = isfinite(p[x]) ? p[x] : 0.0f;
        }
    }

    /* the percentiles the output is limited to, over the box with its
       missing values (Yw is free until the field is estimated) */
    if (opt.clip > 0.0 && opt.clip < 50.0)
    {
        memcpy(Yw, Y, sizeof(float) * n);
        clip_lo = (float)ornlm_prctile(Yw, n, opt.clip);
        clip_hi = (float)ornlm_prctile(Yw, n, 100.0 - opt.clip);
        if (clip_lo > 0.0f)
            clip_lo = 0.0f;
    }
    zstep = (opt.zero_step > 0.0) ? (float)opt.zero_step
                                  : nextafterf(fabsf(vmax) > fabsf(vmin) ? fabsf(vmax) : fabsf(vmin),
                                               INFINITY) -
                                        (fabsf(vmax) > fabsf(vmin) ? fabsf(vmax) : fabsf(vmin));

    /* intensity field, dominant tissue and noise */
    if (ornlm_field(Y, cd, vx, Yw, &tissue) == 0)
    {
        for (i = 0; i < n; i++)
            Ym[i] = Y[i] / Yw[i];
        if (opt.noise > 0.0)
        {
            nsr = opt.noise;
            sigma = nsr * tissue;
        }
        else
        {
            sigma = ornlm_noise_sd(Y, Ym, cd, &nvox);
            nsr = sigma / tissue;
        }
    }

    if (!isfinite(nsr) || !(nsr >= 0.0))
        rc = 2;
    else
    {
        h = 2.0 * opt.strength * nsr;
        fb = 2.0 * opt.strength * (1.0 - opt.nsr_floor / ((nsr > ORNLM_EPS) ? nsr : ORNLM_EPS));
        if (fb < 0.0)
            fb = 0.0;
        if (fb > 1.0)
            fb = 1.0;
    }

    if (rc == 0 && h > 0.0 && fb > 0.0)
    {
        CAT_OrnlmOptions ko;
        float *sig = Y; /* the image itself is no longer needed */
        float *Ys = SAFE_MALLOC(float, n);

        /* noise SD of the normalised image, limited where the field runs out */
        for (i = 0; i < n; i++)
        {
            const double s = nsr * tissue / (double)Yw[i];

            sig[i] = (float)((s < 10.0 * nsr) ? s : 10.0 * nsr);
        }
        memcpy(Ys, Ym, sizeof(float) * n);

        CAT_OrnlmOptionsInit(&ko);
        ko.normalize = 0;
        ko.sigma_map = sig;
        ko.nthreads = opt.nthreads;
        (void)CAT_Ornlm(Ys, cd, opt.v, opt.f, (float)h, &ko);

        if (vmin > 0.0f)
            vmin = 0.0f;

        /* apply the change with the weight fb and write the result back */
        for (z = 0; z < cd[2]; z++)
        {
            for (y = 0; y < cd[1]; y++)
            {
                float *p = ima + ((size_t)(z + bb[4]) * dims[1] + (y + bb[2])) * dims[0] + bb[0];

                for (x = 0; x < cd[0]; x++)
                {
                    float d, val;

                    if (p[x] == 0.0f || !isfinite(p[x]))
                        continue;
                    i = (z * cd[1] + y) * cd[0] + x;
                    d = Ys[i] - Ym[i];
                    val = Ym[i] + (float)((d < 0.0f ? -1.0 : 1.0) * pow(fabs((double)d), 1.05) * fb);
                    val *= Yw[i];
                    if (val < vmin)
                        val = vmin;
                    if (val > vmax)
                        val = vmax;
                    if (val == 0.0f || !isfinite(val))
                        val = isfinite(val) ? zstep : p[x];
                    p[x] = val;
                }
            }
        }
        free(Ys);
    }

    /* Limit the output to the percentiles of the input, filtered or not, as
       cat_vol_ornlm does: single extreme values (vessels, fat, spikes) would
       otherwise set the intensity range of whatever comes next.  A voxel
       this turns into 0 gets zero_step. */
    if (rc == 0 && (clip_lo > -FLT_MAX || clip_hi < FLT_MAX))
    {
        const size_t nall = (size_t)dims[0] * dims[1] * dims[2];
        size_t q;

        for (q = 0; q < nall; q++)
        {
            float val = ima[q];

            if (val == 0.0f || !isfinite(val))
                continue;
            if (val < clip_lo)
                val = clip_lo;
            if (val > clip_hi)
                val = clip_hi;
            ima[q] = (val == 0.0f) ? zstep : val;
        }
    }

    est.sigma = sigma;
    est.tissue = tissue;
    est.nsr = nsr;
    est.h = (rc == 0) ? h : 0.0;
    est.blend = (rc == 0 && h > 0.0) ? fb : 0.0;
    est.nvox = nvox;
    if (noise)
        *noise = est;

    free(Y);
    free(Yw);
    free(Ym);
    return rc;
}
