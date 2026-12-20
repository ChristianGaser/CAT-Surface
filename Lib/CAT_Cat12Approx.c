/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * C ports of cat_vol_approx of CAT12 (the 'nn' method of cat_vol_approx2479
 * with its defaults, which every call of cat_vol_approx ends in) and of the
 * parts of cat_vol_resize ('reduceV' with 'meanm', 'dereduceV') and
 * cat_vol_median3 it uses (Robert Dahnke, Christian Gaser).
 *
 * They follow the MATLAB originals step by step and differ from the
 * functions of the same purpose in libCAT (vol_approx(), median3()).  They
 * were written for the noise-adaptive ORNLM filter (CAT_OrnlmAdaptive.c),
 * where the field they give was checked against MATLAB on 20 T1 images, and
 * are shared with the local adaptive segmentation (CAT_Las.c).  Volumes are
 * stored in MATLAB order (x fastest).
 *
 * This file is compiled like CAT_OrnlmAdaptive.c, without the contraction
 * pragma of CAT_Cat12Utils.c, so that the filter gives the bits it gave when
 * the functions were static there.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_Cat12Approx.h"
#include "CAT_Cat12Utils.h"
#include "CAT_SafeAlloc.h"

#define CAT12_APPROX_STEP 4.0   /* voxels per voxel of the grid the field is
                                   approximated on */
#define CAT12_APPROX_MINSIZE 16 /* and its smallest size in voxels */
#define CAT12_APPROX_EPS 2.220446049250313e-16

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
float *
cat12_vol_reduce(const float *Y, const int dims[3], const double vx[3], double res,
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
void
cat12_vol_dereduce(const float *R, const int rd[3], const int ss[3], const int dims[3],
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
void
cat12_vol_median3(float *D, const unsigned char *Bi, const int d[3])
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
approx_distclose(unsigned char *B, const int d[3])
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
approx_nearest(float *T, const int d[3], const double vx[3])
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
int
cat12_vol_approx(float *T, const int d[3])
{
    const double unit[3] = {1.0, 1.0, 1.0};
    const double lf = 0.4;
    const int n = d[0] * d[1] * d[2];
    int ss[3], rd[3], ss2[3], rd2[3], nr, nr2, i, any = 0;
    double vxr[3], vx2[3];
    float maxT = (float)CAT12_APPROX_EPS;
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

    Tr = cat12_vol_reduce(T, d, unit, CAT12_APPROX_STEP, CAT12_APPROX_MINSIZE, ss, rd, vxr);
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
    Brr = cat12_vol_reduce(TA, rd, vxr, 16.0, 16, ss2, rd2, vx2);
    nr2 = rd2[0] * rd2[1] * rd2[2];
    B2 = SAFE_MALLOC(unsigned char, nr2);
    for (i = 0; i < nr2; i++)
        B2[i] = Brr[i] > 0.5f;
    approx_distclose(B2, rd2);
    for (i = 0; i < nr2; i++)
        Brr[i] = (float)B2[i];
    BMf = SAFE_MALLOC(float, nr);
    cat12_vol_dereduce(Brr, rd2, ss2, rd, BMf);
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
    approx_nearest(TA, rd, vxr);
    memcpy(TAS, TA, sizeof(float) * nr);
    cat12_vol_smooth3X(TAS, rd, 2.0);
    for (i = 0; i < nr; i++)
    {
        if (!BM[i])
            TA[i] = TAS[i];
        mask[i] = BM[i] && Tr[i] != 0.0f;
    }
    cat12_vol_laplace3R(TA, mask, rd, lf);
    cat12_vol_median3(TA, NULL, rd);
    cat12_vol_laplace3R(TA, mask, rd, lf);

    /* once more from what lies inside the hull or was given */
    for (i = 0; i < nr; i++)
    {
        if (!(BM[i] || Tr[i] != 0.0f))
            TA[i] = 0.0f;
    }
    approx_nearest(TA, rd, vxr);
    memcpy(TAS, TA, sizeof(float) * nr);
    cat12_vol_smooth3X(TAS, rd, 4.0);
    for (i = 0; i < nr; i++)
    {
        if (!BM[i])
            TA[i] = TAS[i];
        mask[i] = !BM[i];
    }
    cat12_vol_laplace3R(TA, BM, rd, lf);
    cat12_vol_median3(TA, mask, rd);
    for (i = 0; i < nr; i++)
        mask[i] = Tr[i] != 0.0f;
    cat12_vol_laplace3R(TA, mask, rd, lf);

    cat12_vol_dereduce(TA, rd, ss, d, T);
    for (i = 0; i < n; i++)
        T[i] *= maxT;

    free(Tr);
    free(TA);
    free(TAS);
    free(BM);
    free(mask);
    return 0;
}
