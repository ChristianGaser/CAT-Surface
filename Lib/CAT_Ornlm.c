/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 */

/*
 *
 * This code is a modified version of ornlm.c
 * from Pierrick Coupe and Jose V. Manon
 *
 * Original authors :
 * Pierrick Coupe - pierrick.coupe@gmail.com
 * Jose V. Manjon - jmanjon@fis.upv.es
 * Brain Imaging Center, Montreal Neurological Institute.
 * Mc Gill University
 *
 * Copyright (C) 2008 Pierrick Coupe and Jose V. Manjon
 *
 *
 *                          Details on ONLM filter
 ****************************************************************************
 *  The ONLM filter is described in:
 *
 *  P. Coupe, P. Yger, S. Prima, P. Hellier, C. Kervrann, C. Barillot.
 *  An Optimized Blockwise Non Local Means Denoising Filter for 3D Magnetic
 *  Resonance Images. IEEE Transactions on Medical Imaging, 27(4):425-441,
 *  April 2008
 ****************************************************************************
 *
 *
 *                      Details on Rician adaptation
 ****************************************************************************
 *  The adaptation to Rician noise is described in:
 *
 *  N. Wiest-Daessle, S. Prima, P. Coupe, S.P. Morrissey, C. Barillot.
 *  Rician noise removal by non-local means filtering for low
 *  signal-to-noise ratio MRI: Applications to DT-MRI. In 11th
 *  International Conference on Medical Image Computing and
 *  Computer-Assisted Intervention, MICCAI'2008,
 *  Pages 171-179, New York, USA, September 2008
 ****************************************************************************
 *
 *
 *                   Changes to the original (as in CAT12)
 ****************************************************************************
 *  The estimator follows ornlm_float.c of CAT12 (08a4dda0, 4f8d0285):
 *
 *  - weights relative to the best patch, w = exp(-(d - dmin)/h^2), summed in
 *    double: the common factor cancels, and the float weights no longer
 *    underflow to 0 at small h
 *  - Rician estimate A^2 = min(m2 - 2 sigma^2, m1^2 - sigma^2) from the
 *    weighted mean m1 and the weighted mean of squares m2, at least 0.01 m2:
 *    no RMS bias where different intensities are averaged, and no new zeros.
 *    sigma is a scalar or a map, by default h
 *  - a block without a similar patch keeps its (signed) input
 *  - the block slices of one phase (slice index modulo f + 1) never write the
 *    same voxel, so the result does not depend on the number of threads
 *  - a fast path for patches inside the volume; volumes with one slice
 *
 *  The classic estimator (CAT_OrnlmOptions::classic, and ornlm()) is the one
 *  from before these changes and is kept bit for bit, because its callers
 *  were tuned with it: absolute float weights exp(-d/h^2), the estimate
 *  sqrt(max(0, m2 - 2 sigma^2)) for every block, and the variance without the
 *  neighbours in the first slice.
 *
 *  CAT_OrnlmAdaptive() (CAT_OrnlmAdaptive.c) sets the strength from the noise
 *  of the image, as cat_vol_ornlm.m of CAT12 does for the CAT-SPM
 *  segmentation.
 ****************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "CAT_Nlm.h"
#include "CAT_SafeAlloc.h"
#include "CAT_Math.h"
#include "CAT_Vol.h"

/* Threads of the estimator, by default and at most.  Its result does not
   depend on the number. */
#define ORNLM_NTHREADS 8
#define ORNLM_MAX_NTHREADS 64

/* Slabs the classic estimator cuts the volume into.  Every slab starts its
   own grid of block slices, so this number is part of the classic result and
   must not change. */
#define ORNLM_CLASSIC_SLABS 16

/* What one worker needs: the volumes, the parameters and its block slices. */
typedef struct
{
    const float *ima;       /* image the patches are read from */
    const float *means;     /* local 3x3x3 mean */
    const float *variances; /* local 3x3x3 variance */
    const float *sig;       /* noise SD per voxel, or NULL */
    float *fima;            /* sum of the block estimates of every voxel */
    const int *dims;        /* {cols, rows, slices} */
    const int *off;         /* offsets of the patch voxels (order z, x, y) */
    int v;                  /* radius of the search volume */
    int f;                  /* radius of the patch */
    int Ndims;              /* voxels of a patch */
    int classic;            /* estimator from before the Rician rework */
    float h;                /* smoothing parameter */
    float inv_h2;           /* classic: 1 / h^2 in single precision */
    double hh;              /* 2 sigma^2 where there is no map */
    int k0, kstep, kend;    /* block slices k0, k0 + kstep, ... < kend */
} ornlm_arg;

/* Scratch memory of one worker. */
typedef struct
{
    double *a1, *a2;     /* weighted sums of the values and of their squares */
    int *cni, *cnj, *cnk; /* candidate blocks */
    float *cd;           /* and their patch distances */
} ornlm_scratch;

/* Is the patch of (x, y, z) completely inside the volume?  x runs along
   dims[1], y along dims[0]. */
static int
ornlm_inside(int x, int y, int z, int f, const int *d)
{
    return x - f >= 0 && x + f < d[1] && y - f >= 0 && y + f < d[0] &&
           z - f >= 0 && z + f < d[2];
}

/* Mirror an index at the border of [0, n).  One reflection is enough for a
   patch radius up to n; beyond that (a radius of 2 on a single slice) the
   index would leave the volume, so it is held at the first voxel. */
static int
ornlm_mirror(int i, int n)
{
    if (i < 0)
        i = -i;
    if (i >= n)
        i = 2 * n - i - 1;
    return (i < 0) ? 0 : i;
}

/**
 * \brief Mean squared distance of two patches, mirrored at the volume border.
 *
 * \param ima (in) image volume
 * \param x   (in) first patch centre x
 * \param y   (in) first patch centre y
 * \param z   (in) first patch centre z
 * \param nx  (in) second patch centre x
 * \param ny  (in) second patch centre y
 * \param nz  (in) second patch centre z
 * \param f   (in) radius of the patch
 * \param sx  (in) volume size in x (dims[1])
 * \param sy  (in) volume size in y (dims[0])
 * \param sz  (in) volume size in z
 * \return mean squared difference of the two patches
 */
static float
ornlm_distance_border(const float *ima, int x, int y, int z,
                      int nx, int ny, int nz, int f, int sx, int sy, int sz)
{
    float distancetotal = 0, acu = 0, df;
    int i, j, k, ni1, nj1, ni2, nj2, nk1, nk2;

    for (k = -f; k <= f; k++)
    {
        for (i = -f; i <= f; i++)
        {
            for (j = -f; j <= f; j++)
            {
                ni1 = ornlm_mirror(x + i, sx);
                nj1 = ornlm_mirror(y + j, sy);
                nk1 = ornlm_mirror(z + k, sz);
                ni2 = ornlm_mirror(nx + i, sx);
                nj2 = ornlm_mirror(ny + j, sy);
                nk2 = ornlm_mirror(nz + k, sz);

                df = ima[nk1 * (sx * sy) + (ni1 * sy) + nj1] -
                     ima[nk2 * (sx * sy) + (ni2 * sy) + nj2];
                distancetotal += df * df;
                acu += 1;
            }
        }
    }

    return distancetotal / acu;
}

/* Mean squared distance of two patches inside the volume, summed in the
   order of ornlm_distance_border() so that both give the same value. */
static float
ornlm_distance_inside(const float *ima, int c1, int c2, const int *off, int n)
{
    float distancetotal = 0, df;
    int t;

    for (t = 0; t < n; t++)
    {
        df = ima[c1 + off[t]] - ima[c2 + off[t]];
        distancetotal += df * df;
    }
    return distancetotal / (float)n;
}

/**
 * \brief Add one patch to the weighted sums of a block.
 *
 * Patch voxels outside the volume take the value of the patch centre.  The
 * classic estimator sums the squares only, in single precision as it always
 * did (a2 then holds floats and a1 is not used).
 *
 * \param ima     (in)     image volume
 * \param x       (in)     patch centre x
 * \param y       (in)     patch centre y
 * \param z       (in)     patch centre z
 * \param f       (in)     radius of the patch
 * \param a1      (in/out) weighted sum of the values per patch voxel
 * \param a2      (in/out) weighted sum of the squared values per patch voxel
 * \param w       (in)     weight of the patch
 * \param d       (in)     volume dimensions {cols, rows, slices}
 * \param off     (in)     offsets of the patch voxels
 * \param n       (in)     voxels of a patch
 * \param classic (in)     non-zero for the classic estimator
 */
static void
ornlm_average_block(const float *ima, int x, int y, int z, int f, double *a1,
                    double *a2, double w, const int *d, const int *off, int n,
                    int classic)
{
    int a, b, c, xp, yp, zp, cnt, ci;
    double val;
    float vf;

    if (classic)
    {
        for (c = -f, cnt = 0; c <= f; c++)
        {
            for (a = -f; a <= f; a++)
            {
                for (b = -f; b <= f; b++, cnt++)
                {
                    xp = x + a;
                    yp = y + b;
                    zp = z + c;
                    if (zp < 0 || zp > d[2] - 1 || yp < 0 || yp > d[0] - 1 ||
                        xp < 0 || xp > d[1] - 1)
                        vf = ima[z * (d[0] * d[1]) + (x * d[0]) + y];
                    else
                        vf = ima[zp * (d[0] * d[1]) + (xp * d[0]) + yp];
                    a2[cnt] = (double)((float)a2[cnt] + vf * vf * (float)w);
                }
            }
        }
        return;
    }

    if (ornlm_inside(x, y, z, f, d))
    {
        ci = z * d[0] * d[1] + x * d[0] + y;
        for (cnt = 0; cnt < n; cnt++)
        {
            val = (double)ima[ci + off[cnt]];
            a1[cnt] += val * w;
            a2[cnt] += val * val * w;
        }
        return;
    }

    cnt = 0;
    for (c = -f; c <= f; c++)
    {
        for (a = -f; a <= f; a++)
        {
            for (b = -f; b <= f; b++)
            {
                xp = x + a;
                yp = y + b;
                zp = z + c;
                if (zp < 0 || zp > d[2] - 1 || yp < 0 || yp > d[0] - 1 ||
                    xp < 0 || xp > d[1] - 1)
                    val = (double)ima[z * (d[0] * d[1]) + (x * d[0]) + y];
                else
                    val = (double)ima[zp * (d[0] * d[1]) + (xp * d[0]) + yp];
                a1[cnt] += val * w;
                a2[cnt] += val * val * w;
                cnt++;
            }
        }
    }
}

/**
 * \brief Estimate of one voxel of a block from its weighted sums.
 *
 * With hh = 2 sigma^2 the signal is sqrt(min(m2 - 2 sigma^2, m1^2 - sigma^2)),
 * m1 the weighted mean and m2 the weighted mean of squares: the second term
 * takes over where the patches differ by more than noise, where m2 carries
 * their spread as well.  It is at least 0.1 sqrt(m2), so the background stays
 * dark without turning into zeros.  hh = 0 gives the signed mean m1.
 *
 * The classic estimate is sqrt(max(0, m2 - hh)) for every block, hh = 0
 * included: low intensities and NaN become 0 and the sign is lost.
 *
 * \param s1      (in) weighted sum of the values
 * \param s2      (in) weighted sum of the squared values
 * \param gs      (in) sum of the weights
 * \param hh      (in) 2 sigma^2
 * \param classic (in) non-zero for the classic estimator
 * \return estimate of the voxel
 */
static float
ornlm_rician_value(double s1, double s2, double gs, double hh, int classic)
{
    double m1, m2, a2;

    if (classic)
    {
        float df = (float)s2 / (float)gs - (float)hh;

        return (df > 0) ? (float)sqrt(df) : 0.0f;
    }

    m1 = s1 / gs;
    m2 = s2 / gs;
    if (hh <= 0.0)
        return (float)m1;

    a2 = m2 - hh;
    if (m1 * m1 - 0.5 * hh < a2)
        a2 = m1 * m1 - 0.5 * hh;
    if (a2 < 0.01 * m2)
        a2 = 0.01 * m2;
    return (a2 > 0) ? (float)sqrt(a2) : 0.0f;
}

/**
 * \brief Add the estimate of a block to its voxels inside the volume.
 *
 * \param E       (in/out) sum of the block estimates per voxel
 * \param x       (in)     block centre x
 * \param y       (in)     block centre y
 * \param z       (in)     block centre z
 * \param f       (in)     radius of the patch
 * \param a1      (in)     weighted sum of the values per patch voxel
 * \param a2      (in)     weighted sum of the squared values per patch voxel
 * \param gs      (in)     sum of the weights
 * \param d       (in)     volume dimensions {cols, rows, slices}
 * \param off     (in)     offsets of the patch voxels
 * \param n       (in)     voxels of a patch
 * \param hh      (in)     2 sigma^2
 * \param classic (in)     non-zero for the classic estimator
 */
static void
ornlm_value_block(float *E, int x, int y, int z, int f, const double *a1,
                  const double *a2, double gs, const int *d, const int *off,
                  int n, double hh, int classic)
{
    int a, b, c, xp, yp, zp, cnt, ci;

    if (ornlm_inside(x, y, z, f, d))
    {
        ci = z * d[0] * d[1] + x * d[0] + y;
        for (cnt = 0; cnt < n; cnt++)
            E[ci + off[cnt]] += ornlm_rician_value(a1[cnt], a2[cnt], gs, hh, classic);
        return;
    }

    cnt = 0;
    for (c = -f; c <= f; c++)
    {
        for (a = -f; a <= f; a++)
        {
            for (b = -f; b <= f; b++)
            {
                xp = x + a;
                yp = y + b;
                zp = z + c;
                if (!(zp < 0 || zp > d[2] - 1 || yp < 0 || yp > d[0] - 1 ||
                      xp < 0 || xp > d[1] - 1))
                    E[zp * (d[0] * d[1]) + (xp * d[0]) + yp] +=
                        ornlm_rician_value(a1[cnt], a2[cnt], gs, hh, classic);
                cnt++;
            }
        }
    }
}

/* Number of block centres (even indices) within f of x in [0, n). */
static int
ornlm_nblocks(int x, int f, int n)
{
    int lo = x - f, hi = x + f;

    if (lo < 0)
        lo = 0;
    if (hi > n - 1)
        hi = n - 1;
    lo += lo & 1;
    hi -= hi & 1;
    return (hi >= lo) ? (hi - lo) / 2 + 1 : 0;
}

/**
 * \brief Filter all blocks of one slice.
 *
 * A block is centred on every second voxel of the slice.  Candidates from the
 * search volume are preselected by their local mean and variance, and their
 * patch distances are kept, so that the weights can be taken relative to the
 * best one in a second pass.
 *
 * \param A (in)     volumes and parameters
 * \param k (in)     slice of the block centres
 * \param S (in/out) scratch memory of the worker
 */
static void
ornlm_process_slice(const ornlm_arg *A, int k, ornlm_scratch *S)
{
    const float *ima = A->ima, *means = A->means, *variances = A->variances;
    const int *d = A->dims, *off = A->off;
    const int sxy = d[0] * d[1], v = A->v, f = A->f, n = A->Ndims;
    const float epsilon = 0.00001f, mu1 = 0.9f, var1 = 0.5f;
    const double h2 = (double)A->h * (double)A->h;
    double *a1 = S->a1, *a2 = S->a2;
    int i, j, ii, jj, kk, ni, nj, nk, nc, ci, c0, cin, t;
    float d0, dmin, t1, t2;
    double w, totalweight, wmax, hb;

    for (i = 0; i < d[1]; i += 2)
    {
        for (j = 0; j < d[0]; j += 2)
        {
            c0 = k * sxy + i * d[0] + j;
            for (t = 0; t < n; t++)
            {
                a1[t] = 0.0;
                a2[t] = 0.0;
            }
            totalweight = 0.0;

            hb = (A->sig != NULL) ? 2.0 * (double)A->sig[c0] * (double)A->sig[c0] : A->hh;

            if (means[c0] > epsilon && variances[c0] > epsilon)
            {
                /* pass 1: the preselected candidates and their distances */
                nc = 0;
                dmin = -1.0f;
                cin = ornlm_inside(i, j, k, f, d);
                for (kk = -v; kk <= v; kk++)
                {
                    for (ii = -v; ii <= v; ii++)
                    {
                        for (jj = -v; jj <= v; jj++)
                        {
                            ni = i + ii;
                            nj = j + jj;
                            nk = k + kk;
                            if (ii == 0 && jj == 0 && kk == 0)
                                continue;
                            if (!(ni >= 0 && nj >= 0 && nk >= 0 &&
                                  ni < d[1] && nj < d[0] && nk < d[2]))
                                continue;

                            ci = nk * sxy + ni * d[0] + nj;
                            if (!(means[ci] > epsilon && variances[ci] > epsilon))
                                continue;

                            t1 = means[c0] / means[ci];
                            t2 = variances[c0] / variances[ci];
                            if (t1 > mu1 && t1 < (1 / mu1) && t2 > var1 && t2 < (1 / var1))
                            {
                                if (cin && ornlm_inside(ni, nj, nk, f, d))
                                    d0 = ornlm_distance_inside(ima, c0, ci, off, n);
                                else
                                    d0 = ornlm_distance_border(ima, i, j, k, ni, nj, nk,
                                                               f, d[1], d[0], d[2]);
                                S->cni[nc] = ni;
                                S->cnj[nc] = nj;
                                S->cnk[nc] = nk;
                                S->cd[nc] = d0;
                                nc++;
                                if (dmin < 0 || d0 < dmin)
                                    dmin = d0;
                            }
                        }
                    }
                }

                /* pass 2: the weights.  Relative to the best patch they
                   cannot underflow; the classic ones are absolute and float */
                wmax = 0.0;
                for (ci = 0; ci < nc; ci++)
                {
                    if (A->classic)
                        w = (double)expf(-S->cd[ci] * A->inv_h2);
                    else
                        w = exp(-((double)S->cd[ci] - (double)dmin) / h2);
                    if (w > wmax)
                        wmax = w;
                    ornlm_average_block(ima, S->cni[ci], S->cnj[ci], S->cnk[ci], f,
                                        a1, a2, w, d, off, n, A->classic);
                    if (A->classic)
                        totalweight = (double)((float)totalweight + (float)w);
                    else
                        totalweight += w;
                }
                if (wmax == 0.0)
                    wmax = 1.0;

                /* the block itself with the largest weight */
                ornlm_average_block(ima, i, j, k, f, a1, a2, wmax, d, off, n, A->classic);
                if (A->classic)
                    totalweight = (double)((float)totalweight + (float)wmax);
                else
                    totalweight += wmax;

                /* without a similar patch there is nothing to correct */
                ornlm_value_block(A->fima, i, j, k, f, a1, a2, totalweight, d, off, n,
                                  (A->classic || nc > 0) ? hb : 0.0, A->classic);
            }
            else
            {
                /* flat block: keep the input */
                ornlm_average_block(ima, i, j, k, f, a1, a2, 1.0, d, off, n, A->classic);
                ornlm_value_block(A->fima, i, j, k, f, a1, a2, 1.0, d, off, n,
                                  A->classic ? hb : 0.0, A->classic);
            }
        }
    }
}

/* One worker: its block slices in ascending order. */
static void *
ornlm_worker(void *p)
{
    const ornlm_arg *A = (const ornlm_arg *)p;
    const int nc = (2 * A->v + 1) * (2 * A->v + 1) * (2 * A->v + 1);
    ornlm_scratch S;
    int k;

    S.a1 = SAFE_MALLOC(double, A->Ndims);
    S.a2 = SAFE_MALLOC(double, A->Ndims);
    S.cni = SAFE_MALLOC(int, nc);
    S.cnj = SAFE_MALLOC(int, nc);
    S.cnk = SAFE_MALLOC(int, nc);
    S.cd = SAFE_MALLOC(float, nc);

    for (k = A->k0; k < A->kend; k += A->kstep)
        ornlm_process_slice(A, k, &S);

    free(S.a1);
    free(S.a2);
    free(S.cni);
    free(S.cnj);
    free(S.cnk);
    free(S.cd);
    return NULL;
}

/**
 * \brief Local 3x3x3 mean and variance that preselect the candidates.
 *
 * The mean mirrors the image at the border; the variance uses the neighbours
 * inside the volume only.  The classic variance also leaves out the
 * neighbours in the first slice, an old slip that its results depend on.
 *
 * \param ima       (in)  image volume
 * \param means     (out) local mean
 * \param variances (out) local variance
 * \param dims      (in)  volume dimensions {cols, rows, slices}
 * \param classic   (in)  non-zero for the classic estimator
 */
static void
ornlm_local_stats(const float *ima, float *means, float *variances,
                  const int *dims, int classic)
{
    const int sxy = dims[0] * dims[1];
    const int nk0 = classic ? 1 : 0;
    int i, j, k, ii, jj, kk, ni, nj, nk, indice;
    float mean, var, m, df;

    for (k = 0; k < dims[2]; k++)
    {
        for (i = 0; i < dims[1]; i++)
        {
            for (j = 0; j < dims[0]; j++)
            {
                mean = 0;
                indice = 0;
                for (ii = -1; ii <= 1; ii++)
                {
                    for (jj = -1; jj <= 1; jj++)
                    {
                        for (kk = -1; kk <= 1; kk++)
                        {
                            ni = ornlm_mirror(i + ii, dims[1]);
                            nj = ornlm_mirror(j + jj, dims[0]);
                            nk = ornlm_mirror(k + kk, dims[2]);

                            mean += ima[nk * sxy + (ni * dims[0]) + nj];
                            indice++;
                        }
                    }
                }
                means[k * sxy + (i * dims[0]) + j] = mean / (float)indice;
            }
        }
    }

    for (k = 0; k < dims[2]; k++)
    {
        for (i = 0; i < dims[1]; i++)
        {
            for (j = 0; j < dims[0]; j++)
            {
                m = means[k * sxy + (i * dims[0]) + j];
                var = 0;
                indice = 0;
                for (ii = -1; ii <= 1; ii++)
                {
                    for (jj = -1; jj <= 1; jj++)
                    {
                        for (kk = -1; kk <= 1; kk++)
                        {
                            ni = i + ii;
                            nj = j + jj;
                            nk = k + kk;
                            if (ni >= 0 && nj >= 0 && nk >= nk0 &&
                                ni < dims[1] && nj < dims[0] && nk < dims[2])
                            {
                                df = ima[nk * sxy + (ni * dims[0]) + nj] - m;
                                var += df * df;
                                indice++;
                            }
                        }
                    }
                }
                variances[k * sxy + (i * dims[0]) + j] =
                    (indice > 1) ? var / (float)(indice - 1) : 0.0f;
            }
        }
    }
}

/* Run the workers of one pass and count, per slice, the block slices that
   write to it.  Workers of one pass never write the same voxel. */
static void
ornlm_run_pass(ornlm_arg *args, int n, int f, int nslices, int *zcount)
{
    int t, k, z;

    if (n < 1)
        return;

    for (t = 0; t < n; t++)
    {
        for (k = args[t].k0; k < args[t].kend; k += args[t].kstep)
        {
            for (z = k - f; z <= k + f; z++)
            {
                if (z >= 0 && z < nslices)
                    zcount[z]++;
            }
        }
    }
    cat_parallel_run(n, ornlm_worker, args, sizeof(ornlm_arg));
}

/**
 * \brief Set the options of CAT_Ornlm() to their defaults.
 *
 * The estimator of CAT12 with its Rician correction for sigma = h, h and
 * sigma as fractions of the image maximum, NaN voxels left as they come out.
 *
 * \param opt (out) options to initialise
 */
void CAT_OrnlmOptionsInit(CAT_OrnlmOptions *opt)
{
    if (!opt)
        return;

    opt->classic = 0;
    opt->normalize = 1;
    opt->sigma = -1.0f;
    opt->sigma_map = NULL;
    opt->replace_nan = 0;
    opt->nan_value = 0.0f;
    opt->nthreads = 0;
}

/**
 * \brief Optimized blockwise non-local means filter with Rician correction.
 *
 * Every second voxel carries a block of (2f+1)^3 voxels.  A block is replaced
 * by the weighted mean of the similar blocks within v voxels, the weights
 * falling off with the patch distance as exp(-d / h^2), and a voxel gets the
 * mean of the estimates of the blocks that contain it.
 *
 * The weights are taken relative to the best patch, so the filter keeps
 * working at an h far below the patch distances -- which also means that it
 * never becomes the identity: a block with a similar patch is always averaged
 * with at least that patch.  The Rician bias is removed with the noise SD
 * sigma, see CAT_OrnlmOptions.  The result does not depend on the number of
 * threads.
 *
 * With CAT_OrnlmOptions::classic the estimator is the one this function
 * replaced; ornlm() calls it and returns what it always did.
 *
 * \param ima     (in/out) image volume, filtered in place
 * \param dims    (in)     volume dimensions {cols, rows, slices}; one slice
 *                         is filtered as an image
 * \param v       (in)     radius of the search volume in voxels (3)
 * \param f       (in)     radius of the patch in voxels (1)
 * \param h       (in)     smoothing parameter; <= 0 returns the input
 * \param options (in)     options, NULL for the defaults of
 *                         CAT_OrnlmOptionsInit()
 * \return 0 on success, 1 for invalid arguments
 */
int CAT_Ornlm(float *ima, const int *dims, int v, int f, float h,
              const CAT_OrnlmOptions *options)
{
    CAT_OrnlmOptions opt;
    ornlm_arg *args, proto;
    float *means, *variances, *fima;
    int *off, *zcount;
    double max_val = 0.0;
    float sigma, scale = 0.0f;
    int vol, sxy, i, j, k, ii, jj, kk, cnt, nargs, pass;

    if (!ima || !dims || v < 0 || f < 0 ||
        dims[0] < 1 || dims[1] < 1 || dims[2] < 1)
        return 1;

    if (options)
        opt = *options;
    else
        CAT_OrnlmOptionsInit(&opt);

    vol = dims[0] * dims[1] * dims[2];
    sxy = dims[0] * dims[1];

    /* no filtering without a smoothing parameter */
    if (!(h > 0))
    {
        if (opt.replace_nan)
        {
            for (i = 0; i < vol; i++)
            {
                if (isnan(ima[i]))
                    ima[i] = opt.nan_value;
            }
        }
        return 0;
    }

    /* scale the image to a maximum of 1, so that h and sigma do not depend on
       the intensity scale; get_max() skips NaN and Inf */
    if (opt.normalize)
        max_val = get_max(ima, vol, 0, DT_FLOAT32);
    if (max_val > 0.0)
    {
        scale = (float)max_val;
        for (i = 0; i < vol; i++)
            ima[i] /= scale;
    }

    memset(&proto, 0, sizeof(proto));
    proto.Ndims = (2 * f + 1) * (2 * f + 1) * (2 * f + 1);

    /* offsets of the patch voxels (order z, x, y) */
    off = SAFE_MALLOC(int, proto.Ndims);
    cnt = 0;
    for (kk = -f; kk <= f; kk++)
    {
        for (ii = -f; ii <= f; ii++)
        {
            for (jj = -f; jj <= f; jj++)
                off[cnt++] = kk * sxy + ii * dims[0] + jj;
        }
    }

    means = SAFE_MALLOC(float, vol);
    variances = SAFE_MALLOC(float, vol);
    fima = SAFE_CALLOC(float, vol);
    zcount = SAFE_CALLOC(int, dims[2]);

    ornlm_local_stats(ima, means, variances, dims, opt.classic);

    /* the Rician term 2 sigma^2; with a map it is taken per block */
    sigma = (opt.sigma < 0.0f) ? h : opt.sigma;
    proto.ima = ima;
    proto.means = means;
    proto.variances = variances;
    proto.sig = opt.sigma_map;
    proto.fima = fima;
    proto.dims = dims;
    proto.off = off;
    proto.v = v;
    proto.f = f;
    proto.classic = opt.classic;
    proto.h = h;
    proto.inv_h2 = 1.0f / (h * h);
    proto.hh = opt.classic ? (double)(2.0f * sigma * sigma)
                           : 2.0 * (double)sigma * (double)sigma;

    if (opt.classic)
    {
        /* The volume is cut into slabs along z, each with its own grid of
           block slices.  A block writes f slices beyond its slab, so
           neighbouring slabs share slices, and float sums depend on the order
           of their contributions.  Slabs of the same parity do not touch as
           long as each is at least 2 f slices thick: the even ones run first
           and the odd ones second, which keeps the result reproducible.
           (The slabs used to be at least two slices thick whatever f was,
           so with f >= 2 and fewer than 32 f slices two threads wrote the
           same voxels.) */
        const int min_thick = 2 * (f > 1 ? f : 1);
        int nslabs = dims[2] / min_thick < ORNLM_CLASSIC_SLABS ? dims[2] / min_thick
                                                               : ORNLM_CLASSIC_SLABS;

        if (nslabs < 1)
            nslabs = 1;
        args = SAFE_CALLOC(ornlm_arg, nslabs);
        for (pass = 0; pass < 2; pass++)
        {
            nargs = 0;
            for (i = pass; i < nslabs; i += 2)
            {
                args[nargs] = proto;
                args[nargs].k0 = (i * dims[2]) / nslabs;
                args[nargs].kstep = 2;
                args[nargs].kend = ((i + 1) * dims[2]) / nslabs;
                nargs++;
            }
            ornlm_run_pass(args, nargs, f, dims[2], zcount);
        }
    }
    else
    {
        /* Block slices are 2 apart and write f slices to either side, so
           those of one phase (index modulo f + 1) are disjoint.  The phases
           run one after the other: every voxel receives its contributions
           in a fixed order, whatever the number of threads. */
        const int nphase = f + 1;
        int nthreads = (opt.nthreads > 0) ? opt.nthreads : ORNLM_NTHREADS;

        if (nthreads > ORNLM_MAX_NTHREADS)
            nthreads = ORNLM_MAX_NTHREADS;
        args = SAFE_CALLOC(ornlm_arg, nthreads);
        for (pass = 0; pass < nphase; pass++)
        {
            nargs = 0;
            for (i = 0; i < nthreads; i++)
            {
                k = 2 * (pass + nphase * i);
                if (k >= dims[2])
                    break;
                args[nargs] = proto;
                args[nargs].k0 = k;
                args[nargs].kstep = 2 * nphase * nthreads;
                args[nargs].kend = dims[2];
                nargs++;
            }
            ornlm_run_pass(args, nargs, f, dims[2], zcount);
        }
    }

    /* aggregation: the mean of the block estimates of every voxel */
    for (k = 0; k < dims[2]; k++)
    {
        for (i = 0; i < dims[1]; i++)
        {
            const int cki = zcount[k] * ornlm_nblocks(i, f, dims[1]);

            for (j = 0; j < dims[0]; j++)
            {
                const int c = cki * ornlm_nblocks(j, f, dims[0]);
                const int id = k * sxy + (i * dims[0]) + j;
                float val = (c == 0) ? ima[id] : fima[id] / (float)c;

                if (scale > 0.0f)
                    val *= scale;
                if (opt.replace_nan && isnan(ima[id]))
                    val = opt.nan_value;
                ima[id] = val;
            }
        }
    }

    free(args);
    free(zcount);
    free(off);
    free(means);
    free(variances);
    free(fima);
    return 0;
}

/**
 * \brief Classic optimized blockwise non-local means filter for 3D images.
 *
 * The estimator from before CAT_Ornlm(), kept for the callers that were tuned
 * with it (projection_based_thickness(), CAT_VolAmap): absolute float weights
 * exp(-d / h^2), which underflow to 0 and filter almost nothing at an h far
 * below the patch distances, and the estimate sqrt(max(0, m2 - 2 sigma^2)),
 * which sets low intensities and NaN to 0 and loses the sign.  The image is
 * scaled to a maximum of 1 for filtering.  The result is the same bit for bit
 * as before the estimator was reworked.
 *
 * \param ima   (in/out) input image volume, filtered in-place
 * \param v     (in)  search window half-size
 * \param f     (in)  patch window half-size
 * \param h     (in)  filtering parameter, as a fraction of the image maximum
 * \param sigma (in)  noise standard deviation for Rician correction, in the
 *                    same units
 * \param dims  (in)  volume dimensions [cols, rows, slices]
 */
void ornlm(float *ima, int v, int f, float h, float sigma, const int *dims)
{
    CAT_OrnlmOptions opt;

    CAT_OrnlmOptionsInit(&opt);
    opt.classic = 1;
    opt.sigma = fabsf(sigma);
    (void)CAT_Ornlm(ima, dims, v, f, h, &opt);
}
