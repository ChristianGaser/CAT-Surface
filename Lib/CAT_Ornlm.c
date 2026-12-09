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
 *  The classic estimator (CAT_OrnlmOptions::classic, and ornlm()) is the code
 *  from before these changes, kept as it was because its callers were tuned
 *  with it: absolute float weights exp(-d/h^2), the estimate
 *  sqrt(max(0, m2 - 2 sigma^2)) for every block, and the variance without the
 *  neighbours in the first slice.  The two estimators share nothing but the
 *  mirrored index.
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

/* ---------------------------------------------------------------------- */
/* The classic estimator                                                   */
/* ---------------------------------------------------------------------- */

/* Function which compute the weighted average for one block */
/**
 * \brief Accumulate weighted block values for ONLM filtering.
 *
 * Adds squared intensity values from a 3D neighborhood into the
 * running block accumulator, using mirrored boundary handling.
 *
 * \param ima             (in)  input image volume
 * \param x               (in)  block center x index
 * \param y               (in)  block center y index
 * \param z               (in)  block center z index
 * \param neighborhoodsize (in) half-size of block window
 * \param average         (in/out) block accumulator array
 * \param weight          (in)  weight for this block
 * \param vol_size        (in)  volume dimensions [cols, rows, slices]
 */
static void Average_block_ornlm(float *ima, int x, int y, int z, int neighborhoodsize,
                         float *average, float weight, const int *vol_size)
{
    int x_pos, y_pos, z_pos;
    int is_outside;

    int a, b, c;

    int count = 0;

    for (c = 0; c < (2 * neighborhoodsize + 1); c++)
    {
        for (b = 0; b < (2 * neighborhoodsize + 1); b++)
        {
            for (a = 0; a < (2 * neighborhoodsize + 1); a++)
            {

                is_outside = 0;
                x_pos = x + a - neighborhoodsize;
                y_pos = y + b - neighborhoodsize;
                z_pos = z + c - neighborhoodsize;

                if ((z_pos < 0) || (z_pos > vol_size[2] - 1))
                    is_outside = 1;
                if ((y_pos < 0) || (y_pos > vol_size[0] - 1))
                    is_outside = 1;
                if ((x_pos < 0) || (x_pos > vol_size[1] - 1))
                    is_outside = 1;

                if (is_outside)
                    average[count] += ima[z * (vol_size[0] * vol_size[1]) + (x * vol_size[0]) + y] * ima[z * (vol_size[0] * vol_size[1]) + (x * vol_size[0]) + y] * weight;
                else
                    average[count] += ima[z_pos * (vol_size[0] * vol_size[1]) + (x_pos * vol_size[0]) + y_pos] * ima[z_pos * (vol_size[0] * vol_size[1]) + (x_pos * vol_size[0]) + y_pos] * weight;

                count++;
            }
        }
    }
}

/* Function which computes the value assigned to each voxel */
/**
 * \brief Update voxel estimates from accumulated ONLM block weights.
 *
 * Converts accumulated block energies into denoised estimates and
 * updates the running estimate and label (count) volumes.
 *
 * \param Estimate        (in/out) running estimate accumulator
 * \param Label           (in/out) contribution counts per voxel
 * \param x               (in)  block center x index
 * \param y               (in)  block center y index
 * \param z               (in)  block center z index
 * \param neighborhoodsize (in) half-size of block window
 * \param average         (in)  block accumulator array
 * \param global_sum      (in)  sum of weights for this block
 * \param vol_size        (in)  volume dimensions [cols, rows, slices]
 * \param hh              (in)  2*sigma^2 term for Rician correction
 */
static void Value_block_ornlm(float *Estimate, unsigned short *Label, int x, int y, int z,
                       int neighborhoodsize, float *average, float global_sum,
                       const int *vol_size, float hh)
{
    int x_pos, y_pos, z_pos;
    int is_outside;
    float value = 0.0f;
    float denoised_value = 0.0f;
    unsigned short label = 0;
    int count = 0;
    int a, b, c;

    for (c = 0; c < (2 * neighborhoodsize + 1); c++)
    {
        for (b = 0; b < (2 * neighborhoodsize + 1); b++)
        {
            for (a = 0; a < (2 * neighborhoodsize + 1); a++)
            {

                is_outside = 0;
                x_pos = x + a - neighborhoodsize;
                y_pos = y + b - neighborhoodsize;
                z_pos = z + c - neighborhoodsize;

                if ((z_pos < 0) || (z_pos > vol_size[2] - 1))
                    is_outside = 1;
                if ((y_pos < 0) || (y_pos > vol_size[0] - 1))
                    is_outside = 1;
                if ((x_pos < 0) || (x_pos > vol_size[1] - 1))
                    is_outside = 1;

                if (!is_outside)
                {
                    value = Estimate[z_pos * (vol_size[0] * vol_size[1]) + (x_pos * vol_size[0]) + y_pos];
                    denoised_value = (average[count] / global_sum) - hh;
                    if (denoised_value > 0)
                        denoised_value = sqrt(denoised_value);
                    else
                        denoised_value = 0.0f;

                    value += denoised_value;
                    label = Label[(y_pos + x_pos * vol_size[0] + z_pos * vol_size[0] * vol_size[1])];
                    Estimate[z_pos * (vol_size[0] * vol_size[1]) + (x_pos * vol_size[0]) + y_pos] = value;
                    Label[(y_pos + x_pos * vol_size[0] + z_pos * vol_size[0] * vol_size[1])] = label + 1;
                }
                count++;
            }
        }
    }
}

/**
 * \brief Compute patch distance between two 3D neighborhoods.
 *
 * Computes average squared difference between two patches centered at
 * (x,y,z) and (nx,ny,nz), using mirrored boundary handling.
 *
 * \param ima (in)  input image volume
 * \param x   (in)  first patch center x
 * \param y   (in)  first patch center y
 * \param z   (in)  first patch center z
 * \param nx  (in)  second patch center x
 * \param ny  (in)  second patch center y
 * \param nz  (in)  second patch center z
 * \param f   (in)  half-size of patch window
 * \param sx  (in)  volume size in x
 * \param sy  (in)  volume size in y
 * \param sz  (in)  volume size in z
 * \return Average squared distance between patches
 */
static float distance_ornlm(float *ima, int x, int y, int z,
                     int nx, int ny, int nz, int f,
                     int sx, int sy, int sz)
{
    float d, acu, distancetotal;
    int i, j, k, ni1, nj1, ni2, nj2, nk1, nk2;

    acu = 0;
    distancetotal = 0;

    for (k = -f; k <= f; k++)
    {
        for (i = -f; i <= f; i++)
        {
            for (j = -f; j <= f; j++)
            {
                ni1 = x + i;
                nj1 = y + j;
                nk1 = z + k;
                ni2 = nx + i;
                nj2 = ny + j;
                nk2 = nz + k;

                ni1 = ornlm_mirror(ni1, sx);
                nj1 = ornlm_mirror(nj1, sy);
                nk1 = ornlm_mirror(nk1, sz);
                ni2 = ornlm_mirror(ni2, sx);
                nj2 = ornlm_mirror(nj2, sy);
                nk2 = ornlm_mirror(nk2, sz);

                float diff = ima[nk1 * (sx * sy) + (ni1 * sy) + nj1] - ima[nk2 * (sx * sy) + (ni2 * sy) + nj2];
                distancetotal += diff * diff;
                acu += 1;
            }
        }
    }

    d = distancetotal / acu;
    return d;
}

typedef struct
{
    int rows;
    int cols;
    int slices;
    float *in_image;
    float *means_image;
    float *var_image;
    float *estimate;
    unsigned short *label;
    int ini;
    int fin;
    int radioB;      /* v */
    int radioS;      /* f */
    float hh;        /* 2*h*h */
    float inv_h2;    /* 1/(h*h) */
    const int *dims; /* dims pointer for Average_block_ornlm */
} ornlm_classic_arg;

/* One slab of the classic estimator: its block slices in ascending order. */
static void *
ornlm_classic_worker(void *pArguments)
{
    ornlm_classic_arg arg = *(ornlm_classic_arg *)pArguments;

    const int cols = arg.cols;
    const int rows = arg.rows;
    const int slices = arg.slices;
    float *ima = arg.in_image;
    float *means = arg.means_image;
    float *variances = arg.var_image;
    float *Estimate = arg.estimate;
    unsigned short *Label = arg.label;
    const int ini = arg.ini;
    const int fin = arg.fin;
    const int v = arg.radioB;
    const int f = arg.radioS;
    const float hh = arg.hh;
    const float inv_h2 = arg.inv_h2;
    const int *dims = arg.dims;

    const float epsilon = 1e-5f;
    const float mu1 = 0.9f;
    const float var1 = 0.5f;

    const int Ndims = (2 * f + 1) * (2 * f + 1) * (2 * f + 1);
    float *average = SAFE_MALLOC(float, Ndims);
    if (!average)
    {
        return NULL;
    }

    int k, i, j, ii, jj, kk, ni, nj, nk, init;
    float totalweight, wmax, d, t1, t2;

    for (k = ini; k < fin; k += 2)
    {
        for (i = 0; i < rows; i += 2)
        {
            for (j = 0; j < cols; j += 2)
            {

                for (init = 0; init < Ndims; ++init)
                    average[init] = 0.0f;
                totalweight = 0.0f;

                if ((means[k * (cols * rows) + (i * cols) + j] > epsilon) &&
                    (variances[k * (cols * rows) + (i * cols) + j] > epsilon))
                {

                    wmax = 0.0f;

                    for (kk = -v; kk <= v; kk++)
                    {
                        for (ii = -v; ii <= v; ii++)
                        {
                            for (jj = -v; jj <= v; jj++)
                            {

                                if (ii == 0 && jj == 0 && kk == 0)
                                    continue;

                                ni = i + ii;
                                nj = j + jj;
                                nk = k + kk;

                                if (ni >= 0 && nj >= 0 && nk >= 0 &&
                                    ni < rows && nj < cols && nk < slices)
                                {

                                    if ((means[nk * (cols * rows) + (ni * cols) + nj] > epsilon) &&
                                        (variances[nk * (cols * rows) + (ni * cols) + nj] > epsilon))
                                    {

                                        t1 = (means[k * (cols * rows) + (i * cols) + j]) /
                                             (means[nk * (cols * rows) + (ni * cols) + nj]);
                                        t2 = (variances[k * (cols * rows) + (i * cols) + j]) /
                                             (variances[nk * (cols * rows) + (ni * cols) + nj]);

                                        if (t1 > mu1 && t1 < (1.0f / mu1) && t2 > var1 && t2 < (1.0f / var1))
                                        {

                                            d = distance_ornlm(ima, i, j, k, ni, nj, nk, f,
                                                               rows, cols, slices);

                                            /* original weight: exp(-d/(h*h)) */
                                            float w = expf(-d * inv_h2);

                                            if (w > wmax)
                                                wmax = w;

                                            Average_block_ornlm(ima, ni, nj, nk, f, average, w, dims);
                                            totalweight += w;
                                        }
                                    }
                                }
                            }
                        }
                    }

                    if (wmax == 0.0f)
                        wmax = 1.0f;

                    Average_block_ornlm(ima, i, j, k, f, average, wmax, dims);
                    totalweight += wmax;

                    if (totalweight != 0.0f)
                    {
                        Value_block_ornlm(Estimate, Label, i, j, k, f, average, totalweight, dims, hh);
                    }
                }
                else
                {
                    wmax = 1.0f;
                    Average_block_ornlm(ima, i, j, k, f, average, wmax, dims);
                    totalweight += wmax;

                    Value_block_ornlm(Estimate, Label, i, j, k, f, average, totalweight, dims, hh);
                }
            }
        }
    }

    free(average);
    return NULL;
}

/**
 * \brief The classic estimator: ornlm() as it was before CAT_Ornlm().
 *
 * This block is the former code and must stay as it is.  Its results feed
 * projection_based_thickness(), which amplifies rounding differences, and
 * they depend on the shape of every float expression: sharing the sums with
 * the estimator below changed 0.2% of the voxels by 1e-8 under GCC -O3 on
 * aarch64, where contraction to fused multiply-adds differed between the two
 * forms.  Changed are only integers: the mirrored index is held inside the
 * volume, the slabs are at least 2 f slices thick, the block counts no
 * longer wrap at 255 and the threads come from cat_parallel_run().
 *
 * \param ima       (in/out) input image volume, filtered in-place
 * \param v         (in)  search window half-size
 * \param f         (in)  patch window half-size
 * \param h         (in)  filtering parameter
 * \param sigma     (in)  noise standard deviation for Rician correction
 * \param dims      (in)  volume dimensions [cols, rows, slices]
 * \param normalize (in)  non-zero to scale the image to a maximum of 1 first
 */
static void
ornlm_classic(float *ima, int v, int f, float h, float sigma, const int *dims,
              int normalize)
{
    float *means, *variances, *Estimate, *ima_out;
    unsigned short *Label;
    float mean, var, hh;
    double max_val = 0.0;

    int vol;
    int i, j, k, ii, jj, kk, ni, nj, nk, indice;

    vol = dims[0] * dims[1] * dims[2];

    /* normalize image to 0..1 to make parameter invariant to scaling */
    if (normalize)
        max_val = get_max(ima, vol, 0, DT_FLOAT32);
    if (max_val > 0.0)
    {
        for (i = 0; i < vol; i++)
            ima[i] /= (float)max_val;
    }

    hh = 2.0f * sigma * sigma;

    ima_out = SAFE_MALLOC(float, vol);
    means = SAFE_MALLOC(float, vol);
    variances = SAFE_MALLOC(float, vol);
    Estimate = SAFE_MALLOC(float, vol);
    Label = SAFE_MALLOC(unsigned short, vol);

    for (i = 0; i < vol; i++)
    {
        Estimate[i] = 0.0f;
        Label[i] = 0;
        ima_out[i] = 0.0f;
    }

    /* local means */
    for (k = 0; k < dims[2]; k++)
    {
        for (i = 0; i < dims[1]; i++)
        {
            for (j = 0; j < dims[0]; j++)
            {
                mean = 0.0f;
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

                            mean += ima[nk * (dims[0] * dims[1]) + (ni * dims[0]) + nj];
                            indice += 1;
                        }
                    }
                }
                means[k * (dims[0] * dims[1]) + (i * dims[0]) + j] = mean / (float)indice;
            }
        }
    }

    /* local variances */
    for (k = 0; k < dims[2]; k++)
    {
        for (i = 0; i < dims[1]; i++)
        {
            for (j = 0; j < dims[0]; j++)
            {
                var = 0.0f;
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
                            if (ni >= 0 && nj >= 0 && nk > 0 && ni < dims[1] && nj < dims[0] && nk < dims[2])
                            {
                                float diff = ima[nk * (dims[0] * dims[1]) + (ni * dims[0]) + nj] -
                                             means[k * (dims[0] * dims[1]) + (i * dims[0]) + j];
                                var += diff * diff;
                                indice += 1;
                            }
                        }
                    }
                }
                if (indice > 1)
                    var /= (float)(indice - 1);
                else
                    var = 0.0f;
                variances[k * (dims[0] * dims[1]) + (i * dims[0]) + j] = var;
            }
        }
    }

    /* The volume is cut into slabs along z, each with its own grid of block
     * slices -- the grid of a slab starts at its first slice, so the number
     * of slabs is part of the result.  A block writes f slices beyond its
     * slab, so neighbouring slabs share slices, and float sums depend on the
     * order of their contributions.  Slabs of the same parity do not touch as
     * long as each is at least 2 f slices thick: the even ones run first and
     * the odd ones second, which keeps the result reproducible.  (They used
     * to be two slices thick whatever f was, so with f >= 2 and fewer than
     * 32 f slices two threads wrote the same voxels.) */
    {
        const int min_thick = 2 * (f > 1 ? f : 1);
        int Nthreads = dims[2] / min_thick < ORNLM_CLASSIC_SLABS ? dims[2] / min_thick
                                                                 : ORNLM_CLASSIC_SLABS;
        int pass, n;
        ornlm_classic_arg *ThreadArgs;

        if (Nthreads < 1)
            Nthreads = 1;

        ThreadArgs = SAFE_CALLOC(ornlm_classic_arg, Nthreads);

        for (pass = 0; pass < 2; pass++)
        {
            n = 0;
            for (i = pass; i < Nthreads; i += 2)
            {
                ThreadArgs[n].cols = dims[0];
                ThreadArgs[n].rows = dims[1];
                ThreadArgs[n].slices = dims[2];
                ThreadArgs[n].in_image = ima;
                ThreadArgs[n].means_image = means;
                ThreadArgs[n].var_image = variances;
                ThreadArgs[n].estimate = Estimate;
                ThreadArgs[n].label = Label;
                ThreadArgs[n].ini = (i * dims[2]) / Nthreads;
                ThreadArgs[n].fin = ((i + 1) * dims[2]) / Nthreads;
                ThreadArgs[n].radioB = v;
                ThreadArgs[n].radioS = f;
                ThreadArgs[n].hh = hh;
                ThreadArgs[n].inv_h2 = 1.0f / (h * h);
                ThreadArgs[n].dims = dims;
                n++;
            }
            if (n > 0)
                cat_parallel_run(n, ornlm_classic_worker, ThreadArgs, sizeof(ornlm_classic_arg));
        }

        free(ThreadArgs);
    }

    /* Aggregation of the estimators (i.e. means computation) */
    for (k = 0; k < dims[2]; k++)
    {
        for (i = 0; i < dims[1]; i++)
        {
            for (j = 0; j < dims[0]; j++)
            {
                unsigned short label = Label[k * (dims[0] * dims[1]) + (i * dims[0]) + j];

                if (label == 0)
                {
                    ima_out[k * (dims[0] * dims[1]) + (i * dims[0]) + j] =
                        ima[k * (dims[0] * dims[1]) + (i * dims[0]) + j];
                }
                else
                {
                    float estimate = Estimate[k * (dims[0] * dims[1]) + (i * dims[0]) + j];
                    estimate /= (float)label;
                    ima_out[k * (dims[0] * dims[1]) + (i * dims[0]) + j] = estimate;
                }
            }
        }
    }

    /* Return filtered image to input */
    if (max_val > 0.0)
    {
        for (i = 0; i < vol; i++)
            ima[i] = ima_out[i] * (float)max_val;
    }
    else
    {
        for (i = 0; i < vol; i++)
            ima[i] = ima_out[i];
    }

    free(means);
    free(variances);
    free(Estimate);
    free(Label);
    free(ima_out);
}

/* ---------------------------------------------------------------------- */
/* The estimator of CAT12                                                  */
/* ---------------------------------------------------------------------- */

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
    float h;                /* smoothing parameter */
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
 * Patch voxels outside the volume take the value of the patch centre.
 *
 * \param ima (in)     image volume
 * \param x   (in)     patch centre x
 * \param y   (in)     patch centre y
 * \param z   (in)     patch centre z
 * \param f   (in)     radius of the patch
 * \param a1  (in/out) weighted sum of the values per patch voxel
 * \param a2  (in/out) weighted sum of the squared values per patch voxel
 * \param w   (in)     weight of the patch
 * \param d   (in)     volume dimensions {cols, rows, slices}
 * \param off (in)     offsets of the patch voxels
 * \param n   (in)     voxels of a patch
 */
static void
ornlm_average_block(const float *ima, int x, int y, int z, int f, double *a1,
                    double *a2, double w, const int *d, const int *off, int n)
{
    int a, b, c, xp, yp, zp, cnt, ci;
    double val;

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
 * \param s1 (in) weighted sum of the values
 * \param s2 (in) weighted sum of the squared values
 * \param gs (in) sum of the weights
 * \param hh (in) 2 sigma^2
 * \return estimate of the voxel
 */
static float
ornlm_rician_value(double s1, double s2, double gs, double hh)
{
    const double m1 = s1 / gs, m2 = s2 / gs;
    double a2;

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
 */
static void
ornlm_value_block(float *E, int x, int y, int z, int f, const double *a1,
                  const double *a2, double gs, const int *d, const int *off,
                  int n, double hh)
{
    int a, b, c, xp, yp, zp, cnt, ci;

    if (ornlm_inside(x, y, z, f, d))
    {
        ci = z * d[0] * d[1] + x * d[0] + y;
        for (cnt = 0; cnt < n; cnt++)
            E[ci + off[cnt]] += ornlm_rician_value(a1[cnt], a2[cnt], gs, hh);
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
                        ornlm_rician_value(a1[cnt], a2[cnt], gs, hh);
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

                /* pass 2: the weights, relative to the best patch, where
                   they cannot underflow */
                wmax = 0.0;
                for (ci = 0; ci < nc; ci++)
                {
                    w = exp(-((double)S->cd[ci] - (double)dmin) / h2);
                    if (w > wmax)
                        wmax = w;
                    ornlm_average_block(ima, S->cni[ci], S->cnj[ci], S->cnk[ci], f,
                                        a1, a2, w, d, off, n);
                    totalweight += w;
                }
                if (wmax == 0.0)
                    wmax = 1.0;

                /* the block itself with the largest weight */
                ornlm_average_block(ima, i, j, k, f, a1, a2, wmax, d, off, n);
                totalweight += wmax;

                /* without a similar patch there is nothing to correct */
                ornlm_value_block(A->fima, i, j, k, f, a1, a2, totalweight, d, off, n,
                                  (nc > 0) ? hb : 0.0);
            }
            else
            {
                /* flat block: keep the input */
                ornlm_average_block(ima, i, j, k, f, a1, a2, 1.0, d, off, n);
                ornlm_value_block(A->fima, i, j, k, f, a1, a2, 1.0, d, off, n, 0.0);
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
 * inside the volume only.  (The classic variance also leaves out those in
 * the first slice.)
 *
 * \param ima       (in)  image volume
 * \param means     (out) local mean
 * \param variances (out) local variance
 * \param dims      (in)  volume dimensions {cols, rows, slices}
 */
static void
ornlm_local_stats(const float *ima, float *means, float *variances,
                  const int *dims)
{
    const int sxy = dims[0] * dims[1];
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
                            if (ni >= 0 && nj >= 0 && nk >= 0 &&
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

/* Run the workers of one phase and count, per slice, the block slices that
   write to it.  Workers of one phase never write the same voxel. */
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
 * The estimator of CAT12 with h as a fraction of the image maximum, no
 * Rician correction and NaN voxels left as they come out.  CAT12 corrects for
 * sigma = h when it is given no sigma (here: sigma < 0); that fits an h that
 * is the noise SD, and darkens the image for a larger one, as an h relative
 * to the maximum usually is.
 *
 * \param opt (out) options to initialise
 */
void CAT_OrnlmOptionsInit(CAT_OrnlmOptions *opt)
{
    if (!opt)
        return;

    opt->classic = 0;
    opt->normalize = 1;
    opt->sigma = 0.0f;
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
 * With f <= 1 a NaN or Inf voxel stays what it is and does not reach its
 * neighbours.  With f >= 2 it does, as in CAT12: the preselection of the
 * blocks tests their 3x3x3 mean and variance only, so a block with a
 * non-finite voxel in the outer ring of its patch comes out NaN (0 with a
 * sigma).  A sigma map has to be finite as well.
 *
 * With CAT_OrnlmOptions::classic the former code runs instead (ornlm_classic());
 * ornlm() calls it and returns what it always did.  It takes no sigma map.
 *
 * \param ima     (in/out) image volume, filtered in place
 * \param dims    (in)     volume dimensions {cols, rows, slices}; one slice
 *                         is filtered as an image
 * \param v       (in)     radius of the search volume in voxels (3)
 * \param f       (in)     radius of the patch in voxels (1)
 * \param h       (in)     smoothing parameter; <= 0 returns the input
 * \param options (in)     options, NULL for the defaults of
 *                         CAT_OrnlmOptionsInit()
 * \return 0 on success, 1 for invalid arguments (also a sigma map with
 *         classic)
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
    int vol, sxy, i, j, k, ii, jj, kk, cnt, nargs, pass, nphase, nthreads;

    if (!ima || !dims || v < 0 || f < 0 ||
        dims[0] < 1 || dims[1] < 1 || dims[2] < 1)
        return 1;

    if (options)
        opt = *options;
    else
        CAT_OrnlmOptionsInit(&opt);
    if (opt.classic && opt.sigma_map)
        return 1;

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
    sigma = (opt.sigma < 0.0f) ? h : opt.sigma;

    if (opt.classic)
    {
        /* the classic estimator turns NaN into 0, so remember where it was */
        unsigned char *was_nan = NULL;

        if (opt.replace_nan)
        {
            was_nan = SAFE_MALLOC(unsigned char, vol);
            for (i = 0; i < vol; i++)
                was_nan[i] = isnan(ima[i]) != 0;
        }
        ornlm_classic(ima, v, f, h, sigma, dims, opt.normalize);
        if (was_nan)
        {
            for (i = 0; i < vol; i++)
            {
                if (was_nan[i])
                    ima[i] = opt.nan_value;
            }
            free(was_nan);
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

    ornlm_local_stats(ima, means, variances, dims);

    /* the Rician term 2 sigma^2; with a map it is taken per block */
    proto.ima = ima;
    proto.means = means;
    proto.variances = variances;
    proto.sig = opt.sigma_map;
    proto.fima = fima;
    proto.dims = dims;
    proto.off = off;
    proto.v = v;
    proto.f = f;
    proto.h = h;
    proto.hh = 2.0 * (double)sigma * (double)sigma;

    /* Block slices are 2 apart and write f slices to either side, so those
       of one phase (index modulo f + 1) are disjoint.  The phases run one
       after the other: every voxel receives its contributions in a fixed
       order, whatever the number of threads. */
    nphase = f + 1;
    nthreads = (opt.nthreads > 0) ? opt.nthreads : ORNLM_NTHREADS;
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
 * scaled to a maximum of 1 for filtering.  For h > 0 the result is the same
 * bit for bit as before the estimator was reworked; h <= 0 or NaN returns
 * the input, where the former code filtered with h^2.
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
