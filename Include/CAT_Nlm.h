/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#ifndef _CAT_NLM_H_
#define _CAT_NLM_H_

#include <math.h>

/**
 * \brief Options of CAT_Ornlm(); set the defaults with CAT_OrnlmOptionsInit().
 */
typedef struct
{
    int classic;            /**< 1: the estimator from before the Rician rework,
                                 as ornlm() (default 0) */
    int normalize;          /**< 1: h, sigma and sigma_map are fractions of the
                                 image maximum; 0: image units (default 1) */
    float sigma;            /**< noise SD of the Rician correction; 0: none,
                                 i.e. the signed weighted mean (default);
                                 < 0: equal to h, which fits only an h that
                                 is the noise SD */
    const float *sigma_map; /**< noise SD per voxel, an array of the size of
                                 the image that replaces sigma, or NULL
                                 (default); not with classic */
    int replace_nan;        /**< 1: voxels that are NaN in the input get
                                 nan_value (default 0: NaN stays NaN, or
                                 becomes 0 with classic) */
    float nan_value;        /**< see replace_nan */
    int nthreads;           /**< threads of the estimator, <= 0 for the default
                                 of 8, at most 64; no effect on the result, and
                                 none at all with classic */
} CAT_OrnlmOptions;

/**
 * \brief Set the options of CAT_Ornlm() to their defaults.
 *
 * \param opt (out) options to initialise
 */
void CAT_OrnlmOptionsInit(CAT_OrnlmOptions *opt);

/**
 * \brief Optimized blockwise non-local means filter with Rician correction.
 *
 * The estimator of CAT12's ornlm_float.c: weights relative to the best patch
 * (no underflow at small h), the Rician estimate
 * sqrt(min(m2 - 2 sigma^2, m1^2 - sigma^2)) with a floor of 0.1 sqrt(m2) (no
 * new zeros), the signed input for a block without a similar patch, and a
 * result that does not depend on the number of threads.  A block that has a
 * similar patch is always averaged with it, so a small h does not make the
 * filter the identity.  Values below zero inside a filtered block come out
 * positive: the correction is one for magnitude data.
 *
 * With a patch radius of 0 or 1 a NaN or Inf voxel stays what it is and does
 * not reach its neighbours.  With a larger one it does, as in CAT12: blocks
 * are preselected by their 3x3x3 mean and variance, which do not see the
 * outer ring of a larger patch, and a block with a non-finite voxel there
 * comes out NaN (0 with a sigma).  A sigma map has to be finite as well.
 *
 * \param ima     (in/out) image volume, filtered in place
 * \param dims    (in)     volume dimensions {cols, rows, slices}; one slice
 *                         is filtered as an image
 * \param v       (in)     radius of the search volume in voxels (3)
 * \param f       (in)     radius of the patch in voxels (1)
 * \param h       (in)     smoothing parameter; <= 0 returns the input
 * \param options (in)     options, NULL for the defaults
 * \return 0 on success, 1 for invalid arguments (also a sigma map with
 *         classic)
 */
int CAT_Ornlm(float *ima, const int *dims, int v, int f, float h,
              const CAT_OrnlmOptions *options);

/**
 * \brief Options of CAT_OrnlmAdaptive(); set the defaults with
 *        CAT_OrnlmAdaptiveOptionsInit().
 */
typedef struct
{
    double strength;  /**< filter strength: h = 2 strength NSR, so 0.5 makes h
                           the noise SD (default); 0 only estimates */
    double noise;     /**< NSR = noise SD / intensity of the dominant tissue to
                           use instead of the estimate, e.g. that of the
                           original image if this one was filtered before;
                           <= 0 (default): estimated */
    double nsr_floor; /**< noise (NSR) the result keeps: the change, raised
                           to the power 1.05 in the units of the normalised
                           image as cat_vol_ornlm.m does, is applied with the
                           weight min(1, 2 strength (1 - nsr_floor / NSR))
                           (default 0.015) */
    double zero_step; /**< value of a voxel the filter turns into 0; <= 0
                           (default): the float spacing at the maximum.  For
                           integer data pass the scaling slope */
    double clip;      /**< the output is limited to the percentiles clip and
                           100 - clip of the input, the lower one at most 0
                           (default 0.01, as cat_vol_ornlm); 0: no limit */
    int v;            /**< radius of the search volume in voxels (default 3) */
    int f;            /**< radius of the patch in voxels (default 1) */
    int nthreads;     /**< threads, <= 0 for the default; no effect on the
                           result */
} CAT_OrnlmAdaptiveOptions;

/**
 * \brief What CAT_OrnlmAdaptive() estimated from the image and used.
 */
typedef struct
{
    double sigma;  /**< noise SD in the units of the image; NaN if it could not
                        be estimated */
    double tissue; /**< intensity of the dominant homogeneous tissue (white
                        matter in T1, T2 and PD images) */
    double nsr;    /**< noise-to-signal ratio sigma / tissue */
    double h;      /**< smoothing parameter used, 2 strength NSR, in units of
                        the normalised image */
    double blend;  /**< weight the change was applied with, 0..1 */
    int nvox;      /**< voxels the noise was estimated from (0 with a given
                        noise) */
} CAT_OrnlmNoise;

/**
 * \brief Set the options of CAT_OrnlmAdaptive() to their defaults.
 *
 * \param opt (out) options to initialise
 */
void CAT_OrnlmAdaptiveOptionsInit(CAT_OrnlmAdaptiveOptions *opt);

/**
 * \brief ORNLM filter whose strength follows the noise of the image.
 *
 * The scheme of cat_vol_ornlm.m, which CAT12 runs in front of its CAT-SPM
 * segmentation.  The image is divided by the local intensity of its
 * homogeneous tissues; the noise SD is the robust SD of the residual to the
 * 3x3x3 mean in the homogeneous dominant tissue, and NSR is its ratio to the
 * intensity of that tissue.  The normalised image is then filtered by
 * CAT_Ornlm() with h = 2 strength NSR and the Rician correction for its local
 * noise SD, and the change is applied with a weight that leaves an image with
 * as little noise as nsr_floor alone.
 *
 * Zeros and non-finite values are missing values and come back unchanged.
 * The output is limited to the 0.01 and 99.99 percentiles of the input, also
 * when the weight is 0 and nothing is filtered (clip = 0 switches that off).
 * The Rician correction is always on, so values below zero in filtered
 * tissue can come out positive (2.8% of them at strength 0.5 on a phantom
 * with Gaussian noise).
 * The estimate needs homogeneous tissue that is brighter than the background:
 * where the background is noise at the level of the tissue (MP2RAGE uniform
 * images, quantitative maps that are not masked) it measures the background.
 *
 * \param ima       (in/out) image volume, filtered in place
 * \param dims      (in)     volume dimensions {nx, ny, nz}
 * \param voxelsize (in)     voxel size in mm, NULL for 1 mm
 * \param options   (in)     options, NULL for the defaults
 * \param noise     (out)    what was estimated and used, or NULL
 * \return 0 on success, 1 for invalid arguments, 2 if the noise could not be
 *         estimated (the image is unchanged): fewer than 30 voxels of
 *         homogeneous tissue, as in an empty or constant image or a label map
 *         of integers.  A label map with partial volumes is not such a case:
 *         its white matter gives a tiny estimate, 0 is returned, nothing is
 *         filtered, and the percentile limit cuts its largest values
 */
int CAT_OrnlmAdaptive(float *ima, const int *dims, const double *voxelsize,
                      const CAT_OrnlmAdaptiveOptions *options, CAT_OrnlmNoise *noise);

/**
 * \brief Classic optimized blockwise non-local means filter for 3D images.
 *
 * CAT_Ornlm() with CAT_OrnlmOptions::classic: the estimator from before the
 * Rician rework, bit for bit for h > 0 (h <= 0 or NaN returns the input,
 * where the former code filtered with h^2), for the callers that were tuned
 * with it.  Its
 * float weights underflow at an h far below the patch distances, and its
 * estimate sqrt(max(0, m2 - 2 sigma^2)) sets low intensities and NaN to 0.
 *
 * \param ima   (in/out) input image volume, filtered in-place
 * \param v     (in)  search window half-size
 * \param f     (in)  patch window half-size
 * \param h     (in)  filtering parameter, as a fraction of the image maximum
 * \param sigma (in)  noise standard deviation for Rician correction, in the
 *                    same units
 * \param dims  (in)  volume dimensions [cols, rows, slices]
 */
void ornlm(float *ima, int v, int f, float h, float sigma, const int *dims);
/**
 * \brief Spatially adaptive non-local means filter for 3D images.
 *
 * \param ima         (in/out) input image volume
 * \param v           (in)  search window half-size
 * \param f           (in)  patch window half-size
 * \param use_rician  (in)  non-zero for Rician correction
 * \param strength    (in)  strength scaling for adaptive weights
 * \param dims        (in)  volume dimensions [x, y, z]
 */
void sanlm(float *ima, int v, int f, int use_rician, double strength,
           const int *dims);

#endif