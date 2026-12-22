/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

#ifndef _CAT_AMAP_H_
#define _CAT_AMAP_H_

#define SQRT2PI 2.506628
/* fewest voxels in a subvolume for which a class mean and variance are estimated */
#define AMAP_MIN_VOXELS 6
/* smallest variance of a class, as a fraction of its squared mean (an SD of
   1e-6 of the mean): a tissue of one intensity has none of its own */
#define AMAP_MIN_REL_VAR 1e-12

#define TH_COLOR 1
#define TH_CHANGE 0.001

#ifndef TINY
#define TINY 1e-15 
#endif

#ifndef HUGE
#define HUGE 1e15 
#endif

#ifndef NULL
#define NULL ((void *) 0)
#endif

#define CSFLABEL    1
#define GMCSFLABEL  2
#define GMLABEL     3
#define WMGMLABEL   4
#define WMLABEL     5

#ifndef SQR
#define SQR(x) ((x)*(x))
#endif

#ifndef MAX
#define MAX(A,B) ((A) > (B) ? (A) : (B))
#endif

#ifndef MIN
#define MIN(A,B) ((A) < (B) ? (A) : (B))
#endif

#ifndef ROUND
#define ROUND( x ) ((long) ((x) + ( ((x) >= 0) ? 0.5 : (-0.5) ) ))
#endif

#include <math.h>

/**
 * \brief Arguments of one thread that accumulates class statistics on the grid.
 *
 * The volume is divided into sub x sub x sub blocks; every thread takes a
 * disjoint range of grid planes and sums the intensities of each class into its
 * own block of ir, so no locking is needed.
 */
typedef struct {
    /* inputs */
    const float *src;            /**< intensity image */
    const unsigned char *label;  /**< current hard labels, one per voxel */
    int n_classes;               /**< number of classes accumulated */
    int sub;                     /**< block size of the grid in voxels */
    const int *dims;             /**< volume dimensions {nx, ny, nz} */
    const double *thresh;        /**< lower (and optional upper) intensity bound */
    /* grid geometry (precomputed) */
    int nix;                     /**< grid blocks along x */
    int niy;                     /**< grid blocks along y */
    int niz;                     /**< grid blocks along z */
    int narea;                   /**< blocks per grid plane, nix * niy */
    int nvol;                    /**< blocks in the grid, narea * niz */
    int area;                    /**< voxels per volume slice, nx * ny */
    /* shared output accumulator */
    struct ipoint *ir;           /**< per-class block sums, n_classes * nvol entries */
    /* work partition on grid-z */
    int z_ini;                   /**< first grid plane of this thread's range */
    int z_fin;                   /**< one past its last grid plane, at most niz */
} gmv_accum_args_t;

/**
 * \brief Arguments of one thread that turns the accumulated sums into statistics.
 *
 * Converts the sums in ir into the mean and variance (or median) per class and
 * block; every thread takes a disjoint range of blocks.
 */
typedef struct {
    struct point *r;             /**< per-class block statistics, n_classes * nvol */
    const struct ipoint *ir;     /**< accumulated sums from gmv_accum_args_t */
    int n_classes;               /**< number of classes */
    int nvol;                    /**< blocks in the grid */
    int use_median;              /**< non-zero to use the median instead of the mean */
    int j_ini;                   /**< first block of this thread's range */
    int j_fin;                   /**< one past its last block */
} gmv_reduce_args_t;

/**
 * \brief Adaptive maximum a posteriori (AMAP) tissue classification.
 *
 * The local means and variances of the classes are estimated on a lattice
 * and the labelled voxels reclassified, in turn; with pve the three classes
 * are then split into five.  See the definition for the details.
 *
 * \param src              (in)  intensity image.  It must be finite in every
 *                               labelled voxel and the tissues must have
 *                               positive intensities: a local class mean
 *                               that is not above 0 stands for "no level
 *                               here".
 * \param label            (in/out) on input the initial segmentation: 0 for
 *                               background, 1..n_classes for the tissues
 *                               (1 CSF, 2 GM, 3 WM), each with at least one
 *                               voxel.  On output the classification: the
 *                               same codes without pve; with pve the five
 *                               codes CSFLABEL 1, GMCSFLABEL 2, GMLABEL 3,
 *                               WMGMLABEL 4, WMLABEL 5, which Pve5() turns
 *                               into fractions.
 * \param prob             (out) class maps, 0..255: n_classes volumes without
 *                               pve, FIVE volumes (5 * nvol bytes) with pve,
 *                               whatever n_classes is.  Only voxels with a
 *                               label are written.
 * \param mean             (out) class means: n_classes values without pve,
 *                               FIVE with pve, indexed by code - 1 (CSF, GM
 *                               and WM in [0], [2] and [4]).  What it holds
 *                               on entry is not used.
 * \param n_classes        (in)  number of classes in label: 2 to 5, and 3
 *                               with pve
 * \param niters           (in)  upper limit of EM iterations, at least 1; the
 *                               loop has a stop rule of its own
 * \param sub              (in)  spacing in mm of the lattice on which the
 *                               local means and variances of the classes are
 *                               estimated; turned into voxels with the mean
 *                               voxel size, at least one
 * \param dims             (in)  array [nx, ny, nz] volume dimensions; the
 *                               volume may hold INT_MAX / 5 voxels at most
 * \param pve              (in)  1 for partial volume estimation (five codes),
 *                               0 to skip
 * \param weight_MRF       (in)  weight of the MRF prior: the beta of
 *                               MrfPrior() times this; 0 for no prior.  The
 *                               prior is also left out, with a message, if
 *                               no beta can be estimated from the labels.
 * \param voxelsize        (in)  array [dx, dy, dz] voxel dimensions in mm, > 0
 * \param niters_ICM       (in)  upper limit of ICM sweeps for the MRF prior,
 *                               which runs once, after the EM (with pve: on
 *                               the five codes)
 * \param verbose          (in)  1 to print progress, 0 for silent
 * \param use_median       (in)  1 to use the median as the local level of a
 *                               class, 0 for the mean
 * \param mrf_class_weights (in) per-class MRF weights, n_classes values (five
 *                               with pve), or NULL for uniform
 * \param use_multistep    (in)  1: a first pass on a lattice of a quarter of
 *                               the spacing, then the pass with sub; 0: the
 *                               latter only
 * \return 0 on success.  -1 for input it cannot work with: invalid arguments,
 *         a class count that is not supported, a label above it, a class
 *         without voxels, an intensity that is not finite in a labelled voxel,
 *         a class whose mean intensity is not positive, too many voxels.  -2
 *         if a class lost all its voxels during the estimation, or the
 *         partial volume estimate left none of a pure tissue (label, prob and
 *         mean are modified then and must not be used).  A message on stderr
 *         says which.
 */
int Amap(float *src, unsigned char *label, unsigned char *prob, double *mean,
         int n_classes, int niters, int sub, int *dims, int pve,
         double weight_MRF, double *voxelsize, int niters_ICM, int verbose,
         int use_median, const double *mrf_class_weights, int use_multistep);
/**
 * \brief Convert tissue classification to partial volume estimates (CSF/GM/WM).
 *
 * \param src     (in)  input intensity image
 * \param prob    (out) tissue maps: FIVE volumes (5*nvol bytes) as Amap()
 *                      with pve fills them; the first three become CSF, GM
 *                      and WM, the last two are set to 0
 * \param label   (in/out) five-class labels 0..5; replaced by the label on a
 *                      scale of 0-255.  Other values are read as background.
 * \param mean    (in)  the five class means of Amap() with pve, indexed by
 *                      label - 1: CSF in [0], GM in [2], WM in [4]
 * \param dims    (in)  array [nx, ny, nz] specifying volume dimensions
 * \return 0 on success; -1 for invalid arguments or more voxels than the
 *         int indices of the five volumes can address (INT_MAX / 5), with
 *         nothing written
 */
int Pve5(float *src, unsigned char *prob, unsigned char *label, double *mean,
         int *dims);
/**
 * \brief Compute Gaussian probability density at a given value.
 *
 * \param value  (in)  measured intensity value
 * \param mean   (in)  tissue class mean intensity
 * \param var    (in)  tissue class variance (spread)
 * \return Probability density p(value | mean, variance)
 */
double ComputeGaussianLikelihood(double value, double mean, double var);
/**
 * \brief Compute likelihood for mixed-tissue voxels via marginalized integration.
 *
 * \param value           (in)  measured intensity value
 * \param mean1           (in)  first tissue class mean
 * \param mean2           (in)  second tissue class mean
 * \param var1            (in)  first tissue class variance
 * \param var2            (in)  second tissue class variance
 * \param nof_intervals   (in)  number of integration steps (higher = more accurate, slower)
 * \return Marginalized likelihood p(value | tissue1, tissue2)
 */
double ComputeMarginalizedLikelihood(double value, double mean1, double mean2,
                                     double var1, double var2,
                                     unsigned int nof_intervals);
/**
 * \brief Estimate Markov Random Field (MRF) prior parameters from label configuration.
 *
 * beta is the reciprocal of the least-squares slope of log(n_i / n_j) on the
 * difference of the neighbour counts of two classes i and j in the same
 * 6-neighbour configuration (see the definition).
 *
 * \param label      (in)  tissue classification labels (hard assignments)
 * \param n_classes  (in)  total number of classes; beta needs 2 to 5
 * \param alpha      (out) class prevalence/frequency array (length n_classes)
 * \param beta       (out) strength parameter [1] for MRF smoothing, 0 if it
 *                         cannot be estimated; NULL to skip
 * \param init       (in)  if 1, initialize alphas to 1.0; if 0, compute from data
 * \param dims       (in)  array [nx, ny, nz] specifying volume dimensions
 * \param verbose    (in)  1 to print parameters to stdout, 0 for silent
 */
void MrfPrior(unsigned char *label, int n_classes, double *alpha, double *beta,
              int init, int *dims, int verbose);
/**
 * \brief Scale array values to sum to 1.0 (probability normalization).
 *
 * \param val  (in/out) array of values to normalize; modified in-place
 * \param n    (in)  length of array
 */
void Normalize(double *val, char n);
/**
 * \brief Find index of maximum value in array.
 *
 * \param val  (in)  array of likelihood or probability values
 * \param n    (in)  length of array
 * \return 1-indexed class label (tissue class), 1 to n
 */
unsigned char MaxArg(double *val, unsigned char n);

/**
 * \brief Statistics of one class within one grid block.
 */
struct point {
  int n;          /**< number of voxels of the class in the block, 0 if too few */
  double median;  /**< median intensity (unused unless use_median) */
  double mean;    /**< mean intensity, or the median with use_median */
  double var;     /**< sample variance of the intensities */
};

/**
 * \brief Intensity sums of one class within one grid block.
 *
 * Filled by the accumulation pass and reduced into a struct point afterwards.
 */
struct ipoint {
  int n;        /**< number of voxels accumulated */
  double s;     /**< sum of the intensities */
  double ss;    /**< sum of the squared intensities */
  double *arr;  /**< the intensities themselves, needed for the median */
};

#endif
