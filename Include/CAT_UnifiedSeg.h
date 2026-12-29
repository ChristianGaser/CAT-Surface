/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Unified segmentation with geodesic shooting: the generative model of
 * SPM's unified segmentation (Ashburner & Friston 2005; spm_preproc8.m and
 * CAT's cat_spm_preproc8.m / cat_spm_preproc_write8.m) -- a mixture of
 * Gaussians per tissue class, a smooth multiplicative bias field and tissue
 * priors that are deformed onto the image -- with the priors taken from a
 * series of shooting templates and deformed by geodesic shooting on a grid
 * of increasing resolution (CAT_GeodesicShoot.h) instead of SPM's
 * small-deformation model on a tissue probability map.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_UNIFIEDSEG_H_
#define _CAT_UNIFIEDSEG_H_

#include "CAT_GeodesicShoot.h"

/** Tissue classes of the templates: GM, WM, CSF, bone, soft tissue, air. */
#define CAT_USEG_NCLASSES 6

/** Largest number of Gaussians of one class. */
#define CAT_USEG_MAXGAUSS 8

/** Largest number of Gaussians in total. */
#define CAT_USEG_MAXK (CAT_USEG_NCLASSES * CAT_USEG_MAXGAUSS)

/** Regularisation of the affine registration (spm_affine_priors.m). */
enum
{
    CAT_USEG_AFFREG_NONE = 0, /**< no regularisation */
    CAT_USEG_AFFREG_MNI,      /**< European brains to MNI space (default) */
    CAT_USEG_AFFREG_EASTERN,  /**< East Asian brains to MNI space */
    CAT_USEG_AFFREG_SUBJ,     /**< inter-subject registration */
    CAT_USEG_AFFREG_RIGID     /**< almost rigid */
};

/** Basis functions of the bias field. */
enum
{
    CAT_USEG_BIAS_DCT = 0, /**< SPM's discrete cosine transform */
    CAT_USEG_BIAS_SPLINE   /**< cubic B-splines (default) */
};

/** What to do with the affine matrix handed to CAT_UnifiedSeg(). */
enum
{
    CAT_USEG_AFFINE_ESTIMATE = 0, /**< estimate it; a given matrix is one more start */
    CAT_USEG_AFFINE_REFINE,       /**< refine the given matrix, no other start */
    CAT_USEG_AFFINE_FIXED         /**< use the given matrix as it is */
};

/**
 * \brief Settings of CAT_UnifiedSeg().
 *
 * Initialise with CAT_UnifiedSegOptionsInit(), the source of truth for every
 * front-end.
 */
typedef struct
{
    int ngaus[CAT_USEG_NCLASSES]; /**< Gaussians per class (1 1 2 3 4 2, as SPM
                                       and CAT) */
    double samp;        /**< distance of the voxels the parameters are estimated
                             from, in mm (3) */
    int bias_model;     /**< CAT_USEG_BIAS_* (SPLINE) */
    double biasfwhm;    /**< smoothness of the bias field as a FWHM in mm (45);
                             a spline has knots 0.75 times this apart; <= 0:
                             no bias correction; below 2 samp it is refused,
                             since the lattice cannot resolve it */
    double biasreg;     /**< regularisation of the bias field (1e-3) */
    int bias_levels;    /**< the bias field is estimated coarse to fine: the
                             knots of the spline start 2^bias_levels times as
                             far apart as biasfwhm says and move together by
                             a factor of 2 at each of the next levels of the
                             shooting (at most CAT_SHOOT_NTEMPLATES - 1).
                             2 (default) suits the 45 mm of biasfwhm; at 60
                             mm it gains nothing.  0: the final spline from
                             the start.  The DCT is always estimated at once,
                             as in SPM */
    double tol;         /**< stopping criterion of the EM steps, as a
                             log-likelihood change per voxel (1e-4) */
    double wp_reg;      /**< holds the class weights near 1/6: pseudo-counts
                             of this multiple of the prior mass of a class
                             (0.5).  0 estimates them freely as SPM does,
                             a large value fixes them */
    int affreg;         /**< CAT_USEG_AFFREG_* (MNI) */
    int affine_mode;    /**< CAT_USEG_AFFINE_* (ESTIMATE) */
    int affine_weight;  /**< 1: the affine registration weights every voxel
                             by its class, 6 : 5 : 4 : 3 : 2 : 1 for GM, WM,
                             CSF, bone, soft tissue and air (CAT-SPM's
                             class-weighted affine), so that the brain decides
                             and not the head, whose layers can be matched one
                             too far out (default); 0: all voxels alike */
    int tpl_first;      /**< template of the coarsest level of the shooting:
                             the levels below this index use this template
                             instead of their own (0: every level its own).
                             Template 0 of a shooting series is very smooth */
    int tpl_affine;     /**< template the affine registration uses, counted
                             after tpl_first has been applied (1: template 0
                             is so smooth that bone, soft tissue and
                             background can each be matched to the layer
                             outside their own, with a brain 10-15% too
                             large) */
    int shoot_classes;  /**< classes the last level of the shooting, that of
                             the sharpest template, matches each by itself;
                             the others count as one class there, so that
                             their boundaries with each other exert no force.
                             0 (default), or 5 and more: all six, as on the
                             levels before; 2: grey and white matter against
                             everything else, which is what CAT_VolShoot()
                             matches with its two tissue maps; 3: CSF as
                             well, with the head as one class.  Merged
                             classes are not held in place: the regulariser
                             moves their boundaries back towards the smooth
                             continuation of what is still matched.  With 2
                             an image with its skull loses outer CSF to bone
                             and air (3-6% of the intracranial volume); a
                             skull-stripped one does not */
    double noise;       /**< > 0: Gaussian noise is added to the image the
                             affine registration and the parameters are
                             estimated from until its noise SD reaches this
                             fraction of the intensity range (1st to 99th
                             percentile); an image that is already noisier is
                             left alone.  The final segmentation is always
                             computed from the image without it (the filtered
                             one with sanlm).  0: off (default) */
    unsigned int noise_seed; /**< seed of the added noise (1) */
    double est_noise;   /**< > 0: noise with an SD of this share of the
                             brightest brain tissue (white matter in T1) is
                             added to the samples the parameters are estimated
                             from, as CAT-SPM does with 0.04: Rician, or
                             Gaussian if the image holds values below zero.
                             All of it is added whatever noise the image has.
                             It keeps the Gaussian of white matter from
                             getting too narrow; the segmentation is computed
                             from the image without it.  0: off.  < 0
                             (default): 0.04 where the parameters are
                             estimated from the filtered image (ornlm with
                             est_filtered, and the filter did filter), none
                             otherwise */
    double box;         /**< >= 0: the parameters are estimated from the
                             voxels inside the box of the templates under the
                             affine registration, widened by this many mm, so
                             that neck, face and background outside it do not
                             shape the mixture (CAT-SPM uses 0); < 0: from the
                             whole image above the bottom of the templates */
    int ornlm;          /**< 1: the segmentation is computed from the image
                             denoised by the ORNLM filter whose strength
                             follows the noise (CAT_OrnlmAdaptive() with its
                             defaults, as the CAT-SPM segmentation of CAT12
                             runs it); the default.  With est_filtered the
                             affine registration and the parameters use the
                             filtered image as well.  sanlm takes its place
                             when both are set.  Where the filter
                             finds no noise to estimate the image is left as
                             it is.  Not for unmasked R1 or MP2RAGE images,
                             whose background it takes for tissue */
    double ornlm_strength; /**< strength of that filter (0.5) */
    int skullstripped;  /**< a skull-stripped image is segmented with the
                             brain classes alone where it holds data, and
                             with none of them outside the brain -- the
                             voxels without data that the border of the
                             volume reaches through voxels without data;
                             voxels without data that the brain encloses, or
                             that a mask took out, keep their prior.  -1
                             (default): decided from the image -- stripped if
                             fewer than half of the voxels where the
                             templates under the affine registration have
                             bone or soft tissue (inside the template
                             volume) hold data; 0: never, 1: always */
    int est_filtered;   /**< 1 (default): with ornlm, the affine registration
                             and the parameters use the filtered image too,
                             with est_noise on top, as CAT-SPM does; 0: the
                             image as it came.  Without that noise the
                             filtered image is the worse choice */
    int sanlm;          /**< 1: the segmentation is computed from the image
                             denoised with the SANLM filter; the parameters
                             are still estimated from the image as it came,
                             whose noise gives the Gaussians their width (0) */
    double sanlm_strength; /**< strength of the SANLM filter (1) */
    int sanlm_rician;   /**< 1: Rician noise model of the SANLM filter (0) */
    double mrf;         /**< strength of the Markov random field cleanup of the
                             class maps, as SPM's (0: off) */
    int cleanup;        /**< SPM's cleanup of the brain classes (clean_gwc of
                             spm_preproc_write8.m), after the MRF: grey and
                             white matter, then CSF, that cannot be reached
                             from white matter by conditional dilation are
                             removed.  The partial volume model follows it: a
                             voxel its mask of grey and white matter does not
                             reach holds neither in the label map and the
                             fractions, so that dura and vessels in the CSF
                             are not read as mixtures with grey matter.
                             0: off (and no such limit), 1: light, 2:
                             thorough, 3 (default): light, followed by the
                             brain-specific cleanup of the CAT-SPM
                             segmentation (cleanup_brain), which moves thin
                             structures between the classes instead of
                             discarding them: meninges and vessels to CSF,
                             brain apart from the main body to bone, thin
                             bone inside the brain to CSF.  The steps are
                             counted in mm, not voxels */
    int pve;            /**< 1: estimate partial volumes of CSF, GM and WM for
                             the label map (default); 0: the label is the
                             posterior mean CSF + 2 GM + 3 WM */
    double pve_gm_tol;  /**< the intensity of pure grey matter of the partial
                             volume model is held against an estimate from
                             where grey matter lies: the voxels of the brain
                             that the deformed templates call grey matter and
                             that keep 0.75 mm, and at least a voxel, from
                             everything as dark as CSF and as bright as white
                             matter.  If the two differ by more than this
                             share of the way from pure CSF to pure white
                             matter, the model failed and the estimate
                             replaces its value (0.32).  0: this test never
                             replaces it -- pve_gm_vote still takes the middle
                             of its three estimates, so only with pve_gm_vote
                             0 as well is the estimate reported and nothing
                             else; < 0: not computed, and no vote.  Without
                             the MRF and the cleanup it costs a pass over the
                             image */
    int pve_gm_vote;    /**< 1: the intensity of pure grey matter is the middle
                             of three estimates -- that of the partial volume
                             model, the spatial one of pve_gm_tol, and one from
                             the histogram of the brain alone -- which fail in
                             different images; it needs the spatial estimate
                             (pve_gm_tol >= 0) and is the default.  0: that of
                             the model, unless pve_gm_tol replaces it */
    double pve_mrf;     /**< Markov random field inside the partial volume
                             model (mean field, 10 red-black sweeps over the
                             six neighbours, as CAT-SPM's): a case of the
                             model gains by the fractions of its tissues in
                             the neighbours.  > 0: this weight; < 0: a weight
                             that follows the noise, up to -pve_mrf -- the
                             noise SD of the pure voxels (residual to the mean
                             of their six neighbours) over the smaller of the
                             two tissue contrasts, 0 below a ratio of 0.06 and
                             full from 0.15; 0: off.  The class maps do not
                             change */
    int pve_head;       /**< 1: partial volumes of bone, soft tissue and air
                             (mixtures of soft tissue with bone and with air)
                             for the fractions; 0: their posteriors (default).
                             Nothing else depends on it: the class maps, the
                             label map and the fractions of CSF, GM and WM are
                             the same either way */
    CAT_VolShootOpts shoot; /**< the shooting: regstr, reg_scale, lowres, ...
                                 (CAT_VolShootOptionsInit(), with regstr 0.5) */
    int deform;         /**< where y, iy and jac come from.  1 (default): a
                             second registration, CAT_VolShoot() of the GM and
                             WM of the label map with deform_shoot onto the
                             deformation templates (CAT's Template_*_GS; the
                             GM and WM of the six-class series if none are
                             given) -- what CAT computes from its own
                             segmentation.  0: the registration of step 3,
                             which matches the six class posteriors and
                             compresses the cortical ribbon against white
                             matter.  The segmentation is the same either
                             way, unless resegment */
    CAT_VolShootOpts deform_shoot; /**< settings of that registration: CAT's
                                        (regstr 0.5, reg_scale 1) */
    int resegment;      /**< 1: with deform, estimate the parameters once more
                             and segment again with the priors deformed by the
                             second registration; 0 (default): the priors of
                             step 3.  Measured on seven images: no gain (label
                             RMSE against CAT's p0 0.2639 -> 0.2643), lower
                             likelihood, and CSF lost in atrophy -- that
                             registration sees GM and WM only */
    int n_threads;      /**< worker threads; <= 0: the library default */
    int verbose;        /**< 1: stages and parameters, 2: every iteration */
} CAT_UnifiedSegOpts;

/**
 * \brief Estimated parameters and a summary of the run.
 *
 * bias_coef is allocated by CAT_UnifiedSeg(); release it with
 * CAT_UnifiedSegResultFree().
 */
typedef struct
{
    double affine[16];  /**< input-to-template world mapping (SPM's Affine),
                             4x4 row-major */
    double affine_ll;   /**< objective of the affine registration: mutual
                             information of intensity and class in bits */
    int n_gauss;        /**< number of Gaussians */
    int lkp[CAT_USEG_MAXK];   /**< class (0-based) of every Gaussian */
    double mg[CAT_USEG_MAXK]; /**< mixing proportion within its class */
    double mn[CAT_USEG_MAXK]; /**< mean, of the bias-corrected intensity */
    double vr[CAT_USEG_MAXK]; /**< variance */
    double wp[CAT_USEG_NCLASSES]; /**< class weights on the priors */
    int bias_model;     /**< CAT_USEG_BIAS_* of the bias field */
    int bias_dims[3];   /**< number of basis functions per axis */
    double *bias_coef;  /**< their coefficients, x fastest; the bias field is
                             exp() of their sum (NULL without bias correction).
                             A spline has bias_dims - 3 knot spans over the
                             voxels 0 .. dims - 1 of an axis. */
    double ll;          /**< final log-likelihood per voxel used */
    int n_samples;      /**< voxels the parameters were estimated from */
    double intensity_range[2]; /**< 1st and 99th percentile of the image */
    double noise_estimated; /**< noise SD of the image as it came, as a
                                 fraction of the intensity range */
    double noise_added;     /**< SD of the noise added for the estimation,
                                 same unit (0: none) */
    double est_noise_sd;    /**< SD of the noise that est_noise added to the
                                 samples of the estimation, in intensity units
                                 (0: none) */
    double est_noise_ref;   /**< intensity of the brightest brain tissue that
                                 SD is a share of */
    int est_noise_rician;   /**< 1: that noise was Rician, 0: Gaussian */
    double ornlm_nsr;       /**< noise SD over the tissue intensity as the
                                 ORNLM filter estimated it (0: not filtered) */
    double ornlm_h;         /**< its smoothing parameter, same unit */
    double ornlm_weight;    /**< weight the filtered image got (0..1) */
    int skullstripped;      /**< the image was segmented as skull-stripped */
    double head_coverage;   /**< share of the voxels where the templates have
                                 bone or soft tissue, inside their volume,
                                 that hold data under the first affine
                                 registration, which decides that (with
                                 skullstripped 1: under the registration
                                 as a brain alone; -1: not computed) */
    int pve_done;       /**< partial volumes were estimated */
    int pve_head_done;  /**< partial volumes of the head were estimated */
    double pve_mean[3]; /**< intensity of pure CSF, GM and WM */
    double pve_sd;      /**< SD of a pure tissue in the partial volume model */
    double pve_gm_fit;  /**< intensity of pure GM as the partial volume model
                             estimated it; pve_mean[1] unless it was replaced */
    double pve_gm_spatial; /**< the same from where grey matter lies
                                (opts->pve_gm_tol); 0 without an estimate */
    double pve_gm_volume;  /**< volume in ml that estimate is taken from; it
                                needs 10 ml */
    int pve_gm_corrected;  /**< the two differed by more than opts->pve_gm_tol
                                and pve_mean[1] is the spatial estimate */
    int pve_gm_voted;      /**< opts->pve_gm_vote replaced the value of the
                                model by the middle of the three estimates
                                (before the test of pve_gm_tol) */
    double pve_gm_hist;    /**< the same from the histogram of the brain
                                (opts->pve_gm_vote); 0 without an estimate,
                                and where the vote did not run */
    double pve_mrf_weight; /**< weight of the Markov random field of the
                                partial volume model that was used (0: none) */
    double pve_mrf_nsr;    /**< noise SD of the pure voxels over the smaller
                                tissue contrast, which sets that weight (0
                                unless opts->pve_mrf is not 0) */
    double volume[CAT_USEG_NCLASSES]; /**< volume of every class in ml from
                                           the posteriors; voxels without data
                                           count with their prior */
    double pve_volume[CAT_USEG_NCLASSES]; /**< the same from the fractions
                                               (0 unless a label map or the
                                               fractions were asked for) */
    CAT_VolShootInfo shoot;  /**< summary of the shooting */
    int deform;              /**< y, iy and jac come from the second
                                  registration (opts->deform) */
    CAT_VolShootInfo deform_shoot; /**< its summary */
    double time_deform;      /**< seconds of the second registration */
    double time_total;  /**< seconds, wall clock */
    double time_filter; /**< SANLM filter */
    double time_affine; /**< affine registration */
    double time_fit;    /**< estimation and shooting */
    double time_write;  /**< final segmentation, time_deform included */
} CAT_UnifiedSegResult;

/**
 * \brief Fill a CAT_UnifiedSegOpts with the defaults.
 *
 * \param opts (out) options to initialise
 */
void CAT_UnifiedSegOptionsInit(CAT_UnifiedSegOpts *opts);

/**
 * \brief Release what CAT_UnifiedSeg() allocated inside a result.
 *
 * \param res (in/out) result; NULL is ignored
 */
void CAT_UnifiedSegResultFree(CAT_UnifiedSegResult *res);

/**
 * \brief Unified segmentation of one image with geodesic shooting.
 *
 * Classifies every voxel into the six classes of a shooting template series
 * (GM, WM, CSF, bone, soft tissue, air) with the model of SPM's unified
 * segmentation: every class is a mixture of Gaussians of the bias-corrected
 * intensity, the bias field is the exponential of smooth basis functions
 * (cubic B-splines by default, or SPM's DCT), and the prior of a class is its
 * template, deformed onto the image and scaled by a class weight.  The steps:
 *
 * 1. The image is denoised (the noise-adaptive ORNLM filter by default, or
 *    the SANLM filter, or not at all), and the image everything is estimated
 *    from is chosen: the filtered one by default (opts->est_filtered), with
 *    noise added to its samples (opts->est_noise), or the image as it came,
 *    optionally with added noise (opts->noise).
 * 2. Affine registration of that image to a template of the series
 *    (opts->tpl_affine) by maximising the mutual information of intensity
 *    and class (spm_maff8.m), from several starting points, with the voxels
 *    weighted by their class (opts->affine_weight).  A skull-stripped image
 *    is recognised here (opts->skullstripped) and registered once more as a
 *    brain alone.
 * 3. On voxels opts->samp apart, the Gaussians, the class weights and the
 *    bias field are estimated by EM and Gauss-Newton as in cat_spm_preproc8.m.
 *    They alternate with the deformation: geodesic shooting on a grid refined
 *    from opts->shoot.lowres to the template resolution, through the template
 *    series, where every Gauss-Newton step is an EM step that matches the
 *    templates to the current class posteriors (CAT_VolShootFit()).  The
 *    last level can match fewer classes each by itself
 *    (opts->shoot_classes).
 * 4. The class posteriors of every voxel from the final parameters
 *    (cat_spm_preproc_write8.m), optionally with its MRF and with a cleanup
 *    of the brain classes, a label map with partial volumes, and the
 *    fractions of all six classes.
 * 5. The deformation that y, iy and jac return (opts->deform, the default):
 *    CAT_VolShoot() of the GM and WM of the label map with CAT's setting
 *    (opts->deform_shoot) onto the GM and WM of the templates, or of the
 *    deformation templates of CAT_UnifiedSegEx().  The coupled registration
 *    of step 3 deforms the priors only: matching six classes through the
 *    likelihoods of the mixture, it builds a band of contraction along the
 *    cortex and is less regular than CAT's.  With opts->resegment the
 *    parameters are estimated once more and every voxel segmented again
 *    with the priors this deformation gives.
 *
 * Voxels that are zero or not finite carry no data: they take no part in
 * the estimation and get their prior as posterior, so defaced images can be
 * segmented; in a skull-stripped image those outside the brain get the prior
 * of bone, soft tissue and air alone.
 *
 * Voxel-to-world matrices are 4x4, row-major, NIfTI convention (0-based
 * voxels to mm).  Volumes are stored x fastest.
 *
 * \param src       (in)  image on the input grid
 * \param dims      (in)  input grid dimensions
 * \param mat       (in)  input grid voxel-to-world matrix
 * \param templates (in)  CAT_SHOOT_NTEMPLATES templates, coarse to fine, each
 *                        with CAT_USEG_NCLASSES volumes of tdims that sum to
 *                        one
 * \param tdims     (in)  template dimensions
 * \param tmat      (in)  template voxel-to-world matrix
 * \param mask      (in)  optional (NULL) mask on the input grid: voxels where
 *                        it is zero carry no data (lesions)
 * \param affine    (in)  optional (NULL) input-to-template world mapping, used
 *                        as opts->affine_mode says
 * \param opts      (in)  settings; NULL uses CAT_UnifiedSegOptionsInit()
 * \param prob      (out) optional (NULL), CAT_USEG_NCLASSES volumes of dims,
 *                        one after the other: class posteriors times 255
 * \param label     (out) optional (NULL), dims: label map, 0 background,
 *                        1 CSF, 2 GM, 3 WM, with partial volumes in between
 * \param pve       (out) optional (NULL), CAT_USEG_NCLASSES volumes of dims:
 *                        the fraction of every class times 255 -- the posterior
 *                        of the brain (head) times the partial volume estimate
 *                        of CSF, GM and WM (bone, soft tissue and air) given
 *                        that the voxel is brain (head); without opts->pve
 *                        (opts->pve_head) the posteriors of these classes
 * \param corrected (out) optional (NULL), dims: bias-corrected image
 * \param bias      (out) optional (NULL), dims: bias field (corrected / image)
 * \param y         (out) optional (NULL), tdims x 3: for every template voxel
 *                        the input voxel (0-based) it pulls from (step 5, or
 *                        the coupled registration without opts->deform)
 * \param iy        (out) optional (NULL), dims x 3: for every input voxel the
 *                        template voxel (0-based) it maps to
 * \param jac       (out) optional (NULL), tdims: Jacobian determinant of y in
 *                        voxel units; negative where the input grid is stored
 *                        mirrored against the template grid (RAS against LAS),
 *                        so take its absolute value for a volume change
 * \param res       (out) optional (NULL) parameters and summary; release with
 *                        CAT_UnifiedSegResultFree()
 * \return 0 on success, 1 on invalid input, 2 on memory failure, 3 if the
 *         estimation failed (no usable voxels, a degenerate model)
 */
int CAT_UnifiedSeg(const float *src, const int dims[3], const double mat[16],
                   const float *const templates[CAT_SHOOT_NTEMPLATES],
                   const int tdims[3], const double tmat[16],
                   const unsigned char *mask, const double affine[16],
                   const CAT_UnifiedSegOpts *opts, unsigned char *prob,
                   float *label, unsigned char *pve, float *corrected,
                   float *bias, float *y, float *iy, float *jac,
                   CAT_UnifiedSegResult *res);

/**
 * \brief CAT_UnifiedSeg() with the templates of the deformation.
 *
 * With opts->deform, y, iy and jac come from CAT_VolShoot() of the GM and WM
 * of the label map onto these templates, with opts->deform_shoot.  CAT's
 * Template_*_GS are the ones its shooting uses; the six-class series is
 * smoother and gives a deformation further from CAT's.
 *
 * \param deform_templates (in) optional (NULL): CAT_SHOOT_NTEMPLATES
 *                        templates, coarse to fine, on the grid of the
 *                        six-class series (tdims, tmat), each with GM and WM
 *                        as its first two volumes; NULL: the GM and WM of the
 *                        six-class templates
 *
 * Every other parameter is that of CAT_UnifiedSeg().
 *
 * \return as CAT_UnifiedSeg()
 */
int CAT_UnifiedSegEx(const float *src, const int dims[3], const double mat[16],
                     const float *const templates[CAT_SHOOT_NTEMPLATES],
                     const int tdims[3], const double tmat[16],
                     const float *const deform_templates[CAT_SHOOT_NTEMPLATES],
                     const unsigned char *mask, const double affine[16],
                     const CAT_UnifiedSegOpts *opts, unsigned char *prob,
                     float *label, unsigned char *pve, float *corrected,
                     float *bias, float *y, float *iy, float *jac,
                     CAT_UnifiedSegResult *res);

/**
 * \brief The affine registration of the unified segmentation alone.
 *
 * What CAT_UnifiedSegEx() does before it estimates the tissues: the
 * registration to the templates by mutual information of intensity and class,
 * the decision whether the image is skull-stripped (opts->skullstripped) and,
 * for a brain alone, the second registration.  The result is that of
 * CAT_UnifiedSegEx() with the same options.
 *
 * \param src       (in)  image on the input grid
 * \param dims      (in)  input grid dimensions
 * \param mat       (in)  input grid voxel-to-world matrix
 * \param templates (in)  CAT_SHOOT_NTEMPLATES templates of CAT_USEG_NCLASSES
 *                        volumes
 * \param tdims     (in)  template dimensions
 * \param tmat      (in)  template voxel-to-world matrix
 * \param mask      (in)  optional (NULL): zero marks voxels without data
 * \param affine    (in)  optional (NULL) input-to-template world mapping, used
 *                        as opts->affine_mode says
 * \param opts      (in)  settings; NULL uses CAT_UnifiedSegOptionsInit()
 * \param res       (out) affine, affine_ll, skullstripped, head_coverage and
 *                        the times are set, the rest is 0
 * \return as CAT_UnifiedSegEx()
 */
int CAT_UnifiedSegAffine(const float *src, const int dims[3], const double mat[16],
                         const float *const templates[CAT_SHOOT_NTEMPLATES],
                         const int tdims[3], const double tmat[16],
                         const unsigned char *mask, const double affine[16],
                         const CAT_UnifiedSegOpts *opts, CAT_UnifiedSegResult *res);

/**
 * \brief The deformation CAT computes from a segmentation.
 *
 * CAT_VolShoot() of the grey and white matter of a label map, onto the first
 * two volumes of the templates.
 *
 * \param label     (in)  label map with partial volumes: 0 background, 1 CSF,
 *                        2 GM, 3 WM
 * \param dims      (in)  its dimensions
 * \param mat       (in)  its voxel-to-world matrix
 * \param affine    (in)  registration from its world to that of the templates
 * \param templates (in)  templates whose first two volumes are GM and WM
 * \param tdims     (in)  their dimensions
 * \param tmat      (in)  their voxel-to-world matrix
 * \param opts      (in)  settings of the shooting
 * \param y         (out) optional (NULL), tdims x 3: as CAT_VolShoot()
 * \param iy        (out) optional (NULL), dims x 3: its inverse
 * \param jac       (out) optional (NULL), tdims: Jacobian determinants
 * \param info      (out) optional (NULL): what the shooting did
 * \return as CAT_VolShoot(); 2 if memory ran out
 */
int CAT_UnifiedSegDeform(const float *label, const int dims[3], const double mat[16],
                         const double affine[16],
                         const float *const templates[CAT_SHOOT_NTEMPLATES], const int tdims[3],
                         const double tmat[16], const CAT_VolShootOpts *opts, float *y, float *iy,
                         float *jac, CAT_VolShootInfo *info);

/** Settings of CAT_UnifiedSegBias(): the default smoothness of the field, and
    the distance in mm of the voxels it is estimated from, below which a field
    cannot be smooth. */
#define CAT_USEG_LABEL_FWHM 30.0
#define CAT_USEG_LABEL_SAMP 1.5

/**
 * \brief The bias field of an image whose tissues are known.
 *
 * The bias field of CAT_UnifiedSeg() -- the same splines, prior and steps from
 * coarse to fine -- without its mixture model: a label map, such as that of
 * CAT_BrainNetSegment(), says where white matter is, and the field makes its
 * intensity uniform.  Voxels far from the rest (vessels, a wrong label) lose
 * their weight.  Since nothing has to be told apart by its intensity, the
 * field may vary faster than that of the unified segmentation.
 *
 * \param src       (in)  image, x fastest; voxels that are not finite or not
 *                        above 0 take no part
 * \param label     (in)  its label map with partial volumes: 0 background, 1
 *                        CSF, 2 GM, 3 WM
 * \param dims      (in)  dimensions of both
 * \param vx        (in)  voxel size in mm
 * \param biasfwhm  (in)  smoothness of the field as a FWHM in mm, at least
 *                        CAT_USEG_LABEL_SAMP; CAT_USEG_LABEL_FWHM is what the
 *                        labels of T1Prep's networks were tested with
 * \param n_threads (in)  worker threads; <= 0: the library default.  The
 *                        result does not depend on it
 * \param corrected (out) optional (NULL): the corrected image, 0 where src is
 *                        not finite; white matter keeps its median.  May be
 *                        src
 * \param bias      (out) optional (NULL): the field, corrected / src
 * \return 0 on success, 1 for invalid arguments, 2 if memory ran out, 3 if
 *         the label map holds less than 1 ml of pure white matter: corrected
 *         is src then, and bias 1
 */
int CAT_UnifiedSegBias(const float *src, const float *label, const int dims[3],
                       const double vx[3], double biasfwhm, int n_threads, float *corrected,
                       float *bias);

/**
 * \brief Write the parameters of a segmentation as JSON.
 *
 * The file holds what SPM stores in its *_seg8.mat -- the affine matrix, the
 * Gaussians, the class weights and the bias field coefficients -- together
 * with the settings and the summary of the run.
 *
 * \param file  (in) output file
 * \param res   (in) result of CAT_UnifiedSeg()
 * \param opts  (in) the settings it ran with; NULL: the defaults
 * \param image (in) optional (NULL) name of the segmented image
 * \param tpl   (in) optional (NULL) name of the first template
 * \return 0 on success, 1 if the file cannot be written
 */
int CAT_UnifiedSegWriteJson(const char *file, const CAT_UnifiedSegResult *res,
                            const CAT_UnifiedSegOpts *opts, const char *image,
                            const char *tpl);

#endif
