/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Geodesic shooting of tissue maps onto a series of shooting templates: a C
 * port of CAT12/CAT26's optimised shooting (run_Shooting and regsetup in
 * cat_main_registration.m, Christian Gaser and Robert Dahnke), built on SPM's
 * shooting primitives (3rdparty/spm_shoot, John Ashburner).
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_GEODESICSHOOT_H_
#define _CAT_GEODESICSHOOT_H_

/** Number of templates of a shooting series (Template_0 .. Template_4). */
#define CAT_SHOOT_NTEMPLATES 5

/** Halvings of a Gauss-Newton step before CAT_VolShootOpts::step_control
 *  undoes it: the shortest step tried is 1/16 of the full one. */
#define CAT_SHOOT_MAX_HALVINGS 4

/** Largest number of tissue classes that can be registered (GM, WM, CSF). */
#define CAT_SHOOT_MAXCLASSES 3

/**
 * FWHM in mm by which the template of a level is derived from the final one
 * when only that is given: CAT's MNI152NLin2009cAsym series is close to it
 * (Template_k_GS ~ Template_4_GS smoothed by these, R^2 0.96-0.999).
 */
#define CAT_SHOOT_LEVEL_FWHM {6.5, 3.0, 1.5, 1.0, 0.0}

/**
 * \brief Settings of CAT_VolShoot().
 *
 * Initialise with CAT_VolShootOptionsInit().  The defaults are the setting
 * with the best label accuracy on Mindboggle-101 (T1Prep's evaluation):
 * regstr 1 and half of CAT's regularisation.  CAT12/CAT26 itself runs
 * regstr 0.5 and reg_scale 1 (cat_defaults.m: extopts.regstr = 0.5;
 * cat_main_registration.m: nits = 64, ll1th = 0.001).
 */
typedef struct
{
    double regstr;   /**< 1 (default): CAT's optimised shooting, 2.5 mm to the
                          template resolution in five levels, every scheduled
                          iteration run; values in (0, 1) switch to the next
                          level early (CAT's default 0.5 after about three
                          iterations per level); 4: SPM's default schedule,
                          every level at the template resolution */
    int nits;        /**< maximum number of Gauss-Newton iterations (64) */
    double ll1th;    /**< base of the level-switch threshold (0.001) */
    double lowres;   /**< coarsest registration resolution in mm (2.5), above 0;
                          not used with regstr 4 */
    double reg_scale; /**< factor on CAT's regularisation (0.5; CAT: 1);
                           smaller values allow more local deformation */
    int hydro;       /**< separate very large ventricles as their own class,
                          as CAT does (1) */
    int hotspot;     /**< filter local Jacobian hot spots of the velocity,
                          as CAT does (1) */
    int step_control; /**< with a data model (CAT_VolShootFit()) that has a
                           loglik(): keep a Gauss-Newton step only if it does
                           not raise the penalised log-likelihood of the image,
                           else halve it up to CAT_SHOOT_MAX_HALVINGS times
                           and, if that does not help, undo it (1); 0 takes
                           every step, as CAT does.  Tissue maps
                           (CAT_VolShoot()) and levels with merged classes
                           (CAT_VolShootModel::merge_from) always take every
                           step. */
    int n_threads;   /**< worker threads; <= 0 uses the library default */
    int verbose;     /**< 1 prints CAT's iteration log to stdout */
} CAT_VolShootOpts;

/**
 * \brief What CAT_VolShoot() did, for reports and tests.
 */
typedef struct
{
    int iterations;                          /**< Gauss-Newton iterations run */
    int level_iterations[CAT_SHOOT_NTEMPLATES]; /**< iterations per level */
    double level_res[CAT_SHOOT_NTEMPLATES];  /**< registration resolution (mm) */
    double ll_match;                         /**< final matching term per voxel */
    double ll_reg;                           /**< final regularisation term */
    int hydro_levels;                        /**< levels with the ventricle class */
    int hotspot_corrections;                 /**< iterations that filtered u */
    int step_halvings;                       /**< steps halved by step_control */
    int steps_reverted;                      /**< steps undone by step_control */
    double det_min;                          /**< smallest Jacobian determinant */
    double det_max;                          /**< largest Jacobian determinant */
} CAT_VolShootInfo;

/**
 * \brief An intensity channel matched by sum of squares (experimental).
 *
 * A label or T1 image matched to a template intensity from level \p from on,
 * next to the multinomial matching of the tissue classes or instead of it.
 * The template intensity is mapped to the subject's by a polynomial refitted
 * at every iteration.  With tissue classes, \p weight 1 gives the term the
 * summed curvature of the multinomial term at the first iteration of the
 * level; without them, \p weight multiplies the maximum-likelihood precision
 * 1/sigma^2 of the residuals at that iteration.  Voxels where the subject's
 * image is not positive (outside a skull-stripped brain) do not count, nor
 * do those of a lesion mask passed to CAT_VolShootEx().
 */
typedef struct
{
    const float *img;                       /**< subject intensity, input grid */
    const float *tpl[CAT_SHOOT_NTEMPLATES]; /**< template intensity per level on
                                                 the template grid; tpl[4] is
                                                 required, a NULL level is
                                                 tpl[4] smoothed by
                                                 CAT_SHOOT_LEVEL_FWHM */
    const float *mask;   /**< weight on the template grid (NULL: 1 everywhere) */
    double weight;       /**< see above */
    int degree;          /**< degree of the intensity mapping (1..5) */
    int from;            /**< first level (0..4) with the term */
} CAT_VolShootIntensity;

/**
 * \brief CAT_VolShoot() with an optional intensity channel (experimental).
 *
 * As CAT_VolShoot(), with two extensions for testing: \p n_cls may be 0
 * (\p cls and \p templates NULL) when \p ich is given, which registers by
 * the intensity alone; and a NULL entry of \p templates below the last is
 * the final template smoothed by CAT_SHOOT_LEVEL_FWHM.
 *
 * \param ich (in) intensity channel; NULL runs CAT_VolShoot() unchanged
 * \return as CAT_VolShoot()
 */
int CAT_VolShootEx(const float *const cls[], int n_cls, const int dims[3],
                   const double mat[16], const double affine[16],
                   const float *const templates[CAT_SHOOT_NTEMPLATES],
                   const int tdims[3], const double tmat[16], double reg_vx,
                   const float *lesion, const CAT_VolShootIntensity *ich,
                   const CAT_VolShootOpts *opts, float *y, float *iy,
                   float *jac, CAT_VolShootInfo *info);

/**
 * \brief Label template of a shooting template: 1 + GM + 2 WM.
 *
 * The partial-volume label of CAT and T1Prep (CSF 1, GM 2, WM 3) that the
 * tissue probabilities of a shooting template predict, as the template of a
 * label image registered with CAT_VolShootEx().  Where the template holds
 * neither GM nor WM -- CSF and the space around the brain alike -- it is 1.
 * No brain mask is needed: the subject's background (label 0) takes no part
 * in the matching, so the edge of its skull-strip exerts no force.  A
 * template that is 0 outside a brain mask, with the background matched,
 * was tested on Mindboggle-101 and adds nothing at a matched weight.
 *
 * \param tpl   (in)  template with GM and WM as its first two volumes
 * \param tdims (in)  template dimensions
 * \param label (out) tdims: the label template
 */
void CAT_VolShootLabelTemplate(const float *tpl, const int tdims[3], float *label);

/** Largest number of classes of a data model (CAT_VolShootModel). */
#define CAT_SHOOT_MODEL_MAXCLASSES 8

/**
 * \brief The state of the registration as a data model sees it.
 *
 * Voxel coordinates are 1-based, as SPM's: the matrices are 4x4, row-major.
 */
typedef struct
{
    int level;              /**< 0 .. CAT_SHOOT_NTEMPLATES - 1 */
    int iteration;          /**< Gauss-Newton iterations run so far */
    int start;              /**< 1: the level starts (new grid, new template) */
    int dims[3];            /**< registration grid of the level */
    double res;             /**< its resolution in mm */
    double to_input[16];    /**< registration voxel -> input voxel */
    double to_template[16]; /**< registration voxel -> template voxel */
    const float *y;         /**< 3 volumes of dims: for every registration voxel
                                 on the template side the registration voxel on
                                 the input side it pulls from */
    const float *dt;        /**< dims: Jacobian determinants of y */
    int unchanged;          /**< 1: y and dt are those of the previous call
                                 to update() or loglik() on this level, so
                                 whatever depends on them alone need not be
                                 computed again */
} CAT_VolShootLevel;

/**
 * \brief A data term evaluated by the caller: class likelihoods, not maps.
 *
 * CAT_VolShoot() registers tissue maps that are fixed.  With a model the
 * maps are the likelihoods of the template's classes, which the caller
 * re-estimates while the registration runs (the unified segmentation,
 * CAT_UnifiedSeg()).  \p update is called when a level starts and after
 * every iteration that stays on the level.  It fills \p f, n_cls volumes on
 * the registration grid on the input side: the likelihood of every class at
 * that voxel, scaled to sum to one over the classes (all equal where there
 * is no data).  \p logw receives the log of the class weights, which are
 * added to the log template before it is normalised.
 *
 * At a template voxel x the posterior of class k is then
 * q_k = w_k mu_k(x) f_k(y(x)) / sum_j w_j mu_j(x) f_j(y(x)), and the
 * Gauss-Newton step is that of the multinomial matching with q in place of
 * the pulled tissue maps: an EM step for the deformation.
 *
 * With \p merge_from the last classes are matched as one from the level
 * \p merge_level on: the prior and the posterior of that class are the sums
 * of theirs, and the derivative of its log template is the prior-weighted
 * mean of theirs.  The matching term keeps its value, but the boundaries of
 * the merged classes with each other no longer exert a force.  With GM and
 * WM as the first two classes and merge_from 2 that is what CAT_VolShoot()
 * matches: two tissue maps and their background.
 *
 * Merging on a later level does not freeze what the levels before aligned.
 * Where only merged classes meet there is no data term left, so the
 * regulariser alone acts there and the deformation relaxes towards the
 * smooth continuation of the part that is still matched (a boundary of two
 * merged classes moved back by 1.6 voxels in tests/test_volshoot.c).
 */
typedef struct
{
    int n_cls;  /**< classes, including the background: the templates hold
                     this many volumes, summing to one */
    void *ctx;  /**< handed to update() */
    /** \return 0, or non-zero to stop the registration with that code */
    int (*update)(void *ctx, const CAT_VolShootLevel *lv, float *f, double *logw);
    int merge_from;  /**< > 0: the classes from this index on are matched as
                          one class on the levels from merge_level on; 0, or
                          fewer than two classes from it on: every class by
                          itself on every level */
    int merge_level; /**< first level, 0-based, with the merged classes */
    /** Optional (NULL): the log-likelihood of the data under the priors
     *  deformed by lv->y, with the parameters of the last update() -- not
     *  re-estimated -- as an integral over the image: the sum over the voxels
     *  it is evaluated at, each times the volume in mm^3 it stands for.  It
     *  must not change what update() estimates.  Step control
     *  (CAT_VolShootOpts::step_control) needs it; a value that is not finite
     *  rejects the step it was asked for.
     *  \return 0, or non-zero to stop the registration with that code */
    int (*loglik)(void *ctx, const CAT_VolShootLevel *lv, double *ll);
} CAT_VolShootModel;

/**
 * \brief Geodesic shooting with a data model in place of tissue maps.
 *
 * The registration of CAT_VolShoot() -- the same grids, schedule and
 * safeguards, without the ventricle class -- driven by the class likelihoods
 * of \p model.  The level is left early as soon as the matching term
 * improves by less than the threshold of opts->regstr, whatever its value.
 * With opts->step_control and a model->loglik, a step that would lower the
 * penalised log-likelihood of the image is halved and finally undone (the
 * schedule goes on); without them every step is taken, as CAT does.
 *
 * \param model     (in)  the data model
 * \param dims      (in)  input grid dimensions
 * \param mat       (in)  input grid voxel-to-world matrix
 * \param affine    (in)  input-to-template world mapping; NULL: identity
 * \param templates (in)  CAT_SHOOT_NTEMPLATES templates, coarse to fine, of
 *                        model->n_cls volumes each; a NULL entry below the
 *                        last is the final one smoothed by
 *                        CAT_SHOOT_LEVEL_FWHM
 * \param tdims     (in)  template dimensions
 * \param tmat      (in)  template voxel-to-world matrix
 * \param reg_vx    (in)  voxel size of the regulariser; <= 0: the template's
 * \param opts      (in)  settings; NULL uses CAT_VolShootOptionsInit()
 * \param y         (out) as CAT_VolShoot()
 * \param iy        (out) optional (NULL), as CAT_VolShoot()
 * \param jac       (out) optional (NULL), as CAT_VolShoot()
 * \param info      (out) optional (NULL) summary of the run
 * \return 0 on success, 1 on invalid input, 2 on memory failure, or the
 *         non-zero code model->update() or model->loglik() returned
 */
int CAT_VolShootFit(const CAT_VolShootModel *model, const int dims[3],
                    const double mat[16], const double affine[16],
                    const float *const templates[CAT_SHOOT_NTEMPLATES],
                    const int tdims[3], const double tmat[16], double reg_vx,
                    const CAT_VolShootOpts *opts, float *y, float *iy,
                    float *jac, CAT_VolShootInfo *info);

/**
 * \brief Fill a CAT_VolShootOpts with the defaults (best label accuracy).
 *
 * \param opts (out) options to initialise
 */
void CAT_VolShootOptionsInit(CAT_VolShootOpts *opts);

/**
 * \brief Geodesic shooting of tissue maps onto a shooting template series.
 *
 * Reproduces CAT26's run_Shooting: the subject's tissue maps are sampled onto
 * a registration grid that is refined from opts->lowres to the template
 * resolution together with the template series, and at each level the
 * initial velocity of a geodesic is updated by Gauss-Newton iterations of the
 * multinomial matching of SPM's shooting toolbox.  CAT's safeguards -- the
 * ventricle class for very large ventricles, the filtering of Jacobian hot
 * spots and the masking of lesions -- are included.
 *
 * Voxel-to-world matrices are 4x4, row-major, and follow the NIfTI
 * convention: they map 0-based voxel indices to millimetres.  Volumes are
 * stored x fastest.
 *
 * \param cls       (in)  n_cls tissue maps on the input grid (GM, WM[, CSF]),
 *                        probabilities in [0, 1]
 * \param n_cls     (in)  number of tissue classes, 2 or 3; the templates must
 *                        hold at least as many volumes
 * \param dims      (in)  input grid dimensions
 * \param mat       (in)  input grid voxel-to-world matrix
 * \param affine    (in)  input-to-template world mapping (CAT's res.Affine);
 *                        NULL for the identity, i.e. maps already in template
 *                        space such as CAT's rp* or T1Prep's affine maps
 * \param templates (in)  CAT_SHOOT_NTEMPLATES templates, coarse to fine; each
 *                        holds n_cls volumes of tdims, one after the other
 * \param tdims     (in)  template dimensions
 * \param tmat      (in)  template voxel-to-world matrix
 * \param reg_vx    (in)  voxel size of the regulariser in mm; <= 0 uses the
 *                        template's.  CAT takes its TPM's 1.5 mm at every
 *                        template resolution, which equals the template's for
 *                        its 1.5 mm series but weakens the regularisation of a
 *                        1 mm series
 * \param lesion    (in)  optional lesion mask on the input grid (NULL: none)
 * \param opts      (in)  settings; NULL uses CAT_VolShootOptionsInit()
 * \param y         (out) tdims x 3: for every template voxel the input voxel
 *                        (0-based) it pulls from
 * \param iy        (out) optional (NULL), dims x 3: for every input voxel the
 *                        template voxel (0-based) it maps to
 * \param jac       (out) optional (NULL), tdims: Jacobian determinant of y in
 *                        voxel units
 * \param info      (out) optional (NULL) summary of the run
 * \return 0 on success, 1 on invalid input, 2 on memory failure
 */
int CAT_VolShoot(const float *const cls[], int n_cls, const int dims[3],
                 const double mat[16], const double affine[16],
                 const float *const templates[CAT_SHOOT_NTEMPLATES],
                 const int tdims[3], const double tmat[16], double reg_vx,
                 const float *lesion, const CAT_VolShootOpts *opts,
                 float *y, float *iy, float *jac, CAT_VolShootInfo *info);

/**
 * \brief Smooth a volume as spm_smooth(V, V, fwhm) does an array.
 *
 * The kernel is a Gaussian convolved with a triangle of two voxels (spm_smoothkern),
 * cut at six standard deviations and one voxel long up to a width of 0.19.  Outside of
 * the volume there are zeros, and voxels that are not finite count as 0.
 *
 * \param vol  (in/out) volume, x fastest
 * \param dims (in)     {nx, ny, nz}
 * \param fwhm (in)     full width at half maximum in voxels, per axis
 */
void CAT_SpmSmooth(float *vol, const int dims[3], const double fwhm[3]);

#endif
