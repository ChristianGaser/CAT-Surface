/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Tissue segmentation of a T1-weighted image as one chain: unified
 * segmentation (CAT_UnifiedSeg), local adaptive segmentation (CAT_Las), AMAP
 * (Amap) and the partition into hemispheres (CAT_Partition), in the order
 * CAT12 runs them (cat_main1639.m).
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_SEGMENT_H_
#define _CAT_SEGMENT_H_

#include <stddef.h>

#include "CAT_UnifiedSeg.h"
#include "CAT_Vessels.h"
#include "CAT_Dura.h"
#include "CAT_ImageQA.h"
#include "CAT_Las.h"
#include "CAT_Net.h"
#include "CAT_Partition.h"

#ifdef __cplusplus
extern "C"
{
#endif

/** Largest initial label that still counts as "no grey or white matter" for
    CAT_SegmentAmapOpts::limit.  Measured on four images: 1.0, 1.05 and 1.25
    give the same result within 0.0005 of Dice. */
#define CAT_SEGMENT_NO_TISSUE 1.05

/** Smallest voxel size in mm that CAT_SegmentOpts::vox takes, apart from 0
    for the grid of the image.  A hemisphere at 0.1 mm is already 2 * 10^9
    voxels; anything below is a typing error (0.05 for 0.5 asks for 46 GB),
    and it is refused before the unified segmentation runs instead of after
    it. */
#define CAT_SEGMENT_VOX_MIN 0.1

    /**
     * \brief Options of CAT_SegmentAmap().  Initialise with
     *        CAT_SegmentAmapOptionsInit().
     */
    typedef struct
    {
        int n_iters;     /**< largest number of iterations of the estimation.
                              Its stop rule (that of CAT12) counts every
                              iteration in which the likelihood did not
                              improve by 1e-4 and ends at the third, so it
                              usually stops before the labels have settled:
                              after 7 on IXI199 */
        int sub;         /**< distance in mm of the points the local means and
                              variances of the tissues are estimated at (64,
                              as in CAT12).  A distance beyond the size of
                              the brain is one estimate for all of it.  The
                              tissue volumes depend on it: grey matter by up
                              to 47 ml between 32 mm and one estimate.  A
                              lattice point with fewer than AMAP_MIN_VOXELS
                              + 1 voxels of a tissue has no level for it and
                              takes that of the voxel before, or of the
                              tissue over the whole brain */
        double mrf;      /**< weight of the Markov random field (0: none) */
        int n_iters_icm; /**< iterations of the iterated conditional modes,
                              with mrf > 0 */
        int limit;       /**< 1: AMAP only replaces the label where the
                              initial label map holds grey or white matter
                              (a label above CAT_SEGMENT_NO_TISSUE); elsewhere
                              the initial label stays.  Inside the brain mask
                              AMAP knows intensities only, so it reads dura
                              and vessels in the CSF as grey matter.  It needs
                              an initial label map with partial volumes: with
                              hard labels it would freeze the CSF/GM boundary
                              on the CSF side.  0: AMAP's label everywhere in
                              the mask, 0 outside */
        int verbose;     /**< print the iterations and the tissue means */
    } CAT_SegmentAmapOpts;

    /**
     * \brief Called by CAT_Segment() when a step begins, in the thread that
     *        called it.
     *
     * The names, in this order: "affine registration", "denoising" (with
     * denoise), "skull-stripping" (with net), "segmentation", "deformation"
     * (with net; else it is part of the segmentation), "local normalisation",
     * "lesions", "blood vessels", "AMAP", "hemispheres" and "image quality",
     * as far as they run.  Without grid and denoise the registration is part of the
     * segmentation, too.
     *
     * \param name (in) name of the step
     * \param data (in) CAT_SegmentOpts::step_data
     * \return 0 to go on, anything else to stop here
     */
    typedef int (*CAT_SegmentStepFn)(const char *name, void *data);

    /**
     * \brief Options of CAT_Segment().  Initialise with
     *        CAT_SegmentOptionsInit().
     */
    typedef struct
    {
        CAT_UnifiedSegOpts uniseg;   /**< the unified segmentation, with
                                        T1Prep's setting: samp 2, biasfwhm
                                        45, bias_levels 2, pve_mrf -1, regstr
                                        1, and neither a filter nor noise of
                                        its own */
        double grid;               /**< voxel size in mm of the working grid in
                                        template space on which the image is
                                        segmented (0.5, as T1Prep; see
                                        CAT_SegmentGridTemplate()), at most
                                        that of the templates; 0: the grid of
                                        the image */
        const CAT_Net *net;        /**< runs T1Prep's networks, which then
                                        strip the skull and segment the brain
                                        in place of the unified segmentation;
                                        its affine registration is kept
                                        (CAT_BrainNetFitSize()), and the bias
                                        field comes from their own label map
                                        (CAT_UnifiedSegBias()).  They need
                                        CAT's templates and a grid of 0.5, and
                                        take no mask.  NULL (default): the
                                        unified segmentation */
        int denoise;               /**< 1 (default): the SANLM filter at the
                                        resolution of the image; the affine
                                        registration sees the image without
                                        it.  With 0 and grid 0 the unified
                                        segmentation runs once, as
                                        CAT_VolUnifiedSeg does */
        int dura;                  /**< 1 (default): what lies around the brain
                                        goes.  Parts of the unified
                                        segmentation that are not connected
                                        with the brain, or more likely no
                                        brain, and a rim of dura outside the
                                        CSF (CAT_DuraRim()) leave the label
                                        map, the fractions and the volumes.
                                        Strips of dura and veins at the skull
                                        labelled white matter become CSF
                                        (CAT_DuraRemove()); this needs the
                                        atlas, which tells the cerebrum from
                                        the cerebellum.  0: all of it stays */
        int noncortical_gm;        /**< 1 (default): with net, but not amap,
                                        the fractions of grey matter that is a
                                        partial volume of white matter and CSF
                                        go to these two (CAT_NoncorticalGm()).
                                        The label map stays as it is.  It
                                        needs the atlas and the guard atlas,
                                        and does nothing without; 0: they
                                        stay */
        int vessels;               /**< 1 (default): blood vessels labelled grey
                                        or white matter become CSF before AMAP
                                        and the partition (CAT_Vessels()).  It
                                        needs the vessel atlas and the atlas,
                                        and does nothing without; 0: they
                                        stay */
        int lesions;               /**< 1 (default): white matter
                                        hyperintensities are looked for
                                        (CAT_Lesions()) with AMAP, which calls
                                        them grey matter and gives it back to
                                        white matter there, and where the
                                        output wmh is asked for.  In the label
                                        map their probability is added: 3 to
                                        4.  It needs the lesion atlas, the
                                        atlas and the guard atlas, and does
                                        nothing without; 0: they are not */
        CAT_LasOptions las;        /**< the local normalisation; strength 0 is
                                        the global mapping through the tissue
                                        peaks alone */
        int amap;                  /**< 1: AMAP on the locally normalised image
                                        gives the final label map; 0 (the
                                        default): the label map of the
                                        unified segmentation is the final
                                        one */
        CAT_SegmentAmapOpts amap_opts; /**< its settings */
        CAT_PartitionOptions part; /**< the partition into hemispheres */
        double vox;                /**< voxel size in mm of the hemisphere
                                        maps, which are cropped to the
                                        hemisphere (0.5, what the surface
                                        tools work on); 0: the grid of the
                                        image; otherwise at least
                                        CAT_SEGMENT_VOX_MIN */
        double border;             /**< with vox > 0: margin in mm around the
                                        hemisphere */
        int keep_grid;             /**< 1: the result holds the maps of the
                                        working grid as well, for measures
                                        that would lose by the way to the
                                        image (0) */
        CAT_SegmentStepFn step;    /**< called at the begin of every step
                                        (NULL) */
        void *step_data;           /**< passed on to step (NULL) */
        int verbose;               /**< 1: the stages and their summaries; it
                                        is handed on to every stage */
    } CAT_SegmentOpts;

    /**
     * \brief Templates and atlases of CAT_Segment(), all in template space.
     */
    typedef struct
    {
        const float *templates[CAT_SHOOT_NTEMPLATES]; /**< six-class shooting
                                        templates, coarse to fine (see
                                        CAT_UnifiedSeg()) */
        int tdims[3];              /**< their dimensions */
        double tmat[16];           /**< their voxel-to-world matrix */
        const float *deform_templates[CAT_SHOOT_NTEMPLATES]; /**< templates of
                                        the deformation that y, iy and jac
                                        return, on the same grid (CAT's
                                        Template_*_GS; see
                                        CAT_UnifiedSegEx()); the first NULL:
                                        the GM and WM of the six-class
                                        series */
        const unsigned short *atlas; /**< atlas with FreeSurfer's aseg
                                        numbering that names the structures
                                        for the partition (T1Prep's IBSR);
                                        NULL: no hemisphere maps */
        int adims[3];              /**< its dimensions */
        double a_world2vox[16];    /**< row-major matrix from mm to its voxels
                                        (0-based) */
        const unsigned short *guard; /**< Neuromorphometrics atlas that locates
                                        the grey matter no fill may enter;
                                        NULL: none */
        int gdims[3];              /**< its dimensions */
        double g_world2vox[16];    /**< from mm to its voxels */
        const float *vessels;      /**< how often there is a blood vessel at a
                                        place, 0..1 (cat_angiogram of
                                        CAT-Templates); NULL: none */
        int vdims[3];              /**< its dimensions, at least 2 */
        double v_world2vox[16];    /**< from mm to its voxels */
        const float *wmh;          /**< how often there is a white matter
                                        hyperintensity at a place (cat_wmh of
                                        CAT-Templates); NULL: none */
        int wdims[3];              /**< its dimensions, at least 2 */
        double w_world2vox[16];    /**< from mm to its voxels */
    } CAT_SegmentPriors;

    /**
     * \brief The maps CAT_Segment() is to compute: memory of the caller, NULL
     *        for those not needed.  dims is the grid of the image, tdims that
     *        of the templates.
     */
    typedef struct
    {
        float *label;        /**< dims: the final label map, 0 background, 1
                                  CSF, 2 GM, 3 WM, partial volumes in between;
                                  in lesions, if they were looked for, plus
                                  their probability, so 3 to 4 in white
                                  matter */
        unsigned char *prob; /**< 3 volumes of dims: the fractions of GM, WM
                                  and CSF times 255 -- from the final label map
                                  with AMAP, the fractions of the unified
                                  segmentation without */
        float *denoised;     /**< dims: the image after the filter
                                  (opts->denoise) */
        float *corrected;    /**< dims: bias-corrected image: the filtered
                                  image times the bias field, on the voxels of
                                  the image; with opts->net the brain alone */
        float *las;          /**< dims: locally normalised image (background 0,
                                  CSF 1/3, GM 2/3, WM 1); 0 where the mask is
                                  zero, and with opts->dura outside the brain */
        float *wmh;          /**< dims: probability of a white matter
                                  hyperintensity, 0 outside of those found;
                                  needs opts->lesions and their atlases */
        float *y;            /**< tdims x 3: for every template voxel the image
                                  voxel (0-based) it pulls from */
        float *iy;           /**< dims x 3: for every image voxel the template
                                  voxel (0-based) it maps to */
        float *jac;          /**< tdims: Jacobian determinant of y (see
                                  CAT_UnifiedSeg()) */
    } CAT_SegmentOutputs;

    /**
     * \brief A hemisphere map of CAT_Segment().
     */
    typedef struct
    {
        float *map;      /**< the map, x fastest; allocated by CAT_Segment() */
        int dims[3];     /**< its dimensions */
        double start[3]; /**< position of its first voxel in voxels of the
                              image, counted from 0 */
        double step[3];  /**< size of its voxels in voxels of the image */
    } CAT_SegmentHemi;

    /**
     * \brief The maps of CAT_Segment() on the working grid; allocated by it
     *        with CAT_SegmentOpts::keep_grid.
     */
    typedef struct
    {
        int dims[3];           /**< dimensions of the grid; 0 without one */
        double mat[16];        /**< voxel to mm in template space, through the
                                    affine registration alone */
        double from_image[16]; /**< voxel of the image to voxel of the grid,
                                    0-based */
        float *label;          /**< the label map, as the output label */
        unsigned char *prob;   /**< the fractions, as the output prob */
        float *iy;             /**< 3 volumes: for every voxel of the grid the
                                    template voxel (0-based) it maps to, NAN
                                    where there is none */
    } CAT_SegmentGridMaps;

    /**
     * \brief What CAT_Segment() did.  Release with CAT_SegmentResultFree().
     */
    typedef struct
    {
        CAT_UnifiedSegResult uniseg; /**< parameters and summary of the unified
                                        segmentation */
        int net_done;              /**< the networks segmented the image: of
                                        uniseg only the registration, the
                                        volumes and deform_shoot are set */
        double net_brain_ml;       /**< volume of their brain mask in ml */
        double net_scale;          /**< factor along every axis that brought
                                        the brain to the size the networks
                                        know (CAT_BrainNetFitSize()) */
        CAT_DuraRimResult rim;     /**< rim of dura removed from the brain of
                                        the networks */
        double noncortical_gm_ml;  /**< volume of the voxels whose grey matter
                                        went to white matter and CSF */
        int dura_done;             /**< the strips of dura were looked for */
        CAT_DuraResult dura;       /**< what was removed */
        int vessels_done;          /**< the blood vessels were looked for */
        CAT_VesselResult vessels;  /**< what was removed */
        int las_done;              /**< the local normalisation ran */
        CAT_LasResult las;         /**< its summary */
        int lesions_done;          /**< the lesions were looked for */
        double lesions_ml;         /**< their volume */
        int amap_done;             /**< AMAP ran */
        double amap_mean[3];       /**< AMAP's intensity of pure CSF, GM and WM
                                        in the locally normalised image */
        double amap_changed_ml;    /**< volume whose rounded label AMAP
                                        changed */
        double amap_limited_ml;    /**< volume AMAP called grey or white
                                        matter that amap_opts.limit left as
                                        it was */
        double volume[3];          /**< CSF, GM and WM in ml: from the final
                                        label map with AMAP, the fractions of
                                        the unified segmentation without (its
                                        label map is a posterior mean, which
                                        reads a voxel that is CSF or WM as
                                        GM) */
        CAT_SegmentGridMaps grid;  /**< the working grid, with its maps if
                                        opts->keep_grid is set */
        int part_done;             /**< the hemisphere maps were made */
        CAT_PartitionResult part;  /**< summary of the partition */
        CAT_SegmentHemi lh;        /**< left hemisphere map */
        CAT_SegmentHemi rh;        /**< right hemisphere map */
        int quality_done;          /**< the quality of the image was measured,
                                        with the output label */
        CAT_ImageQAResult quality; /**< the measures and their marks */
        double time_useg;          /**< seconds, wall clock: unified
                                        segmentation */
        double time_dura;          /**< removal of the dura */
        double time_las;           /**< local normalisation */
        double time_amap;          /**< AMAP */
        double time_part;          /**< partition and resampling */
        double time_quality;       /**< quality of the image */
        double time_total;         /**< all of it */
    } CAT_SegmentResult;

    /**
     * \brief Set the default options of CAT_SegmentAmap().
     *
     * \param opt (out) options
     */
    void CAT_SegmentAmapOptionsInit(CAT_SegmentAmapOpts *opt);

    /**
     * \brief Set the default options of CAT_Segment(): those of every stage.
     *
     * \param opt (out) options
     */
    void CAT_SegmentOptionsInit(CAT_SegmentOpts *opt);

    /**
     * \brief Release what CAT_Segment() allocated inside a result.
     *
     * \param res (in/out) result; NULL is ignored
     */
    void CAT_SegmentResultFree(CAT_SegmentResult *res);

    /**
     * \brief AMAP segmentation of a normalised image from an initial label
     *        map, as CAT12 runs it after LAS (cat_main_amap1639.m).
     *
     * Amap() estimates means and variances of CSF, GM and WM on a coarse
     * lattice (opt->sub), so that the tissue intensities may vary over the
     * image, classifies every voxel of the brain into the three tissues and
     * the two mixtures GM/CSF and WM/GM, and the fraction of a mixed voxel
     * follows from its intensity between the two tissue means.  Here:
     *
     *  - the brain is where the initial label is at least 0.5, and the
     *    initial classes are the rounded labels;
     *  - the estimation runs on the bounding box of the brain with a margin
     *    of one voxel, so the lattice follows the brain and not the field of
     *    view;
     *  - voxels of the brain without data (not finite or not above 0) take
     *    no part and keep their initial label, where CAT12 fills them with
     *    noise;
     *  - the label of a mixed voxel follows from its intensity between the
     *    two tissue means, computed in double and stored in single
     *    precision, not in the 255 steps of Pve5();
     *  - with opt->limit the result only replaces the initial label where
     *    that holds grey or white matter.
     *
     * \param src       (in)  normalised image, x fastest: CSF darker than GM
     *                        darker than WM, and one intensity per tissue
     *                        everywhere, as CAT_Las() returns it
     * \param label0    (in)  initial label map: 0 background, 1 CSF, 2 GM,
     *                        3 WM, partial volumes in between
     * \param dims      (in)  {nx, ny, nz}
     * \param voxelsize (in)  voxel size in mm
     * \param opt       (in)  options; NULL: the defaults
     * \param label     (out) label map; may be label0 itself
     * \param prob      (out) optional (NULL): 3 volumes, the fractions of GM,
     *                        WM and CSF times 255, from the label map
     * \param mean      (out) optional (NULL): intensity of pure CSF, GM and
     *                        WM as AMAP estimated them
     * \param changed_ml (out) optional (NULL): volume in ml whose rounded
     *                        label differs from that of label0
     * \param limited_ml (out) optional (NULL): volume in ml AMAP called grey
     *                        or white matter (label >= 1.5) that opt->limit
     *                        left as it was
     * \return 0 on success, 1 for invalid arguments, 2 if memory ran out
     *         (for the buffers of this function; Amap() ends the process if
     *         it cannot allocate its lattice), 3 if a tissue has no voxels
     *         in the initial label map or the estimation failed
     */
    int CAT_SegmentAmap(const float *src, const float *label0, const int dims[3],
                        const double voxelsize[3], const CAT_SegmentAmapOpts *opt,
                        float *label, unsigned char *prob, double mean[3],
                        double *changed_ml, double *limited_ml);

    /**
     * \brief Segment a T1-weighted image: unified segmentation, local
     *        normalisation, AMAP and the partition into hemispheres.
     *
     * The stages, in the order of CAT12 (cat_main1639.m):
     *
     * 1. The unified segmentation (CAT_UnifiedSegEx()) as T1Prep runs it, in
     *    two passes: the affine registration on the image as it came
     *    (CAT_UnifiedSegAffine()), the SANLM filter at the resolution of the
     *    image (opts->denoise), and the segmentation of the filtered image on
     *    a working grid in template space (opts->grid, 0.5 mm; see
     *    CAT_SegmentGridTemplate()): bias correction, the six classes of the
     *    templates, a label map with partial volumes, cleaned up and cut to
     *    the brain (opts->dura), and the deformation.
     *    With opts->net T1Prep's networks take its place: they strip the
     *    skull of the filtered image (CAT_BrainNetStrip()) and segment the
     *    brain on the working grid (CAT_BrainNetSegment()), whose bias field
     *    comes from their own label map.  The affine
     *    registration is the same but for a zoom to the size of brain they
     *    know, and the deformation is that of the grey and white matter of
     *    the label map.
     *    A rim of dura left at the edge of the brain goes (CAT_DuraRim(),
     *    opts->dura).  With an atlas, strips of dura and veins at the skull
     *    that the label map calls white matter then become CSF, in the label
     *    map and the fractions (CAT_DuraRemove(), opts->dura).  With the networks and
     *    the guard atlas, grey matter around the ventricles and in the
     *    brainstem that is a partial volume of white matter and CSF goes to
     *    these in the fractions (CAT_NoncorticalGm(), opts->noncortical_gm).
     * 2. CAT_Las() on the bias-corrected image and that label map: tissue
     *    levels that vary over the image (opts->las; strength 0 is the
     *    global mapping).  It runs only if AMAP runs, the las output is
     *    asked for or blood vessels are looked for: with the atlas and the
     *    vessel atlas, those the label map calls grey or white matter then
     *    become CSF, in the label map, the fractions and the normalised
     *    image (CAT_Vessels(), opts->vessels).  An image LAS cannot
     *    normalise is only scaled to white matter 1 and keeps its vessels,
     *    with a warning.
     *    White matter hyperintensities (CAT_Lesions(), opts->lesions) are
     *    found before the vessels go, in the image with one scale for the
     *    whole brain.
     * 3. CAT_SegmentAmap() on the locally normalised image (opts->amap): the
     *    final label map, with the grey matter in lesions given back to white
     *    matter.  Without it the label map of stage 1 is final.
     * 4. With an atlas: the atlases are brought onto the working grid through
     *    the inverse deformation and CAT_Partition() splits the final label
     *    map into the two hemisphere maps the surface tools start from, which
     *    CAT_PartitionReslice() puts on voxels of opts->vox mm along the axes
     *    of the image.
     * 5. CAT_ImageQA() on the image as it came and the label map, if that output
     *    is asked for: the quality of the image, with marks.
     *
     * Every output lies on the grid of the image (y and jac on that of the
     * templates), whatever the working grid.  The label map and the fractions
     * come back by trilinear sampling; the hemisphere maps are resampled from
     * the working grid directly and lose nothing by it.
     *
     * With opts->grid, opts->denoise, opts->dura and opts->vessels 0 every stage runs once
     * on the grid of the image, and the result is that of the chain
     * CAT_VolUnifiedSeg, CAT_VolLas, CAT_VolPartition with the same options,
     * given the files these tools write; AMAP differs from CAT_VolAmap as CAT_SegmentAmap()
     * describes.
     *
     * Volumes are stored x fastest; matrices are 4x4, row-major, NIfTI
     * convention (0-based voxels to mm).
     *
     * \param src       (in)  image
     * \param dims      (in)  its dimensions
     * \param mat       (in)  its voxel-to-world matrix
     * \param voxelsize (in)  optional (NULL): voxel size in mm as the stages
     *                        after the first use it; NULL: the lengths of
     *                        the columns of mat
     * \param priors    (in)  templates and atlases
     * \param mask      (in)  optional (NULL) mask on the image grid: voxels
     *                        where it is zero carry no data (lesions).  They
     *                        take no part in any stage -- no sample of the
     *                        local normalisation, not classified by AMAP --
     *                        and keep the label the priors give them
     * \param opts      (in)  options; NULL: the defaults
     * \param out       (out) optional (NULL): the maps to compute
     * \param res       (out) summary, and the hemisphere maps if
     *                        priors->atlas is given and the brain has two
     *                        (part_done; a side without tissue, or with less
     *                        than the atlas has deep nuclei there, or two
     *                        that are not connected, only give a warning); release with
     *                        CAT_SegmentResultFree().  After a failure it
     *                        holds nothing that has to be freed
     * \return 0 on success, 1 for invalid arguments (those of the local
     *         normalisation and the partition are only found by their
     *         stages, after the unified segmentation has run, as is a
     *         hemisphere map of more than CAT_PART_RESAMPLE_MAX voxels at
     *         opts->vox), 2 if memory
     *         ran out (for the buffers of this function, of the unified
     *         segmentation, of CAT_SegmentAmap() and of the resampling;
     *         CAT_Las(), CAT_Partition() and Amap() end the process
     *         instead), 3 if the registration or the unified
     *         segmentation failed, 4 if the
     *         local normalisation failed (a tissue has no samples), which
     *         AMAP, the lesions and nothing else need, 5 if
     *         AMAP failed, 6 if the atlas names no left or no right side in
     *         aseg numbering, which is found before the segmentation runs, 7 if
     *         a network could not be run, 8 if the networks found no brain, 9 if
     *         opts->step asked to stop
     */
    int CAT_Segment(const float *src, const int dims[3], const double mat[16],
                    const double voxelsize[3], const CAT_SegmentPriors *priors,
                    const unsigned char *mask, const CAT_SegmentOpts *opts,
                    const CAT_SegmentOutputs *out, CAT_SegmentResult *res);

    /**
     * \brief A tissue map of the image warped to template space through the
     *        deformation of CAT_Segment(), and modulated (CAT12's wp* and
     *        mwp*).
     *
     * Every template voxel takes the trilinear value of the map at the image
     * voxel y gives it, 0 beyond a twentieth of a voxel outside the image.
     * With jac the value is multiplied by the volume of image per volume of
     * template there, |jac| |det mat| / |det tmat|, so that the sum of the
     * modulated map times the template voxel volume is the volume of the map
     * in the image (within the template's field of view).  That is how CAT12
     * modulates after shooting (pull, then the Jacobian of the deformation),
     * without its smoothing of the Jacobian and of the result by half the
     * template voxel.
     *
     * \param map   (in)  tissue map on the image grid, x fastest, as
     *                    fractions (the GM or WM of CAT_Segment()'s prob / 255)
     * \param dims  (in)  its dimensions, each at least 2
     * \param mat   (in)  its voxel-to-world matrix
     * \param y     (in)  tdims x 3: for every template voxel the image voxel
     *                    (0-based) it pulls from, as CAT_Segment() returns it
     * \param jac   (in)  optional (NULL: warped only), tdims: Jacobian
     *                    determinant of y in voxel units, as CAT_Segment()
     *                    returns it; its sign is ignored, a value that is not
     *                    finite gives 0
     * \param tdims (in)  template dimensions
     * \param tmat  (in)  template voxel-to-world matrix
     * \param out   (out) tdims: the warped map, in volume of the image per
     *                    volume of template with jac
     * \return 0 on success, 1 for invalid arguments
     */
    int CAT_SegmentWarp(const float *map, const int dims[3], const double mat[16],
                        const float *y, const float *jac, const int tdims[3],
                        const double tmat[16], float *out);

    /**
     * \brief A tissue map of the image on the template grid through the
     *        affine registration alone (CAT12's rp*_affine).
     *
     * Every template voxel takes the trilinear value of the map at the image
     * position the affine registration gives it, mat^-1 affine^-1 tmat, 0
     * beyond a twentieth of a voxel outside the image.  The map is not
     * modulated: it is the input CAT_VolShoot() takes with an identity
     * affine.
     *
     * \param map    (in)  tissue map on the image grid, x fastest
     * \param dims   (in)  its dimensions, each at least 2
     * \param mat    (in)  its voxel-to-world matrix
     * \param affine (in)  image-to-template world mapping, as
     *                     CAT_SegmentResult::uniseg.affine holds it
     * \param tdims  (in)  template dimensions
     * \param tmat   (in)  template voxel-to-world matrix
     * \param out    (out) tdims: the map on the template grid
     * \return 0 on success, 1 for invalid arguments or a singular matrix
     */
    int CAT_SegmentAffine(const float *map, const int dims[3], const double mat[16],
                          const double affine[16], const int tdims[3], const double tmat[16],
                          float *out);

    /**
     * \brief Write the summary of CAT_Segment() as JSON.
     *
     * The stages that ran with their settings, the tissue volumes of the
     * final label map, the tissue levels of the local normalisation, AMAP's
     * means and the volumes of the partition.  The parameters of the unified
     * segmentation are written by CAT_UnifiedSegWriteJson().
     *
     * \param file  (in) output file
     * \param res   (in) result of CAT_Segment()
     * \param opts  (in) the options it ran with; NULL: the defaults
     * \param image (in) optional (NULL) name of the image
     * \return 0 on success, 1 if the file cannot be written
     */
    int CAT_SegmentWriteJson(const char *file, const CAT_SegmentResult *res,
                             const CAT_SegmentOpts *opts, const char *image);

#ifdef __cplusplus
}
#endif

#endif
