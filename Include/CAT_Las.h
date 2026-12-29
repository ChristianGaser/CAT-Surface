/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Local adaptive segmentation (LAS): local intensity normalisation of a
 * T1-weighted image from a label map, after cat_main_LAS.m and
 * cat_main_LASsimple.m of CAT12 (Robert Dahnke, Christian Gaser) and
 * apply_LAS of T1Prep.  CAT_LasSimple() is a port of cat_main_LASsimple.m;
 * CAT_Las() is an estimator of its own.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_LAS_H_
#define _CAT_LAS_H_

#ifdef __cplusplus
extern "C"
{
#endif

    /* Codes of CAT's atlas of major structures (cat.nii): the odd value is the
       left side, the next even one the right side. */
#define CAT_LAS_ATLAS_CT 1   /**< cerebrum */
#define CAT_LAS_ATLAS_CB 3   /**< cerebellum */
#define CAT_LAS_ATLAS_BG 5   /**< basal ganglia */
#define CAT_LAS_ATLAS_TH 9   /**< thalamus */
#define CAT_LAS_ATLAS_BS 13  /**< brainstem and midbrain */
#define CAT_LAS_ATLAS_VT 15  /**< ventricles */
#define CAT_LAS_ATLAS_HC 19  /**< hippocampus */

    /* Values of the sample map (CAT_Las(), argument samples). */
#define CAT_LAS_SAMPLE_CSF 1     /**< sample of the CSF level */
#define CAT_LAS_SAMPLE_GM 2      /**< sample of the grey matter level */
#define CAT_LAS_SAMPLE_WM 3      /**< sample of the white matter level */
#define CAT_LAS_SAMPLE_REGION 16 /**< added: grey matter sample by region, not by label */

    /**
     * \brief Options of CAT_Las().  Initialise with CAT_LasOptionsInit().
     */
    typedef struct
    {
        double peaks[3];   /**< global intensity of CSF, GM and WM in the
                                image: the level where a tissue has no samples
                                nearby, and the one strength blends with.  The
                                local levels are not scaled to it, unless
                                hold_peaks says so.  A value
                                that is not > 0 or not finite is estimated as
                                the median of the samples of that tissue.
                                Given peaks do not steer which voxels become
                                samples: the gradient limits act on a scale
                                set by the medians of the label windows */
        int hold_peaks;    /**< 1: the local levels of a tissue are scaled so
                                that the median of its samples is the peak
                                given, for a caller that knows the intensity
                                of the pure tissue better than its samples
                                say; 0 (default): given peaks leave them
                                alone */
        double strength;   /**< 0: the global mapping through the peaks alone,
                                1: the local levels, in between: their
                                geometric blend */
        double fwhm_wm;    /**< FWHM in mm of the kernel the local white matter
                                level is averaged with.  Narrow on purpose:
                                levels from half of the image predicted the
                                other half best at 6-8 mm, and worse with
                                every step up to 48 mm */
        double fwhm_gm;    /**< the same for grey matter, whose level is
                                estimated relative to that of white matter;
                                best at 8-12 mm in the same test */
        double fwhm_csf;   /**< the same for CSF; <= 0: the CSF level is the
                                global one times the relative white matter
                                level */
        double res;        /**< voxel size in mm of the grid the levels are
                                estimated on; a cell is at least one voxel of
                                the image and at most the whole volume */
        double pure;       /**< half width of the label window of a pure
                                tissue, in (0, 0.5]: a voxel is a sample of
                                CSF, GM or WM if its label is within this of
                                1, 2 or 3, on either side, with a weight that
                                falls to 0 at the edge.  A label above
                                3 + pure is no white matter */
        double grad_wm;    /**< largest relative gradient (per mm, of the
                                globally normalised image) of a white matter
                                sample; <= 0: no limit (NaN is refused) */
        double grad_gm;    /**< the same for grey matter and CSF */
        double div_pct;    /**< percentile of the absolute divergence of the
                                gradient direction within the brain above
                                which a voxel is no sample (vessels, meninges,
                                sulcal fundi); <= 0 or >= 100: no limit */
        double support;    /**< Gaussian-weighted volume of samples in mm^3 a
                                local level needs; with less, the level of a
                                kernel twice as wide takes over step by step
                                (up to 8 times the width, while that is at
                                most 100 mm), and finally the global one */
        int subcortical;   /**< grey matter samples of the deep nuclei, whose
                                tissue is brighter than cortex and labelled as
                                a mixture with white matter: 0 none, 1 the
                                thalamus and basal ganglia of the atlas, 2 any
                                homogeneous tissue with a label between grey
                                and white matter (no atlas) */
        double sub_max;    /**< with subcortical: tissue up to this share of
                                the way from the global grey to the white
                                matter level is a grey matter sample */
        double grad_hom;   /**< with subcortical 2: largest relative gradient
                                of homogeneous tissue */
        int verbose;       /**< print the levels, the sample volumes and the
                                range of the local levels */
    } CAT_LasOptions;

    /**
     * \brief What CAT_Las() estimated.
     */
    typedef struct
    {
        double peaks[3];      /**< global intensity of CSF, GM and WM in use */
        double background;    /**< intensity mapped to 0 */
        double sample_ml[3];  /**< weighted volume of the samples of CSF, GM
                                   and WM in ml */
        double region_ml;     /**< of the grey matter samples, those by region
                                   (subcortical) */
        int guards_off[3];    /**< 1: the gradient and divergence limits left
                                   less than 5% of the weighted volume of the
                                   label window of that tissue, or less than
                                   500 mm^3, and were not applied to it */
        double level_min[3];  /**< smallest local level relative to the global
                                   one, over the voxels with a label >= 0.5 */
        double level_max[3];  /**< largest */
        double level_sd[3];   /**< SD of the logarithm of that ratio */
        double div_limit;     /**< divergence limit in use (0: none) */
    } CAT_LasResult;

    /**
     * \brief Set the default options of CAT_Las().
     *
     * \param opt (out) options
     */
    void CAT_LasOptionsInit(CAT_LasOptions *opt);

    /**
     * \brief Local intensity normalisation of a T1-weighted image.
     *
     * The image is mapped piecewise linearly onto the scale background 0, CSF
     * 1/3, GM 2/3, WM 1, through levels of the three tissues that vary over
     * the image.  The levels are averaged from samples with a Gaussian kernel
     * on a coarse grid (normalised convolution).
     *
     * A sample is a voxel with data that the label map calls a pure tissue
     * (opt->pure) and that lies neither on an edge nor on a thin structure
     * (opt->grad_wm, opt->grad_gm, opt->div_pct).  A CSF sample must also be
     * darker than 0.45 on the global scale, where CSF is 1/3 and GM 2/3:
     * vessels and meninges have the label of CSF and the intensity of grey
     * matter.  Where the gradient and divergence limits leave less than 5%
     * of the weighted volume of a label window, or less than 500 mm^3, they
     * are not applied to that tissue (CAT_LasResult::guards_off).
     *
     * Where a kernel holds too few samples the level of a kernel twice as
     * wide takes over, up to 8 times the width, and finally the global one
     * (opt->support).  That limits how far a level is carried, it does not
     * make it local: the widest white matter kernel of the defaults has
     * 64 mm FWHM and reaches 82 mm, and on a 1 mm image the white matter
     * level still differed from the global one by up to 2.4% at 60 to 75 mm
     * from the nearest sample and by 1% at 75 to 90 mm.
     *
     * The white matter level is estimated first and that of grey matter as a
     * ratio to it, so it follows it where it has no samples of its own.  The
     * CSF level is the global ratio of CSF to white matter times the local
     * white matter level; only with opt->fwhm_csf > 0 is it estimated like
     * that of grey matter.
     *
     * Above the white matter level the mapping keeps the slope it has between
     * grey and white matter; the result is limited to 5/3.
     *
     * The image must have T1 contrast (CSF darker than GM darker than WM) and
     * should be bias corrected, though a residual bias is what the white
     * matter level removes.  Its unit does not matter, its zero does: the
     * intensity 0 is the background and is mapped to 0.  Nothing is
     * skull-stripped: the levels continue smoothly outside the brain.
     *
     * \param src     (in)  image, x fastest; NaN, Inf and values that are
     *                      not > 0 are no data: no samples, and mapped to 0
     * \param label   (in)  label map on its grid: 0 background, 1 CSF, 2 GM,
     *                      3 WM, partial volumes in between; NaN and Inf are
     *                      background.  Values above 3 + opt->pure are no
     *                      samples (the code 4 of white matter
     *                      hyperintensities in a label map of CAT); a map
     *                      with more than 10% of its voxels from 0.5 on above
     *                      that is an image or has another scale, and is
     *                      refused
     * \param atlas   (in)  CAT's atlas of major structures on the image grid
     *                      (CAT_LAS_ATLAS_*, see CAT_LasAtlasToImage()); only
     *                      read with opt->subcortical 1, otherwise NULL
     * \param dims    (in)  {nx, ny, nz}
     * \param voxelsize (in) voxel size in mm
     * \param opt     (in)  options; NULL: the defaults
     * \param las     (out) locally normalised image; NULL to skip
     * \param global  (out) globally normalised image after division by the
     *                      relative white matter level (CAT's Ym after LAS);
     *                      NULL to skip
     * \param fields  (out) 3 volumes: the levels of CSF, GM and WM in use, in
     *                      the units of the image; NULL to skip
     * \param samples (out) sample map (CAT_LAS_SAMPLE_*); NULL to skip
     * \param res     (out) what was estimated; NULL to skip
     * \return 0 on success; 1 for invalid arguments: a missing pointer, a
     *         dimension below 1, a voxel size, res, fwhm_wm, fwhm_gm or
     *         support that is not finite and > 0, a voxel volume that is,
     *         as a double, 0 or infinite, a fwhm_csf that is not finite,
     *         NaN in grad_wm, grad_gm, div_pct or grad_hom, pure outside
     *         (0, 0.5], strength outside [0, 1], subcortical outside 0 to 2,
     *         sub_max outside (0, 1), an atlas that is needed and missing, a
     *         label map that is none (see label); 2 if a tissue has no
     *         samples -- no voxel with data in its label window, whatever
     *         peaks are given -- or the peaks do not increase from CSF to GM
     *         to WM.  With 1 and 2 no output is written
     */
    int CAT_Las(const float *src, const float *label, const unsigned char *atlas,
                const int dims[3], const double voxelsize[3], const CAT_LasOptions *opt,
                float *las, float *global, float *fields, unsigned char *samples,
                CAT_LasResult *res);

    /**
     * \brief The simplified LAS of CAT12, cat_main_LASsimple.m, step by step.
     *
     * For each of GM, WM and CSF: the intensities of the voxels of the class
     * (above 128 of 255), without those more than 4 SD above the peak, are
     * approximated to a field (cat12_vol_approx()); voxels that differ from
     * it by a factor of more than 1.2 are dropped and the field is
     * approximated again, smoothed by 4 * (1 - lasstr) voxels and scaled so
     * that its median over the class is the peak.  The image is then mapped
     * piecewise linearly through the three fields onto background 0, CSF
     * 1/3, GM 2/3, WM 1; above white matter the slope is that between CSF
     * and white matter, and the result is limited to 2.
     *
     * Everything is counted in voxels, as in MATLAB: the fields vary over
     * about 8 voxels, whatever their size.  With peaks given the result is
     * that of MATLAB to float rounding: on the inputs of a CAT12 run (a 1 mm
     * T1 image) the largest difference was 8.3e-7 on the scale of 0 to 2.
     * That comparison needs MATLAB and is not among the tests.  A peak that
     * is not given is the one deliberate difference: it is the median of the
     * class in the image itself, where MATLAB takes it from the image after
     * the shift below, min + 1 too high (one intensity unit for a minimum
     * of 0), and the outlier limit of that class is taken on the same scale.
     *
     * The function depends on the unit and the offset of the image, unlike
     * CAT_Las().  MATLAB adds min + 1 to the image before it works on it
     * and maps what is darker than the darkest field through
     * (v - (min + 1)) / (field - (min + 1)), so it expects the image as SPM
     * writes it: not negative, a minimum near 0, and white matter large
     * against 1.  On a 1 mm T1 image with white matter at 391 and estimated
     * peaks the result in the brain moved by 0.0008 on average (0.024 at
     * most) for the image times 0.1 and by 0.019 (0.33) times 0.01, by
     * 0.0026 (0.046) for an offset of 50 and by 0.0045 (0.087) for an offset
     * of 1000.  With white matter at 1 -- an R1 map, a normalised image --
     * the darkest tissue is not above min + 1, nothing darker than it can be
     * mapped, and the function returns 2.
     *
     * cat_main1639.m, the default pipeline of CAT, calls the function with
     * the LASstr that selected it, a value above 1, so there the fields are
     * not smoothed: pass lasstr >= 1 for that.
     *
     * \param src     (in)  bias-corrected image, x fastest, as SPM writes
     *                      it: not negative, a minimum near 0, white matter
     *                      large against 1.  NaN and +Inf are no data and
     *                      mapped to 0; with -Inf the minimum is not finite
     *                      and the function returns 2
     * \param cls_gm  (in)  grey matter class, 0..255 as SPM writes it
     * \param cls_wm  (in)  white matter class
     * \param cls_csf (in)  CSF class
     * \param dims    (in)  {nx, ny, nz}
     * \param peaks   (in)  intensity of CSF, GM and WM in the image; a value
     *                      that is not > 0 or not finite, or NULL: the median
     *                      of the class
     * \param lasstr  (in)  LASstr of the MATLAB function
     * \param las     (out) locally normalised image; NULL to skip
     * \param fields  (out) 3 volumes: the fields of the darkest, the middle
     *                      and the brightest tissue (CSF, GM, WM in a T1
     *                      image) in the units of the image; NULL to skip
     * \return 0 on success, 1 for invalid arguments, 2 if a class has no
     *         voxels, loses all of them as outliers (cat12_vol_approx()
     *         finds no value), has a median or a field median that is not
     *         above 0, as a class at the minimum of the image has (the
     *         zeros of a masked image), or if the darkest peak is not above
     *         min + 1.  With 1 and 2 no output is written
     */
    int CAT_LasSimple(const float *src, const unsigned char *cls_gm,
                      const unsigned char *cls_wm, const unsigned char *cls_csf,
                      const int dims[3], const double peaks[3], double lasstr, float *las,
                      float *fields);

    /**
     * \brief Bring an atlas from template space onto the grid of an image.
     *
     * Nearest neighbour sampling through an inverse deformation: for every
     * voxel of the image a position in the template.  CAT_VolUnifiedSeg
     * writes it in mm with -iy; CAT_UnifiedSeg() returns it in voxels of the
     * template, for which world2vox is the matrix from those voxels to the
     * voxels of the atlas.
     *
     * \param atlas     (in)  atlas labels, x fastest
     * \param adims     (in)  its dimensions
     * \param world2vox (in)  row-major 4x4 matrix from the positions in iy
     *                        to the voxels of the atlas (0-based)
     * \param iy        (in)  3 volumes on the image grid: x, y and z of the
     *                        position in the template
     * \param n         (in)  number of voxels of the image
     * \param out       (out) atlas on the image grid; 0 where the position
     *                        is not finite or lies outside the atlas, which
     *                        ends half a voxel beyond the centres of its
     *                        outer voxels (as CAT_PartitionAtlasToImage())
     */
    void CAT_LasAtlasToImage(const unsigned char *atlas, const int adims[3],
                             const double world2vox[16], const float *iy, size_t n,
                             unsigned char *out);

#ifdef __cplusplus
}
#endif

#endif
