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
#define CAT_LAS_SAMPLE_DROPPED 32 /**< added: rejected as an outlier of the first pass */

    /**
     * \brief Options of CAT_Las().  Initialise with CAT_LasOptionsInit().
     */
    typedef struct
    {
        double peaks[3];   /**< global intensity of CSF, GM and WM in the
                                image: the level where a tissue has no samples
                                nearby, and the one strength blends with.  The
                                local levels are not scaled to it.  A value
                                that is not > 0 is estimated as the median of
                                the samples of that tissue */
        double strength;   /**< 0: the global mapping through the peaks alone,
                                1: the local levels, in between: their
                                geometric blend */
        double fwhm_wm;    /**< FWHM in mm of the kernel the local white matter
                                level is averaged with */
        double fwhm_gm;    /**< the same for grey matter, whose level is
                                estimated relative to that of white matter */
        double fwhm_csf;   /**< the same for CSF; 0: the CSF level is the
                                global one times the relative white matter
                                level */
        double res;        /**< voxel size in mm of the grid the levels are
                                estimated on */
        double pure;       /**< half width of the label window of a pure
                                tissue: a voxel is a sample of CSF, GM or WM
                                if its label is within this of 1, 2 or 3, with
                                a weight that falls to 0 at the edge */
        double grad_wm;    /**< largest relative gradient (per mm, of the
                                globally normalised image) of a white matter
                                sample; <= 0: no limit */
        double grad_gm;    /**< the same for grey matter and CSF */
        double div_pct;    /**< percentile of the absolute divergence of the
                                gradient direction within the brain above
                                which a voxel is no sample (vessels, meninges,
                                sulcal fundi); <= 0 or >= 100: no limit */
        double outlier;    /**< samples that differ from the level of a first
                                pass by more than this factor are dropped and
                                the level is estimated again; <= 1: one pass */
        double support;    /**< Gaussian-weighted volume of samples in mm^3 a
                                local level needs; with less, the level of a
                                kernel twice as wide takes over step by step,
                                and finally the global one */
        double gm_max;     /**< the local grey matter level stays below this
                                share of the way from the global grey matter
                                to the white matter level */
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
        double dropped_ml[3]; /**< volume the first pass rejected */
        int guards_off[3];    /**< 1: the gradient and divergence limits left
                                   too few samples and were not applied */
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
     * the image.  The levels are averaged from samples, voxels the label map
     * calls a pure tissue (opt->pure) that lie neither on an edge nor on a
     * thin structure (opt->grad_wm, opt->grad_gm, opt->div_pct), with a
     * Gaussian kernel on a coarse grid (normalised convolution).  Where a
     * kernel holds too few samples the level of a kernel twice as wide takes
     * over, and finally the global one (opt->support), so nothing is
     * extrapolated from distant voxels.  The white matter level is estimated
     * first; those of grey matter and CSF are estimated as ratios to it, so
     * they follow it where they have no samples of their own.
     *
     * Above the white matter level the mapping keeps the slope it has between
     * grey and white matter; the result is limited to 5/3.
     *
     * The image must have T1 contrast (CSF darker than GM darker than WM) and
     * should be bias corrected, though a residual bias is what the white
     * matter level removes.  Nothing is skull-stripped: the levels continue
     * smoothly outside the brain.
     *
     * \param src     (in)  image, x fastest; NaN and Inf are no data
     * \param label   (in)  label map on its grid: 0 background, 1 CSF, 2 GM,
     *                      3 WM, partial volumes in between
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
     * \return 0 on success, 1 for invalid arguments (also an atlas that is
     *         needed and missing), 2 if a tissue has no samples or the peaks
     *         do not increase from CSF to GM to WM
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
     * that of MATLAB (see the test); the one deliberate difference is the
     * estimate of a peak that is not given, which MATLAB takes one
     * intensity unit too high.
     *
     * cat_main1639.m, the default pipeline of CAT, calls the function with
     * the LASstr that selected it, a value above 1, so there the fields are
     * not smoothed: pass lasstr >= 1 for that.
     *
     * \param src     (in)  bias-corrected image, x fastest
     * \param cls_gm  (in)  grey matter class, 0..255 as SPM writes it
     * \param cls_wm  (in)  white matter class
     * \param cls_csf (in)  CSF class
     * \param dims    (in)  {nx, ny, nz}
     * \param peaks   (in)  intensity of CSF, GM and WM in the image; a value
     *                      that is not > 0, or NULL: the median of the class
     * \param lasstr  (in)  LASstr of the MATLAB function
     * \param las     (out) locally normalised image; NULL to skip
     * \param fields  (out) 3 volumes: the fields of the darkest, the middle
     *                      and the brightest tissue (CSF, GM, WM in a T1
     *                      image) in the units of the image; NULL to skip
     * \return 0 on success, 1 for invalid arguments, 2 if a class has no
     *         voxels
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
     *                        lies outside the atlas or is not finite
     */
    void CAT_LasAtlasToImage(const unsigned char *atlas, const int adims[3],
                             const double world2vox[16], const float *iy, size_t n,
                             unsigned char *out);

#ifdef __cplusplus
}
#endif

#endif
