/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Partition of a label map into the two cerebral hemispheres for surface
 * extraction, after get_partition of T1Prep (_partition.py): the deep nuclei
 * and the lateral ventricles are filled with white matter, and cerebellum,
 * brainstem and the other hemisphere are set to CSF.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_PARTITION_H_
#define _CAT_PARTITION_H_

#include <stddef.h>

#ifdef __cplusplus
extern "C"
{
#endif

    /* What an atlas says about a voxel (roles map of CAT_Partition()). */
#define CAT_PART_LABELLED 0x0001     /**< any label of the atlas */
#define CAT_PART_LEFT 0x0002         /**< left cerebral hemisphere */
#define CAT_PART_RIGHT 0x0004        /**< right cerebral hemisphere */
#define CAT_PART_CORTEX 0x0008       /**< cerebral cortex, hippocampus, amygdala: no fill enters */
#define CAT_PART_FILL 0x0010         /**< deep nuclei, lateral ventricles, ventral diencephalon:
                                          seeds of the white matter fill */
#define CAT_PART_VENTRICLE 0x0020    /**< lateral ventricles: seeds of the ventricle fill */
#define CAT_PART_KEEPOUT 0x0040      /**< hippocampus, amygdala: the ventricle fill stays out */
#define CAT_PART_EXCLUDE 0x0080      /**< cerebellum, third and fourth ventricle: removed */
#define CAT_PART_BRAINSTEM 0x0100    /**< brainstem: removed, grown through non-cortex */
#define CAT_PART_GUARD_CORTEX 0x0200 /**< cortical parcel of the guard atlas */
#define CAT_PART_GUARD_MTL 0x0400    /**< hippocampus or amygdala of the guard atlas */

    /* Bits of the parts map CAT_Partition() returns. */
#define CAT_PART_OUT_LEFT 1       /**< left side */
#define CAT_PART_OUT_RIGHT 2      /**< right side */
#define CAT_PART_OUT_FILL 4       /**< white matter fill: 3 in the map of its side (in both maps
                                       if it is on neither side); never set together with
                                       CAT_PART_OUT_EXCLUDE */
#define CAT_PART_OUT_VENTRICLE 8  /**< of those, reached by the ventricle fill */
#define CAT_PART_OUT_EXCLUDE 16   /**< removed from both: cerebellum, brainstem, outside the atlas */
#define CAT_PART_OUT_GUARD 32     /**< grey matter no fill may enter */
#define CAT_PART_OUT_MASK 64      /**< inside the final mask of the hemispheres */

/** Share of the content of a hemisphere map (its voxels above 1) below which
    an island of it does not count for the box of CAT_PartitionResample(). */
#define CAT_PART_CROP_ISLAND 0.001

/** Largest output of CAT_PartitionResample() along one axis: what a NIfTI-1
    header can hold. */
#define CAT_PART_RESAMPLE_MAX_DIM 32767

/** Largest output of CAT_PartitionResample() in voxels, 2^28.  The box of a
    hemisphere is 11.6 and 12.4 million voxels at 0.5 mm (IXI199), so 0.2 mm
    (194 million) and a whole head of 256 mm at 0.5 mm (134 million) pass,
    while 0.1 mm (1.6 thousand million) and a mistyped 0.05 mm are refused.
    While it samples, the function holds 16 bytes per output voxel (12 of
    them the positions), 4.3 GB at the limit. */
#define CAT_PART_RESAMPLE_MAX 268435456

    /**
     * \brief Options of CAT_Partition().  Initialise with
     *        CAT_PartitionOptionsInit().
     *
     * All lengths are in mm, finite and not negative, and are turned into
     * steps of one voxel by the mean voxel size: rounded, with half a step
     * going up, at least one step for any length above 0 and never more than
     * the largest dimension of the volume.  A length of 0 is no step at
     * all, which switches that operation off (the seeds of a fill are still
     * filled).  At a voxel size of 1 mm five of the defaults are 1.5 or 2.5
     * steps; the rounding takes a voxel size that differs from 1 by the
     * rounding of a float32 header for 1.  The defaults are the step counts
     * of T1Prep on its 0.5 mm grid.
     */
    typedef struct
    {
        double atlas_margin;    /**< tissue further than this from any label of the atlas is
                                     removed */
        double cortex_margin;   /**< margin around the atlas cortex no fill and no brainstem
                                     growth enters */
        double side_open;       /**< opening and closing of the left side of the atlas
                                     (T1Prep does not treat the right side; doing so
                                     moves 0.1-0.2 ml) */
        double side_dilate;     /**< how far a side reaches beyond its atlas labels */
        double side_close;      /**< closing of each side */
        double exclude_margin;  /**< margin around cerebellum, third and fourth ventricle */
        double brainstem_reach; /**< growth of the brainstem through non-cortex */
        double fill_reach;      /**< growth of the fill seeds through non-cortex */
        double ventricle_reach; /**< growth of the lateral ventricles through tissue that
                                     is not white matter */
        double keepout_margin;  /**< margin around hippocampus and amygdala the ventricle
                                     fill stays out of */
        double mask_close;      /**< final mask of both hemispheres: closing, */
        double mask_open;       /**< opening, then the largest component, */
        double mask_dilate;     /**< and its dilation */
        int guard;              /**< 1: spare the grey matter the guard roles locate (thick
                                     cortex in cortical parcels, all of it in hippocampus
                                     and amygdala); 0: no guard */
        int verbose;            /**< print the steps and the volumes */
    } CAT_PartitionOptions;

    /**
     * \brief What CAT_Partition() did.
     */
    typedef struct
    {
        double fill_ml;      /**< volume set to white matter that was not (label < 2.5):
                                  the voxels of the fill, of either kind, that are not
                                  removed; those outside the final mask count too */
        double fill_gm_ml;   /**< of that, grey matter (1.5 <= label < 2.5) */
        double ventricle_ml; /**< volume the ventricle fill reached (label < 2.5),
                                  including what is then removed (it can reach into
                                  the margin of the third ventricle); only the rest is
                                  part of fill_ml and marked CAT_PART_OUT_VENTRICLE */
        double guard_ml;     /**< grey matter the guard protects */
        double exclude_ml;   /**< tissue (label >= 1.5) removed from both hemispheres */
        double island_ml;    /**< tissue removed because it lies outside the final mask */
        double wm_ml[2];     /**< volume at or above 2.5 in the left and right map */
        double gm_ml[2];     /**< volume from 1.5 to 2.5 in the left and right map */
        long euler[2];       /**< Euler number of the surface around the voxels at or above
                                  2.5 of the left and right map: 2 for a ball, 2 less per
                                  handle, 2 more per further component or cavity */
    } CAT_PartitionResult;

    /**
     * \brief Set the default options of CAT_Partition().
     *
     * \param opt (out) options
     */
    void CAT_PartitionOptionsInit(CAT_PartitionOptions *opt);

    /**
     * \brief Roles of the labels of an atlas with FreeSurfer's aseg numbering.
     *
     * Such as IBSR of T1Prep: 2/41 cerebral white matter, 3/42 cortex, 4/43
     * and 5/44 lateral ventricles, 7/46 and 8/47 cerebellum, 10/49 thalamus,
     * 11/50 caudate, 12/51 putamen, 13/52 pallidum, 14 and 15 third and
     * fourth ventricle, 16 brainstem, 17/53 hippocampus, 18/54 amygdala,
     * 26/58 accumbens, 28/60 ventral diencephalon.  The roles are those
     * get_partition of T1Prep gives them.
     *
     * \param atlas (in)     labels on the grid of the image
     * \param n     (in)     number of voxels
     * \param roles (in/out) the roles are added (bitwise or); set it to 0
     *                       before the first atlas
     */
    void CAT_PartitionRolesAseg(const unsigned short *atlas, size_t n, unsigned short *roles);

    /**
     * \brief Guard roles from the Neuromorphometrics atlas.
     *
     * Labels from 100 on are cortical parcels (CAT_PART_GUARD_CORTEX); 31,
     * 32, 47 and 48 are amygdala and hippocampus (CAT_PART_GUARD_MTL).
     *
     * \param atlas (in)     labels on the grid of the image
     * \param n     (in)     number of voxels
     * \param roles (in/out) the roles are added (bitwise or)
     */
    void CAT_PartitionRolesNmm(const unsigned short *atlas, size_t n, unsigned short *roles);

    /**
     * \brief Bring a label atlas from template space onto the grid of an image.
     *
     * Nearest neighbour sampling through an inverse deformation: for every
     * voxel of the image a position in the template.  CAT_VolUnifiedSeg
     * writes it in mm with -iy.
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
    void CAT_PartitionAtlasToImage(const unsigned short *atlas, const int adims[3],
                                   const double world2vox[16], const float *iy, size_t n,
                                   unsigned short *out);

    /**
     * \brief Bring a map, such as a probability, from template space onto the
     *        grid of an image.
     *
     * Trilinear sampling through an inverse deformation; see
     * CAT_PartitionAtlasToImage(), which does it for labels.
     *
     * \param map       (in)  the map, x fastest
     * \param mdims     (in)  its dimensions, at least 2
     * \param world2vox (in)  row-major 4x4 matrix from the positions in mm to
     *                        its voxels (0-based)
     * \param mm        (in)  3 volumes on the image grid: x, y and z of the
     *                        position in the template
     * \param n         (in)  number of voxels of the image
     * \param out       (out) the map on the image grid; 0 where the position
     *                        lies outside of it or is not finite
     */
    void CAT_PartitionMapToImage(const float *map, const int mdims[3],
                                 const double world2vox[16], const float *mm, size_t n,
                                 float *out);

    /**
     * \brief Split a label map into left and right hemisphere maps for
     *        surface extraction.
     *
     * A port of get_partition of T1Prep.  Each hemisphere map is the label
     * map (CSF 1, GM 2, WM 3) with
     *  - the deep nuclei, the ventral diencephalon and the lateral
     *    ventricles set to white matter, so that the white surface passes
     *    over them: the atlas structures are grown through tissue that is
     *    not cortex (opt->fill_reach), and the lateral ventricles through
     *    the subject's own tissue that is not white matter
     *    (opt->ventricle_reach), so the fill follows a ventricle of any size
     *    and stops at its wall;
     *  - cerebellum, brainstem, third and fourth ventricle, everything far
     *    from the atlas, and the other hemisphere set to CSF;
     *  - whatever is left outside the largest component of both hemispheres
     *    set to CSF.
     * With guard roles, grey matter that survives an opening inside a
     * cortical parcel, and all grey matter in hippocampus and amygdala, is
     * neither a seed nor crossed by a fill.
     *
     * Given the same label map and atlases on a 0.5 mm grid the result is
     * that of T1Prep bit for bit, with one exception.  T1Prep's closings
     * take what lies outside the volume for background in their erosion as
     * well and so delete what lies within their radius of the border of the
     * volume; a voxel there was on neither side and stayed in both maps.
     * Here the closings are exact (the volume is continued by background),
     * so the result differs from T1Prep's where a side of the atlas or the
     * tissue comes within a closing radius of the border: a field of view
     * that cuts the brain.  On another grid the steps are scaled by the
     * voxel size, which T1Prep does for the ventricle fill only.
     *
     * \param label     (in)  label map, x fastest: 0 background, 1 CSF, 2 GM,
     *                        3 WM; values above 3 (lesions) count as 3, values
     *                        that are not finite as 0
     * \param roles     (in)  CAT_PART_* per voxel, from
     *                        CAT_PartitionRolesAseg() and, for the guard,
     *                        CAT_PartitionRolesNmm()
     * \param dims      (in)  {nx, ny, nz}; at most INT_MAX voxels in all
     * \param voxelsize (in)  voxel size in mm, finite and above 0
     * \param opt       (in)  options; NULL: the defaults
     * \param lh        (out) left hemisphere map, values 1 to 3; NULL to skip
     * \param rh        (out) right hemisphere map; NULL to skip
     * \param parts     (out) CAT_PART_OUT_* per voxel; NULL to skip
     * \param res       (out) volumes and Euler numbers; NULL to skip
     * \return 0 on success; 1 for invalid arguments (a NULL input, a dimension
     *         below 1, more than INT_MAX voxels, a voxel size that is not
     *         finite and above 0, a length of the options that is not finite
     *         or is negative); 2 if there is no hemisphere to return: the
     *         roles name no left or no right side, a side holds no tissue
     *         (label >= 1.5) that is not removed or less of it than the atlas
     *         has solid structures to fill there (CAT_PART_FILL without
     *         CAT_PART_VENTRICLE; its map would be the atlas, not the brain),
     *         or the mask keeps less than half of the tissue of a side (it is
     *         the largest connected part of both hemispheres, so they are not
     *         joined and the map of one would be a few stray voxels).  Both
     *         maps are then 1 (CSF) everywhere, parts and res 0.  With a
     *         return of 1 nothing is written.
     */
    int CAT_Partition(const float *label, const unsigned short *roles, const int dims[3],
                      const double voxelsize[3], const CAT_PartitionOptions *opt, float *lh,
                      float *rh, unsigned char *parts, CAT_PartitionResult *res);

    /**
     * \brief Resample a hemisphere map onto isotropic voxels, cropped to its
     *        content.
     *
     * The surface path works on voxels of 0.5 mm.  The target lattice has
     * voxels of vox mm whose outer edges coincide with those of the source
     * volume, so the maps of both hemispheres lie on one lattice; the output
     * is the part of it that holds the voxels above 1 (everything that is
     * not CSF) and border mm around them.  The border is counted from the
     * centres of the outer ones: a voxel reaches half its size further, so
     * a border below half a source voxel can cut it.  26-connected islands
     * of such voxels smaller than CAT_PART_CROP_ISLAND of all of them do not
     * count for the box: the map of the side that is "not left" collects
     * stray voxels of the other side, which no surface is made from.  They
     * are not removed; those inside the box stay.
     *
     * Interpolation is a quadratic B-spline (bspline_sample() with its
     * prefilter), limited to the range of the source, as T1Prep resamples
     * its hemisphere maps: a spline overshoots at the edge of a label, and a
     * trilinear kernel shifts the GM/WM boundary more.  bspline_sample()
     * takes what lies outside the volume for 0, which damps every position
     * within half a voxel of the outer voxel centres and beyond; the limit
     * to the range of the source hides that where the border of the volume
     * is CSF.  Where the box reaches a face of the volume whose outer layer
     * holds content, the map is sampled from a copy continued by one voxel
     * on every side (the value of the voxel beside it), and positions beyond
     * the outer voxel centres are moved onto them, so tissue that touches
     * the field of view keeps its value.  Without content on such a face the
     * result is bit for bit what it is without this.
     *
     * The size of the output is limited (CAT_PART_RESAMPLE_MAX_DIM,
     * CAT_PART_RESAMPLE_MAX) and tested before anything is allocated for it.
     *
     * \param map       (in)  hemisphere map, x fastest; every voxel finite
     * \param dims      (in)  {nx, ny, nz}, each at least 2, at most INT_MAX
     *                        voxels in all
     * \param voxelsize (in)  voxel size in mm (finite, > 0)
     * \param vox       (in)  voxel size of the output in mm (finite, > 0)
     * \param border    (in)  margin around the content in mm (finite, >= 0)
     * \param out       (out) the resampled map, allocated here; free() it
     * \param odims     (out) its dimensions
     * \param start     (out) position of its first voxel in voxels of the
     *                        source, counted from 0
     * \param step      (out) size of its voxels in voxels of the source
     * \return 0 on success; 1 for invalid arguments, a map with a voxel that
     *         is not finite, or an output of more than
     *         CAT_PART_RESAMPLE_MAX_DIM voxels along an axis or
     *         CAT_PART_RESAMPLE_MAX voxels in all; 2 if the map has no
     *         content; 3 if memory ran out (bspline_sample() and
     *         keep_largest_cluster() end the process if theirs does).  The
     *         outputs are written for a return of 0 only.
     */
    int CAT_PartitionResample(const float *map, const int dims[3], const double voxelsize[3],
                              double vox, double border, float **out, int odims[3],
                              double start[3], double step[3]);

    /**
     * \brief Resample a hemisphere map from another grid onto isotropic voxels
     *        along the axes of an image, cropped to its content.
     *
     * CAT_PartitionResample() for a map that does not lie on the grid of the
     * image but on one that a matrix relates to it, such as the working grid
     * of the segmentation (CAT_SegmentGrid.h): the target lattice has voxels
     * of vox mm whose outer edges are those of the image, and the output is
     * the part of it around the voxels above 1, islands left out, with border
     * mm to spare.  Quadratic B-spline, limited to the range of the map;
     * outside the grid of the map the result is its smallest value.
     *
     * \param map       (in)  hemisphere map, x fastest; every voxel finite
     * \param mdims     (in)  its dimensions, each at least 2, at most INT_MAX
     *                        voxels in all
     * \param i2m       (in)  row-major 4x4 matrix from a voxel of the image to
     *                        one of the map (0-based)
     * \param m2i       (in)  its inverse
     * \param dims      (in)  dimensions of the image
     * \param voxelsize (in)  voxel size of the image in mm (finite, > 0)
     * \param vox       (in)  voxel size of the output in mm (finite, >= 0); 0:
     *                        the grid of the image, not cropped
     * \param border    (in)  margin around the content in mm (finite, >= 0)
     * \param out       (out) the resampled map, allocated here; free() it
     * \param odims     (out) its dimensions
     * \param start     (out) position of its first voxel in voxels of the
     *                        image, counted from 0
     * \param step      (out) size of its voxels in voxels of the image
     * \return as CAT_PartitionResample(); 2 also if the content lies outside
     *         the image
     */
    int CAT_PartitionReslice(const float *map, const int mdims[3], const double i2m[16],
                             const double m2i[16], const int dims[3], const double voxelsize[3],
                             double vox, double border, float **out, int odims[3],
                             double start[3], double step[3]);

#ifdef __cplusplus
}
#endif

#endif
