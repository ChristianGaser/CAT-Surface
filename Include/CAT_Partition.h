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
#define CAT_PART_OUT_FILL 4       /**< set to white matter in both hemisphere maps */
#define CAT_PART_OUT_VENTRICLE 8  /**< of those, reached by the ventricle fill */
#define CAT_PART_OUT_EXCLUDE 16   /**< removed from both: cerebellum, brainstem, outside the atlas */
#define CAT_PART_OUT_GUARD 32     /**< grey matter no fill may enter */
#define CAT_PART_OUT_MASK 64      /**< inside the final mask of the hemispheres */

/** Share of the content of a hemisphere map (its voxels above 1) below which
    an island of it does not count for the box of CAT_PartitionResample(). */
#define CAT_PART_CROP_ISLAND 0.001

    /**
     * \brief Options of CAT_Partition().  Initialise with
     *        CAT_PartitionOptionsInit().
     *
     * All lengths are in mm and are turned into steps of one voxel by the
     * mean voxel size, rounded, with at least one step.  The defaults are
     * the step counts of T1Prep on its 0.5 mm grid.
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
        double fill_ml;      /**< volume set to white matter that was not (label < 2.5) */
        double fill_gm_ml;   /**< of that, grey matter (1.5 <= label < 2.5) */
        double ventricle_ml; /**< volume the ventricle fill reached */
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
     * that of T1Prep bit for bit.  On another grid the steps are scaled by
     * the voxel size, which T1Prep does for the ventricle fill only.
     *
     * \param label     (in)  label map, x fastest: 0 background, 1 CSF, 2 GM,
     *                        3 WM; values above 3 (lesions) count as 3, values
     *                        that are not finite as 0
     * \param roles     (in)  CAT_PART_* per voxel, from
     *                        CAT_PartitionRolesAseg() and, for the guard,
     *                        CAT_PartitionRolesNmm()
     * \param dims      (in)  {nx, ny, nz}
     * \param voxelsize (in)  voxel size in mm
     * \param opt       (in)  options; NULL: the defaults
     * \param lh        (out) left hemisphere map, values 1 to 3; NULL to skip
     * \param rh        (out) right hemisphere map; NULL to skip
     * \param parts     (out) CAT_PART_OUT_* per voxel; NULL to skip
     * \param res       (out) volumes and Euler numbers; NULL to skip
     * \return 0 on success, 1 for invalid arguments, 2 if the atlas names no
     *         hemisphere or nothing is left of the hemispheres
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
     * not CSF) and border mm around them.  26-connected islands of such
     * voxels smaller than CAT_PART_CROP_ISLAND of all of them do not count
     * for the box: the map of the side that is "not left" collects stray
     * voxels of the other side, which no surface is made from.  They are
     * not removed; those inside the box stay.
     *
     * Interpolation is a quadratic B-spline (bspline_sample() with its
     * prefilter), limited to the range of the source, as T1Prep resamples
     * its hemisphere maps: a spline overshoots at the edge of a label, and a
     * trilinear kernel shifts the GM/WM boundary more.
     *
     * \param map       (in)  hemisphere map, x fastest
     * \param dims      (in)  {nx, ny, nz}, each at least 2
     * \param voxelsize (in)  voxel size in mm
     * \param vox       (in)  voxel size of the output in mm (> 0)
     * \param border    (in)  margin around the content in mm (>= 0)
     * \param out       (out) the resampled map, allocated here; free() it
     * \param odims     (out) its dimensions
     * \param start     (out) position of its first voxel in voxels of the
     *                        source, counted from 0
     * \param step      (out) size of its voxels in voxels of the source
     * \return 0 on success, 1 for invalid arguments, 2 if the map has no
     *         content, 3 if memory ran out
     */
    int CAT_PartitionResample(const float *map, const int dims[3], const double voxelsize[3],
                              double vox, double border, float **out, int odims[3],
                              double start[3], double step[3]);

#ifdef __cplusplus
}
#endif

#endif
