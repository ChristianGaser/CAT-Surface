/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Volumes of grey matter, white matter and CSF in the regions of an atlas.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_REGIONS_H_
#define _CAT_REGIONS_H_

#include <stddef.h>

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief A region of an atlas and its volumes in ml.
     */
    typedef struct
    {
        int id;         /**< its label in the atlas */
        char name[256]; /**< from the table of the atlas, else Region_<id> */
        double gm;      /**< grey matter */
        double wm;      /**< white matter */
        double csf;     /**< CSF */
        double all;     /**< the region as a whole */
    } CAT_Region;

    /**
     * \brief Measure the regions of a label atlas on a segmented image.
     *
     * The atlas is brought to the image by the inverse deformation, every voxel taking
     * the label at its place in the template (CAT_PartitionAtlasToImage()), and the
     * tissue fractions are summed up.
     *
     * Every label of the atlas is listed once: in the order of its table, which is the
     * file beside it with the extension .csv (columns separated by ";", a first line that
     * names ROIid and ROIname among them), then those without a name there.
     * Rows of labels the atlas does not have are left out.
     *
     * \param file     (in)  NIfTI file of the atlas, labels 1 to 65535
     * \param prob     (in)  3 volumes of n: fractions of GM, WM and CSF times 255
     * \param iy       (in)  3 volumes of n: for every voxel the template voxel (0-based)
     *                       it maps to, NAN where there is none
     * \param n        (in)  number of voxels
     * \param tmat     (in)  voxel-to-world matrix of the template (row-major, 0-based)
     * \param voxel_ml (in)  volume of a voxel in ml
     * \param regions  (out) the regions; free() them
     * \return their number, or -1, with a message on stderr, if the atlas cannot be read
     *         or memory ran out
     */
    int CAT_RegionVolumes(const char *file, const unsigned char *prob, const float *iy,
                          size_t n, const double tmat[16], double voxel_ml,
                          CAT_Region **regions);

    /**
     * \brief Measure the regions of several atlases and write them as JSON.
     *
     * {"<atlas>": [{"ROIid": 1, "ROIname": "...", "gmv_cm3": 1.234, "wmv_cm3": ...,
     * "csfv_cm3": ..., "region_cm3": ...}, ...], ...}, the form of T1Prep.  An atlas is
     * named by its file, without folder and extension.
     *
     * \param out      (in) file to write
     * \param atlases  (in) NIfTI files of the atlases
     * \param n_atlas  (in) their number
     * \param prob     (in) see CAT_RegionVolumes(); also the following
     * \param iy       (in) template voxels
     * \param n        (in) number of voxels
     * \param tmat     (in) matrix of the template
     * \param voxel_ml (in) volume of a voxel in ml
     * \return 0 on success, 1, with a message on stderr, if an atlas cannot be read,
     *         before anything is written, or the file not be written
     */
    int CAT_RegionsWriteJson(const char *out, const char *const atlases[], int n_atlas,
                             const unsigned char *prob, const float *iy, size_t n,
                             const double tmat[16], double voxel_ml);

#ifdef __cplusplus
}
#endif

#endif
