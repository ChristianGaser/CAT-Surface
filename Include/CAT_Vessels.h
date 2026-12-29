/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Blood vessels a segmentation of a T1-weighted image calls brain tissue.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_VESSELS_H_
#define _CAT_VESSELS_H_

#include <stddef.h>

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief What CAT_Vessels() found.
     */
    typedef struct
    {
        double ml;    /**< volume of the vessels labelled as tissue */
        double wm_ml; /**< the part of it labelled white matter (>= 2.5) */
    } CAT_VesselResult;

    /**
     * \brief Bring the vessel atlas onto the grid of an image.
     *
     * Trilinear sampling through an inverse deformation, as
     * CAT_PartitionAtlasToImage() does it for labels.
     *
     * \param atlas     (in)  atlas, x fastest
     * \param adims     (in)  its dimensions, at least 2
     * \param world2vox (in)  row-major 4x4 matrix from the positions in mm to
     *                        its voxels (0-based)
     * \param mm        (in)  3 volumes on the image grid: x, y and z of the
     *                        position in the template
     * \param n         (in)  number of voxels of the image
     * \param out       (out) atlas on the image grid; 0 where the position
     *                        lies outside of it or is not finite
     */
    void CAT_VesselAtlasToImage(const float *atlas, const int adims[3],
                                const double world2vox[16], const float *mm, size_t n,
                                float *out);

    /**
     * \brief Find blood vessels that are labelled grey or white matter.
     *
     * Arteries in the sulci can be brighter than white matter (7 T above
     * all); veins and the large sinuses are often as bright as grey matter.
     * The label map calls both tissue, and the cortex next to them comes out
     * too thick.
     *
     * On a grid of about 1 mm the logit of a vessel is
     *
     *     6.8 + 1.86 log(a + 0.01) + 2.67 d b + 14.8 w - 2.75 l
     *
     * a: the atlas, how often there is a vessel at this place (0..1)
     * d: way to the white matter through the tissue, in mm, at most 10; the
     *    white matter is the largest component of the label above 2.5
     * b: how much the voxel is brighter than grey matter, where WM - GM is 1
     *    (0 to 0.2 above it, up to 1.7)
     * w: how much it is brighter than white matter (from 0.1 above it, up to 1.1)
     * l: its label
     *
     * It is brought to the grid of the image by linear interpolation.  A
     * voxel labelled tissue (>= 1.5) is a vessel where it is above 0;
     * connected groups of less than 20 mm^3 are left out.
     *
     * The weights were fitted (logistic regression) on ten people with a T1
     * at 3 T and angiograms of arteries and veins (Midnight Scan Club) and
     * three at 7 T with vessels labelled by hand (Gulban, Schneider et al.
     * 2018), at a threshold for few false alarms: on four other people of the
     * latter, 0.3 to 3.8 ml of 560 to 750 ml of cortex became CSF.
     *
     * \param src       (in)  locally normalised image (CSF 1/3, GM 2/3, WM 1),
     *                        as from CAT_Las(); x fastest
     * \param label     (in)  label map: 0 background, 1 CSF, 2 GM, 3 WM; at
     *                        most INT_MAX voxels
     * \param atlas     (in)  vessel atlas on this grid, 0..1, as from
     *                        CAT_VesselAtlasToImage()
     * \param dims      (in)  {nx, ny, nz}
     * \param voxelsize (in)  voxel size in mm
     * \param mask      (out) 1 in the vessels found, 0 elsewhere
     * \param res       (out) optional (NULL): summary
     * \return 0 on success, also if there is none; 1 for invalid arguments;
     *         2 if memory ran out
     */
    int CAT_Vessels(const float *src, const float *label, const float *atlas,
                    const int dims[3], const double voxelsize[3], unsigned char *mask,
                    CAT_VesselResult *res);

#ifdef __cplusplus
}
#endif

#endif
