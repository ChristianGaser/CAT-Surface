/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Grey matter of a label map that is a partial volume of white matter and CSF.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_NONCORTICALGM_H_
#define _CAT_NONCORTICALGM_H_

#include <stddef.h>

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief Where grey matter can only be a partial volume, from the
     *        Neuromorphometrics atlas.
     *
     * Ventricles, brainstem, ventral diencephalon and cerebral white matter.
     * The cerebellum is not among them: its thin folia look like such a
     * partial volume everywhere.
     *
     * \param atlas  (in)  labels on the grid of the image
     * \param n      (in)  number of voxels
     * \param region (out) 1 in these structures, 0 elsewhere
     */
    void CAT_NoncorticalGmRegion(const unsigned short *atlas, size_t n, unsigned char *region);

    /**
     * \brief Find grey matter that is a partial volume of white matter and CSF.
     *
     * A voxel half white matter and half CSF is as bright as grey matter, so
     * a segmentation calls the walls of the ventricles, the brainstem and
     * the white matter around the ventricles grey matter.  A voxel labelled
     * grey matter (1.25 to 2.75) is taken for such a partial volume if
     *
     *  - it lies in the region or at most 1.5 mm from it,
     *  - white matter and CSF each fill more than 12% of the cube of 2 mm
     *    around it, and
     *  - less than 55% of that cube is grey matter, which spares cortex, the
     *    other tissue between white matter and CSF.
     *
     * Groups of less than 20 mm^3 are left out.  This is the rule of T1Prep
     * (nogm.py), which has it in place of the "no grey matter" network of
     * deepmriprep and measured a Dice of 0.74 with the mask of that network.
     *
     * Giving half of the grey matter of such a voxel to white matter and half
     * to CSF leaves the label (CSF + 2 GM + 3 WM) as it is, so surfaces and
     * thickness do not depend on it.
     *
     * \param label     (in)  label map: 0 background, 1 CSF, 2 GM, 3 WM, x
     *                        fastest; at most INT_MAX voxels
     * \param region    (in)  not 0 where grey matter can only be a partial
     *                        volume, as from CAT_NoncorticalGmRegion()
     * \param dims      (in)  {nx, ny, nz}
     * \param voxelsize (in)  voxel size in mm
     * \param mask      (out) 1 in the voxels found, 0 elsewhere
     * \param ml        (out) optional (NULL): their volume in ml
     * \return 0 on success; 1 for invalid arguments; 2 if memory ran out
     */
    int CAT_NoncorticalGm(const float *label, const unsigned char *region, const int dims[3],
                          const double voxelsize[3], unsigned char *mask, double *ml);

#ifdef __cplusplus
}
#endif

#endif
