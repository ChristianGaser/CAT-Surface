/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * White matter hyperintensities in a T1-weighted image, where they are dark.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_LESIONS_H_
#define _CAT_LESIONS_H_

#include <stddef.h>

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief Where white matter hyperintensities do not occur, from the
     *        Neuromorphometrics atlas: the deep grey nuclei.
     *
     * They are darker than white matter, and a segmentation can call their
     * edge white matter.
     *
     * \param atlas   (in)  labels on the grid of the image
     * \param n       (in)  number of voxels
     * \param exclude (out) 1 in these structures, 0 elsewhere
     */
    void CAT_LesionsExclude(const unsigned short *atlas, size_t n, unsigned char *exclude);

    /**
     * \brief Find white matter hyperintensities: white matter by its label
     *        that is darker than the white matter around it.
     *
     * They are looked for in the white matter, its holes closed, that is
     * more than 1 mm from its edge and from grey matter.  There the signal of
     * a lesion is what the label says minus what the image shows (label - 3
     * src, median of 3^3 voxels, at most 1 in size) less its level in the
     * white matter around it: a Gaussian of 5 mm (SD) over the voxels whose
     * signal is below 0.2, so that a large lesion does not raise the level it
     * is measured against.  The probability of a lesion is
     *
     *     logit p = -4.055 + 24.119 signal + 0.863 log(atlas + 0.01)
     *
     * and a lesion is a connected group (26 neighbours) of at least 30 mm^3
     * with p > 0.1.
     *
     * The weights are a logistic regression on 14 simulated scans of one
     * anatomy (T1Prep, evaluation/PHANTOM.md): 61% of the lesions found at a
     * voxel precision of 0.82, and 1.4 ml of false alarms in scans without
     * any.
     *
     * \param src       (in)  normalised image with one scale for the whole
     *                        brain (CSF 1/3, GM 2/3, WM 1), as CAT_Las()
     *                        gives it with strength 0: its local scale would
     *                        follow a lesion and take 40% of the contrast; x
     *                        fastest
     * \param label     (in)  label map that calls lesions white matter: 0
     *                        background, 1 CSF, 2 GM, 3 WM; at most INT_MAX
     *                        voxels, and no axis above 65535
     * \param atlas     (in)  how often there is a lesion at a place (cat_wmh
     *                        of CAT-Templates) on this grid; any scale
     * \param exclude   (in)  optional (NULL): not 0 where there are none, as
     *                        from CAT_LesionsExclude()
     * \param dims      (in)  {nx, ny, nz}
     * \param voxelsize (in)  voxel size in mm
     * \param prob      (out) probability of a lesion inside the lesions found,
     *                        0 elsewhere
     * \param signal    (out) optional (NULL): the signal; NAN where lesions
     *                        are not looked for (exclude does not count here)
     * \param ml        (out) optional (NULL): volume of the lesions in ml
     * \return 0 on success, also if there is none; 1 for invalid arguments;
     *         2 if memory ran out
     */
    int CAT_Lesions(const float *src, const float *label, const float *atlas,
                    const unsigned char *exclude, const int dims[3], const double voxelsize[3],
                    float *prob, float *signal, double *ml);

#ifdef __cplusplus
}
#endif

#endif
