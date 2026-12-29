/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Dura and veins at the skull: strips a segmentation labelled as white matter,
 * and the rim a skull-strip left outside the CSF.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_DURA_H_
#define _CAT_DURA_H_

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief What CAT_DuraRemove() did.
     */
    typedef struct
    {
        int n_strips;     /**< number of strips removed */
        double wm_ml;     /**< white matter (label >= 2.5) that became CSF */
        double tissue_ml; /**< all tissue (label >= 1.5) that became CSF */
    } CAT_DuraResult;

    /**
     * \brief Remove strips of dura and veins that lie at the surface of the
     *        brain and are labelled white matter.
     *
     * At 7 T above all, dura and the veins in it can be as bright as white
     * matter.  Where they touch the brain the segmentation calls them white
     * matter, and the cortex below them ends up between two sheets of it: too
     * thin, and with a surface that follows the skull.
     *
     * A strip starts from voxels that fulfil all of this:
     *
     *  - white matter by the label map (>= 2.5), as bright as white matter
     *    (at least 0.95 of its mean) and at most 3 mm below the hull of the
     *    brain, which is the label map closed by 8 mm;
     *  - where the deformed template expects no white matter (< 0.05) and
     *    some CSF (>= 0.1);
     *  - with a layer of grey matter or CSF below it: the label falls to 2.05
     *    or less within 3 mm towards the inside.  This tells dura from bright
     *    cortex, which passes into white matter without such a layer.
     *
     * It goes on through connected voxels that fulfil weaker limits (label
     * >= 2.25, 4 mm, white matter < 0.2, layer <= 2.2), counts from 10 mm^3
     * of voxels it can start from, and takes the tissue within 1 mm on its
     * outer side with it.  All of it becomes CSF (label 1).
     *
     * The limits were set on the cerebrum, whose surface other programs
     * reconstruct as well.  In the cerebellum the folia next to the hull look
     * like strips, and about 1 ml of it was lost in one brain: region tells
     * the two apart.
     *
     * Lengths are those of voxelsize: on a working grid in template space
     * they are millimetres of that space.
     *
     * \param label     (in/out) label map: 0 background, 1 CSF, 2 GM, 3 WM,
     *                           partial volumes in between; x fastest
     * \param src       (in)  bias-corrected image on the same grid
     * \param pos       (in)  position of every voxel in template space in mm:
     *                        3 volumes, x y z; voxels with a position outside
     *                        of the template are left alone
     * \param mask      (in)  optional (NULL): voxels where it is zero carry
     *                        no data and are left alone
     * \param region    (in)  optional (NULL): 1 cerebrum, 2 cerebellum and
     *                        brainstem, 0 not known, as an atlas says it.  A
     *                        voxel can only be part of a strip if the
     *                        nearest one that is known is cerebrum.  NULL:
     *                        strips are removed everywhere
     * \param dims      (in)  {nx, ny, nz}
     * \param voxelsize (in)  voxel size in mm
     * \param tpl       (in)  template, volumes in the order GM, WM, CSF
     * \param tdims     (in)  its dimensions, at least 2
     * \param t_world2vox (in) row-major 4x4 matrix from mm to its voxels
     *                        (0-based)
     * \param removed   (out) optional (NULL): 1 where the label became CSF
     * \param res       (out) optional (NULL): summary
     * \return 0 on success, also if there was nothing to remove; 1 for invalid
     *         arguments; 2 if memory ran out (euclidean_distance() ends the
     *         process instead)
     */
    int CAT_DuraRemove(float *label, const float *src, const float *pos,
                       const unsigned char *mask, const unsigned char *region,
                       const int dims[3], const double voxelsize[3], const float *tpl,
                       const int tdims[3], const double t_world2vox[16],
                       unsigned char *removed, CAT_DuraResult *res);

    /**
     * \brief What CAT_DuraRim() found.
     */
    typedef struct
    {
        double levels[3]; /**< median intensity of CSF, GM and WM; 0 if one of
                               them has too few voxels */
        double ml;        /**< volume of the rim */
        int skipped;      /**< 1: too few voxels of a tissue, or the contrast
                               between CSF and GM is too low for the rule */
    } CAT_DuraRimResult;

    /**
     * \brief Find the rim of dura that a skull-strip leaves outside the CSF.
     *
     * One or two voxels as bright as grey matter on the outer side of the
     * CSF, most of it over the vertex and along the falx.  The label map calls
     * them CSF, so they do not reach the surfaces, but they count for the CSF
     * and the intracranial volume.  This is the rule of T1Prep (dura.py).
     *
     * On a grid of about 1 mm a voxel is dura if it is brighter than the
     * middle between CSF and grey matter, more than 1 mm away from the brain
     * tissue, and at most 4 mm from the edge of the brain and closer to that
     * than to the tissue: there is CSF between the two, and it lies on the
     * outer side of it.  What lies outside of a dura voxel within 2 mm goes
     * with it, the CSF below stays, and so does all tissue.  The edge is then
     * placed on the grid of the image.
     *
     * The threshold needs a contrast between CSF and grey matter.  If it is
     * less than 0.35 of that between CSF and white matter nothing is removed.
     *
     * \param src       (in)  bias-corrected image, not above 0 outside of the
     *                        brain; x fastest
     * \param label     (in)  label map: 0 background, 1 CSF, 2 GM, 3 WM
     * \param dims      (in)  {nx, ny, nz}
     * \param voxelsize (in)  voxel size in mm
     * \param rim       (out) 1 in the voxels of the rim, 0 elsewhere
     * \param res       (out) optional (NULL): summary
     * \return 0 on success, also if there is no rim; 1 for invalid arguments;
     *         2 if memory ran out (euclidean_distance() ends the process
     *         instead)
     */
    int CAT_DuraRim(const float *src, const float *label, const int dims[3],
                    const double voxelsize[3], unsigned char *rim, CAT_DuraRimResult *res);

#ifdef __cplusplus
}
#endif

#endif
