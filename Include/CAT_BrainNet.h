/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * The network stages of T1Prep: what happens before, between and after the
 * networks of deepbet and deepmriprep (Lukas Fisch et al., MIT licence).  The
 * networks themselves are run by the caller (CAT_Net).
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_BRAINNET_H_
#define _CAT_BRAINNET_H_

#include "CAT_Net.h"

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief Skull-strip an image with deepbet's networks.
     *
     * The network "brain_extraction_bbox_model" finds the head on the whole
     * image at 128^3 voxels.  The network "brain_extraction_model" then sees
     * that box, 10% wider on every side, at 256^3 voxels, and gives the
     * probability of brain.  The mask is where it exceeds the threshold: the
     * largest component (26 neighbours), with its holes filled.
     *
     * A port of T1Prep's stages/skullstrip.py; with the same networks it
     * gives T1Prep's mask up to the rounding of the networks' input.  The
     * image may have any orientation and voxel size.
     *
     * \param img       (in)  image, x fastest; voxels that are not finite
     *                        count as 0
     * \param dims      (in)  its dimensions
     * \param mat       (in)  its voxel-to-world matrix (row-major, 0-based)
     * \param threshold (in)  probability above which a voxel is brain (0.5
     *                        in T1Prep)
     * \param net       (in)  runs the two networks
     * \param mask      (out) 1 in the brain, 0 elsewhere, on the grid of img
     * \param prob      (out) optional (NULL): probability of brain, 0
     *                        outside the box
     * \return 0 on success, 1 for invalid arguments, 2 if memory ran out, 3
     *         if a network failed, 4 if there is no head or no brain in the
     *         image
     */
    int CAT_BrainNetStrip(const float *img, const int dims[3], const double mat[16],
                          double threshold, const CAT_Net *net, unsigned char *mask,
                          float *prob);

/** Dimensions of T1Prep's working grid, the only one CAT_BrainNetSegment()
    takes: what CAT_SegmentGridTemplate() makes of CAT's 1.5 mm templates at
    0.5 mm. */
#define CAT_BRAINNET_NX 339
#define CAT_BRAINNET_NY 411
#define CAT_BRAINNET_NZ 339

    /**
     * \brief Segment a brain on the working grid with deepmriprep's networks.
     *
     * The network "segmentation_model" gives a label map of the whole brain
     * at 1.5 times the voxel size.  The 18 networks
     * "segmentation_patch_<i>_model" refine it on 27 overlapping patches of
     * 128^3 voxels, from the image and that label map; the last nine patches
     * are the first nine on the other side of the brain, which their networks
     * see mirrored.  Gaussian weights blend the patches.  Holes in the brain
     * become CSF.
     *
     * A port of T1Prep's stages/segmentation.py, whose result it gives up to
     * the last digits.
     *
     * \param brain (in)  skull-stripped image on the working grid, bias
     *                    corrected, x fastest and with its axes towards
     *                    right, anterior and superior; 0 outside the brain
     * \param mask  (in)  optional (NULL): the label is 0 where it is 0
     * \param dims  (in)  its dimensions, those of the working grid
     * \param net   (in)  runs the networks
     * \param label (out) label map with partial volumes: 0 background, 1 CSF,
     *                    2 GM, 3 WM
     * \return 0 on success, 1 for invalid arguments, 2 if memory ran out, 3
     *         if a network failed, 4 if there is no brain in the image
     */
    int CAT_BrainNetSegment(const float *brain, const unsigned char *mask, const int dims[3],
                            const CAT_Net *net, float *label);

#ifdef __cplusplus
}
#endif

#endif
