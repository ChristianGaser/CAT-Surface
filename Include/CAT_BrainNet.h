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
#include "CAT_UnifiedSeg.h"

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

/** Volume in ml of a brain mask on the templates under CAT_BrainNetAffine():
    the mean of T1Prep's registration over 12 brains
    (tests/brainnet_reference/fit_size.py).  The segmentation networks know
    brains of this size: with those 5% larger along every axis they find 4%
    less white matter. */
#define CAT_BRAINNET_BRAIN_ML 1813.0
/** Bounds of the factor along every axis that gives the mask this volume (0.93
    to 0.99 in those brains).  Beyond them the mask is wrong or the image cuts
    the brain, and its volume says nothing about the size of the brain. */
#define CAT_BRAINNET_SCALE_MIN 0.88
#define CAT_BRAINNET_SCALE_MAX 1.05

    /**
     * \brief Register an image for the segmentation networks.
     *
     * The affine registration of the unified segmentation, on the whole head
     * and with the settings of CAT_Segment(), followed by one zoom about the
     * centre of the brain that gives the brain mask the size T1Prep's own
     * registration gives it (CAT_BRAINNET_BRAIN_ML).  T1Prep registers the
     * stripped brain to a tighter template and leaves brains about 5% smaller
     * along every axis, which the networks were made for.
     *
     * \param img       (in)  image as it came, with the head, x fastest;
     *                        voxels that are not finite count as 0
     * \param dims      (in)  its dimensions
     * \param mat       (in)  its voxel-to-world matrix (row-major, 0-based)
     * \param mask      (in)  brain mask on its grid, from CAT_BrainNetStrip()
     * \param templates (in)  the six-class templates of CAT_UnifiedSeg()
     * \param tdims     (in)  their dimensions
     * \param tmat      (in)  their voxel-to-world matrix
     * \param n_threads (in)  worker threads; <= 0: the library default
     * \param affine    (out) from image to template millimetres, row-major
     * \param unzoomed  (out) optional (NULL): the same without the zoom, for
     *                        what is matched to the templates themselves, such
     *                        as the shooting
     * \param scale     (out) optional (NULL): the factor of the zoom; one of
     *                        its bounds if the mask asks for more
     * \return 0 on success, 1 for invalid arguments, 2 if memory ran out, 3
     *         if the registration failed, 4 if the mask is empty
     */
    int CAT_BrainNetAffine(const float *img, const int dims[3], const double mat[16],
                           const unsigned char *mask,
                           const float *const templates[CAT_SHOOT_NTEMPLATES],
                           const int tdims[3], const double tmat[16], int n_threads,
                           double affine[16], double unzoomed[16], double *scale);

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
     * The networks need an image without a strong bias field.  It is estimated
     * from their own segmentation (CAT_UnifiedSegBias()): the label map of the
     * first network says where white matter is, all networks then see the
     * corrected image, and the final label map gives the field of bias.
     *
     * A port of T1Prep's stages/segmentation.py, whose result it gives up to
     * the last digits for the same image; T1Prep corrects the bias otherwise.
     *
     * \param brain     (in)  skull-stripped image on the working grid, x
     *                        fastest and with its axes towards right, anterior
     *                        and superior; 0 outside the brain
     * \param mask      (in)  optional (NULL): the label is 0 where it is 0
     * \param dims      (in)  its dimensions, those of the working grid
     * \param vx        (in)  its voxel size in mm
     * \param biasfwhm  (in)  smoothness of the bias field as a FWHM in mm
     *                        (CAT_USEG_LABEL_FWHM); 0: brain is corrected
     *                        already
     * \param n_threads (in)  worker threads of the bias correction; <= 0: the
     *                        library default
     * \param net       (in)  runs the networks
     * \param label     (out) label map with partial volumes: 0 background, 1
     *                        CSF, 2 GM, 3 WM
     * \param bias      (out) optional (NULL): the bias field, which brain is to
     *                        be multiplied by; 1 with biasfwhm 0
     * \return 0 on success, 1 for invalid arguments, 2 if memory ran out, 3
     *         if a network failed, 4 if there is no brain in the image
     */
    int CAT_BrainNetSegment(const float *brain, const unsigned char *mask, const int dims[3],
                            const double vx[3], double biasfwhm, int n_threads,
                            const CAT_Net *net, float *label, float *bias);

#ifdef __cplusplus
}
#endif

#endif
