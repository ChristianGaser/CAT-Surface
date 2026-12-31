/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Quality of a T1-weighted image, measured with its segmentation: noise, bias
 * field, contrast and resolution, each with a mark, and the ratings IQR and SIQR of
 * CAT12.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_IMAGE_QA_H_
#define _CAT_IMAGE_QA_H_

#include <stdio.h>

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief The measures of CAT_ImageQA().
     */
    typedef enum
    {
        CAT_QA_NCR,      /**< noise to contrast: the median of the local standard
                              deviation in white matter, or in CSF if it is lower
                              there, in voxels of about 2 mm, over the smallest
                              step between two tissues */
        CAT_QA_ICR,      /**< inhomogeneity to contrast: the standard deviation of
                              the bias field, 1 in white matter, over the contrast */
        CAT_QA_CONTRAST, /**< the smallest step between two tissues as a share of
                              the brightest one; 1/3 is best */
        CAT_QA_RES_RMS,  /**< voxel size in mm: root of the mean square of the three */
        CAT_QA_RES_ECR,  /**< effective resolution: how blurred the border of white
                              matter is, 0 for a sharp image */
        CAT_QA_FEC,      /**< Euler characteristic of the white matter in the image */
        CAT_QA_N         /**< their number */
    } CAT_ImageQAMeasure;

    /**
     * \brief Measures and marks of an image; NAN for what could not be measured.
     */
    typedef struct
    {
        double value[CAT_QA_N]; /**< the measures */
        double mark[CAT_QA_N];  /**< their marks: 1 excellent, 6 very poor; less than 1
                                     if better than the best of the scale, at most
                                     10.5 */
        double iqr;             /**< image quality rating: the marks of noise and voxel
                                     size, combined so that the worse one prevails */
        double siqr;            /**< structural rating: with the effective resolution and
                                     the Euler characteristic too */
    } CAT_ImageQAResult;

    /**
     * \brief Measure the quality of a T1-weighted image and rate it.
     *
     * The measures and marks are those of CAT12 (cat_vol_qa201901x.m, its default,
     * and cat_vol_qa.m): on 26 images the IQR of the two differs by at most 0.02 and
     * the SIQR by 0.12 (scans of 0.6 to 1 mm at 3 and 7 T, simulations with a noise of
     * up to 25 %, slices of 2.5 mm).  They are taken in voxels of 1 mm if the image has
     * smaller ones, in RAS order, so that they do not depend on how the image is
     * stored.  The image is divided by a bias field estimated in white matter first,
     * whose variation is one of the measures.
     *
     * Only one thread may call it at a time: genus0 keeps its state in static variables.
     *
     * \param image     (in)  the image as it came, neither denoised nor
     *                        bias-corrected; x fastest
     * \param label     (in)  its label map: 0 background, 1 CSF, 2 GM, 3 WM, partial
     *                        volumes in between
     * \param dims      (in)  {nx, ny, nz}, each at least 2
     * \param mat       (in)  voxel-to-world matrix (row-major, 0-based)
     * \param voxelsize (in)  voxel size in mm
     * \param res       (out) measures and marks; NAN where there is too little tissue
     * \return 0 on success, 1 for invalid arguments
     */
    int CAT_ImageQA(const float *image, const float *label, const int dims[3],
                    const double mat[16], const double voxelsize[3], CAT_ImageQAResult *res);

    /**
     * \brief Write the measures and their marks as a JSON object.
     *
     * {"NCR": {"value": 0.0412, "mark": 1.67}, ..., "IQR": {"value": 1.88, "grade":
     * "A"}, "SIQR": ...}, with null for what could not be measured.
     *
     * \param fp  (in) file, open for writing
     * \param res (in) result of CAT_ImageQA()
     */
    void CAT_ImageQAWriteJson(FILE *fp, const CAT_ImageQAResult *res);

#ifdef __cplusplus
}
#endif

#endif
