/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * The working grid of the segmentation: a fine grid in template space on
 * which an image is segmented, and the resampling onto it and back.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_SEGMENT_GRID_H_
#define _CAT_SEGMENT_GRID_H_

#include <stddef.h>

#ifdef __cplusplus
extern "C"
{
#endif

/** Most voxels a working grid may have.  T1Prep's grid of 0.5 mm has
    4.7 * 10^7; the segmentation needs about 110 bytes per voxel. */
#define CAT_SEGMENT_GRID_MAX ((size_t)1 << 28)

/** Kernels of CAT_SegmentGridSample(). */
#define CAT_GRID_NEAREST 0 /**< the nearest voxel, 0 outside the volume */
#define CAT_GRID_LINEAR 1  /**< trilinear, 0 outside the volume */
#define CAT_GRID_CLAMP 2   /**< trilinear; a position outside the volume takes
                                the value at the nearest point of its border */

    /**
     * \brief The working grid of a template series.
     *
     * The grid covers the box between the centres of the corner voxels of the
     * templates, with an integer number of voxels per axis: the number of
     * template voxels times the ratio of the voxel sizes.  Its axes run
     * towards right, anterior and superior, whatever the storage order of
     * the templates.  For CAT's templates of 113 x 137 x 113 voxels of
     * 1.5 mm and vox 0.5 this is T1Prep's working grid (deepmriprep's affine
     * template): 339 x 411 x 339 voxels of 168/338, 204/410 and 168/338 mm.
     *
     * \param tdims (in)  template dimensions, each at least 2
     * \param tmat  (in)  template voxel-to-world matrix (row-major, 0-based)
     * \param vox   (in)  voxel size in mm, at most that of the templates
     * \param gdims (out) dimensions of the grid
     * \param gmat  (out) its voxel-to-world matrix
     * \param gvox  (out) its voxel size in mm
     * \return 0 on success, 1 for invalid arguments or a grid of more than
     *         CAT_SEGMENT_GRID_MAX voxels
     */
    int CAT_SegmentGridTemplate(const int tdims[3], const double tmat[16], double vox,
                                int gdims[3], double gmat[16], double gvox[3]);

    /**
     * \brief How the axes of a volume have to be permuted and mirrored to run
     *        towards right, anterior and superior.
     *
     * \param mat   (in)  voxel-to-world matrix (row-major, 0-based)
     * \param dims  (in)  dimensions
     * \param perm  (out) perm[k] is the storage axis that becomes axis k
     * \param flip  (out) 1: that axis is mirrored
     * \param rdims (out) dimensions after reordering
     * \param rmat  (out) voxel-to-world matrix after reordering
     * \return 0 on success, 1 if the matrix is singular or not finite
     */
    int CAT_SegmentGridRas(const double mat[16], const int dims[3], int perm[3], int flip[3],
                           int rdims[3], double rmat[16]);

    /**
     * \brief Reorder a volume as CAT_SegmentGridRas() says, or back.
     *
     * \param in      (in)  volume, x fastest: in storage order, or with
     *                      inverse in RAS order
     * \param dims    (in)  dimensions in storage order
     * \param perm    (in)  see CAT_SegmentGridRas()
     * \param flip    (in)  see CAT_SegmentGridRas()
     * \param inverse (in)  1: from RAS order to storage order
     * \param size    (in)  bytes per voxel
     * \param out     (out) the reordered volume; not in itself
     */
    void CAT_SegmentGridReorder(const void *in, const int dims[3], const int perm[3],
                                const int flip[3], int inverse, size_t size, void *out);

    /**
     * \brief Voxel-to-voxel matrix between two grids under an affine
     *        registration: mat_a^-1 affine^-1 mat_b.
     *
     * \param mat_a  (in)  voxel-to-world matrix of the image
     * \param affine (in)  image-to-template world mapping
     * \param mat_b  (in)  voxel-to-world matrix of a grid in template space
     * \param b2a    (out) from a voxel of the grid to a voxel of the image
     * \param a2b    (out) its inverse
     * \return 0 on success, 1 for a singular matrix
     */
    int CAT_SegmentGridMap(const double mat_a[16], const double affine[16],
                           const double mat_b[16], double b2a[16], double a2b[16]);

    /**
     * \brief Resample a volume through a voxel-to-voxel matrix.
     *
     * \param in     (in)  volume, x fastest
     * \param idims  (in)  its dimensions, each at least 2
     * \param o2i    (in)  from a voxel of the output to a voxel of the input
     *                     (row-major, 0-based)
     * \param kernel (in)  CAT_GRID_*; with CAT_GRID_LINEAR an output voxel
     *                     beside one that is not finite is not finite
     * \param odims  (in)  dimensions of the output
     * \param out    (out) odims
     */
    void CAT_SegmentGridSample(const float *in, const int idims[3], const double o2i[16],
                               int kernel, const int odims[3], float *out);

    /**
     * \brief Bring an image onto the working grid.
     *
     * Quadratic B-spline interpolation (bspline_sample() with its prefilter),
     * as T1Prep resamples the scan.  Voxels without data (0) keep a
     * coefficient of 0, and a grid voxel whose nearest image voxel holds no
     * data in valid is 0: the spline runs out over a voxel and a half beside
     * the last voxel with data, which on a skull-stripped image is a rim
     * darker than CSF.
     *
     * \param img   (in)  image, x fastest; every voxel finite
     * \param valid (in)  optional (NULL: img): the image that says where
     *                    there is data (not 0) -- the one a filter was
     *                    applied to
     * \param dims  (in)  dimensions of both, each at least 2
     * \param g2i   (in)  from a voxel of the grid to a voxel of the image
     * \param gdims (in)  dimensions of the grid
     * \param out   (out) gdims
     * \return 0 on success, 2 if memory ran out (bspline_sample() ends the
     *         process if its own does)
     */
    int CAT_SegmentGridImage(const float *img, const float *valid, const int dims[3],
                             const double g2i[16], const int gdims[3], float *out);

    /**
     * \brief Product of two affine matrices, C = A B.
     *
     * \param A (in)  row-major 4x4 matrix
     * \param B (in)  row-major 4x4 matrix
     * \param C (out) their product; may be A or B
     */
    void CAT_AffineMul(const double A[16], const double B[16], double C[16]);

    /**
     * \brief Determinant of the linear part of an affine matrix.
     *
     * \param m (in) row-major 4x4 matrix
     * \return the determinant: the change of volume, negative for a mirror
     *         image
     */
    double CAT_AffineDet(const double m[16]);

#ifdef __cplusplus
}
#endif

#endif
