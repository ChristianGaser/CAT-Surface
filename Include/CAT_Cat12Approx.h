/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * C ports of cat_vol_approx of CAT12 and of the parts of cat_vol_resize and
 * cat_vol_median3 it uses (Robert Dahnke, Christian Gaser).  They follow the
 * MATLAB originals step by step and are not interchangeable with libCAT's
 * vol_approx() and median3().
 *
 * All volumes are stored in MATLAB order (x fastest) with dims {nx, ny, nz}.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_CAT12APPROX_H_
#define _CAT_CAT12APPROX_H_

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief Mean of the non-zero voxels in blocks of ss voxels.
     *
     * cat_vol_resize(Y, 'reduceV', vx, res, minsize, 'meanm'): the block size
     * is the largest that keeps the voxels at or below res and the volume at
     * minsize voxels or more.  An odd dimension is completed by repeating its
     * last plane; a block with fewer than max(2, mean(ss) / 2) non-zero
     * voxels is 0.
     *
     * \param Y       (in)  volume
     * \param dims    (in)  its dimensions
     * \param vx      (in)  its voxel size
     * \param res     (in)  voxel size to reduce to, in the units of vx
     * \param minsize (in)  smallest size of the result in voxels
     * \param ss      (out) block size per axis
     * \param rd      (out) dimensions of the result
     * \param vxr     (out) voxel size of the result
     * \return newly allocated volume of size rd; the caller frees it
     */
    float *cat12_vol_reduce(const float *Y, const int dims[3], const double vx[3], double res,
                            int minsize, int ss[3], int rd[3], double vxr[3]);

    /**
     * \brief Bring a block-reduced volume back to the full grid, trilinearly.
     *
     * cat_vol_resize(Yr, 'dereduceV', res): every voxel is sampled at its
     * centre in the reduced grid, with the border values continued outwards.
     *
     * \param R    (in)  reduced volume
     * \param rd   (in)  its dimensions
     * \param ss   (in)  block size per axis, as cat12_vol_reduce() returned it
     * \param dims (in)  dimensions of the full grid
     * \param out  (out) volume on the full grid
     */
    void cat12_vol_dereduce(const float *R, const int rd[3], const int ss[3], const int dims[3],
                            float *out);

    /**
     * \brief The 3x3x3 "median" of cat_vol_median3.
     *
     * Of the n neighbours inside the volume, sorted: the mean of the values
     * at floor(n / 2) and ceil(n / 2), counted from 0 -- for the 27 voxels of
     * a full neighbourhood the mean of the 14th and 15th smallest, not the
     * 14th.
     *
     * \param D  (in/out) volume, filtered in place
     * \param Bi (in)     voxels to filter (non-zero), NULL for all
     * \param d  (in)     dimensions
     */
    void cat12_vol_median3(float *D, const unsigned char *Bi, const int d[3]);

    /**
     * \brief Fill the gaps of a sparse field as cat_vol_approx(T) of CAT12.
     *
     * The 'nn' method of cat_vol_approx2479 with its defaults (voxel size 1,
     * resolution 4), which cat_vol_approx runs whatever method is asked for.
     * On a grid four times coarser the mean of the given voxels is continued
     * to its nearest neighbours, smoothed outside the hull of the data (a
     * closing by 20 voxels of a mask reduced once more), and passed through
     * Laplace and median filters that also act on the given voxels: the
     * result is a smooth field in which neighbouring tissues mix, not an
     * interpolation that keeps the data.  Everything is counted in voxels,
     * so the smoothness in mm follows the voxel size.
     *
     * \param T (in/out) field with 0 for missing values, filled in place
     * \param d (in)     dimensions
     * \return 0 on success, 1 if no value is left on the coarse grid
     */
    int cat12_vol_approx(float *T, const int d[3]);

#ifdef __cplusplus
}
#endif

#endif
