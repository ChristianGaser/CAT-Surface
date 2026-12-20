/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Reading and writing the volumes of the segmentation tools
 * (CAT_VolUnifiedSeg, CAT_VolPartition, CAT_VolSegment): template series,
 * atlases, class maps, deformations and resampled hemisphere maps.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_SEGMENT_IO_H_
#define _CAT_SEGMENT_IO_H_

#include "CAT_NiftiLib.h"

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief The voxel-to-world matrix of a header, row-major in double.
     *
     * \param nii (in)  header
     * \param M   (out) its sto_xyz
     */
    void CAT_SegmentIOMatrix(const nifti_image *nii, double M[16]);

    /**
     * \brief Read a volume, or a file of several, in single precision.
     *
     * \param file (in)  NIfTI file
     * \param dims (out) {nx, ny, nz}
     * \param nvol (out) optional (NULL): number of volumes in the file
     * \param hdr  (out) optional (NULL): its header; free it with
     *                   nifti_image_free()
     * \return the data, volume after volume and x fastest (free() it), or
     *         NULL, with a message on stderr, if the file cannot be read
     */
    float *CAT_SegmentIORead(const char *file, int dims[3], int *nvol, nifti_image **hdr);

    /**
     * \brief Name of the k-th template of the series a single name stands
     *        for.
     *
     * The last "_0_" of the name becomes "_k_" (Template_0_GS.nii ->
     * Template_3_GS.nii); a comma in it is part of the path.
     *
     * \param first (in) the name of template 0
     * \param k     (in) index of the template, from 0 to 9
     * \return the name (free() it), or NULL if first holds no "_0_" or
     *         memory ran out
     */
    char *CAT_SegmentIOTemplateName(const char *first, int k);

    /**
     * \brief Name of the k-th template of a series.
     *
     * A single name stands for its series: the last "_0_" in it becomes
     * "_k_" (Template_0_GS.nii -> Template_3_GS.nii).  A comma-separated
     * list names every template itself.
     *
     * \param list (in) the name of template 0, or all names separated by
     *                  commas
     * \param k    (in) index of the template, from 0
     * \return the name (free() it), or NULL if the single name holds no
     *         "_0_", the list is too short, or memory ran out
     */
    char *CAT_SegmentIOSeriesName(const char *list, int k);

    /**
     * \brief The CAT series beside a six-class one.
     *
     * Template_0_GS_6class.nii -> Template_0_GS.nii, if that file exists:
     * the templates CAT's own shooting uses, for the deformation that
     * CAT_UnifiedSegEx() returns.
     *
     * \param first (in) name of template 0 of the six-class series
     * \return the name (free() it), or NULL if first holds no "_GS_6class"
     *         or the file cannot be opened
     */
    char *CAT_SegmentIOGsBeside(const char *first);

    /**
     * \brief Read a label atlas as unsigned 16-bit labels.
     *
     * \param file      (in)  NIfTI file
     * \param adims     (out) its dimensions
     * \param world2vox (out) optional (NULL): row-major matrix from mm to
     *                        its voxels (0-based), sto_ijk of the header
     * \return the labels, rounded, 0 for values outside 1..65535 (free()
     *         them), or NULL, with a message on stderr, if the file cannot
     *         be read or memory ran out
     */
    unsigned short *CAT_SegmentIOReadAtlas(const char *file, int adims[3],
                                           double world2vox[16]);

    /**
     * \brief Write volumes of bytes with a scaling of 1/255.
     *
     * \param file (in) output file
     * \param data (in) nvol volumes of dims, one after the other
     * \param dims (in) {nx, ny, nz}
     * \param nvol (in) number of volumes; more than one gives a 4-D file
     * \param hdr  (in) header that gives the grid
     * \return 0 on success, 1 on failure
     */
    int CAT_SegmentIOWriteBytes(const char *file, unsigned char *data, const int dims[3],
                                int nvol, const nifti_image *hdr);

    /**
     * \brief Write a deformation in SPM's y_ layout (x, y, z, 1, 3), in mm.
     *
     * \param file (in) output file
     * \param vox  (in) 3 volumes of dims: for every voxel of the grid a
     *                  position in voxels (0-based) of the other grid; NaN
     *                  stays NaN
     * \param dims (in) {nx, ny, nz} of the grid
     * \param vmat (in) voxel-to-world matrix of the other grid, which turns
     *                  the positions into mm
     * \param grid (in) header of the grid the field lies on
     * \return 0 on success, 1 on failure
     */
    int CAT_SegmentIOWriteDeformation(const char *file, const float *vox, const int dims[3],
                                      const double vmat[16], const nifti_image *grid);

    /**
     * \brief Write a map that lies on a sub-lattice of a volume.
     *
     * Such as the hemisphere maps of CAT_PartitionResample(): the header is
     * that of the volume with its sform (and its qform, if it has one)
     * multiplied by the map from the voxels of the lattice to those of the
     * volume.  A volume that has neither gets an sform, since voxel sizes
     * alone cannot say where the lattice starts.
     *
     * \param file  (in) output file
     * \param map   (in) the map, x fastest
     * \param odims (in) its dimensions
     * \param start (in) position of its first voxel in voxels of the volume
     * \param step  (in) size of its voxels in voxels of the volume
     * \param vox   (in) size of its voxels in mm, for the header
     * \param hdr   (in) header of the volume
     * \return 0 on success, 1 on failure
     */
    int CAT_SegmentIOWriteLattice(const char *file, float *map, const int odims[3],
                                  const double start[3], const double step[3],
                                  const double vox[3], const nifti_image *hdr);

#ifdef __cplusplus
}
#endif

#endif
