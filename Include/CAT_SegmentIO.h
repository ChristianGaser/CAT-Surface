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

#include <stdio.h>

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
     * Values that are not finite are read as 0 (the NIfTI library replaces
     * them).  A file that holds fewer voxels than its header says is an
     * error.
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
     * \brief Where the file name of a path starts, behind the last / or \.
     *
     * \param path (in) path of a file
     * \return pointer into path
     */
    const char *CAT_SegmentIOFilePart(const char *path);

    /**
     * \brief Take a list of NIfTI files, separated by commas, apart.
     *
     * A comma may also belong to a path: a name ends at the first comma that
     * makes it the name of a NIfTI file.
     *
     * \param list  (in/out) the list; every name in it is ended by 0
     * \param names (out)    the names, pointers into list
     * \param max   (in)     most names that fit
     * \return their number, 0 for an empty list; -1, with a message on
     *         stderr, if there are more than max or one is no NIfTI file
     */
    int CAT_SegmentIOSplitFiles(char *list, const char *names[], int max);

    /**
     * \brief Name of the k-th template of the series a single name stands
     *        for.
     *
     * The last "_0_" of the file name becomes "_k_" (Template_0_GS.nii ->
     * Template_3_GS.nii); the folders of the path are left alone, and a
     * comma is part of the path.
     *
     * \param first (in) the name of template 0
     * \param k     (in) index of the template, from 0 to 9
     * \return the name (free() it), or NULL if the file name holds no
     *         "_0_", k is not 0 to 9, or memory ran out
     */
    char *CAT_SegmentIOTemplateName(const char *first, int k);

    /**
     * \brief Name of the k-th template of a series.
     *
     * A single name stands for its series: the last "_0_" of its file name
     * becomes "_k_" (Template_0_GS.nii -> Template_3_GS.nii), for k up to
     * 9.  A comma-separated list names every template itself -- unless a
     * file of exactly that name exists: then the commas belong to the path
     * and it is a single name.
     *
     * \param list (in) the name of template 0, or all names separated by
     *                  commas
     * \param k    (in) index of the template, from 0
     * \return the name (free() it), or NULL if the single name holds no
     *         "_0_", the list is too short or has an empty entry, or memory
     *         ran out
     */
    char *CAT_SegmentIOSeriesName(const char *list, int k);

    /**
     * \brief The CAT series beside a six-class one.
     *
     * Template_0_GS_6class.nii -> Template_0_GS.nii, if that file exists:
     * the templates CAT's own shooting uses, for the deformation that
     * CAT_UnifiedSegEx() returns.  The last "_GS_6class" of the file name
     * is replaced; the folders of the path are left alone.
     *
     * \param first (in) name of template 0 of the six-class series
     * \return the name (free() it), or NULL if the file name holds no
     *         "_GS_6class" or no "_0_", without which it names no series, or
     *         the file cannot be opened
     */
    char *CAT_SegmentIOGsBeside(const char *first);

    /**
     * \brief Read the templates of a series and check that they share a grid.
     *
     * The names come from one string (a series by "_0_" or a list separated
     * by commas, see CAT_SegmentIOSeriesName()) or from a list of all of
     * them.  Every template must hold between nmin and nmax volumes and lie
     * on the grid of the first one: the same dimensions and the same
     * voxel-to-world matrix within 1e-3.  A message says what is wrong.
     *
     * \param names     (in)  one name, or the count names of the series
     * \param nnames    (in)  1 or count
     * \param count     (in)  number of templates of the series, 1 to 10
     * \param nmin      (in)  fewest volumes a template may hold
     * \param nmax      (in)  most volumes it may hold; 0: no limit
     * \param tpl       (out) the count templates, each of nvol volumes in
     *                        single precision (free() them); all NULL on
     *                        failure
     * \param tdims     (in/out) dimensions of the series; with same_grid the
     *                        grid the series has to lie on
     * \param tmat      (in/out) its voxel-to-world matrix, row-major; as
     *                        tdims
     * \param hdr       (out) optional (NULL) header of the first template
     *                        (nifti_image_free() it); NULL on failure
     * \param same_grid (in)  nonzero: tdims and tmat are given, and the
     *                        first template is compared with them too
     * \param what      (in)  optional (NULL): prints "<what> level k: name"
     *                        for every template read
     * \return 0, or 1 (a name is missing, a file cannot be read, has the
     *         wrong number of volumes or lies on another grid)
     */
    int CAT_SegmentIOReadSeries(const char *const names[], int nnames, int count, int nmin,
                                int nmax, const float *tpl[], int tdims[3], double tmat[16],
                                nifti_image **hdr, int same_grid, const char *what);

    /**
     * \brief Whether two volumes lie on the same voxel grid.
     *
     * Equal dimensions are not enough: a mask or an atlas stored in another
     * orientation has them too, and would be applied to the wrong voxels.
     * Where both headers carry an orientation (sform or qform), the eight
     * corners of the volume must lie within half of the smallest voxel edge
     * of each other in world space, which tolerates the rounding of a
     * header that another program wrote and refuses flips, permutations
     * and shifts.  A header without any orientation cannot be compared and
     * passes.
     *
     * \param a (in) header of one volume, as read_nifti_float() returns it
     * \param b (in) header of the other
     * \return 0 if the grids agree, 1 if the dimensions differ, 2 if the
     *         orientations differ
     */
    int CAT_SegmentIOSameGrid(const nifti_image *a, const nifti_image *b);

    /**
     * \brief Voxel sizes of a header in mm: the absolute values of its
     *        pixdim.
     *
     * The unified segmentation takes its lengths and volumes from the
     * orientation matrix, the stages after it from these voxel sizes.
     * Where the two differ by more than 1% along an axis the header
     * contradicts itself and a warning is printed, since volumes in ml then
     * depend on which one a stage reads.
     *
     * \param hdr (in)  header, as read_nifti_float() returns it
     * \param vox (out) voxel sizes in mm
     * \return 0, or 1 if the orientation matrix says other voxel sizes (the
     *         warning is printed on stderr)
     */
    int CAT_SegmentIOVoxelSize(const nifti_image *hdr, double vox[3]);

    /**
     * \brief Make the header of an input describe data derived from it.
     *
     * The display range and the slice timing of the input say nothing
     * about a label map, a deformation or a map on another lattice: a label
     * map of 0 to 3 with the cal_max of 4095 of its T1 image is black in a
     * viewer that honours it, and slice_end can lie beyond the slices of a
     * resampled map.  Both are cleared, which leaves the range to the
     * viewer.
     *
     * \param hdr (in/out) header that the outputs will be written with
     */
    void CAT_SegmentIODerivedHeader(nifti_image *hdr);

    /**
     * \brief Whether an output file can be written, asked before the work.
     *
     * The tools write their outputs after a computation of a minute: a
     * missing folder or a name without a NIfTI extension should stop them
     * before it.  For a NIfTI name the extension is checked as the writers
     * check it and the files (both of a pair) are opened for appending; any
     * other name is opened for appending.  No existing file is changed, and
     * a file the test had to create is removed again.
     *
     * \param file  (in) output file
     * \param nifti (in) 1: a NIfTI volume, 0: any other file (a JSON
     *                   report)
     * \return 0 if it can be written, 1 otherwise, with a message on stderr
     */
    int CAT_SegmentIOCheckOutput(const char *file, int nifti);

    /**
     * \brief Read an inverse deformation that lies on the grid of an image.
     *
     * The file is what -iy of CAT_VolUnifiedSeg writes: three volumes on the
     * grid of the image with the position of every voxel in template space
     * in mm.  A voxel without a position is NaN in the file, which the
     * reader returns as 0, i.e. as the origin of the template; such voxels
     * (all three coordinates exactly 0) are made NaN again, which the atlas
     * samplers take as "outside".
     *
     * \param file (in) NIfTI file with three volumes
     * \param ref  (in) header of the image whose grid it must lie on
     *                  (CAT_SegmentIOSameGrid())
     * \param name (in) name of that image, for the message
     * \return the three volumes (free() them), or NULL with a message on
     *         stderr: the file cannot be read, does not hold three volumes
     *         or lies on another grid
     */
    float *CAT_SegmentIOReadInverseDeformation(const char *file, const nifti_image *ref,
                                               const char *name);

    /**
     * \brief Read an atlas with values such as probabilities.
     *
     * \param file      (in)  NIfTI file
     * \param adims     (out) its dimensions
     * \param world2vox (out) optional (NULL): row-major matrix from mm to
     *                        its voxels (0-based), sto_ijk of the header.  A
     *                        warning is printed if the header has neither
     *                        sform nor qform, since the atlas cannot be
     *                        placed then
     * \return the values (free() them), or NULL, with a message on stderr,
     *         if the file cannot be read
     */
    float *CAT_SegmentIOReadMap(const char *file, int adims[3], double world2vox[16]);

    /**
     * \brief Read a label atlas as unsigned 16-bit labels.
     *
     * \param file      (in)  NIfTI file
     * \param adims     (out) its dimensions
     * \param world2vox (out) as CAT_SegmentIOReadMap()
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
     * \return 0 on success, 1 on failure (also for a name without a NIfTI
     *         extension, as write_nifti_float() refuses it)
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
     * \return 0 on success, 1 on failure (also for a name without a NIfTI
     *         extension, as write_nifti_float() refuses it)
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

    /**
     * \brief Write a string as JSON, in quotes and with the characters escaped
     *        that JSON does not take as they are.
     *
     * \param fp (in) open file
     * \param s  (in) the string
     */
    void CAT_SegmentIOJsonText(FILE *fp, const char *s);

#ifdef __cplusplus
}
#endif

#endif
