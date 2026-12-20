/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Reading and writing the volumes of the segmentation tools.  See
 * CAT_SegmentIO.h.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_SegmentIO.h"

/**
 * \brief The voxel-to-world matrix of a header, row-major in double.
 *
 * \param nii (in)  header
 * \param M   (out) its sto_xyz
 */
void CAT_SegmentIOMatrix(const nifti_image *nii, double M[16])
{
    int r, c;

    for (r = 0; r < 4; r++)
        for (c = 0; c < 4; c++)
            M[4 * r + c] = (double)nii->sto_xyz.m[r][c];
}

/**
 * \brief Read a volume, or a file of several, in single precision.
 *
 * \param file (in)  NIfTI file
 * \param dims (out) {nx, ny, nz}
 * \param nvol (out) optional (NULL): number of volumes in the file
 * \param hdr  (out) optional (NULL): its header
 * \return the data, or NULL with a message on stderr
 */
float *CAT_SegmentIORead(const char *file, int dims[3], int *nvol, nifti_image **hdr)
{
    float *data = NULL;
    nifti_image *nii = read_nifti_float(file, &data, 0);

    if (!nii)
    {
        fprintf(stderr, "Error reading %s.\n", file);
        return NULL;
    }
    dims[0] = nii->nx;
    dims[1] = nii->ny;
    dims[2] = nii->nz;
    if (nvol)
        *nvol = (nii->nt > 1 ? nii->nt : 1) * (nii->nu > 1 ? nii->nu : 1) *
                (nii->nv > 1 ? nii->nv : 1) * (nii->nw > 1 ? nii->nw : 1);
    if (hdr)
        *hdr = nii;
    else
        nifti_image_free(nii);
    return data;
}

/**
 * \brief Name of the k-th template of the series a single name stands for.
 *
 * The last "_0_" of the name becomes "_k_"; a comma in it is part of the
 * path.
 *
 * \param first (in) the name of template 0
 * \param k     (in) index of the template, from 0 to 9
 * \return the name (free() it), or NULL if first holds no "_0_" or memory
 *         ran out
 */
char *CAT_SegmentIOTemplateName(const char *first, int k)
{
    const char *p = NULL, *q = first;
    char *name;

    while ((q = strstr(q, "_0_")) != NULL)
        p = q++;
    if (!p)
        return NULL;
    name = (char *)malloc(strlen(first) + 1);
    if (!name)
        return NULL;
    strcpy(name, first);
    name[p - first + 1] = (char)('0' + k);
    return name;
}

/**
 * \brief Name of the k-th template of a series.
 *
 * \param list (in) the name of template 0, or all names separated by commas
 * \param k    (in) index of the template, from 0
 * \return the name (free() it), or NULL if there is none
 */
char *CAT_SegmentIOSeriesName(const char *list, int k)
{
    const char *p = list, *q;
    char *name;
    int i;

    if (!strchr(list, ','))
        return CAT_SegmentIOTemplateName(list, k);
    for (i = 0; i < k; i++)
    {
        p = strchr(p, ',');
        if (!p)
            return NULL;
        p++;
    }
    q = strchr(p, ',');
    if (!q)
        q = p + strlen(p);
    name = (char *)malloc((size_t)(q - p) + 1);
    if (!name)
        return NULL;
    memcpy(name, p, (size_t)(q - p));
    name[q - p] = '\0';
    return name;
}

/**
 * \brief The CAT series beside a six-class one.
 *
 * \param first (in) name of template 0 of the six-class series
 * \return Template_0_GS of the same folder (free() it), or NULL if first
 *         holds no "_GS_6class" or the file cannot be opened
 */
char *CAT_SegmentIOGsBeside(const char *first)
{
    const char *p = strstr(first, "_GS_6class");
    char *name;
    FILE *fp;

    if (!p)
        return NULL;
    name = (char *)malloc(strlen(first) + 1);
    if (!name)
        return NULL;
    memcpy(name, first, (size_t)(p - first) + 3);
    strcpy(name + (p - first) + 3, p + strlen("_GS_6class"));
    fp = fopen(name, "rb");
    if (!fp)
    {
        free(name);
        return NULL;
    }
    fclose(fp);
    return name;
}

/**
 * \brief Read a label atlas as unsigned 16-bit labels.
 *
 * \param file      (in)  NIfTI file
 * \param adims     (out) its dimensions
 * \param world2vox (out) optional (NULL): sto_ijk of the header, row-major
 * \return the labels (free() them), or NULL with a message on stderr
 */
unsigned short *CAT_SegmentIOReadAtlas(const char *file, int adims[3], double world2vox[16])
{
    nifti_image *ahdr = NULL;
    float *a = CAT_SegmentIORead(file, adims, NULL, &ahdr);
    unsigned short *a16;
    size_t an, i;
    int r, c;

    if (!a)
        return NULL;
    an = (size_t)adims[0] * adims[1] * adims[2];
    a16 = (unsigned short *)malloc(sizeof(unsigned short) * an);
    if (!a16)
    {
        fprintf(stderr, "Memory allocation error reading %s.\n", file);
        free(a);
        nifti_image_free(ahdr);
        return NULL;
    }
    for (i = 0; i < an; i++)
        a16[i] = (a[i] > 0.0f && a[i] < 65535.5f) ? (unsigned short)floor(a[i] + 0.5f) : 0;
    free(a);
    if (world2vox)
        for (r = 0; r < 4; r++)
            for (c = 0; c < 4; c++)
                world2vox[4 * r + c] = (double)ahdr->sto_ijk.m[r][c];
    nifti_image_free(ahdr);
    return a16;
}

/**
 * \brief Write volumes of bytes with a scaling of 1/255.
 *
 * \param file (in) output file
 * \param data (in) nvol volumes of dims, one after the other
 * \param dims (in) {nx, ny, nz}
 * \param nvol (in) number of volumes
 * \param hdr  (in) header that gives the grid
 * \return 0 on success, 1 on failure
 */
int CAT_SegmentIOWriteBytes(const char *file, unsigned char *data, const int dims[3], int nvol,
                            const nifti_image *hdr)
{
    nifti_image *nim = nifti_copy_nim_info(hdr);

    if (!nim)
        return 1;
    nim->ndim = nim->dim[0] = (nvol > 1) ? 4 : 3;
    nim->nx = nim->dim[1] = dims[0];
    nim->ny = nim->dim[2] = dims[1];
    nim->nz = nim->dim[3] = dims[2];
    nim->nt = nim->dim[4] = nvol;
    nim->nu = nim->dim[5] = 1;
    nim->nv = nim->dim[6] = 1;
    nim->nw = nim->dim[7] = 1;
    nim->nvox = (size_t)dims[0] * dims[1] * dims[2] * nvol;
    nim->datatype = DT_UINT8;
    nim->nbyper = 1;
    nim->scl_slope = 1.0f / 255.0f;
    nim->scl_inter = 0.0f;
    nim->cal_min = 0.0f;
    nim->cal_max = 1.0f;
    if (nifti_set_filenames(nim, file, 0, 1) || !check_nifti_writable(nim))
    {
        nifti_image_free(nim);
        return 1;
    }
    nim->data = data;
    nifti_image_write(nim);
    nim->data = NULL; /* the caller's */
    nifti_image_free(nim);
    return 0;
}

/**
 * \brief Write a deformation in SPM's y_ layout (x, y, z, 1, 3), in mm.
 *
 * \param file (in) output file
 * \param vox  (in) 3 volumes of dims: positions in voxels of the other grid
 * \param dims (in) {nx, ny, nz} of the grid
 * \param vmat (in) voxel-to-world matrix of the other grid
 * \param grid (in) header of the grid the field lies on
 * \return 0 on success, 1 on failure
 */
int CAT_SegmentIOWriteDeformation(const char *file, const float *vox, const int dims[3],
                                  const double vmat[16], const nifti_image *grid)
{
    nifti_image *nim = nifti_copy_nim_info(grid);
    size_t n = (size_t)dims[0] * dims[1] * dims[2], i;
    float *mm;
    int j;

    if (!nim)
        return 1;
    mm = (float *)malloc(sizeof(float) * 3 * n);
    if (!mm)
    {
        nifti_image_free(nim);
        return 1;
    }
    for (i = 0; i < n; i++)
    {
        double a = vox[i], b = vox[n + i], c = vox[2 * n + i];

        for (j = 0; j < 3; j++)
            mm[j * n + i] = (float)(vmat[4 * j] * a + vmat[4 * j + 1] * b + vmat[4 * j + 2] * c +
                                    vmat[4 * j + 3]);
    }
    nim->ndim = nim->dim[0] = 5;
    nim->nx = nim->dim[1] = dims[0];
    nim->ny = nim->dim[2] = dims[1];
    nim->nz = nim->dim[3] = dims[2];
    nim->nt = nim->dim[4] = 1;
    nim->nu = nim->dim[5] = 3;
    nim->nv = nim->dim[6] = 1;
    nim->nw = nim->dim[7] = 1;
    nim->nvox = 3 * n;
    nim->datatype = DT_FLOAT32;
    nim->nbyper = 4;
    nim->scl_slope = 1.0f;
    nim->scl_inter = 0.0f;
    nim->intent_code = NIFTI_INTENT_VECTOR;
    if (nifti_set_filenames(nim, file, 0, 1) || !check_nifti_writable(nim))
    {
        free(mm);
        nifti_image_free(nim);
        return 1;
    }
    nim->data = mm;
    nifti_image_write(nim);
    nifti_image_free(nim); /* frees mm as nim->data */
    return 0;
}

/* The product a * b of two affine matrices. */
static mat44
mat44_product(mat44 a, mat44 b)
{
    mat44 c;
    int i, j, k;

    for (i = 0; i < 4; i++)
    {
        for (j = 0; j < 4; j++)
        {
            double sum = 0.0;

            for (k = 0; k < 4; k++)
                sum += (double)a.m[i][k] * (double)b.m[k][j];
            c.m[i][j] = (float)sum;
        }
    }
    return c;
}

/**
 * \brief Write a map that lies on a sub-lattice of a volume.
 *
 * The header is that of the volume with its sform (and its qform, if it has
 * one) multiplied by the map from the voxels of the lattice to those of the
 * volume.  A volume that has neither gets an sform, since voxel sizes alone
 * cannot say where the lattice starts.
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
                              const double start[3], const double step[3], const double vox[3],
                              const nifti_image *hdr)
{
    nifti_image *out = nifti_copy_nim_info(hdr);
    float dx, dy, dz;
    double ovox[3];
    int od[3], k, ok;
    mat44 A;

    if (!out)
        return 1;
    memset(&A, 0, sizeof(A));
    A.m[3][3] = 1.0f;
    for (k = 0; k < 3; k++)
    {
        A.m[k][k] = (float)step[k];
        A.m[k][3] = (float)start[k];
        ovox[k] = vox[k];
        od[k] = odims[k];
    }
    out->sto_xyz = mat44_product(hdr->sto_xyz, A);
    out->sto_ijk = nifti_mat44_inverse(out->sto_xyz);
    if (hdr->qform_code > 0)
    {
        out->qto_xyz = mat44_product(hdr->qto_xyz, A);
        out->qto_ijk = nifti_mat44_inverse(out->qto_xyz);
        nifti_mat44_to_quatern(out->qto_xyz, &out->quatern_b, &out->quatern_c, &out->quatern_d,
                               &out->qoffset_x, &out->qoffset_y, &out->qoffset_z, &dx, &dy, &dz,
                               &out->qfac);
    }
    /* a volume without sform and qform has its voxel sizes only, which
       cannot say where a sub-lattice starts: the sform says it */
    if (hdr->sform_code <= 0 && hdr->qform_code <= 0)
        out->sform_code = NIFTI_XFORM_SCANNER_ANAT;
    ok = write_nifti_float(file, map, DT_FLOAT32, 1.0, od, ovox, out);
    nifti_image_free(out);
    return ok ? 0 : 1;
}
