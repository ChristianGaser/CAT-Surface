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
 * Values that are not finite are read as 0 (the NIfTI library replaces
 * them).  A file that holds fewer voxels than its header says is an error.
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
 * \brief Where the file name of a path starts, behind the last / or \.
 *
 * \param path (in) path of a file
 * \return pointer into path
 */
const char *CAT_SegmentIOFilePart(const char *path)
{
    const char *s = strrchr(path, '/'), *t = strrchr(path, '\\');

    if (t && (!s || t > s))
        s = t;
    return s ? s + 1 : path;
}

/* Whether a file of that name can be opened. */
static int
io_file_exists(const char *name)
{
    FILE *fp = fopen(name, "rb");

    if (!fp)
        return 0;
    fclose(fp);
    return 1;
}

/**
 * \brief Take a list of NIfTI files, separated by commas, apart.
 *
 * A comma may also belong to a path: a name ends at the first comma that makes it the name
 * of a NIfTI file.
 *
 * \param list  (in/out) the list; every name in it is ended by 0
 * \param names (out)    the names, pointers into list
 * \param max   (in)     most names that fit
 * \return their number, 0 for an empty list; -1, with a message on stderr, if there are
 *         more than max or one is no NIfTI file
 */
int CAT_SegmentIOSplitFiles(char *list, const char *names[], int max)
{
    int n;

    for (n = 0; *list; n++)
    {
        char *end = list + strcspn(list, ","), comma;

        for (; (comma = *end) != '\0'; end += 1 + strcspn(end + 1, ","))
        {
            *end = '\0';
            if (io_file_exists(list) && is_nifti_file(list) >= 0)
                break;
            *end = comma;
        }
        if (n == max || (!comma && (!io_file_exists(list) || is_nifti_file(list) < 0)))
        {
            fprintf(stderr, (n == max) ? "Error: more than %d files.\n"
                                       : "Error: no NIfTI file (%d. of the list): %s\n",
                    (n == max) ? max : n + 1, list);
            return -1;
        }
        names[n] = list;
        list = comma ? end + 1 : end;
    }
    return n;
}

/**
 * \brief Name of the k-th template of the series a single name stands for.
 *
 * The last "_0_" of the file name becomes "_k_"; the folders of the path
 * are left alone, and a comma is part of the path.
 *
 * \param first (in) the name of template 0
 * \param k     (in) index of the template, from 0 to 9
 * \return the name (free() it), or NULL if the file name holds no "_0_", k
 *         is not 0 to 9, or memory ran out
 */
char *CAT_SegmentIOTemplateName(const char *first, int k)
{
    const char *p = NULL, *q;
    char *name;

    if (!first || k < 0 || k > 9)
        return NULL;
    q = CAT_SegmentIOFilePart(first);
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
 * A name with commas is a list of names, unless a file of exactly that name
 * exists: then the commas belong to the path and the name stands for a
 * series like any other single name.
 *
 * \param list (in) the name of template 0, or all names separated by commas
 * \param k    (in) index of the template, from 0
 * \return the name (free() it), or NULL if there is none (a list too short
 *         or with an empty entry, a single name without "_0_")
 */
char *CAT_SegmentIOSeriesName(const char *list, int k)
{
    const char *p = list, *q;
    char *name;
    int i;

    if (!list || k < 0)
        return NULL;
    if (!strchr(list, ',') || io_file_exists(list))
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
    if (q == p)
        return NULL;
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
 * The last "_GS_6class" of the file name is replaced by "_GS"; the folders
 * of the path are left alone.
 *
 * \param first (in) name of template 0 of the six-class series
 * \return Template_0_GS of the same folder (free() it), or NULL if the file
 *         name holds no "_GS_6class" or no "_0_", without which it names no
 *         series, or the file cannot be opened
 */
char *CAT_SegmentIOGsBeside(const char *first)
{
    const char *p = NULL, *q;
    char *name;

    if (!first)
        return NULL;
    q = CAT_SegmentIOFilePart(first);
    while ((q = strstr(q, "_GS_6class")) != NULL)
        p = q++;
    if (!p)
        return NULL;
    name = (char *)malloc(strlen(first) + 1);
    if (!name)
        return NULL;
    memcpy(name, first, (size_t)(p - first) + 3);
    strcpy(name + (p - first) + 3, p + strlen("_GS_6class"));
    if (!strstr(CAT_SegmentIOFilePart(name), "_0_") || !io_file_exists(name))
    {
        free(name);
        return NULL;
    }
    return name;
}

/**
 * \brief Read the templates of a series and check that they share a grid.
 *
 * The names come from one string (a series by "_0_" or a list separated by
 * commas, see CAT_SegmentIOSeriesName()) or from a list of all of them.
 * Every template must hold between nmin and nmax volumes and lie on the grid
 * of the first one: the same dimensions and the same voxel-to-world matrix
 * within 1e-3.  A message says what is wrong.
 *
 * \param names     (in)  one name, or the count names of the series
 * \param nnames    (in)  1 or count
 * \param count     (in)  number of templates of the series, 1 to 10
 * \param nmin      (in)  fewest volumes a template may hold
 * \param nmax      (in)  most volumes it may hold; 0: no limit
 * \param tpl       (out) the count templates, each of nvol volumes in single
 *                        precision (free() them); all NULL on failure
 * \param tdims     (in/out) dimensions of the series; with same_grid the grid
 *                        the series has to lie on
 * \param tmat      (in/out) its voxel-to-world matrix, row-major; as tdims
 * \param hdr       (out) optional (NULL) header of the first template
 *                        (nifti_image_free() it); NULL on failure
 * \param same_grid (in)  nonzero: tdims and tmat are given, and the first
 *                        template is compared with them too
 * \param what      (in)  optional (NULL): prints "<what> level k: name" for
 *                        every template read
 * \return 0, or 1 (a name is missing, a file cannot be read, has the wrong
 *         number of volumes or lies on another grid)
 */
int CAT_SegmentIOReadSeries(const char *const names[], int nnames, int count, int nmin, int nmax,
                            const float *tpl[], int tdims[3], double tmat[16], nifti_image **hdr,
                            int same_grid, const char *what)
{
    nifti_image *first = NULL;
    int k, j, d[3], nvol, failed = 0;

    if (hdr)
        *hdr = NULL;
    if (tpl && count >= 1 && count <= 10)
        for (k = 0; k < count; k++)
            tpl[k] = NULL;
    if (!names || !tpl || !tdims || !tmat || count < 1 || count > 10 ||
        (nnames != 1 && nnames != count))
        return 1;
    for (k = 0; k < count && !failed; k++)
    {
        nifti_image *h = NULL;
        double m[16];
        char *name = NULL;

        if (nnames == 1)
            name = CAT_SegmentIOSeriesName(names[0], k);
        else if (names[k])
        {
            name = (char *)malloc(strlen(names[k]) + 1);
            if (name)
                strcpy(name, names[k]);
        }
        if (!name)
        {
            if (nnames == 1)
                fprintf(stderr, "Error: %s does not name %d templates: a single name needs _0_ "
                                "in its file name, a comma-separated list %d names.\n",
                        names[0], count, count);
            else
                fprintf(stderr, "Error: template %d has no name.\n", k);
            failed = 1;
            break;
        }
        tpl[k] = CAT_SegmentIORead(name, d, &nvol, &h);
        if (!tpl[k])
            failed = 1;
        else if (nvol < nmin || (nmax > 0 && nvol > nmax))
        {
            if (nmin == nmax)
                fprintf(stderr, "Error: %s holds %d volumes, not %d.\n", name, nvol, nmin);
            else
                fprintf(stderr, "Error: %s holds %d volumes, fewer than the %d needed.\n", name,
                        nvol, nmin);
            failed = 1;
        }
        else
        {
            CAT_SegmentIOMatrix(h, m);
            if (k == 0 && !same_grid)
            {
                memcpy(tdims, d, sizeof(d));
                memcpy(tmat, m, sizeof(m));
            }
            else
            {
                int ok = d[0] == tdims[0] && d[1] == tdims[1] && d[2] == tdims[2];

                for (j = 0; ok && j < 12; j++)
                    if (!(fabs(m[j] - tmat[j]) <= 1e-3))
                        ok = 0;
                if (!ok)
                {
                    fprintf(stderr, "Error: %s is not on the grid of the templates.\n", name);
                    failed = 1;
                }
            }
        }
        if (!failed && what)
            printf("%s level %d: %s\n", what, k, name);
        if (k == 0 && !failed)
            first = h;
        else if (h)
            nifti_image_free(h);
        free(name);
    }
    if (failed)
    {
        for (k = 0; k < count; k++)
        {
            free((void *)tpl[k]);
            tpl[k] = NULL;
        }
        if (first)
            nifti_image_free(first);
        return 1;
    }
    if (hdr)
        *hdr = first;
    else if (first)
        nifti_image_free(first);
    return 0;
}

/**
 * \brief Whether two volumes lie on the same voxel grid.
 *
 * Equal dimensions are not enough: a mask or an atlas stored in another
 * orientation has them too, and would be applied to the wrong voxels.
 * Where both headers carry an orientation (sform or qform), the eight
 * corners of the volume must lie within half of the smallest voxel edge of
 * each other in world space, which tolerates the rounding of a header that
 * another program wrote and refuses flips, permutations and shifts.  A
 * header without any orientation cannot be compared and passes.
 *
 * \param a (in) header of one volume, as read_nifti_float() returns it
 * \param b (in) header of the other
 * \return 0 if the grids agree, 1 if the dimensions differ, 2 if the
 *         orientations differ
 */
int CAT_SegmentIOSameGrid(const nifti_image *a, const nifti_image *b)
{
    double tol = 0.0;
    int n[3], c, j, k;

    if (!a || !b)
        return 1;
    if (a->nx != b->nx || a->ny != b->ny || a->nz != b->nz)
        return 1;
    if ((a->sform_code <= 0 && a->qform_code <= 0) || (b->sform_code <= 0 && b->qform_code <= 0))
        return 0;
    n[0] = a->nx;
    n[1] = a->ny;
    n[2] = a->nz;
    for (k = 0; k < 3; k++)
    {
        double len = 0.0;

        for (j = 0; j < 3; j++)
            len += (double)a->sto_xyz.m[j][k] * (double)a->sto_xyz.m[j][k];
        len = sqrt(len);
        if (k == 0 || len < tol)
            tol = len;
    }
    tol *= 0.5;
    for (c = 0; c < 8; c++)
    {
        double v[3], d2 = 0.0;

        for (k = 0; k < 3; k++)
            v[k] = ((c >> k) & 1) ? (double)(n[k] - 1) : 0.0;
        for (j = 0; j < 3; j++)
        {
            double pa = (double)a->sto_xyz.m[j][3], pb = (double)b->sto_xyz.m[j][3];

            for (k = 0; k < 3; k++)
            {
                pa += (double)a->sto_xyz.m[j][k] * v[k];
                pb += (double)b->sto_xyz.m[j][k] * v[k];
            }
            d2 += (pa - pb) * (pa - pb);
        }
        if (!(d2 <= tol * tol))
            return 2;
    }
    return 0;
}

/**
 * \brief Voxel sizes of a header in mm: the absolute values of its pixdim.
 *
 * The unified segmentation takes its lengths and volumes from the
 * orientation matrix, the stages after it from these voxel sizes.  Where
 * the two differ by more than 1% along an axis the header contradicts
 * itself and a warning is printed, since volumes in ml then depend on which
 * one a stage reads.
 *
 * \param hdr (in)  header, as read_nifti_float() returns it
 * \param vox (out) voxel sizes in mm
 * \return 0, or 1 if the orientation matrix says other voxel sizes (the
 *         warning is printed on stderr)
 */
int CAT_SegmentIOVoxelSize(const nifti_image *hdr, double vox[3])
{
    double len[3];
    int j, k, differ = 0;

    vox[0] = fabs((double)hdr->dx);
    vox[1] = fabs((double)hdr->dy);
    vox[2] = fabs((double)hdr->dz);
    if (hdr->sform_code <= 0 && hdr->qform_code <= 0)
        return 0;
    for (k = 0; k < 3; k++)
    {
        len[k] = 0.0;
        for (j = 0; j < 3; j++)
            len[k] += (double)hdr->sto_xyz.m[j][k] * (double)hdr->sto_xyz.m[j][k];
        len[k] = sqrt(len[k]);
        if (!(fabs(len[k] - vox[k]) <= 0.01 * vox[k]))
            differ = 1;
    }
    if (differ)
        fprintf(stderr, "Warning: the voxel sizes of the header (%g x %g x %g mm) are not those "
                        "of its orientation matrix (%g x %g x %g mm): lengths and volumes in "
                        "mm are uncertain.\n", vox[0], vox[1], vox[2], len[0], len[1], len[2]);
    return differ;
}

/**
 * \brief Make the header of an input describe data derived from it.
 *
 * The display range and the slice timing of the input say nothing about a
 * label map, a deformation or a map on another lattice: a label map of 0 to
 * 3 with the cal_max of 4095 of its T1 image is black in a viewer that
 * honours it, and slice_end can lie beyond the slices of a resampled map.
 * Both are cleared, which leaves the range to the viewer.
 *
 * \param hdr (in/out) header that the outputs will be written with
 */
void CAT_SegmentIODerivedHeader(nifti_image *hdr)
{
    if (!hdr)
        return;
    hdr->cal_min = 0.0f;
    hdr->cal_max = 0.0f;
    hdr->slice_start = 0;
    hdr->slice_end = 0;
    hdr->slice_code = 0;
    hdr->slice_duration = 0.0f;
}

/**
 * \brief Whether an output file can be written, asked before the work.
 *
 * The tools write their outputs after a computation of a minute: a missing
 * folder or a name without a NIfTI extension should stop them before it.
 * For a NIfTI name the extension is checked as the writers check it and the
 * files (both of a pair) are opened for appending; any other name is opened
 * for appending.  No existing file is changed, and a file the test had to
 * create is removed again.
 *
 * \param file  (in) output file
 * \param nifti (in) 1: a NIfTI volume, 0: any other file (a JSON report)
 * \return 0 if it can be written, 1 otherwise, with a message on stderr
 */
int CAT_SegmentIOCheckOutput(const char *file, int nifti)
{
    nifti_image *nim;
    FILE *fp;
    int had, ok;

    if (!file || !*file)
    {
        fprintf(stderr, "An output has no file name.\n");
        return 1;
    }
    if (nifti)
    {
        if (!nifti_find_file_extension(file))
        {
            fprintf(stderr, "No valid extension found for output filename %s.\n", file);
            return 1;
        }
        nim = nifti_simple_init_nim();
        if (!nim)
            return 1;
        ok = !nifti_set_filenames(nim, file, 0, 1) && check_nifti_writable(nim);
        nifti_image_free(nim);
        return ok ? 0 : 1;
    }
    had = io_file_exists(file);
    fp = fopen(file, "ab");
    if (!fp)
    {
        fprintf(stderr, "Cannot write %s.\n", file);
        return 1;
    }
    /* only an empty file can be the test's own */
    if (!had && (fseek(fp, 0L, SEEK_END) || ftell(fp) != 0L))
        had = 1;
    fclose(fp);
    if (!had)
        remove(file);
    return 0;
}

/**
 * \brief Read an inverse deformation that lies on the grid of an image.
 *
 * The file is what -iy of CAT_VolUnifiedSeg writes: three volumes on the grid
 * of the image with the position of every voxel in template space in mm.  A
 * voxel without a position is NaN in the file, which the reader returns as 0,
 * i.e. as the origin of the template; such voxels (all three coordinates
 * exactly 0) are made NaN again, which the atlas samplers take as "outside".
 *
 * \param file (in) NIfTI file with three volumes
 * \param ref  (in) header of the image whose grid it must lie on
 *                  (CAT_SegmentIOSameGrid())
 * \param name (in) name of that image, for the message
 * \return the three volumes (free() them), or NULL with a message on stderr:
 *         the file cannot be read, does not hold three volumes or lies on
 *         another grid
 */
float *CAT_SegmentIOReadInverseDeformation(const char *file, const nifti_image *ref,
                                           const char *name)
{
    nifti_image *hdr = NULL;
    int d[3], nvol = 1, differ;
    float *iy;
    size_t n, i;

    if (!file || !ref)
        return NULL;
    iy = CAT_SegmentIORead(file, d, &nvol, &hdr);
    if (!iy)
        return NULL;
    differ = CAT_SegmentIOSameGrid(ref, hdr);
    nifti_image_free(hdr);
    if (nvol != 3 || differ)
    {
        fprintf(stderr, "Error: %s must hold three volumes on the grid of %s%s.\n", file,
                name ? name : "the image",
                (nvol == 3 && differ == 2)
                    ? ": the dimensions agree, orientation or position do not"
                    : "");
        free(iy);
        return NULL;
    }
    n = (size_t)d[0] * d[1] * d[2];
    for (i = 0; i < n; i++)
        if (iy[i] == 0.0f && iy[n + i] == 0.0f && iy[2 * n + i] == 0.0f)
            iy[i] = iy[n + i] = iy[2 * n + i] = (float)NAN;
    return iy;
}

/**
 * \brief Read an atlas with values such as probabilities.
 *
 * \param file      (in)  NIfTI file
 * \param adims     (out) its dimensions
 * \param world2vox (out) optional (NULL): sto_ijk of the header, row-major.
 *                        A warning is printed if the header has neither
 *                        sform nor qform, since the atlas cannot be placed
 *                        then
 * \return the values (free() them), or NULL with a message on stderr
 */
float *CAT_SegmentIOReadMap(const char *file, int adims[3], double world2vox[16])
{
    nifti_image *ahdr = NULL;
    float *a = CAT_SegmentIORead(file, adims, NULL, &ahdr);
    int r, c;

    if (!a)
        return NULL;
    if (world2vox)
    {
        if (ahdr->sform_code <= 0 && ahdr->qform_code <= 0)
            fprintf(stderr, "Warning: %s has neither sform nor qform: where it lies in template "
                            "space is not known.\n", file);
        for (r = 0; r < 4; r++)
            for (c = 0; c < 4; c++)
                world2vox[4 * r + c] = (double)ahdr->sto_ijk.m[r][c];
    }
    nifti_image_free(ahdr);
    return a;
}

/**
 * \brief Read a label atlas as unsigned 16-bit labels.
 *
 * \param file      (in)  NIfTI file
 * \param adims     (out) its dimensions
 * \param world2vox (out) as CAT_SegmentIOReadMap()
 * \return the labels (free() them), or NULL with a message on stderr
 */
unsigned short *CAT_SegmentIOReadAtlas(const char *file, int adims[3], double world2vox[16])
{
    float *a = CAT_SegmentIOReadMap(file, adims, world2vox);
    unsigned short *a16;
    size_t an, i;

    if (!a)
        return NULL;
    an = (size_t)adims[0] * adims[1] * adims[2];
    a16 = (unsigned short *)malloc(sizeof(unsigned short) * an);
    if (!a16)
        fprintf(stderr, "Memory allocation error reading %s.\n", file);
    for (i = 0; a16 && i < an; i++)
        a16[i] = (a[i] > 0.0f && a[i] < 65535.5f) ? (unsigned short)floor(a[i] + 0.5f) : 0;
    free(a);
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
    nifti_image *nim;

    if (!file || !nifti_find_file_extension(file))
    {
        fprintf(stderr, "No valid extension found for output filename %s.\n", file ? file : "");
        return 1;
    }
    nim = nifti_copy_nim_info(hdr);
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
    nifti_image *nim;
    size_t n = (size_t)dims[0] * dims[1] * dims[2], i;
    float *mm;
    int j;

    if (!file || !nifti_find_file_extension(file))
    {
        fprintf(stderr, "No valid extension found for output filename %s.\n", file ? file : "");
        return 1;
    }
    nim = nifti_copy_nim_info(grid);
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
    nim->cal_min = 0.0f; /* the range of the grid's image is not that of mm */
    nim->cal_max = 0.0f;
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
       cannot say where a sub-lattice starts: the sform says it.  The lattice
       of the volume itself needs none, and gets none, as the other outputs
       of such a volume. */
    if (hdr->sform_code <= 0 && hdr->qform_code <= 0 &&
        !(start[0] == 0.0 && start[1] == 0.0 && start[2] == 0.0 && step[0] == 1.0 &&
          step[1] == 1.0 && step[2] == 1.0))
        out->sform_code = NIFTI_XFORM_SCANNER_ANAT;
    ok = write_nifti_float(file, map, DT_FLOAT32, 1.0, od, ovox, out);
    nifti_image_free(out);
    return ok ? 0 : 1;
}

/**
 * \brief Write a string as JSON, in quotes and with the characters escaped
 *        that JSON does not take as they are.
 *
 * \param fp (in) open file
 * \param s  (in) the string
 */
void CAT_SegmentIOJsonText(FILE *fp, const char *s)
{
    fputc('"', fp);
    for (; *s; s++)
    {
        if (*s == '"' || *s == '\\')
            fprintf(fp, "\\%c", *s);
        else if ((unsigned char)*s < 0x20)
            fprintf(fp, "\\u%04x", (unsigned char)*s);
        else
            fputc(*s, fp);
    }
    fputc('"', fp);
}
