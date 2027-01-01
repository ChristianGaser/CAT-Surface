/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 * Most of the basic input functions are from fio.c, machine.c,
 * annotations.c and gifti_local.c from freesurfer
 *
 */

#include "CAT_SurfaceIO.h"
#include "CAT_SafeAlloc.h"
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <math.h>

static const char *basename_no_path(const char *p)
{
    const char *s1 = strrchr(p, '/');
#ifdef _WIN32
    const char *s2 = strrchr(p, '\\');
    if (s2 && (!s1 || s2 > s1))
        s1 = s2;
#endif
    return s1 ? s1 + 1 : p;
}

/**
 * \brief Convert a BICPL polygons_struct into flat arrays (V,F) of vertices and
 * triangles for quadric.c.
 *
 * - Copies points to V[0..nv-1].
 * - Triangulates n-gons per face into a fan (v0, v(k), v(k+1)) and writes triangles into F[0..nf-1].
 * - Uses the EXCLUSIVE end_indices convention: first index of face i is
 *   (i == 0) ? 0 : end_indices[i-1].
 *
 * \param poly             (in)  input mesh (may contain n-gons)
 * \param[out] V           (out) newly malloc'd array of vec3d of size nv
 * \param[out] F           (out) newly malloc'd array of vec3i of size nf
 * \param[out] nv          (out) number of vertices copied
 * \param[out] nf          (out) number of triangles written
 * \param[out] fan_used    (out) non-zero if any face required fan-triangulation
 * \return 0 on success, -1 on allocation/argument errors or if no triangles produced
 */
int polygons_to_tri_arrays(const polygons_struct *poly,
                           vec3d **V, vec3i **F,
                           int *nv, int *nf, int *fan_used)
{
    if (!poly || poly->n_points <= 0 || poly->n_items <= 0 ||
        !V || !F || !nv || !nf || !fan_used)
        return -1;

    const int npoints = poly->n_points;
    const int nfaces = poly->n_items;
    int i, k;

    /* Count triangles after fan-triangulating n-gons */
    int tri_count = 0, fan = 0;
    for (i = 0; i < nfaces; ++i)
    {
        int sz = GET_OBJECT_SIZE(*poly, i);
        if (sz == 3)
            tri_count += 1;
        else if (sz > 3)
        {
            tri_count += (sz - 2);
            fan = 1;
        }
        /* sz < 3: ignore degenerate */
    }
    if (tri_count <= 0)
        return -1;

    /* Allocate and fill vertices */
    vec3d *v = (vec3d *)malloc(sizeof(vec3d) * npoints);
    if (!v)
        return -1;
    for (i = 0; i < npoints; ++i)
    {
        v[i].x = Point_x(poly->points[i]);
        v[i].y = Point_y(poly->points[i]);
        v[i].z = Point_z(poly->points[i]);
    }

    /* Allocate and fill faces (triangulate if needed) */
    vec3i *f = (vec3i *)malloc(sizeof(vec3i) * tri_count);
    if (!f)
    {
        free(v);
        return -1;
    }

    int w = 0;
    for (i = 0; i < nfaces; ++i)
    {
        int sz = GET_OBJECT_SIZE(*poly, i);
        if (sz < 3)
            continue;
        int base = (i == 0) ? 0 : poly->end_indices[i - 1]; /* EXCLUSIVE */
        int v0 = poly->indices[base + 0];

        for (k = 1; k < sz - 1; ++k)
        {
            int v1 = poly->indices[base + k];
            int v2 = poly->indices[base + k + 1];
            f[w].x = v0;
            f[w].y = v1;
            f[w].z = v2;
            ++w;
        }
    }

    *V = v;
    *F = f;
    *nv = npoints;
    *nf = tri_count;
    *fan_used = fan;
    return 0;
}

/**
 * \brief Write (V,F) triangle arrays from quadric.c back into a BICPL polygons_struct.
 *
 * - Reallocates points, indices, end_indices to fit nv/nf (triangles only).
 * - Writes EXCLUSIVE end_indices[i] = 3*(i+1).
 * - Invalidates bintree, resizes normals to nv, and recomputes normals.
 *
 * \param poly (in/out) target mesh to overwrite (triangles only on exit)
 * \param V    (in)     vertex positions (size nv)
 * \param F    (in)     triangle index triplets (size nf)
 * \param nv   (in)     number of vertices
 * \param nf   (in)     number of triangles
 * \return 0 on success, -1 on allocation errors
 */
int tri_arrays_to_polygons(polygons_struct *poly,
                           const vec3d *V, const vec3i *F,
                           int nv, int nf)
{
    if (!poly || !V || !F || nv <= 0 || nf <= 0)
        return -1;
    int i;

    /* Points */
    Point *pts = (Point *)realloc(poly->points, sizeof(Point) * nv);
    if (!pts)
        return -1;
    poly->points = pts;
    poly->n_points = nv;
    for (i = 0; i < nv; ++i)
        fill_Point(poly->points[i], V[i].x, V[i].y, V[i].z);

    /* Indices / end_indices (triangles only) */
    int *idx = (int *)realloc(poly->indices, sizeof(int) * (nf * 3));
    int *end = (int *)realloc(poly->end_indices, sizeof(int) * nf);
    if (!idx || !end)
    {
        if (idx)
            poly->indices = idx;
        if (end)
            poly->end_indices = end;
        return -1;
    }
    poly->indices = idx;
    poly->end_indices = end;
    poly->n_items = nf;

    for (i = 0; i < nf; ++i)
    {
        poly->indices[3 * i + 0] = F[i].x;
        poly->indices[3 * i + 1] = F[i].y;
        poly->indices[3 * i + 2] = F[i].z;
        poly->end_indices[i] = 3 * (i + 1); /* EXCLUSIVE cumulative count */
    }

    /* Housekeeping */
    poly->bintree = (bintree_struct_ptr)NULL;
    poly->normals = (Vector *)realloc(poly->normals, sizeof(Vector) * nv);
    compute_polygon_normals(poly);
    return 0;
}

/**
 * \brief Utility to clamp/derive a valid QEM target (triangle) count.
 * \param nf_total (int) number of input triangles
 * \param target   (int) requested target; if <=0 uses half; clamped to [1, nf_total]
 */
int qem_target(int nf_total, int target)
{
    if (target <= 0)
        target = nf_total / 2;
    if (target < 1)
        target = 1;
    if (target > nf_total)
        target = nf_total;
    return target;
}

static void swapFloat(float *n)
{
    char *by = (char *)n;
    char sw[4] = {by[3], by[2], by[1], by[0]};

    *n = *(float *)sw;
}

static void swapInt(int *n)
{
    char *by = (char *)n;
    char sw[4] = {by[3], by[2], by[1], by[0]};

    *n = *(int *)sw;
}

static int fwriteFloat(float f, FILE *fp)
{

#if (BYTE_ORDER == LITTLE_ENDIAN)
    swapFloat(&f);
#endif
    return (fwrite(&f, sizeof(float), 1, fp));
}

static int fwriteInt(int v, FILE *fp)
{
#if (BYTE_ORDER == LITTLE_ENDIAN)
    swapInt(&v);
#endif
    return (fwrite(&v, sizeof(int), 1, fp));
}

static int fwrite3(int v, FILE *fp)
{
    /* unsigned: the 3-byte magic numbers would overflow a signed shift */
    unsigned int u = (unsigned int)v << 8;
    int i;

    memcpy(&i, &u, sizeof(i));
#if (BYTE_ORDER == LITTLE_ENDIAN)
    swapInt(&i);
#endif
    return (fwrite(&i, 3, 1, fp));
}

/* A short read leaves 0, never an uninitialized value; the readers detect
   the truncation with feof() once they have read what the header promised. */
static int freadInt(FILE *fp)
{
    int temp = 0;

    if (fread(&temp, 4, 1, fp) != 1)
        return (0);
#if (BYTE_ORDER == LITTLE_ENDIAN)
    swapInt(&temp);
#endif
    return (temp);
}

static float freadFloat(FILE *fp)
{
    float temp = 0.0f;

    if (fread(&temp, 4, 1, fp) != 1)
        return (0.0f);
#if (BYTE_ORDER == LITTLE_ENDIAN)
    swapFloat(&temp);
#endif
    return (temp);
}

static int fread3(int *v, FILE *fp)
{
    int i = 0;
    int ret;

    ret = fread(&i, 3, 1, fp);
#if (BYTE_ORDER == LITTLE_ENDIAN)
    swapInt(&i);
#endif
    *v = ((i >> 8) & 0xffffff);
    return (ret);
}

/* Size of an open file in bytes, or -1 if it cannot be determined. */
static long
file_size(FILE *fp)
{
    long pos = ftell(fp), size;

    if (pos < 0 || fseek(fp, 0, SEEK_END) != 0)
        return -1;
    size = ftell(fp);
    if (fseek(fp, pos, SEEK_SET) != 0)
        return -1;
    return size;
}

/* fopen() that reports a failure instead of ending the process: the readers
   and writers return ERROR, so a caller -- the Python binding above all, which
   runs in the user's interpreter -- can raise instead of dying with exit(1). */
static FILE *
fopen_reported(const char *path, const char *mode)
{
    FILE *fp = fopen(path, mode);

    if (!fp)
        fprintf(stderr, "Cannot open %s: %s\n", path, strerror(errno));
    return fp;
}

/* fclose() of a file that was written: ERROR if anything of it could not be
   stored.  A full disk often shows only here, when the buffer is written. */
static Status
close_written(FILE *fp, const char *path)
{
    int failed = ferror(fp);

    if (fclose(fp) != 0)
        failed = 1;
    if (failed)
        fprintf(stderr, "Cannot write %s.\n", path);
    return failed ? ERROR : OK;
}

/* Every face index must name one of the mesh's points.  The readers call
   this before compute_polygon_normals(), which dereferences them, so one bad
   index in a file is an error instead of an out-of-bounds read. */
static Status
check_polygon_indices(polygons_struct *polygons, const char *file)
{
    int i, n;

    if (polygons->n_items <= 0)
        return OK;
    n = polygons->end_indices[polygons->n_items - 1];
    for (i = 0; i < n; i++)
    {
        if (polygons->indices[i] < 0 || polygons->indices[i] >= polygons->n_points)
        {
            fprintf(stderr, "%s: face index %d is out of range (%d points)\n",
                    file, polygons->indices[i], polygons->n_points);
            return ERROR;
        }
    }
    return OK;
}

static giiDataArray *
gifti_alloc_and_add_darray(gifti_image *image)
{
    if (!image)
    {
        fprintf(stderr, "** gifti_alloc_and_add_darray: NULL image\n");
        return NULL;
    }

    /* Try to add an empty array. */
    if (gifti_add_empty_darray(image, 1))
    {
        fprintf(stderr, "** gifti_alloc_and_add_darray: gifti_add_empty_darray "
                        "failed\n");
        return NULL;
    }

    /* Return the array we just allocated. */
    return image->darray[image->numDA - 1];
}

static double
gifti_get_DA_value_2D(giiDataArray *da, int row, int col)
{
    int dim0_index, dim1_index;
    int dims_0 = 0, dims_1 = 0;

    if (!da || !da->data)
    {
        fprintf(stderr, "** gifti_get_DA_value_2D, invalid params: data=%p\n", da);
        exit(1);
    }

    if (da->num_dim == 1)
    {
        // support for using this routine to read 1D data, under one condition...
        if (col != 0)
        {
            fprintf(stderr, "** gifti_get_DA_value_2D, array dim is 1 "
                            "but trying to access 2D data element (col=%d)\n",
                    col);
            exit(1);
        }
        dims_0 = da->dims[0];
        dims_1 = 1; // 1D data
    }
    else if (da->num_dim != 2)
    {
        fprintf(stderr, "** gifti_get_DA_value_2D, array dim is %d\n", da->num_dim);
        exit(1);
    }
    else
    {
        dims_0 = da->dims[0];
        dims_1 = da->dims[1];
    }

    /* Get the dim0 and dims[1] indices based on our order. */
    if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
    {
        dim0_index = row;
        dim1_index = col;
    }
    else if (GIFTI_IND_ORD_COL_MAJOR == da->ind_ord)
    {
        // NJS NOTE: notice that order is treated as row/col, so that the
        // calling sequence can just assume row major
        dim0_index = row; // col;
        dim1_index = col; // row;
    }
    else
    {
        fprintf(stderr, "** gifti_get_DA_value_2D, unknown ind_ord: %d\n", da->ind_ord);
        exit(1);
    }
    if (da->num_dim == 1) /* support for using this routine to read 1D data */
    {
        dim0_index = row;
        dim1_index = col;
    }

    /* Check the indices. */
    if (dim0_index < 0 || dim0_index >= dims_0 || dim1_index < 0 || dim1_index >= dims_1)
    {
        fprintf(stderr, "** gifti_get_DA_value_2D, invalid params: "
                        "dim0_index=%d (max=%d), dim1_index=%d (max=%d)\n",
                dim0_index, dims_0, dim1_index, dims_1);
        exit(1);
    }

    /* Switch on the data type and return the appropriate
         element. Indexing depends on the data order. */
    switch (da->datatype)
    {
    default:
        fprintf(stderr, "** gifti_get_DA_value_2D, unsupported type %d-"
                        "unknown, or can't convert to double\n",
                da->datatype);
        exit(1);
    case NIFTI_TYPE_UINT8:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            return (double)*((unsigned char *)(da->data) + (dim0_index * dims_1) + dim1_index);
        else
            return (double)*((unsigned char *)(da->data) + dim0_index + (dim1_index * dims_0));
        break;
    }
    case NIFTI_TYPE_INT16:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            return (double)*((short *)(da->data) + (dim0_index * dims_1) + dim1_index);
        else
            return (double)*((short *)(da->data) + dim0_index + (dim1_index * dims_0));
        break;
    }
    case NIFTI_TYPE_INT32:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            return (double)*((int *)(da->data) + (dim0_index * dims_1) + dim1_index);
        else
            return (double)*((int *)(da->data) + dim0_index + (dim1_index * dims_0));
        break;
    }
    case NIFTI_TYPE_FLOAT32:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            return (double)*((float *)(da->data) + (dim0_index * dims_1) + dim1_index);
        else
            return (double)*((float *)(da->data) + dim0_index + (dim1_index * dims_0));
        break;
    }
    case NIFTI_TYPE_FLOAT64:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            return (double)*((double *)(da->data) + (dim0_index * dims_1) + dim1_index);
        else
            return (double)*((double *)(da->data) + dim0_index + (dim1_index * dims_0));
        break;
    }
    case NIFTI_TYPE_INT8:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            return (double)*((char *)(da->data) + (dim0_index * dims_1) + dim1_index);
        else
            return (double)*((char *)(da->data) + dim0_index + (dim1_index * dims_0));
        break;
    }
    case NIFTI_TYPE_UINT16:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            return (double)*((unsigned short *)(da->data) + (dim0_index * dims_1) + dim1_index);
        else
            return (double)*((unsigned short *)(da->data) + dim0_index + (dim1_index * dims_0));
        break;
    }
    case NIFTI_TYPE_UINT32:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            return (double)*((unsigned int *)(da->data) + (dim0_index * dims_1) + dim1_index);
        else
            return (double)*((unsigned int *)(da->data) + dim0_index + (dim1_index * dims_0));
        break;
    }
    }

    exit(1);
}

/*
 *
 */
static void
gifti_set_DA_value_2D(giiDataArray *da, int row, int col, double value)
{
    int dim0_index, dim1_index;
    int dims_0 = 0, dims_1 = 0;

    if (!da || !da->data)
    {
        fprintf(stderr, "** gifti_set_DA_value_2D, invalid params: data=%p\n", da);
        exit(1);
    }

    if (da->num_dim == 1)
    {
        // support for using this routine to write 1D data, under one condition...
        if (col != 0)
        {
            fprintf(stderr, "** gifti_set_DA_value_2D, array dim is 1 "
                            "but trying to access 2D data element (col=%d)\n",
                    col);
            exit(1);
        }
        dims_0 = da->dims[0];
        dims_1 = 1; // 1D data
    }
    else if (da->num_dim != 2)
    {
        fprintf(stderr, "** gifti_set_DA_value_2D, array dim is %d\n", da->num_dim);
        exit(1);
    }
    else
    {
        dims_0 = da->dims[0];
        dims_1 = da->dims[1];
    }

    /* Get the dim0 and dims[1] indices based on our order. */
    if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
    {
        dim0_index = row;
        dim1_index = col;
    }
    else
    {
        dim0_index = col;
        dim1_index = row;
    }
    if (da->num_dim == 1) /* support for using this routine to read 1D data */
    {
        dim0_index = row;
        dim1_index = col;
    }

    /* Check the indices. */
    if (dim0_index < 0 || dim0_index >= dims_0 || dim1_index < 0 || dim1_index >= dims_1)
    {
        fprintf(stderr, "** gifti_set_DA_value_2D, invalid params: "
                        "dim0_index=%d (max=%d), dim1_index=%d (max=%d)\n",
                dim0_index, dims_0, dim1_index, dims_1);
        return;
    }

    /* Switch on the data type and write the appropriate
         element. Indexing depends on the data order. */
    switch (da->datatype)
    {
    default:
        fprintf(stderr, "** gifti_set_DA_value_2D, unsupported type %d-"
                        "unknown, or can't convert to double\n",
                da->datatype);
        return;
    case NIFTI_TYPE_UINT8:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            *((unsigned char *)(da->data) + (dim0_index * dims_1) + dim1_index) =
                (unsigned char)value;
        else
            *((unsigned char *)(da->data) + dim0_index + (dim1_index * dims_0)) =
                (unsigned char)value;
        break;
    }
    case NIFTI_TYPE_INT16:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            *((short *)(da->data) + (dim0_index * dims_1) + dim1_index) =
                (short)value;
        else
            *((short *)(da->data) + dim0_index + (dim1_index * dims_0)) =
                (short)value;
        break;
    }
    case NIFTI_TYPE_INT32:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            *((int *)(da->data) + (dim0_index * dims_1) + dim1_index) =
                (int)value;
        else
            *((int *)(da->data) + dim0_index + (dim1_index * dims_0)) =
                (int)value;
        break;
    }
    case NIFTI_TYPE_FLOAT32:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            *((float *)(da->data) + (dim0_index * dims_1) + dim1_index) =
                (float)value;
        else
            *((float *)(da->data) + dim0_index + (dim1_index * dims_0)) =
                (float)value;
        break;
    }
    case NIFTI_TYPE_INT8:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            *((char *)(da->data) + (dim0_index * dims_1) + dim1_index) =
                (char)value;
        else
            *((char *)(da->data) + dim0_index + (dim1_index * dims_0)) =
                (char)value;
        break;
    }
    case NIFTI_TYPE_UINT16:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            *((unsigned short *)(da->data) + (dim0_index * dims_1) + dim1_index) =
                (unsigned short)value;
        else
            *((unsigned short *)(da->data) + dim0_index + (dim1_index * dims_0)) =
                (unsigned short)value;
        break;
    }
    case NIFTI_TYPE_UINT32:
    {
        if (GIFTI_IND_ORD_ROW_MAJOR == da->ind_ord)
            *((unsigned int *)(da->data) + (dim0_index * dims_1) + dim1_index) =
                (unsigned int)value;
        else
            *((unsigned int *)(da->data) + dim0_index + (dim1_index * dims_0)) =
                (unsigned int)value;
        break;
    }
    }

    return;
}

/**
 * \brief Read OFF format mesh file (OOGL/Geomview format).
 *
 * Parses ASCII OFF (Object File Format) containing vertices and triangles.
 * Allocates a polygons_struct, reads vertex coordinates and triangle indices,
 * and computes per-vertex normals. Returns error if non-triangle faces are found.
 *
 * \param file         (in)  path to OFF file
 * \param format       (out) set to ASCII_FORMAT
 * \param n_objects    (out) set to 1 (single polygon object)
 * \param object_list  (out) allocated array of objects (single POLYGONS object)
 * \return OK on success; ERROR if file format is invalid or non-triangular faces found
 */
int input_oogl(char *file, File_formats *format, int *n_objects,
               object_struct ***object_list)
{
    FILE *fp;
    int i, f, n_edges, dummy;
    long size;
    char line[1000];
    polygons_struct *polygons;
    Point point;
    object_struct *object;

    *n_objects = 0;
    fp = fopen_reported(file, "rb");
    if (!fp)
        return (ERROR);
    size = file_size(fp);

    /* prepare object and polygons */
    object = create_object(POLYGONS);
    add_object_to_list(n_objects, object_list, object);
    polygons = get_polygons_ptr(object);
    initialize_polygons(polygons, WHITE, NULL);
    *format = ASCII_FORMAT;

    if (fscanf(fp, "%999s", line) == 1 && !strcmp(line, "OFF"))
    {
        /* counts from the file: an ASCII point needs at least 6 bytes
           ("0 0 0\n") and a face at least 8 ("3 0 1 2\n") */
        if (fscanf(fp, "%d %d %d", &polygons->n_points,
                   &polygons->n_items, &dummy) != 3 ||
            polygons->n_points <= 0 || polygons->n_items <= 0 ||
            polygons->n_items > INT_MAX / 3 ||
            (size >= 0 &&
             6.0 * polygons->n_points + 8.0 * polygons->n_items > (double)size))
        {
            fprintf(stderr, "input_oogl: %s has an invalid header.\n", file);
            fclose(fp);
            return (ERROR);
        }
        ALLOC(polygons->points, polygons->n_points);
        ALLOC(polygons->normals, polygons->n_points);
        ALLOC(polygons->end_indices, polygons->n_items);
        ALLOC(polygons->indices, 3 * polygons->n_items);
        if (!polygons->points || !polygons->normals ||
            !polygons->end_indices || !polygons->indices)
        {
            fprintf(stderr, "input_oogl: out of memory reading %s\n", file);
            fclose(fp);
            return (ERROR);
        }

        polygons->bintree = (bintree_struct_ptr)NULL;

        for (i = 0; i < polygons->n_points; i++)
        {
            if (fscanf(fp, "%f %f %f\n", &Point_x(point),
                       &Point_y(point), &Point_z(point)) != 3)
            {
                fprintf(stderr, "input_oogl: %s is truncated.\n", file);
                fclose(fp);
                return (ERROR);
            }
            polygons->points[i] = point;
        }

        for (i = 0; i < (polygons->n_items); i++)
            polygons->end_indices[i] = (i + 1) * 3;

        for (f = 0; f < polygons->n_items; f++)
        {
            if (fscanf(fp, "%d %d %d %d\n", &n_edges,
                       &polygons->indices[POINT_INDEX(
                           polygons->end_indices, f, 0)],
                       &polygons->indices[POINT_INDEX(
                           polygons->end_indices, f, 1)],
                       &polygons->indices[POINT_INDEX(
                           polygons->end_indices, f, 2)]) != 4)
            {
                fprintf(stderr, "input_oogl: %s is truncated.\n", file);
                fclose(fp);
                return (ERROR);
            }
            if (n_edges != 3)
            {
                fprintf(stderr,
                        "Only 3 elements per item allowed.\n");
                fclose(fp);
                return (ERROR);
            }
        }

        if (check_polygon_indices(polygons, file) != OK)
        {
            fclose(fp);
            return (ERROR);
        }

        /* compute normals */
        compute_polygon_normals(polygons);
    }
    else
    {
        fprintf(stderr, "Wrong oogl format\n");
        fclose(fp);
        return (ERROR);
    }

    fclose(fp);
    return (OK);
}

/**
 * \brief Write polygons to OFF format file (OOGL/Geomview).
 *
 * Exports a polygon mesh to ASCII OFF format with vertex coordinates and triangle
 * indices. Each polygon is written as a triangle face. Format is compatible with
 * Geomview 3D visualization tool.
 *
 * \param file        (in) output file path
 * \param format      (in) format specification (typically ASCII_FORMAT)
 * \param n_objects   (in) number of objects to write (typically 1)
 * \param object_list (in) array of objects; first must be a mesh
 * \return OK on success; ERROR on file write failure
 */
int output_oogl(char *file, File_formats format, int n_objects,
                object_struct *object_list[])
{
    int i, e, f, index, n_face_edges;
    FILE *fp;
    polygons_struct *polygons;

    fp = fopen_reported(file, "w");
    if (!fp)
        return (ERROR);

    polygons = get_polygons_ptr(object_list[0]);

    fprintf(fp, "OFF\n");
    fprintf(fp, "%d %d %d\n", polygons->n_points, polygons->n_items, -1);
    for (i = 0; i < polygons->n_points; i++)
    {
        fprintf(fp, "%f %f %f\n",
                Point_x(polygons->points[i]),
                Point_y(polygons->points[i]),
                Point_z(polygons->points[i]));
    }
    for (f = 0; f < polygons->n_items; f++)
    {
        n_face_edges = GET_OBJECT_SIZE(*polygons, f);

        fprintf(fp, "%d ", n_face_edges);
        for (e = 0; e < n_face_edges; e++)
        {
            index = polygons->indices[POINT_INDEX(
                polygons->end_indices, f, e)];
            fprintf(fp, "%d ", index);
        }
        fprintf(fp, "\n");
    }
    fprintf(fp, "\n");
    return (close_written(fp, file));
}

/**
 * \brief Write polygon mesh and optional scalar data to GIFTI format.
 *
 * Exports a triangular mesh to GIFTI (Geometry and Image Format for Interchange of
 * Data on Surfaces and Brains) format. Supports both embedded (gzip+base64) and
 * external binary (.gii + .dat pair) encoding. Includes optional per-vertex scalar
 * data (e.g., cortical thickness, curvature). Optionally computes and exports vertex normals.
 *
 * \param fname       (in) output GIFTI filename (.gii); if .dat path given, triggers external binary storage
 * \param format      (in) format specification
 * \param n_objects   (in) number of mesh objects (typically 1)
 * \param object_list (in) array of objects; first should be a POLYGONS mesh
 * \param values      (in) optional scalar data array (per-vertex); NULL to skip
 * \return 0 on success; -1 on allocation or write error
 */
int output_gifti(char *fname, File_formats format, int n_objects,
                 object_struct *object_list[], double *values)
{
    int j, k, r, c, v, ia;
    polygons_struct *polygons;

    /* ------------------------------------------------------------ */
    /* decide on ExternalFileBinary vs. internal (gz+b64) encoding  */
    /* current trigger: user gives *.dat to request EXTBIN          */
    /* ------------------------------------------------------------ */
    size_t ext_off = 0;
    int use_extbin = filename_extension_matches(fname, "dat");

    char header_fname[1024];
    char dat_fname[1024];
    char *out_name = fname;

    if (use_extbin)
    {
        /* .gii header name */
        strncpy(header_fname, fname, sizeof(header_fname) - 1);
        header_fname[sizeof(header_fname) - 1] = '\0';
        char *dot = strrchr(header_fname, '.');
        if (dot)
            strcpy(dot, ".gii");
        else
            strcat(header_fname, ".gii");
        out_name = header_fname;

        /* .dat payload name (same basename) */
        strncpy(dat_fname, fname, sizeof(dat_fname) - 1);
        dat_fname[sizeof(dat_fname) - 1] = '\0';
        dot = strrchr(dat_fname, '.');
        if (dot)
            strcpy(dot, ".dat");
        else
            strcat(dat_fname, ".dat");

        /* remove possibly pre-existing .dat to start clean */
        remove(dat_fname);
    }

    /* ------------------------------------------------------------ */
    /* allocate gifti image                                         */
    /* ------------------------------------------------------------ */
    gifti_image *image = (gifti_image *)calloc(1, sizeof(gifti_image));
    if (!image)
    {
        fprintf(stderr, "output_gifti: couldn't allocate image\n");
        return -1;
    }

    image->version = (char *)calloc(strlen(GIFTI_XML_VERSION) + 1, sizeof(char));
    strcpy(image->version, GIFTI_XML_VERSION);

    gifti_add_to_meta(&image->meta, "Name", out_name, 1);

    polygons = get_polygons_ptr(object_list[0]);

    /* ------------------------------------------------------------ */
    /* open .dat file (if EXTBIN)                                   */
    /* ------------------------------------------------------------ */
    FILE *fdat = NULL;
    if (use_extbin)
    {
        fdat = fopen_reported(dat_fname, "wb");
        if (!fdat)
        {
            gifti_free_image(image);
            return -1;
        }
    }

    /* ============================================================ */
    /* COORDS (POINTSET)                                            */
    /* ============================================================ */
    giiDataArray *coords = gifti_alloc_and_add_darray(image);
    if (!coords)
    {
        fprintf(stderr, "output_gifti: couldn't allocate coords giiDataArray\n");
        if (fdat)
            fclose(fdat);
        gifti_free_image(image);
        return -1;
    }

    coords->intent = NIFTI_INTENT_POINTSET;
    coords->datatype = NIFTI_TYPE_FLOAT32;
    coords->ind_ord = use_extbin ? GIFTI_IND_ORD_COL_MAJOR : GIFTI_IND_ORD_ROW_MAJOR;
    coords->num_dim = 2;
    /* Always expose standard shape N x 3. For EXTBIN we only change
       ind_ord and storage order so SPM does not need to permute file_array. */
    coords->dims[0] = polygons->n_points;
    coords->dims[1] = 3;

#if (BYTE_ORDER == LITTLE_ENDIAN)
    coords->endian = GIFTI_ENDIAN_LITTLE;
#else
    coords->endian = GIFTI_ENDIAN_BIG;
#endif

    gifti_add_empty_CS(coords);
    coords->coordsys[0]->dataspace = (char *)calloc(strlen("NIFTI_XFORM_UNKNOWN") + 1, sizeof(char));
    coords->coordsys[0]->xformspace = (char *)calloc(strlen("NIFTI_XFORM_TALAIRACH") + 1, sizeof(char));
    strcpy(coords->coordsys[0]->dataspace, "NIFTI_XFORM_UNKNOWN");
    strcpy(coords->coordsys[0]->xformspace, "NIFTI_XFORM_TALAIRACH");
    for (r = 0; r < 4; r++)
        for (c = 0; c < 4; c++)
            coords->coordsys[0]->xform[r][c] = (r == c) ? 1.0 : 0.0;

    coords->nvals = gifti_darray_nvals(coords);
    gifti_datatype_sizes(coords->datatype, &coords->nbyper, NULL);

    /* allocate and fill */
    coords->data = calloc(coords->nvals, coords->nbyper);
    if (!coords->data)
    {
        fprintf(stderr, "output_gifti: couldn't allocate coords data (%d * %d)\n",
                (int)coords->nvals, coords->nbyper);
        if (fdat)
            fclose(fdat);
        gifti_free_image(image);
        return -1;
    }

    /* fill vertex data */
    for (v = 0; v < polygons->n_points; v++)
    {
        if (use_extbin)
        {
            /* da->ind_ord is COL_MAJOR: gifti_set_DA_value_2D swaps row/col
               internally, so swap arguments here to write values at (v,axis). */
            gifti_set_DA_value_2D(coords, 0, v, Point_x(polygons->points[v]));
            gifti_set_DA_value_2D(coords, 1, v, Point_y(polygons->points[v]));
            gifti_set_DA_value_2D(coords, 2, v, Point_z(polygons->points[v]));
        }
        else
        {
            gifti_set_DA_value_2D(coords, v, 0, Point_x(polygons->points[v]));
            gifti_set_DA_value_2D(coords, v, 1, Point_y(polygons->points[v]));
            gifti_set_DA_value_2D(coords, v, 2, Point_z(polygons->points[v]));
        }
    }

    if (use_extbin)
    {
        coords->encoding = GIFTI_ENCODING_EXTBIN;
        coords->ext_fname = strdup(basename_no_path(dat_fname)); /* nur Basename */
        coords->ext_offset = ext_off;

        /* write binary block */
        size_t wrote = fwrite(coords->data, coords->nbyper, coords->nvals, fdat);
        if (wrote != (size_t)coords->nvals)
        {
            fprintf(stderr, "output_gifti: failed writing coords to %s\n", dat_fname);
            fclose(fdat);
            gifti_free_image(image);
            return -1;
        }
        ext_off += coords->nvals * coords->nbyper;
    }
    else
    {
        coords->encoding = GIFTI_ENCODING_B64GZ;
    }

    /* ============================================================ */
    /* FACES (TRIANGLE)                                             */
    /* ============================================================ */
    giiDataArray *faces = gifti_alloc_and_add_darray(image);
    if (!faces)
    {
        fprintf(stderr, "output_gifti: couldn't allocate faces giiDataArray\n");
        if (fdat)
            fclose(fdat);
        gifti_free_image(image);
        return -1;
    }

    const int numFaces = polygons->n_items;

    faces->intent = NIFTI_INTENT_TRIANGLE;
    faces->datatype = NIFTI_TYPE_INT32;
    faces->ind_ord = use_extbin ? GIFTI_IND_ORD_COL_MAJOR : GIFTI_IND_ORD_ROW_MAJOR;
    faces->num_dim = 2;
    faces->dims[0] = numFaces;
    faces->dims[1] = 3;
#if (BYTE_ORDER == LITTLE_ENDIAN)
    faces->endian = GIFTI_ENDIAN_LITTLE;
#else
    faces->endian = GIFTI_ENDIAN_BIG;
#endif
    faces->coordsys = NULL;

    faces->nvals = gifti_darray_nvals(faces);
    gifti_datatype_sizes(faces->datatype, &faces->nbyper, NULL);

    faces->data = calloc(faces->nvals, faces->nbyper);
    if (!faces->data)
    {
        fprintf(stderr, "output_gifti: couldn't allocate faces data (%d * %d)\n",
                (int)faces->nvals, faces->nbyper);
        if (fdat)
            fclose(fdat);
        gifti_free_image(image);
        return -1;
    }

    /* Copy faces (assume indices are already 0-based!) */
    int face_index;
    for (face_index = 0; face_index < polygons->n_items; face_index++)
    {
        for (j = 0; j < 3; j++)
        {
            if (use_extbin)
            {
                /* write at (face_index, j) while using COL_MAJOR storage */
                gifti_set_DA_value_2D(
                    faces, j, face_index,
                    polygons->indices[POINT_INDEX(polygons->end_indices, face_index, j)]);
            }
            else
            {
                gifti_set_DA_value_2D(
                    faces, face_index, j,
                    polygons->indices[POINT_INDEX(polygons->end_indices, face_index, j)]);
            }
        }
    }

    if (use_extbin)
    {
        faces->encoding = GIFTI_ENCODING_EXTBIN;
        faces->ext_fname = strdup(basename_no_path(dat_fname));
        faces->ext_offset = ext_off;

        size_t wrote = fwrite(faces->data, faces->nbyper, faces->nvals, fdat);
        if (wrote != (size_t)faces->nvals)
        {
            fprintf(stderr, "output_gifti: failed writing faces to %s\n", dat_fname);
            fclose(fdat);
            gifti_free_image(image);
            return -1;
        }
        ext_off += faces->nvals * faces->nbyper;
    }
    else
    {
        faces->encoding = GIFTI_ENCODING_B64GZ;
    }

    /* ------------------------------------------------------------ */
    /* set standard surface meta                                    */
    /* ------------------------------------------------------------ */
    if (fname)
    {
        const char *primary = NULL, *secondary = NULL, *geotype = NULL;
        const char *topotype = "Closed";

        if (strstr(fname, "lh."))
            primary = "CortexLeft";
        if (strstr(fname, "rh."))
            primary = "CortexRight";
        if (strstr(fname, ".orig"))
            secondary = "GrayWhite";
        if (strstr(fname, ".smoothwm"))
            secondary = "GrayWhite";
        if (strstr(fname, ".white"))
            secondary = "GrayWhite";
        if (strstr(fname, ".central"))
            secondary = "Central (Layer 4)";
        if (strstr(fname, ".graymid"))
            secondary = "MidThickness";
        if (strstr(fname, ".gray"))
            secondary = "Pial";
        if (strstr(fname, ".pial"))
            secondary = "Pial";

        if (strstr(fname, ".orig"))
            geotype = "Reconstruction";
        if (strstr(fname, ".smoothwm"))
            geotype = "Anatomical";
        if (strstr(fname, ".white"))
            geotype = "Anatomical";
        if (strstr(fname, ".central"))
            geotype = "Anatomical";
        if (strstr(fname, ".gray"))
            geotype = "Anatomical";
        if (strstr(fname, ".graymid"))
            geotype = "Anatomical";
        if (strstr(fname, ".pial"))
            geotype = "Anatomical";
        if (strstr(fname, ".inflated"))
            geotype = "Inflated";
        if (strstr(fname, ".sphere"))
            geotype = "Sphere";
        if (strstr(fname, ".qsphere"))
            geotype = "Sphere";
        if (strstr(fname, "pial-outer"))
            geotype = "Hull";

        if (primary)
            gifti_add_to_meta(&coords->meta, "AnatomicalStructurePrimary", primary, 1);
        if (secondary)
            gifti_add_to_meta(&coords->meta, "AnatomicalStructureSecondary", secondary, 1);
        if (geotype)
            gifti_add_to_meta(&coords->meta, "GeometricType", geotype, 1);

        gifti_add_to_meta(&faces->meta, "TopologicalType", topotype, 1);
        gifti_add_to_meta(&coords->meta, "Name", out_name, 1);
        gifti_add_to_meta(&faces->meta, "Name", out_name, 1);
    }

    /* ============================================================ */
    /* SHAPE (optional, e.g. curvature or thickness)                */
    /* ============================================================ */
    if (values)
    {
        giiDataArray *shape = gifti_alloc_and_add_darray(image);
        if (!shape)
        {
            fprintf(stderr, "output_gifti: couldn't allocate shape giiDataArray\n");
            if (fdat)
                fclose(fdat);
            gifti_free_image(image);
            return -1;
        }

        shape->intent = NIFTI_INTENT_SHAPE;
        shape->datatype = NIFTI_TYPE_FLOAT32;
        shape->ind_ord = GIFTI_IND_ORD_ROW_MAJOR;
        shape->num_dim = 1;
        shape->dims[0] = polygons->n_points;
        shape->dims[1] = 0;
#if (BYTE_ORDER == LITTLE_ENDIAN)
        shape->endian = GIFTI_ENDIAN_LITTLE;
#else
        shape->endian = GIFTI_ENDIAN_BIG;
#endif
        shape->coordsys = NULL;

        shape->nvals = gifti_darray_nvals(shape);
        gifti_datatype_sizes(shape->datatype, &shape->nbyper, NULL);

        shape->data = calloc(shape->nvals, shape->nbyper);
        if (!shape->data)
        {
            fprintf(stderr, "output_gifti: couldn't allocate shape data (%d * %d)\n",
                    (int)shape->nvals, shape->nbyper);
            if (fdat)
                fclose(fdat);
            gifti_free_image(image);
            return -1;
        }

        for (k = 0; k < polygons->n_points; k++)
            gifti_set_DA_value_2D(shape, k, 0, values[k]);

        if (use_extbin)
        {
            shape->encoding = GIFTI_ENCODING_EXTBIN;
            shape->ext_fname = strdup(basename_no_path(dat_fname));
            shape->ext_offset = ext_off;

            size_t wrote = fwrite(shape->data, shape->nbyper, shape->nvals, fdat);
            if (wrote != (size_t)shape->nvals)
            {
                fprintf(stderr, "output_gifti: failed writing shape to %s\n", dat_fname);
                fclose(fdat);
                gifti_free_image(image);
                return -1;
            }
            ext_off += shape->nvals * shape->nbyper;
        }
        else
        {
            shape->encoding = GIFTI_ENCODING_B64GZ;
        }
    }

    if (fdat && close_written(fdat, dat_fname) != OK)
    {
        gifti_free_image(image);
        return (ERROR);
    }

    /* ------------------------------------------------------------ */
    /* GIFTI compliance check                                       */
    /* ------------------------------------------------------------ */
    int valid = gifti_valid_gifti_image(image, 1);
    if (valid == 0)
    {
        fprintf(stderr, "output_gifti: GIFTI file %s is invalid!\n", out_name);
        gifti_free_image(image);
        return (ERROR);
    }

    /* Wenn wir EXTBIN benutzt haben, haben wir die Daten bereits geschrieben.
       Also: Datenzeiger optional freigeben und NULL setzen, dann NUR XML schreiben. */
    if (use_extbin)
    {
        /* optional, aber empfehlenswert: Speicher freigeben, um doppelte Writes zu verhindern */
        for (ia = 0; ia < image->numDA; ia++)
        {
            if (image->darray[ia]->data)
            {
                free(image->darray[ia]->data);
                image->darray[ia]->data = NULL;
            }
        }

        /* Write only the header/XML */
        if (gifti_write_image(image, out_name, 0))
        {
            fprintf(stderr, "output_gifti: couldn't write XML header %s\n", out_name);
            gifti_free_image(image);
            return (ERROR);
        }
    }
    else
    {
        /* interne Encodings -> libgifti darf schreiben */
        if (gifti_write_image(image, out_name, 1))
        {
            fprintf(stderr, "output_gifti: couldn't write image %s\n", out_name);
            gifti_free_image(image);
            return (ERROR);
        }
    }

    gifti_free_image(image);
    return OK;
}

/**
 * \brief Write per-vertex scalar data to GIFTI format (shape data).
 *
 * Saves a 1D array of scalar values (e.g., thickness, curvature) to GIFTI format.
 * Supports both embedded and external binary encoding (selected by .dat extension).
 * Creates a GIFTI file with NIFTI_INTENT_SHAPE metadata for morphometric analyses.
 *
 * \param fname     (in) output GIFTI filename (.gii); or .dat to trigger external binary pair
 * \param nvertices (in) number of vertices (length of data array)
 * \param data      (in) per-vertex scalar values (size nvertices)
 * \return 0 on success; -1 on allocation or write error
 */
int output_gifti_curv(char *fname, int nvertices, double *data)
{
    int k;

    /* handle ExternalFileBinary .dat output (triggered by *.dat given as fname) */
    size_t ext_off = 0;
    int use_extbin = filename_extension_matches(fname, "dat");

    char header_fname[1024];
    char dat_fname[1024];
    char *out_name = fname;
    FILE *fdat = NULL;

    if (use_extbin)
    {
        /* header (.gii) */
        strncpy(header_fname, fname, sizeof(header_fname) - 1);
        header_fname[sizeof(header_fname) - 1] = '\0';
        char *dot = strrchr(header_fname, '.');
        if (dot)
            strcpy(dot, ".gii");
        else
            strcat(header_fname, ".gii");
        out_name = header_fname;

        /* data (.dat) */
        strncpy(dat_fname, fname, sizeof(dat_fname) - 1);
        dat_fname[sizeof(dat_fname) - 1] = '\0';
        dot = strrchr(dat_fname, '.');
        if (dot)
            strcpy(dot, ".dat");
        else
            strcat(dat_fname, ".dat");

        remove(dat_fname); /* start clean */
        fdat = fopen_reported(dat_fname, "wb");
        if (!fdat)
            return -1;
    }

    gifti_image *image = (gifti_image *)calloc(1, sizeof(gifti_image));
    if (!image)
    {
        fprintf(stderr, "output_gifti_curv: couldn't allocate image\n");
        if (fdat)
            fclose(fdat);
        return -1;
    }

    image->version = (char *)calloc(strlen(GIFTI_XML_VERSION) + 1, sizeof(char));
    strcpy(image->version, GIFTI_XML_VERSION);

    gifti_add_to_meta(&image->meta, "Name", out_name, 1);

    giiDataArray *shape = gifti_alloc_and_add_darray(image);
    if (!shape)
    {
        fprintf(stderr, "output_gifti_curv: couldn't allocate giiDataArray\n");
        if (fdat)
            fclose(fdat);
        gifti_free_image(image);
        return -1;
    }

    /* attributes */
    shape->intent = NIFTI_INTENT_SHAPE;
    shape->datatype = NIFTI_TYPE_FLOAT32;
    shape->ind_ord = GIFTI_IND_ORD_ROW_MAJOR;
    shape->num_dim = 1;
    shape->dims[0] = nvertices;
    shape->dims[1] = 0;

#if (BYTE_ORDER == LITTLE_ENDIAN)
    shape->endian = GIFTI_ENDIAN_LITTLE;
#else
    shape->endian = GIFTI_ENDIAN_BIG;
#endif

    shape->coordsys = NULL;
    shape->nvals = gifti_darray_nvals(shape);
    gifti_datatype_sizes(shape->datatype, &shape->nbyper, NULL);

    if (use_extbin)
    {
        shape->encoding = GIFTI_ENCODING_EXTBIN;
        shape->ext_fname = strdup(basename_no_path(dat_fname));
        shape->ext_offset = ext_off;
    }
    else
    {
        shape->encoding = GIFTI_ENCODING_B64GZ;
    }

    /* metadata */
    gifti_add_to_meta(&shape->meta, "Name", out_name, 1);
    const char *meta = NULL;
    if (strstr(fname, ".thickness"))
        meta = "Thickness";
    if (strstr(fname, ".curv"))
        meta = "CurvatureRadial";
    if (strstr(fname, ".sulc"))
        meta = "SulcalDepth";
    if (strstr(fname, ".area"))
        meta = "Area";
    if (strstr(fname, ".volume"))
        meta = "Volume";
    if (strstr(fname, ".jacobian"))
        meta = "Jacobian";
    if (meta)
        gifti_add_to_meta(&shape->meta, "ShapeDataType", meta, 1);

    /* allocate & fill */
    shape->data = calloc(shape->nvals, shape->nbyper);
    if (!shape->data)
    {
        fprintf(stderr, "output_gifti_curv: couldn't allocate shape data (%d * %d)\n",
                (int)shape->nvals, shape->nbyper);
        if (fdat)
            fclose(fdat);
        gifti_free_image(image);
        return -1;
    }

    for (k = 0; k < nvertices; k++)
        gifti_set_DA_value_2D(shape, k, 0, data[k]);

    /* If EXTBIN: write raw block now, maintain offset, then null data to avoid libgifti rewrite */
    if (use_extbin)
    {
        size_t wrote = fwrite(shape->data, shape->nbyper, shape->nvals, fdat);
        if (wrote != (size_t)shape->nvals)
        {
            fprintf(stderr, "output_gifti_curv: failed writing data to %s\n", dat_fname);
            fclose(fdat);
            gifti_free_image(image);
            return -1;
        }
        ext_off += shape->nvals * shape->nbyper;
    }

    /* validity */
    if (!gifti_valid_gifti_image(image, 1))
    {
        fprintf(stderr, "output_gifti_curv: GIFTI file %s is invalid!\n", out_name);
        if (fdat)
            fclose(fdat);
        gifti_free_image(image);
        return -1;
    }

    /* write header */
    if (use_extbin)
    {
        /* avoid second write by the library */
        if (shape->data)
        {
            free(shape->data);
            shape->data = NULL;
        }
        if (fdat && close_written(fdat, dat_fname) != OK)
        {
            gifti_free_image(image);
            return -1;
        }

        if (gifti_write_image(image, out_name, 0))
        {
            fprintf(stderr, "output_gifti_curv: couldn't write XML header %s\n", out_name);
            gifti_free_image(image);
            return -1;
        }
    }
    else
    {
        if (gifti_write_image(image, out_name, 1))
        {
            fprintf(stderr, "output_gifti_curv: couldn't write image %s\n", out_name);
            gifti_free_image(image);
            return -1;
        }
    }

    gifti_free_image(image);
    return OK;
}

/* An annotation code and the label-table row it belongs to, sortable by code. */
typedef struct
{
    int code;
    int row;
} code_row;

static int
compare_code_row(const void *a, const void *b)
{
    int ca = ((const code_row *)a)->code, cb = ((const code_row *)b)->code;

    return (ca > cb) - (ca < cb);
}

static int
compare_int(const void *a, const void *b)
{
    int ia = *(const int *)a, ib = *(const int *)b;

    return (ia > ib) - (ia < ib);
}

/**
 * \brief Write per-vertex FreeSurfer annotation codes as a GIFTI label file.
 *
 * The data array gets NIFTI_INTENT_LABEL and holds, per vertex, the row of
 * the colour table whose packed colour matches the vertex's annotation code;
 * the label table lists those rows (key = row, name, RGBA), as FreeSurfer and
 * Workbench label files do.  Codes that no row matches, such as the 0 or -1
 * of unlabelled vertices, share one extra "???" entry, which is only added
 * when such a vertex exists.  Without a colour table each distinct code is
 * its own key, so the values are stored unchanged, named after the code and
 * coloured from it, since a code packs r + 256 g + 65536 b.
 *
 * \param fname      (in) output GIFTI filename (.gii)
 * \param nvertices  (in) number of vertices
 * \param annotation (in) per-vertex annotation codes (size nvertices)
 * \param n_labels   (in) number of colour-table entries (0 if there is none)
 * \param atable     (in) colour table from read_annotation_table(), or NULL
 * \return 0 on success; -1 on allocation or write error
 */
int output_gifti_label(char *fname, int nvertices, int *annotation,
                       int n_labels, ATABLE *atable)
{
    gifti_image *image = NULL;
    giiDataArray *da;
    giiLabelTable *lt;
    code_row *lookup = NULL, *hit, probe;
    int *row_code = NULL, *keys = NULL;
    int i, k, n_rows, n_extra = 0, has_table, status = -1;
    char name[32];

    if (nvertices <= 0 || annotation == NULL)
        return -1;

    /* the rows of the label table: the colour table, or the distinct codes */
    has_table = (n_labels > 0 && atable != NULL);
    n_rows = has_table ? n_labels : nvertices;
    row_code = (int *)malloc(sizeof(int) * (size_t)n_rows);
    keys = (int *)malloc(sizeof(int) * (size_t)nvertices);
    if (!row_code || !keys)
        goto cleanup;
    if (has_table)
    {
        for (i = 0; i < n_rows; i++)
            row_code[i] = atable[i].annotation;
    }
    else
    {
        memcpy(row_code, annotation, sizeof(int) * (size_t)nvertices);
        qsort(row_code, (size_t)nvertices, sizeof(int), compare_int);
        for (i = 0, n_rows = 0; i < nvertices; i++)
            if (n_rows == 0 || row_code[i] != row_code[n_rows - 1])
                row_code[n_rows++] = row_code[i];
    }

    /* key of every vertex; n_rows marks a code without a row */
    lookup = (code_row *)malloc(sizeof(code_row) * (size_t)n_rows);
    if (!lookup)
        goto cleanup;
    for (i = 0; i < n_rows; i++)
    {
        lookup[i].code = row_code[i];
        lookup[i].row = i;
    }
    qsort(lookup, (size_t)n_rows, sizeof(code_row), compare_code_row);
    for (k = 0; k < nvertices; k++)
    {
        if (!has_table)
        {
            /* every code is a row, and the code itself is the key */
            keys[k] = annotation[k];
            continue;
        }
        probe.code = annotation[k];
        hit = (code_row *)bsearch(&probe, lookup, (size_t)n_rows,
                                  sizeof(code_row), compare_code_row);
        keys[k] = hit ? hit->row : n_rows;
        if (!hit)
            n_extra = 1;
    }

    image = (gifti_image *)calloc(1, sizeof(gifti_image));
    if (!image)
        goto cleanup;
    image->version = (char *)calloc(strlen(GIFTI_XML_VERSION) + 1, sizeof(char));
    if (!image->version)
        goto cleanup;
    strcpy(image->version, GIFTI_XML_VERSION);
    gifti_add_to_meta(&image->meta, "Name", fname, 1);

    /* label table; label pointers start NULL so a failure can be freed */
    lt = &image->labeltable;
    lt->length = n_rows + n_extra;
    lt->key = (int *)malloc(sizeof(int) * (size_t)lt->length);
    lt->label = (char **)calloc((size_t)lt->length, sizeof(char *));
    lt->rgba = (float *)malloc(sizeof(float) * 4 * (size_t)lt->length);
    if (!lt->key || !lt->label || !lt->rgba)
    {
        /* gifti_free_LabelTable() frees key and label only as a pair */
        free(lt->key);
        free(lt->label);
        free(lt->rgba);
        lt->key = NULL;
        lt->label = NULL;
        lt->rgba = NULL;
        lt->length = 0;
        goto cleanup;
    }
    for (i = 0; i < lt->length; i++)
    {
        lt->key[i] = (has_table || i == n_rows) ? i : row_code[i];
        if (i == n_rows)
        {
            lt->label[i] = strdup("???");
            lt->rgba[4 * i] = lt->rgba[4 * i + 1] = lt->rgba[4 * i + 2] = 0.0f;
            lt->rgba[4 * i + 3] = 0.0f;
        }
        else if (has_table)
        {
            lt->label[i] = strdup(atable[i].name);
            lt->rgba[4 * i] = (float)atable[i].r / 255.0f;
            lt->rgba[4 * i + 1] = (float)atable[i].g / 255.0f;
            lt->rgba[4 * i + 2] = (float)atable[i].b / 255.0f;
            lt->rgba[4 * i + 3] = 1.0f;
        }
        else
        {
            snprintf(name, sizeof(name), "%d", row_code[i]);
            lt->label[i] = strdup(name);
            lt->rgba[4 * i] = (float)(row_code[i] & 0xff) / 255.0f;
            lt->rgba[4 * i + 1] = (float)((row_code[i] >> 8) & 0xff) / 255.0f;
            lt->rgba[4 * i + 2] = (float)((row_code[i] >> 16) & 0xff) / 255.0f;
            lt->rgba[4 * i + 3] = 1.0f;
        }
        if (!lt->label[i])
            goto cleanup;
    }

    da = gifti_alloc_and_add_darray(image);
    if (!da)
        goto cleanup;
    da->intent = NIFTI_INTENT_LABEL;
    da->datatype = NIFTI_TYPE_INT32;
    da->ind_ord = GIFTI_IND_ORD_ROW_MAJOR;
    da->num_dim = 1;
    da->dims[0] = nvertices;
    da->dims[1] = 0;
    da->encoding = GIFTI_ENCODING_B64GZ;
#if (BYTE_ORDER == LITTLE_ENDIAN)
    da->endian = GIFTI_ENDIAN_LITTLE;
#else
    da->endian = GIFTI_ENDIAN_BIG;
#endif
    da->coordsys = NULL;
    da->nvals = gifti_darray_nvals(da);
    gifti_datatype_sizes(da->datatype, &da->nbyper, NULL);
    gifti_add_to_meta(&da->meta, "Name", fname, 1);
    da->data = malloc((size_t)da->nvals * (size_t)da->nbyper);
    if (!da->data)
        goto cleanup;
    memcpy(da->data, keys, sizeof(int) * (size_t)nvertices);

    if (!gifti_valid_gifti_image(image, 1))
    {
        fprintf(stderr, "output_gifti_label: GIFTI file %s is invalid!\n", fname);
        goto cleanup;
    }
    if (gifti_write_image(image, fname, 1))
    {
        fprintf(stderr, "output_gifti_label: couldn't write image %s\n", fname);
        goto cleanup;
    }
    status = 0;

cleanup:
    if (status != 0 && image == NULL)
        fprintf(stderr, "output_gifti_label: out of memory writing %s\n", fname);
    if (image)
        gifti_free_image(image);
    free(lookup);
    free(keys);
    free(row_code);
    return status;
}

/**
 * \brief Read a GIFTI image with the working directory set to its own folder.
 *
 * For .gii/.dat pairs the ExternalFileName stored in the XML is typically a
 * bare basename.  The gifti library opens it relative to the current working
 * directory, which fails when the caller passes a path from a different
 * directory.  Work around this by temporarily changing to the .gii file's
 * directory before reading, then restoring the working directory.
 *
 * A version that is 1 as a number is set to GIFTI_XML_VERSION ("1.0"), the
 * only one gifti_valid_gifti_image() accepts: Connectome Workbench writes
 * Version="1", and its files (sMRIPrep's cortex masks and fsLR spheres, for
 * one) were otherwise rejected as invalid.
 *
 * \param file      (in) path to the GIFTI file
 * \param read_data (in) non-zero to load the DataArray contents as well
 * \return the image, or NULL when it could not be read
 */
static gifti_image *
read_gifti_image_in_dir(const char *file, int read_data)
{
    char saved_cwd[4096];
    char gii_dir[4096];
    const char *gii_basename = file;
    const char *last_sep;
    int did_chdir = 0;
    gifti_image *image;

    saved_cwd[0] = '\0';
    gii_dir[0] = '\0';

    last_sep = strrchr(file, '/');
    if (last_sep)
    {
        size_t dir_len = (size_t)(last_sep - file);
        if (dir_len > 0 && dir_len < sizeof(gii_dir))
        {
            memcpy(gii_dir, file, dir_len);
            gii_dir[dir_len] = '\0';
            gii_basename = last_sep + 1;
            if (getcwd(saved_cwd, sizeof(saved_cwd)) != NULL)
            {
                if (chdir(gii_dir) == 0)
                    did_chdir = 1;
            }
        }
    }

    image = gifti_read_image(did_chdir ? gii_basename : file, read_data);

    /* restore original working directory */
    if (did_chdir)
        (void)chdir(saved_cwd);

    if (image && image->version && strcmp(image->version, GIFTI_XML_VERSION) != 0)
    {
        char *end;
        double version = strtod(image->version, &end);

        if (end != image->version && *end == '\0' && version == 1.0)
            gifti_str2attr_gifti(image, "Version", GIFTI_XML_VERSION);
    }

    return image;
}

/**
 * \brief Read polygon mesh and optional texture data from GIFTI format.
 *
 * Parses GIFTI (.gii) format files containing surface mesh coordinates, topology,
 * and optional per-vertex data. Handles both embedded (base64/gzip) and external
 * binary (.gii + .dat pairs) encodings. Works around path resolution issues by
 * temporarily changing to the GIFTI file's directory for reading paired .dat files.
 * Allocates polygon structure and texture arrays as needed.
 *
 * \param file         (in)  path to GIFTI file (.gii)
 * \param format       (out) set to ASCII_FORMAT
 * \param n_objects    (out) number of objects loaded (typically 1)
 * \param object_list  (out) allocated array of objects containing the mesh
 * \param n_values     (out) number of per-vertex values (0 if no texture)
 * \param values       (out) allocated shape data array (NULL if not present)
 * \return OK on success; ERROR if file is invalid or corrupted
 */
int input_gifti(char *file, File_formats *format, int *n_objects,
                object_struct ***object_list, int *n_values, double **values)
{

    int i, j, k, valid, numDA;
    polygons_struct *polygons;
    Point point;
    object_struct *object;

    gifti_image *image = read_gifti_image_in_dir(file, 1);

    valid = gifti_valid_gifti_image(image, 1);
    if (valid == 0)
    {
        fprintf(stderr, "input_gifti: GIFTI file %s is invalid!\n", file);
        gifti_free_image(image);
        return (ERROR);
    }

    /* prepare object and polygons */
    *n_objects = 0;
    object = create_object(POLYGONS);
    add_object_to_list(n_objects, object_list, object);
    polygons = get_polygons_ptr(object);
    initialize_polygons(polygons, WHITE, NULL);
    *format = ASCII_FORMAT;

    giiDataArray *coords = NULL;
    giiDataArray *faces = NULL;

    for (numDA = 0; numDA < image->numDA; numDA++)
    {
        if (image->darray[numDA]->intent == NIFTI_INTENT_POINTSET)
        {
            coords = image->darray[numDA];
        }
        else if (image->darray[numDA]->intent == NIFTI_INTENT_TRIANGLE)
        {
            faces = image->darray[numDA];
        }
    }

    if (coords && faces)
    {

        /* Check the number of vertices and faces. */
        long long num_vertices = 0;
        long long num_cols = 0;
        if (coords->ind_ord == GIFTI_IND_ORD_ROW_MAJOR) // RowMajorOrder
            gifti_DA_rows_cols(coords, &num_vertices, &num_cols);
        else // ColumnMajorOrder
            gifti_DA_rows_cols(coords, &num_cols, &num_vertices);

        if (num_vertices <= 0 || num_cols != 3)
        {
            fprintf(stderr, "input_gifti: malformed coords data array in file "
                            "%s: num_vertices=%d num_cols=%d\n",
                    file, (int)num_vertices, (int)num_cols);
            gifti_free_image(image);
            return (ERROR);
        }

        long long num_faces = 0;
        num_cols = 0;
        if (faces->ind_ord == GIFTI_IND_ORD_ROW_MAJOR) // RowMajorOrder
            gifti_DA_rows_cols(faces, &num_faces, &num_cols);
        else // ColumnMajorOrder
            gifti_DA_rows_cols(faces, &num_cols, &num_faces);

        if (num_faces <= 0 || num_cols != 3)
        {
            fprintf(stderr, "mrisReadGIFTIfile: malformed faces data array in file "
                            "%s: num_faces=%d num_cols=%d\n",
                    file, (int)num_faces, (int)num_cols);
            gifti_free_image(image);
            return (ERROR);
        }

        if (num_vertices > INT_MAX || num_faces > INT_MAX / 3)
        {
            fprintf(stderr, "input_gifti: %s is too large (%lld vertices, %lld faces)\n",
                    file, num_vertices, num_faces);
            gifti_free_image(image);
            return (ERROR);
        }
        polygons->n_points = num_vertices;
        polygons->n_items = num_faces;

        ALLOC(polygons->points, polygons->n_points);
        ALLOC(polygons->normals, polygons->n_points);
        ALLOC(polygons->end_indices, polygons->n_items);
        ALLOC(polygons->indices, 3 * polygons->n_items);
        if (!polygons->points || !polygons->normals ||
            !polygons->end_indices || !polygons->indices)
        {
            fprintf(stderr, "input_gifti: out of memory reading %s\n", file);
            gifti_free_image(image);
            return (ERROR);
        }
        polygons->bintree = (bintree_struct_ptr)NULL;
        for (i = 0; i < polygons->n_items; i++)
            polygons->end_indices[i] = (i + 1) * 3;

        int vertex_index;
        for (vertex_index = 0; vertex_index < polygons->n_points; vertex_index++)
        {
            Point_x(polygons->points[vertex_index]) = (float)gifti_get_DA_value_2D(coords, vertex_index, 0);
            Point_y(polygons->points[vertex_index]) = (float)gifti_get_DA_value_2D(coords, vertex_index, 1);
            Point_z(polygons->points[vertex_index]) = (float)gifti_get_DA_value_2D(coords, vertex_index, 2);
        }

        int face_index;
        for (face_index = 0; face_index < polygons->n_items; face_index++)
            for (j = 0; j < 3; j++)
                polygons->indices[POINT_INDEX(polygons->end_indices, face_index, j)] = gifti_get_DA_value_2D(faces, face_index, j);

        if (check_polygon_indices(polygons, file) != OK)
        {
            gifti_free_image(image);
            return (ERROR);
        }

        /* compute normals */
        compute_polygon_normals(polygons);
    }
    else
    {
        fprintf(stderr, "input_gifti: GIFTI file %s does not contain vertices and faces!\n", file);
        gifti_free_image(image);
        return (ERROR);
    }

    /* Read SHAPE data if the caller wants it */
    if (n_values != NULL && values != NULL)
    {
        giiDataArray *shape_da = NULL;

        for (numDA = 0; numDA < image->numDA; numDA++)
        {
            if (image->darray[numDA]->intent == NIFTI_INTENT_SHAPE)
            {
                shape_da = image->darray[numDA];
                break;
            }
        }

        if (shape_da != NULL)
        {
            *n_values = (int)shape_da->dims[0];
            *values = (double *)malloc(sizeof(double) * (*n_values));
            if (*values == NULL)
            {
                fprintf(stderr, "input_gifti: memory allocation failed\n");
                gifti_free_image(image);
                return (ERROR);
            }
            for (k = 0; k < *n_values; k++)
                (*values)[k] = (double)gifti_get_DA_value_2D(shape_da, k, 0);
        }
        else
        {
            *n_values = 0;
            *values = NULL;
        }
    }

    gifti_free_image(image);
    return (OK);
}

/**
 * \brief Test whether gifti_get_DA_value_2D() can read a DataArray.
 *
 * That accessor aborts the process on a shape or type it does not handle, so
 * every array is screened here before any value is touched.
 *
 * \param da (in) DataArray to test
 * \return 1 when the array can be read, 0 otherwise
 */
static int
darray_is_readable(const giiDataArray *da)
{
    if (da == NULL || da->data == NULL)
        return 0;

    if (da->num_dim != 1 && da->num_dim != 2)
        return 0;

    if (da->ind_ord != GIFTI_IND_ORD_ROW_MAJOR &&
        da->ind_ord != GIFTI_IND_ORD_COL_MAJOR)
        return 0;

    switch (da->datatype)
    {
    case NIFTI_TYPE_UINT8:
    case NIFTI_TYPE_INT8:
    case NIFTI_TYPE_INT16:
    case NIFTI_TYPE_UINT16:
    case NIFTI_TYPE_INT32:
    case NIFTI_TYPE_UINT32:
    case NIFTI_TYPE_FLOAT32:
    case NIFTI_TYPE_FLOAT64:
        return 1;
    default:
        return 0;
    }
}

/**
 * \brief Copy a string into a fixed-size field, truncating and NUL-terminating.
 *
 * \param dst (out) destination buffer
 * \param src (in)  source string, may be NULL
 * \param len (in)  size of the destination buffer
 */
static void
copy_field(char *dst, const char *src, size_t len)
{
    if (src == NULL)
    {
        dst[0] = '\0';
        return;
    }
    strncpy(dst, src, len - 1);
    dst[len - 1] = '\0';
}

/**
 * \brief List the DataArrays a GIFTI file contains.
 *
 * Reads the file and describes every DataArray in it, including those
 * input_gifti() ignores.  Value statistics are filled in for one- and
 * two-dimensional arrays of a numeric type and skipped otherwise, in which
 * case has_range is 0.
 *
 * \param file     (in)  path to the GIFTI file
 * \param n_arrays (out) number of entries written to arrays
 * \param arrays   (out) allocated array of descriptions, free with free()
 * \return OK on success, ERROR if the file cannot be read or is not GIFTI
 */
Status
input_gifti_darrays(char *file, int *n_arrays, gifti_darray_info **arrays)
{
    gifti_image *image;
    gifti_darray_info *out;
    int numDA, d;

    *n_arrays = 0;
    *arrays = NULL;

    image = read_gifti_image_in_dir(file, 1);
    if (image == NULL)
        return (ERROR);

    if (image->numDA <= 0)
    {
        gifti_free_image(image);
        return (OK);
    }

    out = (gifti_darray_info *) calloc((size_t) image->numDA,
                                       sizeof(gifti_darray_info));
    if (out == NULL)
    {
        fprintf(stderr, "input_gifti_darrays: memory allocation failed\n");
        gifti_free_image(image);
        return (ERROR);
    }

    for (numDA = 0; numDA < image->numDA; numDA++)
    {
        giiDataArray *da = image->darray[numDA];
        gifti_darray_info *info = &out[numDA];

        info->intent = da->intent;
        copy_field(info->intent_name, gifti_intent_to_string(da->intent),
                   sizeof(info->intent_name));
        copy_field(info->datatype_name, gifti_datatype2str(da->datatype),
                   sizeof(info->datatype_name));
        copy_field(info->encoding_name,
                   gifti_list_index2string(gifti_encoding_list, da->encoding),
                   sizeof(info->encoding_name));
        copy_field(info->ext_fname, da->ext_fname, sizeof(info->ext_fname));
        copy_field(info->name, gifti_get_meta_value(&da->meta, "Name"),
                   sizeof(info->name));

        info->num_dim = da->num_dim;
        for (d = 0; d < 6; d++)
            info->dims[d] = da->dims[d];
        info->n_values = da->nvals;

        /* the mesh arrays speak for themselves, and their statistics are
           already covered by the bounding box and the vertex count */
        if (da->intent == NIFTI_INTENT_POINTSET ||
            da->intent == NIFTI_INTENT_TRIANGLE)
            continue;

        if (darray_is_readable(da) && da->nvals > 0)
        {
            int rows = da->dims[0];
            int cols = (da->num_dim == 2) ? da->dims[1] : 1;
            int r, c, n = 0;
            double v, sum = 0.0;

            for (r = 0; r < rows; r++)
            {
                for (c = 0; c < cols; c++)
                {
                    v = gifti_get_DA_value_2D(da, r, c);

                    /* masked-out vertices are stored as NaN, and a single one
                       would otherwise make every statistic nan */
                    if (!isfinite(v))
                    {
                        info->n_nonfinite++;
                        continue;
                    }

                    if (n == 0 || v < info->min)
                        info->min = v;
                    if (n == 0 || v > info->max)
                        info->max = v;
                    sum += v;
                    n++;
                }
            }

            if (n > 0)
            {
                info->mean = sum / (double) n;
                info->has_range = 1;
            }
        }
    }

    *n_arrays = image->numDA;
    *arrays = out;

    gifti_free_image(image);
    return (OK);
}

/**
 * \brief Read per-vertex scalar data from GIFTI format.
 *
 * Parses shape data (thickness, curvature, gyrification) from a GIFTI file.
 * Allocates and fills the data array with per-vertex values. Handles both
 * embedded and external binary (.dat) encodings. Temporarily changes directory
 * to resolve external file references.
 *
 * \param file     (in)  path to GIFTI file
 * \param vnum     (out) number of vertices (length of data array)
 * \param input_values (out) allocated array of per-vertex scalar values
 * \return OK on success; ERROR if file format is invalid or corrupted
 */
int input_gifti_curv(char *file, int *vnum, double **input_values)
{
    int k, valid, numDA;

    gifti_image *image = read_gifti_image_in_dir(file, 1);

    if (NULL == image)
    {
        fprintf(stderr, "input_gifti_curv: cannot read image\n");
        return (ERROR);
    }

    valid = gifti_valid_gifti_image(image, 1);
    if (valid == 0)
    {
        fprintf(stderr, "input_gifti_curv: GIFTI file %s is invalid!\n", file);
        gifti_free_image(image);
        return (ERROR);
    }

    /* Prefer the SHAPE DataArray when present so combined GIfTI files
       (POINTSET + TRIANGLE + SHAPE, written by output_gifti with values)
       return their per-vertex values rather than the first DataArray
       (which would be POINTSET coords).  For legacy values-only files
       that omit the intent, fall back to darray[0]. */
    giiDataArray *shape_da = NULL;
    for (k = 0; k < image->numDA; k++)
    {
        if (image->darray[k]->intent == NIFTI_INTENT_SHAPE)
        {
            shape_da = image->darray[k];
            break;
        }
    }
    if (shape_da == NULL)
        shape_da = image->darray[0];

    *vnum = shape_da->dims[0];
    ALLOC(*input_values, shape_da->dims[0]);

    for (k = 0; k < shape_da->dims[0]; k++)
        (*input_values)[k] = (double)gifti_get_DA_value_2D(shape_da, k, 0);

    gifti_free_image(image);
    return (OK);
}

/**
 * \brief Read both mesh and texture data from a single GIFTI file.
 *
 * Convenience function that reads geometry (vertices/triangles) and optionally
 * per-vertex scalar data from the same GIFTI file. Combines functionality of
 * input_gifti and input_gifti_curv for single-step reading of complete surfaces.
 * Handles both embedded and external binary (.gii + .dat pairs) encodings.
 *
 * \param file         (in)  path to GIFTI file
 * \param format       (out) file format identifier
 * \param n_objects    (out) number of objects (typically 1)
 * \param object_list  (out) allocated mesh objects
 * \param n_values     (out) number of per-vertex scalar values
 * \param values       (out) per-vertex data array
 * \return OK on success; ERROR if file format is invalid
 */
int input_gifti_mesh_and_texture(char *file, File_formats *format,
                                 int *n_objects, object_struct ***object_list,
                                 int *n_values, double **values)
{
    *values = NULL;
    *n_values = 0;

    /* read mesh and SHAPE data in a single pass */
    if (input_gifti(file, format, n_objects, object_list,
                    n_values, values) != OK)
    {
        fprintf(stderr, "input_gifti_mesh_and_texture: "
                        "could not read mesh from %s\n",
                file);
        return ERROR;
    }

    if (*values == NULL || *n_values == 0)
    {
        fprintf(stderr, "input_gifti_mesh_and_texture: "
                        "no SHAPE data array found in %s\n",
                file);
        return ERROR;
    }

    return OK;
}

/**
 * \brief Write the first polygons object of a list as a FreeSurfer triangle surface.
 *
 * \param file        (in) output file name
 * \param format      (in) unused; FreeSurfer surfaces are always binary
 * \param n_objects   (in) number of objects in object_list (only the first is written)
 * \param object_list (in) objects; the first must be POLYGONS
 * \return OK on success; ERROR on write failure
 */
int output_freesurfer(char *file, File_formats format, int n_objects,
                      object_struct *object_list[])
{
    FILE *fp;
    int i, n;
    unsigned char buffer;
    polygons_struct *polygons;

    fp = fopen_reported(file, "wb");
    if (!fp)
        return (ERROR);

    polygons = get_polygons_ptr(object_list[0]);

    /* write 3 byte magic number for triangle */
    fwrite3(TRIANGLE_FILE_MAGIC_NUMBER, fp);
    fprintf(fp, "created with CAT\n");

    /* # of vertices and faces */
    fwriteInt(polygons->n_points, fp);
    fwriteInt(polygons->n_items, fp);

    /* write points */
    for (i = 0; i < (polygons->n_points); i++)
    {
        fwriteFloat(Point_x(polygons->points[i]), fp);
        fwriteFloat(Point_y(polygons->points[i]), fp);
        fwriteFloat(Point_z(polygons->points[i]), fp);
    }

    /* write indices */
    for (i = 0; i < polygons->n_items; i++)
        for (n = 0; n < 3; n++)
            fwriteInt(polygons->indices[POINT_INDEX(polygons->end_indices, i, n)], fp);

    return (close_written(fp, file));
}

/**
 * \brief Write per-vertex values as a FreeSurfer curvature file (new format).
 *
 * \param fname     (in) output file name
 * \param nvertices (in) number of values
 * \param data      (in) values, stored as float
 * \return OK on success; ERROR on write failure
 */
int output_freesurfer_curv(char *fname, int nvertices, double *data)
{
    FILE *fp;
    double f;
    int k;

    fp = fopen_reported(fname, "wb");
    if (!fp)
        return (ERROR);
    fwrite3(NEW_VERSION_MAGIC_NUMBER, fp);
    fwriteInt(nvertices, fp);
    fwriteInt(0, fp);
    fwriteInt(1, fp);
    for (k = 0; k < nvertices; k++)
    {
        f = data[k];
        fwriteFloat(f, fp);
    }

    return (close_written(fp, fname));
}

/**
 * \brief Read a FreeSurfer triangle surface into a new polygons object.
 *
 * Quad surfaces are not supported.
 *
 * \param file        (in)     input file name
 * \param format      (out)    set to ASCII_FORMAT
 * \param n_objects   (out)    number of objects read (1)
 * \param object_list (in/out) list the new POLYGONS object is appended to
 * \return OK on success, ERROR for quad files or an unknown magic number
 */
int input_freesurfer(char *file, File_formats *format, int *n_objects,
                     object_struct ***object_list)
{
    FILE *fp;
    int i, magic;
    long size, pos;
    char line[1024];
    polygons_struct *polygons;
    Point point;
    object_struct *object;

    *n_objects = 0;
    fp = fopen_reported(file, "rb");
    if (!fp)
        return (ERROR);

    /* prepare object and polygons */
    object = create_object(POLYGONS);
    add_object_to_list(n_objects, object_list, object);
    polygons = get_polygons_ptr(object);
    initialize_polygons(polygons, WHITE, NULL);
    *format = ASCII_FORMAT;

    /* read magic number for checking filetype */
    fread3(&magic, fp);
    if (magic == QUAD_FILE_MAGIC_NUMBER)
    {
        fprintf(stderr, "QUAD_FILE_MAGIC_NUMBER not yet prepared.\n");
        fclose(fp);
        return (ERROR);
    }
    else if (magic == TRIANGLE_FILE_MAGIC_NUMBER)
    {
        fgets(line, 1024, fp);
        fscanf(fp, "\n");
        /* read # of vertices and faces */
        polygons->n_points = freadInt(fp);
        polygons->n_items = freadInt(fp);

        /* the counts come from the file: they must be positive, fit the int
           index array and be backed by the 12 bytes per point and per face
           that follow, or a few bytes could ask for gigabytes */
        size = file_size(fp);
        pos = ftell(fp);
        if (polygons->n_points <= 0 || polygons->n_items <= 0 ||
            polygons->n_items > INT_MAX / 3 ||
            (size >= 0 && pos >= 0 &&
             12.0 * polygons->n_points + 12.0 * polygons->n_items > (double)(size - pos)))
        {
            fprintf(stderr, "input_freesurfer: %s declares %d points and %d faces, "
                            "which the file does not hold.\n",
                    file, polygons->n_points, polygons->n_items);
            fclose(fp);
            return (ERROR);
        }

        ALLOC(polygons->points, polygons->n_points);
        ALLOC(polygons->normals, polygons->n_points);
        ALLOC(polygons->end_indices, polygons->n_items);
        ALLOC(polygons->indices, 3 * polygons->n_items);
        if (!polygons->points || !polygons->normals ||
            !polygons->end_indices || !polygons->indices)
        {
            fprintf(stderr, "input_freesurfer: out of memory reading %s\n", file);
            fclose(fp);
            return (ERROR);
        }
        polygons->bintree = (bintree_struct_ptr)NULL;
        for (i = 0; i < polygons->n_items; i++)
            polygons->end_indices[i] = (i + 1) * 3;
        for (i = 0; i < polygons->n_points; i++)
        {
            Point_x(point) = freadFloat(fp);
            Point_y(point) = freadFloat(fp);
            Point_z(point) = freadFloat(fp);
            polygons->points[i] = point;
        }
        for (i = 0; i < 3 * (polygons->n_items); i++)
            polygons->indices[i] = freadInt(fp);

        if (feof(fp) || ferror(fp))
        {
            fprintf(stderr, "input_freesurfer: %s is truncated.\n", file);
            fclose(fp);
            return (ERROR);
        }
        if (check_polygon_indices(polygons, file) != OK)
        {
            fclose(fp);
            return (ERROR);
        }

        /* compute normals */
        compute_polygon_normals(polygons);
    }
    else
    {
        fprintf(stderr, "input_freesurfer: Unknown magic identifier: %d.\n", magic);
        fclose(fp);
        return (ERROR);
    }

    fclose(fp);
    return (OK);
}

/**
 * \brief Read per-vertex scalar data from FreeSurfer curv format.
 *
 * Parses FreeSurfer curv files containing morphometric measurements per vertex
 * (e.g., thickness, curvature, gyrification). Binary format with header followed
 * by float32 values (one per vertex).
 *
 * \param file         (in)  path to FreeSurfer curv file
 * \param vnum         (out) number of vertices
 * \param input_values (out) allocated array of per-vertex data
 * \return OK on success; ERROR on file read failure, also for a file that holds
 *         fewer values than its header says
 */
int input_freesurfer_curv(char *file, int *vnum, double **input_values)
{
    FILE *fp;
    int i, magic, n, vals_per_vertex;
    long size, pos;
    double *values;

    *vnum = 0;

    fp = fopen_reported(file, "rb");
    if (!fp)
        return (ERROR);

    /* read magic number for checking filetype */
    fread3(&magic, fp);

    if (magic != NEW_VERSION_MAGIC_NUMBER)
    {
        fprintf(stderr, "MAGIC_NUMBER %d not yet prepared.\n", magic);
        fclose(fp);
        return (ERROR);
    }

    /* read # of vertices and faces */
    n = freadInt(fp);
    (void)freadInt(fp);
    vals_per_vertex = freadInt(fp);
    if (vals_per_vertex != 1)
    {
        fprintf(stderr, "Only one value per vertex allowed.\n");
        fclose(fp);
        return (ERROR);
    }

    /* 4 bytes per vertex follow the header */
    size = file_size(fp);
    pos = ftell(fp);
    if (n <= 0 || (size >= 0 && pos >= 0 && 4.0 * n > (double)(size - pos)))
    {
        fprintf(stderr, "input_freesurfer_curv: %s declares %d values, "
                        "which the file does not hold.\n",
                file, n);
        fclose(fp);
        return (ERROR);
    }
    ALLOC(values, n);
    for (i = 0; i < n; i++)
        values[i] = freadFloat(fp);
    if (feof(fp) || ferror(fp))
    {
        fprintf(stderr, "input_freesurfer_curv: %s is truncated.\n", file);
        FREE(values);
        fclose(fp);
        return (ERROR);
    }
    fclose(fp);

    *vnum = n;
    *input_values = values;
    return (OK);
}

/**
 * \brief Read 2D image data from PGM (Portable Graymap) format.
 *
 * Parses ASCII or binary PGM format image files (P2 or P5 magic numbers).\n * Allocates and returns a 2D image array with per-pixel intensity values.\n *
 * \param file (in)  path to PGM file
 * \param nx   (out) image width (number of columns)
 * \param ny   (out) image height (number of rows)
 * \return allocated double array of size nx*ny (row-major order); NULL on error
 */
double *
read_pgm(char *file, int *nx, int *ny)
{
    FILE *fp;
    int i, size, max_val;
    long file_bytes;
    char line[1000];
    unsigned char *data_char;
    double *data;

    fp = fopen_reported(file, "rb");
    if (!fp)
    {
        *nx = *ny = 0;
        return (NULL);
    }
    file_bytes = file_size(fp);

    /* read PGM header */
    fgets(line, 256, fp);
    if (strncmp(line, "P5", 2))
    {
        fprintf(stderr, "read_pgm: Can only read PGM binary files.\n");
        *nx = *ny = 0;
        fclose(fp);
        return (NULL);
    }

    fgets(line, 256, fp);
    while (line[0] == '#')
        fgets(line, 256, fp);
    while (line[0] == '\n')
        fgets(line, 256, fp);
    /* the dimensions come from the file: the image must fit an int and the
       bytes that follow */
    if (sscanf(line, "%d %d", nx, ny) != 2 || *nx <= 0 || *ny <= 0 ||
        *nx > INT_MAX / *ny ||
        (file_bytes >= 0 && (double)(*nx) * (*ny) > (double)file_bytes))
    {
        fprintf(stderr, "read_pgm: %s has an invalid header.\n", file);
        *nx = *ny = 0;
        fclose(fp);
        return (NULL);
    }
    fgets(line, 256, fp);
    sscanf(line, "%d", &max_val);

    size = (*nx) * (*ny);
    ALLOC(data_char, size);

    if (!data_char || fread(data_char, sizeof(unsigned char), (size_t)size, fp) != (size_t)size)
    {
        fprintf(stderr, "Error reading data.\n");
        *nx = *ny = 0;
        if (data_char)
            FREE(data_char);
        fclose(fp);
        return (NULL);
    }

    ALLOC(data, size);
    for (i = 0; i < size; i++)
    {
        data[i] = (double)data_char[i];
    }

    FREE(data_char);
    fclose(fp);
    return (data);
}

/**
 * \brief Write 2D image data to PGM (Portable Graymap) format.
 *
 * Exports a 2D image array to PGM format (P5 binary magic number) after scaling
 * to 8-bit unsigned integer range [0, 255]. Computes min/max of input data for\n * automatic scaling. Useful for intermediate visualization of cortical metrics.\n *
 * \param file (in) output PGM file path
 * \param data (in) 2D image array (size nx*ny, row-major order)
 * \param nx   (in) image width (number of columns)
 * \param ny   (in) image height (number of rows)
 * \return 0 on success; -1 on file write error
 */
int write_pgm(char *file, double *data, int nx, int ny)
{
    FILE *fp;
    double min_value, max_value, scale, offset;
    int i;
    char *data_char;

    ALLOC(data_char, nx * ny);

    min_value = 1e15;
    max_value = -1e15;

    /* calculate min/max */
    for (i = 0; i < nx * ny; i++)
    {
        if (data[i] < min_value)
            min_value = data[i];
        if (data[i] > max_value)
            max_value = data[i];
    }

    offset = min_value;
    scale = 255 / (max_value - min_value);
    /* scale image */
    for (i = 0; i < nx * ny; i++)
        data_char[i] = (char)ROUND((data[i] - offset) * scale);

    fp = fopen_reported(file, "wb");
    if (!fp)
    {
        FREE(data_char);
        return (ERROR);
    }

    /* write PGM header */
    fprintf(fp, "P5\n");
    /* modification to include scaling and offset */
    fprintf(fp, "# Scale: %3.5f Offset: %3.5f\n", scale, offset);
    fprintf(fp, "%d %d\n", nx, ny);
    fprintf(fp, "255\n");

    if (fwrite(data_char, sizeof(char), nx * ny, fp) != nx * ny)
    {
        fprintf(stderr, "Error writing data.\n");
        return (1);
    }

    fclose(fp);
    return (0);
}

static Status
input_txt_values(
    STRING filename,
    int *n_values,
    double *values[])
{
    FILE *fp;
    Status status;
    double value;

    fp = fopen_reported(filename, "r");
    if (!fp)
        return (ERROR);

    *n_values = 0;
    *values = NULL;

    while (input_real(fp, &value) == OK)
        ADD_ELEMENT_TO_ARRAY(*values, *n_values, value, DEFAULT_CHUNK_SIZE);

    (void)close_file(fp);

    return (OK);
}

/**
 * \brief Read 1D scalar values from file in auto-detected format.
 *
 * Detects file format from extension and reads per-vertex or per-element scalar\n * data (e.g., thickness, curvature). Supports text and binary formats including\n * FreeSurfer curv, GIFTI, and simple whitespace-delimited text.\n *
 * \param file     (in)  input file path
 * \param n_values (out) number of values read
 * \param values   (out) allocated array of scalar values
 * \return OK on success; ERROR if format is unrecognized or read fails
 */
Status
input_values_any_format(char *file, int *n_values, double **values)
{
    Status status;
    FILE *fp;

    if (filename_extension_matches(file, "txt"))
        status = input_txt_values(file, n_values, values);
    else if (filename_extension_matches(file, "gii"))
        status = input_gifti_curv(file, n_values, values);
    else
        status = input_freesurfer_curv(file, n_values, values);

    return (status);
}

/**
 * \brief Write 1D scalar values to file in auto-detected format.
 *
 * Exports per-vertex or per-element scalar data to file based on extension.
 * Automatically converts input to double precision and se lects appropriate format
 * (FreeSurfer curv, GIFTI, or plain text) based on filename.
 *
 * \param file     (in) output file path
 * \param n_values (in) number of scalar values
 * \param values   (in) array of values (type determined by flag)
 * \param flag     (in) data type: TYPE_DOUBLE, TYPE_INTEGER, or TYPE_CHAR
 * \return OK on success; ERROR on write failure
 */
Status
output_values_any_format(const char *file, int n_values, void *values, int flag)
{
    Status status = OK;
    double *buffer;
    double *d;
    int i, *r;
    FILE *fp;

    buffer = (double *)malloc(sizeof(double) * n_values);

    if (flag == TYPE_DOUBLE)
    {
        d = (double *)values;
        for (i = 0; i < n_values; i++)
            buffer[i] = (double)d[i];
    }
    else if (flag == TYPE_INTEGER)
    {
        r = (int *)values;
        for (i = 0; i < n_values; i++)
            buffer[i] = (double)r[i];
    }

    if (filename_extension_matches((char *)file, "txt"))
    {
        fp = fopen_reported(file, "w");
        if (!fp)
        {
            free(buffer);
            return (ERROR);
        }
        for (i = 0; i < n_values; i++)
        {
            if (flag == TYPE_DOUBLE)
                fprintf(fp, "%f\n", d[i]);
            else
                fprintf(fp, "%d\n", r[i]);
        }

        status = close_written(fp, file);
    }
    else if (filename_extension_matches((char *)file, "gii") ||
             filename_extension_matches((char *)file, "dat"))
        status = output_gifti_curv((char *)file, n_values, buffer);
    else
        status = output_freesurfer_curv((char *)file, n_values, buffer);

    free(buffer);

    return (status);
}

/**
 * \brief Read polygon mesh in auto-detected geometry format.
 *
 * Loads mesh from file with format detection based on file extension.
 * Supports OBJ, OFF (Geomview), GIFTI and FreeSurfer formats.
 * Allocates polygon structure and returns both mesh object and format identifier.
 *
 * \param file         (in)  mesh file path
 * \param format       (out) detected file format
 * \param n_objects    (out) number of mesh objects (typically 1)
 * \param object_list  (out) allocated polygon mesh objects
 * \return OK on success; ERROR if format unrecognized or read fails
 */
Status
input_graphics_any_format(char *file, File_formats *format, int *n_objects,
                          object_struct ***object_list)
{
    Status status;

    if (filename_extension_matches(file, "obj"))
    {
        int i;

        status = input_graphics_file(file, format,
                                     n_objects, object_list);
        /* bicpl's reader does not check the faces either */
        for (i = 0; status == OK && i < *n_objects; i++)
            if (get_object_type((*object_list)[i]) == POLYGONS)
                status = check_polygon_indices(
                    get_polygons_ptr((*object_list)[i]), file);
    }
    else if (filename_extension_matches(file, "off"))
    {
        status = input_oogl(file, format,
                            n_objects, object_list);
    }
    else if (filename_extension_matches(file, "gii"))
    {
        status = input_gifti(file, format,
                             n_objects, object_list, NULL, NULL);
    }
    else
    {
        status = input_freesurfer(file, format,
                                  n_objects, object_list);
    }

    return (status);
}

/**
 * \brief Write polygon mesh to auto-detected output format.
 *
 * Saves mesh to file with format selection based on file extension.\n * Supports OBJ, OFF (Geomview), GIFTI, FreeSurfer, and other formats.\n * Optionally includes per-vertex scalar data (thickness, curvature) for formats\n * that support it (GIFTI, FreeSurfer curv).\n *
 * \param file         (in) output mesh file path
 * \param format       (in) format specification
 * \param n_objects    (in) number of mesh objects (typically 1)
 * \param object_list  (in) array of polygon mesh objects
 * \param values       (in) optional per-vertex scalar data; NULL to skip
 * \return OK on success; ERROR if format unrecognized or write fails
 */
Status
output_graphics_any_format(char *file, File_formats format, int n_objects,
                           object_struct **object_list, double *values)
{
    Status status;

    if (filename_extension_matches(file, "obj"))
    {
        status = output_graphics_file(file, format,
                                      n_objects, object_list);
    }
    else if (filename_extension_matches(file, "off"))
    {
        status = output_oogl(file, format,
                             n_objects, object_list);
    }
    else if (filename_extension_matches(file, "gii") ||
             filename_extension_matches(file, "dat"))
    {
        status = output_gifti(file, format,
                              n_objects, object_list, values);
    }
    else
    {
        status = output_freesurfer(file, format,
                                   n_objects, object_list);
    }

    return (status);
}

/*
 * Read a length-prefixed annotation string into dst (size dstsize).
 *
 * FreeSurfer stores the length including a terminating NUL, but files written
 * by write_annotation_table before cat-surf 1.0.29 end the name with a space
 * instead of a NUL.  fread() alone therefore left the name unterminated in a
 * malloc'd table, and every later strlen() ran on into the heap; resampling
 * such an annot copied those bytes into the output names.  Terminate always,
 * never write past dst, skip what does not fit, and drop the trailing space so
 * both kinds of file give the same name.
 */
static void
fread_annot_name(FILE *fp, char *dst, size_t dstsize, int len)
{
    size_t keep, n;

    if (len < 0)
        len = 0;
    keep = (size_t)len < dstsize - 1 ? (size_t)len : dstsize - 1;
    n = fread(dst, sizeof(char), keep, fp);
    dst[n] = '\0';
    if ((size_t)len > keep)
        fseek(fp, (long)((size_t)len - keep), SEEK_CUR);
    n = strlen(dst);
    while (n > 0 && dst[n - 1] == ' ')
        dst[--n] = '\0';
}

/**
 * \brief Read FreeSurfer annotation table (ROI labels) from file.
 *
 * Parses FreeSurfer .annot files: per-vertex annotation codes (packed colours,
 * r + 256 g + 65536 b) and, if present, the colour table with the name and
 * colour of each label (old and version-2 layouts).  All counts come from the
 * file and are checked against its size before anything is allocated, so a
 * corrupt or truncated file is an error, never an oversized allocation.
 *
 * \param file       (in)  path to .annot file
 * \param n_array    (out) number of vertices in annotation
 * \param out_array  (out) allocated array of per-vertex annotation codes
 * \param n_labels   (out) number of colour-table entries; 0 if there is none
 * \param out_atable (out) allocated colour table, or NULL if there is none
 * \return OK on success; ERROR on a corrupt, truncated or unreadable file
 */
int read_annotation_table(char *file, int *n_array, int **out_array, int *n_labels, ATABLE **out_atable)
{
    FILE *fp;
    char annot_name[1000];
    int i, label, len, vno, n, count, version_two, *array = NULL;
    long size;
    ATABLE *atable = NULL;

    *n_array = 0;
    *out_array = NULL;
    *n_labels = 0;
    *out_atable = NULL;

    fp = fopen_reported(file, "rb");
    if (!fp)
        return (ERROR);
    size = file_size(fp);

    /* 8 bytes per (vertex, code) pair follow the count */
    n = freadInt(fp);
    if (n <= 0 || (size >= 0 && 4.0 + 8.0 * n > (double)size))
    {
        fprintf(stderr, "read_annotation_table: %s declares %d vertices, "
                        "which the file does not hold.\n", file, n);
        fclose(fp);
        return (ERROR);
    }
    array = (int *)calloc((size_t)n, sizeof(int));
    if (!array)
    {
        fprintf(stderr, "read_annotation_table: out of memory reading %s\n", file);
        fclose(fp);
        return (ERROR);
    }

    for (i = 0; i < n; i++)
    {
        vno = freadInt(fp);
        label = freadInt(fp);
        if (vno >= n || vno < 0)
        {
            fprintf(stderr, "Vertex index out of range: "
                            "%d i=%8.8X, array_size=%d\n",
                    vno, label, n);
        }
        else
            array[vno] = label;
    }
    if (feof(fp))
    {
        fprintf(stderr, "read_annotation_table: %s is truncated.\n", file);
        free(array);
        fclose(fp);
        return (ERROR);
    }

    freadInt(fp); /* tag: a colour table follows */
    if (feof(fp))
    {
        /* codes without a colour table */
        fclose(fp);
        fprintf(stderr, "No colortable found\n");
        *n_array = n;
        *out_array = array;
        return (OK);
    }

    /* the old layout stores the entry count here, version 2 its negative
       version number, the largest structure index, the table name and then
       the count */
    count = freadInt(fp);
    version_two = (count <= 0);
    if (version_two)
    {
        if (feof(fp))
        {
            free(array);
            fclose(fp);
            fprintf(stderr, "Does not handle version %d\n", -count);
            return (ERROR);
        }
        freadInt(fp); /* largest structure index + 1 */
    }
    len = freadInt(fp);
    fread_annot_name(fp, annot_name, sizeof(annot_name), len);
    if (version_two)
        count = freadInt(fp);

    /* an entry holds at least five ints (20 bytes) besides its name */
    if (count < 0 || (size >= 0 && 20.0 * count > (double)(size - ftell(fp))))
    {
        fprintf(stderr, "read_annotation_table: %s declares %d colour-table "
                        "entries, which the file does not hold.\n", file, count);
        free(array);
        fclose(fp);
        return (ERROR);
    }
    if (count > 0)
    {
        atable = (ATABLE *)calloc((size_t)count, sizeof(ATABLE));
        if (!atable)
        {
            fprintf(stderr, "read_annotation_table: out of memory reading %s\n", file);
            free(array);
            fclose(fp);
            return (ERROR);
        }
    }
    for (i = 0; i < count; i++)
    {
        if (version_two)
            freadInt(fp); /* structure index */
        len = freadInt(fp);
        fread_annot_name(fp, atable[i].name, sizeof(atable[i].name), len);
        atable[i].r = freadInt(fp);
        atable[i].g = freadInt(fp);
        atable[i].b = freadInt(fp);
        freadInt(fp); /* transparency, unused */
        atable[i].annotation = atable[i].r + atable[i].g * 256 + atable[i].b * 65536;
    }
    if (feof(fp))
    {
        fprintf(stderr, "read_annotation_table: %s is truncated.\n", file);
        free(atable);
        free(array);
        fclose(fp);
        return (ERROR);
    }
    fclose(fp);

    *n_array = n;
    *out_array = array;
    *n_labels = count;
    *out_atable = atable;

    return (OK);
}

/**
 * \brief Write FreeSurfer annotation table (ROI labels) to file.
 *
 * Saves per-vertex anatomical region labels and label definitions (names, RGB colors)\n * to FreeSurfer .annot format. Used to store parcellation/segmentation results\n * for anatomical ROI-based analysis.\n *
 * \param file     (in) output .annot file path
 * \param n_array  (in) number of vertices to write
 * \param array    (in) per-vertex label indices (size n_array)
 * \param n_labels (in) number of labels in table
 * \param atable   (in) label table with names and RGB colors
 * \return OK on success; ERROR on write failure
 */
int write_annotation_table(char *file, int n_array, int *array, int n_labels, ATABLE *atable)
{
    FILE *fp;
    char **struct_names;
    int i, flag, label, len, vno, tag;
    int version, structure;

    fp = fopen_reported(file, "wb");
    if (!fp)
        return (ERROR);

    fwriteInt(n_array, fp);

    for (i = 0; i < n_array; i++)
    {
        fwriteInt(i, fp);
        fwriteInt(array[i], fp);
    }

    fwriteInt(1, fp);
    fwriteInt(-2, fp);
    fwriteInt(n_labels, fp);
    fwriteInt(22, fp);
    fwrite("write_annotation_table", sizeof(char), 22, fp);
    fwriteInt(n_labels, fp);

    for (i = 0; i < n_labels; i++)
    {
        fwriteInt(i, fp);
        /* FreeSurfer convention: the length counts the terminating NUL,
         * which is written too.  The name used to be padded with a space
         * in place (strcat) and written without its NUL. */
        len = strlen(atable[i].name) + 1;
        fwriteInt(len, fp);
        fwrite(atable[i].name, sizeof(char), len, fp);
        fwriteInt(atable[i].r, fp);
        fwriteInt(atable[i].g, fp);
        fwriteInt(atable[i].b, fp);
        fwriteInt(0, fp);
    }

    return (close_written(fp, file));
}
