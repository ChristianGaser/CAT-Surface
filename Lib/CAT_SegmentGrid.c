/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * The working grid of the segmentation: a fine grid in template space on
 * which an image is segmented, and the resampling onto it and back.  See
 * CAT_SegmentGrid.h.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_SegmentGrid.h"
#include "CAT_Vol.h"

/* Most threads the resampling asks for; cat_parallel_nthreads() caps it. */
#define GRID_MAX_THREADS 16

/**
 * \brief Product of two affine matrices, C = A B.
 *
 * \param A (in)  row-major 4x4 matrix
 * \param B (in)  row-major 4x4 matrix
 * \param C (out) their product; may be A or B
 */
void
CAT_AffineMul(const double A[16], const double B[16], double C[16])
{
    double T[16];
    int r, c;

    for (r = 0; r < 4; r++)
        for (c = 0; c < 4; c++)
            T[4 * r + c] = A[4 * r] * B[c] + A[4 * r + 1] * B[4 + c] + A[4 * r + 2] * B[8 + c] +
                           A[4 * r + 3] * B[12 + c];
    memcpy(C, T, sizeof(T));
}

/**
 * \brief Determinant of the linear part of an affine matrix.
 *
 * \param m (in) row-major 4x4 matrix
 * \return the determinant: the change of volume, negative for a mirror image
 */
double
CAT_AffineDet(const double m[16])
{
    return m[0] * (m[5] * m[10] - m[6] * m[9]) - m[1] * (m[4] * m[10] - m[6] * m[8]) +
           m[2] * (m[4] * m[9] - m[5] * m[8]);
}

/* Inverse of an affine row-major 4x4 matrix (last row 0 0 0 1); 1 if it is
   singular or not finite. */
static int
mat_inv(const double m[16], double inv[16])
{
    double T[16];
    const double d = CAT_AffineDet(m);
    int r;

    if (!isfinite(d) || fabs(d) < 1e-12)
        return 1;
    T[0] = (m[5] * m[10] - m[6] * m[9]) / d;
    T[1] = (m[2] * m[9] - m[1] * m[10]) / d;
    T[2] = (m[1] * m[6] - m[2] * m[5]) / d;
    T[4] = (m[6] * m[8] - m[4] * m[10]) / d;
    T[5] = (m[0] * m[10] - m[2] * m[8]) / d;
    T[6] = (m[2] * m[4] - m[0] * m[6]) / d;
    T[8] = (m[4] * m[9] - m[5] * m[8]) / d;
    T[9] = (m[1] * m[8] - m[0] * m[9]) / d;
    T[10] = (m[0] * m[5] - m[1] * m[4]) / d;
    for (r = 0; r < 3; r++)
        T[4 * r + 3] = -(T[4 * r] * m[3] + T[4 * r + 1] * m[7] + T[4 * r + 2] * m[11]);
    T[12] = T[13] = T[14] = 0.0;
    T[15] = 1.0;
    for (r = 0; r < 16; r++)
        if (!isfinite(T[r]))
            return 1;
    memcpy(inv, T, sizeof(T));
    return 0;
}

/**
 * \brief How the axes of a volume have to be permuted and mirrored to run
 *        towards right, anterior and superior.
 *
 * Every world axis takes the storage axis most parallel to it, the pair with
 * the largest cosine first.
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
                       int rdims[3], double rmat[16])
{
    double c[3][3], inv[16], R[16];
    int used_w[3] = {0, 0, 0}, used_s[3] = {0, 0, 0}, w, s, k;

    if (mat_inv(mat, inv))
        return 1;
    for (s = 0; s < 3; s++)
    {
        const double len = sqrt(mat[s] * mat[s] + mat[4 + s] * mat[4 + s] + mat[8 + s] * mat[8 + s]);

        for (w = 0; w < 3; w++)
            c[w][s] = mat[4 * w + s] / len;
    }
    for (k = 0; k < 3; k++)
    {
        int bw = -1, bs = -1;

        for (w = 0; w < 3; w++)
            for (s = 0; s < 3; s++)
                if (!used_w[w] && !used_s[s] && (bw < 0 || fabs(c[w][s]) > fabs(c[bw][bs])))
                {
                    bw = w;
                    bs = s;
                }
        used_w[bw] = used_s[bs] = 1;
        perm[bw] = bs;
        flip[bw] = c[bw][bs] < 0.0;
    }
    /* from a voxel in RAS order to one in storage order, then to mm */
    memset(R, 0, sizeof(R));
    R[15] = 1.0;
    for (k = 0; k < 3; k++)
    {
        rdims[k] = dims[perm[k]];
        R[4 * perm[k] + k] = flip[k] ? -1.0 : 1.0;
        R[4 * perm[k] + 3] = flip[k] ? (double)(dims[perm[k]] - 1) : 0.0;
    }
    CAT_AffineMul(mat, R, rmat);
    return 0;
}

/**
 * \brief Reorder a volume as CAT_SegmentGridRas() says, or back.
 *
 * \param in      (in)  volume, x fastest: in storage order, or with inverse
 *                      in RAS order
 * \param dims    (in)  dimensions in storage order
 * \param perm    (in)  see CAT_SegmentGridRas()
 * \param flip    (in)  see CAT_SegmentGridRas()
 * \param inverse (in)  1: from RAS order to storage order
 * \param size    (in)  bytes per voxel
 * \param out     (out) the reordered volume; not in itself
 */
void CAT_SegmentGridReorder(const void *in, const int dims[3], const int perm[3],
                            const int flip[3], int inverse, size_t size, void *out)
{
    const size_t st[3] = {1, (size_t)dims[0], (size_t)dims[0] * dims[1]};
    const char *src = (const char *)in;
    char *dst = (char *)out;
    ptrdiff_t step[3], first = 0;
    int x, y, z, k;
    size_t i = 0;

    for (k = 0; k < 3; k++)
    {
        step[k] = flip[k] ? -(ptrdiff_t)st[perm[k]] : (ptrdiff_t)st[perm[k]];
        if (flip[k])
            first += (ptrdiff_t)(dims[perm[k]] - 1) * (ptrdiff_t)st[perm[k]];
    }
    for (z = 0; z < dims[perm[2]]; z++)
        for (y = 0; y < dims[perm[1]]; y++)
        {
            ptrdiff_t p = first + y * step[1] + z * step[2];

            for (x = 0; x < dims[perm[0]]; x++, i++, p += step[0])
            {
                if (inverse)
                    memcpy(dst + (size_t)p * size, src + i * size, size);
                else
                    memcpy(dst + i * size, src + (size_t)p * size, size);
            }
        }
}

/**
 * \brief The working grid of a template series.
 *
 * The grid covers the box between the centres of the corner voxels of the
 * templates, with an integer number of voxels per axis: the number of
 * template voxels times the ratio of the voxel sizes.  Its axes run towards
 * right, anterior and superior, whatever the storage order of the templates.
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
                            int gdims[3], double gmat[16], double gvox[3])
{
    double rmat[16], total = 1.0;
    int perm[3], flip[3], rdims[3], r, k;

    if (!tdims || !tmat || !gdims || !gmat || !gvox || !isfinite(vox) || !(vox > 0.0) ||
        tdims[0] < 2 || tdims[1] < 2 || tdims[2] < 2)
        return 1;
    if (CAT_SegmentGridRas(tmat, tdims, perm, flip, rdims, rmat))
        return 1;
    memcpy(gmat, rmat, sizeof(rmat));
    for (k = 0; k < 3; k++)
    {
        const double tv = sqrt(rmat[k] * rmat[k] + rmat[4 + k] * rmat[4 + k] +
                               rmat[8 + k] * rmat[8 + k]);
        const double m = floor(rdims[k] * tv / vox + 0.5);
        double ratio;

        if (vox > tv * (1.0 + 1e-6) || !(m >= 2.0) || m > 32767.0)
            return 1;
        gdims[k] = (int)m;
        total *= m;
        /* the corner voxels of both grids share their centres */
        ratio = (double)(rdims[k] - 1) / (m - 1.0);
        for (r = 0; r < 3; r++)
            gmat[4 * r + k] = rmat[4 * r + k] * ratio;
        gvox[k] = tv * ratio;
    }
    return total > (double)CAT_SEGMENT_GRID_MAX;
}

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
int CAT_SegmentGridMap(const double mat_a[16], const double affine[16], const double mat_b[16],
                       double b2a[16], double a2b[16])
{
    double t[16], inv[16];

    CAT_AffineMul(affine, mat_a, t);
    if (mat_inv(t, inv))
        return 1;
    CAT_AffineMul(inv, mat_b, b2a);
    return mat_inv(b2a, a2b);
}

typedef struct
{
    const float *in;
    const int *id;
    const double *m;
    int kernel;
    const int *od;
    float *out;
    int z0, z1;
} sample_args_t;

/* Trilinear value at a position inside [0, d - 1] of every axis. */
static float
trilinear(const float *in, const int d[3], const double p[3])
{
    const size_t sy = (size_t)d[0], sz = (size_t)d[0] * d[1];
    double f[3], v0, v1;
    const float *o;
    int i0[3], k;

    for (k = 0; k < 3; k++)
    {
        i0[k] = (int)p[k];
        if (i0[k] > d[k] - 2)
            i0[k] = d[k] - 2;
        f[k] = p[k] - i0[k];
    }
    o = in + i0[0] + sy * i0[1] + sz * i0[2];
    v0 = ((1.0 - f[0]) * o[0] + f[0] * o[1]) * (1.0 - f[1]) +
         ((1.0 - f[0]) * o[sy] + f[0] * o[sy + 1]) * f[1];
    o += sz;
    v1 = ((1.0 - f[0]) * o[0] + f[0] * o[1]) * (1.0 - f[1]) +
         ((1.0 - f[0]) * o[sy] + f[0] * o[sy + 1]) * f[1];
    return (float)(v0 * (1.0 - f[2]) + v1 * f[2]);
}

static void *
sample_worker(void *arg)
{
    const sample_args_t *a = (const sample_args_t *)arg;
    const double *m = a->m;
    const int *d = a->id;
    size_t i = (size_t)a->z0 * a->od[0] * a->od[1];
    int x, y, z, k;

    for (z = a->z0; z < a->z1; z++)
        for (y = 0; y < a->od[1]; y++)
            for (x = 0; x < a->od[0]; x++, i++)
            {
                double p[3];
                int inside = 1;

                for (k = 0; k < 3; k++)
                {
                    p[k] = m[4 * k] * x + m[4 * k + 1] * y + m[4 * k + 2] * z + m[4 * k + 3];
                    if (a->kernel == CAT_GRID_NEAREST)
                    {
                        p[k] = rint(p[k]);
                        inside = inside && p[k] >= 0.0 && p[k] <= d[k] - 1.0;
                    }
                    else if (a->kernel == CAT_GRID_CLAMP)
                    {
                        if (!(p[k] >= 0.0))
                            p[k] = 0.0;
                        if (p[k] > d[k] - 1.0)
                            p[k] = d[k] - 1.0;
                    }
                    else
                    {
                        /* rounding of the matrix must not lose the border */
                        if (p[k] < 0.0 && p[k] > -1e-6)
                            p[k] = 0.0;
                        if (p[k] > d[k] - 1.0 && p[k] < d[k] - 1.0 + 1e-6)
                            p[k] = d[k] - 1.0;
                        inside = inside && p[k] >= 0.0 && p[k] <= d[k] - 1.0;
                    }
                }
                if (!inside)
                    a->out[i] = 0.0f;
                else if (a->kernel == CAT_GRID_NEAREST)
                    a->out[i] = a->in[(size_t)p[0] +
                                      d[0] * ((size_t)p[1] + (size_t)d[1] * (size_t)p[2])];
                else
                    a->out[i] = trilinear(a->in, d, p);
            }
    return NULL;
}

/**
 * \brief Resample a volume through a voxel-to-voxel matrix.
 *
 * \param in     (in)  volume, x fastest
 * \param idims  (in)  its dimensions, each at least 2
 * \param o2i    (in)  from a voxel of the output to a voxel of the input
 *                     (row-major, 0-based)
 * \param kernel (in)  CAT_GRID_*; with CAT_GRID_LINEAR an output voxel beside
 *                     one that is not finite is not finite
 * \param odims  (in)  dimensions of the output
 * \param out    (out) odims
 */
void CAT_SegmentGridSample(const float *in, const int idims[3], const double o2i[16],
                           int kernel, const int odims[3], float *out)
{
    sample_args_t args[GRID_MAX_THREADS];
    int t, nt = cat_parallel_nthreads(odims[2]);

    if (nt > GRID_MAX_THREADS)
        nt = GRID_MAX_THREADS;
    for (t = 0; t < nt; t++)
    {
        args[t].in = in;
        args[t].id = idims;
        args[t].m = o2i;
        args[t].kernel = kernel;
        args[t].od = odims;
        args[t].out = out;
        args[t].z0 = (int)((long)odims[2] * t / nt);
        args[t].z1 = (int)((long)odims[2] * (t + 1) / nt);
    }
    cat_parallel_run(nt, sample_worker, args, sizeof(args[0]));
}

/**
 * \brief Bring an image onto the working grid.
 *
 * Quadratic B-spline interpolation, as T1Prep resamples the scan.  Voxels
 * without data (0) keep a coefficient of 0, and a grid voxel whose nearest
 * image voxel holds no data in valid is 0.
 *
 * \param img   (in)  image, x fastest; every voxel finite
 * \param valid (in)  optional (NULL: img): the image that says where there is
 *                    data (not 0) -- the one a filter was applied to
 * \param dims  (in)  dimensions of both, each at least 2
 * \param g2i   (in)  from a voxel of the grid to a voxel of the image
 * \param gdims (in)  dimensions of the grid
 * \param out   (out) gdims
 * \return 0 on success, 2 if memory ran out (bspline_sample() ends the
 *         process if its own does)
 */
int CAT_SegmentGridImage(const float *img, const float *valid, const int dims[3],
                         const double g2i[16], const int gdims[3], float *out)
{
    const size_t n = (size_t)gdims[0] * gdims[1] * gdims[2];
    float *pos = (float *)malloc(sizeof(float) * 3 * n), *data;
    int d[3], x, y, z, k;
    size_t i = 0;

    if (!pos)
        return 2;
    for (k = 0; k < 3; k++)
        d[k] = dims[k];
    /* positions for bspline_sample(): -1 and 1 are the outer voxel centres */
    for (z = 0; z < gdims[2]; z++)
        for (y = 0; y < gdims[1]; y++)
            for (x = 0; x < gdims[0]; x++, i++)
                for (k = 0; k < 3; k++)
                {
                    const double p = g2i[4 * k] * x + g2i[4 * k + 1] * y + g2i[4 * k + 2] * z +
                                     g2i[4 * k + 3];

                    pos[3 * i + k] = (float)(2.0 * p / (d[k] - 1) - 1.0);
                }
    bspline_sample(img, d, pos, n, out, 1, 1, 1, 0.0f);
    free(pos);

    data = (float *)malloc(sizeof(float) * n);
    if (!data)
        return 2;
    CAT_SegmentGridSample(valid ? valid : img, dims, g2i, CAT_GRID_NEAREST, gdims, data);
    for (i = 0; i < n; i++)
        if (data[i] == 0.0f)
            out[i] = 0.0f;
    free(data);
    return 0;
}
