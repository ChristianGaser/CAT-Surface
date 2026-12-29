/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 */

#include "CAT_Vol.h"
#include "CAT_Math.h"
#include "CAT_VolPbt.h"

/* volume_io/basic.h defines 'private' as 'static'; undo that macro so
   identifiers named 'private' are not silently rewritten. */
#undef private

#if !defined(_WIN32) && !defined(_WIN64)
#include <pthread.h>
#endif

#ifndef MAX_NTHREADS
#define MAX_NTHREADS 4 /* Overhead is otherwise too large */
#endif

/**
 * \brief Run a worker on several threads and wait for all of them.
 *
 * Minimal pthreads fan-out helper.  Each of the `nthreads` workers receives
 * the address of its own pre-filled argument slot (args + t*argsz), which
 * carries the [ini, fin) index range it owns.  Threads are joined before
 * returning, so this behaves as a parallel-for with an implicit barrier --
 * the replacement for the former OpenMP `#pragma omp parallel for
 * schedule(static)` regions.  On Windows (no pthreads) the workers run
 * sequentially, matching the convxy_float fallback elsewhere in this file.
 * A worker whose thread cannot be created runs in the calling thread.
 *
 * \param nthreads (in) number of workers, from cat_parallel_nthreads()
 * \param worker   (in) function run once per argument slot
 * \param args     (in) array of nthreads argument slots
 * \param argsz    (in) size of one argument slot in bytes
 */
void
cat_parallel_run(int nthreads, void *(*worker)(void *), void *args, size_t argsz)
{
    int t;
#if defined(_WIN32) || defined(_WIN64)
    for (t = 0; t < nthreads; ++t)
        worker((char *)args + (size_t)t * argsz);
#else
    pthread_t *threads = (pthread_t *)calloc((size_t)nthreads, sizeof(pthread_t));
    char *started = (char *)calloc((size_t)nthreads, 1);
    if (!threads || !started)
    {
        /* Out of memory for the handle arrays: run sequentially. */
        free(threads);
        free(started);
        for (t = 0; t < nthreads; ++t)
            worker((char *)args + (size_t)t * argsz);
        return;
    }
    for (t = 0; t < nthreads; ++t)
    {
        void *slot = (char *)args + (size_t)t * argsz;

        /* A thread that cannot be created must not cost its share of the
           work, and its handle must not be joined: run the worker here. */
        started[t] = (pthread_create(&threads[t], NULL, worker, slot) == 0);
        if (!started[t])
            worker(slot);
    }
    for (t = 0; t < nthreads; ++t)
    {
        if (started[t])
            pthread_join(threads[t], NULL);
    }
    free(threads);
    free(started);
#endif
}

/**
 * \brief Number of worker threads for a loop over n_units independent units.
 *
 * \param n_units (in) number of units the work can be split into (e.g. slices)
 * \return min(n_units, MAX_NTHREADS), at least 1
 */
int
cat_parallel_nthreads(int n_units)
{
    int n = (n_units < MAX_NTHREADS) ? n_units : MAX_NTHREADS;
    return (n < 1) ? 1 : n;
}

/**
 * \brief Convert a linear index to 3D array coordinates.
 *
 * This function calculates the x, y, and z coordinates corresponding to a linear index
 * in a 3D array. It's useful for converting a 1D array index to 3D coordinates in a volume.
 *
 * \param i The linear index in the array.
 * \param x Pointer to store the calculated x-coordinate.
 * \param y Pointer to store the calculated y-coordinate.
 * \param z Pointer to store the calculated z-coordinate.
 * \param sxy Product of the dimensions in the x and y directions (sx * sy).
 * \param sx The dimension in the x direction.
 */
void ind2sub(int i, int *x, int *y, int *z, int sxy, int sx)
{
    int j = i % sxy; // Modulo to find position within a single z-plane

    *z = (int)floor((double)i / (double)sxy); // Calculate z-coordinate
    *y = (int)floor((double)j / (double)sx);  // Calculate y-coordinate
    *x = j % sx;                              // Calculate x-coordinate
}

/**
 * \brief Convert 3D array coordinates to a linear index.
 *
 * This function calculates the linear index corresponding to the x, y, and z coordinates
 * in a 3D array. It is useful for accessing elements in a linearly stored 3D array.
 *
 * Boundary handling is implemented to ensure the coordinates stay within the array limits.
 *
 * \param x The x-coordinate in the array.
 * \param y The y-coordinate in the array.
 * \param z The z-coordinate in the array.
 * \param s Array containing the dimensions of the 3D array.
 *
 * \return The linear index corresponding to the provided 3D coordinates.
 *
 * See Also:
 *  - ind2sub function for the inverse operation.
 */
int sub2ind(int x, int y, int z, int s[3])
{
    // Boundary handling to ensure coordinates are within array limits
    x = (x < 0) ? 0 : (x > s[0] - 1) ? s[0] - 1
                                     : x;
    y = (y < 0) ? 0 : (y > s[1] - 1) ? s[1] - 1
                                     : y;
    z = (z < 0) ? 0 : (z > s[2] - 1) ? s[2] - 1
                                     : z;

    // Calculate and return the linear index
    return z * s[0] * s[1] + y * s[0] + x;
}

/* Per-thread arguments for one filter pass of localstat_double (one [ini,fin)
   slab of z-planes).  Each worker reads `input` (whole volume) and writes its
   own disjoint z-slab of `buffer`, so no locking is required. */
typedef struct
{
    double *input;
    double *buffer;
    unsigned char *mask;
    int dims[3];
    int dist;
    int stat_func;
    int use_euclidean_dist;
    int size_kernel;
    int ini, fin; /* z-range owned by this worker */
} localstat_args;

static void *
localstat_worker(void *p)
{
    localstat_args a = *(localstat_args *)p;
    int x, y, z, n, ni, ii, jj, kk, idx;
    double *arr = (double *)malloc(sizeof(double) * a.size_kernel *
                                   a.size_kernel * a.size_kernel);

    if (!arr)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    for (z = a.ini; z < a.fin; z++)
        for (y = 0; y < a.dims[1]; y++)
            for (x = 0; x < a.dims[0]; x++)
            {
                idx = sub2ind(x, y, z, a.dims);
                n = 0;

                // Check for NaNs, Infinities
                if (isnan(a.input[idx]) || !isfinite(a.input[idx]))
                    continue;

                // Check for optional mask
                if (a.mask && a.mask[idx] == 0)
                    continue;

                // Iterate through kernel
                for (ii = -a.dist; ii <= a.dist; ii++)
                    for (jj = -a.dist; jj <= a.dist; jj++)
                        for (kk = -a.dist; kk <= a.dist; kk++)
                        {
                            ni = sub2ind(x + ii, y + jj, z + kk, a.dims);

                            // Check for NaNs, Infinities
                            if (isnan(a.input[ni]) || !isfinite(a.input[ni]))
                                continue;

                            // Check for optional mask
                            if (a.mask && a.mask[ni] == 0)
                                continue;

                            // Check for Euclidean distance if required
                            if (a.use_euclidean_dist && sqrtf((float)((ii * ii) + (jj * jj) + (kk * kk))) > (float)a.dist)
                                continue;

                            arr[n] = a.input[ni];
                            n++;
                        }

                // Calculate local statistics based on the selected function
                switch (a.stat_func)
                {
                case F_MEAN:
                    a.buffer[idx] = (double)get_mean_double(arr, n, 0);
                    break;
                case F_MEDIAN:
                    a.buffer[idx] = (double)get_median_double(arr, n, 0);
                    break;
                case F_STD:
                    a.buffer[idx] = (double)get_std_double(arr, n, 0);
                    break;
                case F_MIN:
                    a.buffer[idx] = (double)get_min_double(arr, n, 0);
                    break;
                case F_MAX:
                    a.buffer[idx] = (double)get_max_double(arr, n, 0);
                    break;
                default:
                    fprintf(stderr, "Data Function %d not handled\n", a.stat_func);
                    break;
                }
            }

    free(arr);
    return NULL;
}

/**
 * \brief Calculate local statistics for a 3D float array.
 *
 * This function calculates mean, median, min, max, and standard deviation
 * within a defined distance from voxel center for each element in a 3D double array. It
 * optionally uses a Euclidean (instead of block) distance to restrict the search area and
 * an optional mask to optimize performance.
 *
 * \param input              (in/out) 3D double array, replaced by the result
 * \param mask               (in)     optional mask; voxels with 0 are skipped (NULL: all)
 * \param dims               (in)     dimensions of the array
 * \param dist               (in)     search distance from the voxel centre (1..10)
 * \param stat_func          (in)     statistic (F_MEAN, F_MEDIAN, ...)
 * \param iters              (in)     number of iterations
 * \param use_euclidean_dist (in)     non-zero for Euclidean instead of block distance
 *
 * Note: The function modifies the input array to store the results.
 */
static void localstat_double(double *input, unsigned char *mask, int dims[3], int dist,
                      int stat_func, int iters, int use_euclidean_dist)
{
    int i, t, it, nthreads;
    double *buffer;
    localstat_args *args;
    int nvox = dims[0] * dims[1] * dims[2], size_kernel;

    // Check for distance parameter
    if ((dist < 1) || (dist > 10))
    {
        printf("Distance parameter should be in the range 1..10.\n");
        exit(EXIT_FAILURE);
    }

    size_kernel = (2 * dist) + 1;

    // Memory allocation
    buffer = (double *)malloc(sizeof(double) * nvox);

    // Check memory allocation success
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    // Initialize buffer to input so masked/NaN voxels keep their value
    for (i = 0; i < nvox; i++)
        buffer[i] = input[i];

    // Partition the z-planes across worker threads (static schedule)
    nthreads = (dims[2] < MAX_NTHREADS) ? dims[2] : MAX_NTHREADS;
    if (nthreads < 1)
        nthreads = 1;

    args = (localstat_args *)malloc((size_t)nthreads * sizeof(localstat_args));
    if (!args)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }
    for (t = 0; t < nthreads; t++)
    {
        args[t].input = input;
        args[t].buffer = buffer;
        args[t].mask = mask;
        args[t].dims[0] = dims[0];
        args[t].dims[1] = dims[1];
        args[t].dims[2] = dims[2];
        args[t].dist = dist;
        args[t].stat_func = stat_func;
        args[t].use_euclidean_dist = use_euclidean_dist;
        args[t].size_kernel = size_kernel;
        args[t].ini = (t * dims[2]) / nthreads;
        args[t].fin = ((t + 1) * dims[2]) / nthreads;
    }

    // Main filter process: each iteration filters input -> buffer in parallel
    // (the thread join is the barrier), then copies buffer back to input.
    for (it = 0; it < iters; it++)
    {
        cat_parallel_run(nthreads, localstat_worker, args, sizeof(localstat_args));
        memcpy(input, buffer, sizeof(double) * nvox);
    }

    // Free allocated memory
    free(args);
    free(buffer);
}

/**
 * \brief Local statistic over a voxel neighbourhood, for any NIfTI datatype.
 *
 * Converts the volume to double, runs the statistic within dist voxels of
 * every voxel and converts the result back in-place.
 *
 * \param data               (in/out) volume of type datatype, replaced by the result
 * \param mask               (in)     optional mask; voxels with 0 are skipped (NULL: all)
 * \param dims               (in)     volume dimensions {nx, ny, nz}
 * \param dist               (in)     search distance from the voxel centre, 1..10 voxels
 * \param stat_func          (in)     statistic: F_MEAN, F_MIN, F_MAX, F_STD, F_MEDIAN, ...
 *                                   (0=mean, 1=min, 2=max, 3=std, 7=median, 12=close,
 *                                   13=open; see CAT_VolLocalStat)
 * \param iters              (in)     number of iterations
 * \param use_euclidean_dist (in)     non-zero for a Euclidean, zero for a block neighbourhood
 * \param datatype           (in)     NIfTI datatype code of data (DT_FLOAT32, ...)
 */
void localstat3(void *data, unsigned char *mask, int dims[3], int dist,
                int stat_func, int iters, int use_euclidean_dist, int datatype)
{
    int nvox;
    double *buffer;

    // Check for distance parameter
    if ((dist < 1) || (dist > 10))
    {
        printf("Distance parameter should be in the range 1..10.\n");
        exit(EXIT_FAILURE);
    }

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (double *)malloc(sizeof(double) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, nvox, datatype);
    localstat_double(buffer, mask, dims, dist, stat_func, iters, use_euclidean_dist);
    convert_output_type(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Apply median filtering to a 3D volume.
 *
 * Applies median filtering using a 3x3x3 neighborhood with optional masking.
 * Median filtering removes noise while preserving edges better than Gaussian smoothing.
 * The computation is performed on a double-precision buffer regardless of input datatype.
 *
 * \param data      (in/out) void pointer to volume data; type given by datatype parameter
 * \param mask      (in)     optional unsigned char mask (NULL to process entire volume)
 * \param dims      (in)     {nx, ny, nz} dimension array
 * \param iters     (in)     number of median filtering iterations
 * \param datatype  (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void median3(void *data, unsigned char *mask, int dims[3], int iters, int datatype)
{
    int nvox;
    double *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (double *)malloc(sizeof(double) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, nvox, datatype);

    /* use kernel 3x3x3 */
    localstat_double(buffer, mask, dims, 1, F_MEDIAN, iters, 0);
    convert_output_type(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Trilinearly interpolated volume value at a point.
 *
 * With nii_ptr the point is given in world coordinates (mm) and mapped to
 * voxel space through the inverse of sto_xyz; without it, (x, y, z) are voxel
 * coordinates. NaN and infinite neighbours are left out of the weighting.
 *
 * \param vol     (in) float volume
 * \param x       (in) x coordinate
 * \param y       (in) y coordinate
 * \param z       (in) z coordinate
 * \param dims    (in) volume dimensions {nx, ny, nz}
 * \param nii_ptr (in) header providing the world-to-voxel mapping, or NULL
 * \return interpolated value, or NaN if no neighbour is finite
 */
float isoval(float *vol, float x, float y, float z, int dims[3], nifti_image *nii_ptr)
{
    float seg = 0.0, n = 0.0;
    float world_coords[3] = {x, y, z}; // Define world coordinates (in mm)
    int i;

    // Convert from world to voxel space if NIfTI pointer is defined
    if (nii_ptr)
    {
        mat44 mat = nii_ptr->sto_xyz;                 // Transformation matrix
        mat44 inverse_mat = nifti_mat44_inverse(mat); // Inverse transformation matrix

        // Convert world coordinates to voxel coordinates
        x = world_coords[0] * inverse_mat.m[0][0] + world_coords[1] * inverse_mat.m[0][1] +
            world_coords[2] * inverse_mat.m[0][2] + inverse_mat.m[0][3];
        y = world_coords[0] * inverse_mat.m[1][0] + world_coords[1] * inverse_mat.m[1][1] +
            world_coords[2] * inverse_mat.m[1][2] + inverse_mat.m[1][3];
        z = world_coords[0] * inverse_mat.m[2][0] + world_coords[1] * inverse_mat.m[2][1] +
            world_coords[2] * inverse_mat.m[2][2] + inverse_mat.m[2][3];
    }

    // Floor coordinates for interpolation
    float fx = floor(x), fy = floor(y), fz = floor(z);
    float cx = floor(x + 1), cy = floor(y + 1), cz = floor(z + 1);

    // Weight factors for interpolation
    float wfx = cx - x, wfy = cy - y, wfz = cz - z;
    float wcx = x - fx, wcy = y - fy, wcz = z - fz;
    float N[8], W[8]; // Neighbours and their weights

    // Calculate value of the 8 neighbours and their distance weight
    for (i = 0; i < 8; i++)
    {
        int ix = (i & 1) ? cx : fx;
        int iy = (i & 2) ? cy : fy;
        int iz = (i & 4) ? cz : fz;

        N[i] = vol[sub2ind(ix, iy, iz, dims)];
        W[i] = ((i & 1) ? wcx : wfx) * ((i & 2) ? wcy : wfy) * ((i & 4) ? wcz : wfz);

        // Perform interpolation using neighbours and weights
        if (!isnan(N[i]) && isfinite(N[i]))
        {
            seg += N[i] * W[i];
            n += W[i];
        }
    }

    // Return interpolated value or NaN if unable to interpolate
    return n > 0.0 ? seg / n : FNAN;
}

/* ------------------------ Row-pass worker ------------------------- */
static void *
conv_row_worker(void *p)
{
    conv_args_row a = *(conv_args_row *)p;

    /* per-thread temporary buffer for a whole row */
    float *tbuf = (float *)malloc((size_t)a.xdim * sizeof(float));
    int x, y, k;

    if (!tbuf)
    {
        return NULL;
    }

    for (y = a.ini; y < a.fin; ++y)
    {
        /* copy row y to buffer & sanitise NaNs/Infs */
        for (x = 0; x < a.xdim; ++x)
        {
            tbuf[x] = a.out[x + y * a.xdim];
            if (!isfinite(tbuf[x]))
                tbuf[x] = 0.0f;
        }
        /* horizontal (x) convolution */
        for (x = 0; x < a.xdim; ++x)
        {
            double sum1 = 0.0;
            int fstart = ((x - a.xoff >= a.xdim) ? x - a.xdim - a.xoff + 1 : 0);
            int fend = ((x - (a.xoff + a.fxdim) < 0) ? x - a.xoff + 1 : a.fxdim);
            for (k = fstart; k < fend; ++k)
                sum1 += (double)tbuf[x - a.xoff - k] * a.filtx[k];
            a.out[x + y * a.xdim] = (float)sum1;
        }
    }

    free(tbuf);
    return NULL;
}

/* ------------------------ Column-pass worker ---------------------- */
static void *
conv_col_worker(void *p)
{
    conv_args_col a = *(conv_args_col *)p;

    /* per-thread temporary buffer for a whole column */
    float *tbuf = (float *)malloc((size_t)a.ydim * sizeof(float));
    int x, y, k;

    if (!tbuf)
    {
        return NULL;
    }

    for (x = a.ini; x < a.fin; ++x)
    {
        /* copy column x to buffer */
        for (y = 0; y < a.ydim; ++y)
            tbuf[y] = a.out[x + y * a.xdim];

        /* vertical (y) convolution writing back to out */
        for (y = 0; y < a.ydim; ++y)
        {
            double sum1 = 0.0;
            int fstart = ((y - a.yoff >= a.ydim) ? y - a.ydim - a.yoff + 1 : 0);
            int fend = ((y - (a.yoff + a.fydim) < 0) ? y - a.yoff + 1 : a.fydim);
            for (k = fstart; k < fend; ++k)
                sum1 += (double)tbuf[y - a.yoff - k] * a.filty[k];
            a.out[y * a.xdim + x] = (float)sum1;
        }
    }

    free(tbuf);
    return NULL;
}

/* ===================== Multithreaded convxy_float ===================== */
/**
 * \brief Apply 2D convolution to a slice of data.
 *
 * This function applies a slice-wise 2D convolution to a given input data array
 * using specified filter kernels along x and y dimensions. The result is stored
 * in the output array.
 *
 * \param out   Slice to convolve in place, indexed x + y*xdim.
 * \param xdim  Number of columns of the slice.
 * \param ydim  Number of rows of the slice.
 * \param filtx Kernel along x, fxdim samples.
 * \param filty Kernel along y, fydim samples.
 * \param fxdim Length of filtx.
 * \param fydim Length of filty.
 * \param xoff  Origin of filtx within the kernel.
 * \param yoff  Origin of filty within the kernel.
 * \param buff  Buffer for intermediate results (single-thread fallback only).
 *
 * Notes:
 * This is a slightly modified function from spm_conv_vol.c from SPM12.
 *
 * In multithreaded mode, per-thread temporary buffers are used internally.
 * The 'buff' argument is only used in the single-thread fallback.
 */
static void convxy_float(float *out, int xdim, int ydim,
                         double *filtx, double *filty,
                         int fxdim, int fydim,
                         int xoff, int yoff,
                         float *buff)
{
    /* choose thread counts similarly to CAT_Sanlm.c style (cap at 8) */
    int Nthreads_row = (ydim < MAX_NTHREADS) ? ydim : MAX_NTHREADS;
    int Nthreads_col = (xdim < MAX_NTHREADS) ? xdim : MAX_NTHREADS;
    int t;
    if (Nthreads_row < 1)
        Nthreads_row = 1;
    if (Nthreads_col < 1)
        Nthreads_col = 1;

    /* If only one thread would be used overall, keep the original serial path. */
    if (Nthreads_row == 1 && Nthreads_col == 1)
    {
        int x, y, k;
        for (y = 0; y < ydim; y++)
        {
            for (x = 0; x < xdim; x++)
            {
                buff[x] = out[x + y * xdim];
                if (!isfinite(buff[x]))
                    buff[x] = 0.0f;
            }
            for (x = 0; x < xdim; x++)
            {
                double sum1 = 0.0;
                int fstart = ((x - xoff >= xdim) ? x - xdim - xoff + 1 : 0);
                int fend = ((x - (xoff + fxdim) < 0) ? x - xoff + 1 : fxdim);
                for (k = fstart; k < fend; k++)
                    sum1 += (double)buff[x - xoff - k] * filtx[k];
                out[x + y * xdim] = (float)sum1;
            }
        }
        for (x = 0; x < xdim; x++)
        {
            for (y = 0; y < ydim; y++)
                buff[y] = out[x + y * xdim];

            for (y = 0; y < ydim; y++)
            {
                double sum1 = 0.0;
                int fstart = ((y - yoff >= ydim) ? y - ydim - yoff + 1 : 0);
                int fend = ((y - (yoff + fydim) < 0) ? y - yoff + 1 : fydim);
                for (k = fstart; k < fend; k++)
                    sum1 += (double)buff[y - yoff - k] * filty[k];
                out[y * xdim + x] = (float)sum1;
            }
        }
        return;
    }

    /* -------------------- Pass 1: parallel across rows -------------------- */
#if defined(_WIN32) || defined(_WIN64)
    /* Sequential execution on Windows (no pthread dependency) */
    conv_args_row *RowArgs = (conv_args_row *)malloc((size_t)Nthreads_row * sizeof(conv_args_row));
    for (t = 0; t < Nthreads_row; ++t)
    {
        int ini = (t * ydim) / Nthreads_row;
        int fin = ((t + 1) * ydim) / Nthreads_row;

        RowArgs[t].out = out;
        RowArgs[t].xdim = xdim;
        RowArgs[t].ydim = ydim;
        RowArgs[t].filtx = filtx;
        RowArgs[t].filty = filty;
        RowArgs[t].fxdim = fxdim;
        RowArgs[t].fydim = fydim;
        RowArgs[t].xoff = xoff;
        RowArgs[t].yoff = yoff;
        RowArgs[t].ini = ini;
        RowArgs[t].fin = fin;

        conv_row_worker(&RowArgs[t]);
    }
    free(RowArgs);
#else
    pthread_t *RowThreads = (pthread_t *)calloc((size_t)Nthreads_row, sizeof(pthread_t));
    conv_args_row *RowArgs = (conv_args_row *)calloc((size_t)Nthreads_row, sizeof(conv_args_row));
    for (t = 0; t < Nthreads_row; ++t)
    {
        int ini = (t * ydim) / Nthreads_row;
        int fin = ((t + 1) * ydim) / Nthreads_row;

        RowArgs[t].out = out;
        RowArgs[t].xdim = xdim;
        RowArgs[t].ydim = ydim;
        RowArgs[t].filtx = filtx;
        RowArgs[t].filty = filty;
        RowArgs[t].fxdim = fxdim;
        RowArgs[t].fydim = fydim;
        RowArgs[t].xoff = xoff;
        RowArgs[t].yoff = yoff;
        RowArgs[t].ini = ini;
        RowArgs[t].fin = fin;

        pthread_create(&RowThreads[t], NULL, conv_row_worker, &RowArgs[t]);
    }
    for (t = 0; t < Nthreads_row; ++t)
        pthread_join(RowThreads[t], NULL);
    free(RowThreads);
    free(RowArgs);
#endif

    /* ------------------- Pass 2: parallel across columns ------------------ */
#if defined(_WIN32) || defined(_WIN64)
    /* Sequential execution on Windows (no pthread dependency) */
    conv_args_col *ColArgs = (conv_args_col *)malloc((size_t)Nthreads_col * sizeof(conv_args_col));
    for (t = 0; t < Nthreads_col; ++t)
    {
        int ini = (t * xdim) / Nthreads_col;
        int fin = ((t + 1) * xdim) / Nthreads_col;

        ColArgs[t].out = out;
        ColArgs[t].xdim = xdim;
        ColArgs[t].ydim = ydim;
        ColArgs[t].filtx = filtx;
        ColArgs[t].filty = filty;
        ColArgs[t].fxdim = fxdim;
        ColArgs[t].fydim = fydim;
        ColArgs[t].xoff = xoff;
        ColArgs[t].yoff = yoff;
        ColArgs[t].ini = ini;
        ColArgs[t].fin = fin;

        conv_col_worker(&ColArgs[t]);
    }
    free(ColArgs);
#else
    pthread_t *ColThreads = (pthread_t *)calloc((size_t)Nthreads_col, sizeof(pthread_t));
    conv_args_col *ColArgs = (conv_args_col *)calloc((size_t)Nthreads_col, sizeof(conv_args_col));
    for (t = 0; t < Nthreads_col; ++t)
    {
        int ini = (t * xdim) / Nthreads_col;
        int fin = ((t + 1) * xdim) / Nthreads_col;

        ColArgs[t].out = out;
        ColArgs[t].xdim = xdim;
        ColArgs[t].ydim = ydim;
        ColArgs[t].filtx = filtx;
        ColArgs[t].filty = filty;
        ColArgs[t].fxdim = fxdim;
        ColArgs[t].fydim = fydim;
        ColArgs[t].xoff = xoff;
        ColArgs[t].yoff = yoff;
        ColArgs[t].ini = ini;
        ColArgs[t].fin = fin;

        pthread_create(&ColThreads[t], NULL, conv_col_worker, &ColArgs[t]);
    }
    for (t = 0; t < Nthreads_col; ++t)
        pthread_join(ColThreads[t], NULL);
    free(ColThreads);
    free(ColArgs);
#endif
}

/* ---------- Stage 1: compute 2D convxy for each z-slice in parallel ---------- */

/* forward decl of convxy_float already in the same file */
static void convxy_float(float *out, int xdim, int ydim,
                         double *filtx, double *filty,
                         int fxdim, int fydim,
                         int xoff, int yoff,
                         float *buff);

static void *
convxyz_stage1_worker(void *p)
{
    convxyz_s1_args_t a = *(convxyz_s1_args_t *)p;
    const int xy = a.xdim * a.ydim;

    /* Per-thread temp buffer used by convxy_float in serial path */
    float *buff = (float *)malloc((size_t)((a.ydim > a.xdim) ? a.ydim : a.xdim) * sizeof(float));
    int i, z;

    if (!buff)
    {
        return NULL;
    }

    for (z = a.z_ini; z < a.z_fin; ++z)
    {
        float *dst = a.convxy_vol + (size_t)z * xy;
        const float *src = a.iVol + (size_t)z * xy;

        /* copy slice z into dst; convxy_float works in-place on dst */
        for (i = 0; i < xy; ++i)
            dst[i] = src[i];

        /* 2D convolution (may itself be multi-threaded as implemented) */
        convxy_float(dst, a.xdim, a.ydim,
                     (double *)a.filtx, (double *)a.filty,
                     a.fxdim, a.fydim, a.xoff, a.yoff,
                     buff);
    }

    free(buff);
    return NULL;
}

/* ---------- Stage 2: z-direction 1D convolution per output slice in parallel ---------- */

static void *
convxyz_stage2_worker(void *p)
{
    convxyz_s2_args_t a = *(convxyz_s2_args_t *)p;
    const int xy = a.xdim * a.ydim;
    int k, idx, z_out;

    for (z_out = a.z_out_ini; z_out < a.z_out_fin; ++z_out)
    {
        /* Map to loop variable 'z' from original code:
           z = z_out + fzdim + zoff - 1  */
        const int z = z_out + a.fzdim + a.zoff - 1;

        /* original bounds:
           fstart = ((z >= zdim) ? z - zdim + 1 : 0);
           fend   = ((z - fzdim < 0) ? z + 1 : fzdim); */
        const int fstart = (z >= a.zdim) ? (z - a.zdim + 1) : 0;
        const int fend = (z - a.fzdim < 0) ? (z + 1) : a.fzdim;

        /* normaliser sum2 */
        double sum2 = 0.0;
        for (k = fstart; k < fend; ++k)
            sum2 += a.filtz[k];

        float *obuf = a.oVol + (size_t)z_out * xy;

        if (sum2 != 0.0)
        {
            for (idx = 0; idx < xy; ++idx)
            {
                double sum1 = 0.0;
                for (k = fstart; k < fend; ++k)
                {
                    const int z_src = z - k; /* guaranteed 0..zdim-1 */
                    sum1 += a.filtz[k] * (double)a.convxy_vol[(size_t)z_src * xy + idx];
                }
                obuf[idx] = (float)(sum1 / sum2);
            }
        }
        else
        {
            for (idx = 0; idx < xy; ++idx)
                obuf[idx] = 0.0f;
        }
    }

    return NULL;
}

/* ========================= Multithreaded convxyz_float ========================= */
/**
 * \brief Apply 3D convolution to a volume.
 *
 * This function applies 3D convolution to a given volume using separate 1D
 * filter kernels along x, y, and z dimensions. The output is stored in a
 * separate output volume.
 *
 * \param iVol  Input volume for convolution.
 * \param filtx Kernel along x, fxdim samples.
 * \param filty Kernel along y, fydim samples.
 * \param filtz Kernel along z, fzdim samples.
 * \param fxdim Length of filtx.
 * \param fydim Length of filty.
 * \param fzdim Length of filtz.
 * \param xoff  Origin of filtx within the kernel.
 * \param yoff  Origin of filty within the kernel.
 * \param zoff  Origin of filtz within the kernel.
 * \param oVol  Output volume where the convolution result is stored.
 * \param dims Array containing the dimensions of the input volume.
 *
 * \return 0 on successful completion.
 *
 * Notes:
 * The function applies a slice-wise 2D convolution using 'convxy_float'
 * and then combines these results to achieve 3D convolution. It allocates
 * temporary buffers for intermediate results and performs necessary memory
 * management.
 * This is a slightly modified function from spm_conv_vol.c from SPM12
 * Two-parallel-stage implementation (slice 2D conv, then z-accumulation).
 *  No locks needed: each thread works on disjoint z (or z_out) ranges.
 *  Memory: uses one temporary volume convxy_vol[z][y][x].
 */
static int convxyz_float(float *iVol, double *filtx, double *filty, double *filtz,
                  int fxdim, int fydim, int fzdim,
                  int xoff, int yoff, int zoff, float *oVol, int dims[3])
{
    const int xdim = dims[0];
    const int ydim = dims[1];
    const int zdim = dims[2];
    const int xy = xdim * ydim;
    int i;

    if (xdim <= 0 || ydim <= 0 || zdim <= 0 || fxdim <= 0 || fydim <= 0 || fzdim <= 0)
        return 0;

    /* temp storage for all convxy slices */
    float *convxy_vol = (float *)malloc((size_t)zdim * xy * sizeof(float));
    if (!convxy_vol)
    {
        fprintf(stderr, "Memory allocation error (convxy_vol)\n");
        exit(EXIT_FAILURE);
    }

    /* ---------------- Stage 1: parallel convxy over z ---------------- */
    {
        int Nthreads = (zdim < MAX_NTHREADS) ? zdim : MAX_NTHREADS;
        if (Nthreads < 1)
            Nthreads = 1;

#if defined(_WIN32) || defined(_WIN64)
        /* Sequential execution on Windows (no pthread dependency) */
        convxyz_s1_args_t *Args = (convxyz_s1_args_t *)malloc((size_t)Nthreads * sizeof(convxyz_s1_args_t));
        if (!Args)
        {
            fprintf(stderr, "Memory allocation error (threads stage1)\n");
            exit(EXIT_FAILURE);
        }
        for (i = 0; i < Nthreads; ++i)
        {
            int ini = (i * zdim) / Nthreads;
            int fin = ((i + 1) * zdim) / Nthreads;

            Args[i].iVol = iVol;
            Args[i].xdim = xdim;
            Args[i].ydim = ydim;
            Args[i].zdim = zdim;
            Args[i].filtx = filtx;
            Args[i].filty = filty;
            Args[i].fxdim = fxdim;
            Args[i].fydim = fydim;
            Args[i].xoff = xoff;
            Args[i].yoff = yoff;
            Args[i].convxy_vol = convxy_vol;
            Args[i].z_ini = ini;
            Args[i].z_fin = fin;

            convxyz_stage1_worker(&Args[i]);
        }
        free(Args);
#else
        pthread_t *ThreadList = (pthread_t *)calloc((size_t)Nthreads, sizeof(pthread_t));
        convxyz_s1_args_t *Args = (convxyz_s1_args_t *)calloc((size_t)Nthreads, sizeof(convxyz_s1_args_t));
        if (!ThreadList || !Args)
        {
            fprintf(stderr, "Memory allocation error (threads stage1)\n");
            exit(EXIT_FAILURE);
        }
        for (i = 0; i < Nthreads; ++i)
        {
            int ini = (i * zdim) / Nthreads;
            int fin = ((i + 1) * zdim) / Nthreads;

            Args[i].iVol = iVol;
            Args[i].xdim = xdim;
            Args[i].ydim = ydim;
            Args[i].zdim = zdim;
            Args[i].filtx = filtx;
            Args[i].filty = filty;
            Args[i].fxdim = fxdim;
            Args[i].fydim = fydim;
            Args[i].xoff = xoff;
            Args[i].yoff = yoff;
            Args[i].convxy_vol = convxy_vol;
            Args[i].z_ini = ini;
            Args[i].z_fin = fin;

            pthread_create(&ThreadList[i], NULL, convxyz_stage1_worker, &Args[i]);
        }
        for (i = 0; i < Nthreads; ++i)
            pthread_join(ThreadList[i], NULL);
        free(ThreadList);
        free(Args);
#endif
    }

    /* ---------------- Stage 2: parallel z-accumulation ---------------- */
    {
        int Nthreads = (zdim < MAX_NTHREADS) ? zdim : MAX_NTHREADS;
        if (Nthreads < 1)
            Nthreads = 1;

#if defined(_WIN32) || defined(_WIN64)
        /* Sequential execution on Windows (no pthread dependency) */
        convxyz_s2_args_t *Args = (convxyz_s2_args_t *)malloc((size_t)Nthreads * sizeof(convxyz_s2_args_t));
        if (!Args)
        {
            fprintf(stderr, "Memory allocation error (threads stage2)\n");
            exit(EXIT_FAILURE);
        }
        for (i = 0; i < Nthreads; ++i)
        {
            int ini = (i * zdim) / Nthreads;
            int fin = ((i + 1) * zdim) / Nthreads;

            Args[i].convxy_vol = convxy_vol;
            Args[i].oVol = oVol;
            Args[i].xdim = xdim;
            Args[i].ydim = ydim;
            Args[i].zdim = zdim;
            Args[i].filtz = filtz;
            Args[i].fzdim = fzdim;
            Args[i].zoff = zoff;
            Args[i].z_out_ini = ini;
            Args[i].z_out_fin = fin;

            convxyz_stage2_worker(&Args[i]);
        }
        free(Args);
#else
        pthread_t *ThreadList = (pthread_t *)calloc((size_t)Nthreads, sizeof(pthread_t));
        convxyz_s2_args_t *Args = (convxyz_s2_args_t *)calloc((size_t)Nthreads, sizeof(convxyz_s2_args_t));
        if (!ThreadList || !Args)
        {
            fprintf(stderr, "Memory allocation error (threads stage2)\n");
            exit(EXIT_FAILURE);
        }
        for (i = 0; i < Nthreads; ++i)
        {
            int ini = (i * zdim) / Nthreads;
            int fin = ((i + 1) * zdim) / Nthreads;

            Args[i].convxy_vol = convxy_vol;
            Args[i].oVol = oVol;
            Args[i].xdim = xdim;
            Args[i].ydim = ydim;
            Args[i].zdim = zdim;
            Args[i].filtz = filtz;
            Args[i].fzdim = fzdim;
            Args[i].zoff = zoff;
            Args[i].z_out_ini = ini;
            Args[i].z_out_fin = fin;

            pthread_create(&ThreadList[i], NULL, convxyz_stage2_worker, &Args[i]);
        }
        for (i = 0; i < Nthreads; ++i)
            pthread_join(ThreadList[i], NULL);
        free(ThreadList);
        free(Args);
#endif
    }

    free(convxy_vol);
    return 0;
}

/**
 * \brief Apply Gaussian smoothing to a 3D volume.
 *
 * This function performs Gaussian smoothing on a 3D volume. The size of the
 * Gaussian kernel is defined by the Full Width at Half Maximum (FWHM) parameter.
 * Optionally, the function can perform smoothing only inside a specified mask
 * and correct the smoothed values based on the mask.
 *
 * \param vol Pointer to the 3D volume to be smoothed.
 * \param dims Array containing the dimensions of the volume.
 * \param voxelsize Array containing the size of each voxel.
 * \param fwhm Array containing the FWHM values for each dimension.
 * \param use_mask Flag to indicate whether masked smoothing should be used.
 *
 * Notes:
 *  - The function calculates the Gaussian kernel based on FWHM and voxel size.
 *  - Masked smoothing excludes zero-valued voxels and adjusts the smoothing accordingly.
 */
static void smooth_float(float *vol, int dims[3], double voxelsize[3], double fwhm[3], int use_mask)
{
    int i;
    double xsum, ysum, zsum;
    double *x, *y, *z, s[3];
    int xyz[3], nvox, sum_mask;
    float *mask;
    unsigned char *mask2;

    nvox = dims[0] * dims[1] * dims[2];

    // Calculate the standard deviation and kernel size based on FWHM and voxel size
    for (i = 0; i < 3; i++)
    {
        s[i] = fwhm[i] / voxelsize[i];
        if (s[i] < 1.0)
            s[i] = 1.0;
        s[i] /= sqrt(8.0 * log(2.0));
        xyz[i] = (int)round(6.0 * s[i]);
    }

    // Memory allocation for Gaussian kernels
    x = (double *)malloc(sizeof(double) * ((2 * xyz[0]) + 1));
    y = (double *)malloc(sizeof(double) * ((2 * xyz[1]) + 1));
    z = (double *)malloc(sizeof(double) * ((2 * xyz[2]) + 1));

    if (!x || !y || !z)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    // Initialize and build the mask for masked smoothing
    if (use_mask)
    {
        mask = (float *)malloc(sizeof(float) * nvox);
        mask2 = (unsigned char *)malloc(sizeof(unsigned char) * nvox);

        if (!mask || !mask2)
        {
            fprintf(stderr, "Memory allocation error\n");
            exit(EXIT_FAILURE);
        }
        sum_mask = 0;
        // Build the mask based on the volume data
        for (i = 0; i < nvox; i++)
        {
            if (vol[i] == 0.0)
            {
                mask[i] = 0.0;
                mask2[i] = 0;
            }
            else
            {
                mask[i] = 1.0;
                mask2[i] = 1;
                sum_mask++;
            }
        }
    }

    // Build the Gaussian kernel
    for (i = -xyz[0]; i <= xyz[0]; i++)
        x[i + xyz[0]] = exp(-pow((double)i, 2) / (2.0 * pow(s[0], 2)));
    for (i = -xyz[1]; i <= xyz[1]; i++)
        y[i + xyz[1]] = exp(-pow((double)i, 2) / (2.0 * pow(s[1], 2)));
    for (i = -xyz[2]; i <= xyz[2]; i++)
        z[i + xyz[2]] = exp(-pow((double)i, 2) / (2.0 * pow(s[2], 2)));

    // Normalize the Gaussian kernel
    xsum = ysum = zsum = 0.0;
    for (i = 0; i < ((2 * xyz[0]) + 1); i++)
        xsum += x[i];
    for (i = 0; i < ((2 * xyz[1]) + 1); i++)
        ysum += y[i];
    for (i = 0; i < ((2 * xyz[2]) + 1); i++)
        zsum += z[i];
    for (i = 0; i < ((2 * xyz[0]) + 1); i++)
        x[i] /= xsum;
    for (i = 0; i < ((2 * xyz[1]) + 1); i++)
        y[i] /= ysum;
    for (i = 0; i < ((2 * xyz[2]) + 1); i++)
        z[i] /= zsum;

    // Apply convolution with the Gaussian kernel
    convxyz_float(vol, x, y, z, ((2 * xyz[0]) + 1), ((2 * xyz[1]) + 1), ((2 * xyz[2]) + 1), -xyz[0], -xyz[1], -xyz[2], vol, dims);

    // Apply masked smoothing if selected
    if (use_mask)
    {
        if (sum_mask > 0)
        {
            convxyz_float(mask, x, y, z, ((2 * xyz[0]) + 1), ((2 * xyz[1]) + 1), ((2 * xyz[2]) + 1), -xyz[0], -xyz[1], -xyz[2], mask, dims);
            for (i = 0; i < nvox; i++)
            {
                vol[i] = mask2[i] > 0 ? vol[i] / mask[i] : 0.0;
            }
        }
        free(mask);
        free(mask2);
    }

    // Free allocated memory for the Gaussian kernels
    free(x);
    free(y);
    free(z);
}

/**
 * \brief Smooth a 3D volume with a Gaussian filter.
 *
 * Applies Gaussian smoothing to a 3D volume with specified full-width half-maximum (FWHM).
 * Smoothing is applied independently along x, y, and z axes using separable convolution.
 * Handles automatic data type conversion for any supported datatype.
 *
 * \param data       (in/out) void pointer to volume data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz} dimension array
 * \param voxelsize  (in)     voxel spacing in mm; used to scale FWHM to physical units
 * \param fwhm       (in)     {fwhm_x, fwhm_y, fwhm_z} smoothing kernel FWHM in mm
 * \param use_mask   (in)     unused/reserved for compatibility (pass 0)
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void smooth3(void *data, int dims[3], double voxelsize[3], double fwhm[3], int use_mask, int datatype)
{
    int nvox;
    float *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);
    smooth_float(buffer, dims, voxelsize, fwhm, use_mask);
    convert_output_type_float(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Euclidean distance transform with an optional nearest-source lookup.
 *
 * For every voxel whose input value is <= 0 or NaN the function computes the
 * Euclidean distance (in physical units given by `voxelsize`) to the nearest
 * positive-valued voxel. An optional binary mask `M` restricts the computation:
 * voxels with M[i]==0 are left at distance 0 and are never updated.
 *
 * When `replace > 0` the output is not the distance field but a
 * nearest-neighbour interpolation: every masked voxel receives the *value* of
 * the closest positive source voxel.
 *
 * If `src` and `src_out` are both given, `src_out` additionally receives the
 * value that `src` holds at the nearest source voxel. The distance itself is
 * measured centre-to-centre, but the boundary a thresholded source set stands
 * for does not run through those centres; it sits a sub-voxel distance beyond
 * them, and how far is encoded in the partial volume of the source voxel.
 * Callers that need a distance to the boundary rather than to the centre can
 * recover it from `src_out` (see CAT_VolComputePbt).
 *
 * Algorithm: two-pass (forward + backward) chamfer propagation over a
 * 14-connected half-neighbourhood. Coordinates are tracked explicitly
 * (x/y/z loops) to avoid per-voxel ind2sub/sub2ind overhead and to allow
 * inlined boundary checks without costly abs() comparisons.
 *
 * \param V         (in/out) float volume; positive values are distance sources
 * \param M         (in)     optional uint8 mask (same dims); NULL = all-ones
 * \param dims      (in)     {nx, ny, nz}
 * \param voxelsize (in)     voxel spacing; NULL -> {1,1,1}
 * \param replace   (in)     0 = output distances; >0 = output nearest values
 * \param src       (in)     optional array sampled at the nearest source; NULL to skip
 * \param src_out   (out)    optional array receiving src[nearest source]; NULL to skip
 */
void euclidean_distance_src(float *V, unsigned char *M, int dims[3], double *voxelsize,
                            int replace, const float *src, float *src_out)
{
    const int nx = dims[0];
    const int ny = dims[1];
    const int nz = dims[2];
    const int nxy = nx * ny;
    const int nvox = nxy * nz;

    float s1, s2, s3;
    if (!voxelsize)
    {
        s1 = s2 = s3 = 1.0f;
    }
    else
    {
        s1 = (float)fabs(voxelsize[0]);
        s2 = (float)fabs(voxelsize[1]);
        s3 = (float)fabs(voxelsize[2]);
    }
    const float s12 = sqrtf(s1 * s1 + s2 * s2);
    const float s13 = sqrtf(s1 * s1 + s3 * s3);
    const float s23 = sqrtf(s2 * s2 + s3 * s3);
    const float s123 = sqrtf(s1 * s1 + s2 * s2 + s3 * s3);

    /*
     * Half-neighbourhood: 13 neighbours with index < current in the
     * forward scan (and > current in the backward scan), plus the
     * self-entry at position 0 which is never selected.
     *   dx,dy,dz give the coordinate offsets; nd the step cost.
     */
    static const int dx[14] = {0, 1, -1, 0, 1, -1, 0, 1, -1, 0, 1, -1, 0, 1};
    static const int dy[14] = {0, 0, 1, 1, 1, 0, 0, 0, -1, -1, -1, 1, 1, 1};
    /* dz: first 5 are dz=0 (same slice), next 9 are dz=1 (previous slice) */
    static const int dz[14] = {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    /* Neighbour step distances -- filled in below from voxel sizes */
    const float nd[14] = {0.0, s1, s12, s2, s12, s13, s3, s13, s123, s23, s123, s123, s23, s123};

    float *D;
    float *buffer = NULL;
    unsigned int *I;
    int init_M = 0;
    int i;

    D = (float *)malloc(sizeof(float) * nvox);
    I = (unsigned int *)malloc(sizeof(unsigned int) * nvox);
    if (replace > 0)
    {
        buffer = (float *)malloc(sizeof(float) * nvox);
        if (buffer)
            memcpy(buffer, V, nvox * sizeof(float));
    }
    if (!D || !I || ((replace > 0) && !buffer))
    {
        fprintf(stderr, "Memory allocation error in euclidean_distance\n");
        exit(EXIT_FAILURE);
    }

    if (!M)
    {
        M = (unsigned char *)malloc(sizeof(unsigned char) * nvox);
        if (!M)
        {
            fprintf(stderr, "Memory allocation error in euclidean_distance\n");
            exit(EXIT_FAILURE);
        }
        init_M = 1;
        memset(M, 1, (size_t)nvox);
    }

    /* Initialise D (distance) and I (source index) */
    for (i = 0; i < nvox; i++)
    {
        if (V[i] <= 0.000001f || isnan(V[i]))
            D[i] = FLT_MAX;
        else
            D[i] = 0.0f;
        I[i] = (unsigned int)i;
    }

    /* ---- Forward pass (increasing linear index) ---- */
    {
        int x, y, z;
        for (z = 0; z < nz; ++z)
        {
            for (y = 0; y < ny; ++y)
            {
                for (x = 0; x < nx; ++x)
                {
                    const int idx = x + y * nx + z * nxy;
                    if (D[idx] == 0.0f || M[idx] == 0)
                        continue;

                    float bestD = D[idx];
                    int bestN = 0;
                    int n;

                    for (n = 1; n < 14; ++n)
                    {
                        const int nx2 = x - dx[n];
                        const int ny2 = y - dy[n];
                        const int nz2 = z - dz[n];
                        if (nx2 < 0 || nx2 >= nx ||
                            ny2 < 0 || ny2 >= ny ||
                            nz2 < 0 || nz2 >= nz)
                            continue;
                        const int ni = nx2 + ny2 * nx + nz2 * nxy;
                        const float cand = D[ni] + nd[n];
                        if (cand < bestD)
                        {
                            bestD = cand;
                            bestN = n;
                        }
                    }

                    if (bestN > 0)
                    {
                        const int ni = (x - dx[bestN]) + (y - dy[bestN]) * nx + (z - dz[bestN]) * nxy;
                        I[idx] = I[ni];
                        /* Exact Euclidean distance from source voxel */
                        const int si = (int)I[idx];
                        const int sx2 = si % nx;
                        const int sy2 = (si / nx) % ny;
                        const int sz2 = si / nxy;
                        const float ddx = (float)(x - sx2) * s1;
                        const float ddy = (float)(y - sy2) * s2;
                        const float ddz = (float)(z - sz2) * s3;
                        D[idx] = sqrtf(ddx * ddx + ddy * ddy + ddz * ddz);
                    }
                }
            }
        }
    }

    /* ---- Backward pass (decreasing linear index) ---- */
    {
        int x, y, z;
        for (z = nz - 1; z >= 0; --z)
        {
            for (y = ny - 1; y >= 0; --y)
            {
                for (x = nx - 1; x >= 0; --x)
                {
                    const int idx = x + y * nx + z * nxy;
                    if (D[idx] == 0.0f || M[idx] == 0)
                        continue;

                    float bestD = D[idx];
                    int bestN = 0;
                    int n;

                    for (n = 1; n < 14; ++n)
                    {
                        /* Reverse direction: add offsets instead of subtracting */
                        const int nx2 = x + dx[n];
                        const int ny2 = y + dy[n];
                        const int nz2 = z + dz[n];
                        if (nx2 < 0 || nx2 >= nx ||
                            ny2 < 0 || ny2 >= ny ||
                            nz2 < 0 || nz2 >= nz)
                            continue;
                        const int ni = nx2 + ny2 * nx + nz2 * nxy;
                        const float cand = D[ni] + nd[n];
                        if (cand < bestD)
                        {
                            bestD = cand;
                            bestN = n;
                        }
                    }

                    if (bestN > 0)
                    {
                        const int ni = (x + dx[bestN]) + (y + dy[bestN]) * nx + (z + dz[bestN]) * nxy;
                        I[idx] = I[ni];
                        const int si = (int)I[idx];
                        const int sx2 = si % nx;
                        const int sy2 = (si / nx) % ny;
                        const int sz2 = si / nxy;
                        const float ddx = (float)(x - sx2) * s1;
                        const float ddy = (float)(y - sy2) * s2;
                        const float ddz = (float)(z - sz2) * s3;
                        D[idx] = sqrtf(ddx * ddx + ddy * ddy + ddz * ddz);
                    }
                }
            }
        }
    }

    /* Write output */
    for (i = 0; i < nvox; i++)
        V[i] = (M[i] == 0 || D[i] == FLT_MAX) ? 0.0f : D[i];

    if (replace > 0)
    {
        for (i = 0; i < nvox; ++i)
            V[i] = buffer[I[i]];
        free(buffer);
    }

    /* Value of `src` at the nearest source voxel. Source voxels keep I[i]==i
       (both passes skip them), so they map to themselves, and voxels that were
       masked out or never reached fall back to their own value, which makes any
       correction derived from this a no-op there. */
    if (src && src_out)
    {
        for (i = 0; i < nvox; ++i)
            src_out[i] = (M[i] == 0 || D[i] == FLT_MAX) ? src[i] : src[I[i]];
    }

    free(D);
    free(I);
    if (init_M)
        free(M);
}

/**
 * \brief Euclidean distance transform (see euclidean_distance_src()).
 *
 * Thin wrapper that keeps the historical signature; equivalent to calling
 * euclidean_distance_src() with no nearest-source output.
 *
 * \param V         (in/out) float volume; positive values are distance sources
 * \param M         (in)     optional uint8 mask (same dims); NULL = all-ones
 * \param dims      (in)     {nx, ny, nz}
 * \param voxelsize (in)     voxel spacing; NULL -> {1,1,1}
 * \param replace   (in)     0 = output distances; >0 = output nearest values
 */
void euclidean_distance(float *V, unsigned char *M, int dims[3], double *voxelsize, int replace)
{
    euclidean_distance_src(V, M, dims, voxelsize, replace, NULL, NULL);
}

/**
 * \brief Intensity-limited region growing with distance- and intensity-weighted path cost.
 *
 * Grows labels from an initial seed map into unlabeled voxels while enforcing a
 * monotonic intensity constraint:
 *
 *   intensity(neighbour) <= intensity(current) + limit
 *
 * The propagation cost combines geometric neighbour distance and an intensity term:
 *
 *   cost = w_dist * neighbour_distance + w_int * intensity_cost
 *
 * with weights `dd = {w_dist, w_int}`. The behaviour matches the historical
 * `cat_vol_downcut` MEX implementation, including support for a legacy default
 * intensity cost when `dd == NULL`.
 *
 *
 *
 * \param labels     (in/out) float seed label map; 0 marks unlabeled voxels
 * \param intensity  (in)     float intensity image used for monotonic growth constraint
 * \param dist       (out)    float distance/path-cost map (may be NULL if not needed)
 * \param dims       (in)     volume dimensions {nx, ny, nz}
 * \param limit      (in)     intensity limit for neighbour acceptance
 * \param voxelsize  (in)     voxel spacing {sx, sy, sz}; NULL -> {1,1,1}
 * \param dd         (in)     distance/intensity weights {w_dist, w_int}; NULL -> {0.1, 10}
 */
void downcut_float(float *labels, const float *intensity, float *dist,
                   int dims[3], double limit, double voxelsize[3], double dd[2])
{
    static const int DX[26] = {
        1, -1, 0, 0, 0, 0,
        -1, 1, -1, 1,
        -1, 1, -1, 1,
        0, 0, 0, 0,
        -1, 1, -1, 1,
        -1, 1, -1, 1};
    static const int DY[26] = {
        0, 0, 1, -1, 0, 0,
        -1, -1, 1, 1,
        0, 0, 0, 0,
        -1, 1, -1, 1,
        -1, -1, 1, 1,
        -1, -1, 1, 1};
    static const int DZ[26] = {
        0, 0, 0, 0, 1, -1,
        0, 0, 0, 0,
        -1, -1, 1, 1,
        -1, -1, 1, 1,
        -1, -1, -1, -1,
        1, 1, 1, 1};

    const int nx = dims[0];
    const int ny = dims[1];
    const int nz = dims[2];
    const int xy = nx * ny;
    const int nvox = nx * ny * nz;

    float *seed_labels;
    float *dist_map;
    int i, n;
    int active_count = 0;
    int changed = 1;
    int iter = 0;
    const int maxiter = 2000;
    int offsets[26];
    float ndist[26];
    int own_dist = 0;
    const int use_legacy_default_cost = (dd == NULL);

    float sx = 1.0f, sy = 1.0f, sz = 1.0f;
    float w_dist = 0.1f, w_int = 10.0f;
    const float limit_f = (float)limit;

    if (!labels || !intensity || !dims)
    {
        fprintf(stderr, "Invalid NULL input in downcut_float\n");
        exit(EXIT_FAILURE);
    }

    if (voxelsize)
    {
        sx = (float)fabs(voxelsize[0]);
        sy = (float)fabs(voxelsize[1]);
        sz = (float)fabs(voxelsize[2]);
    }

    if (dd)
    {
        w_dist = (float)dd[0];
        w_int = (float)dd[1];
    }

    seed_labels = (float *)malloc((size_t)nvox * sizeof(float));
    if (!seed_labels)
    {
        fprintf(stderr, "Memory allocation error in downcut_float\n");
        exit(EXIT_FAILURE);
    }

    if (dist)
        dist_map = dist;
    else
    {
        dist_map = (float *)malloc((size_t)nvox * sizeof(float));
        if (!dist_map)
        {
            free(seed_labels);
            fprintf(stderr, "Memory allocation error in downcut_float\n");
            exit(EXIT_FAILURE);
        }
        own_dist = 1;
    }

    const float s12 = (float)sqrt((double)sx * sx + (double)sy * sy);
    const float s13 = (float)sqrt((double)sx * sx + (double)sz * sz);
    const float s23 = (float)sqrt((double)sy * sy + (double)sz * sz);
    const float s123 = (float)sqrt((double)s12 * s12 + (double)sz * sz);

    const float nd_template[26] = {
        sx, sx, sy, sy, sz, sz,
        s12, s12, s12, s12,
        s13, s13, s13, s13,
        s23, s23, s23, s23,
        s123, s123, s123, s123,
        s123, s123, s123, s123};

    for (n = 0; n < 26; ++n)
    {
        offsets[n] = DX[n] + (DY[n] * nx) + (DZ[n] * xy);
        ndist[n] = nd_template[n];
    }

    for (i = 0; i < nvox; ++i)
    {
        float seed = labels[i];

        if (!isfinite(seed))
            seed = 0.0f;

        seed_labels[i] = seed;
        labels[i] = seed;

        if (seed == 0.0f)
            dist_map[i] = FLT_MAX;
        else if (seed == -FLT_MAX)
            dist_map[i] = -FLT_MAX;
        else
        {
            dist_map[i] = 0.0f;
            active_count++;
        }
    }

    while (active_count > 0 && iter < maxiter && changed > 0)
    {
        iter++;
        changed = 0;

        for (i = 0; i < nvox; ++i)
        {
            if (dist_map[i] <= 0.0f && dist_map[i] != -FLT_MAX)
            {
                int x, y, z;
                const int plane_offset = i % xy;

                if (dist_map[i] < 0.0f)
                    dist_map[i] = -dist_map[i];

                active_count--;

                z = i / xy;
                y = plane_offset / nx;
                x = plane_offset % nx;

                for (n = 0; n < 26; ++n)
                {
                    const int xn = x + DX[n];
                    const int yn = y + DY[n];
                    const int zn = z + DZ[n];
                    const int ni = i + offsets[n];

                    if (xn < 0 || xn >= nx || yn < 0 || yn >= ny || zn < 0 || zn >= nz)
                        continue;

                    if ((intensity[i] + limit_f) >= intensity[ni] && seed_labels[ni] == 0.0f)
                    {
                        float intensity_cost;
                        float distn;

                        if (use_legacy_default_cost)
                            intensity_cost = fmaxf(0.0f, 4.0f - fmaxf(0.0f, intensity[ni]));
                        else
                            intensity_cost = fmaxf(0.0f, fminf(1.0f, intensity[ni]));

                        distn = dist_map[i] + (w_dist * ndist[n]) + (w_int * intensity_cost);

                        if (dist_map[ni] != -FLT_MAX && fabsf(dist_map[ni]) > fabsf(distn))
                        {
                            if (dist_map[ni] > 0.0f)
                                active_count++;

                            changed++;
                            dist_map[ni] = -distn;
                            labels[ni] = labels[i];
                        }
                    }
                }

                if (dist_map[i] == 0.0f)
                    dist_map[i] = -FLT_MAX;
            }
        }
    }

    if (own_dist)
        free(dist_map);
    free(seed_labels);
}

/**
 * \brief Datatype-generic wrapper for downcut region growing.
 *
 * Converts `labels` and `intensity` from their input datatypes to floating-point,
 * runs downcut propagation, then converts results back to requested output datatypes
 * using `convert_input_type` and `convert_output_type`.
 *
 * \param labels            (in/out) generic label buffer
 * \param intensity         (in)     generic intensity buffer
 * \param dist              (out)    generic distance/path-cost buffer (NULL allowed)
 * \param dims              (in)     volume dimensions {nx, ny, nz}
 * \param limit             (in)     intensity limit for neighbour acceptance
 * \param voxelsize         (in)     voxel spacing {sx, sy, sz}; NULL -> {1,1,1}
 * \param dd                (in)     distance/intensity weights {w_dist, w_int}; NULL -> defaults
 * \param labels_datatype   (in)     datatype code of labels input/output
 * \param intensity_datatype (in)     datatype code of intensity input
 * \param dist_datatype     (in)     datatype code of dist output (ignored if dist==NULL)
 */
void downcut3(void *labels, void *intensity, void *dist,
              int dims[3], double limit, double voxelsize[3], double dd[2],
              int labels_datatype, int intensity_datatype, int dist_datatype)
{
    const int nvox = dims[0] * dims[1] * dims[2];
    double *labels_d;
    double *intensity_d;
    double *dist_d = NULL;
    float *labels_f;
    float *intensity_f;
    float *dist_f = NULL;
    int i;

    if (!labels || !intensity || !dims)
    {
        fprintf(stderr, "Invalid NULL input in downcut3\n");
        exit(EXIT_FAILURE);
    }

    labels_d = (double *)malloc((size_t)nvox * sizeof(double));
    intensity_d = (double *)malloc((size_t)nvox * sizeof(double));
    labels_f = (float *)malloc((size_t)nvox * sizeof(float));
    intensity_f = (float *)malloc((size_t)nvox * sizeof(float));

    if (dist)
    {
        dist_d = (double *)malloc((size_t)nvox * sizeof(double));
        dist_f = (float *)malloc((size_t)nvox * sizeof(float));
    }

    if (!labels_d || !intensity_d || !labels_f || !intensity_f || (dist && (!dist_d || !dist_f)))
    {
        free(labels_d);
        free(intensity_d);
        free(labels_f);
        free(intensity_f);
        free(dist_d);
        free(dist_f);
        fprintf(stderr, "Memory allocation error in downcut3\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(labels, labels_d, nvox, labels_datatype);
    convert_input_type(intensity, intensity_d, nvox, intensity_datatype);

    for (i = 0; i < nvox; ++i)
    {
        labels_f[i] = (float)labels_d[i];
        intensity_f[i] = (float)intensity_d[i];
    }

    downcut_float(labels_f, intensity_f, dist_f, dims, limit, voxelsize, dd);

    for (i = 0; i < nvox; ++i)
        labels_d[i] = (double)labels_f[i];
    convert_output_type(labels, labels_d, nvox, labels_datatype);

    if (dist)
    {
        for (i = 0; i < nvox; ++i)
            dist_d[i] = (double)dist_f[i];
        convert_output_type(dist, dist_d, nvox, dist_datatype);
    }

    free(labels_d);
    free(intensity_d);
    free(labels_f);
    free(intensity_f);
    free(dist_d);
    free(dist_f);
}

/**
 * \brief Apply Laplace filter on a 3D volume.
 *
 * This function performs Laplace filtering on a 3D volume. It filters the volume
 * within the intensity range defined by a mask until the changes are below a
 * specified threshold.
 *
 * \param SEG 3D single input matrix (volume to be filtered).
 * \param M 3D volume that defines the filter area (mask).
 * \param dims Array containing the dimensions of the volume.
 * \param TH Threshold controlling the number of iterations (maximum change allowed after an iteration).
 *
 * Notes:
 *  - The function iterates until the maximum difference in the filtered volume is
 *    less than the threshold or until it reaches the maximum number of iterations.
 *  - The function uses the neighbouring values to calculate the Laplace filtering.
 */
void laplace3R(float *SEG, unsigned char *M, int dims[3], double TH)
{
    const int x = dims[0];
    const int y = dims[1];

    const int z = dims[2];
    const int xy = x * y;
    const int nvox = x * y * z;

    // Indices of the neighbour and size of neighbours array
    const int NI[6] = {-1, 1, -x, x, -xy, xy};
    const int sN = sizeof(NI) / sizeof(NI[0]);

    int i, n, u, v, w, nu, nv, nw, ni, iter = 0, maxiter = 2000;
    float Nn, diff, maxdiffi, maxdiff = 1.0;

    // Allocate memory for Laplace calculation
    float *L1 = (float *)malloc(sizeof(float) * nvox);
    float *L2 = (float *)malloc(sizeof(float) * nvox);
    unsigned char *LN = (unsigned char *)malloc(sizeof(unsigned char) * nvox);

    // Check for successful memory allocation
    if (!L1 || !L2 || !LN)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    // Initialization
    for (i = 0; i < nvox; i++)
    {
        L1[i] = isnan(SEG[i]) ? FLT_MAX : SEG[i];
        L2[i] = L1[i];
        LN[i] = M[i];
    }

    // Iterative Laplace filtering
    while (maxdiff > TH && iter < maxiter)
    {
        maxdiffi = 0;
        iter++;
        for (i = 0; i < nvox; i++)
        {
            if (M[i] && LN[i])
            {
                ind2sub(i, &u, &v, &w, xy, x);

                // Read neighbour values
                L2[i] = 0.0;
                Nn = 0.0;
                for (n = 0; n < sN; n++)
                {
                    ni = i + NI[n];
                    ind2sub(ni, &nu, &nv, &nw, xy, x);
                    if (((ni < 0) || (ni >= nvox) || (abs(nu - u) > 1) || (abs(nv - v) > 1) || (abs(nw - w) > 1) || (L1[ni] == -FLT_MAX) || (L1[ni] == FLT_MAX)) == 0)
                    {
                        L2[i] += L1[ni];
                        Nn++;
                    }
                }

                L2[i] = Nn > 0 ? L2[i] / (float)Nn : L1[i];
                diff = fabs(L1[i] - L2[i]);
                if (diff > (TH / 10.0))
                {
                    for (n = 0; n < sN; n++)
                    {
                        ni = i + NI[n];
                        ind2sub(ni, &nu, &nv, &nw, xy, x);
                        if (((ni < 0) || (ni >= nvox) || (abs(nu - u) > 1) || (abs(nv - v) > 1) || (abs(nw - w) > 1) || (L1[ni] == -FLT_MAX) || (L1[ni] == FLT_MAX)) == 0)
                            LN[ni] = 1; /* if I change his neighbours it has to be recalculated */
                    }
                }
                LN[i] = 0;
                if (maxdiffi < diff)
                    maxdiffi = diff;
            }
        }
        maxdiff = maxdiffi;

        // Update L1 with the new values from L2
        for (i = 0; i < nvox; i++)
            L1[i] = L2[i];
    }

    // Copy the final result back into SEG
    for (i = 0; i < nvox; i++)
        SEG[i] = L1[i];

    // Free allocated memory
    free(L1);
    free(L2);
    free(LN);
}

/**
 * \brief Morphological erosion (binary) using the Euclidean distance transform.
 *
 * Thresholds the input to a binary mask M = (vol > th * max(vol)).
 * Erosion by radius 'dist' is implemented as:
 *
 *   E = { x | dist_to_background(x) > dist }.
 *
 * We compute distance to the background by running the distance transform
 * on the inverted mask (background==1), then thresholding:
 *
 *   E = ( EDT( 1 - M ) > dist ).
 *
 * \param vol        (in/out) float[dims[0]*dims[1]*dims[2]]; overwritten with 0/1
 * \param dims       (in)     {nx, ny, nz}
 * \param voxelsize  (in)     voxel spacing in mm (or consistent units)
 * \param dist       (in)     structuring radius in same units as voxelsize (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(vol) in [0,1]
 * \param mask       (in)     optional uint8 ROI mask (same dims); NULL = full volume.
 *                            Voxels with mask==0 keep their original foreground/background
 *                            classification and are excluded from the EDT sweep, which
 *                            speeds up computation when most of the volume is irrelevant.
 */
void dist_erode_float(float *vol, int dims[3], double voxelsize[3], double dist, double th,
                      unsigned char *mask)
{
    if (dist <= 0.0)
        return;

    const int nvox = dims[0] * dims[1] * dims[2];
    float *buffer = (float *)malloc(sizeof(float) * nvox);
    int i;

    if (!buffer)
    {
        fprintf(stderr, "Memory allocation error in dist_erode_float\n");
        exit(EXIT_FAILURE);
    }

    /* Threshold to binary mask relative to max */
    float max_vol = get_max(vol, nvox, 0, DT_FLOAT32);
    const float thr = (float)(th * (double)max_vol);

    /* Invert mask to measure distance to background (background = 1, object = 0) */
    for (i = 0; i < nvox; ++i)
        buffer[i] = (vol[i] > thr) ? 0.0f : 1.0f;

    /* Distance to background, then keep voxels farther than dist from background */
    euclidean_distance(buffer, mask, dims, voxelsize, 0);

    /* Threshold EDT result; outside-mask voxels keep original classification */
    for (i = 0; i < nvox; ++i)
    {
        if (mask && !mask[i])
            vol[i] = (vol[i] > thr) ? 1.0f : 0.0f;
        else
            vol[i] = (buffer[i] > (float)dist) ? 1.0f : 0.0f;
    }

    free(buffer);
}

/**
 * \brief Wrapper for morphological erosion (generic datatype).
 *
 * Applies dist_erode_float() by converting input to float, processing, and converting back.
 * This allows erosion to work with any supported image datatype (uint8, uint16, float, etc.).
 *
 * \param data       (in/out) void pointer to image data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz}
 * \param voxelsize  (in)     voxel spacing in mm (or consistent units)
 * \param dist       (in)     structuring radius in same units as voxelsize (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(data) in [0,1]
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void dist_erode(void *data, int dims[3], double voxelsize[3], double dist, double th, int datatype)
{
    int nvox;
    float *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);
    dist_erode_float(buffer, dims, voxelsize, dist, th, NULL);
    convert_output_type_float(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Morphological dilation (binary) using the Euclidean distance transform.
 *
 * Thresholds the input to a binary mask M = (vol > th * max(vol)).
 * Dilation by radius 'dist' is implemented as:
 *
 *   D = { x | dist_to_foreground(x) <= dist }.
 *
 * We compute distance to the *foreground* by running the distance transform
 * on the mask itself (foreground==1), then thresholding:
 *
 *   D = ( EDT( M ) <= dist ).
 *
 * To avoid clipping at the volume borders (growth beyond edges), we add a
 * zero-valued band of width floor(dist) around the image, run the transforms,
 * then copy the center region back (as in dist_close_float).
 *
 * \param vol        (in/out) float[dims[0]*dims[1]*dims[2]]; overwritten with 0/1
 * \param dims       (in)     {nx, ny, nz}
 * \param voxelsize  (in)     voxel spacing in mm (or consistent units)
 * \param dist       (in)     structuring radius in same units as voxelsize (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(vol) in [0,1]
 * \param mask       (in)     optional uint8 ROI mask (same dims); NULL = full volume.
 *                            Voxels with mask==0 keep their original foreground/background
 *                            classification and are excluded from the EDT sweep.
 */
void dist_dilate_float(float *vol, int dims[3], double voxelsize[3], double dist, double th,
                       unsigned char *mask)
{
    if (dist <= 0.0)
        return;

    /* pad band to avoid border clipping during dilation */
    const int band = (int)floor(dist);
    int d, i, x, y, z;

    int dims2[3];
    for (d = 0; d < 3; ++d)
        dims2[d] = dims[d] + 2 * band;
    const int nvox2 = dims2[0] * dims2[1] * dims2[2];

    float *buffer = (float *)malloc(sizeof(float) * nvox2);
    if (!buffer)
    {
        fprintf(stderr, "Memory allocation error in dist_dilate_float\n");
        exit(EXIT_FAILURE);
    }
    memset(buffer, 0, sizeof(float) * nvox2);

    const int nx = dims[0], ny = dims[1], nz = dims[2];

    /* Threshold to binary mask relative to max */
    const int nvox = nx * ny * nz;
    float max_vol = get_max(vol, nvox, 0, DT_FLOAT32);
    const float thr = (float)(th * (double)max_vol);

    /* Create padded mask when a ROI mask is provided */
    unsigned char *padded_mask = NULL;
    if (mask)
    {
        padded_mask = (unsigned char *)calloc((size_t)nvox2, sizeof(unsigned char));
        if (!padded_mask)
        {
            free(buffer);
            fprintf(stderr, "Memory allocation error in dist_dilate_float\n");
            exit(EXIT_FAILURE);
        }
        for (z = 0; z < nz; ++z)
            for (y = 0; y < ny; ++y)
                for (x = 0; x < nx; ++x)
                    padded_mask[sub2ind(x + band, y + band, z + band, dims2)] =
                        mask[sub2ind(x, y, z, dims)];
    }

    /* Embed thresholded mask into padded buffer at offset 'band' */
    for (z = 0; z < nz; ++z)
        for (y = 0; y < ny; ++y)
            for (x = 0; x < nx; ++x)
            {
                int dst = sub2ind(x + band, y + band, z + band, dims2);
                int src = sub2ind(x, y, z, dims);
                buffer[dst] = (vol[src] > thr) ? 1.0f : 0.0f;
            }

    /* Distance to foreground, then keep voxels within dist of the original mask */
    euclidean_distance(buffer, padded_mask, dims2, voxelsize, 0);
    for (i = 0; i < nvox2; ++i)
        buffer[i] = (buffer[i] <= (float)dist) ? 1.0f : 0.0f;

    /* Copy center region back; outside-mask voxels keep original classification */
    for (z = 0; z < nz; ++z)
        for (y = 0; y < ny; ++y)
            for (x = 0; x < nx; ++x)
            {
                int src = sub2ind(x + band, y + band, z + band, dims2);
                int dst = sub2ind(x, y, z, dims);
                if (mask && !mask[dst])
                    vol[dst] = (vol[dst] > thr) ? 1.0f : 0.0f;
                else
                    vol[dst] = buffer[src];
            }

    free(buffer);
    free(padded_mask);
}

/**
 * \brief Wrapper for morphological dilation (generic datatype).
 *
 * Applies dist_dilate_float() by converting input to float, processing, and converting back.
 * This allows dilation to work with any supported image datatype (uint8, uint16, float, etc.).
 * Growth is computed using the Euclidean distance transform with padding to avoid border clipping.
 *
 * \param data       (in/out) void pointer to image data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz}
 * \param voxelsize  (in)     voxel spacing in mm (or consistent units)
 * \param dist       (in)     structuring radius in same units as voxelsize (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(data) in [0,1]
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void dist_dilate(void *data, int dims[3], double voxelsize[3], double dist, double th, int datatype)
{
    int nvox;
    float *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);
    dist_dilate_float(buffer, dims, voxelsize, dist, th, NULL);
    convert_output_type_float(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Morphological closing (binary) using the Euclidean distance transform.
 *
 * Closing combines the operations:
 *   1. Dilation: expand foreground by radius 'dist'
 *   2. Erosion: shrink foreground by radius 'dist'
 *
 * This operation fills small holes (background regions surrounded by foreground)
 * while preserving overall shape. Computed via distance transform with padding
 * to prevent border clipping.
 *
 * \param vol        (in/out) float[dims[0]*dims[1]*dims[2]]; overwritten with 0/1
 * \param dims       (in)     {nx, ny, nz}
 * \param voxelsize  (in)     voxel spacing in mm (or consistent units)
 * \param dist       (in)     structuring radius in same units as voxelsize (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(vol) in [0,1]
 * \param mask       (in)     optional uint8 ROI mask (same dims); NULL = full volume.
 *                            When provided, the close is decomposed into a masked
 *                            dilation followed by a masked erosion for efficiency.
 */
void dist_close_float(float *vol, int dims[3], double voxelsize[3], double dist, double th,
                      unsigned char *mask)
{
    float *buffer;
    int i, x, y, z, j, band, dims2[3];
    float max_vol;
    int nvox2, nvox = dims[0] * dims[1] * dims[2];

    if (dist <= 0.0)
        return;

    /* With a mask, decompose into masked dilate + erode for correct handling */
    if (mask)
    {
        dist_dilate_float(vol, dims, voxelsize, dist, th, mask);
        dist_erode_float(vol, dims, voxelsize, dist, 0.5, mask);
        return;
    }

    max_vol = get_max(vol, nvox, 0, DT_FLOAT32);
    th *= (double)max_vol;

    /* add band with zeros to image to avoid clipping */
    band = floor(dist);
    for (i = 0; i < 3; i++)
        dims2[i] = dims[i] + 2 * band;
    nvox2 = dims2[0] * dims2[1] * dims2[2];

    buffer = (float *)malloc(sizeof(float) * dims2[0] * dims2[1] * dims2[2]);

    if (!buffer)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    memset(buffer, 0, sizeof(float) * nvox2);

    /* threshold input */
    for (z = 0; z < dims[2]; z++)
        for (y = 0; y < dims[1]; y++)
            for (x = 0; x < dims[0]; x++)
                buffer[sub2ind(x + band, y + band, z + band, dims2)] = (vol[sub2ind(x, y, z, dims)] > (float)th);

    euclidean_distance(buffer, NULL, dims2, voxelsize, 0);
    for (i = 0; i < nvox2; i++)
        buffer[i] = buffer[i] > (float)dist;

    euclidean_distance(buffer, NULL, dims2, voxelsize, 0);
    for (i = 0; i < nvox2; i++)
        buffer[i] = buffer[i] > (float)dist;

    /* return image */
    for (z = 0; z < dims[2]; z++)
        for (y = 0; y < dims[1]; y++)
            for (x = 0; x < dims[0]; x++)
                vol[sub2ind(x, y, z, dims)] = buffer[sub2ind(x + band, y + band, z + band, dims2)];

    free(buffer);
}

/**
 * \brief Wrapper for morphological closing (generic datatype).
 *
 * Applies dist_close_float() by converting input to float, processing, and converting back.
 * This allows closing to work with any supported image datatype (uint8, uint16, float, etc.).
 *
 * \param data       (in/out) void pointer to image data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz}
 * \param voxelsize  (in)     voxel spacing in mm (or consistent units)
 * \param dist       (in)     structuring radius in same units as voxelsize (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(data) in [0,1]
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void dist_close(void *data, int dims[3], double voxelsize[3], double dist, double th, int datatype)
{
    int nvox;
    float *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);
    dist_close_float(buffer, dims, voxelsize, dist, th, NULL);
    convert_output_type_float(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Morphological opening (binary) using the Euclidean distance transform.
 *
 * Opening combines the operations:
 *   1. Erosion: shrink foreground by radius 'dist'
 *   2. Dilation: expand foreground by radius 'dist'
 *
 * This operation removes small foreground objects (noise) while preserving the
 * shape of larger structures. Computed via distance transform on the thresholded
 * input without explicit padding.
 *
 * \param vol        (in/out) float[dims[0]*dims[1]*dims[2]]; overwritten with 0/1
 * \param dims       (in)     {nx, ny, nz}
 * \param voxelsize  (in)     voxel spacing in mm (or consistent units)
 * \param dist       (in)     structuring radius in same units as voxelsize (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(vol) in [0,1]
 * \param mask       (in)     optional uint8 ROI mask (same dims); NULL = full volume.
 *                            When provided, the open is decomposed into a masked
 *                            erosion followed by a masked dilation for efficiency.
 */
void dist_open_float(float *vol, int dims[3], double voxelsize[3], double dist, double th,
                     unsigned char *mask)
{
    float *buffer;
    int i, j;
    float max_vol;
    int nvox = dims[0] * dims[1] * dims[2];

    if (dist <= 0.0)
        return;

    /* With a mask, decompose into masked erode + dilate for correct handling */
    if (mask)
    {
        dist_erode_float(vol, dims, voxelsize, dist, th, mask);
        dist_dilate_float(vol, dims, voxelsize, dist, 0.5, mask);
        return;
    }

    max_vol = get_max(vol, nvox, 0, DT_FLOAT32);
    th *= (double)max_vol;

    buffer = (float *)malloc(sizeof(float) * nvox);

    if (!buffer)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    /* threshold input */
    for (i = 0; i < nvox; i++)
        buffer[i] = 1.0 - ((float)vol[i] > th);

    euclidean_distance(buffer, NULL, dims, voxelsize, 0);
    for (i = 0; i < nvox; i++)
        buffer[i] = buffer[i] > (float)dist;

    euclidean_distance(buffer, NULL, dims, voxelsize, 0);
    for (i = 0; i < nvox; i++)
        buffer[i] = buffer[i] <= (float)dist;

    /* return image */
    for (i = 0; i < nvox; i++)
        vol[i] = buffer[i];

    free(buffer);
}

/**
 * \brief Wrapper for morphological opening (generic datatype).
 *
 * Applies dist_open_float() by converting input to float, processing, and converting back.
 * This allows opening to work with any supported image datatype (uint8, uint16, float, etc.).
 *
 * \param data       (in/out) void pointer to image data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz}
 * \param voxelsize  (in)     voxel spacing in mm (or consistent units)
 * \param dist       (in)     structuring radius in same units as voxelsize (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(data) in [0,1]
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void dist_open(void *data, int dims[3], double voxelsize[3], double dist, double th, int datatype)
{
    int nvox;
    float *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);
    dist_open_float(buffer, dims, voxelsize, dist, th, NULL);
    convert_output_type_float(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Binary morphological erosion with a cubic structuring element.
 *
 * Thresholds input to a binary mask M = (vol > th * max(vol)), then erodes it
 * with a (2*niter+1)^3 cube -- the same as niter steps with a 3x3x3 cube --
 * using morph_box().  Voxels outside the volume are background on every face,
 * so a voxel within niter of the border is removed.
 *
 * \param vol        (in/out) float[dims[0]*dims[1]*dims[2]]; overwritten with 0/1
 * \param dims       (in)     {nx, ny, nz}
 * \param niter      (in)     number of erosion iterations (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(vol) in [0,1]
 */
void morph_erode_float(float *vol, int dims[3], int niter, double th)
{
    int j;
    float max_vol;
    int nvox = dims[0] * dims[1] * dims[2];
    unsigned char *mask;

    if (niter < 1)
        return;

    max_vol = get_max(vol, nvox, 0, DT_FLOAT32);
    th *= (double)max_vol;

    mask = (unsigned char *)malloc((size_t)nvox);
    if (!mask)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    /* threshold input */
    for (j = 0; j < nvox; j++)
        mask[j] = (unsigned char)(vol[j] > (float)th);

    morph_box(mask, mask, dims, niter, MORPH_BOX_ERODE);

    for (j = 0; j < nvox; j++)
        vol[j] = (float)mask[j];
    free(mask);
}

/**
 * \brief Wrapper for binary morphological erosion (generic datatype).
 *
 * Applies morph_erode_float() by converting input to float, processing, and converting back.
 * Erosion uses morph_box() with a (2*niter+1)^3 cube; outside the volume is background.
 *
 * \param data       (in/out) void pointer to image data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz}
 * \param niter      (in)     number of erosion iterations (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(data) in [0,1]
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void morph_erode(void *data, int dims[3], int niter, double th, int datatype)
{
    int nvox;
    float *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);
    morph_erode_float(buffer, dims, niter, th);
    convert_output_type_float(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Binary morphological dilation with a cubic structuring element.
 *
 * Thresholds input to a binary mask M = (vol > th * max(vol)), then dilates it
 * with a (2*niter+1)^3 cube -- the same as niter steps with a 3x3x3 cube --
 * using morph_box().  Growth stops at the border of the volume without
 * clipping what lies inside it.
 *
 * \param vol        (in/out) float[dims[0]*dims[1]*dims[2]]; overwritten with 0/1
 * \param dims       (in)     {nx, ny, nz}
 * \param niter      (in)     number of dilation iterations (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(vol) in [0,1]
 */
static void morph_dilate_float(float *vol, int dims[3], int niter, double th)
{
    int j;
    float max_vol;
    int nvox = dims[0] * dims[1] * dims[2];
    unsigned char *mask;

    if (niter < 1)
        return;

    max_vol = get_max(vol, nvox, 0, DT_FLOAT32);
    th *= (double)max_vol;

    mask = (unsigned char *)malloc((size_t)nvox);
    if (!mask)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    /* threshold input */
    for (j = 0; j < nvox; j++)
        mask[j] = (unsigned char)((double)vol[j] > th);

    morph_box(mask, mask, dims, niter, MORPH_BOX_DILATE);

    for (j = 0; j < nvox; j++)
        vol[j] = (float)mask[j];
    free(mask);
}

/**
 * \brief Wrapper for binary morphological dilation (generic datatype).
 *
 * Applies morph_dilate_float() by converting input to float, processing, and converting back.
 * Dilation uses morph_box() with a (2*niter+1)^3 cube, the same as niter 3x3x3 steps.
 *
 * \param data       (in/out) void pointer to image data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz}
 * \param niter      (in)     number of dilation iterations (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(data) in [0,1]
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void morph_dilate(void *data, int dims[3], int niter, double th, int datatype)
{
    int nvox;
    float *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);
    morph_dilate_float(buffer, dims, niter, th);
    convert_output_type_float(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Geodesic (region-constrained) binary dilation.
 *
 * Grows the foreground of \a mask by \a niter steps, but only into voxels
 * where \a region is non-zero; with \a region == NULL the growth is
 * unconstrained.  With \a alternate the neighbourhood alternates between the
 * 6- and the 26-connected one, starting with 6, which grows an octagon --
 * within ~8% of a sphere -- instead of the cube that repeated 26-connected
 * dilation produces.
 *
 * Only the voxels added in the previous two steps are revisited, so the cost
 * follows the surface of the growing front instead of the volume: measured
 * ~20x faster than one full pass per step on a 47 million voxel brain.  Two
 * steps have to be kept because a voxel reached by a 26-connected step has
 * only had its 6 neighbours examined when the next step is 6-connected.
 *
 * \param mask      (in/out) unsigned char[nvox]; non-zero is foreground, written as 0/1
 * \param region    (in)     unsigned char[nvox] or NULL; growth is confined to non-zero voxels
 * \param dims      (in)     {nx, ny, nz}
 * \param niter     (in)     number of dilation steps (<=0: no-op)
 * \param alternate (in)     non-zero: alternate 6- and 26-connected steps, starting with 6
 */
void morph_dilate_geodesic(unsigned char *mask, const unsigned char *region,
                           int dims[3], int niter, int alternate)
{
    const int nx = dims[0], ny = dims[1], nz = dims[2];
    const int nslice = nx * ny;
    const int nvox = nslice * nz;
    int dx[26], dy[26], dz[26];
    int n6 = 0, n26 = 0;
    int i, j, x, y, z, step, which;
    int *cur = NULL, *prev = NULL, *next = NULL, *swap;
    int n_cur = 0, n_prev = 0, n_next = 0;
    int cap_cur, cap_prev = 0, cap_next;

    if (niter < 1 || nvox < 1)
        return;

    /* 6-connected offsets first, so that dx[0..5] is the small neighbourhood
       and dx[0..25] the full one */
    for (x = -1; x <= 1; x++)
        for (y = -1; y <= 1; y++)
            for (z = -1; z <= 1; z++)
                if (abs(x) + abs(y) + abs(z) == 1)
                {
                    dx[n6] = x; dy[n6] = y; dz[n6] = z; n6++;
                }
    n26 = n6;
    for (x = -1; x <= 1; x++)
        for (y = -1; y <= 1; y++)
            for (z = -1; z <= 1; z++)
                if (abs(x) + abs(y) + abs(z) > 1)
                {
                    dx[n26] = x; dy[n26] = y; dz[n26] = z; n26++;
                }

    /* the seeds are the whole foreground */
    n_cur = 0;
    for (i = 0; i < nvox; i++)
        if (mask[i])
            n_cur++;
    if (n_cur == 0)
        return;

    cap_cur = n_cur;
    cap_next = n_cur + 64;
    cur = (int *)malloc(sizeof(int) * cap_cur);
    next = (int *)malloc(sizeof(int) * cap_next);
    prev = NULL;
    if (!cur || !next)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }
    n_cur = 0;
    for (i = 0; i < nvox; i++)
        if (mask[i])
        {
            mask[i] = 1;
            cur[n_cur++] = i;
        }

    for (step = 0; step < niter; step++)
    {
        const int n_off = (alternate && (step % 2 == 0)) ? n6 : n26;
        n_next = 0;
        for (which = 0; which < 2; which++)
        {
            int *pts = which ? prev : cur;
            const int npts = which ? n_prev : n_cur;
            if (!pts)
                continue;
            for (i = 0; i < npts; i++)
            {
                const int idx = pts[i];
                const int zz = idx / nslice;
                const int rem = idx - zz * nslice;
                const int yy = rem / nx;
                const int xx = rem - yy * nx;
                for (j = 0; j < n_off; j++)
                {
                    const int X = xx + dx[j], Y = yy + dy[j], Z = zz + dz[j];
                    int nidx;
                    if (X < 0 || Y < 0 || Z < 0 || X >= nx || Y >= ny || Z >= nz)
                        continue;
                    nidx = Z * nslice + Y * nx + X;
                    if (mask[nidx])
                        continue;
                    if (region && !region[nidx])
                        continue;
                    mask[nidx] = 1;
                    if (n_next == cap_next)
                    {
                        cap_next *= 2;
                        next = (int *)realloc(next, sizeof(int) * cap_next);
                        if (!next)
                        {
                            fprintf(stderr, "Memory allocation error\n");
                            exit(EXIT_FAILURE);
                        }
                    }
                    next[n_next++] = nidx;
                }
            }
        }
        if (n_next == 0)
            break;
        /* rotate the three buffers: prev <- cur <- next */
        swap = prev; prev = cur; cur = next; next = swap;
        i = cap_prev; cap_prev = cap_cur; cap_cur = cap_next; cap_next = i;
        n_prev = n_cur; n_cur = n_next;
        if (!next)
        {
            cap_next = n_cur + 64;
            next = (int *)malloc(sizeof(int) * cap_next);
            if (!next)
            {
                fprintf(stderr, "Memory allocation error\n");
                exit(EXIT_FAILURE);
            }
        }
    }

    free(cur);
    free(prev);
    free(next);
}

/* ===================== Box morphology (sliding-window counts) ===================== */

#define BOX_PASS_XY 0 /* x then y, one z-plane at a time, the plane stays in cache */
#define BOX_PASS_Z 1  /* along z: whole rows, one counter per (y, x)                */

/** Argument slot of one box-morphology worker. */
typedef struct
{
    const unsigned char *src;
    unsigned char *dst;
    int nx, ny, nz;
    int radius;
    int erode;
    int pass;
    int ini, fin; /* this worker's share: z-planes (XY pass) or y-rows (Z pass) */
} box_args_t;

/**
 * \brief One line of the box filter: out[i] = any (or all) of in[i-r .. i+r].
 *
 * Keeps a running count of the foreground voxels in the window, so the cost
 * does not depend on r.  Voxels outside the line count as background: a window
 * that sticks out of the line can never be full, which is why the erosion
 * removes everything within r of the ends (the cval=0 border of
 * scipy.ndimage).
 *
 * \param in     (in)  0/1 values
 * \param out    (out) 0/1 values; must not overlap in
 * \param n      (in)  length of the line
 * \param r      (in)  radius of the window (the window has 2r+1 voxels)
 * \param erode  (in)  non-zero: all of the window, otherwise any of it
 */
static void
box_line(const unsigned char *in, unsigned char *out, int n, int r, int erode)
{
    const int w = 2 * r + 1;
    const int hi = (r < n - 1) ? r : n - 1;
    int i, cnt = 0;

    for (i = 0; i <= hi; i++)
        cnt += in[i];
    for (i = 0; i < n; i++)
    {
        out[i] = (unsigned char)(erode ? (cnt == w) : (cnt != 0));
        if (i + r + 1 < n)
            cnt += in[i + r + 1];
        if (i >= r)
            cnt -= in[i - r];
    }
}

/**
 * \brief Emit one row of a row-wise box pass and slide the window by one row.
 *
 * cnt holds, per element, how many foreground voxels the current window
 * covers; add and rem are the rows entering and leaving the window (an
 * all-zero row where it leaves the volume).  The loops have no dependency
 * between elements, so the compiler vectorises them.
 */
static void
box_row_step(unsigned short *restrict cnt, unsigned char *restrict out,
             const unsigned char *restrict add, const unsigned char *restrict rem,
             size_t n, int w, int erode)
{
    size_t i;

    if (erode)
        for (i = 0; i < n; i++)
        {
            const unsigned short c = cnt[i];
            out[i] = (unsigned char)(c == w);
            cnt[i] = (unsigned short)(c + add[i] - rem[i]);
        }
    else
        for (i = 0; i < n; i++)
        {
            const unsigned short c = cnt[i];
            out[i] = (unsigned char)(c != 0);
            cnt[i] = (unsigned short)(c + add[i] - rem[i]);
        }
}

/** \brief Worker of box_pass(): filters its share of planes or rows. */
static void *
box_worker(void *arg)
{
    const box_args_t *a = (const box_args_t *)arg;
    const int nx = a->nx, ny = a->ny, nz = a->nz;
    const int r = a->radius, w = 2 * r + 1, erode = a->erode;
    const size_t nxy = (size_t)nx * ny;
    int y, z, k;
    size_t i;

    if (a->pass == BOX_PASS_XY)
    {
        const int hi = (r < ny - 1) ? r : ny - 1;
        unsigned char *line = (unsigned char *)malloc((size_t)nx);
        unsigned char *plane = (unsigned char *)malloc(nxy);
        unsigned char *zero = (unsigned char *)calloc((size_t)nx, 1);
        unsigned short *cnt = (unsigned short *)malloc(sizeof(unsigned short) * (size_t)nx);

        if (!line || !plane || !zero || !cnt)
        {
            fprintf(stderr, "Memory allocation error\n");
            exit(EXIT_FAILURE);
        }
        for (z = a->ini; z < a->fin; z++)
        {
            const unsigned char *s = a->src + (size_t)z * nxy;
            unsigned char *d = a->dst + (size_t)z * nxy;

            /* along x: every line of the plane, into the plane buffer */
            for (y = 0; y < ny; y++)
            {
                for (i = 0; i < (size_t)nx; i++)
                    line[i] = (unsigned char)(s[(size_t)y * nx + i] != 0);
                box_line(line, plane + (size_t)y * nx, nx, r, erode);
            }
            /* along y: rows of the plane buffer, into the output plane */
            for (i = 0; i < (size_t)nx; i++)
                cnt[i] = 0;
            for (k = 0; k <= hi; k++)
                for (i = 0; i < (size_t)nx; i++)
                    cnt[i] = (unsigned short)(cnt[i] + plane[(size_t)k * nx + i]);
            for (y = 0; y < ny; y++)
                box_row_step(cnt, d + (size_t)y * nx,
                             (y + r + 1 < ny) ? plane + (size_t)(y + r + 1) * nx : zero,
                             (y >= r) ? plane + (size_t)(y - r) * nx : zero,
                             (size_t)nx, w, erode);
        }
        free(line);
        free(plane);
        free(zero);
        free(cnt);
    }
    else
    {
        /* the rows [ini, fin) of every plane are one contiguous slab of n voxels */
        const size_t n = (size_t)(a->fin - a->ini) * nx;
        const size_t y0 = (size_t)a->ini * nx;
        const int hi = (r < nz - 1) ? r : nz - 1;
        unsigned short *cnt;
        unsigned char *zero;

        if (n == 0)
            return NULL;
        cnt = (unsigned short *)calloc(n, sizeof(unsigned short));
        zero = (unsigned char *)calloc(n, 1);
        if (!cnt || !zero)
        {
            fprintf(stderr, "Memory allocation error\n");
            exit(EXIT_FAILURE);
        }
        for (k = 0; k <= hi; k++)
            for (i = 0; i < n; i++)
                cnt[i] = (unsigned short)(cnt[i] + a->src[(size_t)k * nxy + y0 + i]);
        for (z = 0; z < nz; z++)
            box_row_step(cnt, a->dst + (size_t)z * nxy + y0,
                         (z + r + 1 < nz) ? a->src + (size_t)(z + r + 1) * nxy + y0 : zero,
                         (z >= r) ? a->src + (size_t)(z - r) * nxy + y0 : zero,
                         n, w, erode);
        free(cnt);
        free(zero);
    }
    return NULL;
}

/** \brief Run one pass of the box filter over the whole volume on several threads. */
static void
box_pass(int pass, const unsigned char *src, unsigned char *dst, const int dims[3],
         int radius, int erode)
{
    const int units = (pass == BOX_PASS_Z) ? dims[1] : dims[2];
    const int nthreads = cat_parallel_nthreads(units);
    box_args_t *args = (box_args_t *)malloc((size_t)nthreads * sizeof(box_args_t));
    int t;

    if (!args)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }
    for (t = 0; t < nthreads; t++)
    {
        args[t].src = src;
        args[t].dst = dst;
        args[t].nx = dims[0];
        args[t].ny = dims[1];
        args[t].nz = dims[2];
        args[t].radius = radius;
        args[t].erode = erode;
        args[t].pass = pass;
        args[t].ini = (int)(((long)t * units) / nthreads);
        args[t].fin = (int)(((long)(t + 1) * units) / nthreads);
    }
    cat_parallel_run(nthreads, box_worker, args, sizeof(box_args_t));
    free(args);
}

/**
 * \brief Binary dilation, erosion, closing or opening with a cubic structuring element.
 *
 * The (2r+1)^3 cube is separable, so each operation is one sliding-window
 * pass per axis whose cost does not depend on r -- where repeating a
 * 3x3x3 step r times (morph_dilate() and friends) costs r times as much.
 * Voxels outside the volume count as background: a dilation does not wrap, and
 * an erosion removes every voxel within r of the border.  A dilation by r is
 * the same as r steps of 26-connected dilation, and the result is bit for bit
 * what scipy.ndimage.maximum_filter / minimum_filter give with
 * size=2r+1, mode="constant", cval=0 on a boolean array.
 *
 * Closing is a dilation followed by an erosion, opening an erosion followed
 * by a dilation, both by the same r.  The passes run on up to MAX_NTHREADS
 * threads (see cat_parallel_nthreads()).
 *
 * \param src    (in)  unsigned char[nvox]; non-zero is foreground
 * \param dst    (out) unsigned char[nvox]; written as 0/1; may be the same array as src
 * \param dims   (in)  {nx, ny, nz}; each at most 65535
 * \param radius (in)  half side of the cube in voxels (<= 0: dst is a 0/1 copy of src)
 * \param op     (in)  MORPH_BOX_DILATE, MORPH_BOX_ERODE, MORPH_BOX_CLOSE or MORPH_BOX_OPEN
 */
void morph_box(const unsigned char *src, unsigned char *dst, int dims[3], int radius, int op)
{
    const size_t nvox = (size_t)dims[0] * dims[1] * dims[2];
    unsigned char *tmp;
    size_t i;
    int pass_erode[2], n_ops, k;

    if (dims[0] < 1 || dims[1] < 1 || dims[2] < 1)
        return;

    switch (op)
    {
    case MORPH_BOX_DILATE: n_ops = 1; pass_erode[0] = 0; break;
    case MORPH_BOX_ERODE:  n_ops = 1; pass_erode[0] = 1; break;
    case MORPH_BOX_CLOSE:  n_ops = 2; pass_erode[0] = 0; pass_erode[1] = 1; break;
    case MORPH_BOX_OPEN:   n_ops = 2; pass_erode[0] = 1; pass_erode[1] = 0; break;
    default:
        fprintf(stderr, "morph_box: unknown operation %d\n", op);
        return;
    }

    if (radius < 1)
    {
        for (i = 0; i < nvox; i++)
            dst[i] = (unsigned char)(src[i] != 0);
        return;
    }
    /* a cube larger than the volume changes nothing, and this keeps 2r+1 small */
    radius = MIN(radius, MAX(dims[0], MAX(dims[1], dims[2])));

    tmp = (unsigned char *)malloc(nvox);
    if (!tmp)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }
    /* Each operation is the XY pass src -> tmp and the Z pass tmp -> dst, so
       src may be dst, and the second operation of closing / opening reads dst. */
    for (k = 0; k < n_ops; k++)
    {
        box_pass(BOX_PASS_XY, k ? dst : src, tmp, dims, radius, pass_erode[k]);
        box_pass(BOX_PASS_Z, tmp, dst, dims, radius, pass_erode[k]);
    }
    free(tmp);
}

/**
 * \brief Binary morphological closing (dilation followed by erosion).
 *
 * Thresholds input to a binary mask, then applies, using morph_box():
 *   1. a dilation with a (2*niter+1)^3 cube (niter 3x3x3 steps)
 *   2. an erosion with the same cube
 *
 * Closing fills small holes (background regions) while preserving shape.
 * Input is padded with a zero band of niter voxels, so the volume behaves as
 * if surrounded by background that the dilation may grow into: foreground
 * touching the border is not eroded away.
 *
 * \param vol        (in/out) float[dims[0]*dims[1]*dims[2]]; overwritten with 0/1
 * \param dims       (in)     {nx, ny, nz}
 * \param niter      (in)     number of iterations for each operation (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(vol) in [0,1]
 */
static void morph_close_float(float *vol, int dims[3], int niter, double th)
{
    unsigned char *buffer;
    int i, x, y, z, band, dims2[3];
    float max_vol;
    int nvox = dims[0] * dims[1] * dims[2];

    if (niter < 1)
        return;

    max_vol = get_max(vol, nvox, 0, DT_FLOAT32);
    th *= (double)max_vol;

    /* add band with zeros to image to avoid clipping */
    band = niter;
    for (i = 0; i < 3; i++)
        dims2[i] = dims[i] + 2 * band;

    buffer = (unsigned char *)calloc((size_t)dims2[0] * dims2[1] * dims2[2], 1);

    if (!buffer)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    /* threshold input */
    for (z = 0; z < dims[2]; z++)
        for (y = 0; y < dims[1]; y++)
            for (x = 0; x < dims[0]; x++)
                buffer[sub2ind(x + band, y + band, z + band, dims2)] = (unsigned char)((double)vol[sub2ind(x, y, z, dims)] > th);

    morph_box(buffer, buffer, dims2, niter, MORPH_BOX_CLOSE);

    /* return image */
    for (z = 0; z < dims[2]; z++)
        for (y = 0; y < dims[1]; y++)
            for (x = 0; x < dims[0]; x++)
                vol[sub2ind(x, y, z, dims)] = (float)buffer[sub2ind(x + band, y + band, z + band, dims2)];

    free(buffer);
}

/**
 * \brief Wrapper for binary morphological closing (generic datatype).
 *
 * Applies morph_close_float() by converting input to float, processing, and converting back.
 * Closing combines dilation followed by erosion, using morph_box() on a zero-padded volume.
 *
 * \param data       (in/out) void pointer to image data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz}
 * \param niter      (in)     number of iterations for each operation (<=0: no-op)
 * \param th         (in)     threshold as fraction of max(data) in [0,1]
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void morph_close(void *data, int dims[3], int niter, double th, int datatype)
{
    int nvox;
    float *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);
    morph_close_float(buffer, dims, niter, th);
    convert_output_type_float(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Binary morphological opening (erosion followed by dilation).
 *
 * Thresholds input to a binary mask, then applies, using morph_box():
 *   1. an erosion with a (2*niter+1)^3 cube (niter 3x3x3 steps)
 *   2. a dilation with the same cube
 *
 * Opening removes small foreground objects (noise) while preserving shape of larger structures.
 * Voxels outside the volume are background on every face, so the erosion
 * removes what lies within niter of the border.
 * If keep_values > 0, output marks only zero regions (areas successfully removed) from input;
 * otherwise outputs the binary result of opening.
 *
 * \param vol         (in/out) float[dims[0]*dims[1]*dims[2]]
 * \param dims        (in)     {nx, ny, nz}
 * \param niter       (in)     number of iterations for each operation (<=0: no-op)
 * \param th          (in)     threshold as fraction of max(vol) in [0,1]
 * \param keep_values (in)     if >0, preserve original foreground values and zero only removed regions
 */
static void morph_open_float(float *vol, int dims[3], int niter, double th, int keep_values)
{
    unsigned char *mask;
    int i, j, nvox;
    float max_vol;

    if (niter < 1)
        return;

    nvox = dims[0] * dims[1] * dims[2];
    max_vol = get_max(vol, nvox, 0, DT_FLOAT32);
    th *= (double)max_vol;

    mask = (unsigned char *)malloc((size_t)nvox);

    if (!mask)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    /* threshold input */
    for (j = 0; j < nvox; j++)
        mask[j] = (unsigned char)(vol[j] > th);

    morph_box(mask, mask, dims, niter, MORPH_BOX_OPEN);

    // sometimes it's helpful to keep the original volume, but set areas to zero
    // where opening was successful
    if (keep_values > 0)
    {
        for (i = 0; i < nvox; i++)
            if (mask[i] == 0)
                vol[i] = 0.0;
    }
    else
    {
        for (i = 0; i < nvox; i++)
            vol[i] = (float)mask[i];
    }

    free(mask);
}

/**
 * \brief Wrapper for binary morphological opening (generic datatype).
 *
 * Applies morph_open_float() by converting input to float, processing, and converting back.
 * Opening combines erosion followed by dilation, using morph_box().
 *
 * \param data        (in/out) void pointer to image data; type given by datatype parameter
 * \param dims        (in)     {nx, ny, nz}
 * \param niter       (in)     number of iterations for each operation (<=0: no-op)
 * \param th          (in)     threshold as fraction of max(data) in [0,1]
 * \param keep_values (in)     if >0, preserve original values and zero only removed regions
 * \param datatype    (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void morph_open(void *data, int dims[3], int niter, double th, int keep_values, int datatype)
{
    int nvox;
    float *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);
    morph_open_float(buffer, dims, niter, th, keep_values);
    convert_output_type_float(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Grey-scale morphological erosion.
 *
 * Applies minimum filtering (gray erosion) to the entire volume using localstat_double().
 * Each voxel is set to the minimum value in its 3x3x3 neighborhood, repeated niter times.
 * Erosion darkens the image and removes bright details (small peaks).
 *
 * \param data       (in/out) void pointer to image data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz}
 * \param niter      (in)     number of erosion iterations (<=0: no-op)
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void grey_erode(void *data, int dims[3], int niter, int datatype)
{
    int nvox;
    double *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (double *)malloc(sizeof(double) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, nvox, datatype);
    localstat_double(buffer, NULL, dims, 1, F_MIN, niter, 0);
    convert_output_type(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Grey-scale morphological dilation.
 *
 * Applies maximum filtering (gray dilation) to the entire volume using localstat_double().
 * Each voxel is set to the maximum value in its 3x3x3 neighborhood, repeated niter times.
 * Dilation brightens the image and removes dark details (small valleys).
 *
 * \param data       (in/out) void pointer to image data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz}
 * \param niter      (in)     number of dilation iterations (<=0: no-op)
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void grey_dilate(void *data, int dims[3], int niter, int datatype)
{
    int nvox;
    double *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (double *)malloc(sizeof(double) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, nvox, datatype);
    localstat_double(buffer, NULL, dims, 1, F_MAX, niter, 0);
    convert_output_type(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Grey-scale morphological opening (erosion followed by dilation).
 *
 * Applies F_MIN (erosion) niter times, then F_MAX (dilation) niter times.
 * Opening removes small bright isolated voxels while preserving overall structure.
 * Implements gray opening = gray_dilate(gray_erode(vol)).
 *
 * \param data       (in/out) void pointer to image data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz}
 * \param niter      (in)     number of iterations for each operation (<=0: no-op)
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void grey_open(void *data, int dims[3], int niter, int datatype)
{
    int nvox;
    double *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (double *)malloc(sizeof(double) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, nvox, datatype);
    localstat_double(buffer, NULL, dims, 1, F_MIN, niter, 0);
    localstat_double(buffer, NULL, dims, 1, F_MAX, niter, 0);
    convert_output_type(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Grey-scale morphological closing (dilation followed by erosion).
 *
 * Applies F_MAX (dilation) niter times, then F_MIN (erosion) niter times.
 * Closing fills small dark isolated voxels while preserving overall structure.
 * Implements gray closing = gray_erode(gray_dilate(vol)).
 *
 * \param data       (in/out) void pointer to image data; type given by datatype parameter
 * \param dims       (in)     {nx, ny, nz}
 * \param niter      (in)     number of iterations for each operation (<=0: no-op)
 * \param datatype   (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void grey_close(void *data, int dims[3], int niter, int datatype)
{
    int nvox;
    double *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (double *)malloc(sizeof(double) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, nvox, datatype);
    localstat_double(buffer, NULL, dims, 1, F_MAX, niter, 0);
    localstat_double(buffer, NULL, dims, 1, F_MIN, niter, 0);
    convert_output_type(data, buffer, nvox, datatype);

    free(buffer);
}

static void estimate_target_dimensions(int dims[3], double voxelsize[3], double target_voxelsize, int min_target_dim, int dims_samp[3])
{
    int i;

    for (i = 0; i < 3; i++)
    {
        // Compute target dimension
        dims_samp[i] = (int)ceil(dims[i] * (voxelsize[i] / target_voxelsize));

        // Ensure minimum target dimension
        if (dims_samp[i] < min_target_dim)
            dims_samp[i] = min_target_dim;
    }
}

/**
 * Function: subsample_float
 * -------------------------
 * Subsamples a 3D array to a different size using trilinear interpolation.
 *
 * This function takes an input 3D array and resizes it to a specified dimension
 * using trilinear interpolation. Trilinear interpolation is a method of
 * interpolating within a 3D grid. It works by interpolating data points on a
 * linear scale along each of the three axes (X, Y, and Z).
 *
 * The function first checks if the output array is already allocated.
 * If not, it allocates the necessary memory. It then calculates the scaling
 * factors for each dimension based on the input and output dimensions.
 * For each point in the output array, it computes the interpolated value using
 * the surrounding points in the input array.
 *
 *   in - Pointer to the input float array.
 *   out - Pointer to the output float array. If this is NULL, the function will
 *         allocate memory for the output array.
 *   dims - An array of 3 integers representing the dimensions (width, height, depth)
 *          of the input array.
 *   dims_samp - An array of 3 integers representing the dimensions of the output array.
 *
 * Note:
 *   - If 'out' is NULL, the function will allocate memory, which should be freed
 *     by the caller to avoid memory leaks.
 *   - Points outside the bounds of the input array are assigned a value of 0 in the
 *     output array.
 */
/* Per-thread arguments for subsample_float: one [ini,fin) slab of output
   z-planes.  Iterations are independent and write disjoint out[i]. */
typedef struct
{
    float *in;
    float *out;
    int dims[3];
    int dims_samp[3];
    double samp[3];
    int ini, fin; /* output z-range owned by this worker */
} subsample_args;

static void *
subsample_float_worker(void *p)
{
    subsample_args a = *(subsample_args *)p;
    int x, y, z, x0, y0, z0, i;
    double k111, k112, k121, k122, k211, k212, k221, k222;
    double dx1, dx2, dy1, dy2, dz1, dz2, xi, yi, zi;
    int off1, off2;

    for (z = a.ini; z < a.fin; z++)
    {
        zi = z * a.samp[2];
        z0 = (int)floor(zi);
        dz1 = zi - z0;
        dz2 = 1.0 - dz1;
        z0 = z0 < a.dims[2] - 1 ? z0 : a.dims[2] - 2;

        for (y = 0; y < a.dims_samp[1]; y++)
        {
            yi = y * a.samp[1];
            y0 = (int)floor(yi);
            dy1 = yi - y0;
            dy2 = 1.0 - dy1;
            y0 = y0 < a.dims[1] - 1 ? y0 : a.dims[1] - 2;

            for (x = 0; x < a.dims_samp[0]; x++)
            {
                xi = x * a.samp[0];
                x0 = (int)floor(xi);
                dx1 = xi - x0;
                dx2 = 1.0 - dx1;
                x0 = x0 < a.dims[0] - 1 ? x0 : a.dims[0] - 2;

                i = z * a.dims_samp[0] * a.dims_samp[1] + y * a.dims_samp[0] + x;
                off1 = x0 + a.dims[0] * (y0 + a.dims[1] * z0);

                // Trilinear interpolation
                k222 = (double)a.in[off1];
                k122 = (double)a.in[off1 + 1];
                off2 = off1 + a.dims[0];
                k212 = (double)a.in[off2];
                k112 = (double)a.in[off2 + 1];
                off1 += a.dims[0] * a.dims[1];
                k221 = (double)a.in[off1];
                k121 = (double)a.in[off1 + 1];
                off2 = off1 + a.dims[0];
                k211 = (double)a.in[off2];
                k111 = (double)a.in[off2 + 1];

                a.out[i] = (float)((((k222 * dx2 + k122 * dx1) * dy2 + (k212 * dx2 + k112 * dx1) * dy1) * dz2) +
                                   (((k221 * dx2 + k121 * dx1) * dy2 + (k211 * dx2 + k111 * dx1) * dy1) * dz1));
            }
        }
    }

    return NULL;
}

static void subsample_float(float *in, float *out, int dims[3], int dims_samp[3])
{
    int i, t, nthreads;
    double samp[3];
    subsample_args *args;

    // Estimate scaling factor
    for (i = 0; i < 3; i++)
    {
        samp[i] = (double)dims[i] / (double)dims_samp[i];
    }

    // Partition the output z-planes across worker threads (static schedule)
    nthreads = (dims_samp[2] < MAX_NTHREADS) ? dims_samp[2] : MAX_NTHREADS;
    if (nthreads < 1)
        nthreads = 1;

    args = (subsample_args *)malloc((size_t)nthreads * sizeof(subsample_args));
    if (!args)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }
    for (t = 0; t < nthreads; t++)
    {
        args[t].in = in;
        args[t].out = out;
        args[t].dims[0] = dims[0];
        args[t].dims[1] = dims[1];
        args[t].dims[2] = dims[2];
        args[t].dims_samp[0] = dims_samp[0];
        args[t].dims_samp[1] = dims_samp[1];
        args[t].dims_samp[2] = dims_samp[2];
        args[t].samp[0] = samp[0];
        args[t].samp[1] = samp[1];
        args[t].samp[2] = samp[2];
        args[t].ini = (t * dims_samp[2]) / nthreads;
        args[t].fin = ((t + 1) * dims_samp[2]) / nthreads;
    }

    cat_parallel_run(nthreads, subsample_float_worker, args, sizeof(subsample_args));
    free(args);
}

/**
 * \brief Resample a 3D volume to a different size using trilinear interpolation.
 *
 * Resizes a 3D volume from one dimension to another using trilinear interpolation.
 * The routine handles automatic type conversion for different data types.
 *
 * \param in        (in)  input volume data (pointer to any supported datatype)
 * \param out       (out) output volume data (pointer to pre-allocated array)
 * \param dims      (in)  original volume dimensions {nx, ny, nz}
 * \param dims_samp (in)  target volume dimensions {nx_new, ny_new, nz_new}
 * \param datatype  (in)  data type descriptor (e.g., DT_FLOAT32, DT_UINT8)
 */
void subsample3(void *in, void *out, int dims[3], int dims_samp[3], int datatype)
{
    int nvox_samp, nvox;
    float *vol_samp, *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    nvox_samp = dims_samp[0] * dims_samp[1] * dims_samp[2];

    vol_samp = (float *)malloc(sizeof(float) * nvox_samp);
    buffer = (float *)malloc(sizeof(float) * nvox);

    /* check success of memory allocation */
    if (!buffer || !vol_samp)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(in, buffer, nvox, datatype);
    subsample_float(buffer, vol_samp, dims, dims_samp);
    convert_output_type_float(out, vol_samp, nvox_samp, datatype);

    free(vol_samp);
    free(buffer);
}

static void smooth_subsample_float(float *vol, int dims[3], double voxelsize[3],
                            double s[3], int use_mask, double samp_voxelsize)
{
    int i, nvox_samp, nvox;
    int dims_samp[3];
    float *vol_samp;
    double voxelsize_samp[3];

    /* Estimate target dimensions by ensuring a minimum of 32 */
    estimate_target_dimensions(dims, voxelsize, samp_voxelsize, 32, dims_samp);

    /* Define new voxel size */
    for (i = 0; i < 3; i++)
    {
        voxelsize_samp[i] = (double)dims[i] / (double)dims_samp[i] * voxelsize[i];
    }

    nvox = dims[0] * dims[1] * dims[2];
    nvox_samp = dims_samp[0] * dims_samp[1] * dims_samp[2];

    /* Allocate memory for downsampled volume */
    vol_samp = (float *)calloc(nvox_samp, sizeof(float)); // Zero initialization to avoid artifacts
    if (!vol_samp)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    /* Subsample to lower resolution */
    subsample_float(vol, vol_samp, dims, dims_samp);

    /* Apply smoothing */
    smooth_float(vol_samp, dims_samp, voxelsize_samp, s, use_mask);

    /* Upsample back to original resolution */
    subsample_float(vol_samp, vol, dims_samp, dims);

    /* Free allocated memory */
    free(vol_samp);
}

/**
 * \brief Gaussian smoothing on a subsampled grid, for any NIfTI datatype.
 *
 * Subsamples the volume to samp_voxelsize (at least 32 voxels per axis),
 * smooths it there and interpolates the result back, which makes a large
 * kernel cheap.
 *
 * \param data           (in/out) volume of type datatype, smoothed in-place
 * \param dims           (in)     volume dimensions {nx, ny, nz}
 * \param voxelsize      (in)     voxel size in mm
 * \param s              (in)     FWHM in mm per axis
 * \param use_mask       (in)     non-zero for masked smoothing (zeros are excluded)
 * \param samp_voxelsize (in)     voxel size in mm of the subsampled grid
 * \param datatype       (in)     NIfTI datatype code of data (DT_FLOAT32, ...)
 */
void smooth_subsample3(void *data, int dims[3], double voxelsize[3], double s[3],
                       int use_mask, double samp_voxelsize, int datatype)
{
    int i, nvox_samp, nvox;
    int dims_samp[3];
    float *vol_samp;
    float *buffer;
    double voxelsize_samp[3];

    /* Estimate target dimensions by ensuring a minimum of 32 */
    estimate_target_dimensions(dims, voxelsize, samp_voxelsize, 32, dims_samp);

    /* Define new voxel size and compute smoothing size */
    for (i = 0; i < 3; i++)
    {
        voxelsize_samp[i] = (double)dims[i] / (double)dims_samp[i] * voxelsize[i];
    }

    nvox = dims[0] * dims[1] * dims[2];
    nvox_samp = dims_samp[0] * dims_samp[1] * dims_samp[2];
    vol_samp = (float *)calloc(nvox_samp, sizeof(float));
    buffer = (float *)calloc(nvox, sizeof(float));

    /* check success of memory allocation */
    if (!buffer || !vol_samp)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);

    /* Subsample to lower resolution */
    subsample_float(buffer, vol_samp, dims, dims_samp);

    /* Apply smoothing */
    smooth_float(vol_samp, dims_samp, voxelsize_samp, s, use_mask);

    /* Upsample back to original resolution and data type*/
    subsample_float(vol_samp, buffer, dims_samp, dims);
    convert_output_type_float(data, buffer, nvox, datatype);

    /* Free allocated memory */
    free(vol_samp);
    free(buffer);
}

/**
 * \brief Median filter on a subsampled grid, for any NIfTI datatype.
 *
 * Shorthand for localstat_subsample3() with a 1-voxel block neighbourhood
 * and F_MEDIAN.
 *
 * \param data           (in/out) volume of type datatype, filtered in-place
 * \param dims           (in)     volume dimensions {nx, ny, nz}
 * \param voxelsize      (in)     voxel size in mm
 * \param niter          (in)     number of median iterations
 * \param samp_voxelsize (in)     voxel size in mm of the subsampled grid
 * \param datatype       (in)     NIfTI datatype code of data (DT_FLOAT32, ...)
 */

void median_subsample3(void *data, int dims[3], double voxelsize[3], int niter, double samp_voxelsize, int datatype)
{
    localstat_subsample3(data, dims, voxelsize, 1, F_MEDIAN, niter, 0,
                         samp_voxelsize, datatype);
}

/**
 * \brief Local statistic computed on a subsampled grid, for any NIfTI datatype.
 *
 * Subsamples the volume to samp_voxelsize (at least 32 voxels per axis),
 * runs localstat3() there and interpolates the result back to the original
 * grid, which makes a large neighbourhood cheap.
 *
 * \param data               (in/out) volume of type datatype, replaced by the result
 * \param dims               (in)     volume dimensions {nx, ny, nz}
 * \param voxelsize          (in)     voxel size in mm
 * \param dist               (in)     search distance on the subsampled grid, 1..10 voxels
 * \param stat_func          (in)     statistic, as in localstat3()
 * \param niter              (in)     number of iterations
 * \param use_euclidean_dist (in)     non-zero for a Euclidean, zero for a block neighbourhood
 * \param samp_voxelsize     (in)     voxel size in mm of the subsampled grid
 * \param datatype           (in)     NIfTI datatype code of data (DT_FLOAT32, ...)
 */
void localstat_subsample3(void *data, int dims[3], double voxelsize[3], int dist,
                          int stat_func, int niter, int use_euclidean_dist,
                          double samp_voxelsize, int datatype)
{
    int i, nvox_samp, nvox;
    int dims_samp[3];
    float *vol_samp;
    float *buffer;

    /* Estimate target dimensions by ensuring a minimum of 32 */
    estimate_target_dimensions(dims, voxelsize, samp_voxelsize, 32, dims_samp);

    nvox = dims[0] * dims[1] * dims[2];
    nvox_samp = dims_samp[0] * dims_samp[1] * dims_samp[2];
    vol_samp = (float *)calloc(nvox_samp, sizeof(float));
    buffer = (float *)calloc(nvox, sizeof(float));

    /* check success of memory allocation */
    if (!buffer || !vol_samp)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);

    /* Subsample to lower resolution */
    subsample_float(buffer, vol_samp, dims, dims_samp);

    /* Apply localstat */
    localstat3(vol_samp, NULL, dims_samp, dist, stat_func, niter,
               use_euclidean_dist, DT_FLOAT32);

    /* Upsample back to original resolution and data type */
    subsample_float(vol_samp, buffer, dims_samp, dims);
    convert_output_type_float(data, buffer, nvox, datatype);

    /* Free allocated memory */
    free(vol_samp);
    free(buffer);
}

/**
 * \brief Bias correction on MRI images based on tissue labels.
 *
 * Corrects multiplicative bias field in MRI images using tissue-specific label information.
 * Computes mean intensities for each tissue class, then estimates and removes the bias field
 * based on the ratio between actual and mean values. Different tissues can receive different
 * corrections based on label thresholding.
 *
 * Algorithm:
 *  1. Compute mean intensity for each tissue class from labeled regions
 *  2. Estimate bias field as local ratio of actual intensity to class mean
 *  3. Refine brain mask using morphological operations
 *  4. Smooth bias field with specified FWHM Gaussian kernel
 *  5. Divide source image by the estimated bias field
 *
 * \param src       (in/out) float[nvox]; source image, modified in-place with bias correction
 * \param biasfield (out)    float[nvox]; estimated bias field (can be NULL)
 * \param label     (in)     unsigned char[nvox]; tissue label map (e.g., CSF=1, GM=2, WM=3)
 * \param dims      (in)     {nx, ny, nz} volume dimensions
 * \param voxelsize (in)     {sx, sy, sz} voxel spacing in mm
 * \param bias_fwhm (in)     FWHM of Gaussian smoothing kernel for bias field (mm)
 * \param label_th  (in)     label threshold for selective correction (e.g., 2 for WM only)
 */
static void correct_bias_label(float *src, float *biasfield, unsigned char *label, int *dims, double *voxelsize, double bias_fwhm, int label_th)
{
    int i, j, nvox, nvoxr, n[MAX_NC], n_classes = 0;
    int dimsr[3];
    unsigned char *mask, *maskr;
    float *biasfieldr;
    double mean_label[MAX_NC], mean_bias, voxelsizer[3];
    double fwhm[3] = {bias_fwhm, bias_fwhm, bias_fwhm};

    // downsample resolution by factor samp to increase speed
    int samp = 2;

    int set_bias_to_zero = 1;

    // define grid dimensions
    for (i = 0; i < 3; i++)
    {
        dimsr[i] = (int)ceil((dims[i] - 1) / ((double)samp)) + 1;
        voxelsizer[i] = voxelsize[i] * samp;
    }

    nvox = dims[0] * dims[1] * dims[2];
    nvoxr = dimsr[0] * dimsr[1] * dimsr[2];

    biasfieldr = (float *)malloc(sizeof(float) * nvoxr);
    mask = (unsigned char *)malloc(sizeof(unsigned char) * nvox);
    maskr = (unsigned char *)malloc(sizeof(unsigned char) * nvoxr);

    if (!mask || !maskr || !biasfieldr)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    /* get number of classes by checking maximum label value */
    n_classes = get_max(label, nvox, 0, DT_UINT8);

    /* initialize parameters */
    for (i = 0; i < n_classes; i++)
    {
        n[i] = 0;
        mean_label[i] = 0.0;
    }

    /* estimate mean for each label class */
    for (i = 0; i < nvox; i++)
    {
        if ((label[i] == 0) || isnan(src[i]) || !isfinite(src[i]))
            continue;
        n[label[i] - 1]++;
        mean_label[label[i] - 1] += (double)src[i];
    }
    for (i = 0; i < n_classes; i++)
        mean_label[i] /= (double)n[i];

    /* only use defined labels (i.e. using label_th) for bias estimation
     * use label_th = 2 for focussing on WM only */
    for (i = 0; i < nvox; i++)
        mask[i] = (label[i] >= label_th) ? 1 : 0;

    /* get bias field by ratio between actual values and respective mean of label class */
    for (i = 0; i < nvox; i++)
        if (mask[i] > 0)
            biasfield[i] = src[i] / (float)mean_label[label[i] - 1];
        else
            biasfield[i] = 0.0;

    /* downsample to lower resolution */
    subsample3(biasfield, biasfieldr, dims, dimsr, DT_FLOAT32);
    subsample3(mask, maskr, dims, dimsr, DT_UINT8);

    // we have to ensure that thin gyri will be still covered if we use WM only
    // which later makes use of min/max values also necessary
    if (label_th > GM)
    {
        morph_dilate(maskr, dimsr, 1, 0.5, DT_UINT8);

        // use maximum/minimum values to exclude areas from other tissue classes
        // check whether mean WM is larger than GM (i.e. T1w)
        if (mean_label[2] > mean_label[1])
            localstat3(biasfieldr, maskr, dimsr, 2, F_MAX, 4, 0, DT_FLOAT32);
        else
            localstat3(biasfieldr, maskr, dimsr, 2, F_MIN, 4, 0, DT_FLOAT32);
    }

    // median and iterative means reduces PVE effects
    localstat3(biasfieldr, maskr, dimsr, 1, F_MEDIAN, 1, 0, DT_FLOAT32);
    localstat3(biasfieldr, maskr, dimsr, 1, F_MEAN, 4, 0, DT_FLOAT32);

    /* invert mask because we need to estimate dist outside the original mask */
    for (i = 0; i < nvoxr; i++)
    {
        if (set_bias_to_zero == 1)
            if (maskr[i] == 0)
                biasfieldr[i] = 0.0;
        maskr[i] = 1 - maskr[i];
    }

    vol_approx(biasfieldr, dimsr, voxelsizer);
    //    euclidean_distance(biasfieldr, maskr, dimsr, NULL, 1);
    smooth3(biasfieldr, dimsr, voxelsizer, fwhm, 0, DT_FLOAT32);

    /* upsample to original resolution */
    subsample3(biasfieldr, biasfield, dimsr, dims, DT_FLOAT32);

    /* estimate mean of bias field inside label for mean-correction */
    mean_bias = get_masked_mean_array(biasfield, nvox, label, DT_FLOAT32);

    for (i = 0; i < nvox; i++)
    {
        biasfield[i] /= mean_bias;
        if (biasfield[i] != 0)
            src[i] /= biasfield[i];
    }

    free(mask);
    free(maskr);
    free(biasfieldr);
}

/**
 * \brief Adaptive bias correction for MRI images with optional subcortical refinement.
 *
 * Performs bias field estimation and correction on MRI images with two stages:
 * WM (white matter) correction followed by optional GM (gray matter) correction
 * using local adaptive segmentation for subcortical regions.
 *
 * Algorithm:
 *  1. Estimate and correct WM bias field
 *  2. If weight_las > 0:
 *     - Estimate and correct GM bias field with light smoothing
 *     - Create distance map to subcortical/central brain regions
 *     - Blend WM and GM corrections using distance weighting
 *
 * \param src       (in/out) float[nvox]; source image, modified in-place with bias correction
 * \param biasfield (out)    float[nvox]; estimated bias field (can be NULL)
 * \param label     (in)     unsigned char[nvox]; tissue label map (CSF=1, GM=2, WM=3, etc.)
 * \param dims      (in)     {nx, ny, nz} volume dimensions
 * \param voxelsize (in)     {sx, sy, sz} voxel spacing in mm
 * \param bias_fwhm (in)     FWHM of Gaussian smoothing kernel for WM correction (mm)
 * \param weight_las (in)    weight for local adaptive segmentation GM correction (0..1);
 *                            0 = WM only, >0 = blend WM and GM with distance weighting
 */
void correct_bias(float *src, float *biasfield, unsigned char *label, int *dims, double *voxelsize, double bias_fwhm, double weight_las)
{
    int i, nvox;
    unsigned char *mask;
    float *src_subcortical, *dist, *buffer;
    float max_dist = -FLT_MAX, mx_image, scl;

    nvox = dims[0] * dims[1] * dims[2];

    /* allocate biasfield if necessary */
    if (!biasfield)
    {
        biasfield = (float *)malloc(sizeof(float) * nvox);
        if (!biasfield)
        {
            printf("Memory allocation error\n");
            exit(EXIT_FAILURE);
        }
    }

    /* apply bias correction for WM only */
    correct_bias_label(src, biasfield, label, dims, voxelsize, bias_fwhm, WM);

    /* use local adaptive segmentation (LAS) and apply additional GM correction with
     * very small smoothing */
    if (weight_las > 0.0)
    {
        src_subcortical = (float *)malloc(sizeof(float) * nvox);
        dist = (float *)malloc(sizeof(float) * nvox);
        buffer = (float *)malloc(sizeof(float) * nvox);

        if (!src_subcortical || !dist || !buffer)
        {
            printf("Memory allocation error\n");
            exit(EXIT_FAILURE);
        }

        /* apply bias correction for GM */
        for (i = 0; i < nvox; i++)
            src_subcortical[i] = src[i];
        bias_fwhm = 3.0;
        correct_bias_label(src_subcortical, buffer, label, dims, voxelsize, bias_fwhm, GM);

        /* weight LAS correction */
        for (i = 0; i < nvox; i++)
            src[i] = weight_las * src_subcortical[i] + (1.0 - weight_las) * src[i];

        /* prepare mask for distance map */
        for (i = 0; i < nvox; i++)
            dist[i] = (label[i] > 0) ? 0.0 : 1.0;

        /* get distance to background */
        euclidean_distance(dist, NULL, dims, NULL, 0);

        /* scale distance values to 0..1  */
        max_dist = get_max(dist, nvox, 0, DT_FLOAT32);
        for (i = 0; i < nvox; i++)
            dist[i] /= max_dist;

        /* use cubic distance weights to weight central regions (i.e. subcortical
           structures) more */
        for (i = 0; i < nvox; i++)
            dist[i] *= dist[i] * dist[i];

        /* apply weighted average (with squared weights) to maximize weighting
         * for subcortical regions with large distances, otherwise WM-bias
         * correction is more weighted */
        for (i = 0; i < nvox; i++)
            src[i] = dist[i] * src_subcortical[i] + (1.0 - dist[i]) * src[i];

        free(buffer);
        free(dist);
        free(src_subcortical);
    }
}

/**
 * \brief Approximate missing values in a volume by interpolating from neighbors.
 *
 * This function uses the Laplace approximation to fill zero and negative values
 * by interpolating from their neighboring non-zero voxels. Internally, it applies
 * a smoothing/interpolation procedure via euclidean_distance() and laplace3R() to
 * estimate reasonable values for interior voxels that have been zeroed.
 *
 * \param vol       (in/out) float[dims[0]*dims[1]*dims[2]]; modified in place
 * \param dims      (in)     {nx, ny, nz}
 * \param voxelsize (in)     voxel spacing in mm (or consistent units)
 */
void vol_approx(float *vol, int dims[3], double voxelsize[3])
{
    int i, nvox;
    float *buffer, *TAr;
    float min_vol;
    unsigned char *mask, *mask2;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);
    TAr = (float *)malloc(sizeof(float) * nvox);
    mask = (unsigned char *)malloc(sizeof(unsigned char) * nvox);
    mask2 = (unsigned char *)malloc(sizeof(unsigned char) * nvox);

    /* The function approximates only values larger than zeros. The easiest was
       to shift the value and use a mask to redefine the zero values. */
    min_vol = get_min(vol, nvox, 0, DT_FLOAT32);
    if (min_vol < 0)
    {
        for (i = 0; i < nvox; ++i)
            vol[i] = (vol[i] == 0.0) ? 0.0 : vol[i] - min_vol + 1.0;
    }

    /* euclidean_distance to fill values in background with neighbours */
    memcpy(buffer, vol, nvox * sizeof(float));
    euclidean_distance(buffer, NULL, dims, NULL, 1);
    for (i = 0; i < nvox; ++i)
        TAr[i] = (vol[i] > 0) ? vol[i] : buffer[i];

    /* create mask by closing holes */
    for (i = 0; i < nvox; ++i)
        mask[i] = vol[i] > 0;
    dist_close(mask, dims, voxelsize, 50.0, 0.0, DT_UINT8);

    /* smooth values outside mask */
    memcpy(buffer, TAr, nvox * sizeof(float));
    double s[3] = {20, 20, 20};
    smooth_subsample_float(buffer, dims, voxelsize, s, 1, 4.0);
    for (i = 0; i < nvox; ++i)
        if (mask[i] == 0)
            TAr[i] = buffer[i];

    /* rescue mask and create new mask that is only defined inside */
    for (i = 0; i < nvox; ++i)
        mask2[i] = (mask[i] > 0) && (vol[i] == 0);

    double laplace_thresh = 0.4;
    laplace3R(TAr, mask2, dims, laplace_thresh);
    median_subsample3(TAr, dims, voxelsize, 1, 2.0, DT_FLOAT32);
    laplace3R(TAr, mask2, dims, laplace_thresh);

    /* only keep TAr inside (closed) mask */
    for (i = 0; i < nvox; ++i)
        if ((mask[i] == 0) && (vol[i] == 0))
            TAr[i] = 0.0;

    /* again apply euclidean_distance to fill values in background with neighbours */
    euclidean_distance(TAr, NULL, dims, NULL, 1);

    memcpy(buffer, TAr, nvox * sizeof(float));
    for (i = 0; i < 3; ++i)
        s[i] = 40.0;
    smooth_subsample_float(buffer, dims, voxelsize, s, 1, 4.0);
    for (i = 0; i < nvox; ++i)
        if (mask[i] == 0)
            TAr[i] = buffer[i];
    for (i = 0; i < nvox; ++i)
        mask[i] = (mask[i] == 0);
    laplace3R(TAr, mask, dims, laplace_thresh);
    median_subsample3(TAr, dims, voxelsize, 1, 2.0, DT_FLOAT32);

    for (i = 0; i < nvox; ++i)
        mask[i] = (vol[i] == 0);
    laplace3R(TAr, mask, dims, laplace_thresh);

    memcpy(vol, TAr, nvox * sizeof(float));

    free(buffer);
    free(mask);
    free(mask2);
    free(TAr);
}

/**
 * \brief Clean up tissue probability map by morphological refinement.
 *
 * Refines a tissue probability array (containing CSF, GM, WM probabilities) by iteratively
 * applying erosion and conditional dilation operations. This cleanup process improves
 * tissue classification by removing small isolated regions and bridging small gaps,
 * while preserving thin structures (e.g., cerebellum, deep brain structures) using
 * distance-weighted operations.
 *
 * Algorithm:
 *  1. Extract WM and GM probability maps from input array
 *  2. Create distance map to tissue boundary (to weight central regions higher)
 *  3. Initial erosion phase (2 iterations) to remove noise
 *  4. Conditional dilation phase to restore shape while maintaining tissue separation
 *  5. Prevent false gaps between hemispheres using morphological closing
 *  6. Update probability map in-place with cleaned tissue probabilities
 *
 * \param prob     (in/out) unsigned char[3*nvox]; tissue probability array
 *                          [0:nvox-1]=CSF, [nvox:2*nvox-1]=GM, [2*nvox:3*nvox-1]=WM
 *                          Modified in-place by cleanup operations
 * \param dims     (in)     {nx, ny, nz} volume dimensions
 * \param voxelsize (in)     {sx, sy, sz} voxel spacing in mm; used for morphological scaling
 * \param strength  (in)     cleanup strength (0..N); controls dilation threshold
 *                           (higher = more aggressive cleanup)
 */
void cleanup_brain(unsigned char *prob, int dims[3], double voxelsize[3], int strength)
{
    double scale = 3.0 / (voxelsize[0] + voxelsize[1] + voxelsize[2]);
    int niter, iter, nvox, th, th_erode, th_dilate, i, j, gm_offset, wm_offset, csf_offset;
    float *wm, *gm, *dist;
    float bp, tot, max_dist;
    double filt[3] = {0.75, 1.0, 0.75};

    niter = 32;
    th_erode = 153;                   // initial threshold for erosion 0.6*255.0
    th_dilate = 38 + (strength * 13); // threshold for dilation (0.15 + strength*0.05)*255
    th_dilate = 38 + (strength * 13); // threshold for dilation (0.15 + strength*0.05)*255

    nvox = dims[0] * dims[1] * dims[2];

    // we need the offsets for the tissue classes for prob array
    gm_offset = (int)(GM - 1) * nvox;
    wm_offset = (int)(WM - 1) * nvox;
    csf_offset = (int)(CSF - 1) * nvox;

    /* ensure that sum of filt is 1 */
    tot = 0.0;
    for (i = 0; i < 3; ++i)
        tot += filt[i];
    for (i = 0; i < 3; ++i)
        filt[i] /= tot;

    wm = (float *)malloc(sizeof(float) * nvox);
    gm = (float *)malloc(sizeof(float) * nvox);
    dist = (float *)malloc(sizeof(float) * nvox);

    if (!wm || !gm || !dist)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    /* init with WM and GM */
    for (i = 0; i < nvox; ++i)
    {
        wm[i] = (float)prob[i + wm_offset];
        gm[i] = (float)prob[i + gm_offset];
    }

    /* prepare mask for distance map */
    for (i = 0; i < nvox; i++)
        dist[i] = ((wm[i] + gm[i] + (float)prob[i + csf_offset]) > 0.0) ? 0.0 : 1.0;

    // prevent that correction is made between the hemispheres by closing holes
    morph_close_float(dist, dims, 3, 0.1);

    // get distance to background in order to use this to weight cleanup more
    // to the outer parts of the label mask. This prevents cutting thin structures
    // in the cerebellum or central structures
    euclidean_distance(dist, NULL, dims, NULL, 0);

    /* scale distance to 0..1  */
    max_dist = get_max(dist, nvox, 0, DT_FLOAT32);
    for (i = 0; i < nvox; i++)
        dist[i] /= max_dist;

    /* use cubic distance weights to weight central regions (i.e. subcortical
       structures) more */
    for (i = 0; i < nvox; i++)
        dist[i] *= dist[i];

    /* mask computed from gm and wm */
    /* erosions and conditional dilations */
    for (iter = 0; iter < niter; iter++)
    {

        /*  start with 2 iterations of erosions */
        th = (iter < 2) ? th_erode : th_dilate;

        /* b = (b>th).*(white+gray) */
        for (i = 0; i < nvox; ++i)
        {
            bp = (float)prob[i + gm_offset] + (float)prob[i + wm_offset];
            wm[i] = (wm[i] > (float)th) ? MIN(bp, 255.0) : 0.0;
        }

        /* convolve mask with filter width of 3 voxel */
        convxyz_float(wm, filt, filt, filt, 3, 3, 3, -1, -1, -1, wm, dims);
    }

    // apply opening, but keep original values otherwise
    morph_open_float(wm, dims, MAX(1, roundf(scale * strength)), 0.1, 1);

    th = 13; // threshold for final cleanup 0.05*255
    for (i = 0; i < nvox; ++i)
    {
        bp = (float)prob[i + gm_offset] + (float)prob[i + wm_offset];
        bp = ((bp > (float)th && wm[i] > (float)th)) ? 1.0 : 0.0;

        // rescue original segmentation for average weighting
        wm[i] = (float)prob[i + wm_offset];
        gm[i] = (float)prob[i + gm_offset];

        // apply cleanup
        if (bp == 0)
        {
            prob[i + gm_offset] = 0;
            prob[i + wm_offset] = 0;
        }
    }

    // use weighted average w.r.t distance to weight cleaned and original segmentation
    for (i = 0; i < nvox; i++)
    {
        prob[i + gm_offset] = (unsigned char)roundf(dist[i] * gm[i] + (1.0 - dist[i]) * (float)prob[i + gm_offset]);
        prob[i + wm_offset] = (unsigned char)roundf(dist[i] * wm[i] + (1.0 - dist[i]) * (float)prob[i + wm_offset]);
    }

    // ensure that overall sum of all tissue classes per voxel is 255 for uint8
    for (i = 0; i < nvox; ++i)
    {
        tot = 0.0;
        for (j = 0; j < 3; ++j)
            tot += (float)prob[i + j * nvox];
        for (j = 0; j < 3; ++j)
            prob[i + j * nvox] = (unsigned char)(roundf((float)prob[i + j * nvox] / tot * 255.0));
    }

    free(gm);
    free(wm);
    free(dist);
}

/**
 * keep_largest_cluster_float - Identifies the largest cluster in a 3D volume.
 *
 * This sub-function processes a 3D volume (such as an MRI scan) and identifies the largest
 * cluster of voxels that exceed a specified threshold. The function operates on a volume
 * represented as a linear array and modifies the input data to retain only the largest
 * cluster, setting all other values to zero.
 *
 * inData: Pointer to the float array representing the input 3D volume. The array should
 *          have 'nvox' elements. This array is modified in place, with only the largest
 *          cluster's voxels retained.
 *
 * thresh: A double value representing the threshold. Voxels with values equal to or greater
 *          than this threshold are considered part of a cluster.
 *
 * dims: Pointer to an integer array of size 3, indicating the dimensions of the volume
 *        (e.g., [width, height, depth]).
 *
 * min_size: Integer value that selects the cluster criterion. A value >= 0 keeps only the
 *            single largest cluster and the magnitude is not used. A negative value keeps
 *            every cluster holding at least |min_size| voxels.
 *
 * retain_above_th: Integer value that defines whether we set all smaller clusters to zero,
 *                   but retain all original values (by setting retain_above_th to 1), or we
 *                   only keep values in larger clusters that are then thresholded.
 *
 * conn: Integer value that sets the connection-scheme to 6, 18 or 26 neighbours.
 *
 * The function first initializes auxiliary arrays to track used voxels and to store the output
 * data. It then iterates through the volume, identifying connected voxels that form clusters
 * and exceed the threshold. The size of each cluster is determined, and the largest one is
 * identified. Finally, the input data is modified so that all smaller clusters are filled
 * with zeros and the original values are retained otherwise.
 *
 */
static void keep_largest_cluster_float(float *inData, double thresh, int *dims, int min_size, int retain_above_th, int conn)
{
    float valToAdd;
    float *outData;
    int i, j, k, ti, tj, tk, maxi, maxj, maxk, mini, minj, mink, ind, ind1;
    int maxInd = 0, growingInd, growingCur;
    int nvox = dims[0] * dims[1] * dims[2];
    char *flagUsed;
    short *growing;

    if ((conn != 6) && (conn != 18) && (conn != 26))
    {
        printf("Values for connectivity can be only 6, 18 or 26.\n");
        exit(EXIT_FAILURE);
    }

    int adiff = 1; // connectivity 6: faces only
    if (conn == 18)
        adiff = 2; // connectivity 18: faces+edges
    if (conn == 26)
        adiff = 3; // connectivity 26: faces+edges+corners

    flagUsed = (char *)malloc(nvox * sizeof(char));
    outData = (float *)malloc(nvox * sizeof(float));
    growing = (short *)malloc(nvox * 3 * sizeof(short));

    /* check success of memory allocation */
    if (!flagUsed || !outData || !growing)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    for (i = 0; i < nvox; ++i)
    {
        flagUsed[i] = 0;
        outData[i] = 0.0;
    }

    for (k = 0; k < dims[2]; ++k)
        for (j = 0; j < dims[1]; ++j)
            for (i = 0; i < dims[0]; ++i)
            {
                ind = k * (dims[0] * dims[1]) + (j * dims[0]) + i;

                if (!flagUsed[ind] && inData[ind] >= thresh)
                {
                    flagUsed[ind] = 1;
                    growingInd = 3;
                    growingCur = 0;
                    growing[0] = i;
                    growing[1] = j;
                    growing[2] = k;

                    while (growingCur < growingInd)
                    {
                        maxi = MIN(dims[0], growing[growingCur] + 2);
                        maxj = MIN(dims[1], growing[growingCur + 1] + 2);
                        maxk = MIN(dims[2], growing[growingCur + 2] + 2);

                        mini = MAX(0, growing[growingCur] - 1);
                        minj = MAX(0, growing[growingCur + 1] - 1);
                        mink = MAX(0, growing[growingCur + 2] - 1);

                        for (tk = mink; tk < maxk; ++tk)
                            for (tj = minj; tj < maxj; ++tj)
                                for (ti = mini; ti < maxi; ++ti)
                                {
                                    /*  Check for corners and edges depending on defined connectivity */
                                    if (abs(ti - growing[growingCur]) + abs(tj - growing[growingCur + 1]) + abs(tk - growing[growingCur + 2]) > adiff)
                                        continue;
                                    ind1 = tk * (dims[0] * dims[1]) + (tj * dims[0]) + ti;

                                    if (!flagUsed[ind1] && inData[ind1] >= thresh)
                                    {
                                        flagUsed[ind1] = 1;
                                        growing[growingInd] = ti;
                                        growing[growingInd + 1] = tj;
                                        growing[growingInd + 2] = tk;
                                        growingInd += 3;
                                    }
                                }
                        growingCur += 3;
                    }

                    growingCur = 0;

                    while (growingCur < growingInd)
                    {
                        outData[growing[growingCur + 2] * (dims[0] * dims[1]) + (growing[growingCur + 1] * dims[0]) + growing[growingCur]] += (float)growingInd;
                        growingCur += 3;
                    }
                }
            }

    /* Either keep only the largest cluster (min_size >= 0), or keep every
     * cluster of at least |min_size| voxels (min_size < 0). outData holds
     * 3*cluster_size, so a voxel-count threshold has to be scaled by 3 to be
     * comparable against it. */
    if (min_size >= 0)
        maxInd = get_max(outData, nvox, 0, DT_FLOAT32);
    else
        maxInd = 3 * (-min_size);

    /* set values with smaller clusters to zero */
    /* Depending on the parameter retain_above_th we either set smaller clusters to zero,
     * but retain all original values otherwise, or we only keep values in larger clusters
     * that are then thresholded */
    for (i = 0; i < nvox; ++i)
    {
        if (retain_above_th)
        {
            if ((outData[i] > 0) && (outData[i] < maxInd))
                inData[i] = 0.0;
        }
        else
            inData[i] = (outData[i] >= maxInd) ? inData[i] : 0;
    }

    free(flagUsed);
    free(growing);
    free(outData);
}

/**
 * keep_largest_cluster - Identifies the largest cluster in a 3D volume.
 *
 * This function calls keep_largest_cluster_float and converts datatypes of
 * input and output. It identifies connected components in a binary or labeled volume
 * and retains only the largest cluster, optionally filtered by size constraints.
 *
 * \param data        (in/out) volume data (pointer to any supported datatype)
 * \param thresh      (in)     threshold for connectivity; voxels above this connect
 * \param dims        (in)     volume dimensions {nx, ny, nz}
 * \param datatype    (in)     data type descriptor (e.g., DT_FLOAT32, DT_UINT8)
 * \param min_size    (in)     >=0 keeps only the largest cluster (magnitude unused);
 *                             <0 keeps every cluster of at least |min_size| voxels
 * \param retain_above_th (in) if 1, set smaller clusters to 0; if 0, invert logic
 * \param conn        (in)     connectivity: 6 (face), 18 (face+edge), 26 (face+edge+corner)
 */
void keep_largest_cluster(void *data, double thresh, int *dims, int datatype, int min_size, int retain_above_th, int conn)
{
    int nvox;
    float *buffer;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);
    keep_largest_cluster_float(buffer, thresh, dims, min_size, retain_above_th, conn);
    convert_output_type_float(data, buffer, nvox, datatype);

    free(buffer);
}

/**
 * \brief Fill holes in a binary or thresholded volume.
 *
 * Identifies and fills small background regions (holes) in a thresholded volume.
 * Uses connected-component analysis to identify isolated background voxels and
 * replaces them with estimated foreground or specified fill values.
 *
 * Algorithm:
 *  1. Threshold input volume (values < thresh are potential holes)
 *  2. Invert mask to identify connected background components
 *  3. Keep only the largest background cluster (typically representing true background)
 *  4. Fill identified holes with specified value or smooth estimate from neighbors
 *  5. Convert result back to original datatype
 *
 * \param data      (in/out) void pointer to volume data; type given by datatype parameter
 * \param dims      (in)     {nx, ny, nz} volume dimensions
 * \param thresh    (in)     threshold value; voxels < thresh are treated as potential holes
 * \param fill_value (in)    value to fill holes with;
 *                            if negative, holes are filled with locally estimated values
 *                            if >=0, holes are filled with this fixed value
 * \param datatype  (in)     data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void fill_holes(void *data, int *dims, double thresh, double fill_value, int datatype)
{
    int i, nvox;
    float *buffer, *mask_inv;
    double voxelsize[3] = {1.0, 1.0, 1.0};
    unsigned char *mask_fill;

    nvox = dims[0] * dims[1] * dims[2];
    buffer = (float *)malloc(sizeof(float) * nvox);
    mask_inv = (float *)malloc(sizeof(float) * nvox);
    mask_fill = (unsigned char *)malloc(sizeof(unsigned char) * nvox);

    /* check success of memory allocation */
    if (!buffer || !mask_fill || !mask_inv)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type_float(data, buffer, nvox, datatype);

    /* get inverted mask after thresholding */
    for (i = 0; i < nvox; ++i)
        mask_inv[i] = (buffer[i] >= thresh) ? 0.0 : 1.0;

    /* retain largest cluster of inverted mask, which should be the background */
    keep_largest_cluster_float(mask_inv, thresh, dims, 0, 1, 18);

    /* fill those values (=holes) that were removed by the previous keep_largest_cluster step */
    for (i = 0; i < nvox; ++i)
        mask_fill[i] = ((mask_inv[i] == 0.0) && (buffer[i] < thresh)) ? 1 : 0;

    if (fill_value < 0.0)
    {
        euclidean_distance(buffer, mask_fill, dims, NULL, 1);

        /* ensure a minimum filled value that is to the threshold*1.001 */
        for (i = 0; i < nvox; ++i)
            buffer[i] = ((mask_fill[i] == 1) && (buffer[i] <= thresh)) ? thresh * 1.001 : buffer[i];
    }
    else
    {
        for (i = 0; i < nvox; ++i)
            buffer[i] = (mask_fill[i] == 1) ? fill_value : buffer[i];
    }

    convert_output_type_float(data, buffer, nvox, datatype);

    free(buffer);
    free(mask_inv);
    free(mask_fill);
}

/**
 * Compute x-gradient of 3D volume
 */
static float gradientX(float *src, int i, int j, int k, int dims[3], double voxelsize[3])
{
    int index = sub2ind(i, j, k, dims);
    float dx = voxelsize[0]; // X-axis voxel size

    if (i > 0 && i < dims[0] - 1)
        return (src[sub2ind(i + 1, j, k, dims)] - src[sub2ind(i - 1, j, k, dims)]) / (2.0 * dx);
    else if (i == 0)
        return (src[sub2ind(i + 1, j, k, dims)] - src[index]) / dx;
    else // i == dims[0] - 1
        return (src[index] - src[sub2ind(i - 1, j, k, dims)]) / dx;
}

/**
 * Compute y-gradient of 3D volume
 */
static float gradientY(float *src, int i, int j, int k, int dims[3], double voxelsize[3])
{
    int index = sub2ind(i, j, k, dims);
    float dy = voxelsize[1]; // Y-axis voxel size

    if (j > 0 && j < dims[1] - 1)
        return (src[sub2ind(i, j + 1, k, dims)] - src[sub2ind(i, j - 1, k, dims)]) / (2.0 * dy);
    else if (j == 0)
        return (src[sub2ind(i, j + 1, k, dims)] - src[index]) / dy;
    else // j == dims[1] - 1
        return (src[index] - src[sub2ind(i, j - 1, k, dims)]) / dy;
}

/**
 * Compute z-gradient of 3D volume
 */
static float gradientZ(float *src, int i, int j, int k, int dims[3], double voxelsize[3])
{
    int index = sub2ind(i, j, k, dims);
    float dz = voxelsize[2]; // Z-axis voxel size

    if (k > 0 && k < dims[2] - 1)
        return (src[sub2ind(i, j, k + 1, dims)] - src[sub2ind(i, j, k - 1, dims)]) / (2.0 * dz);
    else if (k == 0)
        return (src[sub2ind(i, j, k + 1, dims)] - src[index]) / dz;
    else // k == dims[2] - 1
        return (src[index] - src[sub2ind(i, j, k - 1, dims)]) / dz;
}

/**
 * \brief Matrix that maps a gradient3D() gradient into world space.
 *
 * With x = A u + b (A = sto_xyz) the world gradient is A^-T dI/du, and
 * dI/du = diag(vx) g for the per-mm voxel-axis gradient g of gradient3D().
 *
 * \param nii_ptr (in)  NIfTI header (sto_xyz and voxel size dx, dy, dz)
 * \param M       (out) 3x3 matrix, g_world = M * g_gradient3D
 */
void gradient3D_world_matrix(const nifti_image *nii_ptr, double M[3][3])
{
    mat44 inv = nifti_mat44_inverse(nii_ptr->sto_xyz);
    double vx[3] = {fabs(nii_ptr->dx), fabs(nii_ptr->dy), fabs(nii_ptr->dz)};
    int r, c;

    for (r = 0; r < 3; r++)
        for (c = 0; c < 3; c++)
            M[r][c] = inv.m[c][r] * vx[c];
}

/* Per-thread arguments for gradient3D: one [ini,fin) slab of i-planes.
   Iterations are independent and write disjoint grad_*[index]. */
typedef struct
{
    float *src, *grad_mag, *grad_x, *grad_y, *grad_z;
    int dims[3];
    double voxelsize[3];
    int ini, fin; /* i-range owned by this worker */
} gradient3D_args;

static void *
gradient3D_worker(void *p)
{
    gradient3D_args a = *(gradient3D_args *)p;
    int i, j, k, index;
    float gradx, grady, gradz;

    for (i = a.ini; i < a.fin; ++i)
    {
        for (j = 0; j < a.dims[1]; ++j)
        {
            for (k = 0; k < a.dims[2]; ++k)
            {
                index = sub2ind(i, j, k, a.dims);
                gradx = gradientX(a.src, i, j, k, a.dims, a.voxelsize);
                grady = gradientY(a.src, i, j, k, a.dims, a.voxelsize);
                gradz = gradientZ(a.src, i, j, k, a.dims, a.voxelsize);

                /* Also output xyz-gradients */
                if (a.grad_x)
                    a.grad_x[index] = gradx;
                if (a.grad_y)
                    a.grad_y[index] = grady;
                if (a.grad_z)
                    a.grad_z[index] = gradz;

                /* Also output gradient magnitude */
                if (a.grad_mag)
                    a.grad_mag[index] = sqrtf(gradx * gradx + grady * grady + gradz * gradz);
            }
        }
    }

    return NULL;
}

/**
 * \brief Compute local gradient magnitude and components for a 3D volume.
 *
 * Calculates the spatial gradient (first derivatives) at each voxel using
 * finite differences, with boundary-aware handling at volume edges.
 * Optionally outputs the gradient magnitude and individual x, y, z components.
 *
 * \param src       (in)  input volume float[dims[0]*dims[1]*dims[2]]
 * \param grad_mag  (out) gradient magnitude; NULL to skip (optional)
 * \param grad_x    (out) x-component of gradient; NULL to skip (optional)
 * \param grad_y    (out) y-component of gradient; NULL to skip (optional)
 * \param grad_z    (out) z-component of gradient; NULL to skip (optional)
 * \param dims      (in)  volume dimensions {nx, ny, nz}
 * \param voxelsize (in)  voxel spacing in mm {dx, dy, dz}
 *
 * \note Boundary voxels use one-sided differences to avoid out-of-bounds access.
 */
void gradient3D(float *src, float *grad_mag, float *grad_x, float *grad_y,
                float *grad_z, int dims[3], double voxelsize[3])
{
    int t, nthreads;
    gradient3D_args *args;

    // Partition the i-planes across worker threads (static schedule)
    nthreads = (dims[0] < MAX_NTHREADS) ? dims[0] : MAX_NTHREADS;
    if (nthreads < 1)
        nthreads = 1;

    args = (gradient3D_args *)malloc((size_t)nthreads * sizeof(gradient3D_args));
    if (!args)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }
    for (t = 0; t < nthreads; t++)
    {
        args[t].src = src;
        args[t].grad_mag = grad_mag;
        args[t].grad_x = grad_x;
        args[t].grad_y = grad_y;
        args[t].grad_z = grad_z;
        args[t].dims[0] = dims[0];
        args[t].dims[1] = dims[1];
        args[t].dims[2] = dims[2];
        args[t].voxelsize[0] = voxelsize[0];
        args[t].voxelsize[1] = voxelsize[1];
        args[t].voxelsize[2] = voxelsize[2];
        args[t].ini = (t * dims[0]) / nthreads;
        args[t].fin = ((t + 1) * dims[0]) / nthreads;
    }

    cat_parallel_run(nthreads, gradient3D_worker, args, sizeof(gradient3D_args));
    free(args);
}

/* ===================== Quadratic B-spline sampling ===================== */

/* Pole of the quadratic B-spline prefilter, sqrt(8) - 3 */
#define BSPLINE2_POLE (-0.17157287525380990239662255158060)
/* Samples in the causal initialisation of a long line: z^k drops below
   e^-30 after ceil(-30 / log|z|) = 18 of them */
#define BSPLINE2_HORIZON 18

/**
 * \brief Quadratic B-spline prefilter along the rows of an n x m block, in place.
 *
 * Filters each of the m columns of the row-major block b (n rows) with Unser's
 * recursive filter: pole sqrt(8)-3, a causal and an anti-causal first-order
 * recursion with mirror-symmetric boundaries.  The causal recursion starts
 * from the boundary sum, truncated after BSPLINE2_HORIZON samples on longer
 * lines, the anti-causal one from its closed form -- step for step what
 * spline_resize (utils.filter_last_dim) does.  Doing m columns at once keeps
 * the inner loops contiguous.  A line of one sample is left as it is (the
 * closed form divides by zero there).
 *
 * \param b (in/out) double[n*m]
 * \param n (in)     length of the lines (rows of the block)
 * \param m (in)     number of lines (columns of the block)
 */
static void
bspline2_filter_block(double *b, int n, size_t m)
{
    const double z = BSPLINE2_POLE;
    const double gain = (1.0 - z) * (1.0 - 1.0 / z);
    const double end = z / (z * z - 1.0);
    double zk;
    size_t j;
    int i, k;

    if (n < 2)
        return;
    for (i = 0; i < n; i++)
        for (j = 0; j < m; j++)
            b[(size_t)i * m + j] *= gain;

    /* causal initialisation, into row 0 */
    if (BSPLINE2_HORIZON < n)
    {
        zk = 1.0;
        for (k = 1; k < BSPLINE2_HORIZON; k++)
        {
            zk *= z;
            for (j = 0; j < m; j++)
                b[j] += b[(size_t)k * m + j] * zk;
        }
    }
    else
    {
        const double a = pow(z, n - 1);

        zk = 1.0;
        for (k = 1; k < n - 1; k++)
        {
            double w;

            zk *= z;
            w = zk + a * a / zk;
            for (j = 0; j < m; j++)
                b[j] += b[(size_t)k * m + j] * w;
        }
        for (j = 0; j < m; j++)
            b[j] = (b[j] + a * b[(size_t)(n - 1) * m + j]) / (1.0 - a * a);
    }

    /* causal recursion */
    for (i = 1; i < n; i++)
        for (j = 0; j < m; j++)
            b[(size_t)i * m + j] += z * b[(size_t)(i - 1) * m + j];

    /* anti-causal initialisation and recursion */
    for (j = 0; j < m; j++)
        b[(size_t)(n - 1) * m + j] =
            (z * b[(size_t)(n - 2) * m + j] + b[(size_t)(n - 1) * m + j]) * end;
    for (i = n - 2; i >= 0; i--)
        for (j = 0; j < m; j++)
            b[(size_t)i * m + j] = z * (b[(size_t)(i + 1) * m + j] - b[(size_t)i * m + j]);
}

/** Argument slot of one prefilter worker. */
typedef struct
{
    float *coef;
    int nx, ny, nz;
    int axis;     /* 2: along z, 1: along y, 0: along x */
    int ini, fin; /* this worker's y-rows (axis 2) or z-planes (axes 1 and 0) */
} bspline2_filter_args_t;

/** \brief Worker of bspline2_prefilter(): filters its share of lines along one axis. */
static void *
bspline2_filter_worker(void *arg)
{
    const bspline2_filter_args_t *a = (const bspline2_filter_args_t *)arg;
    const int nx = a->nx, ny = a->ny, nz = a->nz;
    const size_t nxy = (size_t)nx * ny;
    const size_t len = (a->axis == 2) ? (size_t)nz * nx : nxy;
    double *b = (double *)malloc(sizeof(double) * len);
    size_t i;
    int x, y, z;

    if (!b)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }
    if (a->axis == 2)
    {
        /* the x-row of every plane at this y, as an nz x nx block */
        for (y = a->ini; y < a->fin; y++)
        {
            for (z = 0; z < nz; z++)
                for (x = 0; x < nx; x++)
                    b[(size_t)z * nx + x] = a->coef[(size_t)z * nxy + (size_t)y * nx + x];
            bspline2_filter_block(b, nz, (size_t)nx);
            for (z = 0; z < nz; z++)
                for (x = 0; x < nx; x++)
                    a->coef[(size_t)z * nxy + (size_t)y * nx + x] = (float)b[(size_t)z * nx + x];
        }
    }
    else
    {
        for (z = a->ini; z < a->fin; z++)
        {
            float *plane = a->coef + (size_t)z * nxy;

            if (a->axis == 1)
            {
                /* the plane itself is an ny x nx block */
                for (i = 0; i < nxy; i++)
                    b[i] = plane[i];
                bspline2_filter_block(b, ny, (size_t)nx);
                for (i = 0; i < nxy; i++)
                    plane[i] = (float)b[i];
            }
            else
            {
                /* along x: transpose the plane into an nx x ny block */
                for (y = 0; y < ny; y++)
                    for (x = 0; x < nx; x++)
                        b[(size_t)x * ny + y] = plane[(size_t)y * nx + x];
                bspline2_filter_block(b, nx, (size_t)ny);
                for (y = 0; y < ny; y++)
                    for (x = 0; x < nx; x++)
                        plane[(size_t)y * nx + x] = (float)b[(size_t)x * ny + y];
            }
        }
    }
    free(b);
    return NULL;
}

/**
 * \brief Quadratic B-spline coefficients of a volume, in place.
 *
 * Filters along z, then y, then x -- the order of spline_resize -- with each
 * pass split across up to MAX_NTHREADS threads.
 *
 * \param coef (in/out) float[nx*ny*nz]: the volume, replaced by its coefficients
 * \param dims (in)     {nx, ny, nz}
 */
static void
bspline2_prefilter(float *coef, int dims[3])
{
    int axis, t;

    for (axis = 2; axis >= 0; axis--)
    {
        const int units = (axis == 2) ? dims[1] : dims[2];
        const int nthreads = cat_parallel_nthreads(units);
        bspline2_filter_args_t *args =
            (bspline2_filter_args_t *)malloc((size_t)nthreads * sizeof(bspline2_filter_args_t));

        if (!args)
        {
            fprintf(stderr, "Memory allocation error\n");
            exit(EXIT_FAILURE);
        }
        for (t = 0; t < nthreads; t++)
        {
            args[t].coef = coef;
            args[t].nx = dims[0];
            args[t].ny = dims[1];
            args[t].nz = dims[2];
            args[t].axis = axis;
            args[t].ini = (int)(((long)t * units) / nthreads);
            args[t].fin = (int)(((long)(t + 1) * units) / nthreads);
        }
        cat_parallel_run(nthreads, bspline2_filter_worker, args, sizeof(bspline2_filter_args_t));
        free(args);
    }
}

/**
 * \brief Offsets and weights of the three B-spline taps along one axis.
 *
 * Taps outside the volume, and every tap of a non-finite position, get
 * weight 0 and offset 0 (the zero padding of spline_resize).
 */
static void
bspline2_taps(double g, int n, int align_corners, size_t stride, size_t idx[3], double w[3])
{
    /* normalised coordinate -> voxel coordinate */
    const double u = align_corners ? (g + 1.0) * 0.5 * (double)(n - 1)
                                   : ((g + 1.0) * (double)n - 1.0) * 0.5;
    const double fl = floor(u - 0.5);
    int t;

    for (t = 0; t < 3; t++)
    {
        const double node = fl + (double)t;

        if (node >= 0.0 && node < (double)n) /* false for NaN as well */
        {
            const double x = fabs(u - node);

            idx[t] = (size_t)node * stride;
            w[t] = (x < 0.5) ? 0.75 - x * x : 0.5 * (1.5 - x) * (1.5 - x);
        }
        else
        {
            idx[t] = 0;
            w[t] = 0.0;
        }
    }
}

/** Argument slot of one sampling worker. */
typedef struct
{
    const float *coef;
    const float *grid;
    float *out;
    int nx, ny, nz;
    int align_corners;
    size_t ini, fin; /* this worker's positions */
} bspline2_sample_args_t;

/** \brief Worker of bspline_sample(): 27 taps per position. */
static void *
bspline2_sample_worker(void *arg)
{
    const bspline2_sample_args_t *a = (const bspline2_sample_args_t *)arg;
    const size_t sy = (size_t)a->nx, sz = (size_t)a->nx * a->ny;
    size_t p, ix[3], iy[3], iz[3];
    double wx[3], wy[3], wz[3];
    int i, j, k;

    for (p = a->ini; p < a->fin; p++)
    {
        const float *g = a->grid + 3 * p;
        double acc = 0.0;

        bspline2_taps((double)g[0], a->nx, a->align_corners, 1, ix, wx);
        bspline2_taps((double)g[1], a->ny, a->align_corners, sy, iy, wy);
        bspline2_taps((double)g[2], a->nz, a->align_corners, sz, iz, wz);
        for (i = 0; i < 3; i++)
            for (j = 0; j < 3; j++)
            {
                const double wzy = wz[i] * wy[j];
                const float *c = a->coef + iz[i] + iy[j];

                for (k = 0; k < 3; k++)
                    acc += (double)c[ix[k]] * (wzy * wx[k]);
            }
        a->out[p] = (float)acc;
    }
    return NULL;
}

/**
 * \brief Sample a volume with a quadratic B-spline at normalised positions.
 *
 * With prefilter the volume is first turned into B-spline coefficients, so the
 * samples interpolate it; the 27 coefficients around each position are then
 * weighted with the quadratic B-spline.  Positions follow the convention of
 * torch.nn.functional.grid_sample: normalised to [-1, 1] per axis, -1 and 1
 * being the centres of the first and last voxel with align_corners and their
 * outer edges without it.  Taps outside the volume count as 0, as does every
 * tap of a non-finite position.  With align_corners this is
 * spline_resize.grid_sample up to float rounding: the filter and the sums run
 * in double precision, the coefficients are stored as float.  Both stages run
 * on up to MAX_NTHREADS threads.
 *
 * \param vol           (in)  float[nx*ny*nz], x fastest
 * \param dims          (in)  {nx, ny, nz}
 * \param grid          (in)  float[3*npoints]: x, y, z of each position
 * \param npoints       (in)  number of positions
 * \param out           (out) float[npoints]
 * \param align_corners (in)  non-zero: -1 and 1 are voxel centres, otherwise voxel edges
 * \param prefilter     (in)  non-zero: interpolate; 0: use the volume as the coefficients
 * \param use_mask      (in)  non-zero, with prefilter: voxels equal to mask_value keep it
 *                            as their coefficient
 * \param mask_value    (in)  see use_mask
 */
void bspline_sample(const float *vol, int dims[3], const float *grid, size_t npoints,
                    float *out, int align_corners, int prefilter, int use_mask,
                    float mask_value)
{
    const size_t nvox = (size_t)(dims[0] > 0 ? dims[0] : 0) *
                        (size_t)(dims[1] > 0 ? dims[1] : 0) *
                        (size_t)(dims[2] > 0 ? dims[2] : 0);
    const float *src = vol;
    float *coef = NULL;
    bspline2_sample_args_t *args;
    size_t v;
    int nthreads, t;

    if (npoints == 0)
        return;
    if (nvox == 0)
    {
        for (v = 0; v < npoints; v++)
            out[v] = 0.0f;
        return;
    }

    if (prefilter)
    {
        coef = (float *)malloc(sizeof(float) * nvox);
        if (!coef)
        {
            fprintf(stderr, "Memory allocation error\n");
            exit(EXIT_FAILURE);
        }
        memcpy(coef, vol, sizeof(float) * nvox);
        bspline2_prefilter(coef, dims);
        if (use_mask)
            for (v = 0; v < nvox; v++)
                if (vol[v] == mask_value)
                    coef[v] = mask_value;
        src = coef;
    }

    nthreads = cat_parallel_nthreads(npoints > (size_t)INT_MAX ? INT_MAX : (int)npoints);
    args = (bspline2_sample_args_t *)malloc((size_t)nthreads * sizeof(bspline2_sample_args_t));
    if (!args)
    {
        fprintf(stderr, "Memory allocation error\n");
        exit(EXIT_FAILURE);
    }
    for (t = 0; t < nthreads; t++)
    {
        args[t].coef = src;
        args[t].grid = grid;
        args[t].out = out;
        args[t].nx = dims[0];
        args[t].ny = dims[1];
        args[t].nz = dims[2];
        args[t].align_corners = align_corners;
        args[t].ini = (npoints / (size_t)nthreads) * (size_t)t;
        args[t].fin = (t == nthreads - 1) ? npoints : (npoints / (size_t)nthreads) * (size_t)(t + 1);
    }
    cat_parallel_run(nthreads, bspline2_sample_worker, args, sizeof(bspline2_sample_args_t));
    free(args);
    free(coef);
}

/* Mark voxel m of the background as connected with the border and append it to
   the queue.  Returns the number of voxels appended. */
static int
reach(unsigned char *mask, int m, int *queue)
{
    if (mask[m])
        return 0;
    mask[m] = 2;
    *queue = m;
    return 1;
}

/**
 * \brief Fill the holes of a mask.
 *
 * A hole is background that no path over voxel faces connects with the border
 * of the volume, as in the Python package fill_voids.  fill_holes() keeps the
 * largest background component over faces and edges instead, and leaves a hole
 * open that leaks through an edge.
 *
 * \param mask (in/out) 0 and 1
 * \param dims (in)     {nx, ny, nz}, at most INT_MAX voxels
 * \return 0 on success, 2 if memory ran out
 */
int fill_voids(unsigned char *mask, const int dims[3])
{
    const int nx = dims[0], ny = dims[1], nz = dims[2], nxy = nx * ny, n = nxy * nz;
    int *queue, count = 0, cur, end = 0, i;

    for (i = 0; i < n; i++)
        count += !mask[i];
    if (!count)
        return 0;
    queue = (int *)malloc(sizeof(int) * (size_t)count);
    if (!queue)
        return 2;
    for (i = 0; i < n; i++)
    {
        const int x = i % nx, y = (i / nx) % ny, z = i / nxy;

        if (x == 0 || x == nx - 1 || y == 0 || y == ny - 1 || z == 0 || z == nz - 1)
            end += reach(mask, i, queue + end);
    }
    for (cur = 0; cur < end; cur++)
    {
        const int m = queue[cur], x = m % nx, y = (m / nx) % ny, z = m / nxy;

        if (x > 0) end += reach(mask, m - 1, queue + end);
        if (x < nx - 1) end += reach(mask, m + 1, queue + end);
        if (y > 0) end += reach(mask, m - nx, queue + end);
        if (y < ny - 1) end += reach(mask, m + nx, queue + end);
        if (z > 0) end += reach(mask, m - nxy, queue + end);
        if (z < nz - 1) end += reach(mask, m + nxy, queue + end);
    }
    free(queue);
    for (i = 0; i < n; i++)
        mask[i] = (mask[i] != 2);
    return 0;
}
