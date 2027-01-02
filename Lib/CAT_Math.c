/* Christian Gaser - christian.gaseruni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 */

#include <bicpl.h>
#include "CAT_Math.h"

/**
 * \brief Moore-Penrose pseudo-inverse of an m x n matrix.
 *
 * Produces Ainv, of the same dimensions as A', so that A*Ainv*A = A,
 * Ainv*A*Ainv = Ainv, and A*Ainv and Ainv*A are symmetric. The computation is
 * based on SVD(A); singular values below a tolerance of 1e-10 are treated as
 * zero.
 *
 * \param m    (in)  number of rows of A
 * \param n    (in)  number of columns of A
 * \param A    (in)  m x n matrix (bicpl ALLOC2D layout)
 * \param Ainv (out) n x m pseudo-inverse, allocated by the caller
 * \return rank of A
 */
int pinv(int m, int n, double **A, double **Ainv)
{
    int i, j, k, r;
    double **U, **V, **S, *W, **Ut;

    ALLOC2D(U, m, n);
    ALLOC2D(V, n, n);
    ALLOC2D(S, n, n);
    ALLOC2D(Ut, n, m);
    ALLOC(W, n);

    /*
     * copy matrix A to U, because this matrix will be overwritten by
     * singular_value_decomposition
     */
    for (i = 0; i < m; i++)
        for (j = 0; j < n; j++)
            U[i][j] = A[i][j];

    (void)singular_value_decomposition(m, n, U, W, V);

    /*
     * rank of matrix using a somewhat arbitrary value of 1e-10 as
     * tolerance for singular values
     */
    r = 0;
    for (i = 0; i < n; i++)
        if (W[i] > TOLSVD)
            r += 1;

    if (r == 0)
    {
        for (i = 0; i < n; i++)
            for (j = 0; j < m; j++)
                Ainv[i][j] = 0.0;
    }
    else
    {
        /* S is n x n, and all of it enters the products below: the entries
           outside the leading r x r block are the dropped singular values and
           must be zero.  ALLOC2D does not clear memory, so a rank-deficient A
           would otherwise pick up whatever the allocator returned. */
        for (i = 0; i < n; i++)
        {
            for (j = 0; j < n; j++)
            {
                if (i == j && i < r)
                    S[i][j] = 1 / (W[i] + EPS);
                else
                    S[i][j] = 0.0;
            }
        }

        transpose(m, n, U, Ut);

        matrix_multiply(n, n, n, V, S, S);
        matrix_multiply(n, n, m, S, Ut, Ainv);
    }

    FREE(W);
    FREE2D(U);
    FREE2D(S);
    FREE2D(V);
    FREE2D(Ut);

    return (r);
}

/**
 * \brief Build an orthogonal polynomial basis, matching R's poly(x, degree).
 *
 * Centres x, forms the Vandermonde matrix [1, x, x^2, ..., x^degree] and
 * orthonormalises its columns with modified Gram-Schmidt, then drops the
 * constant column.  Because column j of the QR factorisation satisfies
 * Q_j * R_jj = residual_j, normalising to unit length reproduces exactly
 * R's default (non-raw) orthogonal polynomials.
 *
 * \param x      (in)  input vector of length n
 * \param n      (in)  number of observations
 * \param degree (in)  polynomial degree (>= 1, and < number of distinct x)
 * \param out    (out) caller-allocated array of n*degree doubles, column-major
 * \return 1 on success, 0 on failure (bad arguments or degenerate data)
 */
int orthogonal_poly(const double *x, int n, int degree, double *out)
{
    int    i, j, k;
    double mean = 0.0, dot, norm;
    double *v, **q;

    if (degree < 1 || n < 2 || x == NULL || out == NULL)
        return (0);

    v = (double *) malloc(sizeof(double) * n);
    q = (double **) malloc(sizeof(double *) * (degree + 1));
    if (v == NULL || q == NULL) {
        free(v); free(q);
        return (0);
    }

    for (i = 0; i < n; i++) mean += x[i];
    mean /= n;

    /* q[0] = normalised constant, q[1..degree] = orthonormalised powers */
    for (j = 0; j <= degree; j++) {
        q[j] = (double *) malloc(sizeof(double) * n);
        if (q[j] == NULL) {
            for (k = 0; k < j; k++) free(q[k]);
            free(q); free(v);
            return (0);
        }
        /* v = (x - mean)^j */
        for (i = 0; i < n; i++) v[i] = pow(x[i] - mean, (double) j);
        /* modified Gram-Schmidt against q[0..j-1] */
        for (k = 0; k < j; k++) {
            dot = 0.0;
            for (i = 0; i < n; i++) dot += q[k][i] * v[i];
            for (i = 0; i < n; i++) v[i] -= dot * q[k][i];
        }
        norm = 0.0;
        for (i = 0; i < n; i++) norm += v[i] * v[i];
        norm = sqrt(norm);
        if (norm < 1e-10) {
            for (k = 0; k <= j; k++) free(q[k]);
            free(q); free(v);
            return (0);
        }
        for (i = 0; i < n; i++) q[j][i] = v[i] / norm;
    }

    /* copy q[1..degree] into out (column-major, constant column dropped) */
    for (j = 1; j <= degree; j++)
        for (i = 0; i < n; i++)
            out[(j-1)*n + i] = q[j][i];

    for (j = 0; j <= degree; j++) free(q[j]);
    free(q); free(v);
    return (1);
}

/**
 * \brief Convert arbitrary datatype array to double-precision buffer.
 *
 * Reads n elements from input data pointer and converts them to double values
 * in a pre-allocated buffer. Supports all standard image datatypes (int8, uint8,
 * int16, uint16, int32, uint32, float32, float64).
 *
 * \param data     (in)  void pointer to input array; interpretation based on datatype
 * \param buffer   (out) double[n]; pre-allocated target array
 * \param n        (in)  number of elements to convert
 * \param datatype (in)  data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, DT_FLOAT64, etc.)
 */
void convert_input_type(void *data, double *buffer, int n, int datatype)
{
    int i;
    double tmp;

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    for (i = 0; i < n; i++)
    {
        switch (datatype)
        {
        case DT_INT8:
            tmp = (double)((char *)data)[i];
            break;
        case DT_UINT8:
            tmp = (double)((unsigned char *)data)[i];
            break;
        case DT_INT16:
            tmp = (double)((short *)data)[i];
            break;
        case DT_UINT16:
            tmp = (double)((unsigned short *)data)[i];
            break;
        case DT_INT32:
            tmp = (double)((int *)data)[i];
            break;
        case DT_UINT32:
            tmp = (double)((unsigned int *)data)[i];
            break;
        case DT_FLOAT32:
            tmp = (double)((float *)data)[i];
            break;
        case DT_FLOAT64:
            tmp = ((double *)data)[i];
            break;
        default:
            fprintf(stderr, "Data type %d not handled\n", datatype);
            break;
        }
        buffer[i] = tmp;
    }
}

/**
 * \brief Convert arbitrary datatype array to single-precision float buffer.
 *
 * Reads n elements from input data pointer and converts them to float values
 * in a pre-allocated buffer. Supports all standard image datatypes.
 *
 * \param data     (in)  void pointer to input array; interpretation based on datatype
 * \param buffer   (out) float[n]; pre-allocated target array
 * \param n        (in)  number of elements to convert
 * \param datatype (in)  data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, DT_FLOAT64, etc.)
 */
void convert_input_type_float(void *data, float *buffer, int n, int datatype)
{
    int i;
    float tmp;

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    for (i = 0; i < n; i++)
    {
        switch (datatype)
        {
        case DT_INT8:
            tmp = (float)((char *)data)[i];
            break;
        case DT_UINT8:
            tmp = (float)((unsigned char *)data)[i];
            break;
        case DT_INT16:
            tmp = (float)((short *)data)[i];
            break;
        case DT_UINT16:
            tmp = (float)((unsigned short *)data)[i];
            break;
        case DT_INT32:
            tmp = (float)((int *)data)[i];
            break;
        case DT_UINT32:
            tmp = (float)((unsigned int *)data)[i];
            break;
        case DT_FLOAT32:
            tmp = (float)((float *)data)[i];
            break;
        case DT_FLOAT64:
            tmp = (float)((double *)data)[i];
            break;
        default:
            fprintf(stderr, "Data type %d not handled\n", datatype);
            break;
        }
        buffer[i] = tmp;
    }
}

/**
 * \brief Convert double-precision buffer back to arbitrary output datatype.
 *
 * Reads n double values from buffer and converts them to the target datatype,
 * writing back to the output data pointer. Values are clipped to the valid range
 * for the target datatype.
 *
 * \param data     (out) void pointer to output array; interpretation based on datatype
 * \param buffer   (in)  double[n]; source array with converted values
 * \param n        (in)  number of elements to convert back
 * \param datatype (in)  target data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void convert_output_type(void *data, double *buffer, int n, int datatype)
{
    int i;

    for (i = 0; i < n; i++)
    {
        switch (datatype)
        {
        case DT_INT8:
            ((char *)data)[i] = (char)roundf(buffer[i]);
            break;
        case DT_UINT8:
            ((unsigned char *)data)[i] = (unsigned char)roundf(buffer[i]);
            break;
        case DT_INT16:
            ((short *)data)[i] = (short)roundf(buffer[i]);
            break;
        case DT_UINT16:
            ((unsigned short *)data)[i] = (unsigned short)roundf(buffer[i]);
            break;
        case DT_INT32:
            ((int *)data)[i] = (int)roundf(buffer[i]);
            break;
        case DT_UINT32:
            ((unsigned int *)data)[i] = (unsigned int)roundf(buffer[i]);
            break;
        case DT_FLOAT32:
            ((float *)data)[i] = (float)buffer[i];
            break;
        case DT_FLOAT64:
            ((double *)data)[i] = (double)buffer[i];
            break;
        default:
            fprintf(stderr, "Data type %d not handled\n", datatype);
            break;
        }
    }
}

/**
 * \brief Convert single-precision float buffer back to arbitrary output datatype.
 *
 * Reads n float values from buffer and converts them to the target datatype,
 * writing back to the output data pointer. Values are clipped to the valid range
 * for the target datatype.
 *
 * \param data     (out) void pointer to output array; interpretation based on datatype
 * \param buffer   (in)  float[n]; source array with converted values
 * \param n        (in)  number of elements to convert back
 * \param datatype (in)  target data type code (DT_UINT8, DT_UINT16, DT_FLOAT32, etc.)
 */
void convert_output_type_float(void *data, float *buffer, int n, int datatype)
{
    int i;

    for (i = 0; i < n; i++)
    {
        switch (datatype)
        {
        case DT_INT8:
            ((char *)data)[i] = (char)roundf(buffer[i]);
            break;
        case DT_UINT8:
            ((unsigned char *)data)[i] = (unsigned char)roundf(buffer[i]);
            break;
        case DT_INT16:
            ((short *)data)[i] = (short)roundf(buffer[i]);
            break;
        case DT_UINT16:
            ((unsigned short *)data)[i] = (unsigned short)roundf(buffer[i]);
            break;
        case DT_INT32:
            ((int *)data)[i] = (int)roundf(buffer[i]);
            break;
        case DT_UINT32:
            ((unsigned int *)data)[i] = (unsigned int)roundf(buffer[i]);
            break;
        case DT_FLOAT32:
            ((float *)data)[i] = (float)buffer[i];
            break;
        case DT_FLOAT64:
            ((double *)data)[i] = (double)buffer[i];
            break;
        default:
            fprintf(stderr, "Data type %d not handled\n", datatype);
            break;
        }
    }
}

/* Comparison functions for qsort */
static int compare_doubles(const void *a, const void *b)
{
    double diff = *(const double *)a - *(const double *)b;
    return (diff < 0) ? -1 : (diff > 0) ? 1 : 0;
}

/*
 * k-th smallest value of a[lo..hi] (inclusive), by Hoare-partition selection.
 *
 * On return a[k] holds that value, a[lo..k-1] are all <= it and a[k+1..hi]
 * all >= it.  An order statistic is a value, not a position, so this returns
 * exactly what sorting and indexing would; it only skips ordering the parts
 * nobody reads.  A median or a percentile used to pay a full qsort for that --
 * per voxel in the median filters, over the whole volume in get_prctile().
 * The data must not contain NaN.
 */
static double select_kth_double(double *a, int lo, int hi, int k)
{
    while (lo < hi)
    {
        const double pivot = a[lo + (hi - lo) / 2];
        int i = lo, j = hi;

        while (i <= j)
        {
            while (a[i] < pivot)
                i++;
            while (a[j] > pivot)
                j--;
            if (i <= j)
            {
                const double t = a[i];
                a[i] = a[j];
                a[j] = t;
                i++;
                j--;
            }
        }
        if (k <= j)
            hi = j;
        else if (k >= i)
            lo = i;
        else
            break; /* a[k] equals the pivot and is in place */
    }
    return a[k];
}

/**
 * \brief The k-th smallest of n values, without sorting them.
 *
 * Hoare selection, as select_kth_double().
 *
 * \param a (in/out) values, reordered: on return a[0..k-1] are not larger and
 *                  a[k+1..n-1] not smaller than a[k]; no NaN
 * \param n (in)     their number, at least 1
 * \param k (in)     rank, counted from 0
 * \return a[k]
 */
float select_kth_float(float *a, ptrdiff_t n, ptrdiff_t k)
{
    ptrdiff_t lo = 0, hi = n - 1;

    while (lo < hi)
    {
        const float pivot = a[lo + (hi - lo) / 2];
        ptrdiff_t i = lo, j = hi;

        while (i <= j)
        {
            while (a[i] < pivot)
                i++;
            while (a[j] > pivot)
                j--;
            if (i <= j)
            {
                const float t = a[i];
                a[i++] = a[j];
                a[j--] = t;
            }
        }
        if (k <= j)
            hi = j;
        else if (k >= i)
            lo = i;
        else
            break; /* a[k] equals the pivot and is in place */
    }
    return a[k];
}

/**
 * \brief Get median value from double array with optional zero exclusion.
 *
 * Computes the median value from an array of doubles by selecting the middle
 * element(s) of a copy, which gives the same value as sorting. Optionally
 * excludes zero values from the median calculation; NaN and infinite values
 * are always ignored. The input array is not modified.
 *
 * \param arr            (in)     double[n]; array to compute median from
 * \param n              (in)     array size
 * \param exclude_zeros  (in)     if non-zero, zero values are ignored in median calculation
 * \return               The median value (or median of non-zero values if exclude_zeros=1);
 *                       NaN if no finite value is left
 */
double get_median_double(double *arr, int n, int exclude_zeros)
{
    int i, k, filtered_count = 0;
    double median;
    double small[128];

    if (n <= 0)
        return NAN; // Handle empty array

    // Copy of the data: on the stack for the small neighbourhoods of the
    // median filters, which call this once per voxel -- a malloc/free pair
    // there cost more than the median itself
    double *copy = (n <= 128) ? small : malloc(n * sizeof(double));
    if (copy == NULL)
    {
        fprintf(stderr, "Memory allocation failed");
        exit(EXIT_FAILURE);
    }

    // Copy data while optionally excluding zeros
    for (i = 0; i < n; i++)
    {
        if ((exclude_zeros && arr[i] == 0.0) || isnan(arr[i]) || !isfinite(arr[i]))
            continue;
        copy[filtered_count++] = arr[i];
    }

    // Nothing left after filtering: NaN, not the end of the process (this
    // runs once per voxel in the local median, so it stays silent)
    if (filtered_count == 0)
    {
        if (copy != small)
            free(copy);
        return NAN;
    }

    // Select the middle element instead of sorting everything
    k = filtered_count / 2;
    median = select_kth_double(copy, 0, filtered_count - 1, k);

    if (filtered_count % 2 == 0)
    {
        // Even number of elements: average of the two middle elements.  The
        // selection left copy[0..k-1] <= copy[k], so the lower one is their
        // maximum.
        double lower = copy[0];
        for (i = 1; i < k; i++)
            if (copy[i] > lower)
                lower = copy[i];
        median = (lower + median) / 2.0;
    }

    if (copy != small)
        free(copy);
    return median;
}

/**
 * \brief Get sum of elements in double array with optional zero exclusion.
 *
 * Computes the sum of array elements. Optionally excludes zero values.
 *
 * \param arr            (in)  double[n]; array to sum
 * \param n              (in)  array size
 * \param exclude_zeros  (in)  if non-zero, zero values are excluded from sum
 * \return               The sum (or sum of non-zero values if exclude_zeros=1)
 */
double get_sum_double(double *arr, int n, int exclude_zeros)
{
    int i;
    double sum = 0.0;

    if (n <= 0)
        return NAN; // Handle empty array

    for (i = 0; i < n; i++)
    {
        if ((exclude_zeros && arr[i] == 0.0) || isnan(arr[i]) || !isfinite(arr[i]))
            continue;
        sum += arr[i];
    }

    return sum;
}

/**
 * \brief Get mean value from double array with optional zero exclusion.
 *
 * Computes the arithmetic mean of array elements. Optionally excludes zero values.
 *
 * \param arr            (in)  double[n]; array to compute mean from
 * \param n              (in)  array size
 * \param exclude_zeros  (in)  if non-zero, zero values are excluded from mean calculation
 * \return               The mean value (or mean of non-zero values if exclude_zeros=1)
 */
double get_mean_double(double *arr, int n, int exclude_zeros)
{
    int i, n0 = 0;
    double sum = 0.0;

    if (n <= 0)
        return NAN; // Handle empty array

    for (i = 0; i < n; i++)
    {

        if ((exclude_zeros && arr[i] == 0.0) || isnan(arr[i]) || !isfinite(arr[i]))
            continue; // Skip zero values if exclusion is enabled

        sum += arr[i];
        n0++;
    }

    if (n0 == 0)
        return NAN; // Prevent division by zero

    return sum / (double)n0;
}

/**
 * \brief Get standard deviation from double array with optional zero exclusion.
 *
 * Computes the standard deviation using the formula: sqrt(mean(x^2) - mean(x)^2).
 * Optionally excludes zero values from computation.
 *
 * \param arr            (in)  double[n]; array to compute std dev from
 * \param n              (in)  array size
 * \param exclude_zeros  (in)  if non-zero, zero values are excluded from calculation
 * \return               The standard deviation (or std dev of non-zero values)
 */
double get_std_double(double *arr, int n, int exclude_zeros)
{
    int i, n0 = 0;
    double mean, variance = 0.0;

    if (n <= 0)
        return NAN; // Handle empty array

    mean = get_mean_double(arr, n, exclude_zeros);

    if (isnan(mean))
        return NAN; // No valid elements

    /* Calculate variance */
    for (i = 0; i < n; i++)
    {
        if ((exclude_zeros && arr[i] == 0.0) || isnan(arr[i]) || !isfinite(arr[i]))
            continue; // Skip zero values if exclusion is enabled

        variance += pow(arr[i] - mean, 2);
        n0++;
    }

    if (n0 <= 1)
        return NAN; // Prevent division by zero and invalid sqrt()

    variance /= (double)(n0 - 1);

    /* Calculate standard deviation */
    return sqrt(variance);
}

/**
 * \brief Get minimum value from double array with optional zero exclusion.
 *
 * Finds the minimum element in the array. Optionally excludes zero values.
 *
 * \param arr            (in)  double[n]; array to search
 * \param n              (in)  array size
 * \param exclude_zeros  (in)  if non-zero, zero values are ignored (use DBL_MAX as minimum)
 * \return               The minimum value (or minimum of non-zero values if exclude_zeros=1)
 */
double get_min_double(double *arr, int n, int exclude_zeros)
{
    int i;
    double result = DBL_MAX;

    if (n <= 0)
        return NAN; // Handle empty array

    for (i = 0; i < n; i++)
    {
        if ((exclude_zeros && arr[i] == 0.0) || isnan(arr[i]) || !isfinite(arr[i]))
            continue; // Skip zero values if exclusion is enabled

        if (arr[i] < result)
            result = arr[i];
    }

    return result;
}

/**
 * \brief Get maximum value from double array with optional zero exclusion.
 *
 * Finds the maximum element in the array. Optionally excludes zero values.
 *
 * \param arr            (in)  double[n]; array to search
 * \param n              (in)  array size
 * \param exclude_zeros  (in)  if non-zero, zero values are ignored
 * \return               The maximum value (or maximum of non-zero values if exclude_zeros=1)
 */
double get_max_double(double *arr, int n, int exclude_zeros)
{
    int i;
    double result = -DBL_MAX;

    if (n <= 0)
        return NAN; // Handle empty array

    for (i = 0; i < n; i++)
    {
        if ((exclude_zeros && arr[i] == 0.0) || isnan(arr[i]) || !isfinite(arr[i]))
            continue; // Skip zero values if exclusion is enabled

        if (arr[i] > result)
            result = arr[i];
    }

    return result;
}

/**
 * get_masked_mean_array_float - Calculates the mean of an array with an optional mask.
 *
 * This function computes the mean value of elements in a floating point array, optionally
 * considering only those elements that are flagged by a mask array. The mask allows for
 * selective inclusion of elements in the mean calculation, which can be useful in
 * situations where only specific parts of data (like certain regions in an image) are of
 * interest.
 *
 * arr: Pointer to the float array whose mean is to be calculated.
 *       The array should contain 'size' elements.
 *
 * n: Integer representing the number of elements in the 'arr' array.
 *
 * mask: Pointer to an unsigned char array that serves as the mask. If the mask is not
 *        NULL, only elements of 'arr' at positions where 'mask' has a non-zero value are
 *        included in the mean calculation. If 'mask' is NULL, all elements of 'arr' are
 *        considered.
 *
 * The function iterates through the 'arr' array, summing up elements that are not NaN
 * and are flagged by the 'mask' array (if provided). It then calculates and returns the
 * mean of these elements. This is particularly useful in data processing tasks where
 * certain elements need to be excluded from calculations based on some criteria.
 *
 * Return: The function returns the mean of the selected elements as a double. If no
 *         elements are selected (e.g., due to all being NaN or masked out), the behavior
 *         is not defined (potential division by zero).
 */
static double get_masked_mean_array_double(double *arr, int n, unsigned char *mask)
{
    double sum = 0.0;
    int i, count = 0;

    if (n <= 0)
        return NAN; // Handle empty array

    /* Calculate mean */
    for (i = 0; i < n; i++)
    {
        if (!isnan(arr[i]) && isfinite(arr[i]) && ((mask && mask[i] > 0) || !mask))
        {
            sum += arr[i];
            count++;
        }
    }
    return sum / (double)count;
}

/**
 * get_masked_std_array_float - Calculates the standard deviation of an array with an optional mask.
 *
 * This function computes the standard deviation of elements in a floating point array,
 * optionally considering only those elements that are flagged by a mask array. The mask
 * allows for selective inclusion of elements in the standard deviation calculation, which
 * can be useful in situations where variability of specific parts of data (like certain
 * regions in an image or dataset) is of interest.
 *
 * arr: Pointer to the float array whose standard deviation is to be calculated.
 *       The array should contain 'size' elements.
 *
 * n: Integer representing the number of elements in the 'arr' array.
 *
 * mask: Pointer to an unsigned char array that serves as the mask. If the mask is not
 *        NULL, only elements of 'arr' at positions where 'mask' has a non-zero value are
 *        included in the standard deviation calculation. If 'mask' is NULL, all elements
 *        of 'arr' are considered.
 *
 * The function first calculates the mean of the selected elements in the array. It then
 * iterates through the array a second time to compute the variance of the selected
 * elements. Finally, the standard deviation is calculated as the square root of the
 * variance. This method is useful in statistical analysis and data processing tasks
 * where understanding the dispersion or variability of data is important.
 *
 * Return: The function returns the standard deviation of the selected elements as a double.
 *         If no elements are selected (e.g., due to all being NaN or masked out), the
 *         behavior is not defined (potential division by zero).
 */
double get_masked_std_array_double(double *arr, int n, unsigned char *mask)
{
    double mean = 0.0, variance = 0.0;
    int i, count = 0;

    if (n <= 0)
        return NAN; // Handle empty array

    /* Calculate mean */
    for (i = 0; i < n; i++)
    {
        if (!isnan(arr[i]) && isfinite(arr[i]) && ((mask && mask[i] > 0) || !mask))
        {
            mean += arr[i];
            count++;
        }
    }
    mean = mean / (double)count;

    if (count <= 1)
        return NAN; // Prevent division by zero

    /* Calculate variance */
    for (i = 0; i < n; i++)
        if (!isnan(arr[i]) && isfinite(arr[i]) && ((mask && mask[i] > 0) || !mask))
            variance += pow(arr[i] - mean, 2);
    variance /= (double)(count - 1);

    /* Calculate standard deviation */
    return sqrt(variance);
}

/**
 * \brief Calculate percentile-based thresholds.
 *
 * This function computes two thresholds for the given data based on the
 * specified percentiles. It can optionally exclude zeros from the calculation.
 * The result is the value a sorted copy would hold at round((n - 1) * P / 100),
 * found by selection rather than a full sort; NaN is ignored and the input is
 * left unchanged. Exits if no value remains after excluding zeros.
 *
 * \param data          (in)  array of n values
 * \param n             (in)  number of values
 * \param threshold     (out) the two thresholds, in the order of prctile; NaN
 *                           if no finite value is left
 * \param prctile       (in)  the two percentiles, in 0..100
 * \param exclude_zeros (in)  if non-zero, zeros are ignored
 */
void get_prctile_double(double *data, int n, double threshold[2],
                        double prctile[2], int exclude_zeros)
{
    int i, filtered_count = 0;

    // Create a copy of the data for the selection
    double *copy = malloc(n * sizeof(double));
    if (copy == NULL)
    {
        perror("Failed to allocate memory");
        exit(EXIT_FAILURE);
    }

    // Copy data, optionally excluding zeros.  NaN has no place in an order and
    // is skipped: qsort() left it wherever its comparisons happened to put it.
    for (i = 0; i < n; i++)
    {
        if (isnan(data[i]))
            continue;
        if (!exclude_zeros || data[i] != 0.0)
        {
            copy[filtered_count++] = data[i];
        }
    }

    // Nothing left after filtering: NaN thresholds, which compare false with
    // every value, instead of ending the process
    if (filtered_count == 0)
    {
        threshold[0] = threshold[1] = NAN;
        free(copy);
        return;
    }

    // Calculate indices using the formula: index = round((n - 1) * (P/100))
    int lower_index = (int)round((filtered_count - 1) * prctile[0] / 100.0);
    int upper_index = (int)round((filtered_count - 1) * prctile[1] / 100.0);

    // Two order statistics are all that is read, so select them instead of
    // sorting the whole copy: the larger index over everything, then the
    // smaller one inside copy[0..k_hi-1], which the first selection has
    // already filled with exactly the k_hi smallest values.
    int k_hi = (lower_index > upper_index) ? lower_index : upper_index;
    int k_lo = (lower_index > upper_index) ? upper_index : lower_index;
    double v_hi = select_kth_double(copy, 0, filtered_count - 1, k_hi);
    double v_lo = (k_lo < k_hi) ? select_kth_double(copy, 0, k_hi - 1, k_lo) : v_hi;

    threshold[0] = (lower_index == k_lo) ? v_lo : v_hi;
    threshold[1] = (upper_index == k_hi) ? v_hi : v_lo;

    free(copy);
}

/**
 * \brief Subtract mean from an array of doubles.
 *
 * This function iterates through an array of doubles to obtain a mean of 0.
 *
 * \param arr Array of doubles.
 * \param n Number of elements in the array.
 *
 * The array is overwritten by the mean-corrected values.
 */
void normalize_double(double *arr, int n)
{
    int i;

    double mn = get_mean_double(arr, n, 0);

    for (i = 0; i < n; i++)
        arr[i] -= mn;
}

/**
 * \brief Clip an array of doubles to specified bounds.
 *
 * This function iterates through an array of doubles and restricts each element
 * to the range specified by the limits array. Values lower than the lower limit
 * are set to the lower limit, and values higher than the upper limit are set to
 * the upper limit.
 *
 * \param arr Array of doubles.
 * \param n Number of elements in the array.
 * \param limit Array of two doubles specifying the lower and upper bounds (limit[0] = lower, limit[1] = upper).
 *
 * The array is overwritten with the clipped values.
 */
static void clip_double(double *arr, int n, double limit[2])
{
    int i;
    for (i = 0; i < n; i++)
    {
        if (arr[i] < limit[0])
            arr[i] = limit[0];
        if (arr[i] > limit[1])
            arr[i] = limit[1];
    }
}

/**
 * \brief calculate Pearson correlation coefficient from two array
 *                       of doubles.
 *
 * This function iterates through two array of doubles to obtain Pearson correlation
 * coefficient.
 *
 * \param x Array of doubles.
 * \param y Array of doubles with same size as x.
 * \param n Number of elements in the array.
 * \param exclude_zeros If non-zero, pairs with a zero in x or y are ignored.
 *
 * \return Pearson correlation coefficient.
 */
static double get_corrcoef_double(const double *x, const double *y, int n, int exclude_zeros)
{
    double sum_x = 0, sum_y = 0, sum_xy = 0;
    double sum_x2 = 0, sum_y2 = 0;
    int i, n_used = 0;

    for (i = 0; i < n; ++i)
    {
        if ((exclude_zeros && ((x[i] == 0.0) || (y[i] == 0.0))))
            continue;
        sum_x += x[i];
        sum_y += y[i];
        sum_xy += x[i] * y[i];
        sum_x2 += x[i] * x[i];
        sum_y2 += y[i] * y[i];
        n_used++;
    }

    double numerator = n_used * sum_xy - sum_x * sum_y;
    double denominator = sqrt((n_used * sum_x2 - sum_x * sum_x) * (n_used * sum_y2 - sum_y * sum_y));

    // Avoid division by zero; correlation is undefined
    if (denominator == 0)
        return 0.0;

    return numerator / denominator;
}

/*
 * Generic functions
 *
 * These function additionally provide conversion between different data types
 * and call the respective function for data type 'double'.
 *
 */

/**
 * \brief Get median from arbitrary datatype array.
 *
 * Wrapper for get_median_double() that converts input to double, computes median,
 * and returns the result. Supports all standard image datatypes.
 *
 * \param data            (in)  void pointer to input array
 * \param n               (in)  array size
 * \param exclude_zeros   (in)  if non-zero, zeros are excluded from median
 * \param datatype        (in)  data type code (DT_UINT8, DT_FLOAT32, etc.)
 * \return                The median value
 */
double get_median(void *data, int n, int exclude_zeros, int datatype)
{
    double *buffer, result;

    buffer = (double *)malloc(sizeof(double) * n);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, n, datatype);
    result = get_median_double(buffer, n, exclude_zeros);

    free(buffer);
    return (result);
}

/**
 * \brief Get mean from arbitrary datatype array.
 *
 * Wrapper for get_mean_double() that converts input to double, computes mean,
 * and returns the result. Supports all standard image datatypes.
 *
 * \param data            (in)  void pointer to input array
 * \param n               (in)  array size
 * \param exclude_zeros   (in)  if non-zero, zeros are excluded from mean
 * \param datatype        (in)  data type code (DT_UINT8, DT_FLOAT32, etc.)
 * \return                The mean value
 */
double get_mean(void *data, int n, int exclude_zeros, int datatype)
{
    double *buffer, result;

    buffer = (double *)malloc(sizeof(double) * n);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, n, datatype);
    result = get_mean_double(buffer, n, exclude_zeros);

    free(buffer);
    return (result);
}

/**
 * \brief Get sum from arbitrary datatype array.
 *
 * Wrapper for get_sum_double() that converts input to double, computes sum,
 * and returns the result. Supports all standard image datatypes.
 *
 * \param data            (in)  void pointer to input array
 * \param n               (in)  array size
 * \param exclude_zeros   (in)  if non-zero, zeros are excluded from sum
 * \param datatype        (in)  data type code (DT_UINT8, DT_FLOAT32, etc.)
 * \return                The sum value
 */
double get_sum(void *data, int n, int exclude_zeros, int datatype)
{
    double *buffer, result;

    buffer = (double *)malloc(sizeof(double) * n);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, n, datatype);
    result = get_sum_double(buffer, n, exclude_zeros);

    free(buffer);
    return (result);
}

/**
 * \brief Get minimum from arbitrary datatype array.
 *
 * Wrapper for get_min_double() that converts input to double and finds minimum.
 * Supports all standard image datatypes.
 *
 * \param data            (in)  void pointer to input array
 * \param n               (in)  array size
 * \param exclude_zeros   (in)  if non-zero, zeros are excluded (use DBL_MAX as min)
 * \param datatype        (in)  data type code (DT_UINT8, DT_FLOAT32, etc.)
 * \return                The minimum value
 */
double get_min(void *data, int n, int exclude_zeros, int datatype)
{
    double *buffer, result;

    buffer = (double *)malloc(sizeof(double) * n);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, n, datatype);
    result = get_min_double(buffer, n, exclude_zeros);

    free(buffer);
    return (result);
}

/**
 * \brief Get maximum from arbitrary datatype array.
 *
 * Wrapper for get_max_double() that converts input to double and finds maximum.
 * Supports all standard image datatypes.
 *
 * \param data            (in)  void pointer to input array
 * \param n               (in)  array size
 * \param exclude_zeros   (in)  if non-zero, zeros are excluded
 * \param datatype        (in)  data type code (DT_UINT8, DT_FLOAT32, etc.)
 * \return                The maximum value
 */
double get_max(void *data, int n, int exclude_zeros, int datatype)
{
    double *buffer, result;

    buffer = (double *)malloc(sizeof(double) * n);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, n, datatype);
    result = get_max_double(buffer, n, exclude_zeros);

    free(buffer);
    return (result);
}

/**
 * \brief Get standard deviation from arbitrary datatype array.
 *
 * Wrapper for get_std_double() that converts input to double and computes std dev.
 * Supports all standard image datatypes.
 *
 * \param data            (in)  void pointer to input array
 * \param n               (in)  array size
 * \param exclude_zeros   (in)  if non-zero, zeros are excluded from calculation
 * \param datatype        (in)  data type code (DT_UINT8, DT_FLOAT32, etc.)
 * \return                The standard deviation
 */
double get_std(void *data, int n, int exclude_zeros, int datatype)
{
    double *buffer, result;

    buffer = (double *)malloc(sizeof(double) * n);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, n, datatype);
    result = get_std_double(buffer, n, exclude_zeros);

    free(buffer);
    return (result);
}

/**
 * \brief Mean of an array of any NIfTI datatype, optionally within a mask.
 *
 * NaN and infinite values are ignored.
 *
 * \param data     (in)  array of n values of type datatype
 * \param n        (in)  number of values
 * \param mask     (in)  n mask values; only entries > 0 count (NULL: all)
 * \param datatype (in)  NIfTI datatype code of data (DT_FLOAT32, ...)
 * \return mean of the included values, NaN if there are none
 */
double get_masked_mean_array(void *data, int n, unsigned char *mask, int datatype)
{
    double *buffer, result;

    buffer = (double *)malloc(sizeof(double) * n);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, n, datatype);
    result = get_masked_mean_array_double(buffer, n, mask);

    free(buffer);
    return (result);
}

/**
 * \brief Standard deviation of an array of any NIfTI datatype, optionally
 *        within a mask.
 *
 * NaN and infinite values are ignored.
 *
 * \param data     (in)  array of n values of type datatype
 * \param n        (in)  number of values
 * \param mask     (in)  n mask values; only entries > 0 count (NULL: all)
 * \param datatype (in)  NIfTI datatype code of data (DT_FLOAT32, ...)
 * \return sample standard deviation of the included values
 */
double get_masked_std_array(void *data, int n, unsigned char *mask, int datatype)
{
    double *buffer, result;

    buffer = (double *)malloc(sizeof(double) * n);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, n, datatype);
    result = get_masked_std_array_double(buffer, n, mask);

    free(buffer);
    return (result);
}
/**
 * \brief Clip an array of any NIfTI datatype to [lower_limit, upper_limit].
 *
 * \param data        (in/out) array of n values of type datatype, clipped in-place
 * \param n           (in)     number of values
 * \param lower_limit (in)     values below are set to it
 * \param upper_limit (in)     values above are set to it
 * \param datatype    (in)     NIfTI datatype code of data (DT_FLOAT32, ...)
 */
void clip_data(void *data, int n, double lower_limit, double upper_limit, int datatype)
{
    double *buffer;
    double limit[2] = {lower_limit, upper_limit};

    buffer = (double *)malloc(sizeof(double) * n);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, n, datatype);
    clip_double(buffer, n, limit);
    convert_output_type(data, buffer, n, datatype);

    free(buffer);
}
/**
 * \brief Percentile thresholds of an array of any NIfTI datatype.
 *
 * Converts the data to double and calls get_prctile_double().
 *
 * \param data          (in)  array of n values of type datatype
 * \param n             (in)  number of values
 * \param threshold     (out) the two thresholds, in the order of prctile; NaN
 *                           if no finite value is left
 * \param prctile       (in)  the two percentiles, in 0..100
 * \param exclude_zeros (in)  if non-zero, zeros are ignored
 * \param datatype      (in)  NIfTI datatype code of data (DT_FLOAT32, ...)
 */
void get_prctile(void *data, int n, double threshold[2], double prctile[2], int exclude_zeros, int datatype)
{
    double *buffer;

    buffer = (double *)malloc(sizeof(double) * n);

    /* check success of memory allocation */
    if (!buffer)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(data, buffer, n, datatype);
    get_prctile_double(buffer, n, threshold, prctile, exclude_zeros);

    free(buffer);
}
/**
 * \brief Pearson correlation coefficient of two arrays of any NIfTI datatype.
 *
 * \param x             (in)  array of n values of type datatype
 * \param y             (in)  array of n values of type datatype
 * \param n             (in)  number of values
 * \param exclude_zeros (in)  if non-zero, pairs with a zero in x or y are ignored
 * \param datatype      (in)  NIfTI datatype code of x and y (DT_FLOAT32, ...)
 * \return correlation coefficient
 */
double get_corrcoef(void *x, void *y, int n, int exclude_zeros, int datatype)
{
    double *buffer_x, *buffer_y;

    buffer_x = (double *)malloc(sizeof(double) * n);
    buffer_y = (double *)malloc(sizeof(double) * n);

    /* check success of memory allocation */
    if (!buffer_x | !buffer_y)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    convert_input_type(x, buffer_x, n, datatype);
    convert_input_type(y, buffer_y, n, datatype);
    double result = get_corrcoef_double(buffer_x, buffer_y, n, exclude_zeros);

    free(buffer_x);
    free(buffer_y);

    return (result);
}
