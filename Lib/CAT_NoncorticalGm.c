/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Grey matter of a label map that is a partial volume of white matter and CSF.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_NiftiLib.h"
#include "CAT_NoncorticalGm.h"
#include "CAT_Vol.h"

#define GM_LOW 1.25f      /* the label of grey matter: above this */
#define GM_HIGH 2.75f     /* and below this; above it is white matter */
#define CSF_LOW 0.05f     /* CSF: above this and below GM_LOW */
#define CUBE_RADIUS 2.0   /* mm around a voxel its tissue is looked at in */
#define MAX_RADIUS 19     /* voxels: the count of a cube fits an unsigned short */
#define MIN_FRACTION 0.12 /* of white matter and of CSF in the cube */
#define MAX_GM 0.55       /* fraction of grey matter in the cube */
#define MARGIN 1.5        /* mm around the region */
#define MIN_VOLUME 20.0   /* mm^3 of a group of voxels */

/**
 * \brief Where grey matter can only be a partial volume, from the
 *        Neuromorphometrics atlas.
 *
 * See the header.
 *
 * \param atlas  (in)  labels on the grid of the image
 * \param n      (in)  number of voxels
 * \param region (out) 1 in these structures, 0 elsewhere
 */
void CAT_NoncorticalGmRegion(const unsigned short *atlas, size_t n, unsigned char *region)
{
    size_t i;

    for (i = 0; i < n; i++)
    {
        switch (atlas[i])
        {
        case 4:           /* third ventricle */
        case 11:          /* fourth ventricle */
        case 35:          /* brainstem */
        case 44: case 45: /* cerebral white matter */
        case 49: case 50: /* inferior horn of the lateral ventricles */
        case 51: case 52: /* lateral ventricles */
        case 61: case 62: /* ventral diencephalon */
            region[i] = 1;
            break;
        default:
            region[i] = 0;
        }
    }
}

/* Position i on an axis of n voxels, continued by its mirror image beyond both
   ends (the end voxel twice). */
static int
mirrored(int i, int n)
{
    while (i < 0 || i >= n)
        i = (i < 0) ? -1 - i : 2 * n - 1 - i;
    return i;
}

/* The number of voxels with low < label < high in the cube of radius r around
   each voxel: a running sum along one axis after the other, of whole rows and
   slices at a time.  work holds as many values as count, and sum a slice. */
static void
count_in_cube(const float *label, float low, float high, const int dims[3], int r,
              unsigned short *count, unsigned short *work, unsigned short *sum)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    const unsigned short *in = work;
    unsigned short *out = count;
    size_t step = 1, start, i;
    int a, x;

    for (i = 0; i < n; i++)
        work[i] = label[i] > low && label[i] < high;
    for (a = 0; a < 3; a++)
    {
        const int len = dims[a];

        for (start = 0; start < n; start += step * (size_t)len)
        {
            memset(sum, 0, sizeof(unsigned short) * step);
            for (x = -r; x <= r; x++)
            {
                const unsigned short *row = in + start + step * (size_t)mirrored(x, len);

                for (i = 0; i < step; i++)
                    sum[i] = (unsigned short)(sum[i] + row[i]);
            }
            for (x = 0; x < len; x++)
            {
                const unsigned short *enters = in + start + step * (size_t)mirrored(x + r + 1, len);
                const unsigned short *leaves = in + start + step * (size_t)mirrored(x - r, len);

                memcpy(out + start + step * (size_t)x, sum, sizeof(unsigned short) * step);
                for (i = 0; i < step; i++)
                    sum[i] = (unsigned short)(sum[i] + enters[i] - leaves[i]);
            }
        }
        step *= (size_t)len;
        in = out; /* three axes: the last result is in count */
        out = (out == count) ? work : count;
    }
}

/**
 * \brief Find grey matter that is a partial volume of white matter and CSF.
 *
 * See the header.
 *
 * \param label     (in)  label map, 0 background, 1 CSF, 2 GM, 3 WM
 * \param region    (in)  not 0 where grey matter can only be a partial volume
 * \param dims      (in)  {nx, ny, nz}
 * \param voxelsize (in)  voxel size in mm
 * \param mask      (out) 1 in the voxels found, 0 elsewhere
 * \param ml        (out) optional (NULL): their volume in ml
 * \return 0 on success; 1 for invalid arguments; 2 if memory ran out
 */
int CAT_NoncorticalGm(const float *label, const unsigned char *region, const int dims[3],
                      const double voxelsize[3], unsigned char *mask, double *ml)
{
    unsigned short *count, *work, *sum;
    double cube, voxvol, smallest;
    size_t n, i, found = 0;
    int d[3], k, r, longest = 1, t;

    if (!label || !region || !dims || !voxelsize || !mask)
        return 1;
    for (k = 0; k < 3; k++)
    {
        if (dims[k] < 1 || !isfinite(voxelsize[k]) || !(voxelsize[k] > 0.0))
            return 1;
        d[k] = dims[k];
        longest = (dims[k] > longest) ? dims[k] : longest;
    }
    if ((double)dims[0] * dims[1] * dims[2] > INT_MAX)
        return 1;
    n = (size_t)dims[0] * dims[1] * dims[2];
    voxvol = voxelsize[0] * voxelsize[1] * voxelsize[2];
    smallest = fmin(voxelsize[0], fmin(voxelsize[1], voxelsize[2]));
    count = (unsigned short *)malloc(sizeof(unsigned short) * n);
    work = (unsigned short *)malloc(sizeof(unsigned short) * n);
    sum = (unsigned short *)malloc(sizeof(unsigned short) * (size_t)dims[0] * dims[1]);
    if (!count || !work || !sum)
    {
        free(count);
        free(work);
        free(sum);
        return 2;
    }

    r = (int)fmin(longest, fmax(1.0, rint(MARGIN / smallest)));
    morph_box(region, mask, d, r, MORPH_BOX_DILATE);
    for (i = 0; i < n; i++)
        mask[i] = mask[i] && label[i] > GM_LOW && label[i] < GM_HIGH;

    r = (int)fmin(MAX_RADIUS, fmax(1.0, rint(CUBE_RADIUS / smallest)));
    cube = pow(2.0 * r + 1.0, 3.0);
    for (t = 0; t < 3; t++)
    {
        const float low[3] = {CSF_LOW, GM_LOW, GM_HIGH}, high[3] = {GM_LOW, GM_HIGH, INFINITY};

        count_in_cube(label, low[t], high[t], dims, r, count, work, sum);
        for (i = 0; i < n; i++)
            mask[i] = mask[i] &&
                      ((t == 1) ? count[i] < MAX_GM * cube : count[i] > MIN_FRACTION * cube);
    }
    free(count);
    free(work);
    free(sum);

    for (i = 0; i < n; i++)
        found += mask[i];
    if (found)
    {
        keep_largest_cluster(mask, 0.5, d, DT_UINT8, -(int)ceil(fmin(MIN_VOLUME / voxvol, 1e8)), 1,
                             26);
        for (i = 0, found = 0; i < n; i++)
            found += (mask[i] = mask[i] != 0);
    }
    if (ml)
        *ml = (double)found * voxvol / 1000.0;
    return 0;
}
