/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * White matter hyperintensities in a T1-weighted image, where they are dark.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <limits.h>
#include <math.h>
#include <stdlib.h>

#include "CAT_Lesions.h"
#include "CAT_Math.h"
#include "CAT_NiftiLib.h"
#include "CAT_Vol.h"

/* The logit of a lesion; see the header */
#define W_CONST (-4.055f)
#define W_SIGNAL 24.119f
#define W_ATLAS 0.863f
#define ATLAS_EPS 0.01f

#define LEVEL_FWHM 11.774 /* mm: SD of 5 mm of the local level */
#define LEVEL_GRID 1.0    /* mm: voxel size it is computed at */
#define LEVEL_MAX 0.2f    /* and the largest signal that is part of it */
#define MIN_PROB 0.1f
#define MIN_VOLUME 30.0   /* mm^3 of a lesion */

/**
 * \brief Where white matter hyperintensities do not occur, from the
 *        Neuromorphometrics atlas: the deep grey nuclei.
 *
 * \param atlas   (in)  labels on the grid of the image
 * \param n       (in)  number of voxels
 * \param exclude (out) 1 in these structures, 0 elsewhere
 */
void CAT_LesionsExclude(const unsigned short *atlas, size_t n, unsigned char *exclude)
{
    size_t i;

    for (i = 0; i < n; i++)
    {
        switch (atlas[i])
        {
        case 23: case 30: /* accumbens */
        case 36: case 37: /* caudate */
        case 55: case 56: /* pallidum */
        case 57: case 58: /* putamen */
        case 59: case 60: /* thalamus */
        case 61: case 62: /* ventral diencephalon */
        case 75: case 76: /* basal forebrain */
            exclude[i] = 1;
            break;
        default:
            exclude[i] = 0;
        }
    }
}

/* White matter, its holes closed, that keeps a distance from its edge and from
   grey matter.  work holds as many voxels. */
static void
deep_white_matter(const float *label, int d[3], unsigned char *deep, unsigned char *work)
{
    const size_t n = (size_t)d[0] * d[1] * d[2];
    size_t i;

    for (i = 0; i < n; i++)
    {
        deep[i] = label[i] >= 2.5f;
        work[i] = label[i] >= 1.5f && label[i] < 2.5f;
    }
    morph_box(deep, deep, d, 3, MORPH_BOX_CLOSE);
    morph_box(deep, deep, d, 4, MORPH_BOX_ERODE);
    morph_box(work, work, d, 2, MORPH_BOX_DILATE);
    for (i = 0; i < n; i++)
        deep[i] = deep[i] && !work[i];
}

/* What the label says minus what the image shows at voxel i, which is none of
   the outermost ones: the median of the voxel and its neighbours. */
static float
discrepancy(const float *src, const float *label, const int d[3], size_t i)
{
    double v[27];
    int x, y, z, n = 0;

    for (z = -1; z <= 1; z++)
        for (y = -1; y <= 1; y++)
            for (x = -1; x <= 1; x++)
            {
                const size_t j = i + ((ptrdiff_t)z * d[1] + y) * d[0] + x;

                v[n++] = fminf(label[j], 3.0f) - 3.0f * src[j];
            }
    return (float)fmin(fmax(get_median_double(v, n, 0), -1.0), 1.0);
}

/**
 * \brief Find white matter hyperintensities: white matter by its label that
 *        is darker than the white matter around it.
 *
 * See the header.
 *
 * \param src       (in)  normalised image with one scale for the whole brain
 *                        (CSF 1/3, GM 2/3, WM 1)
 * \param label     (in)  label map, 0 background, 1 CSF, 2 GM, 3 WM
 * \param atlas     (in)  how often there is a lesion at a place, any scale
 * \param exclude   (in)  optional (NULL): not 0 where there are none
 * \param dims      (in)  {nx, ny, nz}
 * \param voxelsize (in)  voxel size in mm
 * \param prob      (out) probability of a lesion inside the lesions found, 0
 *                        elsewhere
 * \param signal    (out) optional (NULL): the signal; NAN where lesions are
 *                        not looked for
 * \param ml        (out) optional (NULL): volume of the lesions in ml
 * \return 0 on success; 1 for invalid arguments; 2 if memory ran out
 */
int CAT_Lesions(const float *src, const float *label, const float *atlas,
                const unsigned char *exclude, const int dims[3], const double voxelsize[3],
                float *prob, float *signal, double *ml)
{
    unsigned char *deep, *work;
    float *level, *weight, atlas_max = 0.0f;
    double vox[3], fwhm[3] = {LEVEL_FWHM, LEVEL_FWHM, LEVEL_FWHM}, voxvol;
    size_t n, i, found = 0;
    int d[3], k;

    if (!src || !label || !atlas || !dims || !voxelsize || !prob)
        return 1;
    for (k = 0; k < 3; k++)
    {
        if (dims[k] < 1 || dims[k] > 65535 || !isfinite(voxelsize[k]) || !(voxelsize[k] > 0.0))
            return 1;
        d[k] = dims[k];
        vox[k] = voxelsize[k];
    }
    if ((double)d[0] * d[1] * d[2] > INT_MAX)
        return 1;
    n = (size_t)d[0] * d[1] * d[2];
    voxvol = vox[0] * vox[1] * vox[2];
    deep = (unsigned char *)malloc(n);
    work = (unsigned char *)malloc(n);
    level = (float *)malloc(sizeof(float) * n);
    weight = (float *)malloc(sizeof(float) * n);
    if (!deep || !work || !level || !weight)
    {
        free(deep);
        free(work);
        free(level);
        free(weight);
        return 2;
    }

    deep_white_matter(label, d, deep, work);
    for (i = 0; i < n; i++)
    {
        prob[i] = deep[i] ? discrepancy(src, label, d, i) : 0.0f; /* up to the last loop */
        weight[i] = deep[i] && prob[i] < LEVEL_MAX;
        level[i] = weight[i] > 0.0f ? prob[i] : 0.0f;
        atlas_max = fmaxf(atlas_max, atlas[i]);
    }
    smooth_subsample3(level, d, vox, fwhm, 0, LEVEL_GRID, DT_FLOAT32);
    smooth_subsample3(weight, d, vox, fwhm, 0, LEVEL_GRID, DT_FLOAT32);
    for (i = 0; i < n; i++)
    {
        const float s = prob[i] - level[i] / fmaxf(weight[i], 1e-6f);

        if (signal)
            signal[i] = deep[i] ? s : NAN;
        prob[i] = 0.0f;
        if (deep[i] && !(exclude && exclude[i]) && atlas_max > 0.0f)
            prob[i] = 1.0f / (1.0f + expf(-W_CONST - W_SIGNAL * s -
                                          W_ATLAS * logf(atlas[i] / atlas_max + ATLAS_EPS)));
        work[i] = prob[i] > MIN_PROB;
        found += work[i];
    }
    free(deep);
    free(level);
    free(weight);

    if (found)
        keep_largest_cluster(work, 0.5, d, DT_UINT8, -(int)ceil(fmin(MIN_VOLUME / voxvol, 1e8)), 1,
                             26);
    for (i = 0, found = 0; i < n; i++)
    {
        if (!work[i])
            prob[i] = 0.0f;
        found += work[i] != 0;
    }
    free(work);
    if (ml)
        *ml = (double)found * voxvol / 1000.0;
    return 0;
}
