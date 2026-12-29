/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Blood vessels a segmentation of a T1-weighted image calls brain tissue.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_NiftiLib.h"
#include "CAT_Vessels.h"
#include "CAT_Vol.h"

#define TISSUE 1.5f     /* labels from here on are grey or white matter */
#define WM_LABEL 2.5f   /* and above this white matter */
#define GRID 1.0        /* mm: voxel size of the grid the rule works on */
#define MAX_WAY 10.0f   /* mm: way to the white matter, and where there is none */
#define MIN_VOLUME 20.0 /* mm^3 of a group of voxels */

/* The logit of a vessel; see the header.  Intensities are 1 for CSF, 2 for
   grey and 3 for white matter here, as the label is. */
#define W_CONST 6.8
#define W_ATLAS 1.86
#define W_BRIGHT 2.67
#define W_ABOVE_WM 14.8
#define W_LABEL (-2.75)
#define ATLAS_EPS 0.01
#define BRIGHT_FROM 2.2
#define BRIGHT_RANGE 1.5
#define ABOVE_WM_FROM 3.1
#define ABOVE_WM_RANGE 1.0

/**
 * \brief Bring the vessel atlas onto the grid of an image.
 *
 * See the header.
 *
 * \param atlas     (in)  atlas, x fastest
 * \param adims     (in)  its dimensions, at least 2
 * \param world2vox (in)  from the positions in mm to its voxels (0-based)
 * \param mm        (in)  3 volumes: position of every voxel in the template
 * \param n         (in)  number of voxels of the image
 * \param out       (out) atlas on the image grid, 0 outside of it
 */
void CAT_VesselAtlasToImage(const float *atlas, const int adims[3], const double world2vox[16],
                            const float *mm, size_t n, float *out)
{
    const size_t sx = (size_t)adims[0], sxy = sx * (size_t)adims[1];
    size_t i;
    int k;

    for (i = 0; i < n; i++)
    {
        double f[3];
        size_t p = 0;
        int inside = 1;
        const float *a;

        for (k = 0; k < 3; k++)
        {
            const double *m = world2vox + 4 * k;
            const double v = m[0] * mm[i] + m[1] * mm[n + i] + m[2] * mm[2 * n + i] + m[3];
            double below;

            if (!(v >= 0.0 && v <= adims[k] - 1)) /* not finite fails too */
            {
                inside = 0;
                break;
            }
            below = fmin(floor(v), adims[k] - 2);
            f[k] = v - below;
            p += (size_t)below * (k == 0 ? 1 : k == 1 ? sx : sxy);
        }
        if (!inside)
        {
            out[i] = 0.0f;
            continue;
        }
        a = atlas + p;
        out[i] = (float)((1.0 - f[2]) * ((1.0 - f[1]) * ((1.0 - f[0]) * a[0] + f[0] * a[1]) +
                                         f[1] * ((1.0 - f[0]) * a[sx] + f[0] * a[sx + 1])) +
                         f[2] * ((1.0 - f[1]) * ((1.0 - f[0]) * a[sxy] + f[0] * a[sxy + 1]) +
                                 f[1] * ((1.0 - f[0]) * a[sxy + sx] + f[0] * a[sxy + sx + 1])));
    }
}

/* Means of blocks of step voxels; those at the end may be smaller.  Values that
   are not finite count as 0. */
static void
block_means(const float *vol, const int dims[3], const int step[3], const int bdims[3], float *out)
{
    size_t b = 0;
    int bx, by, bz, x, y, z;

    for (bz = 0; bz < bdims[2]; bz++)
        for (by = 0; by < bdims[1]; by++)
            for (bx = 0; bx < bdims[0]; bx++, b++)
            {
                double sum = 0.0;
                int count = 0;

                for (z = bz * step[2]; z < (bz + 1) * step[2] && z < dims[2]; z++)
                    for (y = by * step[1]; y < (by + 1) * step[1] && y < dims[1]; y++)
                        for (x = bx * step[0]; x < (bx + 1) * step[0] && x < dims[0]; x++)
                        {
                            const float v = vol[((size_t)z * dims[1] + y) * dims[0] + x];

                            sum += isfinite(v) ? v : 0.0f;
                            count++;
                        }
                out[b] = (float)(sum / count);
            }
}

/* The way from the voxels where way is 0 through those where label is tissue,
   in mm, to neighbours that share a face, an edge or a corner.  way is MAX_WAY
   everywhere else at the start, and stays so where nothing gets to. */
static void
way_through_tissue(const float *label, const int d[3], const double vox[3], float *way)
{
    int off[13][3], n_off = 0, changed = 1, dir, k, dx, dy, dz;
    float len[13];

    for (dz = -1; dz <= 0; dz++) /* the neighbours before a voxel */
        for (dy = -1; dy <= 1; dy++)
            for (dx = -1; dx <= 1; dx++)
                if (dz < 0 || dy < 0 || (dy == 0 && dx < 0))
                {
                    off[n_off][0] = dx;
                    off[n_off][1] = dy;
                    off[n_off][2] = dz;
                    len[n_off++] = (float)sqrt(dx * dx * vox[0] * vox[0] +
                                               dy * dy * vox[1] * vox[1] +
                                               dz * dz * vox[2] * vox[2]);
                }
    /* sweeps from the first voxel to the last and back until nothing changes */
    while (changed)
    {
        changed = 0;
        for (dir = 1; dir >= -1; dir -= 2)
        {
            int x, y, z;

            for (z = dir > 0 ? 0 : d[2] - 1; z >= 0 && z < d[2]; z += dir)
                for (y = dir > 0 ? 0 : d[1] - 1; y >= 0 && y < d[1]; y += dir)
                    for (x = dir > 0 ? 0 : d[0] - 1; x >= 0 && x < d[0]; x += dir)
                    {
                        const size_t i = ((size_t)z * d[1] + y) * d[0] + x;
                        float best = way[i];

                        if (label[i] <= TISSUE || best == 0.0f)
                            continue;
                        for (k = 0; k < n_off; k++)
                        {
                            const int u = x + dir * off[k][0], v = y + dir * off[k][1];
                            const int w = z + dir * off[k][2];

                            if (u >= 0 && u < d[0] && v >= 0 && v < d[1] && w >= 0 && w < d[2])
                                best = fminf(best,
                                             way[((size_t)w * d[1] + v) * d[0] + u] + len[k]);
                        }
                        if (best < way[i])
                        {
                            way[i] = best;
                            changed = 1;
                        }
                    }
        }
    }
}

/* Where voxel i lies between the block centres: the block below and the
   weight of the next one. */
static int
between_blocks(int i, int step, int blocks, float *weight)
{
    const double p = fmin(fmax((i + 0.5) / step - 0.5, 0.0), blocks - 1);
    const int below = (int)fmin(floor(p), fmax(blocks - 2, 0));

    *weight = (float)(p - below);
    return below;
}

/**
 * \brief Find blood vessels that are labelled grey or white matter.
 *
 * See the header.
 *
 * \param src       (in)  locally normalised image (CSF 1/3, GM 2/3, WM 1)
 * \param label     (in)  label map, 0 background, 1 CSF, 2 GM, 3 WM
 * \param atlas     (in)  vessel atlas on this grid, 0..1
 * \param dims      (in)  {nx, ny, nz}
 * \param voxelsize (in)  voxel size in mm
 * \param mask      (out) 1 in the vessels found, 0 elsewhere
 * \param res       (out) optional (NULL): summary
 * \return 0 on success; 1 for invalid arguments; 2 if memory ran out
 */
int CAT_Vessels(const float *src, const float *label, const float *atlas, const int dims[3],
                const double voxelsize[3], unsigned char *mask, CAT_VesselResult *res)
{
    float *image, *lab, *logit, *way;
    unsigned char *wm;
    double bvox[3], voxvol;
    size_t n, nb, i, found = 0, white = 0;
    int bdims[3], d[3], step[3], k, x, y, z;

    if (!src || !label || !atlas || !dims || !voxelsize || !mask)
        return 1;
    for (k = 0; k < 3; k++)
    {
        if (dims[k] < 1 || !isfinite(voxelsize[k]) || !(voxelsize[k] > 0.0))
            return 1;
        d[k] = dims[k];
        step[k] = (int)fmin(dims[k], fmax(1.0, rint(GRID / voxelsize[k])));
        bdims[k] = (dims[k] + step[k] - 1) / step[k];
        bvox[k] = step[k] * voxelsize[k];
    }
    if ((double)dims[0] * dims[1] * dims[2] > INT_MAX)
        return 1;
    n = (size_t)dims[0] * dims[1] * dims[2];
    nb = (size_t)bdims[0] * bdims[1] * bdims[2];
    voxvol = voxelsize[0] * voxelsize[1] * voxelsize[2];
    image = (float *)malloc(sizeof(float) * nb);
    lab = (float *)malloc(sizeof(float) * nb);
    logit = (float *)malloc(sizeof(float) * nb);
    way = (float *)malloc(sizeof(float) * nb);
    wm = (unsigned char *)malloc(nb);
    if (!image || !lab || !logit || !way || !wm)
    {
        free(image);
        free(lab);
        free(logit);
        free(way);
        free(wm);
        return 2;
    }

    block_means(src, dims, step, bdims, image);
    block_means(label, dims, step, bdims, lab);
    block_means(atlas, dims, step, bdims, logit); /* the atlas, up to the loop below */
    for (i = 0; i < nb; i++)
        wm[i] = lab[i] > WM_LABEL;
    keep_largest_cluster(wm, 0.5, bdims, DT_UINT8, 0, 1, 6);
    for (i = 0; i < nb; i++)
        way[i] = wm[i] ? 0.0f : MAX_WAY;
    way_through_tissue(lab, bdims, bvox, way);
    for (i = 0; i < nb; i++)
    {
        const double t = 3.0 * image[i];
        const double bright = fmin(fmax(t - BRIGHT_FROM, 0.0), BRIGHT_RANGE);
        const double above_wm = fmin(fmax(t - ABOVE_WM_FROM, 0.0), ABOVE_WM_RANGE);

        logit[i] = (float)(W_CONST + W_ATLAS * log(fmax(logit[i], 0.0) + ATLAS_EPS) +
                           W_BRIGHT * way[i] * bright + W_ABOVE_WM * above_wm +
                           W_LABEL * lab[i]);
    }

    for (z = 0, i = 0; z < d[2]; z++)
    {
        float fz;
        const int bz = between_blocks(z, step[2], bdims[2], &fz);
        const size_t up = (bz + 1 < bdims[2]) ? (size_t)bdims[0] * bdims[1] : 0;

        for (y = 0; y < d[1]; y++)
        {
            float fy;
            const int by = between_blocks(y, step[1], bdims[1], &fy);
            const size_t back = (by + 1 < bdims[1]) ? (size_t)bdims[0] : 0;

            for (x = 0; x < d[0]; x++, i++)
            {
                const float *b;
                size_t right;
                float fx, below, above;
                int bx;

                mask[i] = 0;
                if (!(label[i] >= TISSUE))
                    continue;
                bx = between_blocks(x, step[0], bdims[0], &fx);
                right = bx + 1 < bdims[0];
                b = logit + ((size_t)bz * bdims[1] + by) * bdims[0] + bx;
                below = (1 - fy) * ((1 - fx) * b[0] + fx * b[right]) +
                        fy * ((1 - fx) * b[back] + fx * b[back + right]);
                b += up;
                above = (1 - fy) * ((1 - fx) * b[0] + fx * b[right]) +
                        fy * ((1 - fx) * b[back] + fx * b[back + right]);
                mask[i] = (1 - fz) * below + fz * above > 0.0f;
                found += mask[i];
            }
        }
    }
    free(image);
    free(lab);
    free(logit);
    free(way);
    free(wm);

    if (found)
        keep_largest_cluster(mask, 0.5, d, DT_UINT8, -(int)ceil(fmin(MIN_VOLUME / voxvol, 1e8)), 1,
                             26);
    for (i = 0, found = 0; i < n; i++)
    {
        mask[i] = mask[i] != 0;
        found += mask[i];
        white += mask[i] && label[i] >= WM_LABEL;
    }
    if (res)
    {
        res->ml = (double)found * voxvol / 1000.0;
        res->wm_ml = (double)white * voxvol / 1000.0;
    }
    return 0;
}
