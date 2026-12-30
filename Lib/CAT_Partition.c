/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 */

/**
 * \file CAT_Partition.c
 * \brief Hemisphere partition of a label map for surface extraction.
 *
 * CAT_Partition() is get_partition of T1Prep (_partition.py) step by step,
 * with its cortex_guard and ventricle_fill.  The atlas enters as a map of
 * roles, so the steps do not depend on how an atlas numbers its labels.
 */

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_Partition.h"
#include "CAT_SafeAlloc.h"
#include "CAT_Vol.h"

#define PART_GM_LOW 1.5f  /* grey matter: from this label ... */
#define PART_WM_LOW 2.5f  /* ... up to this one, white matter from it */
#define PART_LABEL_MAX 3.0f

/* A length that is half a step short of the next count is rounded up, also
   when the voxel size carries the rounding of a float32 header: at 1 mm five
   of the defaults are 1.5 or 2.5 steps, and a voxel size of 1.00000012 gave
   one step less than 1.0 did.  In steps; 1e-4 covers a voxel size that is off
   by 4e-5 of itself at 2.5 steps. */
#define PART_STEP_TOL 1e-4

/* Tolerance, as a share of the size, for the number of target voxels that
   cover the source volume: 150 slices of 1.2f mm are 360.0000143 voxels of
   0.5 mm and not 361. */
#define PART_LATTICE_TOL 1e-6

/* a length of the options: finite and not negative */
static int
part_length_ok(double mm)
{
    return isfinite(mm) && mm >= 0.0;
}

/* Number of one-voxel steps of a length: mm / vx, rounded with half a step
   going up; at least one step for any length above 0, none for 0, and never
   more than nmax (the largest dimension: more steps change nothing). */
static int
part_steps(double mm, double vx, int nmax)
{
    double s;

    if (!(mm > 0.0))
        return 0;
    s = floor(mm / vx + 0.5 + PART_STEP_TOL);
    if (!(s >= 1.0))
        return 1;
    if (s > (double)nmax)
        return nmax;
    return (int)s;
}

/*
 * Closing with a (2n+1)^3 cube as on an unbounded lattice.  morph_box() takes
 * what lies outside the volume for background, also for the erosion that ends
 * a closing, so its closing deletes every voxel within n of the border.  Here
 * the volume is continued by n voxels of background where the mask comes that
 * close to a face, which is all an exact closing needs: it never leaves the
 * bounding box of the mask.  A mask that stays more than n voxels away from
 * every face goes through morph_box() as it is, with the same result.
 * src may be dst.
 */
static void
part_close(const unsigned char *src, unsigned char *dst, const int d[3], int n)
{
    int lo[3], hi[3], off[3], pd[3], dd[3], x, y, z, a, pad = 0;
    unsigned char *buf;
    size_t i = 0;

    for (a = 0; a < 3; a++)
    {
        dd[a] = d[a];
        lo[a] = d[a];
        hi[a] = -1;
    }
    if (n > 0)
    {
        for (z = 0; z < d[2]; z++)
        {
            for (y = 0; y < d[1]; y++)
            {
                for (x = 0; x < d[0]; x++, i++)
                {
                    if (src[i])
                    {
                        if (x < lo[0])
                            lo[0] = x;
                        if (x > hi[0])
                            hi[0] = x;
                        if (y < lo[1])
                            lo[1] = y;
                        if (y > hi[1])
                            hi[1] = y;
                        if (z < lo[2])
                            lo[2] = z;
                        if (z > hi[2])
                            hi[2] = z;
                    }
                }
            }
        }
    }
    for (a = 0; a < 3; a++)
    {
        int above = 0;

        off[a] = 0;
        if (hi[a] >= 0)
        {
            if (lo[a] < n)
                off[a] = n - lo[a];
            if (hi[a] > d[a] - 1 - n)
                above = hi[a] + n - (d[a] - 1);
        }
        pd[a] = d[a] + off[a] + above;
        pad = pad || off[a] > 0 || above > 0;
    }
    if (!pad)
    {
        morph_box(src, dst, dd, n, MORPH_BOX_CLOSE);
        return;
    }

    buf = SAFE_CALLOC(unsigned char, (size_t)pd[0] * pd[1] * pd[2]);
    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
            memcpy(buf + ((size_t)(z + off[2]) * pd[1] + (y + off[1])) * pd[0] + off[0],
                   src + ((size_t)z * d[1] + y) * d[0], (size_t)d[0]);
    }
    morph_box(buf, buf, pd, n, MORPH_BOX_CLOSE);
    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
            memcpy(dst + ((size_t)z * d[1] + y) * d[0],
                   buf + ((size_t)(z + off[2]) * pd[1] + (y + off[1])) * pd[0] + off[0],
                   (size_t)d[0]);
    }
    free(buf);
}

/* The outputs of a run that found no hemisphere: CSF everywhere, no part,
   no volume. */
static void
part_none(size_t n, float *lh, float *rh, unsigned char *parts, CAT_PartitionResult *res)
{
    size_t i;

    for (i = 0; i < n; i++)
    {
        if (lh)
            lh[i] = 1.0f;
        if (rh)
            rh[i] = 1.0f;
    }
    if (parts)
        memset(parts, 0, n);
    if (res)
        memset(res, 0, sizeof(*res));
}

/* 6-connected erosion; outside the volume is background */
static void
part_erode6(const unsigned char *src, unsigned char *dst, const int d[3])
{
    const size_t sy = (size_t)d[0], sz = (size_t)d[0] * d[1];
    size_t i = 0;
    int x, y, z;

    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++, i++)
            {
                dst[i] = (src[i] && x > 0 && x < d[0] - 1 && y > 0 && y < d[1] - 1 && z > 0 &&
                          z < d[2] - 1 && src[i - 1] && src[i + 1] && src[i - sy] &&
                          src[i + sy] && src[i - sz] && src[i + sz])
                             ? 1
                             : 0;
            }
        }
    }
}

/* 6-connected dilation */
static void
part_dilate6(const unsigned char *src, unsigned char *dst, const int d[3])
{
    const size_t sy = (size_t)d[0], sz = (size_t)d[0] * d[1];
    size_t i = 0;
    int x, y, z;

    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++, i++)
            {
                dst[i] = (src[i] || (x > 0 && src[i - 1]) || (x < d[0] - 1 && src[i + 1]) ||
                          (y > 0 && src[i - sy]) || (y < d[1] - 1 && src[i + sy]) ||
                          (z > 0 && src[i - sz]) || (z < d[2] - 1 && src[i + sz]))
                             ? 1
                             : 0;
            }
        }
    }
}

/* Euler number of the surface around the voxels at or above thresh: twice
   the Euler characteristic V - E + F - C of the cubical complex they form */
static long
part_euler(const float *vol, const int d[3], float thresh)
{
    const size_t sy = (size_t)d[0], sz = (size_t)d[0] * d[1];
    long long V = 0, E = 0, F = 0, C = 0;
    size_t i = 0;
    int x, y, z;

    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++, i++)
            {
                int bx, by, bz, bxy, bxz, byz;

                if (!(vol[i] >= thresh))
                    continue;
                V++;
                bx = (x < d[0] - 1) && vol[i + 1] >= thresh;
                by = (y < d[1] - 1) && vol[i + sy] >= thresh;
                bz = (z < d[2] - 1) && vol[i + sz] >= thresh;
                E += bx + by + bz;
                bxy = bx && by && vol[i + 1 + sy] >= thresh;
                bxz = bx && bz && vol[i + 1 + sz] >= thresh;
                byz = by && bz && vol[i + sy + sz] >= thresh;
                F += bxy + bxz + byz;
                C += (bxy && bxz && byz && vol[i + 1 + sy + sz] >= thresh);
            }
        }
    }
    return (long)(2 * (V - E + F - C));
}

/**
 * \brief Set the default options of CAT_Partition().
 *
 * The lengths are the step counts of get_partition of T1Prep times its
 * voxel size of 0.5 mm.
 *
 * \param opt (out) options
 */
void CAT_PartitionOptionsInit(CAT_PartitionOptions *opt)
{
    opt->atlas_margin = 1.5;
    opt->cortex_margin = 2.0;
    opt->side_open = 1.5;
    opt->side_dilate = 2.5;
    opt->side_close = 1.0;
    opt->exclude_margin = 0.5;
    opt->brainstem_reach = 2.5;
    opt->fill_reach = 5.0;
    opt->ventricle_reach = 5.0;
    opt->keepout_margin = 1.0;
    opt->mask_close = 0.5;
    opt->mask_open = 1.5;
    opt->mask_dilate = 0.5;
    opt->guard = 1;
    opt->verbose = 0;
}

/**
 * \brief Roles of the labels of an atlas with FreeSurfer's aseg numbering.
 *
 * The lists are those of get_partition of T1Prep for its IBSR atlas.
 *
 * \param atlas (in)     labels on the grid of the image
 * \param n     (in)     number of voxels
 * \param roles (in/out) the roles are added (bitwise or)
 */
void CAT_PartitionRolesAseg(const unsigned short *atlas, size_t n, unsigned short *roles)
{
    unsigned short tab[64];
    size_t i;
    int k;
    /* cerebral WM and cortex, lateral ventricles, thalamus, caudate, putamen,
       pallidum, hippocampus, amygdala, accumbens, ventral diencephalon */
    static const int left[] = {2, 3, 4, 5, 10, 11, 12, 13, 17, 18, 26, 28};
    static const int right[] = {41, 42, 43, 44, 49, 50, 51, 52, 53, 54, 58, 60};
    static const int cortex[] = {3, 42, 17, 18, 53, 54};
    static const int fill[] = {10, 11, 12, 13, 26, 4, 5, 28, 49, 50, 51, 52, 58, 43, 44, 60};
    static const int ventricle[] = {4, 5, 43, 44};
    static const int keepout[] = {17, 18, 53, 54};
    static const int exclude[] = {7, 8, 46, 47, 14, 15};

    memset(tab, 0, sizeof(tab));
    for (k = 1; k < 64; k++)
        tab[k] = CAT_PART_LABELLED;
    for (k = 0; k < (int)(sizeof(left) / sizeof(left[0])); k++)
        tab[left[k]] |= CAT_PART_LEFT;
    for (k = 0; k < (int)(sizeof(right) / sizeof(right[0])); k++)
        tab[right[k]] |= CAT_PART_RIGHT;
    for (k = 0; k < (int)(sizeof(cortex) / sizeof(cortex[0])); k++)
        tab[cortex[k]] |= CAT_PART_CORTEX;
    for (k = 0; k < (int)(sizeof(fill) / sizeof(fill[0])); k++)
        tab[fill[k]] |= CAT_PART_FILL;
    for (k = 0; k < (int)(sizeof(ventricle) / sizeof(ventricle[0])); k++)
        tab[ventricle[k]] |= CAT_PART_VENTRICLE;
    for (k = 0; k < (int)(sizeof(keepout) / sizeof(keepout[0])); k++)
        tab[keepout[k]] |= CAT_PART_KEEPOUT;
    for (k = 0; k < (int)(sizeof(exclude) / sizeof(exclude[0])); k++)
        tab[exclude[k]] |= CAT_PART_EXCLUDE;
    tab[16] |= CAT_PART_BRAINSTEM;

    for (i = 0; i < n; i++)
    {
        if (atlas[i] < 64)
            roles[i] |= tab[atlas[i]];
        else
            roles[i] |= CAT_PART_LABELLED;
    }
}

/**
 * \brief Guard roles from the Neuromorphometrics atlas.
 *
 * \param atlas (in)     labels on the grid of the image
 * \param n     (in)     number of voxels
 * \param roles (in/out) the roles are added (bitwise or)
 */
void CAT_PartitionRolesNmm(const unsigned short *atlas, size_t n, unsigned short *roles)
{
    size_t i;

    for (i = 0; i < n; i++)
    {
        const unsigned short a = atlas[i];

        if (a >= 100)
            roles[i] |= CAT_PART_GUARD_CORTEX;
        else if (a == 31 || a == 32 || a == 47 || a == 48)
            roles[i] |= CAT_PART_GUARD_MTL;
    }
}

/**
 * \brief Bring a label atlas from template space onto the grid of an image.
 *
 * Nearest neighbour sampling: every voxel of the image takes the label at
 * its position in the template, world2vox times (iy_x, iy_y, iy_z, 1).
 *
 * \param atlas     (in)  atlas labels, x fastest
 * \param adims     (in)  its dimensions
 * \param world2vox (in)  row-major 4x4 matrix from the positions in iy to
 *                        the voxels of the atlas (0-based)
 * \param iy        (in)  3 volumes on the image grid: the position in the
 *                        template
 * \param n         (in)  number of voxels of the image
 * \param out       (out) atlas on the image grid; 0 where the position lies
 *                        outside the atlas or is not finite
 */
void CAT_PartitionAtlasToImage(const unsigned short *atlas, const int adims[3],
                               const double world2vox[16], const float *iy, size_t n,
                               unsigned short *out)
{
    size_t i;

    for (i = 0; i < n; i++)
    {
        const double x = (double)iy[i], y = (double)iy[n + i], z = (double)iy[2 * n + i];
        int k, idx[3], inside = 1;

        out[i] = 0;
        if (!isfinite(x) || !isfinite(y) || !isfinite(z))
            continue;
        for (k = 0; k < 3; k++)
        {
            const double v = world2vox[4 * k] * x + world2vox[4 * k + 1] * y +
                             world2vox[4 * k + 2] * z + world2vox[4 * k + 3];

            if (!(v > -0.5) || !(v < (double)adims[k] - 0.5))
            {
                inside = 0;
                break;
            }
            idx[k] = (int)floor(v + 0.5);
            if (idx[k] >= adims[k])
                idx[k] = adims[k] - 1;
        }
        if (inside)
            out[i] = atlas[((size_t)idx[2] * adims[1] + idx[1]) * adims[0] + idx[0]];
    }
}

/**
 * \brief Bring a map, such as a probability, from template space onto the grid
 *        of an image.
 *
 * See the header.
 *
 * \param map       (in)  the map, x fastest
 * \param mdims     (in)  its dimensions, at least 2
 * \param world2vox (in)  from the positions in mm to its voxels (0-based)
 * \param mm        (in)  3 volumes: position of every voxel in the template
 * \param n         (in)  number of voxels of the image
 * \param out       (out) the map on the image grid, 0 outside of it
 */
void CAT_PartitionMapToImage(const float *map, const int mdims[3], const double world2vox[16],
                             const float *mm, size_t n, float *out)
{
    const size_t sx = (size_t)mdims[0], sxy = sx * (size_t)mdims[1];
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

            if (!(v >= 0.0 && v <= mdims[k] - 1)) /* not finite fails too */
            {
                inside = 0;
                break;
            }
            below = fmin(floor(v), mdims[k] - 2);
            f[k] = v - below;
            p += (size_t)below * (k == 0 ? 1 : k == 1 ? sx : sxy);
        }
        if (!inside)
        {
            out[i] = 0.0f;
            continue;
        }
        a = map + p;
        out[i] = (float)((1.0 - f[2]) * ((1.0 - f[1]) * ((1.0 - f[0]) * a[0] + f[0] * a[1]) +
                                         f[1] * ((1.0 - f[0]) * a[sx] + f[0] * a[sx + 1])) +
                         f[2] * ((1.0 - f[1]) * ((1.0 - f[0]) * a[sxy] + f[0] * a[sxy + 1]) +
                                 f[1] * ((1.0 - f[0]) * a[sxy + sx] + f[0] * a[sxy + sx + 1])));
    }
}

/**
 * \brief Split a label map into left and right hemisphere maps for surface
 *        extraction.
 *
 * The steps of get_partition of T1Prep, in its order: (1) the sides of the
 * atlas, opened, dilated and closed; (2) what is removed: cerebellum, third
 * and fourth ventricle, the brainstem grown through non-cortex, and what
 * lies far from the atlas; (3) the guard; (4) the white matter fill, grown
 * from the atlas structures through non-cortex; (5) the ventricle fill,
 * grown from the lateral ventricles through the subject's tissue that is not
 * white matter; (6) the two maps; (7) their common mask.
 *
 * The closings are exact: the volume is continued by background, where
 * T1Prep's (and morph_box()'s) delete what lies within their radius of the
 * border of the volume.  A voxel there used to be on neither side and so
 * stayed in both maps.  The result is T1Prep's unless a side of the atlas or
 * the tissue comes that close to the border.
 *
 * \param label     (in)  label map, x fastest: 0 background, 1 CSF, 2 GM,
 *                        3 WM; values above 3 count as 3, values that are not
 *                        finite as 0
 * \param roles     (in)  CAT_PART_* per voxel
 * \param dims      (in)  {nx, ny, nz}; at most INT_MAX voxels in all
 * \param voxelsize (in)  voxel size in mm, finite and above 0
 * \param options   (in)  options; NULL: the defaults
 * \param lh        (out) left hemisphere map, values 1 to 3; NULL to skip
 * \param rh        (out) right hemisphere map; NULL to skip
 * \param parts     (out) CAT_PART_OUT_* per voxel; NULL to skip
 * \param res       (out) volumes and Euler numbers; NULL to skip
 * \return 0 on success; 1 for invalid arguments (a NULL input, a dimension
 *         below 1, more than INT_MAX voxels, a voxel size that is not finite
 *         and above 0, a length of the options that is not finite or is
 *         negative); 2 if there is no hemisphere to return: the roles name no
 *         left or no right side, a side holds no tissue (label >= 1.5) that
 *         is not removed or less of it than the atlas has solid structures to
 *         fill there (CAT_PART_FILL without CAT_PART_VENTRICLE; its map would
 *         be the atlas, not the brain), or the mask keeps less than half of
 *         the tissue of a side (it is the largest connected part of both
 *         hemispheres, so they are not joined and the map of one would be a
 *         few stray voxels).  Both maps are then 1 (CSF) everywhere, parts
 *         and res 0.  With a return of 1 nothing is written.
 */
int CAT_Partition(const float *label, const unsigned short *roles, const int dims[3],
                  const double voxelsize[3], const CAT_PartitionOptions *options, float *lh,
                  float *rh, unsigned char *parts, CAT_PartitionResult *res)
{
    CAT_PartitionOptions opt;
    CAT_PartitionResult r;
    unsigned char *G, *A, *B, *T, *U, *E, *Q, *W, *V;
    float *L, *R;
    size_t n, i, nleft = 0, nright = 0, nmask = 0, tissue[2] = {0, 0}, seeds[2] = {0, 0};
    size_t kept[2] = {0, 0};
    double vx, voxml;
    int d[3], n_atlas, n_cortex, n_open, n_dil, n_close, n_excl, n_bs, n_fill, n_vent, n_keep;
    int n_mclose, n_mopen, n_mdil, nmax, rc = 0;

    if (!label || !roles || !dims || !voxelsize || dims[0] < 1 || dims[1] < 1 || dims[2] < 1 ||
        !isfinite(voxelsize[0]) || !isfinite(voxelsize[1]) || !isfinite(voxelsize[2]) ||
        !(voxelsize[0] > 0.0) || !(voxelsize[1] > 0.0) || !(voxelsize[2] > 0.0))
        return 1;
    /* the cluster labelling and the geodesic dilation index with int */
    if ((double)dims[0] * (double)dims[1] * (double)dims[2] > (double)INT_MAX)
        return 1;
    if (options)
        opt = *options;
    else
        CAT_PartitionOptionsInit(&opt);
    if (!part_length_ok(opt.atlas_margin) || !part_length_ok(opt.cortex_margin) ||
        !part_length_ok(opt.side_open) || !part_length_ok(opt.side_dilate) ||
        !part_length_ok(opt.side_close) || !part_length_ok(opt.exclude_margin) ||
        !part_length_ok(opt.brainstem_reach) || !part_length_ok(opt.fill_reach) ||
        !part_length_ok(opt.ventricle_reach) || !part_length_ok(opt.keepout_margin) ||
        !part_length_ok(opt.mask_close) || !part_length_ok(opt.mask_open) ||
        !part_length_ok(opt.mask_dilate))
        return 1;

    d[0] = dims[0];
    d[1] = dims[1];
    d[2] = dims[2];
    n = (size_t)d[0] * d[1] * d[2];
    vx = (voxelsize[0] + voxelsize[1] + voxelsize[2]) / 3.0;
    voxml = voxelsize[0] * voxelsize[1] * voxelsize[2] / 1000.0;
    memset(&r, 0, sizeof(r));

    nmax = d[0];
    if (d[1] > nmax)
        nmax = d[1];
    if (d[2] > nmax)
        nmax = d[2];
    n_atlas = part_steps(opt.atlas_margin, vx, nmax);
    n_cortex = part_steps(opt.cortex_margin, vx, nmax);
    n_open = part_steps(opt.side_open, vx, nmax);
    n_dil = part_steps(opt.side_dilate, vx, nmax);
    n_close = part_steps(opt.side_close, vx, nmax);
    n_excl = part_steps(opt.exclude_margin, vx, nmax);
    n_bs = part_steps(opt.brainstem_reach, vx, nmax);
    n_fill = part_steps(opt.fill_reach, vx, nmax);
    n_vent = part_steps(opt.ventricle_reach, vx, nmax);
    n_keep = part_steps(opt.keepout_margin, vx, nmax);
    n_mclose = part_steps(opt.mask_close, vx, nmax);
    n_mopen = part_steps(opt.mask_open, vx, nmax);
    n_mdil = part_steps(opt.mask_dilate, vx, nmax);
    if (opt.verbose)
    {
        printf("Partition: steps of %.3g mm: sides %d/%d/%d, cortex %d, fill %d, ventricle %d, "
               "brainstem %d\n",
               vx, n_open, n_dil, n_close, n_cortex, n_fill, n_vent, n_bs);
        printf("Partition: further steps: atlas margin %d, exclude %d, keep-out %d, mask "
               "%d/%d/%d\n",
               n_atlas, n_excl, n_keep, n_mclose, n_mopen, n_mdil);
    }

    for (i = 0; i < n; i++)
    {
        nleft += (roles[i] & CAT_PART_LEFT) != 0;
        nright += (roles[i] & CAT_PART_RIGHT) != 0;
    }
    if (nleft < 1 || nright < 1)
    {
        part_none(n, lh, rh, parts, res);
        return 2;
    }

    G = SAFE_MALLOC(unsigned char, n);
    A = SAFE_MALLOC(unsigned char, n);
    B = SAFE_MALLOC(unsigned char, n);
    T = SAFE_MALLOC(unsigned char, n);
    U = SAFE_MALLOC(unsigned char, n);
    E = SAFE_MALLOC(unsigned char, n);
    Q = SAFE_MALLOC(unsigned char, n);
    W = SAFE_MALLOC(unsigned char, n);
    V = SAFE_MALLOC(unsigned char, n);
    L = lh ? lh : SAFE_MALLOC(float, n);
    R = rh ? rh : SAFE_MALLOC(float, n);

    /* the label map, limited to 0..3, is kept in L until the maps are made */
    for (i = 0; i < n; i++)
    {
        float p = label[i];

        if (!isfinite(p) || p < 0.0f)
            p = 0.0f;
        else if (p > PART_LABEL_MAX)
            p = PART_LABEL_MAX;
        L[i] = p;
    }

    /* cortex of the atlas with its margin: no fill and no brainstem growth
       enters it */
    for (i = 0; i < n; i++)
        G[i] = (roles[i] & CAT_PART_CORTEX) != 0;
    morph_box(G, G, d, n_cortex, MORPH_BOX_DILATE);

    /* 1. the sides.  Only the left one is opened and closed, as in T1Prep;
       treating the right one alike moved 0.1-0.2 ml on a 0.5 mm image. */
    for (i = 0; i < n; i++)
    {
        A[i] = (roles[i] & CAT_PART_LEFT) != 0;
        B[i] = (roles[i] & CAT_PART_RIGHT) != 0;
    }
    morph_box(A, A, d, n_open, MORPH_BOX_OPEN);
    part_close(A, A, d, n_open);
    morph_box(A, T, d, n_dil, MORPH_BOX_DILATE);
    morph_box(B, U, d, n_dil, MORPH_BOX_DILATE);
    for (i = 0; i < n; i++)
    {
        const unsigned char l = T[i] && !B[i], rr = U[i] && !A[i];

        T[i] = l;
        U[i] = rr;
    }
    part_close(T, A, d, n_close);
    for (i = 0; i < n; i++)
        A[i] = A[i] && !U[i];
    part_close(U, B, d, n_close);
    for (i = 0; i < n; i++)
        B[i] = B[i] && !A[i];

    /* 2. what is removed from both hemispheres */
    for (i = 0; i < n; i++)
    {
        E[i] = (roles[i] & CAT_PART_EXCLUDE) != 0;
        T[i] = (roles[i] & CAT_PART_BRAINSTEM) != 0;
        U[i] = !G[i];
    }
    morph_box(E, E, d, n_excl, MORPH_BOX_DILATE);
    morph_dilate_geodesic(T, U, d, n_bs, 1);
    for (i = 0; i < n; i++)
    {
        E[i] = E[i] || T[i];
        T[i] = (roles[i] & CAT_PART_LABELLED) != 0;
    }
    morph_box(T, T, d, n_atlas, MORPH_BOX_DILATE);
    for (i = 0; i < n; i++)
        E[i] = E[i] || !T[i];

    /* Tissue of each side that is not removed, and the solid structures the
       atlas fills there (deep nuclei and ventral diencephalon, not the
       lateral ventricles, which are large where the brain is small: a
       hydrocephalus must pass).  The fill is made by the roles, without the
       label map: a side without tissue, or with less of it than the atlas has
       nuclei to fill, would come back as the deep nuclei of the atlas, the
       "white matter" of a brain that is not there. */
    for (i = 0; i < n; i++)
    {
        if (!E[i] && (A[i] || B[i]))
        {
            const int s = A[i] ? 0 : 1;

            tissue[s] += L[i] >= PART_GM_LOW;
            seeds[s] += (roles[i] & CAT_PART_FILL) && !(roles[i] & CAT_PART_VENTRICLE);
        }
    }
    if (opt.verbose)
        printf("Partition: tissue lh %.1f ml, rh %.1f ml; solid fill structures of the atlas "
               "%.1f ml, %.1f ml\n",
               tissue[0] * voxml, tissue[1] * voxml, seeds[0] * voxml, seeds[1] * voxml);
    if (tissue[0] < 1 || tissue[1] < 1 || tissue[0] < seeds[0] || tissue[1] < seeds[1])
    {
        part_none(n, lh, rh, parts, res);
        rc = 2;
        goto done;
    }

    /* 3. the guard: thick grey matter in cortical parcels and all grey matter
       of hippocampus and amygdala */
    if (opt.guard)
    {
        for (i = 0; i < n; i++)
            T[i] = (L[i] >= PART_GM_LOW && L[i] < PART_WM_LOW);
        part_erode6(T, U, d);
        part_dilate6(U, Q, d);
        for (i = 0; i < n; i++)
            Q[i] = (Q[i] && (roles[i] & CAT_PART_GUARD_CORTEX)) ||
                   (T[i] && (roles[i] & CAT_PART_GUARD_MTL));
    }
    else
        memset(Q, 0, n);

    /* 4. the white matter fill: the atlas structures grown through what is
       neither atlas cortex nor guarded */
    for (i = 0; i < n; i++)
    {
        W[i] = (roles[i] & CAT_PART_FILL) && !Q[i];
        U[i] = !G[i] && !Q[i];
    }
    morph_dilate_geodesic(W, U, d, n_fill, 1);

    /* 5. the ventricle fill: the lateral ventricles grown through the
       subject's tissue that is not white matter, away from hippocampus and
       amygdala */
    for (i = 0; i < n; i++)
        T[i] = (roles[i] & CAT_PART_KEEPOUT) != 0;
    morph_box(T, T, d, n_keep, MORPH_BOX_DILATE);
    for (i = 0; i < n; i++)
    {
        U[i] = (L[i] < PART_WM_LOW) && !T[i] && !Q[i];
        V[i] = (roles[i] & CAT_PART_VENTRICLE) && U[i];
    }
    morph_dilate_geodesic(V, U, d, n_vent, 1);
    for (i = 0; i < n; i++)
        W[i] = W[i] || V[i];

    /* 6. the two maps */
    for (i = 0; i < n; i++)
    {
        const float p = L[i];
        float v = (p < 1.0f) ? 1.0f : p;

        /* tissue that is not removed, for the count of what the mask keeps
           (the cortex margin in G is no longer needed) */
        G[i] = (!E[i] && p >= PART_GM_LOW);
        if (!E[i])
        {
            if (W[i] && p < PART_WM_LOW)
            {
                r.fill_ml += 1.0;
                r.fill_gm_ml += (p >= PART_GM_LOW);
            }
        }
        else
            r.exclude_ml += (p >= PART_GM_LOW);
        r.ventricle_ml += V[i] != 0;
        r.guard_ml += Q[i] != 0;
        if (W[i])
            v = PART_LABEL_MAX;
        L[i] = (E[i] || B[i]) ? 1.0f : v;
        R[i] = (E[i] || A[i]) ? 1.0f : v;
    }

    /* 7. the common mask: closed, opened, its largest component, dilated */
    for (i = 0; i < n; i++)
        T[i] = (L[i] > 1.0f || R[i] > 1.0f);
    part_close(T, T, d, n_mclose);
    morph_box(T, T, d, n_mopen, MORPH_BOX_OPEN);
    keep_largest_cluster(T, 0.5, d, DT_UINT8, 0, 0, 6);
    morph_box(T, T, d, n_mdil, MORPH_BOX_DILATE);
    for (i = 0; i < n; i++)
    {
        if (!T[i])
        {
            r.island_ml += (L[i] >= PART_GM_LOW || R[i] >= PART_GM_LOW);
            L[i] = 1.0f;
            R[i] = 1.0f;
        }
        else
        {
            nmask++;
            if (G[i] && (A[i] || B[i]))
                kept[A[i] ? 0 : 1]++;
        }
        r.wm_ml[0] += (L[i] >= PART_WM_LOW);
        r.wm_ml[1] += (R[i] >= PART_WM_LOW);
        r.gm_ml[0] += (L[i] >= PART_GM_LOW && L[i] < PART_WM_LOW);
        r.gm_ml[1] += (R[i] >= PART_GM_LOW && R[i] < PART_WM_LOW);
    }

    if (parts)
    {
        for (i = 0; i < n; i++)
            parts[i] = (unsigned char)((A[i] ? CAT_PART_OUT_LEFT : 0) |
                                       (B[i] ? CAT_PART_OUT_RIGHT : 0) |
                                       ((W[i] && !E[i]) ? CAT_PART_OUT_FILL : 0) |
                                       ((V[i] && !E[i]) ? CAT_PART_OUT_VENTRICLE : 0) |
                                       (E[i] ? CAT_PART_OUT_EXCLUDE : 0) |
                                       (Q[i] ? CAT_PART_OUT_GUARD : 0) |
                                       (T[i] ? CAT_PART_OUT_MASK : 0));
    }

    r.fill_ml *= voxml;
    r.fill_gm_ml *= voxml;
    r.ventricle_ml *= voxml;
    r.guard_ml *= voxml;
    r.exclude_ml *= voxml;
    r.island_ml *= voxml;
    r.wm_ml[0] *= voxml;
    r.wm_ml[1] *= voxml;
    r.gm_ml[0] *= voxml;
    r.gm_ml[1] *= voxml;
    r.euler[0] = part_euler(L, d, PART_WM_LOW);
    r.euler[1] = part_euler(R, d, PART_WM_LOW);

    if (opt.verbose)
    {
        printf("Partition: filled %.1f ml (%.1f ml of it grey matter), ventricle fill %.1f ml, "
               "guard %.1f ml\n",
               r.fill_ml, r.fill_gm_ml, r.ventricle_ml, r.guard_ml);
        printf("Partition: removed %.1f ml of tissue, %.1f ml outside the mask\n", r.exclude_ml,
               r.island_ml);
        printf("Partition: the mask keeps %.2f%% (lh) and %.2f%% (rh) of the tissue of a side\n",
               100.0 * (double)kept[0] / (double)tissue[0],
               100.0 * (double)kept[1] / (double)tissue[1]);
        printf("Partition: lh GM %.1f ml, WM %.1f ml, Euler %ld; rh GM %.1f ml, WM %.1f ml, "
               "Euler %ld\n",
               r.gm_ml[0], r.wm_ml[0], r.euler[0], r.gm_ml[1], r.wm_ml[1], r.euler[1]);
    }
    if (res)
        *res = r;
    /* The mask is one connected part.  If the hemispheres are not joined it
       holds one of them, and the map of the other is a few stray voxels. */
    if (nmask < 1 || 2 * kept[0] < tissue[0] || 2 * kept[1] < tissue[1])
    {
        part_none(n, lh, rh, parts, res);
        rc = 2;
    }

done:
    free(G);
    free(A);
    free(B);
    free(T);
    free(U);
    free(E);
    free(Q);
    free(W);
    free(V);
    if (!lh)
        free(L);
    if (!rh)
        free(R);
    return rc;
}

/*
 * Narrow the box lo..hi around the content of a hemisphere map (the nall
 * voxels above 1) to its 26-connected parts of at least CAT_PART_CROP_ISLAND
 * of that content.  The side that is "not left" collects stray voxels of the
 * other one -- 12 to 40 islands and 0.03 to 0.12 ml per map on real brains --
 * which lie outside the surface but widened the box of the right hemisphere
 * by 19% and 8% on two native grids.  A hemisphere in two parts keeps both.
 * The parts are labelled inside the box of the content, a fifth of a head
 * volume.  If no part is large enough, or without memory for the mask of
 * that box, the box stays as it is (keep_largest_cluster() ends the process
 * if its own memory runs out).
 */
static void
box_without_islands(const float *map, const int d[3], size_t nall, int lo[3], int hi[3])
{
    const double share = CAT_PART_CROP_ISLAND * (double)nall;
    int b[3], nlo[3], nhi[3], x, y, z, a;
    unsigned char *body;
    size_t i = 0;

    for (a = 0; a < 3; a++)
    {
        b[a] = hi[a] - lo[a] + 1;
        nlo[a] = b[a];
        nhi[a] = -1;
    }
    body = (unsigned char *)malloc((size_t)b[0] * b[1] * b[2]);
    if (!body)
        return;
    for (z = 0; z < b[2]; z++)
    {
        for (y = 0; y < b[1]; y++)
        {
            const float *row = map + ((size_t)(z + lo[2]) * d[1] + (y + lo[1])) * d[0] + lo[0];

            for (x = 0; x < b[0]; x++)
                body[i++] = row[x] > 1.0f;
        }
    }
    keep_largest_cluster(body, 0.5, b, DT_UINT8, -((share > 1.0) ? (int)ceil(share) : 1), 0, 26);
    i = 0;
    for (z = 0; z < b[2]; z++)
    {
        for (y = 0; y < b[1]; y++)
        {
            for (x = 0; x < b[0]; x++)
            {
                if (body[i++])
                {
                    const int p[3] = {x, y, z};

                    for (a = 0; a < 3; a++)
                    {
                        if (p[a] < nlo[a])
                            nlo[a] = p[a];
                        if (p[a] > nhi[a])
                            nhi[a] = p[a];
                    }
                }
            }
        }
    }
    free(body);
    if (nhi[0] < 0)
        return;
    for (a = 0; a < 3; a++)
    {
        hi[a] = lo[a] + nhi[a];
        lo[a] += nlo[a];
    }
}

/* 1 if the outer layer of the volume at one end of an axis holds content (a
   voxel above 1) */
static int
part_face_content(const float *map, const int d[3], int axis, int high)
{
    const int a1 = (axis + 1) % 3, a2 = (axis + 2) % 3;
    const size_t st[3] = {1, (size_t)d[0], (size_t)d[0] * d[1]};
    const size_t base = high ? (size_t)(d[axis] - 1) * st[axis] : 0;
    int u, v;

    for (v = 0; v < d[a2]; v++)
    {
        for (u = 0; u < d[a1]; u++)
        {
            if (map[base + (size_t)u * st[a1] + (size_t)v * st[a2]] > 1.0f)
                return 1;
        }
    }
    return 0;
}

/* Position p along an axis of d voxels (counted from 0) for bspline_sample():
   -1 and 1 are the centres of the first and the last voxel.  With edge the
   volume has one more voxel on either side and positions beyond the outer
   voxel centres are moved onto them. */
static float
part_grid(double p, int d, int edge)
{
    if (edge)
    {
        if (p < 0.0)
            p = 0.0;
        else if (p > (double)(d - 1))
            p = (double)(d - 1);
        return (float)(2.0 * (p + 1.0) / (d + 1) - 1.0);
    }
    return (float)(2.0 * p / (d - 1) - 1.0);
}

/* The range of a hemisphere map, the number of its voxels above 1 and their
   box.  Returns 1 for a voxel that is not finite -- one would spread over the
   volume in the prefilter of the spline -- and 2 without a voxel above 1. */
static int
part_content(const float *map, const int d[3], float *smin, float *smax, size_t *nall, int lo[3],
             int hi[3])
{
    int x, y, z, a;
    size_t i = 0;

    for (a = 0; a < 3; a++)
    {
        lo[a] = d[a];
        hi[a] = -1;
    }
    *smin = *smax = map[0];
    *nall = 0;
    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++, i++)
            {
                const int p[3] = {x, y, z};
                const float v = map[i];

                if (!isfinite(v))
                    return 1;
                if (v < *smin)
                    *smin = v;
                if (v > *smax)
                    *smax = v;
                if (!(v > 1.0f))
                    continue;
                (*nall)++;
                for (a = 0; a < 3; a++)
                {
                    if (p[a] < lo[a])
                        lo[a] = p[a];
                    if (p[a] > hi[a])
                        hi[a] = p[a];
                }
            }
        }
    }
    return (hi[0] < 0) ? 2 : 0;
}

/**
 * \brief Resample a hemisphere map onto isotropic voxels, cropped to its
 *        content.
 *
 * The target lattice has voxels of vox mm whose outer edges coincide with
 * those of the source volume; the output is the part of it around the voxels
 * above 1, with border mm to spare, counted from the centres of the outer
 * ones.  26-connected islands of such voxels below CAT_PART_CROP_ISLAND of
 * all of them do not count: they are no part of the surface, and the box
 * follows the hemisphere.
 * Quadratic B-spline interpolation, limited to the range of the source.
 *
 * bspline_sample() takes what lies outside the volume for 0, which damps
 * every position within half a voxel of the outer voxel centres and beyond
 * (to 0.72 of the value a quarter of a voxel outside, to 0.875 on the centre
 * itself).  Limiting the result to the range of the source hides that where
 * the border of the volume is CSF.  Where the box reaches a face of the
 * volume whose outer layer holds content, the map is therefore sampled from
 * a copy with one more voxel on every side, each holding the value of the
 * voxel beside it, and positions beyond the outer voxel centres are moved
 * onto them.  Without content on such a face the positions and the result
 * are what they were.
 *
 * \param map       (in)  hemisphere map, x fastest; every voxel finite
 * \param dims      (in)  {nx, ny, nz}, each at least 2, at most INT_MAX
 *                        voxels in all
 * \param voxelsize (in)  voxel size in mm (finite, > 0)
 * \param vox       (in)  voxel size of the output in mm (finite, > 0)
 * \param border    (in)  margin around the content in mm (finite, >= 0)
 * \param out       (out) the resampled map, allocated here; free() it
 * \param odims     (out) its dimensions
 * \param start     (out) position of its first voxel in voxels of the source,
 *                        counted from 0
 * \param step      (out) size of its voxels in voxels of the source
 * \return 0 on success; 1 for invalid arguments, a map with a voxel that is
 *         not finite, or an output of more than CAT_PART_RESAMPLE_MAX_DIM
 *         voxels along an axis or CAT_PART_RESAMPLE_MAX voxels in all; 2 if
 *         the map has no content; 3 if memory ran out (bspline_sample() and
 *         keep_largest_cluster() end the process if theirs does).  The
 *         outputs are written for a return of 0 only.
 */
int CAT_PartitionResample(const float *map, const int dims[3], const double voxelsize[3],
                          double vox, double border, float **out, int odims[3],
                          double start[3], double step[3])
{
    int lo[3], hi[3], d[3], sd[3], od[3], x, y, z, a, edge = 0;
    double st0[3], sp[3], total = 1.0;
    size_t np, i, nall = 0;
    float *grid, *res, *pad = NULL, smin, smax;
    const float *src;

    if (!map || !dims || !voxelsize || !out || !odims || !start || !step || !isfinite(vox) ||
        !(vox > 0.0) || !isfinite(border) || !(border >= 0.0))
        return 1;
    for (a = 0; a < 3; a++)
    {
        if (dims[a] < 2 || !isfinite(voxelsize[a]) || !(voxelsize[a] > 0.0))
            return 1;
        d[a] = dims[a];
    }
    /* the cluster labelling of the islands indexes with int */
    if ((double)d[0] * (double)d[1] * (double)d[2] > (double)INT_MAX)
        return 1;

    a = part_content(map, d, &smin, &smax, &nall, lo, hi);
    if (a)
        return a;
    box_without_islands(map, d, nall, lo, hi);

    /* The box on the target lattice: voxel j lies at origin + step * j.  It
       is laid out in double, so that no voxel size can overflow an int, and
       refused before anything is allocated for it. */
    for (a = 0; a < 3; a++)
    {
        const double s = vox / voxelsize[a];
        const double origin = (s - 1.0) / 2.0;
        const double full = d[a] * voxelsize[a] / vox;
        double nfull, j0, j1;

        if (!isfinite(s) || !(s > 0.0) || !isfinite(full))
            return 1;
        nfull = ceil(full - PART_LATTICE_TOL * full);
        if (!(nfull >= 1.0))
            nfull = 1.0;
        j0 = floor((lo[a] - border / voxelsize[a] - origin) / s);
        j1 = ceil((hi[a] + border / voxelsize[a] - origin) / s);
        if (!(j0 >= 0.0))
            j0 = 0.0;
        if (j0 > nfull - 1.0)
            j0 = nfull - 1.0;
        if (!(j1 <= nfull - 1.0))
            j1 = nfull - 1.0;
        if (j1 < j0)
            j1 = j0;
        if (j1 - j0 + 1.0 > (double)CAT_PART_RESAMPLE_MAX_DIM)
            return 1;
        od[a] = (int)(j1 - j0 + 1.0);
        sp[a] = s;
        st0[a] = origin + s * j0;
        total *= (double)od[a];
    }
    if (total > (double)CAT_PART_RESAMPLE_MAX)
        return 1;
    np = (size_t)od[0] * od[1] * od[2];

    /* content on a face of the volume that the box reaches */
    for (a = 0; a < 3; a++)
    {
        const double last = st0[a] + sp[a] * (od[a] - 1);

        if ((st0[a] < 0.5 && part_face_content(map, d, a, 0)) ||
            (last > (double)d[a] - 1.5 && part_face_content(map, d, a, 1)))
            edge = 1;
    }

    grid = (float *)malloc(sizeof(float) * 3 * np);
    res = (float *)malloc(sizeof(float) * np);
    if (edge)
        pad = (float *)malloc(sizeof(float) * (size_t)(d[0] + 2) * (size_t)(d[1] + 2) *
                              (size_t)(d[2] + 2));
    if (!grid || !res || (edge && !pad))
    {
        free(grid);
        free(res);
        free(pad);
        return 3;
    }
    src = map;
    for (a = 0; a < 3; a++)
        sd[a] = d[a];
    if (edge)
    {
        i = 0;
        for (a = 0; a < 3; a++)
            sd[a] = d[a] + 2;
        for (z = 0; z < sd[2]; z++)
        {
            const int cz = (z < 1) ? 0 : ((z > d[2]) ? d[2] - 1 : z - 1);

            for (y = 0; y < sd[1]; y++)
            {
                const int cy = (y < 1) ? 0 : ((y > d[1]) ? d[1] - 1 : y - 1);
                const float *row = map + ((size_t)cz * d[1] + cy) * d[0];

                pad[i++] = row[0];
                memcpy(pad + i, row, sizeof(float) * (size_t)d[0]);
                i += (size_t)d[0];
                pad[i++] = row[d[0] - 1];
            }
        }
        src = pad;
    }
    /* positions for bspline_sample(): -1 and 1 are the centres of the first
       and the last voxel */
    i = 0;
    for (z = 0; z < od[2]; z++)
    {
        const float gz = part_grid(st0[2] + sp[2] * z, d[2], edge);

        for (y = 0; y < od[1]; y++)
        {
            const float gy = part_grid(st0[1] + sp[1] * y, d[1], edge);

            for (x = 0; x < od[0]; x++, i++)
            {
                grid[3 * i] = part_grid(st0[0] + sp[0] * x, d[0], edge);
                grid[3 * i + 1] = gy;
                grid[3 * i + 2] = gz;
            }
        }
    }
    bspline_sample(src, sd, grid, np, res, 1, 1, 0, 0.0f);
    free(grid);
    free(pad);
    for (i = 0; i < np; i++)
    {
        if (!(res[i] >= smin))
            res[i] = smin;
        else if (res[i] > smax)
            res[i] = smax;
    }
    for (a = 0; a < 3; a++)
    {
        odims[a] = od[a];
        start[a] = st0[a];
        step[a] = sp[a];
    }
    *out = res;
    return 0;
}

/**
 * \brief Resample a hemisphere map from another grid onto isotropic voxels
 *        along the axes of an image, cropped to its content.
 *
 * CAT_PartitionResample() for a map that does not lie on the grid of the
 * image but on one that a matrix relates to it, such as the working grid of
 * the segmentation (CAT_SegmentGrid.h): the target lattice has voxels of vox
 * mm whose outer edges are those of the image, and the output is the part of
 * it around the voxels above 1, islands left out, with border mm to spare.
 * Quadratic B-spline, limited to the range of the map; outside the grid of the
 * map the result is its smallest value.
 *
 * \param map       (in)  hemisphere map, x fastest; every voxel finite
 * \param mdims     (in)  its dimensions, each at least 2, at most INT_MAX
 *                        voxels in all
 * \param i2m       (in)  row-major 4x4 matrix from a voxel of the image to
 *                        one of the map (0-based)
 * \param m2i       (in)  its inverse
 * \param dims      (in)  dimensions of the image
 * \param voxelsize (in)  voxel size of the image in mm (finite, > 0)
 * \param vox       (in)  voxel size of the output in mm (finite, >= 0); 0: the
 *                        grid of the image, not cropped
 * \param border    (in)  margin around the content in mm (finite, >= 0)
 * \param out       (out) the resampled map, allocated here; free() it
 * \param odims     (out) its dimensions
 * \param start     (out) position of its first voxel in voxels of the image,
 *                        counted from 0
 * \param step      (out) size of its voxels in voxels of the image
 * \return as CAT_PartitionResample(); 2 also if the content lies outside the
 *         image
 */
int CAT_PartitionReslice(const float *map, const int mdims[3], const double i2m[16],
                         const double m2i[16], const int dims[3], const double voxelsize[3],
                         double vox, double border, float **out, int odims[3], double start[3],
                         double step[3])
{
    int lo[3], hi[3], d[3], od[3], x, y, z, a;
    double st0[3], sp[3], cmin[3], cmax[3], total = 1.0;
    size_t np, i, nall = 0;
    float *grid, *res, smin, smax;

    if (!map || !mdims || !i2m || !m2i || !dims || !voxelsize || !out || !odims || !start ||
        !step || !isfinite(vox) || !(vox >= 0.0) || !isfinite(border) || !(border >= 0.0))
        return 1;
    for (a = 0; a < 16; a++)
        if (!isfinite(i2m[a]) || !isfinite(m2i[a]))
            return 1;
    for (a = 0; a < 3; a++)
    {
        if (mdims[a] < 2 || dims[a] < 1 || !isfinite(voxelsize[a]) || !(voxelsize[a] > 0.0))
            return 1;
        d[a] = mdims[a];
        cmin[a] = HUGE_VAL;
        cmax[a] = -HUGE_VAL;
    }
    if ((double)d[0] * (double)d[1] * (double)d[2] > (double)INT_MAX)
        return 1;

    a = part_content(map, d, &smin, &smax, &nall, lo, hi);
    if (a)
        return a;
    box_without_islands(map, d, nall, lo, hi);

    /* where that content lies on the image: voxel by voxel, since the axes of
       the two grids may be oblique to each other */
    if (vox > 0.0)
    {
        for (z = lo[2]; z <= hi[2]; z++)
        {
            for (y = lo[1]; y <= hi[1]; y++)
            {
                const float *row = map + ((size_t)z * d[1] + y) * d[0];

                for (x = lo[0]; x <= hi[0]; x++)
                {
                    if (!(row[x] > 1.0f))
                        continue;
                    for (a = 0; a < 3; a++)
                    {
                        const double p = m2i[4 * a] * x + m2i[4 * a + 1] * y +
                                         m2i[4 * a + 2] * z + m2i[4 * a + 3];

                        if (p < cmin[a])
                            cmin[a] = p;
                        if (p > cmax[a])
                            cmax[a] = p;
                    }
                }
            }
        }
    }
    for (a = 0; a < 3; a++)
    {
        const double s = (vox > 0.0) ? vox / voxelsize[a] : 1.0;
        const double origin = (s - 1.0) / 2.0;
        const double full = dims[a] / s;
        double nfull, j0 = 0.0, j1;

        if (!isfinite(s) || !(s > 0.0) || !isfinite(full))
            return 1;
        nfull = ceil(full - PART_LATTICE_TOL * full);
        if (!(nfull >= 1.0))
            nfull = 1.0;
        j1 = nfull - 1.0;
        if (vox > 0.0)
        {
            j0 = floor((cmin[a] - border / voxelsize[a] - origin) / s);
            j1 = ceil((cmax[a] + border / voxelsize[a] - origin) / s);
            if (!(j0 <= nfull - 1.0) || !(j1 >= 0.0))
                return 2;
            if (j0 < 0.0)
                j0 = 0.0;
            if (j1 > nfull - 1.0)
                j1 = nfull - 1.0;
        }
        if (j1 - j0 + 1.0 > (double)CAT_PART_RESAMPLE_MAX_DIM)
            return 1;
        od[a] = (int)(j1 - j0 + 1.0);
        sp[a] = s;
        st0[a] = origin + s * j0;
        total *= (double)od[a];
    }
    if (total > (double)CAT_PART_RESAMPLE_MAX)
        return 1;
    np = (size_t)od[0] * od[1] * od[2];

    grid = (float *)malloc(sizeof(float) * 3 * np);
    res = (float *)malloc(sizeof(float) * np);
    if (!grid || !res)
    {
        free(grid);
        free(res);
        return 3;
    }
    i = 0;
    for (z = 0; z < od[2]; z++)
    {
        for (y = 0; y < od[1]; y++)
        {
            for (x = 0; x < od[0]; x++, i++)
            {
                const double q[3] = {st0[0] + sp[0] * x, st0[1] + sp[1] * y, st0[2] + sp[2] * z};

                for (a = 0; a < 3; a++)
                    grid[3 * i + a] = part_grid(i2m[4 * a] * q[0] + i2m[4 * a + 1] * q[1] +
                                                i2m[4 * a + 2] * q[2] + i2m[4 * a + 3], d[a], 0);
            }
        }
    }
    bspline_sample(map, d, grid, np, res, 1, 1, 0, 0.0f);
    free(grid);
    for (i = 0; i < np; i++)
    {
        if (!(res[i] >= smin))
            res[i] = smin;
        else if (res[i] > smax)
            res[i] = smax;
    }
    for (a = 0; a < 3; a++)
    {
        odims[a] = od[a];
        start[a] = st0[a];
        step[a] = sp[a];
    }
    *out = res;
    return 0;
}
