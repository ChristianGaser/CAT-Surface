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

/* number of one-voxel steps of a length */
static int
part_steps(double mm, double vx)
{
    int s;

    if (!(mm > 0.0))
        return 0;
    s = (int)floor(mm / vx + 0.5);
    return (s < 1) ? 1 : s;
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
 * \brief Set the options of CAT_Partition() to their defaults.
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
 * \param label     (in)  label map, x fastest: 0 background, 1 CSF, 2 GM,
 *                        3 WM
 * \param roles     (in)  CAT_PART_* per voxel
 * \param dims      (in)  {nx, ny, nz}
 * \param voxelsize (in)  voxel size in mm
 * \param options   (in)  options; NULL: the defaults
 * \param lh        (out) left hemisphere map, values 1 to 3; NULL to skip
 * \param rh        (out) right hemisphere map; NULL to skip
 * \param parts     (out) CAT_PART_OUT_* per voxel; NULL to skip
 * \param res       (out) volumes and Euler numbers; NULL to skip
 * \return 0 on success, 1 for invalid arguments, 2 if the atlas names no
 *         hemisphere or nothing is left of the hemispheres
 */
int CAT_Partition(const float *label, const unsigned short *roles, const int dims[3],
                  const double voxelsize[3], const CAT_PartitionOptions *options, float *lh,
                  float *rh, unsigned char *parts, CAT_PartitionResult *res)
{
    CAT_PartitionOptions opt;
    CAT_PartitionResult r;
    unsigned char *G, *A, *B, *T, *U, *E, *Q, *W, *V;
    float *L, *R;
    size_t n, i, nleft = 0, nright = 0, nmask = 0;
    double vx, voxml;
    int d[3], n_atlas, n_cortex, n_open, n_dil, n_close, n_excl, n_bs, n_fill, n_vent, n_keep;
    int n_mclose, n_mopen, n_mdil;

    if (!label || !roles || !dims || !voxelsize || dims[0] < 1 || dims[1] < 1 || dims[2] < 1 ||
        !(voxelsize[0] > 0.0) || !(voxelsize[1] > 0.0) || !(voxelsize[2] > 0.0))
        return 1;
    if (options)
        opt = *options;
    else
        CAT_PartitionOptionsInit(&opt);

    d[0] = dims[0];
    d[1] = dims[1];
    d[2] = dims[2];
    n = (size_t)d[0] * d[1] * d[2];
    vx = (voxelsize[0] + voxelsize[1] + voxelsize[2]) / 3.0;
    voxml = voxelsize[0] * voxelsize[1] * voxelsize[2] / 1000.0;
    memset(&r, 0, sizeof(r));

    n_atlas = part_steps(opt.atlas_margin, vx);
    n_cortex = part_steps(opt.cortex_margin, vx);
    n_open = part_steps(opt.side_open, vx);
    n_dil = part_steps(opt.side_dilate, vx);
    n_close = part_steps(opt.side_close, vx);
    n_excl = part_steps(opt.exclude_margin, vx);
    n_bs = part_steps(opt.brainstem_reach, vx);
    n_fill = part_steps(opt.fill_reach, vx);
    n_vent = part_steps(opt.ventricle_reach, vx);
    n_keep = part_steps(opt.keepout_margin, vx);
    n_mclose = part_steps(opt.mask_close, vx);
    n_mopen = part_steps(opt.mask_open, vx);
    n_mdil = part_steps(opt.mask_dilate, vx);

    for (i = 0; i < n; i++)
    {
        nleft += (roles[i] & CAT_PART_LEFT) != 0;
        nright += (roles[i] & CAT_PART_RIGHT) != 0;
    }
    if (nleft < 1 || nright < 1)
        return 2;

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
    morph_box(A, A, d, n_open, MORPH_BOX_CLOSE);
    morph_box(A, T, d, n_dil, MORPH_BOX_DILATE);
    morph_box(B, U, d, n_dil, MORPH_BOX_DILATE);
    for (i = 0; i < n; i++)
    {
        const unsigned char l = T[i] && !B[i], rr = U[i] && !A[i];

        T[i] = l;
        U[i] = rr;
    }
    morph_box(T, A, d, n_close, MORPH_BOX_CLOSE);
    for (i = 0; i < n; i++)
        A[i] = A[i] && !U[i];
    morph_box(U, B, d, n_close, MORPH_BOX_CLOSE);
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
    morph_box(T, T, d, n_mclose, MORPH_BOX_CLOSE);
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
            nmask++;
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
                                       (W[i] ? CAT_PART_OUT_FILL : 0) |
                                       (V[i] ? CAT_PART_OUT_VENTRICLE : 0) |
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
        printf("Partition: steps of %.3g mm: sides %d/%d/%d, cortex %d, fill %d, ventricle %d, "
               "brainstem %d\n",
               vx, n_open, n_dil, n_close, n_cortex, n_fill, n_vent, n_bs);
        printf("Partition: filled %.1f ml (%.1f ml of it grey matter), ventricle fill %.1f ml, "
               "guard %.1f ml\n",
               r.fill_ml, r.fill_gm_ml, r.ventricle_ml, r.guard_ml);
        printf("Partition: removed %.1f ml of tissue, %.1f ml outside the mask\n", r.exclude_ml,
               r.island_ml);
        printf("Partition: lh GM %.1f ml, WM %.1f ml, Euler %ld; rh GM %.1f ml, WM %.1f ml, "
               "Euler %ld\n",
               r.gm_ml[0], r.wm_ml[0], r.euler[0], r.gm_ml[1], r.wm_ml[1], r.euler[1]);
    }
    if (res)
        *res = r;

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
    return (nmask < 1) ? 2 : 0;
}

/*
 * Narrow the box lo..hi around the content of a hemisphere map (the nall
 * voxels above 1) to its 26-connected parts of at least CAT_PART_CROP_ISLAND
 * of that content.  The side that is "not left" collects stray voxels of the
 * other one -- 12 to 40 islands and 0.03 to 0.12 ml per map on real brains --
 * which lie outside the surface but widened the box by up to 23%.  A
 * hemisphere in two parts keeps both.  The parts are labelled inside the box
 * of the content, a fifth of a head volume.  Without memory for that, or
 * if no part is large enough, the box stays as it is.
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

/**
 * \brief Resample a hemisphere map onto isotropic voxels, cropped to its
 *        content.
 *
 * The target lattice has voxels of vox mm whose outer edges coincide with
 * those of the source volume; the output is the part of it around the voxels
 * above 1, with border mm to spare.  26-connected islands of such voxels
 * below CAT_PART_CROP_ISLAND of all of them do not count: they are no part
 * of the surface, and the box follows the hemisphere.
 * Quadratic B-spline interpolation, limited to the range of the source.
 *
 * \param map       (in)  hemisphere map, x fastest
 * \param dims      (in)  {nx, ny, nz}, each at least 2
 * \param voxelsize (in)  voxel size in mm
 * \param vox       (in)  voxel size of the output in mm (> 0)
 * \param border    (in)  margin around the content in mm (>= 0)
 * \param out       (out) the resampled map, allocated here; free() it
 * \param odims     (out) its dimensions
 * \param start     (out) position of its first voxel in voxels of the source,
 *                        counted from 0
 * \param step      (out) size of its voxels in voxels of the source
 * \return 0 on success, 1 for invalid arguments, 2 if the map has no
 *         content, 3 if memory ran out
 */
int CAT_PartitionResample(const float *map, const int dims[3], const double voxelsize[3],
                          double vox, double border, float **out, int odims[3],
                          double start[3], double step[3])
{
    int lo[3], hi[3], d[3], x, y, z, a;
    size_t np, i, nall = 0;
    float *grid, *res, smin, smax;

    if (!map || !dims || !voxelsize || !out || !odims || !start || !step || !(vox > 0.0) ||
        !(border >= 0.0))
        return 1;
    for (a = 0; a < 3; a++)
    {
        if (dims[a] < 2 || !(voxelsize[a] > 0.0))
            return 1;
        d[a] = dims[a];
        lo[a] = dims[a];
        hi[a] = -1;
    }

    /* the content and the range of the source */
    smin = smax = map[0];
    i = 0;
    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++, i++)
            {
                const float v = map[i];

                if (v < smin)
                    smin = v;
                if (v > smax)
                    smax = v;
                if (v > 1.0f)
                {
                    nall++;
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
    if (hi[0] < 0)
        return 2;
    box_without_islands(map, d, nall, lo, hi);

    /* the box on the target lattice: voxel j lies at origin + step * j */
    np = 1;
    for (a = 0; a < 3; a++)
    {
        const double origin = (vox / voxelsize[a] - 1.0) / 2.0;
        const int nfull = (int)ceil(d[a] * voxelsize[a] / vox - 1e-9);
        int j0, j1;

        step[a] = vox / voxelsize[a];
        j0 = (int)floor((lo[a] - border / voxelsize[a] - origin) / step[a]);
        j1 = (int)ceil((hi[a] + border / voxelsize[a] - origin) / step[a]);
        if (j0 < 0)
            j0 = 0;
        if (j1 > nfull - 1)
            j1 = nfull - 1;
        if (j1 < j0)
            j1 = j0;
        odims[a] = j1 - j0 + 1;
        start[a] = origin + step[a] * j0;
        np *= (size_t)odims[a];
    }

    grid = (float *)malloc(sizeof(float) * 3 * np);
    res = (float *)malloc(sizeof(float) * np);
    if (!grid || !res)
    {
        free(grid);
        free(res);
        return 3;
    }
    /* positions for bspline_sample(): -1 and 1 are the centres of the first
       and the last voxel */
    i = 0;
    for (z = 0; z < odims[2]; z++)
    {
        const float gz = (float)(2.0 * (start[2] + step[2] * z) / (d[2] - 1) - 1.0);

        for (y = 0; y < odims[1]; y++)
        {
            const float gy = (float)(2.0 * (start[1] + step[1] * y) / (d[1] - 1) - 1.0);

            for (x = 0; x < odims[0]; x++, i++)
            {
                grid[3 * i] = (float)(2.0 * (start[0] + step[0] * x) / (d[0] - 1) - 1.0);
                grid[3 * i + 1] = gy;
                grid[3 * i + 2] = gz;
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
    *out = res;
    return 0;
}
