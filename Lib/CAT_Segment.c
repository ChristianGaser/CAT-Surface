/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Tissue segmentation of a T1-weighted image as one chain: unified
 * segmentation, local adaptive segmentation, AMAP and the partition into
 * hemispheres.  See CAT_Segment.h.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>

#include "CAT_Segment.h"
#include "CAT_Amap.h"
#include "CAT_BrainNet.h"
#include "CAT_NoncorticalGm.h"
#include "CAT_Nlm.h"
#include "CAT_SegmentGrid.h"
#include "CAT_SegmentIO.h"
#include "CAT_Vol.h"

/* Wall-clock seconds, for the timings that are reported. */
static double
wall_time(void)
{
    struct timeval tv;

    gettimeofday(&tv, NULL);
    return (double)tv.tv_sec + 1e-6 * (double)tv.tv_usec;
}

/**
 * \brief Set the default options of CAT_SegmentAmap().
 *
 * \param opt (out) options
 */
void CAT_SegmentAmapOptionsInit(CAT_SegmentAmapOpts *opt)
{
    opt->n_iters = 50; /* a limit: Amap()'s own stop rule ends earlier (7 on IXI199) */
    opt->sub = 64;     /* as CAT12 (cat_main_amap1639.m) */
    opt->mrf = 0.0;
    opt->n_iters_icm = 50;
    opt->limit = 1;
    opt->verbose = 0;
}

/**
 * \brief Set the default options of CAT_Segment(): those of every stage.
 *
 * \param opt (out) options
 */
void CAT_SegmentOptionsInit(CAT_SegmentOpts *opt)
{
    CAT_UnifiedSegOptionsInit(&opt->uniseg);
    /* T1Prep's setting (UNIFIED_SETTINGS in unified_seg.py): every option in
       which it differs from the defaults of the unified segmentation, and
       those it names so that they cannot move */
    opt->uniseg.samp = 2.0;
    opt->uniseg.biasfwhm = 45.0;
    opt->uniseg.bias_levels = 2;
    opt->uniseg.sanlm = 0;
    opt->uniseg.ornlm = 0;
    opt->uniseg.est_noise = 0.0;
    opt->uniseg.cleanup = 3;
    opt->uniseg.pve_gm_vote = 1;
    opt->uniseg.pve_mrf = -1.0;
    opt->uniseg.shoot.regstr = 1.0;
    opt->uniseg.shoot.step_control = 1;
    opt->grid = 0.5;
    opt->net = NULL;
    opt->denoise = 1;
    opt->dura = 1;
    opt->noncortical_gm = 1;
    opt->vessels = 1;
    CAT_LasOptionsInit(&opt->las);
    opt->amap = 0;
    CAT_SegmentAmapOptionsInit(&opt->amap_opts);
    CAT_PartitionOptionsInit(&opt->part);
    opt->vox = 0.5;
    opt->border = 3.0;
    opt->verbose = 0;
}

/**
 * \brief Release what CAT_Segment() allocated inside a result.
 *
 * \param res (in/out) result; NULL is ignored
 */
void CAT_SegmentResultFree(CAT_SegmentResult *res)
{
    if (!res)
        return;
    CAT_UnifiedSegResultFree(&res->uniseg);
    free(res->lh.map);
    free(res->rh.map);
    res->lh.map = NULL;
    res->rh.map = NULL;
}

/* The fractions of CSF, GM and WM a label says: below 1 the rest is no
   brain, between 1 and 2 CSF and GM, between 2 and 3 GM and WM. */
static void
label_fractions(double l, double f[3])
{
    f[0] = f[1] = f[2] = 0.0;
    if (!(l > 0.0))
        return;
    if (l <= 1.0)
        f[0] = l;
    else if (l <= 2.0)
    {
        f[0] = 2.0 - l;
        f[1] = l - 1.0;
    }
    else
    {
        f[2] = (l < 3.0) ? l - 2.0 : 1.0;
        f[1] = 1.0 - f[2];
    }
}

/**
 * \brief AMAP segmentation of a normalised image from an initial label map,
 *        as CAT12 runs it after LAS (cat_main_amap1639.m).
 *
 * The brain is where the initial label is at least 0.5.  Amap() runs on its
 * bounding box with a margin of one voxel, from the rounded labels, with
 * partial volumes.  The label of a mixed voxel is computed here, in double
 * and stored in single precision, the way Pve5() computes it in 255 steps:
 * by the position of its intensity between the means of the two tissues.  With opt->limit the initial label stays
 * wherever it holds no grey or white matter.  A brain voxel without data
 * (not finite, or not above 0) takes no part and keeps its initial label.
 *
 * Amap() ends the process if it cannot allocate its lattice; 2 is returned
 * for the buffers of this function only.
 *
 * \param src       (in)  normalised image, x fastest
 * \param label0    (in)  initial label map: 0 background, 1 CSF, 2 GM, 3 WM,
 *                        partial volumes in between
 * \param dims      (in)  {nx, ny, nz}
 * \param voxelsize (in)  voxel size in mm
 * \param opt_in    (in)  options; NULL: the defaults
 * \param label     (out) label map; may be label0 itself
 * \param prob      (out) optional (NULL): 3 volumes, the fractions of GM, WM
 *                        and CSF times 255, from the label map
 * \param mean      (out) optional (NULL): intensity of pure CSF, GM and WM
 * \param changed_ml (out) optional (NULL): volume in ml whose rounded label
 *                        differs from that of label0
 * \param limited_ml (out) optional (NULL): volume in ml AMAP called grey or
 *                        white matter that opt->limit left as it was
 * \return 0 on success, 1 for invalid arguments, 2 if memory ran out, 3 if a
 *         tissue has no voxels in the initial label map or the estimation
 *         failed
 */
int CAT_SegmentAmap(const float *src, const float *label0, const int dims[3],
                    const double voxelsize[3], const CAT_SegmentAmapOpts *opt_in,
                    float *label, unsigned char *prob, double mean[3], double *changed_ml,
                    double *limited_ml)
{
    CAT_SegmentAmapOpts opt;
    float *csrc = NULL;
    unsigned char *clab = NULL, *cprob = NULL;
    double m5[MAX_NC], vs[3], mc, mg, mw, voxvol, n_changed = 0.0, n_limited = 0.0;
    int lo[3], hi[3], cd[3], x, y, z, k, rc;
    size_t n, cn, count[3] = {0, 0, 0};

    if (!src || !label0 || !dims || !voxelsize || !label)
        return 1;
    if (opt_in)
        opt = *opt_in;
    else
        CAT_SegmentAmapOptionsInit(&opt);
    if (dims[0] < 1 || dims[1] < 1 || dims[2] < 1 || !(voxelsize[0] > 0.0) ||
        !(voxelsize[1] > 0.0) || !(voxelsize[2] > 0.0) || opt.n_iters < 1 || opt.sub < 1 ||
        !(opt.mrf >= 0.0) || opt.n_iters_icm < 0)
        return 1;
    n = (size_t)dims[0] * dims[1] * dims[2];
    voxvol = voxelsize[0] * voxelsize[1] * voxelsize[2] / 1000.0;

    /* the bounding box of the brain */
    for (k = 0; k < 3; k++)
    {
        lo[k] = dims[k];
        hi[k] = -1;
    }
    for (z = 0; z < dims[2]; z++)
        for (y = 0; y < dims[1]; y++)
        {
            const float *row = label0 + ((size_t)z * dims[1] + y) * dims[0];

            for (x = 0; x < dims[0]; x++)
                if (row[x] >= 0.5f && isfinite(row[x]))
                {
                    if (x < lo[0]) lo[0] = x;
                    if (x > hi[0]) hi[0] = x;
                    if (y < lo[1]) lo[1] = y;
                    if (y > hi[1]) hi[1] = y;
                    if (z < lo[2]) lo[2] = z;
                    if (z > hi[2]) hi[2] = z;
                }
        }
    if (hi[0] < 0)
        return 3;
    for (k = 0; k < 3; k++)
    {
        lo[k] -= 1; /* the margin lies outside the volume where the brain touches its border */
        cd[k] = hi[k] - lo[k] + 2;
        vs[k] = voxelsize[k];
    }
    cn = (size_t)cd[0] * cd[1] * cd[2];

    csrc = (float *)calloc(cn, sizeof(float));
    clab = (unsigned char *)calloc(cn, 1);
    cprob = (unsigned char *)malloc(5 * cn); /* Amap() keeps five classes with partial volumes */
    if (!csrc || !clab || !cprob)
    {
        free(csrc);
        free(clab);
        free(cprob);
        return 2;
    }

    /* image and initial classes inside the box; a brain voxel without data
       stays class 0, takes no part and keeps its initial label */
    for (z = 1; z < cd[2] - 1; z++)
        for (y = 1; y < cd[1] - 1; y++)
        {
            const size_t ci = ((size_t)z * cd[1] + y) * cd[0];
            const size_t vi = ((size_t)(z + lo[2]) * dims[1] + (size_t)(y + lo[1])) * dims[0];

            for (x = 1; x < cd[0] - 1; x++)
            {
                const size_t vx = vi + (size_t)(x + lo[0]);
                const float l = label0[vx], v = src[vx];

                if (l >= 0.5f && isfinite(l) && isfinite(v) && v > 0.0f)
                {
                    int c = (int)floor((double)l + 0.5);

                    if (c < 1) c = 1;
                    if (c > 3) c = 3;
                    csrc[ci + x] = v;
                    clab[ci + x] = (unsigned char)c;
                    count[c - 1]++;
                }
            }
        }
    if (!count[0] || !count[1] || !count[2])
    {
        free(csrc);
        free(clab);
        free(cprob);
        return 3;
    }

    for (k = 0; k < MAX_NC; k++)
        m5[k] = 0.0;
    rc = Amap(csrc, clab, cprob, m5, 3, opt.n_iters, opt.sub, cd, 1, opt.mrf, vs,
              opt.n_iters_icm, opt.verbose, 0, NULL, 0);
    free(cprob);
    mc = m5[CSFLABEL - 1];
    mg = m5[GMLABEL - 1];
    mw = m5[WMLABEL - 1];
    /* Amap() leaves the mean of a tissue at 0 if no voxel ends as that tissue */
    if (rc || !isfinite(mc) || !isfinite(mg) || !isfinite(mw) || !(mc > 0.0) || !(mc < mg) ||
        !(mg < mw))
    {
        free(csrc);
        free(clab);
        return 3;
    }
    if (mean)
    {
        mean[0] = mc;
        mean[1] = mg;
        mean[2] = mw;
    }
    if (opt.verbose)
        printf("AMAP: CSF %.4f  GM %.4f  WM %.4f\n", mc, mg, mw);

    /* the label map */
    for (z = 0; z < dims[2]; z++)
        for (y = 0; y < dims[1]; y++)
        {
            const int cz = z - lo[2], cy = y - lo[1];
            const int inside = cz >= 1 && cz < cd[2] - 1 && cy >= 1 && cy < cd[1] - 1;
            const size_t vi = ((size_t)z * dims[1] + y) * dims[0];
            const size_t ci = inside ? ((size_t)cz * cd[1] + cy) * cd[0] : 0;

            for (x = 0; x < dims[0]; x++)
            {
                const float l0 = isfinite(label0[vi + x]) ? label0[vi + x] : 0.0f;
                const int cx = x - lo[0];
                float out;

                if (l0 >= 0.5f && inside && cx >= 1 && cx < cd[0] - 1 && clab[ci + cx])
                {
                    const double v = (double)csrc[ci + cx];
                    double a = 1.0, w;

                    switch (clab[ci + cx])
                    {
                    case CSFLABEL:
                        a = 1.0;
                        break;
                    case GMLABEL:
                        a = 2.0;
                        break;
                    case WMLABEL:
                        a = 3.0;
                        break;
                    case GMCSFLABEL:
                        w = (v - mc) / (mg - mc);
                        a = 1.0 + ((w < 0.0) ? 0.0 : ((w > 1.0) ? 1.0 : w));
                        break;
                    case WMGMLABEL:
                        w = (v - mg) / (mw - mg);
                        a = 2.0 + ((w < 0.0) ? 0.0 : ((w > 1.0) ? 1.0 : w));
                        break;
                    default:
                        break;
                    }
                    if (opt.limit && l0 <= (float)CAT_SEGMENT_NO_TISSUE)
                    {
                        out = l0;
                        if (a >= 1.5)
                            n_limited += 1.0;
                    }
                    else
                        out = (float)a;
                }
                else if (l0 >= 0.5f)
                    out = l0; /* no data: nothing to replace the initial label with */
                else
                    out = opt.limit ? l0 : 0.0f;

                if (floor((double)out + 0.5) != floor((double)l0 + 0.5))
                    n_changed += 1.0;
                label[vi + x] = out;
            }
        }
    free(csrc);
    free(clab);

    if (prob)
    {
        size_t i;

        for (i = 0; i < n; i++)
        {
            double f[3];

            label_fractions((double)label[i], f);
            prob[i] = (unsigned char)floor(255.0 * f[1] + 0.5);
            prob[n + i] = (unsigned char)floor(255.0 * f[2] + 0.5);
            prob[2 * n + i] = (unsigned char)floor(255.0 * f[0] + 0.5);
        }
    }
    if (changed_ml)
        *changed_ml = n_changed * voxvol;
    if (limited_ml)
        *limited_ml = n_limited * voxvol;
    return 0;
}

static int affine_inverse(const double m[16], double inv[16]);

/* An atlas on the grid of the image, through the positions in mm, and its
   roles added.  guard: the roles of the guard atlas instead of the aseg ones,
   and region, optional (NULL), where grey matter is none by that atlas.
   Returns 0, or 2 if memory ran out. */
static int
add_roles(const unsigned short *atlas, const int adims[3], const double world2vox[16],
          const float *mm, size_t n, int guard, unsigned short *roles, unsigned char *region)
{
    unsigned short *a = (unsigned short *)malloc(sizeof(unsigned short) * n);

    if (!a)
        return 2;
    CAT_PartitionAtlasToImage(atlas, adims, world2vox, mm, n, a);
    if (guard)
        CAT_PartitionRolesNmm(a, n, roles);
    else
        CAT_PartitionRolesAseg(a, n, roles);
    if (region)
        CAT_NoncorticalGmRegion(a, n, region);
    free(a);
    return 0;
}

/* The grey and white matter of the fractions pve6 goes to the CSF where gone is
   set; moved: how much of the two, in voxels. */
static void
fractions_to_csf(const unsigned char *gone, size_t n, unsigned char *pve6, double moved[2])
{
    size_t i;
    int k;

    for (i = 0; i < n; i++)
    {
        int csf = pve6[2 * n + i];

        if (!gone[i])
            continue;
        for (k = 0; k < 2; k++)
        {
            moved[k] += pve6[k * n + i] / 255.0;
            csf += pve6[k * n + i];
            pve6[k * n + i] = 0;
        }
        pve6[2 * n + i] = (unsigned char)(csf < 255 ? csf : 255);
    }
}

/* Strips of dura and veins at the skull that the label map calls white matter
   become CSF, in the cerebrum as the roles say it.  mm: the positions in
   template space; pve6: optional (NULL), the fractions, which follow.  moved:
   the GM and WM that went from them to the CSF, in voxels.  The return value
   is that of CAT_DuraRemove(). */
static int
remove_dura(float *lab, const float *cor, const float *mm, const unsigned char *mask,
            const unsigned short *roles, const int dims[3], const double vox[3],
            const CAT_SegmentPriors *priors, unsigned char *pve6, double moved[2],
            CAT_DuraResult *res)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    unsigned char *region = (unsigned char *)malloc(n), *gone = (unsigned char *)malloc(n);
    double w2v[16];
    size_t i;
    int rc;

    if (!region || !gone)
        rc = 2;
    else if (affine_inverse(priors->tmat, w2v))
        rc = 1;
    else
    {
        for (i = 0; i < n; i++)
            region[i] = (roles[i] & (CAT_PART_LEFT | CAT_PART_RIGHT))           ? 1
                        : (roles[i] & (CAT_PART_EXCLUDE | CAT_PART_BRAINSTEM)) ? 2
                                                                               : 0;
        rc = CAT_DuraRemove(lab, cor, mm, mask, region, dims, vox,
                            priors->templates[CAT_SHOOT_NTEMPLATES - 1], priors->tdims, w2v, gone,
                            res);
    }
    if (!rc && pve6)
        fractions_to_csf(gone, n, pve6, moved);
    free(region);
    free(gone);
    return rc;
}

/* Blood vessels that the label map calls grey or white matter become CSF: in
   the label map, the locally normalised image las and the fractions pve6.
   atlas: the vessel atlas on this grid; mask: optional (NULL), voxels where it
   is zero stay; moved as in remove_dura(). */
static int
remove_vessels(float *lab, float *las, const float *atlas, const unsigned char *mask,
               const int dims[3], const double vox[3], unsigned char *pve6, double moved[2],
               CAT_VesselResult *res)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    unsigned char *gone = (unsigned char *)malloc(n);
    size_t i;
    int rc = gone ? CAT_Vessels(las, lab, atlas, dims, vox, gone, res) : 2;

    for (i = 0; !rc && i < n; i++)
    {
        gone[i] = gone[i] && (!mask || mask[i]);
        if (gone[i])
        {
            lab[i] = 1.0f;
            las[i] = fminf(las[i], 1.0f / 3.0f);
        }
    }
    if (!rc && pve6)
        fractions_to_csf(gone, n, pve6, moved);
    free(gone);
    return rc;
}

/* The rim of dura leaves the brain: label map and bias-corrected image become 0
   there. */
static int
remove_dura_rim(float *lab, float *cor, const int dims[3], const double vox[3],
                CAT_DuraRimResult *res)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    unsigned char *rim = (unsigned char *)malloc(n);
    size_t i;
    int rc = rim ? CAT_DuraRim(cor, lab, dims, vox, rim, res) : 2;

    for (i = 0; !rc && i < n; i++)
        if (rim[i])
            lab[i] = cor[i] = 0.0f;
    free(rim);
    return rc;
}

/* Grey matter that is a partial volume of white matter and CSF goes to them by
   halves: in the fractions and in the volumes of res, not in the label map,
   which would stay the same. */
static int
split_noncortical_gm(const float *lab, const unsigned char *region, const int dims[3],
                     const double vox[3], unsigned char *pve, CAT_SegmentResult *res)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    const double voxvol = vox[0] * vox[1] * vox[2] / 1000.0;
    unsigned char *mask = (unsigned char *)malloc(n);
    double gm = 0.0;
    size_t i;
    int rc = mask ? CAT_NoncorticalGm(lab, region, dims, vox, mask, &res->noncortical_gm_ml) : 2;

    for (i = 0; !rc && i < n; i++)
        if (mask[i])
        {
            const int half = pve[i] / 2;
            double f[3];

            label_fractions((double)lab[i], f);
            gm += f[1];
            pve[n + i] = (unsigned char)(pve[n + i] + half);
            pve[2 * n + i] = (unsigned char)(pve[2 * n + i] + pve[i] - half);
            pve[i] = 0;
        }
    free(mask);
    res->uniseg.pve_volume[0] -= gm * voxvol;
    res->uniseg.pve_volume[1] += 0.5 * gm * voxvol;
    res->uniseg.pve_volume[2] += 0.5 * gm * voxvol;
    return rc;
}

/* Whether an atlas, in its own space, holds labels of both hemispheres in
   FreeSurfer's aseg numbering.  An atlas with another numbering fails the
   partition, and this says so before the unified segmentation has run. */
static int
atlas_names_sides(const unsigned short *atlas, const int adims[3])
{
    const size_t an = (size_t)adims[0] * adims[1] * adims[2];
    unsigned short roles[1024];
    size_t i, j, m;
    int left = 0, right = 0;

    for (i = 0; i < an && !(left && right); i += m)
    {
        m = (an - i < 1024) ? an - i : 1024;
        memset(roles, 0, sizeof(unsigned short) * m);
        CAT_PartitionRolesAseg(atlas + i, m, roles);
        for (j = 0; j < m; j++)
        {
            left |= (roles[j] & CAT_PART_LEFT) != 0;
            right |= (roles[j] & CAT_PART_RIGHT) != 0;
        }
    }
    return left && right;
}

/* A hemisphere map on voxels of vox mm, or as it is (vox 0); map is taken
   over or freed.  Returns 0, 1 if the lattice is refused, 2 if memory ran
   out, 6 if the map is empty. */
static int
finish_hemi(float *map, const int dims[3], const double voxelsize[3], double vox,
            double border, CAT_SegmentHemi *h)
{
    int k, rc;

    if (!(vox > 0.0))
    {
        h->map = map;
        for (k = 0; k < 3; k++)
        {
            h->dims[k] = dims[k];
            h->start[k] = 0.0;
            h->step[k] = 1.0;
        }
        return 0;
    }
    rc = CAT_PartitionResample(map, dims, voxelsize, vox, border, &h->map, h->dims, h->start,
                               h->step);
    free(map);
    if (rc == 3)
        return 2;
    if (rc == 1)
        return 1;
    return rc ? 6 : 0;
}

/* The codes of CAT_Segment() for those of the CAT_BrainNet functions. */
static int
net_code(int rc)
{
    return (rc == 3) ? 7 : (rc == 4) ? 8 : rc;
}

/* ... and for those of the unified segmentation and the shooting. */
static int
uniseg_code(int rc)
{
    return (rc == 2 || rc == 3) ? rc : rc ? 1 : 0;
}

/* What the unified segmentation gives, from the networks: the label map, the
   fractions of GM, WM and CSF (pve), the corrected image, the bias field and
   the deformation, all but the first optional (NULL).  src is the stripped
   brain on the working grid, affine the registration of the grid to the
   templates. */
static int
segment_networks(const float *src, const int dims[3], const double mat[16], const double vox[3],
                 const CAT_SegmentPriors *priors, const unsigned char *mask,
                 const double affine[16], const CAT_SegmentOpts *o, float *lab,
                 unsigned char *pve, float *cor, float *bias, float *y, float *iy, float *jac,
                 CAT_SegmentResult *res)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    const double voxvol = vox[0] * vox[1] * vox[2] / 1000.0;
    float *field = bias ? bias : cor;
    CAT_VolShootOpts shoot = o->uniseg.deform_shoot;
    double ml[3] = {0.0, 0.0, 0.0};
    size_t i;
    int k, rc;

    rc = CAT_BrainNetSegment(src, mask, dims, vox, 1, o->uniseg.n_threads, o->net, lab, field);
    if (rc)
        return net_code(rc);
    for (i = 0; cor && i < n; i++)
        cor[i] = isfinite(src[i]) ? src[i] * field[i] : 0.0f;
    if (o->dura)
    {
        rc = remove_dura_rim(lab, cor, dims, vox, &res->rim);
        if (rc)
            return rc;
        if (o->verbose)
            printf("Dura: %.2f ml at the edge of the brain removed%s\n", res->rim.ml,
                   res->rim.skipped ? " (not looked for: no contrast)" : "");
    }
    for (i = 0; i < n; i++)
    {
        double f[3];

        label_fractions((double)lab[i], f); /* CSF, GM, WM */
        for (k = 0; k < 3; k++)
            ml[k] += f[k] * voxvol;
        for (k = 0; pve && k < 3; k++)
            pve[k * n + i] = (unsigned char)(255.0 * f[(k + 1) % 3] + 0.5);
    }
    for (k = 0; k < 3; k++) /* GM, WM and CSF there */
        res->uniseg.volume[k] = res->uniseg.pve_volume[k] = ml[(k + 1) % 3];
    if (o->verbose)
        printf("Networks: CSF %.1f  GM %.1f  WM %.1f ml\n", ml[0], ml[1], ml[2]);
    res->net_done = 1;
    if (!y && !iy && !jac)
        return 0;
    shoot.n_threads = o->uniseg.n_threads;
    shoot.verbose = o->uniseg.verbose > 1;
    return uniseg_code(CAT_UnifiedSegDeform(
        lab, dims, mat, affine,
        priors->deform_templates[0] ? priors->deform_templates : priors->templates, priors->tdims,
        priors->tmat, &shoot, y, iy, jac, &res->uniseg.deform_shoot));
}

/* The stages of CAT_Segment() on one grid: src is the image as it is
   segmented, vox its voxel size, o the checked options.  affine: optional
   (NULL: estimated here), the registration as o->uniseg.affine_mode uses it,
   and with o->net that of this grid to the templates; bias: optional output, the
   bias field.  The hemisphere maps are resampled to o->vox, 0: they stay on this
   grid. */
static int
segment_image(const float *src, const int dims[3], const double mat[16], const double vox[3],
              const CAT_SegmentPriors *priors, const unsigned char *mask,
              const double affine[16], const CAT_SegmentOpts *o, float *label,
              unsigned char *prob, float *corrected, float *bias, float *las, float *y, float *iy,
              float *jac, CAT_SegmentResult *res)
{
    float *lab = NULL, *cor = NULL, *lasb = NULL, *iyb = NULL, *lh = NULL, *rh = NULL;
    unsigned char *pve = NULL; /* GM, WM, CSF, and three classes of the unified segmentation */
    unsigned char *region = NULL; /* where grey matter is no cortex */
    float *vessels = NULL;        /* the vessel atlas on this grid */
    unsigned short *roles = NULL;
    double voxvol, t0, t1, moved[2] = {0.0, 0.0}; /* GM and WM that became CSF */
    int k, rc, ret = 0, need_las, need_part, need_cor, need_dura, need_region, need_vessels;
    int need_pve, have_d;
    size_t n, i;

    n = (size_t)dims[0] * dims[1] * dims[2];
    voxvol = vox[0] * vox[1] * vox[2] / 1000.0;
    need_part = priors->atlas != NULL;
    need_vessels = o->vessels && need_part && priors->vessels;
    need_las = o->amap || las != NULL || need_vessels;
    need_dura = o->dura && need_part;
    need_region = o->net && o->noncortical_gm && !o->amap && need_part && priors->guard;
    need_pve = (prob || need_dura || need_region || need_vessels) && !o->amap;
    need_cor = need_las || need_dura || (o->net && o->dura);
    have_d = priors->deform_templates[0] != NULL;
    t0 = wall_time();

    lab = label ? label : (float *)malloc(sizeof(float) * n);
    cor = corrected ? corrected : (need_cor ? (float *)malloc(sizeof(float) * n) : NULL);
    if (need_pve)
        pve = (unsigned char *)malloc((size_t)(o->net ? 3 : CAT_USEG_NCLASSES) * n);
    iyb = iy ? iy : (need_part ? (float *)malloc(sizeof(float) * 3 * n) : NULL);
    if (!lab || (need_cor && !cor) || (need_pve && !pve) || (need_part && !iyb))
    {
        ret = 2;
        goto done;
    }

    /* 1. unified segmentation, or the networks */
    if (o->net)
        ret = segment_networks(src, dims, mat, vox, priors, mask, affine, o, lab, pve, cor, bias, y,
                               iyb, jac, res);
    else
        ret = uniseg_code(CAT_UnifiedSegEx(
            src, dims, mat, priors->templates, priors->tdims, priors->tmat,
            have_d ? priors->deform_templates : NULL, mask, affine, &o->uniseg, NULL, lab, pve, cor,
            bias, y, iyb, jac, &res->uniseg));
    t1 = wall_time();
    res->time_useg = t1 - t0;
    if (ret)
        goto done;

    /* the atlases on the image, now, so that the positions can go */
    if (need_part)
    {
        float *mm = iyb;
        const double *tm = priors->tmat;

        if (iy)
        {
            mm = (float *)malloc(sizeof(float) * 3 * n);
            if (!mm)
            {
                ret = 2;
                goto done;
            }
        }
        /* template voxels to mm, as CAT_VolUnifiedSeg writes -iy */
        for (i = 0; i < n; i++)
        {
            const double a = iyb[i], b = iyb[n + i], c = iyb[2 * n + i];

            for (k = 0; k < 3; k++)
                mm[k * n + i] = (float)(tm[4 * k] * a + tm[4 * k + 1] * b + tm[4 * k + 2] * c +
                                        tm[4 * k + 3]);
        }
        if (!iy)
            iyb = NULL; /* now mm, which owns it */
        roles = (unsigned short *)calloc(n, sizeof(unsigned short));
        rc = roles ? add_roles(priors->atlas, priors->adims, priors->a_world2vox, mm, n, 0, roles,
                               NULL)
                   : 2;
        if (!rc && need_region && !(region = (unsigned char *)malloc(n)))
            rc = 2;
        if (!rc && priors->guard)
            rc = add_roles(priors->guard, priors->gdims, priors->g_world2vox, mm, n, 1, roles,
                           region);
        res->time_part += wall_time() - t1;
        if (!rc && o->dura)
        {
            t1 = wall_time();
            rc = remove_dura(lab, cor, mm, mask, roles, dims, vox, priors, pve, moved, &res->dura);
            res->dura_done = !rc;
            res->time_dura = wall_time() - t1;
            if (!rc && o->verbose)
                printf("Dura: %d strips at the skull, %.2f ml of white matter and %.2f ml of "
                       "tissue became CSF\n",
                       res->dura.n_strips, res->dura.wm_ml, res->dura.tissue_ml);
        }
        if (!rc && need_vessels)
        {
            vessels = (float *)malloc(sizeof(float) * n);
            if (vessels)
                CAT_VesselAtlasToImage(priors->vessels, priors->vdims, priors->v_world2vox, mm, n,
                                       vessels);
            else
                rc = 2;
        }
        free(mm);
        if (!rc && region)
            rc = split_noncortical_gm(lab, region, dims, vox, pve, res);
        if (!rc && region && o->verbose)
            printf("Grey matter that is a partial volume of WM and CSF: %.2f ml of voxels\n",
                   res->noncortical_gm_ml);
        free(region);
        region = NULL;
        if (rc)
        {
            ret = rc;
            goto done;
        }
    }

    /* 2. local normalisation */
    if (need_las)
    {
        t1 = wall_time();
        lasb = las ? las : (float *)malloc(sizeof(float) * n);
        if (!lasb)
        {
            ret = 2;
            goto done;
        }
        if (mask)
        {
            /* What the mask takes out carries no data in this stage either:
               not finite, it is no sample and maps to 0, which AMAP reads as
               no data in turn.  The corrected image itself keeps it. */
            float *cm = (float *)malloc(sizeof(float) * n);

            if (!cm)
            {
                ret = 2;
                goto done;
            }
            for (i = 0; i < n; i++)
                cm[i] = mask[i] ? cor[i] : (float)NAN;
            rc = CAT_Las(cm, lab, NULL, dims, vox, &o->las, lasb, NULL, NULL, NULL, &res->las);
            free(cm);
        }
        else
            rc = CAT_Las(cor, lab, NULL, dims, vox, &o->las, lasb, NULL, NULL, NULL, &res->las);
        res->time_las = wall_time() - t1;
        if (rc && (rc != 2 || o->amap || las))
        {
            ret = (rc == 2) ? 4 : 1;
            goto done;
        }
        res->las_done = !rc;
        if (rc)
            fprintf(stderr, "Warning: no T1 contrast between CSF, GM and WM: blood vessels are "
                            "not removed.\n");
        else if (need_vessels)
        {
            rc = remove_vessels(lab, lasb, vessels, mask, dims, vox, pve, moved, &res->vessels);
            if (rc)
            {
                ret = rc;
                goto done;
            }
            res->vessels_done = 1;
            if (o->verbose)
                printf("Blood vessels: %.2f ml of tissue became CSF, %.2f ml of it labelled "
                       "white matter\n",
                       res->vessels.ml, res->vessels.wm_ml);
        }
        free(vessels);
        vessels = NULL;
    }
    if (cor != corrected)
    {
        free(cor);
        cor = NULL;
    }

    /* 3. AMAP */
    if (o->amap)
    {
        t1 = wall_time();
        rc = CAT_SegmentAmap(lasb, lab, dims, vox, &o->amap_opts, lab, prob, res->amap_mean,
                             &res->amap_changed_ml, &res->amap_limited_ml);
        res->time_amap = wall_time() - t1;
        if (rc)
        {
            ret = (rc == 3) ? 5 : rc;
            goto done;
        }
        res->amap_done = 1;
    }
    else if (prob)
        memcpy(prob, pve, 3 * n); /* GM, WM and CSF are the first three classes */
    if (lasb != las)
    {
        free(lasb);
        lasb = NULL;
    }
    if (o->amap)
    {
        /* AMAP's label holds two tissues at most, so it says the fractions.
           Where the limit kept the label of the unified segmentation that
           is a posterior mean, read here as two tissues as well: about
           1.7 ml of tissue counted as CSF on a 1 mm brain. */
        for (i = 0; i < n; i++)
        {
            double f[3];

            label_fractions((double)lab[i], f);
            res->volume[0] += f[0];
            res->volume[1] += f[1];
            res->volume[2] += f[2];
        }
        for (k = 0; k < 3; k++)
            res->volume[k] *= voxvol;
    }
    else
    {
        /* a posterior mean does not: a voxel that is CSF or WM reads as GM */
        res->volume[0] = res->uniseg.pve_volume[2] + (moved[0] + moved[1]) * voxvol;
        res->volume[1] = res->uniseg.pve_volume[0] - moved[0] * voxvol;
        res->volume[2] = res->uniseg.pve_volume[1] - moved[1] * voxvol;
    }

    /* 4. the hemisphere maps */
    if (need_part)
    {
        t1 = wall_time();
        lh = (float *)malloc(sizeof(float) * n);
        rh = (float *)malloc(sizeof(float) * n);
        if (!lh || !rh)
        {
            ret = 2;
            goto done;
        }
        rc = CAT_Partition(lab, roles, dims, vox, &o->part, lh, rh, NULL, &res->part);
        if (rc)
        {
            ret = (rc == 2) ? 6 : 1;
            goto done;
        }
        free(roles);
        roles = NULL;
        ret = finish_hemi(lh, dims, vox, o->vox, o->border, &res->lh);
        lh = NULL;
        if (!ret)
        {
            ret = finish_hemi(rh, dims, vox, o->vox, o->border, &res->rh);
            rh = NULL;
        }
        if (ret)
            goto done;
        res->part_done = 1;
        res->time_part += wall_time() - t1;
    }

done:
    if (lab != label)
        free(lab);
    if (cor != corrected)
        free(cor);
    if (lasb != las)
        free(lasb);
    if (iyb != iy)
        free(iyb);
    free(pve);
    free(roles);
    free(region);
    free(vessels);
    free(lh);
    free(rh);
    res->time_total = wall_time() - t0;
    if (ret)
    {
        /* nothing is left for the caller to free */
        CAT_UnifiedSegResultFree(&res->uniseg);
        free(res->lh.map);
        free(res->rh.map);
        res->lh.map = NULL;
        res->rh.map = NULL;
    }
    return ret;
}

/* The position q = M p of a point; M is a row-major 4x4 matrix */
static void
map_point(const double M[16], const double p[3], double q[3])
{
    int k;

    for (k = 0; k < 3; k++)
        q[k] = M[4 * k] * p[0] + M[4 * k + 1] * p[1] + M[4 * k + 2] * p[2] + M[4 * k + 3];
}

/* The volumes of a result in ml, times f */
static void
scale_volumes(CAT_SegmentResult *res, double f)
{
    int k;

    for (k = 0; k < CAT_USEG_NCLASSES; k++)
    {
        res->uniseg.volume[k] *= f;
        res->uniseg.pve_volume[k] *= f;
    }
    res->uniseg.pve_gm_volume *= f;
    for (k = 0; k < 3; k++)
    {
        res->las.sample_ml[k] *= f;
        res->volume[k] *= f;
    }
    res->las.region_ml *= f;
    res->rim.ml *= f;
    res->noncortical_gm_ml *= f;
    res->dura.wm_ml *= f;
    res->dura.tissue_ml *= f;
    res->vessels.ml *= f;
    res->vessels.wm_ml *= f;
    res->amap_changed_ml *= f;
    res->amap_limited_ml *= f;
    res->part.fill_ml *= f;
    res->part.fill_gm_ml *= f;
    res->part.ventricle_ml *= f;
    res->part.guard_ml *= f;
    res->part.exclude_ml *= f;
    res->part.island_ml *= f;
    for (k = 0; k < 2; k++)
    {
        res->part.wm_ml[k] *= f;
        res->part.gm_ml[k] *= f;
    }
}

/* A hemisphere map of the working grid onto voxels of vox mm along the axes
   of the image; the return value is that of finish_hemi(). */
static int
reslice_hemi(CAT_SegmentHemi *h, const int gdims[3], const double i2g[16], const double g2i[16],
             const int dims[3], const double voxelsize[3], double vox, double border)
{
    float *map = h->map;
    int rc;

    h->map = NULL;
    rc = CAT_PartitionReslice(map, gdims, i2g, g2i, dims, voxelsize, vox, border, &h->map,
                              h->dims, h->start, h->step);
    free(map);
    if (rc == 3)
        return 2;
    if (rc == 1)
        return 1;
    return rc ? 6 : 0;
}

/* The networks strip the skull of the filtered image den, in RAS order: the
   brain mask, den without what is not brain, and the registration of the head
   scaled to the size of brain they know.  With skullstripped 1 the mask is what
   holds data in raw, the image as it came. */
static int
strip_brain(const float *raw, float *den, const int dims[3], const double mat[16],
            const double affine[16], const CAT_SegmentOpts *o, unsigned char *brain,
            double scaled[16], CAT_SegmentResult *res)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    const double voxvol = fabs(CAT_AffineDet(mat)) / 1000.0;
    size_t i;
    int rc = 0;

    if (o->uniseg.skullstripped == 1)
        for (i = 0; i < n; i++)
            brain[i] = raw[i] > 0.0f;
    else
        rc = CAT_BrainNetStrip(den, dims, mat, 0.5, o->net, brain, NULL);
    if (!rc)
        rc = CAT_BrainNetFitSize(brain, dims, mat, affine, scaled, &res->net_scale);
    if (rc)
        return net_code(rc);
    res->net_brain_ml = 0.0;
    for (i = 0; i < n; i++)
        if (brain[i])
            res->net_brain_ml += voxvol;
        else
            den[i] = 0.0f;
    if (o->verbose)
        printf("Networks: brain of %.1f ml, brought to their size by a factor of %.3f\n",
               res->net_brain_ml, res->net_scale);
    if (res->net_scale <= CAT_BRAINNET_SCALE_MIN || res->net_scale >= CAT_BRAINNET_SCALE_MAX)
        fprintf(stderr, "Warning: a brain of %.0f ml does not fit the registration: check the brain "
                        "mask and the field of view.\n",
                res->net_brain_ml);
    return 0;
}

/* A mask on the working grid: the nearest voxel of the image, or with whole
   every voxel the mask reaches into. */
static int
mask_on_grid(const unsigned char *mask, const int dims[3], const double g2i[16],
             const int gdims[3], int whole, unsigned char *gmask)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    const size_t ng = (size_t)gdims[0] * gdims[1] * gdims[2];
    float *m = (float *)malloc(sizeof(float) * n), *gm = (float *)malloc(sizeof(float) * ng);
    const int ret = (m && gm) ? 0 : 2;
    size_t i;

    if (!ret)
    {
        for (i = 0; i < n; i++)
            m[i] = mask[i] ? 1.0f : 0.0f;
        CAT_SegmentGridSample(m, dims, g2i, whole ? CAT_GRID_LINEAR : CAT_GRID_NEAREST, gdims, gm);
        for (i = 0; i < ng; i++)
            gmask[i] = gm[i] > (whole ? 0.0f : 0.5f);
    }
    free(m);
    free(gm);
    return ret;
}

/* The two-pass segmentation of T1Prep: the affine registration on the image
   as it came, the SANLM filter at the resolution of the image, and the
   segmentation of the filtered image with that affine -- on the working grid
   in template space (o->grid > 0), from which every output is brought back to
   the image, or on the grid of the image. */
static int
segment_two_pass(const float *src, const int dims[3], const double mat[16], const double vox[3],
                 const CAT_SegmentPriors *priors, const unsigned char *mask,
                 const CAT_SegmentOpts *opts, float *label, unsigned char *prob,
                 float *corrected, float *las, float *y, float *iy, float *jac,
                 CAT_SegmentResult *res)
{
    static const double eye[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    CAT_SegmentOpts o = *opts;
    CAT_UnifiedSegOpts first = opts->uniseg;
    CAT_UnifiedSegResult ra;
    float *raw = NULL, *den = NULL, *img = NULL, *glabel = NULL, *gbias = NULL, *glas = NULL;
    float *giy = NULL, *tmp = NULL;
    unsigned char *rmask = NULL, *gmask = NULL, *gprob = NULL;
    double rmat[16], gmat[16], gvox[3], r2g[16], g2r[16], i2g[16], g2i[16], det;
    double grid_affine[16]; /* the registration under which the working grid lies */
    double g2t[16];         /* from there to where the templates are */
    const int have_mask = mask || opts->net;
    const double t0 = wall_time();
    int perm[3], flip[3], rdims[3], gdims[3], k, rc, ret = 0;
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    size_t ng, nt, i;

    memset(&ra, 0, sizeof(ra));
    /* in RAS storage order: the lattices of the registration and the filter
       follow the stored voxels, and the result must not depend on them */
    if (CAT_SegmentGridRas(mat, dims, perm, flip, rdims, rmat))
        return 1;
    raw = (float *)malloc(sizeof(float) * n);
    den = (float *)malloc(sizeof(float) * n);
    rmask = have_mask ? (unsigned char *)malloc(n) : NULL;
    if (!raw || !den || (have_mask && !rmask))
    {
        ret = 2;
        goto done;
    }
    CAT_SegmentGridReorder(src, dims, perm, flip, 0, sizeof(float), raw);
    for (i = 0; i < n; i++)
        if (!isfinite(raw[i]))
            raw[i] = 0.0f;
    if (mask)
        CAT_SegmentGridReorder(mask, dims, perm, flip, 0, 1, rmask);

    /* 1. the affine registration, from the image without any filter */
    first.sanlm = 0;
    first.ornlm = 0;
    first.noise = 0.0;
    ret = uniseg_code(CAT_UnifiedSegAffine(raw, rdims, rmat, priors->templates, priors->tdims,
                                           priors->tmat, mask ? rmask : NULL, NULL, &first, &ra));
    if (ret)
        goto done;
    o.uniseg.affine_mode = CAT_USEG_AFFINE_FIXED;

    /* 2. the filter; it must not create voxels with data */
    memcpy(den, raw, sizeof(float) * n);
    if (o.denoise)
    {
        const double t1 = wall_time();

        sanlm(den, 3, 1, 0, 1.0, rdims);
        if (o.verbose)
            printf("SANLM filter: %.1f s\n", wall_time() - t1);
    }
    memcpy(grid_affine, ra.affine, sizeof(grid_affine));
    memcpy(g2t, eye, sizeof(g2t));
    if (o.net)
    {
        double inv[16];

        ret = strip_brain(raw, den, rdims, rmat, ra.affine, &o, rmask, grid_affine, res);
        if (!ret && affine_inverse(grid_affine, inv))
            ret = 3;
        if (ret)
            goto done;
        CAT_AffineMul(ra.affine, inv, g2t);
    }
    o.uniseg.skullstripped = ra.skullstripped; /* decided on the whole image */

    /* 3. without a working grid the filtered image is segmented as it lies */
    if (!(o.grid > 0.0))
    {
        img = (float *)malloc(sizeof(float) * n);
        if (!img)
        {
            ret = 2;
            goto done;
        }
        for (i = 0; i < n; i++)
            if (raw[i] == 0.0f)
                den[i] = 0.0f;
        CAT_SegmentGridReorder(den, dims, perm, flip, 1, sizeof(float), img);
        free(raw);
        free(den);
        free(rmask);
        raw = den = NULL;
        rmask = NULL;
        ret = segment_image(img, dims, mat, vox, priors, mask, ra.affine, &o, label, prob,
                            corrected, NULL, las, y, iy, jac, res);
        goto report;
    }

    /* 4. the working grid, and the image on it */
    if (CAT_SegmentGridTemplate(priors->tdims, priors->tmat, o.grid, gdims, gmat, gvox) ||
        CAT_SegmentGridMap(rmat, grid_affine, gmat, g2r, r2g) ||
        CAT_SegmentGridMap(mat, grid_affine, gmat, g2i, i2g))
    {
        ret = 1;
        goto done;
    }
    ng = (size_t)gdims[0] * gdims[1] * gdims[2];
    nt = (size_t)priors->tdims[0] * priors->tdims[1] * priors->tdims[2];
    img = (float *)malloc(sizeof(float) * ng);
    if (!img)
    {
        ret = 2;
        goto done;
    }
    /* The spline runs out over a voxel and a half beside the brain.  The unified
       segmentation would take that rim for tissue; the networks have to see it:
       they were trained with it, and it sets the 0.5th percentile their image
       is scaled by.  Without it they found 4% less white matter. */
    if (o.net)
        for (i = 0; i < n; i++)
            raw[i] = 1.0f;
    if ((ret = CAT_SegmentGridImage(den, raw, rdims, g2r, gdims, img)))
        goto done;
    if (have_mask)
    {
        gmask = (unsigned char *)malloc(ng);
        /* T1Prep keeps what the networks say at the rim of the brain */
        ret = gmask ? mask_on_grid(rmask, rdims, g2r, gdims, o.net != NULL, gmask) : 2;
        if (ret)
            goto done;
    }
    free(raw);
    free(rmask);
    raw = NULL;
    rmask = NULL;
    if (!corrected)
    {
        free(den);
        den = NULL;
    }
    if (o.verbose)
        printf("Working grid: %d x %d x %d voxels of %.3f x %.3f x %.3f mm in template space; the "
               "stages on it print volumes of that space\n",
               gdims[0], gdims[1], gdims[2], gvox[0], gvox[1], gvox[2]);

    /* 5. the stages on that grid */
    o.vox = 0.0;
    if ((label && !(glabel = (float *)malloc(sizeof(float) * ng))) ||
        (prob && !(gprob = (unsigned char *)malloc(3 * ng))) ||
        (corrected && !(gbias = (float *)malloc(sizeof(float) * ng))) ||
        (las && !(glas = (float *)malloc(sizeof(float) * ng))) ||
        (iy && !(giy = (float *)malloc(sizeof(float) * 3 * ng))))
    {
        ret = 2;
        goto done;
    }
    ret = segment_image(img, gdims, gmat, gvox, priors, gmask, g2t, &o, glabel, gprob, NULL, gbias, glas, y, giy, jac, res);
    if (ret)
        goto done;
    free(img);
    img = NULL;

    /* 6. back to the image */
    det = CAT_AffineDet(g2i);
    scale_volumes(res, fabs(det) * vox[0] * vox[1] * vox[2] / (gvox[0] * gvox[1] * gvox[2]));
    if (label)
        CAT_SegmentGridSample(glabel, gdims, i2g, CAT_GRID_LINEAR, dims, label);
    if (las)
        CAT_SegmentGridSample(glas, gdims, i2g, CAT_GRID_LINEAR, dims, las);
    free(glabel);
    free(glas);
    glabel = glas = NULL;
    if (corrected)
    {
        /* the filtered image itself, times the field: no interpolation but
           that of a smooth field, which goes on beyond the grid as it ends */
        tmp = (float *)malloc(sizeof(float) * n);
        if (!tmp)
        {
            ret = 2;
            goto done;
        }
        CAT_SegmentGridSample(gbias, gdims, i2g, CAT_GRID_CLAMP, dims, tmp);
        free(gbias);
        gbias = NULL;
        CAT_SegmentGridReorder(den, dims, perm, flip, 1, sizeof(float), corrected);
        for (i = 0; i < n; i++)
            corrected[i] = (src[i] != 0.0f && isfinite(src[i])) ? corrected[i] * tmp[i] : 0.0f;
        free(tmp);
        tmp = NULL;
    }
    if (prob)
    {
        float *f = (float *)malloc(sizeof(float) * n);

        tmp = (float *)malloc(sizeof(float) * ng);
        if (!tmp || !f)
        {
            free(f);
            ret = 2;
            goto done;
        }
        for (k = 0; k < 3; k++)
        {
            for (i = 0; i < ng; i++)
                tmp[i] = gprob[k * ng + i];
            CAT_SegmentGridSample(tmp, gdims, i2g, CAT_GRID_LINEAR, dims, f);
            for (i = 0; i < n; i++)
                prob[k * n + i] = (unsigned char)(f[i] + 0.5f);
        }
        free(f);
    }
    if (iy)
    {
        float *f = iy;

        for (k = 0; k < 3; k++, f += n)
            CAT_SegmentGridSample(giy + k * ng, gdims, i2g, CAT_GRID_LINEAR, dims, f);
        /* no position where the grid has none; 0 is a position */
        for (i = 0; i < n; i++)
        {
            const double p[3] = {(double)(i % dims[0]), (double)((i / dims[0]) % dims[1]),
                                 (double)(i / ((size_t)dims[0] * dims[1]))};
            double q[3];

            map_point(i2g, p, q);
            if (q[0] < -1e-6 || q[1] < -1e-6 || q[2] < -1e-6 || q[0] > gdims[0] - 1 + 1e-6 ||
                q[1] > gdims[1] - 1 + 1e-6 || q[2] > gdims[2] - 1 + 1e-6)
                iy[i] = iy[n + i] = iy[2 * n + i] = (float)NAN;
        }
    }
    if (y)
        for (i = 0; i < nt; i++)
        {
            const double p[3] = {y[i], y[nt + i], y[2 * nt + i]};
            double q[3];

            map_point(g2i, p, q);
            for (k = 0; k < 3; k++)
                y[k * nt + i] = (float)q[k];
        }
    if (jac)
        for (i = 0; i < nt; i++)
            jac[i] = (float)(jac[i] * det);
    if (res->part_done)
    {
        const double t1 = wall_time();

        ret = reslice_hemi(&res->lh, gdims, i2g, g2i, dims, vox, opts->vox, o.border);
        if (!ret)
            ret = reslice_hemi(&res->rh, gdims, i2g, g2i, dims, vox, opts->vox, o.border);
        res->time_part += wall_time() - t1;
    }
    for (k = 0; k < 3; k++)
        res->grid_dims[k] = gdims[k];

report:
    if (!ret)
    {
        /* the registration of the image, not the identity of the grid */
        memcpy(res->uniseg.affine, ra.affine, sizeof(ra.affine));
        res->uniseg.skullstripped = ra.skullstripped;
        res->uniseg.affine_ll = ra.affine_ll;
        res->uniseg.head_coverage = ra.head_coverage;
        res->uniseg.time_affine = ra.time_affine;
        res->time_total = wall_time() - t0;
        res->time_useg = res->time_total - res->time_dura - res->time_las -
                         res->time_amap - res->time_part;
    }

done:
    free(raw);
    free(den);
    free(img);
    free(glabel);
    free(gbias);
    free(glas);
    free(giy);
    free(tmp);
    free(rmask);
    free(gmask);
    free(gprob);
    if (ret)
        CAT_SegmentResultFree(res);
    return ret;
}

/**
 * \brief Segment a T1-weighted image: unified segmentation, local
 *        normalisation, AMAP and the partition into hemispheres.
 *
 * With a working grid (opts->grid) or the filter (opts->denoise) this is the
 * two-pass segmentation of T1Prep (segment_two_pass()); without either, every
 * stage runs once on the grid of the image (segment_image()).
 *
 * The atlases are sampled right after the unified segmentation, through the
 * positions in mm in single precision, as CAT_VolPartition reads them from
 * the file CAT_VolUnifiedSeg writes; the inverse deformation is not kept
 * beyond that unless the caller asks for it.
 *
 * \param src       (in)  image
 * \param dims      (in)  its dimensions
 * \param mat       (in)  its voxel-to-world matrix
 * \param voxelsize (in)  optional (NULL): voxel size in mm for the stages
 *                        after the first; NULL: the lengths of the columns
 *                        of mat
 * \param priors    (in)  templates and atlases
 * \param mask      (in)  optional (NULL) mask: zero where the image carries
 *                        no data (lesions).  Such voxels take no part in any
 *                        stage and keep the label the priors give them
 * \param opts      (in)  options; NULL: the defaults
 * \param label     (out) optional (NULL): the final label map
 * \param prob      (out) optional (NULL): fractions of GM, WM and CSF times
 *                        255
 * \param corrected (out) optional (NULL): bias-corrected image, filtered with
 *                        opts->denoise
 * \param las       (out) optional (NULL): locally normalised image; 0 where
 *                        the mask is zero
 * \param y         (out) optional (NULL): deformation, template to image
 * \param iy        (out) optional (NULL): inverse deformation
 * \param jac       (out) optional (NULL): Jacobian determinant
 * \param res       (out) summary and hemisphere maps; release with
 *                        CAT_SegmentResultFree().  After a failure it holds
 *                        nothing that has to be freed
 * \return 0 on success, 1 for invalid arguments (those of the local
 *         normalisation and the partition are only found by their stages,
 *         after the unified segmentation has run, as is a hemisphere map of
 *         more than CAT_PART_RESAMPLE_MAX voxels at opts->vox), 2 if memory
 *         ran out (for
 *         the buffers of this function, of the unified segmentation, of
 *         CAT_SegmentAmap() and of the resampling; CAT_Las(),
 *         CAT_Partition() and Amap() end the process instead), 3 if the
 *         unified segmentation failed, 4 if the local normalisation failed
 *         (a tissue has no samples), 5 if AMAP failed, 6 if the partition
 *         found no two hemispheres (the atlas names no left or no right side
 *         in aseg numbering, which is found before the unified segmentation
 *         runs, or none on the image; a side holds no tissue, or less than
 *         the atlas has deep nuclei there; the two sides are not connected;
 *         or nothing above CSF is left of a hemisphere map), 7 if a network
 *         could not be run, 8 if the networks found no brain
 */
int CAT_Segment(const float *src, const int dims[3], const double mat[16],
                const double voxelsize[3], const CAT_SegmentPriors *priors,
                const unsigned char *mask, const CAT_SegmentOpts *opts, float *label,
                unsigned char *prob, float *corrected, float *las, float *y, float *iy,
                float *jac, CAT_SegmentResult *res)
{
    CAT_SegmentOpts o;
    double vox[3];
    int k;

    if (!res)
        return 1;
    memset(res, 0, sizeof(*res));
    if (!src || !dims || !mat || !priors)
        return 1;
    for (k = 0; k < CAT_SHOOT_NTEMPLATES; k++)
        if (!priors->templates[k])
            return 1;
    if (opts)
        o = *opts;
    else
        CAT_SegmentOptionsInit(&o);
    if (dims[0] < 2 || dims[1] < 2 || dims[2] < 2 || !isfinite(o.vox) || o.vox < 0.0 ||
        (o.vox > 0.0 && o.vox < CAT_SEGMENT_VOX_MIN) || !isfinite(o.border) || o.border < 0.0 ||
        !isfinite(o.grid) || o.grid < 0.0 || (o.grid > 0.0 && o.grid < CAT_SEGMENT_VOX_MIN))
        return 1;
    /* an atlas that cannot give two hemispheres: now, not after a minute */
    if (priors->atlas)
    {
        if (priors->adims[0] < 1 || priors->adims[1] < 1 || priors->adims[2] < 1)
            return 1;
        if (!atlas_names_sides(priors->atlas, priors->adims))
            return 6;
    }
    if (priors->vessels && (priors->vdims[0] < 2 || priors->vdims[1] < 2 || priors->vdims[2] < 2))
        return 1;
    /* the networks know one grid, and no mask but their own */
    if (o.net)
    {
        double gmat[16], gvox[3];
        int gdims[3];

        if (!o.net->run || mask ||
            CAT_SegmentGridTemplate(priors->tdims, priors->tmat, o.grid, gdims, gmat, gvox) ||
            gdims[0] != CAT_BRAINNET_NX || gdims[1] != CAT_BRAINNET_NY ||
            gdims[2] != CAT_BRAINNET_NZ)
            return 1;
    }
    /* before the unified segmentation runs, not after it */
    if (o.amap && (o.amap_opts.n_iters < 1 || o.amap_opts.sub < 1 || !(o.amap_opts.mrf >= 0.0) ||
                   o.amap_opts.n_iters_icm < 0))
        return 1;
    for (k = 0; k < 3; k++)
    {
        vox[k] = voxelsize ? voxelsize[k]
                           : sqrt(mat[k] * mat[k] + mat[4 + k] * mat[4 + k] +
                                  mat[8 + k] * mat[8 + k]);
        if (!(vox[k] > 0.0) || !isfinite(vox[k]))
            return 1;
    }
    if (o.verbose)
    {
        if (!o.uniseg.verbose)
            o.uniseg.verbose = 1;
        o.las.verbose = 1;
        o.amap_opts.verbose = 1;
        o.part.verbose = 1;
    }
    k = (o.grid > 0.0 || o.denoise)
            ? segment_two_pass(src, dims, mat, vox, priors, mask, &o, label, prob, corrected, las,
                               y, iy, jac, res)
            : segment_image(src, dims, mat, vox, priors, mask, NULL, &o, label, prob, corrected,
                            NULL, las, y, iy, jac, res);
    if (!k && o.verbose)
        printf("Final segmentation: CSF %.1f  GM %.1f  WM %.1f ml\n", res->volume[0],
               res->volume[1], res->volume[2]);
    return k;
}

/* How far outside the image, in voxels, a position still takes the value at
   its border; SPM's pull and spm_slice_vol give NaN beyond the same margin. */
#define SAMPLE_MARGIN 0.05

/* Trilinear value of vol (dimensions d, each at least 2) at the 0-based voxel
   position p; 0 beyond SAMPLE_MARGIN outside the volume or where p is not
   finite. */
static double
sample_linear(const float *vol, const int d[3], const double p[3])
{
    double f[3], v0, v1;
    int i0[3], k;
    size_t o, sy, sz;

    for (k = 0; k < 3; k++)
    {
        if (!(p[k] >= -SAMPLE_MARGIN && p[k] <= d[k] - 1 + SAMPLE_MARGIN))
            return 0.0;
        i0[k] = (int)floor(p[k]);
        if (i0[k] < 0) i0[k] = 0;
        if (i0[k] > d[k] - 2) i0[k] = d[k] - 2;
        f[k] = p[k] - i0[k];
        if (f[k] < 0.0) f[k] = 0.0;
        if (f[k] > 1.0) f[k] = 1.0;
    }
    sy = (size_t)d[0];
    sz = (size_t)d[0] * d[1];
    o = i0[0] + sy * i0[1] + sz * i0[2];
    v0 = ((1.0 - f[0]) * vol[o] + f[0] * vol[o + 1]) * (1.0 - f[1]) +
         ((1.0 - f[0]) * vol[o + sy] + f[0] * vol[o + sy + 1]) * f[1];
    o += sz;
    v1 = ((1.0 - f[0]) * vol[o] + f[0] * vol[o + 1]) * (1.0 - f[1]) +
         ((1.0 - f[0]) * vol[o + sy] + f[0] * vol[o + sy + 1]) * f[1];
    return v0 * (1.0 - f[2]) + v1 * f[2];
}

/* Inverse of an affine row-major 4x4 matrix (last row 0 0 0 1); 1 if it is
   singular or not finite. */
static int
affine_inverse(const double m[16], double inv[16])
{
    const double d = CAT_AffineDet(m);
    int r, c;

    if (!isfinite(d) || fabs(d) < 1e-12)
        return 1;
    inv[0] = (m[5] * m[10] - m[6] * m[9]) / d;
    inv[1] = (m[2] * m[9] - m[1] * m[10]) / d;
    inv[2] = (m[1] * m[6] - m[2] * m[5]) / d;
    inv[4] = (m[6] * m[8] - m[4] * m[10]) / d;
    inv[5] = (m[0] * m[10] - m[2] * m[8]) / d;
    inv[6] = (m[2] * m[4] - m[0] * m[6]) / d;
    inv[8] = (m[4] * m[9] - m[5] * m[8]) / d;
    inv[9] = (m[1] * m[8] - m[0] * m[9]) / d;
    inv[10] = (m[0] * m[5] - m[1] * m[4]) / d;
    for (r = 0; r < 3; r++)
    {
        inv[4 * r + 3] = 0.0;
        for (c = 0; c < 3; c++)
            inv[4 * r + 3] -= inv[4 * r + c] * m[4 * c + 3];
    }
    inv[12] = inv[13] = inv[14] = 0.0;
    inv[15] = 1.0;
    for (r = 0; r < 16; r++)
        if (!isfinite(inv[r]))
            return 1;
    return 0;
}

/* c = a * b for row-major 4x4 matrices; c must not alias a or b. */
static void
mat4_mul(const double a[16], const double b[16], double c[16])
{
    int r, k, j;

    for (r = 0; r < 4; r++)
        for (j = 0; j < 4; j++)
        {
            c[4 * r + j] = 0.0;
            for (k = 0; k < 4; k++)
                c[4 * r + j] += a[4 * r + k] * b[4 * k + j];
        }
}

/* the arguments both functions below check */
static int
template_args_ok(const float *map, const int dims[3], const double mat[16], const int tdims[3],
                 const double tmat[16], const float *out)
{
    int k;

    if (!map || !dims || !mat || !tdims || !tmat || !out)
        return 0;
    for (k = 0; k < 3; k++)
        if (dims[k] < 2 || tdims[k] < 1)
            return 0;
    return 1;
}

/**
 * \brief A tissue map of the image warped to template space through the
 *        deformation of CAT_Segment(), and modulated (CAT12's wp* and mwp*).
 *
 * Every template voxel takes the trilinear value of the map at the image
 * voxel y gives it, 0 beyond SAMPLE_MARGIN voxels outside the image.  With
 * jac the value is multiplied by the volume of image per volume of template
 * there, |jac| |det mat| / |det tmat|, so that the sum of the modulated map
 * times the template voxel volume is the volume of the map in the image
 * (within the template's field of view).  That is how CAT12 modulates after
 * shooting (pull, then the Jacobian of the deformation), without its
 * smoothing of the Jacobian and of the result by half the template voxel.
 *
 * \param map   (in)  tissue map on the image grid, x fastest, as fractions
 * \param dims  (in)  its dimensions, each at least 2
 * \param mat   (in)  its voxel-to-world matrix (row-major, 0-based voxels)
 * \param y     (in)  tdims x 3: for every template voxel the image voxel
 *                    (0-based) it pulls from, as CAT_Segment() returns it
 * \param jac   (in)  optional (NULL: warped only), tdims: Jacobian
 *                    determinant of y in voxel units, as CAT_Segment()
 *                    returns it; its sign is ignored, a value that is not
 *                    finite gives 0
 * \param tdims (in)  template dimensions
 * \param tmat  (in)  template voxel-to-world matrix
 * \param out   (out) tdims: the warped map, in volume of the image per volume
 *                    of template with jac
 * \return 0 on success, 1 for invalid arguments
 */
int
CAT_SegmentWarp(const float *map, const int dims[3], const double mat[16], const float *y,
                const float *jac, const int tdims[3], const double tmat[16], float *out)
{
    double scale = 1.0;
    size_t nt, t;

    if (!template_args_ok(map, dims, mat, tdims, tmat, out) || !y)
        return 1;
    if (jac)
    {
        const double dt = CAT_AffineDet(tmat);

        scale = (dt != 0.0) ? fabs(CAT_AffineDet(mat) / dt) : 0.0;
        if (!isfinite(scale) || !(scale > 0.0))
            return 1;
    }
    nt = (size_t)tdims[0] * tdims[1] * tdims[2];
    for (t = 0; t < nt; t++)
    {
        const double p[3] = {y[t], y[nt + t], y[2 * nt + t]};
        double v = sample_linear(map, dims, p);

        if (jac)
        {
            const double j = fabs((double)jac[t]);

            v *= isfinite(j) ? j * scale : 0.0;
        }
        out[t] = (float)v;
    }
    return 0;
}

/**
 * \brief A tissue map of the image on the template grid through the affine
 *        registration alone (CAT12's rp*_affine).
 *
 * Every template voxel takes the trilinear value of the map at the image
 * position the affine registration gives it, mat^-1 affine^-1 tmat, 0 beyond
 * SAMPLE_MARGIN voxels outside the image.  The map is not modulated: it is
 * the input CAT_VolShoot() takes with an identity affine.
 *
 * \param map    (in)  tissue map on the image grid, x fastest
 * \param dims   (in)  its dimensions, each at least 2
 * \param mat    (in)  its voxel-to-world matrix (row-major, 0-based voxels)
 * \param affine (in)  image-to-template world mapping, as
 *                     CAT_SegmentResult::uniseg.affine holds it
 * \param tdims  (in)  template dimensions
 * \param tmat   (in)  template voxel-to-world matrix
 * \param out    (out) tdims: the map on the template grid
 * \return 0 on success, 1 for invalid arguments or a singular matrix
 */
int
CAT_SegmentAffine(const float *map, const int dims[3], const double mat[16],
                  const double affine[16], const int tdims[3], const double tmat[16], float *out)
{
    double imat[16], iaff[16], a[16], m[16];
    int x, y, z;
    size_t t = 0;

    if (!template_args_ok(map, dims, mat, tdims, tmat, out) || !affine)
        return 1;
    if (affine_inverse(mat, imat) || affine_inverse(affine, iaff))
        return 1;
    mat4_mul(iaff, tmat, a); /* template voxel -> image mm */
    mat4_mul(imat, a, m);    /* -> image voxel */
    for (z = 0; z < tdims[2]; z++)
        for (y = 0; y < tdims[1]; y++)
            for (x = 0; x < tdims[0]; x++, t++)
            {
                double p[3];
                int k;

                for (k = 0; k < 3; k++)
                    p[k] = m[4 * k] * x + m[4 * k + 1] * y + m[4 * k + 2] * z + m[4 * k + 3];
                out[t] = (float)sample_linear(map, dims, p);
            }
    return 0;
}

/* "key": [a, b, c] */
static void
json_triple(FILE *fp, const char *key, const double v[3], const char *sep)
{
    fprintf(fp, "\"%s\": [%.6g, %.6g, %.6g]%s", key, v[0], v[1], v[2], sep);
}

/**
 * \brief Write the summary of CAT_Segment() as JSON.
 *
 * \param file  (in) output file
 * \param res   (in) result of CAT_Segment()
 * \param opts  (in) the options it ran with; NULL: the defaults
 * \param image (in) optional (NULL) name of the image
 * \return 0 on success, 1 if the file cannot be written
 */
int CAT_SegmentWriteJson(const char *file, const CAT_SegmentResult *res,
                         const CAT_SegmentOpts *opts, const char *image)
{
    CAT_SegmentOpts o;
    FILE *fp;
    int k;

    if (!file || !res)
        return 1;
    if (opts)
        o = *opts;
    else
        CAT_SegmentOptionsInit(&o);
    fp = fopen(file, "w");
    if (!fp)
        return 1;

    fprintf(fp, "{\n  \"tool\": \"CAT_VolSegment\",\n  \"image\": ");
    CAT_SegmentIOJsonText(fp, image ? image : "");
    fprintf(fp, ",\n  \"volume_ml\": {\"CSF\": %.3f, \"GM\": %.3f, \"WM\": %.3f, \"TIV\": %.3f},\n",
            res->volume[0], res->volume[1], res->volume[2],
            res->volume[0] + res->volume[1] + res->volume[2]);

    fprintf(fp, "  \"grid\": {\"mm\": %g, \"dims\": [%d, %d, %d], \"sanlm\": %d},\n", o.grid,
            res->grid_dims[0], res->grid_dims[1], res->grid_dims[2], o.denoise);
    fprintf(fp, "  \"unified_seg\": {\"skullstripped\": %d, \"head_coverage\": %.4f, "
                "\"log_likelihood\": %.6g,\n    ",
            res->uniseg.skullstripped, res->uniseg.head_coverage, res->uniseg.ll);
    json_triple(fp, "pve_mean", res->uniseg.pve_mean, ",\n    ");
    fprintf(fp, "\"volume_ml\": {\"CSF\": %.3f, \"GM\": %.3f, \"WM\": %.3f},\n    \"affine\": [",
            res->uniseg.pve_volume[2], res->uniseg.pve_volume[0], res->uniseg.pve_volume[1]);
    for (k = 0; k < 16; k++)
        fprintf(fp, "%.9g%s", res->uniseg.affine[k], (k < 15) ? ", " : "]},\n");
    fprintf(fp, "  \"networks\": {\"done\": %d", res->net_done);
    if (res->net_done)
        fprintf(fp, ", \"brain_ml\": %.3f, \"scale\": %.5f, \"bias_fwhm\": %g,\n    "
                    "\"dura_rim_ml\": %.3f, \"noncortical_gm_ml\": %.3f",
                res->net_brain_ml, res->net_scale, CAT_USEG_LABEL_FWHM, res->rim.ml,
                res->noncortical_gm_ml);
    fprintf(fp, "},\n");

    fprintf(fp, "  \"dura\": {\"done\": %d", res->dura_done);
    if (res->dura_done)
        fprintf(fp, ", \"strips\": %d, \"wm_ml\": %.3f, \"tissue_ml\": %.3f", res->dura.n_strips,
                res->dura.wm_ml, res->dura.tissue_ml);
    fprintf(fp, "},\n  \"vessels\": {\"done\": %d", res->vessels_done);
    if (res->vessels_done)
        fprintf(fp, ", \"tissue_ml\": %.3f, \"wm_ml\": %.3f", res->vessels.ml,
                res->vessels.wm_ml);
    fprintf(fp, "},\n  \"las\": {\"done\": %d", res->las_done);
    if (res->las_done)
    {
        fprintf(fp, ", \"strength\": %g, ", o.las.strength);
        json_triple(fp, "peaks", res->las.peaks, ", ");
        json_triple(fp, "level_sd", res->las.level_sd, ", ");
        json_triple(fp, "sample_ml", res->las.sample_ml, "");
    }
    fprintf(fp, "},\n  \"amap\": {\"done\": %d", res->amap_done);
    if (res->amap_done)
    {
        fprintf(fp, ", \"max_iterations\": %d, \"sub_mm\": %d, \"mrf\": %g, \"limit\": %d, ",
                o.amap_opts.n_iters, o.amap_opts.sub, o.amap_opts.mrf, o.amap_opts.limit);
        json_triple(fp, "mean", res->amap_mean, ", ");
        fprintf(fp, "\"changed_ml\": %.3f, \"limited_ml\": %.3f", res->amap_changed_ml,
                res->amap_limited_ml);
    }
    fprintf(fp, "},\n  \"partition\": {\"done\": %d", res->part_done);
    if (res->part_done)
    {
        fprintf(fp, ", \"voxel_size\": %g, \"fill_ml\": %.3f, \"ventricle_ml\": %.3f, "
                    "\"exclude_ml\": %.3f,\n    \"wm_ml\": [%.3f, %.3f], \"gm_ml\": [%.3f, %.3f], "
                    "\"euler\": [%ld, %ld],\n    \"lh_dims\": [%d, %d, %d], "
                    "\"rh_dims\": [%d, %d, %d]",
                o.vox, res->part.fill_ml, res->part.ventricle_ml, res->part.exclude_ml,
                res->part.wm_ml[0], res->part.wm_ml[1], res->part.gm_ml[0], res->part.gm_ml[1],
                res->part.euler[0], res->part.euler[1], res->lh.dims[0], res->lh.dims[1],
                res->lh.dims[2], res->rh.dims[0], res->rh.dims[1], res->rh.dims[2]);
    }
    fprintf(fp, "},\n  \"seconds\": {\"unified_seg\": %.2f, \"dura\": %.2f, \"las\": %.2f, "
                "\"amap\": %.2f, \"partition\": %.2f, \"total\": %.2f}\n}\n",
            res->time_useg, res->time_dura, res->time_las, res->time_amap, res->time_part,
            res->time_total);
    return fclose(fp) ? 1 : 0;
}
