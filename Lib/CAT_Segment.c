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
#include "CAT_Lesions.h"
#include "CAT_Math.h"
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
    opt->lesions = 1;
    CAT_LasOptionsInit(&opt->las);
    opt->amap = 0;
    CAT_SegmentAmapOptionsInit(&opt->amap_opts);
    CAT_PartitionOptionsInit(&opt->part);
    opt->vox = 0.5;
    opt->border = 3.0;
    opt->keep_grid = 0;
    opt->step = NULL;
    opt->step_data = NULL;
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
    free(res->grid.label);
    free(res->grid.prob);
    free(res->grid.iy);
    res->lh.map = res->rh.map = res->grid.label = res->grid.iy = NULL;
    res->grid.prob = NULL;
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

/* What the stages of the segmentation work on: one grid, and the maps on it.
   Every map belongs to segment_image(), which frees it. */
typedef struct
{
    const int *dims;
    const double *vox;
    size_t n;       /* voxels */
    double voxvol;  /* ml of one */
    const unsigned char *mask;
    const CAT_SegmentPriors *priors;
    const CAT_SegmentOpts *o;
    CAT_SegmentResult *res;
    float *lab;               /* label map */
    float *cor;               /* bias-corrected image */
    float *las;               /* locally normalised image */
    float *wmh;               /* probability of a lesion */
    float *wmh_atlas;         /* the atlases on this grid */
    float *vessel_atlas;
    unsigned short *roles;    /* of the partition */
    unsigned char *region;    /* where grey matter is no cortex */
    unsigned char *no_lesion; /* where there are no lesions */
    unsigned char *pve;       /* fractions of GM, WM, CSF ... */
    double ml[3];             /* ... and the volumes of these three */
} Stages;

/* A stage begins: 0, or 9 if the caller wants to stop. */
static int
begin(const CAT_SegmentOpts *o, const char *name)
{
    return (o->step && o->step(name, o->step_data)) ? 9 : 0;
}

/* The atlases on this grid, through the positions mm in template space.
   Returns 0, or 2 if memory ran out. */
static int
place_atlases(Stages *s, const float *mm)
{
    const CAT_SegmentPriors *p = s->priors;
    unsigned short *a = (unsigned short *)malloc(sizeof(unsigned short) * s->n);

    s->roles = (unsigned short *)calloc(s->n, sizeof(unsigned short));
    if (!a || !s->roles)
    {
        free(a);
        return 2;
    }
    CAT_PartitionAtlasToImage(p->atlas, p->adims, p->a_world2vox, mm, s->n, a);
    CAT_PartitionRolesAseg(a, s->n, s->roles);
    if (p->guard)
    {
        CAT_PartitionAtlasToImage(p->guard, p->gdims, p->g_world2vox, mm, s->n, a);
        CAT_PartitionRolesNmm(a, s->n, s->roles);
        if (s->region)
            CAT_NoncorticalGmRegion(a, s->n, s->region);
        if (s->no_lesion)
            CAT_LesionsExclude(a, s->n, s->no_lesion);
    }
    free(a);
    if (s->vessel_atlas)
        CAT_PartitionMapToImage(p->vessels, p->vdims, p->v_world2vox, mm, s->n, s->vessel_atlas);
    if (s->wmh_atlas)
        CAT_PartitionMapToImage(p->wmh, p->wdims, p->w_world2vox, mm, s->n, s->wmh_atlas);
    return 0;
}

/* The grey and white matter of the fractions goes to the CSF where gone is set,
   and their volumes follow. */
static void
fractions_to_csf(Stages *s, const unsigned char *gone)
{
    unsigned char *gm = s->pve, *wm = gm ? gm + s->n : NULL, *csf = gm ? wm + s->n : NULL;
    size_t i;

    for (i = 0; gm && i < s->n; i++)
        if (gone[i])
        {
            s->ml[0] -= gm[i] / 255.0 * s->voxvol;
            s->ml[1] -= wm[i] / 255.0 * s->voxvol;
            s->ml[2] += (gm[i] + wm[i]) / 255.0 * s->voxvol;
            csf[i] = (unsigned char)fmin(csf[i] + gm[i] + wm[i], 255);
            gm[i] = wm[i] = 0;
        }
}

/* Strips of dura and veins at the skull that the label map calls white matter
   become CSF, in the cerebrum as the roles say it.  mm: the positions in
   template space.  The return value is that of CAT_DuraRemove(). */
static int
remove_dura(Stages *s, const float *mm)
{
    const CAT_SegmentPriors *p = s->priors;
    unsigned char *region = (unsigned char *)malloc(s->n), *gone = (unsigned char *)malloc(s->n);
    double w2v[16];
    size_t i;
    int rc;

    if (!region || !gone)
        rc = 2;
    else if (affine_inverse(p->tmat, w2v))
        rc = 1;
    else
    {
        for (i = 0; i < s->n; i++)
            region[i] = (s->roles[i] & (CAT_PART_LEFT | CAT_PART_RIGHT))           ? 1
                        : (s->roles[i] & (CAT_PART_EXCLUDE | CAT_PART_BRAINSTEM)) ? 2
                                                                                  : 0;
        rc = CAT_DuraRemove(s->lab, s->cor, mm, s->mask, region, s->dims, s->vox,
                            p->templates[CAT_SHOOT_NTEMPLATES - 1], p->tdims, w2v, gone,
                            &s->res->dura);
    }
    if (!rc)
        fractions_to_csf(s, gone);
    free(region);
    free(gone);
    s->res->dura_done = !rc;
    if (!rc && s->o->verbose)
        printf("Dura: %d strips at the skull, %.2f ml of white matter and %.2f ml of tissue "
               "became CSF\n",
               s->res->dura.n_strips, s->res->dura.wm_ml, s->res->dura.tissue_ml);
    return rc;
}

/* What is no brain leaves it: label map, bias-corrected image and fractions
   become 0 there, and the volumes of the fractions follow. */
static void
cut_off(Stages *s, const unsigned char *gone)
{
    size_t i;
    int k;

    for (i = 0; i < s->n; i++)
    {
        if (!gone[i])
            continue;
        s->lab[i] = s->cor[i] = 0.0f;
        for (k = 0; k < 3; k++)
        {
            s->ml[k] -= s->pve[k * s->n + i] / 255.0 * s->voxvol;
            s->pve[k * s->n + i] = 0;
        }
    }
}

/* The brain of the unified segmentation is the largest connected part of where
   grey matter, white matter and CSF are more likely than the rest of the head,
   with its holes. */
static int
cut_to_brain(Stages *s)
{
    unsigned char *mask = (unsigned char *)malloc(s->n);
    int d[3] = {s->dims[0], s->dims[1], s->dims[2]}, rc = 2;
    size_t i;

    if (!mask)
        return 2;
    for (i = 0; i < s->n; i++)
        mask[i] = s->pve[i] + s->pve[s->n + i] + s->pve[2 * s->n + i] >= 128;
    keep_largest_cluster(mask, 0.5, d, DT_UINT8, 0, 1, 26);
    if (!fill_voids(mask, d))
    {
        for (i = 0; i < s->n; i++)
            mask[i] = !mask[i];
        cut_off(s, mask);
        rc = 0;
    }
    free(mask);
    return rc;
}

/* The rim of dura leaves the brain. */
static int
remove_dura_rim(Stages *s)
{
    unsigned char *rim = (unsigned char *)malloc(s->n);
    int rc = rim ? CAT_DuraRim(s->cor, s->lab, s->dims, s->vox, rim, &s->res->rim) : 2;

    if (!rc)
        cut_off(s, rim);
    free(rim);
    if (!rc && s->o->verbose)
        printf("Dura: %.2f ml at the edge of the brain removed%s\n", s->res->rim.ml,
               s->res->rim.skipped ? " (not looked for: no contrast)" : "");
    return rc;
}

/* Grey matter that is a partial volume of white matter and CSF goes to them by
   halves: in the fractions and in their volumes, not in the label map, which
   would stay the same. */
static int
split_noncortical_gm(Stages *s)
{
    unsigned char *mask = (unsigned char *)malloc(s->n);
    unsigned char *gm = s->pve, *wm = gm + s->n, *csf = wm + s->n;
    double ml = 0.0;
    size_t i;
    int rc = mask ? CAT_NoncorticalGm(s->lab, s->region, s->dims, s->vox, mask,
                                      &s->res->noncortical_gm_ml)
                  : 2;

    for (i = 0; !rc && i < s->n; i++)
        if (mask[i])
        {
            const int half = gm[i] / 2;
            double f[3];

            label_fractions((double)s->lab[i], f);
            ml += f[1] * s->voxvol;
            wm[i] = (unsigned char)(wm[i] + half);
            csf[i] = (unsigned char)(csf[i] + gm[i] - half);
            gm[i] = 0;
        }
    free(mask);
    s->ml[0] -= ml;
    s->ml[1] += 0.5 * ml;
    s->ml[2] += 0.5 * ml;
    if (!rc && s->o->verbose)
        printf("Grey matter that is a partial volume of WM and CSF: %.2f ml of voxels\n",
               s->res->noncortical_gm_ml);
    return rc;
}

/* The corrected image on the scale of its tissues; what the mask takes out
   carries no data: not finite, it is no sample and maps to 0, which AMAP reads
   as no data in turn.  Returns 0 or a code of CAT_Segment(): 4 for an image
   without the contrast of a T1. */
static int
normalise(const Stages *s, double strength, float *out, CAT_LasResult *res)
{
    CAT_LasOptions las = s->o->las;
    float *masked = NULL;
    size_t i;
    int rc;

    las.strength = strength;
    if (s->mask)
    {
        masked = (float *)malloc(sizeof(float) * s->n);
        if (!masked)
            return 2;
        for (i = 0; i < s->n; i++)
            masked[i] = s->mask[i] ? s->cor[i] : (float)NAN;
    }
    rc = CAT_Las(masked ? masked : s->cor, s->lab, NULL, s->dims, s->vox, &las, out, NULL, NULL,
                 NULL, res);
    free(masked);
    return (rc == 2) ? 4 : rc ? 1 : 0;
}

/* An image without the contrast of a T1: only its white matter becomes 1. */
static int
scale_to_white_matter(Stages *s)
{
    float *wm = (float *)malloc(sizeof(float) * s->n);
    double level = 0.0;
    size_t i;
    int n = 0;

    if (!wm)
        return 2;
    for (i = 0; i < s->n; i++)
        if (fabsf(s->lab[i] - 3.0f) < 0.1f && s->cor[i] > 0.0f && (!s->mask || s->mask[i]))
            wm[n++] = s->cor[i];
    if (n)
        level = get_median(wm, n, 0, DT_FLOAT32);
    free(wm);
    if (!(level > 0.0))
        return 4;
    for (i = 0; i < s->n; i++)
        s->las[i] = (!s->mask || s->mask[i]) ? (float)(s->cor[i] / level) : 0.0f;
    fprintf(stderr, "Warning: no T1 contrast between CSF, GM and WM: the image is only scaled to "
                    "WM = 1, and blood vessels are not removed.\n");
    return 0;
}

/* The lesions, in the image with one scale for the whole brain. */
static int
find_lesions(Stages *s)
{
    float *global = (float *)malloc(sizeof(float) * s->n);
    CAT_LasResult scale;
    size_t i;
    int rc = global ? normalise(s, 0.0, global, &scale) : 2;

    for (i = 0; !rc && s->mask && i < s->n; i++)
        if (!s->mask[i])
            global[i] = s->lab[i] / 3.0f; /* no data, no lesion */
    if (!rc)
        rc = CAT_Lesions(global, s->lab, s->wmh_atlas, s->no_lesion, s->dims, s->vox, s->wmh, NULL,
                         &s->res->lesions_ml);
    free(global);
    s->res->lesions_done = !rc;
    if (!rc && s->o->verbose)
        printf("Lesions: %.2f ml of white matter hyperintensities\n", s->res->lesions_ml);
    return rc;
}

/* Blood vessels that the label map calls grey or white matter become CSF: in
   the label map, the locally normalised image and the fractions. */
static int
remove_vessels(Stages *s)
{
    unsigned char *gone = (unsigned char *)malloc(s->n);
    size_t i;
    int rc = gone ? CAT_Vessels(s->las, s->lab, s->vessel_atlas, s->dims, s->vox, gone,
                                &s->res->vessels)
                  : 2;

    for (i = 0; !rc && i < s->n; i++)
    {
        gone[i] = gone[i] && (!s->mask || s->mask[i]);
        if (gone[i])
        {
            s->lab[i] = 1.0f;
            s->las[i] = fminf(s->las[i], 1.0f / 3.0f);
        }
    }
    if (!rc)
        fractions_to_csf(s, gone);
    free(gone);
    s->res->vessels_done = !rc;
    if (!rc && s->o->verbose)
        printf("Blood vessels: %.2f ml of tissue became CSF, %.2f ml of it labelled white "
               "matter\n",
               s->res->vessels.ml, s->res->vessels.wm_ml);
    return rc;
}

/* The grey matter AMAP finds in lesions goes back to white matter: AMAP knows
   intensities, and a lesion is as dark as grey matter.  Without lesions only
   the volumes are summed up.  AMAP's label holds two tissues at most, so it
   says the fractions; where its limit kept the label of the unified
   segmentation that is a posterior mean, read here as two tissues as well:
   about 1.7 ml of tissue counted as CSF on a 1 mm brain. */
static void
amap_volumes(Stages *s, unsigned char *prob)
{
    double *volume = s->res->volume; /* CSF, GM, WM */
    size_t i;
    int k;

    for (i = 0; i < s->n; i++)
    {
        double f[3];

        label_fractions((double)s->lab[i], f);
        if (s->wmh && s->wmh[i] > 0.0f)
        {
            f[2] += f[1];
            f[1] = 0.0;
            s->lab[i] = (float)(f[0] + 3.0 * f[2]);
            if (prob)
            {
                prob[s->n + i] = (unsigned char)fmin(prob[s->n + i] + prob[i], 255);
                prob[i] = 0;
            }
        }
        for (k = 0; k < 3; k++)
            volume[k] += f[k] * s->voxvol;
    }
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

/* The codes of CAT_Segment() for those of the resampling of a hemisphere map. */
static int
resample_code(int rc)
{
    return (rc == 3) ? 2 : (rc == 2) ? 6 : rc;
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
    return resample_code(rc);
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
   fractions of GM, WM and CSF, the corrected image, the bias field and the
   deformation.  src is the stripped brain on the working grid, affine the
   registration of the grid to the templates. */
static int
segment_networks(Stages *s, const float *src, const double mat[16], const double affine[16],
                 float *bias, float *y, float *iy, float *jac)
{
    const CAT_SegmentPriors *p = s->priors;
    const CAT_SegmentOpts *o = s->o;
    CAT_VolShootOpts shoot = o->uniseg.deform_shoot;
    CAT_UnifiedSegResult *useg = &s->res->uniseg;
    double ml[3] = {0.0, 0.0, 0.0};
    size_t i;
    int k, rc;

    rc = CAT_BrainNetSegment(src, s->mask, s->dims, s->vox, 1, o->uniseg.n_threads, o->net, s->lab,
                             bias ? bias : s->cor);
    if (rc)
        return net_code(rc);
    for (i = 0; s->cor && i < s->n; i++)
        s->cor[i] = isfinite(src[i]) ? src[i] * (bias ? bias : s->cor)[i] : 0.0f;
    for (i = 0; i < s->n; i++)
    {
        double f[3];

        label_fractions((double)s->lab[i], f); /* CSF, GM, WM */
        for (k = 0; k < 3; k++)
            ml[k] += f[k] * s->voxvol;
        for (k = 0; s->pve && k < 3; k++)
            s->pve[k * s->n + i] = (unsigned char)(255.0 * f[(k + 1) % 3] + 0.5);
    }
    for (k = 0; k < 3; k++) /* GM, WM and CSF there */
        useg->volume[k] = useg->pve_volume[k] = s->ml[k] = ml[(k + 1) % 3];
    if (o->verbose)
        printf("Networks: CSF %.1f  GM %.1f  WM %.1f ml\n", ml[0], ml[1], ml[2]);
    s->res->net_done = 1;
    if (o->dura && (rc = remove_dura_rim(s)) != 0) /* it can hold grey matter by its label */
        return rc;
    if (!y && !iy && !jac)
        return 0;
    if ((rc = begin(o, "deformation")) != 0)
        return rc;
    shoot.n_threads = o->uniseg.n_threads;
    shoot.verbose = o->uniseg.verbose > 1;
    return uniseg_code(CAT_UnifiedSegDeform(
        s->lab, s->dims, mat, affine, p->deform_templates[0] ? p->deform_templates : p->templates,
        p->tdims, p->tmat, &shoot, y, iy, jac, &useg->deform_shoot));
}

/* Template voxels to mm: mm from iy, 3 volumes of n voxels; both may be the
   same. */
static void
template_mm(const float *iy, size_t n, const double tmat[16], float *mm)
{
    size_t i;
    int k;

    for (i = 0; i < n; i++)
    {
        const double a = iy[i], b = iy[n + i], c = iy[2 * n + i];

        for (k = 0; k < 3; k++)
            mm[k * n + i] = (float)(tmat[4 * k] * a + tmat[4 * k + 1] * b + tmat[4 * k + 2] * c +
                                    tmat[4 * k + 3]);
    }
}

/* What follows from where the atlases lie: their roles, the strips of dura and
   the grey matter that is no cortex.  iy is the inverse deformation; with own
   it is given up for the positions in mm. */
static int
stage_atlases(Stages *s, float *iy, int own)
{
    double t = wall_time();
    float *mm = own ? iy : (float *)malloc(sizeof(float) * 3 * s->n);
    int rc = 2;

    if (mm)
    {
        template_mm(iy, s->n, s->priors->tmat, mm);
        rc = place_atlases(s, mm);
    }
    s->res->time_part += wall_time() - t;
    if (!rc && s->o->dura)
    {
        t = wall_time();
        rc = remove_dura(s, mm);
        s->res->time_dura = wall_time() - t;
    }
    if (!own)
        free(mm);
    if (!rc && s->region)
        rc = split_noncortical_gm(s);
    return rc;
}

/* The local normalisation, if there is a map for it, and what needs an image with
   known levels: lesions and blood vessels.  need_contrast: an image LAS cannot
   normalise is an error. */
static int
stage_levels(Stages *s, int need_contrast)
{
    const double t = wall_time();
    int rc = 0;

    if (s->las && !(rc = begin(s->o, "local normalisation")))
    {
        rc = normalise(s, s->o->las.strength, s->las, &s->res->las);
        s->res->las_done = !rc;
        if (rc == 4 && !need_contrast)
            rc = scale_to_white_matter(s);
    }
    if (!rc && s->wmh_atlas && !(rc = begin(s->o, "lesions")))
        rc = find_lesions(s);
    if (!rc && s->res->las_done && s->vessel_atlas && !(rc = begin(s->o, "blood vessels")))
        rc = remove_vessels(s);
    s->res->time_las = wall_time() - t;
    return rc;
}

/* AMAP gives the final label map and its fractions prob (optional, NULL). */
static int
stage_amap(Stages *s, unsigned char *prob)
{
    const double t = wall_time();
    CAT_SegmentResult *res = s->res;
    int rc = begin(s->o, "AMAP");

    if (rc)
        return rc;
    rc = CAT_SegmentAmap(s->las, s->lab, s->dims, s->vox, &s->o->amap_opts, s->lab, prob,
                         res->amap_mean, &res->amap_changed_ml, &res->amap_limited_ml);
    if (!rc)
        amap_volumes(s, prob);
    res->amap_done = !rc;
    res->time_amap = wall_time() - t;
    return (rc == 3) ? 5 : rc;
}

/* The return value rc of what makes the hemisphere maps.  A brain without two of
   them (6), after an operation or with a large lesion, keeps everything else. */
static int
without_hemispheres(int rc, CAT_SegmentResult *res)
{
    if (rc != 6)
        return rc;
    fprintf(stderr, "Warning: no two hemispheres were found: there are no maps of them.\n");
    free(res->lh.map);
    free(res->rh.map);
    res->lh.map = res->rh.map = NULL;
    res->part_done = 0;
    return 0;
}

/* The hemisphere maps, for the surfaces. */
static int
stage_hemispheres(Stages *s)
{
    const double t = wall_time();
    float *map[2] = {NULL, NULL};
    int k, rc = begin(s->o, "hemispheres");

    if (rc)
        return rc;
    for (k = 0; k < 2; k++)
        map[k] = (float *)malloc(sizeof(float) * s->n);
    if (!map[0] || !map[1])
        rc = 2;
    else if ((rc = CAT_Partition(s->lab, s->roles, s->dims, s->vox, &s->o->part, map[0], map[1],
                                 NULL, &s->res->part)) != 0)
        rc = (rc == 2) ? 6 : 1;
    free(s->roles);
    s->roles = NULL;
    for (k = 0; !rc && k < 2; k++)
    {
        rc = finish_hemi(map[k], s->dims, s->vox, s->o->vox, s->o->border,
                         k ? &s->res->rh : &s->res->lh);
        map[k] = NULL;
    }
    free(map[0]);
    free(map[1]);
    s->res->part_done = !rc;
    s->res->time_part += wall_time() - t;
    return rc;
}

/* A map that is not needed any more, unless it is that of the caller. */
static void
discard(float **map, const float *of_caller)
{
    if (*map != of_caller)
        free(*map);
    *map = NULL;
}

/* The stages of CAT_Segment() on one grid: src is the image as it is
   segmented, vox its voxel size, o the checked options.  affine: optional
   (NULL: estimated here), the registration as o->uniseg.affine_mode uses it,
   and with o->net that of this grid to the templates; bias: optional output,
   the bias field.  The hemisphere maps are resampled to o->vox, 0: they stay
   on this grid. */
static int
segment_image(const float *src, const int dims[3], const double mat[16], const double vox[3],
              const CAT_SegmentPriors *priors, const unsigned char *mask,
              const double affine[16], const CAT_SegmentOpts *o, const CAT_SegmentOutputs *out,
              float *bias, CAT_SegmentResult *res)
{
    const int atlas = priors->atlas != NULL;
    const int vessels = o->vessels && atlas && priors->vessels;
    const int lesions = o->lesions && atlas && priors->guard && priors->wmh && (o->amap || out->wmh);
    const int region = o->net && o->noncortical_gm && !o->amap && atlas && priors->guard;
    const int levels = o->amap || out->las || vessels;
    const int fractions = !o->amap && (out->prob || region || vessels);
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    const double t0 = wall_time();
    Stages s;
    float *iy;
    size_t i;
    int ret;

    memset(&s, 0, sizeof(s));
    s.dims = dims;
    s.vox = vox;
    s.n = n;
    s.voxvol = vox[0] * vox[1] * vox[2] / 1000.0;
    s.mask = mask;
    s.priors = priors;
    s.o = o;
    s.res = res;
    s.lab = out->label ? out->label : (float *)malloc(sizeof(float) * n);
    /* a buffer of its own where the brain is cut out of the head */
    s.cor = (o->dura && !o->net) ? NULL : out->corrected;
    if (!s.cor && (levels || lesions || o->dura))
        s.cor = (float *)malloc(sizeof(float) * n);
    iy = out->iy;
    if (!iy && atlas)
        iy = (float *)malloc(sizeof(float) * 3 * n);
    if (fractions || o->dura)
        s.pve = (unsigned char *)malloc((size_t)(o->net ? 3 : CAT_USEG_NCLASSES) * n);
    if (region)
        s.region = (unsigned char *)malloc(n);
    if (vessels)
        s.vessel_atlas = (float *)malloc(sizeof(float) * n);
    if (lesions)
    {
        s.wmh = out->wmh ? out->wmh : (float *)malloc(sizeof(float) * n);
        s.wmh_atlas = (float *)malloc(sizeof(float) * n);
        s.no_lesion = (unsigned char *)malloc(n);
    }
    ret = (!s.lab || (!s.cor && (levels || lesions || o->dura)) || (!iy && atlas) ||
           (!s.pve && (fractions || o->dura)) ||
           (!s.region && region) || (!s.vessel_atlas && vessels) ||
           (lesions && (!s.wmh || !s.wmh_atlas || !s.no_lesion)))
              ? 2
              : begin(o, "segmentation");

    /* 1. unified segmentation, or the networks */
    if (!ret && o->net)
        ret = segment_networks(&s, src, mat, affine, bias, out->y, iy, out->jac);
    else if (!ret)
    {
        ret = uniseg_code(CAT_UnifiedSegEx(
            src, dims, mat, priors->templates, priors->tdims, priors->tmat,
            priors->deform_templates[0] ? priors->deform_templates : NULL, mask, affine,
            &o->uniseg, NULL, s.lab, s.pve, s.cor, bias, out->y, iy, out->jac, &res->uniseg));
        memcpy(s.ml, res->uniseg.pve_volume, sizeof(s.ml)); /* GM, WM and CSF come first */
        if (!ret && out->corrected && s.cor != out->corrected)
            memcpy(out->corrected, s.cor, sizeof(float) * n);
        if (!ret && o->dura)
            ret = cut_to_brain(&s);
        if (!ret && o->dura)
            ret = remove_dura_rim(&s);
    }
    res->time_useg = wall_time() - t0;
    if (!ret && atlas)
        ret = stage_atlases(&s, iy, iy != out->iy);
    if (iy != out->iy)
        free(iy);

    /* 2. local normalisation, lesions and vessels */
    if (!ret && levels && !(s.las = out->las ? out->las : (float *)malloc(sizeof(float) * n)))
        ret = 2;
    if (!ret && (levels || lesions))
        ret = stage_levels(&s, o->amap || lesions);
    discard(&s.cor, out->corrected);
    discard(&s.vessel_atlas, NULL);
    discard(&s.wmh_atlas, NULL);

    /* 3. the final label map, its fractions and volumes */
    if (!ret && o->amap)
        ret = stage_amap(&s, out->prob);
    else if (!ret)
    {
        if (out->prob)
            memcpy(out->prob, s.pve, 3 * n); /* GM, WM and CSF are the first three classes */
        /* not from the label map: a posterior mean of CSF and WM reads as GM */
        res->volume[0] = s.ml[2];
        res->volume[1] = s.ml[0];
        res->volume[2] = s.ml[1];
    }
    discard(&s.las, out->las);
    free(s.pve);
    s.pve = NULL;
    for (i = 0; !ret && lesions && i < n; i++)
        if (s.wmh[i] > 0.0f)
            s.lab[i] = fminf(s.lab[i], 3.0f) + s.wmh[i];

    /* 4. the hemisphere maps */
    if (!ret && atlas)
        ret = without_hemispheres(stage_hemispheres(&s), res);

    discard(&s.lab, out->label);
    discard(&s.wmh, out->wmh);
    free(s.roles);
    free(s.region);
    free(s.no_lesion);
    res->time_total = wall_time() - t0;
    if (ret)
        CAT_SegmentResultFree(res); /* nothing is left for the caller to free */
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
    res->lesions_ml *= f;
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
    return resample_code(rc);
}

/* The image in RAS storage order: the lattices of the registration and the
   filter follow the stored voxels, and the result must not depend on them. */
typedef struct
{
    int perm[3], flip[3], dims[3]; /* the order, and the dimensions in it */
    double mat[16];
    float *raw;                    /* the image as it came, 0 for not finite */
    float *den;                    /* filtered */
    unsigned char *mask;           /* where there are data; NULL: everywhere */
} Ordered;

/* The networks strip the skull of the filtered image: the brain mask, the image
   without what is not brain, and the registration of the head scaled to the
   size of brain they know.  With skullstripped 1 the mask is what holds data,
   its small gaps closed and its holes filled. */
static int
strip_brain(Ordered *im, const double affine[16], const CAT_SegmentOpts *o, double scaled[16],
            CAT_SegmentResult *res)
{
    const size_t n = (size_t)im->dims[0] * im->dims[1] * im->dims[2];
    const double voxvol = fabs(CAT_AffineDet(im->mat)) / 1000.0;
    size_t i;
    int rc = 0;

    if (o->uniseg.skullstripped == 1)
    {
        for (i = 0; i < n; i++)
            im->mask[i] = im->raw[i] > 0.0f;
        morph_box(im->mask, im->mask, im->dims, 2, MORPH_BOX_CLOSE);
        for (i = 0; i < n; i++) /* the closing takes what lies at the border of the image */
            im->mask[i] |= im->raw[i] > 0.0f;
        if (fill_voids(im->mask, im->dims))
            return 2;
    }
    else
        rc = CAT_BrainNetStrip(im->den, im->dims, im->mat, 0.5, o->net, im->mask, NULL);
    if (!rc)
        rc = CAT_BrainNetFitSize(im->mask, im->dims, im->mat, affine, scaled, &res->net_scale);
    if (rc)
        return net_code(rc);
    res->net_brain_ml = 0.0;
    for (i = 0; i < n; i++)
        if (im->mask[i])
            res->net_brain_ml += voxvol;
        else
            im->den[i] = 0.0f;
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

/* The bias field of the working grid, at the voxels of the image, times the
   filtered image: no interpolation but that of a smooth field, which goes on
   beyond the grid as it ends. */
static int
corrected_on_image(const Ordered *im, const float *src, const int dims[3], const float *gbias,
                   const int gdims[3], const double i2g[16], float *corrected)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    float *field = (float *)malloc(sizeof(float) * n);
    size_t i;

    if (!field)
        return 2;
    CAT_SegmentGridSample(gbias, gdims, i2g, CAT_GRID_CLAMP, dims, field);
    CAT_SegmentGridReorder(im->den, dims, im->perm, im->flip, 1, sizeof(float), corrected);
    for (i = 0; i < n; i++)
        corrected[i] = (src[i] != 0.0f && isfinite(src[i])) ? corrected[i] * field[i] : 0.0f;
    free(field);
    return 0;
}

/* The fractions of the working grid at the voxels of the image. */
static int
fractions_on_image(const unsigned char *gprob, const int gdims[3], const double i2g[16],
                   const int dims[3], unsigned char *prob)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    const size_t ng = (size_t)gdims[0] * gdims[1] * gdims[2];
    float *on_grid = (float *)malloc(sizeof(float) * ng), *f = (float *)malloc(sizeof(float) * n);
    const int ret = (on_grid && f) ? 0 : 2;
    size_t i;
    int k;

    for (k = 0; !ret && k < 3; k++)
    {
        for (i = 0; i < ng; i++)
            on_grid[i] = gprob[k * ng + i];
        CAT_SegmentGridSample(on_grid, gdims, i2g, CAT_GRID_LINEAR, dims, f);
        for (i = 0; i < n; i++)
            prob[k * n + i] = (unsigned char)(f[i] + 0.5f);
    }
    free(on_grid);
    free(f);
    return ret;
}

/* The inverse deformation of the working grid at the voxels of the image: no
   position where the grid has none; 0 is a position. */
static void
inverse_on_image(const float *giy, const int gdims[3], const double i2g[16], const int dims[3],
                 float *iy)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    const size_t ng = (size_t)gdims[0] * gdims[1] * gdims[2];
    size_t i;
    int k;

    for (k = 0; k < 3; k++)
        CAT_SegmentGridSample(giy + k * ng, gdims, i2g, CAT_GRID_LINEAR, dims, iy + k * n);
    for (i = 0; i < n; i++)
    {
        const double p[3] = {(double)(i % dims[0]), (double)((i / dims[0]) % dims[1]),
                             (double)(i / ((size_t)dims[0] * dims[1]))};
        double q[3];

        map_point(i2g, p, q);
        for (k = 0; k < 3; k++)
            if (q[k] < -1e-6 || q[k] > gdims[k] - 1 + 1e-6)
                iy[i] = iy[n + i] = iy[2 * n + i] = (float)NAN;
    }
}

/* The segmentation on the working grid, which lies under grid_affine, and what
   it gives brought back to the image; to_templates: from there to where the
   templates are.  im is given up. */
static int
segment_on_grid(const float *src, const int dims[3], const double mat[16], const double vox[3],
                Ordered *im, const CAT_SegmentPriors *priors, const double grid_affine[16],
                const double to_templates[16], const CAT_SegmentOpts *opts,
                const CAT_SegmentOutputs *out, CAT_SegmentResult *res)
{
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    const size_t nt = (size_t)priors->tdims[0] * priors->tdims[1] * priors->tdims[2];
    CAT_SegmentGridMaps *grid = &res->grid;
    CAT_SegmentOpts o = *opts;
    CAT_SegmentOutputs g; /* the maps on the grid */
    float *img = NULL, *gbias = NULL;
    unsigned char *gmask = NULL;
    double gvox[3], r2g[16], g2r[16], g2i[16], det;
    int gdims[3], k, ret;
    size_t ng, i;

    if (CAT_SegmentGridTemplate(priors->tdims, priors->tmat, o.grid, gdims, grid->mat, gvox) ||
        CAT_SegmentGridMap(im->mat, grid_affine, grid->mat, g2r, r2g) ||
        CAT_SegmentGridMap(mat, grid_affine, grid->mat, g2i, grid->from_image))
        return 1;
    ng = (size_t)gdims[0] * gdims[1] * gdims[2];
    memset(&g, 0, sizeof(g));

    /* 1. the image on the grid.  The spline runs out over a voxel and a half
       beside the brain.  The unified segmentation would take that rim for
       tissue; the networks have to see it: they were trained with it, and it
       sets the 0.5th percentile their image is scaled by.  Without it they
       found 4% less white matter. */
    if (o.net)
        for (i = 0; i < n; i++)
            im->raw[i] = 1.0f;
    img = (float *)malloc(sizeof(float) * ng);
    ret = img ? CAT_SegmentGridImage(im->den, im->raw, im->dims, g2r, gdims, img) : 2;
    if (!ret && im->mask)
    {
        gmask = (unsigned char *)malloc(ng);
        /* T1Prep keeps what the networks say at the rim of the brain */
        ret = gmask ? mask_on_grid(im->mask, im->dims, g2r, gdims, o.net != NULL, gmask) : 2;
    }
    if (ret)
        goto done;
    free(im->raw);
    free(im->mask);
    im->raw = NULL;
    im->mask = NULL;
    if (!out->corrected)
    {
        free(im->den);
        im->den = NULL;
    }
    if (o.verbose)
        printf("Working grid: %d x %d x %d voxels of %.3f x %.3f x %.3f mm in template space; the "
               "stages on it print volumes of that space\n",
               gdims[0], gdims[1], gdims[2], gvox[0], gvox[1], gvox[2]);

    /* 2. the stages on it */
    o.vox = 0.0;
    g.y = out->y;
    g.jac = out->jac;
    if (((out->label || o.keep_grid) && !(g.label = (float *)malloc(sizeof(float) * ng))) ||
        ((out->prob || o.keep_grid) && !(g.prob = (unsigned char *)malloc(3 * ng))) ||
        ((out->iy || o.keep_grid) && !(g.iy = (float *)malloc(sizeof(float) * 3 * ng))) ||
        (out->las && !(g.las = (float *)malloc(sizeof(float) * ng))) ||
        (out->wmh && !(g.wmh = (float *)malloc(sizeof(float) * ng))) ||
        (out->corrected && !(gbias = (float *)malloc(sizeof(float) * ng))))
    {
        ret = 2;
        goto done;
    }
    ret = segment_image(img, gdims, grid->mat, gvox, priors, gmask, to_templates, &o, &g, gbias,
                        res);
    if (ret)
        goto done;
    free(img);
    img = NULL;

    /* 3. back to the image */
    det = CAT_AffineDet(g2i);
    scale_volumes(res, fabs(det) * vox[0] * vox[1] * vox[2] / (gvox[0] * gvox[1] * gvox[2]));
    if (out->label)
        CAT_SegmentGridSample(g.label, gdims, grid->from_image, CAT_GRID_LINEAR, dims, out->label);
    if (out->las)
        CAT_SegmentGridSample(g.las, gdims, grid->from_image, CAT_GRID_LINEAR, dims, out->las);
    if (out->wmh)
        CAT_SegmentGridSample(g.wmh, gdims, grid->from_image, CAT_GRID_LINEAR, dims, out->wmh);
    if (out->corrected)
        ret = corrected_on_image(im, src, dims, gbias, gdims, grid->from_image, out->corrected);
    if (!ret && out->prob)
        ret = fractions_on_image(g.prob, gdims, grid->from_image, dims, out->prob);
    if (ret)
        goto done;
    if (out->iy)
        inverse_on_image(g.iy, gdims, grid->from_image, dims, out->iy);
    for (i = 0; out->y && i < nt; i++)
    {
        const double p[3] = {out->y[i], out->y[nt + i], out->y[2 * nt + i]};
        double q[3];

        map_point(g2i, p, q);
        for (k = 0; k < 3; k++)
            out->y[k * nt + i] = (float)q[k];
    }
    for (i = 0; out->jac && i < nt; i++)
        out->jac[i] = (float)(out->jac[i] * det);
    if (res->part_done)
    {
        const double t1 = wall_time();

        ret = reslice_hemi(&res->lh, gdims, grid->from_image, g2i, dims, vox, opts->vox, o.border);
        if (!ret)
            ret = reslice_hemi(&res->rh, gdims, grid->from_image, g2i, dims, vox, opts->vox,
                               o.border);
        ret = without_hemispheres(ret, res);
        res->time_part += wall_time() - t1;
    }
    memcpy(grid->dims, gdims, sizeof(grid->dims));
    /* with the networks the grid lies under a registration that is zoomed */
    CAT_AffineMul(to_templates, grid->mat, grid->mat);
    if (!ret && o.keep_grid)
    {
        grid->label = g.label;
        grid->prob = g.prob;
        grid->iy = g.iy;
        g.label = g.iy = NULL;
        g.prob = NULL;
    }

done:
    free(img);
    free(gmask);
    free(gbias);
    free(g.label);
    free(g.prob);
    free(g.iy);
    free(g.las);
    free(g.wmh);
    return ret;
}

/* The two-pass segmentation of T1Prep: the affine registration on the image
   as it came, the SANLM filter at the resolution of the image, and the
   segmentation of the filtered image with that affine -- on the working grid
   in template space (opts->grid > 0), or on the grid of the image. */
static int
segment_two_pass(const float *src, const int dims[3], const double mat[16], const double vox[3],
                 const CAT_SegmentPriors *priors, const unsigned char *mask,
                 const CAT_SegmentOpts *opts, const CAT_SegmentOutputs *out,
                 CAT_SegmentResult *res)
{
    static const double eye[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    const size_t n = (size_t)dims[0] * dims[1] * dims[2];
    const double t0 = wall_time();
    CAT_SegmentOpts o = *opts;
    CAT_UnifiedSegOpts first = opts->uniseg;
    CAT_UnifiedSegResult ra;
    Ordered im;
    double grid_affine[16], to_templates[16];
    int ret;
    size_t i;

    memset(&ra, 0, sizeof(ra));
    memset(&im, 0, sizeof(im));
    if (CAT_SegmentGridRas(mat, dims, im.perm, im.flip, im.dims, im.mat))
        return 1;
    im.raw = (float *)malloc(sizeof(float) * n);
    im.den = (float *)malloc(sizeof(float) * n);
    im.mask = (mask || o.net) ? (unsigned char *)malloc(n) : NULL;
    ret = (!im.raw || !im.den || (!im.mask && (mask || o.net)))
              ? 2
              : begin(&o, "affine registration");
    if (ret)
        goto done;
    CAT_SegmentGridReorder(src, dims, im.perm, im.flip, 0, sizeof(float), im.raw);
    for (i = 0; i < n; i++)
        if (!isfinite(im.raw[i]))
            im.raw[i] = 0.0f;
    if (mask)
        CAT_SegmentGridReorder(mask, dims, im.perm, im.flip, 0, 1, im.mask);

    /* 1. the affine registration, from the image without any filter */
    first.sanlm = 0;
    first.ornlm = 0;
    first.noise = 0.0;
    ret = uniseg_code(CAT_UnifiedSegAffine(im.raw, im.dims, im.mat, priors->templates,
                                           priors->tdims, priors->tmat, mask ? im.mask : NULL,
                                           NULL, &first, &ra));
    if (ret)
        goto done;
    o.uniseg.affine_mode = CAT_USEG_AFFINE_FIXED;

    /* 2. the filter; it must not create voxels with data */
    memcpy(im.den, im.raw, sizeof(float) * n);
    if (o.denoise)
    {
        const double t1 = wall_time();

        if ((ret = begin(&o, "denoising")) != 0)
            goto done;
        sanlm(im.den, 3, 1, 0, 1.0, im.dims);
        if (o.verbose)
            printf("SANLM filter: %.1f s\n", wall_time() - t1);
    }
    if (out->denoised)
        CAT_SegmentGridReorder(im.den, dims, im.perm, im.flip, 1, sizeof(float), out->denoised);
    memcpy(grid_affine, ra.affine, sizeof(grid_affine));
    memcpy(to_templates, eye, sizeof(to_templates));
    if (o.net)
    {
        double inv[16];

        ret = begin(&o, "skull-stripping");
        if (!ret)
            ret = strip_brain(&im, ra.affine, &o, grid_affine, res);
        if (!ret && affine_inverse(grid_affine, inv))
            ret = 3;
        if (ret)
            goto done;
        CAT_AffineMul(ra.affine, inv, to_templates);
    }
    o.uniseg.skullstripped = ra.skullstripped; /* decided on the whole image */

    /* 3. the segmentation */
    if (o.grid > 0.0)
        ret = segment_on_grid(src, dims, mat, vox, &im, priors, grid_affine, to_templates, &o, out,
                              res);
    else
    {
        for (i = 0; i < n; i++)
            if (im.raw[i] == 0.0f)
                im.den[i] = 0.0f;
        CAT_SegmentGridReorder(im.den, dims, im.perm, im.flip, 1, sizeof(float), im.raw);
        free(im.den);
        im.den = NULL;
        ret = segment_image(im.raw, dims, mat, vox, priors, mask, ra.affine, &o, out, NULL, res);
    }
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
    free(im.raw);
    free(im.den);
    free(im.mask);
    if (ret)
        CAT_SegmentResultFree(res);
    return ret;
}

/* The quality of the image as it came, from its label map. */
static int
rate_image(const float *src, const float *label, const int dims[3], const double mat[16],
           const double vox[3], int verbose, CAT_SegmentResult *res)
{
    const double t = wall_time();

    if (CAT_ImageQA(src, label, dims, mat, vox, &res->quality))
        return 1;
    res->quality_done = 1;
    res->time_quality = wall_time() - t;
    res->time_total += res->time_quality;
    if (verbose)
        printf("Image quality: IQR %.2f, SIQR %.2f (1 best, 6 worst): %.1f s\n", res->quality.iqr,
               res->quality.siqr, res->time_quality);
    return 0;
}

/**
 * \brief Segment a T1-weighted image: unified segmentation, local
 *        normalisation, AMAP and the partition into hemispheres.
 *
 * See the header.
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
 * \param out       (out) optional (NULL): the maps to compute
 * \param res       (out) summary and hemisphere maps; release with
 *                        CAT_SegmentResultFree().  After a failure it holds
 *                        nothing that has to be freed
 * \return 0 on success, else why it failed (1 to 9; see the header)
 */
int CAT_Segment(const float *src, const int dims[3], const double mat[16],
                const double voxelsize[3], const CAT_SegmentPriors *priors,
                const unsigned char *mask, const CAT_SegmentOpts *opts,
                const CAT_SegmentOutputs *out, CAT_SegmentResult *res)
{
    static const CAT_SegmentOutputs none;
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
    if (!out)
        out = &none;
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
    if (priors->wmh && (priors->wdims[0] < 2 || priors->wdims[1] < 2 || priors->wdims[2] < 2))
        return 1;
    if (out->wmh && !(o.lesions && priors->wmh && priors->atlas && priors->guard))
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
    if (o.grid > 0.0 || o.denoise)
        k = segment_two_pass(src, dims, mat, vox, priors, mask, &o, out, res);
    else
    {
        if (out->denoised)
            memcpy(out->denoised, src, sizeof(float) * dims[0] * dims[1] * dims[2]);
        k = segment_image(src, dims, mat, vox, priors, mask, NULL, &o, out, NULL, res);
    }
    if (!k && o.verbose)
        printf("Final segmentation: CSF %.1f  GM %.1f  WM %.1f ml\n", res->volume[0],
               res->volume[1], res->volume[2]);
    if (!k && out->label)
    {
        k = begin(&o, "image quality");
        if (!k)
            k = rate_image(src, out->label, dims, mat, vox, o.verbose, res);
        if (k)
            CAT_SegmentResultFree(res);
    }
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
    CAT_AffineMul(iaff, tmat, a); /* template voxel -> image mm */
    CAT_AffineMul(imat, a, m);    /* -> image voxel */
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
            res->grid.dims[0], res->grid.dims[1], res->grid.dims[2], o.denoise);
    fprintf(fp, "  \"unified_seg\": {\"skullstripped\": %d, \"head_coverage\": %.4f, "
                "\"mutual_information\": %.6g, \"log_likelihood\": %.6g,\n    ",
            res->uniseg.skullstripped, res->uniseg.head_coverage, res->uniseg.affine_ll,
            res->uniseg.ll);
    if (!res->net_done)
        fprintf(fp, "\"shooting\": {\"iterations\": %d, \"det_min\": %.6g, \"det_max\": %.6g, "
                    "\"hotspot_corrections\": %d,\n    \"step_halvings\": %d, "
                    "\"steps_reverted\": %d},\n    ",
                res->uniseg.shoot.iterations, res->uniseg.shoot.det_min,
                res->uniseg.shoot.det_max, res->uniseg.shoot.hotspot_corrections,
                res->uniseg.shoot.step_halvings, res->uniseg.shoot.steps_reverted);
    json_triple(fp, "pve_mean", res->uniseg.pve_mean, ",\n    ");
    fprintf(fp, "\"volume_ml\": {\"CSF\": %.3f, \"GM\": %.3f, \"WM\": %.3f},\n    \"affine\": [",
            res->uniseg.pve_volume[2], res->uniseg.pve_volume[0], res->uniseg.pve_volume[1]);
    for (k = 0; k < 16; k++)
        fprintf(fp, "%.9g%s", res->uniseg.affine[k], (k < 15) ? ", " : "]},\n");
    fprintf(fp, "  \"networks\": {\"done\": %d", res->net_done);
    if (res->net_done)
        fprintf(fp, ", \"brain_ml\": %.3f, \"scale\": %.5f, \"bias_fwhm\": %g, "
                    "\"noncortical_gm_ml\": %.3f",
                res->net_brain_ml, res->net_scale, CAT_USEG_LABEL_FWHM, res->noncortical_gm_ml);
    fprintf(fp, "},\n");

    fprintf(fp, "  \"dura\": {\"rim_ml\": %.3f, \"done\": %d", res->rim.ml, res->dura_done);
    if (res->dura_done)
        fprintf(fp, ", \"strips\": %d, \"wm_ml\": %.3f, \"tissue_ml\": %.3f", res->dura.n_strips,
                res->dura.wm_ml, res->dura.tissue_ml);
    fprintf(fp, "},\n  \"vessels\": {\"done\": %d", res->vessels_done);
    if (res->vessels_done)
        fprintf(fp, ", \"tissue_ml\": %.3f, \"wm_ml\": %.3f", res->vessels.ml,
                res->vessels.wm_ml);
    fprintf(fp, "},\n  \"lesions\": {\"done\": %d", res->lesions_done);
    if (res->lesions_done)
        fprintf(fp, ", \"ml\": %.3f", res->lesions_ml);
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
    fprintf(fp, "},\n  \"quality\": ");
    if (res->quality_done)
        CAT_ImageQAWriteJson(fp, &res->quality);
    else
        fprintf(fp, "{}");
    fprintf(fp, ",\n  \"seconds\": {\"unified_seg\": %.2f, \"dura\": %.2f, \"las\": %.2f, "
                "\"amap\": %.2f, \"partition\": %.2f, \"quality\": %.2f, \"total\": %.2f}\n}\n",
            res->time_useg, res->time_dura, res->time_las, res->time_amap, res->time_part,
            res->time_quality, res->time_total);
    return fclose(fp) ? 1 : 0;
}
