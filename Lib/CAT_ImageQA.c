/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Quality of a T1-weighted image, measured with its segmentation, as CAT12 does
 * (cat_vol_qa201901x.m).  See CAT_ImageQA.h.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "genus0.h"
#include "CAT_Cat12Approx.h"
#include "CAT_Cat12Utils.h"
#include "CAT_GeodesicShoot.h"
#include "CAT_ImageQA.h"
#include "CAT_Math.h"
#include "CAT_SafeAlloc.h"
#include "CAT_SegmentGrid.h"
#include "CAT_Vol.h"

#define RES_FINE 0.8  /* mm: an image with smaller voxels is brought to 1 mm */
#define RES_NOISE 2.3 /* mm: voxel size at which the noise is measured */
#define MARGIN 4      /* mm around the brain that are kept */
#define MIN_CSF 400.0 /* mm^3 of pure CSF that are enough to measure noise in */

/* The image, its label map and its bias field on the grid the measures are taken on. */
typedef struct
{
    float *img, *seg, *field;
    int d[3];
    double vox[3];
    size_t n;
} Scan;

/* ------------------------------------------------------------- small helpers */

/* Median of v inside of a mask; NAN if that is empty. */
static double
median_in(const float *v, const unsigned char *in, size_t n)
{
    float *buf = SAFE_MALLOC(float, n);
    double median = NAN;
    ptrdiff_t m = 0;
    size_t i;

    for (i = 0; i < n; i++)
        if (in[i])
            buf[m++] = v[i];
    if (m)
        median = 0.5 * ((double)select_kth_float(buf, m, (m - 1) / 2) +
                        (double)select_kth_float(buf, m, m / 2));
    free(buf);
    return median;
}

/* Standard deviation of v inside of a mask; NAN with less than two voxels. */
static double
sd_in(const float *v, const unsigned char *in, size_t n)
{
    return get_masked_std_array((void *)v, (int)n, (unsigned char *)in, DT_FLOAT32);
}

/* The voxels labelled between two values, as a mask that is returned. */
static unsigned char *
labelled(const Scan *s, float above, float below, unsigned char *mask)
{
    size_t i;

    for (i = 0; i < s->n; i++)
        mask[i] = s->seg[i] > above && s->seg[i] < below;
    return mask;
}

/* A smooth field through the values of v inside of a mask; 0 if there are none. */
static float *
field_through(const float *v, const unsigned char *in, const int d[3])
{
    const size_t n = (size_t)d[0] * d[1] * d[2];
    float *f = SAFE_CALLOC(float, n);
    size_t i;

    for (i = 0; i < n; i++)
        if (in[i])
            f[i] = v[i];
    if (cat12_vol_approx(f, d))
        memset(f, 0, sizeof(float) * n);
    return f;
}

/* ------------------------------------------------------------- the brain alone */

/* Scale the image to white matter 1 and divide it by its bias field, which is
   estimated there and kept; 1 if there is no white matter or it is not positive. */
static int
divide_by_bias(Scan *s)
{
    unsigned char *wm = SAFE_MALLOC(unsigned char, s->n);
    double level;
    size_t i;

    morph_box(labelled(s, 2.25f, FLT_MAX, wm), wm, s->d, 1, MORPH_BOX_ERODE);
    for (i = 0; i < s->n; i++)
        wm[i] |= s->seg[i] > 2.95f;
    level = median_in(s->img, wm, s->n);
    if (level > 0.0)
    {
        for (i = 0; i < s->n; i++)
            s->img[i] = (float)(s->img[i] / level);
        s->field = field_through(s->img, wm, s->d);
        for (i = 0; i < s->n; i++)
            s->img[i] = (s->field[i] > 0.0f) ? s->img[i] / s->field[i] : 0.0f;
    }
    free(wm);
    return !(level > 0.0);
}

/* Bring one map to voxels of 1 mm: d of them, smoothed a little before.  The grid is
   that of cat_vol_resize(..., 'interphdr', V, 1, 1). */
static void
to_1mm(float **map, const Scan *s, const int d[3])
{
    float *out = SAFE_MALLOC(float, (size_t)d[0] * d[1] * d[2]);
    double m[16] = {0.0}, fwhm[3];
    int k;

    for (k = 0; k < 3; k++)
    {
        fwhm[k] = fmin(fmax((1.0 - s->vox[k]) * (1.0 - s->vox[k]), 0.2), 2.0);
        m[5 * k] = 1.0 / s->vox[k];
        m[4 * k + 3] = 0.5 * (1.0 + s->d[k] * s->vox[k] - d[k]) / s->vox[k] - 1.0;
    }
    m[15] = 1.0;
    CAT_SpmSmooth(*map, s->d, fwhm);
    CAT_SegmentGridSample(*map, s->d, m, CAT_GRID_LINEAR, d, out);
    free(*map);
    *map = out;
}

/* Cut the maps to the box around the brain; 1 if there is none. */
static int
crop(Scan *s)
{
    const int d[3] = {s->d[0], s->d[1], s->d[2]};
    int lo[3] = {d[0], d[1], d[2]}, hi[3] = {-1, -1, -1}, k, x, y, z;
    size_t i = 0, j = 0;

    for (z = 0; z < d[2]; z++)
        for (y = 0; y < d[1]; y++)
            for (x = 0; x < d[0]; x++, i++)
            {
                const int p[3] = {x, y, z};

                for (k = 0; k < 3 && s->seg[i] > 1.5f; k++)
                {
                    lo[k] = (p[k] < lo[k]) ? p[k] : lo[k];
                    hi[k] = (p[k] > hi[k]) ? p[k] : hi[k];
                }
            }
    if (hi[0] < 0)
        return 1;
    for (k = 0; k < 3; k++)
    {
        const int margin = (int)fmax(1.0, rint(MARGIN / s->vox[k]));

        lo[k] = (lo[k] > margin) ? lo[k] - margin : 0;
        hi[k] = (hi[k] + margin < d[k]) ? hi[k] + margin : d[k] - 1;
        s->d[k] = hi[k] - lo[k] + 1;
    }
    for (z = lo[2]; z <= hi[2]; z++)
        for (y = lo[1]; y <= hi[1]; y++)
            for (x = lo[0]; x <= hi[0]; x++, j++)
            {
                i = ((size_t)z * d[1] + y) * d[0] + x;
                s->img[j] = s->img[i];
                s->seg[j] = s->seg[i];
                s->field[j] = s->field[i];
            }
    s->n = j;
    return 0;
}

/* Take what hangs on the brain by less than about 4 mm out of the label map. */
static void
drop_pieces(Scan *s)
{
    double vxr[3];
    int ss[3], rd[3];
    float *small = cat12_vol_reduce(s->seg, s->d, s->vox, 2.0, 32, ss, rd, vxr);
    const size_t nr = (size_t)rd[0] * rd[1] * rd[2];
    unsigned char *core = SAFE_MALLOC(unsigned char, nr);
    float *keep = SAFE_MALLOC(float, s->n);
    size_t i;

    for (i = 0; i < nr; i++)
        core[i] = small[i] > 0.9f;
    morph_box(core, core, rd, 1, MORPH_BOX_ERODE);
    cat12_vol_morph_lab(core, rd);
    morph_box(core, core, rd, 1, MORPH_BOX_DILATE);
    for (i = 0; i < nr; i++)
        small[i] = core[i];
    cat12_vol_dereduce(small, rd, ss, s->d, keep);
    for (i = 0; i < s->n; i++)
        if (keep[i] <= 0.5f)
            s->seg[i] = 0.0f;
    free(small);
    free(core);
    free(keep);
}

/* The brain in RAS order, bias-corrected, in voxels of 1 mm if they were smaller;
   1 without one. */
static int
prepare(const float *image, const float *label, const int dims[3], const double mat[16],
        const double vox[3], Scan *s)
{
    unsigned char *gap;
    double rmat[16];
    int perm[3], flip[3], d[3], k;
    size_t i;

    if (CAT_SegmentGridRas(mat, dims, perm, flip, s->d, rmat))
        return 1;
    s->n = (size_t)dims[0] * dims[1] * dims[2];
    s->img = SAFE_MALLOC(float, s->n);
    s->seg = SAFE_MALLOC(float, s->n);
    CAT_SegmentGridReorder(image, dims, perm, flip, 0, sizeof(float), s->img);
    CAT_SegmentGridReorder(label, dims, perm, flip, 0, sizeof(float), s->seg);
    for (i = 0; i < s->n; i++)
        if (!isfinite(s->img[i]) || !isfinite(s->seg[i]))
            s->img[i] = s->seg[i] = 0.0f;
    for (k = 0; k < 3; k++)
        s->vox[k] = vox[perm[k]];
    if (divide_by_bias(s))
        return 1;
    if (vox[0] < RES_FINE || vox[1] < RES_FINE || vox[2] < RES_FINE)
    {
        for (k = 0; k < 3; k++) /* odd stays odd, and even even */
            d[k] = 2 * (int)ceil(s->d[k] * s->vox[k] / 2.0) + s->d[k] % 2;
        to_1mm(&s->img, s, d);
        to_1mm(&s->seg, s, d);
        to_1mm(&s->field, s, d);
        for (k = 0; k < 3; k++)
        {
            s->d[k] = d[k];
            s->vox[k] = 1.0;
        }
        s->n = (size_t)d[0] * d[1] * d[2];
    }
    if (crop(s))
        return 1;

    /* no data: outside of the label map, and patches of zeros (a face cut off) */
    gap = SAFE_MALLOC(unsigned char, s->n);
    for (i = 0; i < s->n; i++)
        gap[i] = s->img[i] == 0.0f;
    morph_box(gap, gap, s->d, 1, MORPH_BOX_OPEN);
    for (i = 0; i < s->n; i++)
        if (gap[i] || !(s->seg[i] > 0.0f))
            s->img[i] = s->seg[i] = 0.0f;
    free(gap);
    drop_pieces(s);
    return 0;
}

/* ------------------------------------------------------------ pure tissues */

/* Voxels labelled within a quarter of cls that are more than 1 mm away from any whose
   label is three quarters off or more. */
static unsigned char *
pure_tissue(const Scan *s, float cls)
{
    unsigned char *mask = SAFE_MALLOC(unsigned char, s->n);
    size_t i;

    for (i = 0; i < s->n; i++)
        mask[i] = fabsf(s->seg[i] - cls) >= 0.75f;
    cat12_vol_morph_distdilate(mask, s->d, 1.0, s->vox);
    for (i = 0; i < s->n; i++)
        mask[i] = !mask[i] && fabsf(s->seg[i] - cls) < 0.25f;
    return mask;
}

/* Take CSF near the surface of the brain out of a mask. */
static void
keep_deep(unsigned char *csf, const Scan *s)
{
    float *out = SAFE_MALLOC(float, s->n);
    size_t i;

    for (i = 0; i < s->n; i++)
        out[i] = s->seg[i] < 1.0f || s->img[i] == 0.0f;
    cat12_vol_smooth3X(out, s->d, 16.0);
    for (i = 0; i < s->n; i++)
        csf[i] &= out[i] < 0.25f;
    free(out);
}

/* Take voxels darker by a limit than most of the 26 around them out of white matter:
   vessels, perivascular spaces, partial volumes.  Neighbours outside of it do not
   count as brighter.  In CAT12 this is a median filter of the 27. */
static void
drop_dark(unsigned char *wm, const float *img, const int d[3], double limit)
{
    const size_t n = (size_t)d[0] * d[1] * d[2];
    const ptrdiff_t nx = d[0], nxy = (ptrdiff_t)d[0] * d[1];
    unsigned char *in = SAFE_MALLOC(unsigned char, n);
    int x, y, z, a, b, c;

    memcpy(in, wm, n);
    for (z = 1; z < d[2] - 1; z++)
        for (y = 1; y < d[1] - 1; y++)
            for (x = 1; x < d[0] - 1; x++)
            {
                const ptrdiff_t i = z * nxy + y * nx + x;
                int brighter = 0;

                if (!in[i])
                    continue;
                for (c = -1; c <= 1; c++)
                    for (b = -1; b <= 1; b++)
                        for (a = -1; a <= 1; a++)
                        {
                            const ptrdiff_t j = i + c * nxy + b * nx + a;

                            brighter += in[j] && img[j] - img[i] > limit;
                        }
                if (brighter >= 14)
                    wm[i] = 0;
            }
    free(in);
}

/* ------------------------------------------------- image with fixed levels */

/* An image with CSF 1/3, GM 2/3 and WM 1, linear in between.  Without CSF (NAN) 0 is
   its level. */
static float *
normalised(const float *img, size_t n, const double level[3])
{
    const double csf = isfinite(level[0]) ? level[0] : 0.0;
    float *out = SAFE_MALLOC(float, n);
    size_t i;

    for (i = 0; i < n; i++)
    {
        const double v = img[i];

        if (v < csf)
            out[i] = (csf > 0.0) ? (float)(v / csf / 3.0) : 0.0f;
        else if (v < level[1])
            out[i] = (float)((1.0 + (v - csf) / (level[1] - csf)) / 3.0);
        else if (v < level[2])
            out[i] = (float)((2.0 + (v - level[1]) / (level[2] - level[1])) / 3.0);
        else
            out[i] = (float)(v / level[2]);
    }
    return out;
}

/* Blood vessels: what is brighter than white matter and labelled below grey matter.
   Returns for every voxel the nearest one that is none. */
static unsigned int *
beside_vessels(const float *norm, const unsigned char *wm, const Scan *s)
{
    float *no_vessel = SAFE_MALLOC(float, s->n), *dist = SAFE_MALLOC(float, s->n);
    unsigned int *nearest = SAFE_MALLOC(unsigned int, s->n);
    unsigned char *tissue = SAFE_MALLOC(unsigned char, s->n);
    size_t i;

    for (i = 0; i < s->n; i++)
        no_vessel[i] = !(norm[i] > 1.15f && s->seg[i] < 2.0f && !wm[i]);
    cat12_vbdist(no_vessel, labelled(s, 1.0f, FLT_MAX, tissue), s->d, NULL, dist, nearest);
    free(no_vessel);
    free(dist);
    free(tissue);
    return nearest;
}

/* Give vessels the intensity of what lies beside them, if it is lower. */
static void
drop_vessels(float *norm, const unsigned int *nearest, size_t n)
{
    size_t i;

    for (i = 0; nearest && i < n; i++)
        norm[i] = fminf(norm[i], norm[nearest[i]]);
}

/* ------------------------------------------------------ effective resolution */

/* How steep the image is at the voxels of at, with its intensities limited to lo
   and hi: half of the sum of the differences across a voxel, over vox^power.  It is
   measured inside of a mask, at the steepest of a voxel and those that share a face
   with it; where the image is flat there is no measurement. */
static double
steepness(const float *img, float lo, float hi, double power, const unsigned char *in,
          const unsigned char *at, const Scan *s)
{
    const size_t step[3] = {1, s->d[0], (size_t)s->d[0] * s->d[1]};
    float *v = SAFE_MALLOC(float, s->n), *g = SAFE_MALLOC(float, s->n), *field;
    unsigned char *steep = SAFE_MALLOC(unsigned char, s->n);
    double median, width[3];
    int d[3] = {s->d[0], s->d[1], s->d[2]}, k;
    size_t i;

    for (k = 0; k < 3; k++)
        width[k] = 2.0 * pow(s->vox[k], power);
    for (i = 0; i < s->n; i++)
        v[i] = fminf(fmaxf(img[i], lo), hi);
    for (i = 0; i < s->n; i++)
    {
        const int p[3] = {(int)(i % d[0]), (int)(i / step[1] % d[1]), (int)(i / step[2])};

        g[i] = 0.0f;
        for (k = 0; k < 3; k++)
            g[i] += (float)(fabsf(v[(p[k] < d[k] - 1) ? i + step[k] : i] -
                                  v[(p[k] > 0) ? i - step[k] : i]) / width[k]);
        steep[i] = in[i] && g[i] > 0.0f;
    }
    localstat3(g, steep, d, 1, F_MAX, 1, 1, DT_FLOAT32);
    field = field_through(g, steep, d);
    median = median_in(field, at, s->n);
    free(v);
    free(g);
    free(steep);
    free(field);
    return median;
}

/* How much steeper the image is at the border of the white matter of a label map
   than inside of it, where only noise makes it steep; NAN without a border.  seg comes
   back as it was used: smoothed a little, white matter 3. */
static double
edge_contrast(const float *norm, float *seg, const Scan *s)
{
    unsigned char *wm = SAFE_MALLOC(unsigned char, s->n);
    unsigned char *inner = SAFE_MALLOC(unsigned char, s->n);
    unsigned char *border = SAFE_MALLOC(unsigned char, s->n);
    unsigned char *at = SAFE_MALLOC(unsigned char, s->n);
    float *img = SAFE_MALLOC(float, s->n);
    int d[3] = {s->d[0], s->d[1], s->d[2]}, k;
    double contrast, noise, fwhm[3];
    size_t i;

    cat12_vol_smooth3X(seg, d, 0.2);
    for (i = 0; i < s->n; i++)
    {
        wm[i] = seg[i] > 2.5f;
        if (wm[i])
            seg[i] = 3.0f;
        img[i] = fmaxf(norm[i], 2.0f / 3.0f);
    }
    noise = sd_in(norm, wm, s->n);
    for (k = 0; k < 3; k++) /* fmin(): not NAN, and no width from a voxel of 1e30 */
        fwhm[k] = fmin(noise, 1.0) / (s->vox[k] * s->vox[k]);
    CAT_SpmSmooth(img, d, fwhm);
    for (i = 0; i < s->n; i++) /* where the image contradicts the label map */
        at[i] = seg[i] == 0.0f || fabsf(seg[i] / 3.0f - img[i]) > 0.5f;
    cat12_vol_morph_dilate(at, d, 1.0, s->vox);
    morph_box(wm, border, d, 1, MORPH_BOX_DILATE);
    morph_box(wm, inner, d, 1, MORPH_BOX_ERODE);
    for (i = 0; i < s->n; i++)
    {
        border[i] &= !inner[i];
        at[i] = border[i] && !at[i];
    }
    contrast = steepness(img, 2.0f / 3.0f, 1.0f, 0.5, border, at, s) -
               steepness(img, 1.0f, FLT_MAX, 0.75, wm, at, s);
    free(wm);
    free(inner);
    free(border);
    free(at);
    free(img);
    return contrast;
}

/* The effective resolution, 0 for a sharp image (estimateECR0old).  Of three borders
   of white matter the one with the most contrast counts: that of the label map, and
   one voxel to either side of it, in case the segmentation is off. */
static double
effective_resolution(const float *norm, const Scan *s, double noise)
{
    static const int moves[2] = {MORPH_BOX_ERODE, MORPH_BOX_DILATE};
    float *seg = SAFE_MALLOC(float, s->n), *hard = SAFE_MALLOC(float, s->n);
    unsigned char *wm = SAFE_MALLOC(unsigned char, s->n);
    int d[3] = {s->d[0], s->d[1], s->d[2]}, k;
    double best;
    size_t i;

    memcpy(seg, s->seg, sizeof(float) * s->n);
    best = edge_contrast(norm, seg, s);
    for (i = 0; i < s->n; i++)
        hard[i] = roundf(seg[i]);
    for (k = 0; k < 2; k++)
    {
        for (i = 0; i < s->n; i++)
            wm[i] = hard[i] > 2.5f;
        morph_box(wm, wm, d, 1, moves[k]);
        for (i = 0; i < s->n; i++)
            seg[i] = fminf(hard[i], 2.0f) + wm[i];
        best = fmax(best, edge_contrast(norm, seg, s));
    }
    free(seg);
    free(hard);
    free(wm);
    return isfinite(best) ? fmax(0.0, 0.25 - (best + 0.25 * noise)) : NAN;
}

/* ------------------------------------------------- Euler characteristic of WM */

/* The part of v above a level (or up to it) but for its largest piece is moved to the
   other side of the level. */
static void
one_piece(float *v, const int d[3], float level, int above, unsigned char *mask)
{
    const size_t n = (size_t)d[0] * d[1] * d[2];
    size_t i;

    for (i = 0; i < n; i++)
        mask[i] = (v[i] > level) == above;
    cat12_vol_morph_lab(mask, d);
    for (i = 0; i < n; i++)
        if ((v[i] > level) == above && !mask[i])
            v[i] = above ? level - 0.01f : level + 0.01f;
}

/* Euler characteristic of the surface of v at a level and its area in mm^2; 1 if
   there is none. */
static int
surface(const float *v, const int d[3], const double vox[3], float level, double *euler,
        double *area)
{
    const size_t n = (size_t)d[0] * d[1] * d[2];
    unsigned short *in = SAFE_MALLOC(unsigned short, n);
    genus0parameters g;
    size_t i, found = 0;
    int k, t, failed;

    for (i = 0; i < n; i++)
        found += in[i] = v[i] > level;
    genus0init(&g);
    for (k = 0; k < 3; k++)
        g.dims[k] = d[k];
    g.input = in;
    g.value = g.alt_value = g.contour_value = g.alt_contour_value = 1;
    g.any_genus = 1;
    failed = !found || genus0(&g) || g.tri_count < 1;
    if (!failed)
    {
        /* a closed surface has three edges for two triangles */
        *euler = g.vert_count - 0.5 * g.tri_count;
        *area = 0.0;
        for (t = 0; t < g.tri_count; t++)
        {
            double e[2][3], c[3];

            for (k = 0; k < 3; k++)
            {
                const float *p = g.vertices + (size_t)k * g.vert_count;
                const int *tri = g.triangles + t;

                e[0][k] = vox[k] * (p[tri[g.tri_count]] - p[tri[0]]);
                e[1][k] = vox[k] * (p[tri[2 * g.tri_count]] - p[tri[0]]);
            }
            for (k = 0; k < 3; k++)
                c[k] = e[0][(k + 1) % 3] * e[1][(k + 2) % 3] -
                       e[0][(k + 2) % 3] * e[1][(k + 1) % 3];
            *area += 0.5 * sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
        }
    }
    genus0destruct(&g);
    free(in);
    return failed;
}

/* How many handles the white matter in the image has, for its size (estimateFEC):
   from the surfaces at five levels between grey and white matter, in voxels of about
   2 mm.  img is given up. */
static double
euler_measure(float *img, const Scan *s)
{
    const int thin = s->vox[0] < 1.5 && s->vox[1] < 1.5 && s->vox[2] < 1.5;
    unsigned char *wm = SAFE_MALLOC(unsigned char, s->n), *mask;
    float *top, *map;
    double fwhm[3], vxr[3], euler = 0.0, first_area = NAN, e, area;
    int d[3] = {s->d[0], s->d[1], s->d[2]}, ss[3], rd[3], k, found = 0, x, y, z;
    size_t i;

    for (k = 0; k < 3; k++)
        fwhm[k] = fmax(0.2, 1.4 - 0.6 * s->vox[k]);
    CAT_SpmSmooth(img, d, fwhm);
    top = SAFE_MALLOC(float, s->n);
    memcpy(top, img, sizeof(float) * s->n);
    if (thin)
        localstat3(top, labelled(s, 2.0f, FLT_MAX, wm), d, 1, F_MAX, 1, 1, DT_FLOAT32);
    for (i = 0; i < s->n; i++)
        top[i] = (s->seg[i] > 0.0f) ? fmaxf(3.0f * top[i] - 2.0f, 0.0f) : 0.0f;

    /* the mean of a block and its maximum */
    map = cat12_vol_reduce(top, d, s->vox, 2.0, 32, ss, rd, vxr);
    for (z = 0, i = 0; z < rd[2]; z++)
        for (y = 0; y < rd[1]; y++)
            for (x = 0; x < rd[0]; x++, i++)
            {
                float most = 0.0f;
                int a, b, c;

                for (c = z * ss[2]; c < (z + 1) * ss[2] && c < d[2]; c++)
                    for (b = y * ss[1]; b < (y + 1) * ss[1] && b < d[1]; b++)
                        for (a = x * ss[0]; a < (x + 1) * ss[0] && a < d[0]; a++)
                            most = fmaxf(most, top[((size_t)c * d[1] + b) * d[0] + a]);
                if (map[i] > 0.0f)
                    map[i] += most;
            }
    mask = SAFE_MALLOC(unsigned char, (size_t)rd[0] * rd[1] * rd[2]);
    for (k = 0; k < 5; k++)
    {
        const float level = 0.25f + 0.0625f * k;

        one_piece(map, rd, level, 1, mask);
        one_piece(map, rd, level, 0, mask);
        if (surface(map, rd, vxr, level, &e, &area))
            continue;
        if (k == 0)
            first_area = area;
        euler += fabs(e - 2.0) + 2.0;
        found++;
    }
    free(wm);
    free(top);
    free(map);
    free(mask);
    return found ? 10.0 * sqrt(euler / found / log(first_area / 250000.0 + 1.0)) : NAN;
}

/* ----------------------------------------------------------- noise, contrast */

/* What is measured of a pure tissue in voxels of about RES_NOISE. */
typedef struct
{
    double level;  /* its median */
    double noise;  /* median of the standard deviation among a voxel and those that
                      share a face with it */
    double volume; /* in mm^3 */
} Tissue;

/* level: roughly its intensity.  It is smoothed by 0.8 voxels + 0.5 mm before; voxels
   it fills less than half of are left out. */
static Tissue
measure(const Scan *s, const unsigned char *in, double level)
{
    float *v = SAFE_MALLOC(float, s->n), *part = SAFE_MALLOC(float, s->n), *mean, *share;
    unsigned char *use;
    double fwhm[3], vxr[3];
    int ss[3], rd[3], k;
    size_t i, nr;
    Tissue t;

    for (k = 0; k < 3; k++)
        fwhm[k] = 0.8 + 0.5 / s->vox[k];
    for (i = 0; i < s->n; i++)
        v[i] = in[i] ? s->img[i] : (s->seg[i] > 0.0f) ? (float)level : 0.0f;
    CAT_SpmSmooth(v, s->d, fwhm);
    for (i = 0; i < s->n; i++)
    {
        part[i] = in[i];
        v[i] *= part[i];
    }
    mean = cat12_vol_reduce(v, s->d, s->vox, RES_NOISE, 32, ss, rd, vxr);
    share = cat12_vol_reduce(part, s->d, s->vox, RES_NOISE, 32, ss, rd, vxr);
    nr = (size_t)rd[0] * rd[1] * rd[2];
    use = SAFE_MALLOC(unsigned char, nr);
    t.volume = 0.0;
    for (i = 0; i < nr; i++)
    {
        use[i] = share[i] >= 0.5f && mean[i] != 0.0f;
        t.volume += use[i] * vxr[0] * vxr[1] * vxr[2];
    }
    t.level = median_in(mean, use, nr);
    localstat3(mean, use, rd, 1, F_STD, 1, 1, DT_FLOAT32);
    for (i = 0; i < nr; i++)
        use[i] &= isfinite(mean[i]) != 0; /* not where it is alone */
    t.noise = median_in(mean, use, nr);
    free(v);
    free(part);
    free(mean);
    free(share);
    free(use);
    return t;
}

/* ------------------------------------------------------------------- rating */

/* The value of mark 1 and that of mark 6: upate_rating() of cat_vol_qa.m for this
   version of the measures, and cat_stat_marks.m for contrast and voxel size. */
static const struct
{
    const char *name;
    double best, worst;
} scale[CAT_QA_N] = {{"NCR", 0.0183, 0.0868},       {"ICR", 0.2270, 1.3949},
                     {"contrastr", 1.0 / 3.0, 0.0}, {"res_RMS", 0.5, 3.0},
                     {"res_ECR", 0.0202, 0.1003},   {"FEC", 130.0, 470.0}};

/* Mean of marks that lets the bad ones prevail; NAN if one of them is missing: the
   voxel size alone is no rating. */
static double
combined(const double *mark, const int *which, int n, double power)
{
    double sum = 0.0;
    int k;

    for (k = 0; k < n; k++)
        sum += pow(mark[which[k]], power);
    return pow(sum / n, 1.0 / power);
}

static void
rate(CAT_ImageQAResult *res)
{
    static const int which[4] = {CAT_QA_NCR, CAT_QA_RES_RMS, CAT_QA_RES_ECR, CAT_QA_FEC};
    int k;

    for (k = 0; k < CAT_QA_N; k++)
    {
        const double at = (res->value[k] - scale[k].best) / (scale[k].worst - scale[k].best);

        res->mark[k] = isnan(at) ? NAN : fmin(1.0 + 5.0 * at, 10.5);
    }
    res->iqr = combined(res->mark, which, 2, 8.0);
    res->siqr = combined(res->mark, which, 4, 4.0);
}

/* Contrast, noise and bias field, from the pure tissues and roughly their levels. */
static void
contrast_measures(const Scan *s, unsigned char *const pure[3], const double level[3],
                  double value[CAT_QA_N])
{
    unsigned char *brain = SAFE_MALLOC(unsigned char, s->n);
    float *field = field_through(s->field, labelled(s, 0.0f, FLT_MAX, brain), s->d);
    double noise, range, contrast;
    Tissue t[3];
    int k;

    for (k = 0; k < 3; k++)
        t[k] = measure(s, pure[k], level[k]);
    /* relative to the brightest tissue, from 0 or a CSF below it; more than a third is no
       better.  Without CSF (NAN) fmin() takes the other. */
    range = fmax(t[1].level, t[2].level) - fmin(t[0].level, 0.0);
    contrast = fmin(fabs(t[1].level - t[0].level), fabs(t[2].level - t[1].level)) / range;
    contrast += 1.1 * fmin(0.0, 1.0 / 3.0 - contrast);
    /* the noise of white matter, or that of CSF if it is lower and dark */
    noise = t[2].noise;
    if (t[0].volume >= MIN_CSF && t[0].level < t[1].level)
        noise = fmin(noise, t[0].noise);
    value[CAT_QA_CONTRAST] = contrast;
    value[CAT_QA_NCR] = noise / (contrast * range);
    value[CAT_QA_ICR] = sd_in(field, brain, s->n) / contrast;
    free(brain);
    free(field);
}

/* Every measure but the voxel size.  What cannot be measured stays as it is. */
static void
take_measures(const Scan *s, double value[CAT_QA_N])
{
    unsigned char *mask = SAFE_MALLOC(unsigned char, s->n), *pure[3];
    unsigned int *nearest = NULL;
    float *smooth, *norm;
    double level[3], fwhm[3], noise;
    int k;

    /* roughly: the levels of CSF, GM and WM, and the noise as a share of the smallest
       step between them, a third at most */
    for (k = 0; k < 3; k++)
        level[k] = median_in(s->img, labelled(s, k + 0.9f, k + 1.1f, mask), s->n);
    noise = sd_in(s->img, labelled(s, 2.9f, FLT_MAX, mask), s->n) /
            fmin(fabs(level[1] - level[0]), fabs(level[2] - level[1]));
    noise = fmin(noise, 1.0) / 3.0;
    if (!isfinite(level[1] + level[2] + noise))
    {
        free(mask);
        return;
    }
    smooth = SAFE_MALLOC(float, s->n);
    memcpy(smooth, s->img, sizeof(float) * s->n);
    fwhm[0] = fwhm[1] = fwhm[2] = 4.0 * noise;
    CAT_SpmSmooth(smooth, s->d, fwhm);
    for (k = 0; k < 3; k++)
        pure[k] = pure_tissue(s, k + 1.0f);
    keep_deep(pure[0], s);
    drop_dark(pure[2], smooth, s->d, 2.0 * noise * level[2]);

    norm = normalised(smooth, s->n, level);
    if (s->vox[0] < 1.5 && s->vox[1] < 1.5 && s->vox[2] < 1.5)
        nearest = beside_vessels(norm, pure[2], s);
    drop_vessels(norm, nearest, s->n);
    value[CAT_QA_RES_ECR] = effective_resolution(norm, s, noise);
    free(norm);
    norm = normalised(s->img, s->n, level);
    drop_vessels(norm, nearest, s->n);
    value[CAT_QA_FEC] = euler_measure(norm, s);
    free(norm);

    contrast_measures(s, pure, level, value);
    for (k = 0; k < 3; k++)
        free(pure[k]);
    free(mask);
    free(smooth);
    free(nearest);
}

/**
 * \brief Measure the quality of a T1-weighted image and rate it.
 *
 * The measures and marks are those of CAT12 (cat_vol_qa201901x.m).  They are taken in
 * voxels of 1 mm if the image has smaller ones, in RAS order, so that they do not depend
 * on how the image is stored.  The image is divided by a bias field estimated in white
 * matter first, whose variation is one of the measures.  See CAT_ImageQA.h.
 *
 * \param image     (in)  the image as it came, neither denoised nor bias-corrected
 * \param label     (in)  its label map: 0 background, 1 CSF, 2 GM, 3 WM, partial
 *                        volumes in between
 * \param dims      (in)  {nx, ny, nz}, each at least 2
 * \param mat       (in)  voxel-to-world matrix (row-major, 0-based)
 * \param voxelsize (in)  voxel size in mm
 * \param res       (out) measures and marks; NAN where there is too little tissue
 * \return 0 on success, 1 for invalid arguments
 */
int CAT_ImageQA(const float *image, const float *label, const int dims[3], const double mat[16],
                const double voxelsize[3], CAT_ImageQAResult *res)
{
    Scan s = {NULL, NULL, NULL, {0}, {0.0}, 0};
    int k;

    if (!image || !label || !dims || !mat || !voxelsize || !res)
        return 1;
    for (k = 0; k < 3; k++)
        if (dims[k] < 2 || !isfinite(voxelsize[k]) || !(voxelsize[k] > 0.0))
            return 1;
    for (k = 0; k < CAT_QA_N; k++)
        res->value[k] = NAN;
    res->value[CAT_QA_RES_RMS] =
        sqrt((voxelsize[0] * voxelsize[0] + voxelsize[1] * voxelsize[1] +
              voxelsize[2] * voxelsize[2]) / 3.0);
    if (!prepare(image, label, dims, mat, voxelsize, &s))
        take_measures(&s, res->value);
    rate(res);
    free(s.img);
    free(s.seg);
    free(s.field);
    return 0;
}

/* The grade of a mark, a third of one each: A at 1, B at 2 ... (cat_main_reportstr.m). */
static const char *
grade(double mark)
{
    static const char *const names[] = {"A+", "A", "A-", "B+", "B", "B-", "C+", "C",
                                        "C-", "D+", "D", "D-", "E+", "E", "E-", "F"};

    return isfinite(mark) ? names[(int)fmin(fmax(round(3.0 * mark) - 2.0, 0.0), 15.0)] : "NA";
}

/* "name": {"value": v; what is not a number becomes null. */
static void
json_value(FILE *fp, const char *name, int digits, double v)
{
    fprintf(fp, "\"%s\": {\"value\": ", name);
    if (isfinite(v))
        fprintf(fp, "%.*f", digits, v);
    else
        fprintf(fp, "null");
}

/**
 * \brief Write the measures and their marks as a JSON object.
 *
 * {"NCR": {"value": 0.0412, "mark": 1.67}, ..., "IQR": {"value": 1.88, "grade": "A"},
 * "SIQR": ...}, with null for what could not be measured.
 *
 * \param fp  (in) file, open for writing
 * \param res (in) result of CAT_ImageQA()
 */
void CAT_ImageQAWriteJson(FILE *fp, const CAT_ImageQAResult *res)
{
    int k;

    fprintf(fp, "{");
    for (k = 0; k < CAT_QA_N; k++)
    {
        json_value(fp, scale[k].name, 4, res->value[k]);
        if (isfinite(res->mark[k]))
            fprintf(fp, ", \"mark\": %.2f}, ", res->mark[k]);
        else
            fprintf(fp, ", \"mark\": null}, ");
    }
    json_value(fp, "IQR", 2, res->iqr);
    fprintf(fp, ", \"grade\": \"%s\"}, ", grade(res->iqr));
    json_value(fp, "SIQR", 2, res->siqr);
    fprintf(fp, ", \"grade\": \"%s\"}}", grade(res->siqr));
}
