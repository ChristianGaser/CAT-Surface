/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Local adaptive segmentation (LAS): local intensity normalisation of a
 * T1-weighted image from a label map.  The idea is that of cat_main_LAS.m of
 * CAT12 (Robert Dahnke, Christian Gaser): the intensity of every tissue is
 * estimated where the tissue is, as a level that varies over the image, and
 * the image is mapped through the three levels.
 *
 * CAT_LasSimple() is cat_main_LASsimple.m step by step.  CAT_Las() is not a
 * port: its samples come from the label map and three guards, and its levels
 * from a normalised convolution, see CAT_Las.h.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_Las.h"
#include "CAT_Cat12Approx.h"
#include "CAT_Cat12Utils.h"
#include "CAT_SafeAlloc.h"

/* MATLAB does not fuse a multiplication and an addition into one rounding;
   the port of cat_main_LASsimple.m must not either. */
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif

#define LAS_NSCALES 4       /* kernels of fwhm, 2, 4 and 8 times fwhm ... */
#define LAS_FWHM_MAX 100.0  /* ... as long as they stay below this, in mm */
#define LAS_KERNEL_SD 3.0   /* reach of a kernel in SDs */
#define LAS_YMAX 5.0        /* upper limit of the result on the scale WM = 3 */
#define LAS_GUARD_MIN_MM3 500.0 /* the guards are dropped for a tissue ... */
#define LAS_GUARD_MIN_SHARE 0.05 /* ... they leave less than this of */
#define LAS_FWHM2SD 2.3548200450309493
#define LAS_GM_MAX 0.9      /* the local grey matter level stays below this share of
                               the way from the global grey to the white matter level */
#define LAS_CSF_MAX 0.45f   /* a CSF sample is darker than this on the global scale
                               (CSF 1/3, GM 2/3) */
#define LAS_LABEL_OVER 0.10 /* no label map: more than this share of its voxels from
                               0.5 on lies above 3 + pure */

/* coarse grid the levels are estimated on: cells of s voxels */
typedef struct
{
    int d[3];
    int s[3];
    double vx[3];
    size_t n;
} las_grid;

/* trilinear sampling of a coarse volume at the voxels of the image */
typedef struct
{
    int *i0[3], *i1[3];
    float *w[3];
} las_interp;

/* k-th smallest of a[0..n-1] (Hoare selection); a is reordered and must not
   hold NaN */
static float
las_select(float *a, long n, long k)
{
    long lo = 0, hi = n - 1;

    while (lo < hi)
    {
        const float p = a[lo + (hi - lo) / 2];
        long i = lo - 1, j = hi + 1;

        for (;;)
        {
            float t;

            do
                i++;
            while (a[i] < p);
            do
                j--;
            while (a[j] > p);
            if (i >= j)
                break;
            t = a[i];
            a[i] = a[j];
            a[j] = t;
        }
        if (k <= j)
            hi = j;
        else
            lo = j + 1;
    }
    return a[k];
}

/* median as the lower middle value; 0 for an empty array */
static double
las_median(float *a, long n)
{
    if (n < 1)
        return 0.0;
    return (double)las_select(a, n, (n - 1) / 2);
}

/* the piecewise linear mapping onto background 0, CSF 1/3, GM 2/3, WM 1 */
static float
las_map(double v, double b, double c, double g, double w)
{
    double y;

    if (v >= w)
        y = 3.0 + (v - w) / (w - g);
    else if (v >= g)
        y = 2.0 + (v - g) / (w - g);
    else if (v >= c)
        y = 1.0 + (v - c) / (g - c);
    else
        y = (v - b) / (c - b);
    if (!(y > 0.0))
        y = 0.0;
    if (y > LAS_YMAX)
        y = LAS_YMAX;
    return (float)(y / 3.0);
}

/* derivative along one axis as numpy.gradient takes it: central differences,
   one-sided at the border */
static float
las_diff(const float *f, size_t i, int t, int n, size_t stride, double h)
{
    if (n < 2)
        return 0.0f;
    if (t == 0)
        return (float)(((double)f[i + stride] - (double)f[i]) / h);
    if (t == n - 1)
        return (float)(((double)f[i] - (double)f[i - stride]) / h);
    return (float)(((double)f[i + stride] - (double)f[i - stride]) / (2.0 * h));
}

/**
 * \brief Relative gradient and divergence of the gradient direction.
 *
 * The gradient magnitude per mm is divided by the image, which is on the
 * normalised scale (floor 0.1).  The divergence of the unit gradient is large
 * in magnitude on thin structures -- vessels, meninges, the fundus of a
 * sulcus, the crown of a gyrus -- and small inside a tissue.
 *
 * \param ym   (in)  globally normalised image
 * \param d    (in)  dimensions
 * \param vx   (in)  voxel size in mm
 * \param grel (out) relative gradient per mm
 * \param div  (out) divergence of the unit gradient per mm
 */
static void
las_features(const float *ym, const int d[3], const double vx[3], float *grel, float *div)
{
    const size_t sx = 1, sy = (size_t)d[0], sz = (size_t)d[0] * d[1];
    const size_t n = sz * d[2];
    float *ux = SAFE_MALLOC(float, n), *uy = SAFE_MALLOC(float, n), *uz = SAFE_MALLOC(float, n);
    int x, y, z;

    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++)
            {
                const size_t i = (size_t)z * sz + (size_t)y * sy + x;
                const float gx = las_diff(ym, i, x, d[0], sx, vx[0]);
                const float gy = las_diff(ym, i, y, d[1], sy, vx[1]);
                const float gz = las_diff(ym, i, z, d[2], sz, vx[2]);
                const float mag = sqrtf(gx * gx + gy * gy + gz * gz);
                const float inv = 1.0f / (mag + FLT_EPSILON);

                grel[i] = mag / ((ym[i] > 0.1f) ? ym[i] : 0.1f);
                ux[i] = gx * inv;
                uy[i] = gy * inv;
                uz[i] = gz * inv;
            }
        }
    }
    for (z = 0; z < d[2]; z++)
    {
        for (y = 0; y < d[1]; y++)
        {
            for (x = 0; x < d[0]; x++)
            {
                const size_t i = (size_t)z * sz + (size_t)y * sy + x;

                div[i] = las_diff(ux, i, x, d[0], sx, vx[0]) + las_diff(uy, i, y, d[1], sy, vx[1]) +
                         las_diff(uz, i, z, d[2], sz, vx[2]);
            }
        }
    }
    free(ux);
    free(uy);
    free(uz);
}

/* A cell is at least one voxel and at most the volume along that axis: the
   count is limited before it becomes an int, so no res and no voxel size
   leaves the range.  Cells wider than the volume are one cell either way. */
static void
las_grid_init(las_grid *g, const int dims[3], const double vx[3], double res)
{
    int a;

    for (a = 0; a < 3; a++)
    {
        double sd = floor(res / vx[a] + 0.5);
        int s;

        if (!(sd >= 1.0))
            sd = 1.0;
        if (sd > (double)dims[a])
            sd = (double)dims[a];
        s = (int)sd;
        g->s[a] = s;
        g->d[a] = (dims[a] - 1) / s + 1;
        g->vx[a] = vx[a] * (double)s;
    }
    g->n = (size_t)g->d[0] * g->d[1] * g->d[2];
}

static void
las_interp_init(las_interp *t, const las_grid *g, const int dims[3])
{
    int a, v;

    for (a = 0; a < 3; a++)
    {
        t->i0[a] = SAFE_MALLOC(int, dims[a]);
        t->i1[a] = SAFE_MALLOC(int, dims[a]);
        t->w[a] = SAFE_MALLOC(float, dims[a]);
        for (v = 0; v < dims[a]; v++)
        {
            /* position in cells, 0 at the centre of the first one */
            const double c = ((double)v + 0.5) / (double)g->s[a] - 0.5;
            const double fl = floor(c);
            int lo = (int)fl, hi = (int)fl + 1;

            if (lo < 0)
                lo = 0;
            if (lo > g->d[a] - 1)
                lo = g->d[a] - 1;
            if (hi < 0)
                hi = 0;
            if (hi > g->d[a] - 1)
                hi = g->d[a] - 1;
            t->i0[a][v] = lo;
            t->i1[a][v] = hi;
            t->w[a][v] = (float)(c - fl);
        }
    }
}

static void
las_interp_free(las_interp *t)
{
    int a;

    for (a = 0; a < 3; a++)
    {
        free(t->i0[a]);
        free(t->i1[a]);
        free(t->w[a]);
    }
}

/* value of a coarse volume at voxel (x, y, z) of the image */
static float
las_at(const float *F, const las_grid *g, const las_interp *t, int x, int y, int z)
{
    const size_t ny = (size_t)g->d[0], nz = (size_t)g->d[0] * g->d[1];
    const float *R0 = F + (size_t)t->i0[2][z] * nz, *R1 = F + (size_t)t->i1[2][z] * nz;
    const size_t y0 = (size_t)t->i0[1][y] * ny, y1 = (size_t)t->i1[1][y] * ny;
    const int x0 = t->i0[0][x], x1 = t->i1[0][x];
    const float wx = t->w[0][x], wy = t->w[1][y], wz = t->w[2][z];
    const float a00 = R0[y0 + x0] + wx * (R0[y0 + x1] - R0[y0 + x0]);
    const float a01 = R0[y1 + x0] + wx * (R0[y1 + x1] - R0[y1 + x0]);
    const float a10 = R1[y0 + x0] + wx * (R1[y0 + x1] - R1[y0 + x0]);
    const float a11 = R1[y1 + x0] + wx * (R1[y1 + x1] - R1[y1 + x0]);
    const float b0 = a00 + wy * (a01 - a00), b1 = a10 + wy * (a11 - a10);

    return b0 + wz * (b1 - b0);
}

/**
 * \brief Gaussian smoothing of a coarse volume, zeros outside.
 *
 * The kernel is normalised to a sum of 1.  With zeros outside the volume the
 * ratio of two volumes smoothed alike is a weighted mean of what lies inside
 * (normalised convolution).
 *
 * \param vol  (in/out) coarse volume
 * \param g    (in)     its grid
 * \param fwhm (in)     FWHM in mm
 * \return the weight of the centre of the kernel: a smoothed volume divided
 *         by it is the sum weighted with exp(-d^2 / (2 sd^2))
 */
static double
las_smooth(float *vol, const las_grid *g, double fwhm)
{
    const size_t stride[3] = {1, (size_t)g->d[0], (size_t)g->d[0] * g->d[1]};
    double peak = 1.0, *line, *kern;
    int a, maxn = g->d[0], maxr = 0, r[3];
    double sd[3];

    for (a = 0; a < 3; a++)
    {
        double rr;

        sd[a] = fwhm / LAS_FWHM2SD / g->vx[a];
        /* the reach, limited to the grid before it becomes an int */
        rr = ceil(LAS_KERNEL_SD * sd[a]);
        if (!(rr < (double)(g->d[a] - 1)))
            rr = (double)(g->d[a] - 1);
        if (!(rr > 0.0))
            rr = 0.0;
        r[a] = (int)rr;
        if (r[a] > maxr)
            maxr = r[a];
        if (g->d[a] > maxn)
            maxn = g->d[a];
    }
    line = SAFE_MALLOC(double, maxn);
    kern = SAFE_MALLOC(double, 2 * maxr + 1);

    for (a = 0; a < 3; a++)
    {
        const int n = g->d[a], n1 = g->d[(a + 1) % 3], n2 = g->d[(a + 2) % 3];
        const size_t s = stride[a], s1 = stride[(a + 1) % 3], s2 = stride[(a + 2) % 3];
        double sum = 0.0;
        int u, w, t, k;

        for (k = -r[a]; k <= r[a]; k++)
        {
            kern[k + r[a]] = (sd[a] > 1e-6) ? exp(-0.5 * (double)k * k / (sd[a] * sd[a]))
                                            : ((k == 0) ? 1.0 : 0.0);
            sum += kern[k + r[a]];
        }
        for (k = 0; k <= 2 * r[a]; k++)
            kern[k] /= sum;
        peak *= kern[r[a]];

        for (w = 0; w < n2; w++)
        {
            for (u = 0; u < n1; u++)
            {
                float *p = vol + (size_t)u * s1 + (size_t)w * s2;

                for (t = 0; t < n; t++)
                    line[t] = (double)p[(size_t)t * s];
                for (t = 0; t < n; t++)
                {
                    const int k0 = (t - r[a] < 0) ? -t : -r[a];
                    const int k1 = (t + r[a] > n - 1) ? n - 1 - t : r[a];
                    double acc = 0.0;

                    for (k = k0; k <= k1; k++)
                        acc += kern[k + r[a]] * line[t + k];
                    p[(size_t)t * s] = (float)acc;
                }
            }
        }
    }
    free(line);
    free(kern);
    return peak;
}

/**
 * \brief Level of a tissue on the coarse grid from its accumulated samples.
 *
 * At the finest kernel the level is the Gaussian-weighted mean of the
 * samples.  Where the weighted sample volume is below support, the level of
 * the next wider kernel is mixed in, down to the global value.
 *
 * \param num     (in)  per cell: sum of weight * value
 * \param den     (in)  per cell: sum of the weights
 * \param g       (in)  grid
 * \param fwhm    (in)  FWHM of the finest kernel in mm
 * \param support (in)  weighted sample volume in mm^3 for full trust
 * \param voxvol  (in)  volume of a voxel of the image in mm^3
 * \param global  (in)  value where no kernel holds samples
 * \param out     (out) level per cell
 */
static void
las_field(const float *num, const float *den, const las_grid *g, double fwhm, double support,
          double voxvol, double global, float *out)
{
    float *N = SAFE_MALLOC(float, g->n), *D = SAFE_MALLOC(float, g->n);
    int k, nk = 1;
    size_t b;

    while (nk < LAS_NSCALES && fwhm * (double)(1 << nk) <= LAS_FWHM_MAX)
        nk++;
    for (b = 0; b < g->n; b++)
        out[b] = (float)global;

    for (k = nk - 1; k >= 0; k--)
    {
        const double f = fwhm * (double)(1 << k);
        double peak;

        memcpy(N, num, sizeof(float) * g->n);
        memcpy(D, den, sizeof(float) * g->n);
        las_smooth(N, g, f);
        peak = las_smooth(D, g, f);
        for (b = 0; b < g->n; b++)
        {
            double w;

            if (!((double)D[b] > 1e-20))
                continue;
            w = (double)D[b] / peak * voxvol / support;
            if (w > 1.0)
                w = 1.0;
            out[b] = (float)(w * (double)N[b] / (double)D[b] + (1.0 - w) * (double)out[b]);
        }
    }
    free(N);
    free(D);
}

/* arguments of one tissue pass */
typedef struct
{
    const float *src;
    const float *wgt;
    unsigned char *tis;
    const int *dims;
    const las_grid *g;
    const las_interp *ip;
    const float *wref; /* coarse white matter level the values are divided by, or NULL */
} las_pass;

/* value of voxel i of a tissue pass: the intensity, or its ratio to the
   white matter level there */
static double
las_value(const las_pass *p, size_t i, int x, int y, int z)
{
    double v = (double)p->src[i];

    if (p->wref)
    {
        const double w = (double)las_at(p->wref, p->g, p->ip, x, y, z);

        v = (w > 0.0) ? v / w : 0.0;
    }
    return v;
}

/**
 * \brief Level of one tissue: the normalised convolution of its samples.
 *
 * \param p       (in)  volumes
 * \param tissue  (in)  CAT_LAS_SAMPLE_CSF, _GM or _WM
 * \param target  (in)  level where no kernel holds samples
 * \param opt     (in)  options
 * \param fwhm    (in)  FWHM of the finest kernel
 * \param voxvol  (in)  volume of a voxel in mm^3
 * \param out     (out) level per cell
 * \return 0, or 2 if the tissue has no samples
 */
static int
las_level(const las_pass *p, int tissue, double target, const CAT_LasOptions *opt, double fwhm,
          double voxvol, float *out)
{
    const int *d = p->dims;
    const las_grid *g = p->g;
    const size_t n = (size_t)d[0] * d[1] * d[2];
    float *num = SAFE_CALLOC(float, g->n), *den = SAFE_CALLOC(float, g->n);
    double *dnum = SAFE_CALLOC(double, g->n), *dden = SAFE_CALLOC(double, g->n);
    long cnt = 0;
    int x, y, z;
    size_t i, b;

    for (i = 0; i < n; i++)
        cnt += ((p->tis[i] & 15) == tissue);
    if (cnt < 1)
    {
        free(num);
        free(den);
        free(dnum);
        free(dden);
        return 2;
    }

    for (z = 0, i = 0; z < d[2]; z++)
    {
        const size_t bz = (size_t)(z / g->s[2]) * g->d[0] * g->d[1];

        for (y = 0; y < d[1]; y++)
        {
            const size_t by = bz + (size_t)(y / g->s[1]) * g->d[0];

            for (x = 0; x < d[0]; x++, i++)
            {
                if ((p->tis[i] & 15) != tissue)
                    continue;
                b = by + (size_t)(x / g->s[0]);
                dnum[b] += (double)p->wgt[i] * las_value(p, i, x, y, z);
                dden[b] += (double)p->wgt[i];
            }
        }
    }
    for (b = 0; b < g->n; b++)
    {
        num[b] = (float)dnum[b];
        den[b] = (float)dden[b];
    }
    las_field(num, den, g, fwhm, opt->support, voxvol, target, out);
    free(num);
    free(den);
    free(dnum);
    free(dden);
    return 0;
}

/**
 * \brief Set the default options of CAT_Las().
 *
 * The kernel widths are those that predicted left-out parts of the image
 * best (see the header); no peaks, so the global levels are estimated from
 * the label windows.
 *
 * \param opt (out) options
 */
void CAT_LasOptionsInit(CAT_LasOptions *opt)
{
    opt->peaks[0] = opt->peaks[1] = opt->peaks[2] = 0.0;
    opt->strength = 1.0;
    opt->fwhm_wm = 8.0;
    opt->fwhm_gm = 12.0;
    opt->fwhm_csf = 0.0;
    opt->res = 2.0;
    opt->pure = 0.25;
    opt->grad_wm = 0.10;
    opt->grad_gm = 0.20;
    opt->div_pct = 85.0;
    opt->support = 100.0;
    opt->subcortical = 0;
    opt->sub_max = 0.75;
    opt->grad_hom = 0.05;
    opt->hold_peaks = 0;
    opt->verbose = 0;
}

/* label window of a voxel: the tissue and its weight, 0 for none.  The
   weight falls to 0 on both sides of 1, 2 and 3, so a label above 3 + pure
   (the WMH code 4 of a CAT label map, an image passed as label map) is no
   white matter sample. */
static int
las_window(double l, double pure, float *w)
{
    double d;
    int t;

    if (l >= 3.0 - pure)
    {
        t = CAT_LAS_SAMPLE_WM;
        d = fabs(3.0 - l);
    }
    else if (fabs(l - 2.0) <= pure)
    {
        t = CAT_LAS_SAMPLE_GM;
        d = fabs(l - 2.0);
    }
    else if (fabs(l - 1.0) <= pure)
    {
        t = CAT_LAS_SAMPLE_CSF;
        d = fabs(l - 1.0);
    }
    else
    {
        *w = 0.0f;
        return 0;
    }
    *w = (float)(1.0 - d / pure);
    if (!(*w > 0.0f))
    {
        *w = 0.0f;
        return 0;
    }
    return t;
}

/**
 * \brief Local intensity normalisation of a T1-weighted image.
 *
 * The header describes the model.  Steps: (1) crude global levels, the
 * medians of the label windows; they set the scale of the gradient limits
 * and the CSF limit, whatever peaks are given; (2) samples of each tissue,
 * voxels of its label window that lie neither on an edge nor on a thin
 * structure -- limits that are dropped for a tissue they leave less than 5%
 * or 500 mm^3 of; (3) the global levels in use, the medians of the samples
 * or the peaks given; (4) the white matter level by normalised convolution
 * on a coarse grid, with wider kernels and finally the global level where a
 * kernel holds too few samples; (5) the level of grey matter the same way as
 * a ratio to it, and that of CSF as the global ratio unless fwhm_csf > 0;
 * (6) the piecewise linear mapping onto background 0, CSF 1/3, GM 2/3, WM 1.
 * The local levels are only scaled to given global ones with hold_peaks.
 *
 * \param src       (in)  image, x fastest; NaN, Inf and values that are not
 *                        > 0 are no data: no samples, and mapped to 0
 * \param label     (in)  label map on its grid: 0 background, 1 CSF, 2 GM,
 *                        3 WM, partial volumes in between; NaN and Inf are
 *                        background.  Values above 3 + options->pure are no
 *                        samples (the code 4 of white matter hyperintensities
 *                        in a label map of CAT); a map with more than 10% of
 *                        its voxels from 0.5 on above that is an image or has
 *                        another scale, and is refused
 * \param atlas     (in)  CAT's atlas of major structures on the image grid
 *                        (CAT_LAS_ATLAS_*, see CAT_LasAtlasToImage()); only
 *                        read with options->subcortical 1, otherwise NULL
 * \param dims      (in)  {nx, ny, nz}
 * \param voxelsize (in)  voxel size in mm
 * \param options   (in)  options; NULL: the defaults
 * \param las       (out) locally normalised image; NULL to skip
 * \param global    (out) globally normalised image after division by the
 *                        relative white matter level (CAT's Ym after LAS);
 *                        NULL to skip
 * \param fields    (out) 3 volumes: the levels of CSF, GM and WM in use, in
 *                        the units of the image; NULL to skip
 * \param samples   (out) sample map (CAT_LAS_SAMPLE_*); NULL to skip
 * \param res       (out) what was estimated; NULL to skip
 * \return 0 on success; 1 for invalid arguments: a missing pointer, a
 *         dimension below 1, a voxel size, res, fwhm_wm, fwhm_gm or support
 *         that is not finite and > 0, a voxel volume that is, as a double, 0
 *         or infinite, a fwhm_csf that is not finite, NaN in grad_wm,
 *         grad_gm, div_pct or grad_hom, pure outside (0, 0.5], strength
 *         outside [0, 1], subcortical outside 0 to 2, sub_max outside
 *         (0, 1), an atlas that is needed and missing, a label map that is
 *         none (see label); 2 if a tissue has no samples -- no voxel with
 *         data in its label window, whatever peaks are given -- or the peaks
 *         do not increase from CSF to GM to WM.  With 1 and 2 no output is
 *         written
 */
int CAT_Las(const float *src, const float *label, const unsigned char *atlas, const int dims[3],
            const double voxelsize[3], const CAT_LasOptions *options, float *las, float *global,
            float *fields, unsigned char *samples, CAT_LasResult *res)
{
    CAT_LasOptions opt;
    CAT_LasResult r;
    las_grid g;
    las_interp ip;
    las_pass pass;
    size_t n, i;
    long cnt[3] = {0, 0, 0}, nb = 0, nover = 0, c;
    double T[3], hold[3] = {1.0, 1.0, 1.0}, bg = 0.0, voxvol, divlim = 0.0, subcap, sumw[3][2];
    double gcap, glow, ccap, lsum[3] = {0, 0, 0}, lsq[3] = {0, 0, 0};
    float *ym, *grel, *div, *wgt, *buf, *Fw, *Fg, *Fc = NULL;
    unsigned char *tis;
    int t, x, y, z, ret = 0, use_guard[3] = {1, 1, 1};

    if (!src || !label || !dims || !voxelsize || dims[0] < 1 || dims[1] < 1 || dims[2] < 1)
        return 1;
    if (options)
        opt = *options;
    else
        CAT_LasOptionsInit(&opt);
    if (!(voxelsize[0] > 0.0) || !(voxelsize[1] > 0.0) || !(voxelsize[2] > 0.0) ||
        !(opt.pure > 0.0) || opt.pure > 0.5 || !(opt.res > 0.0) || !(opt.fwhm_wm > 0.0) ||
        !(opt.fwhm_gm > 0.0) || !(opt.support > 0.0) || !(opt.strength >= 0.0) ||
        opt.strength > 1.0 ||
        opt.subcortical < 0 || opt.subcortical > 2 || (opt.subcortical == 1 && !atlas) ||
        !(opt.sub_max > 0.0) || !(opt.sub_max < 1.0))
        return 1;
    /* a length or a limit that is not finite is no value: "no limit" is a
       limit <= 0, and a kernel or a cell without end is a large finite one */
    if (!isfinite(voxelsize[0]) || !isfinite(voxelsize[1]) || !isfinite(voxelsize[2]) ||
        !isfinite(opt.res) || !isfinite(opt.fwhm_wm) || !isfinite(opt.fwhm_gm) ||
        !isfinite(opt.fwhm_csf) || !isfinite(opt.support) || isnan(opt.grad_wm) ||
        isnan(opt.grad_gm) || isnan(opt.div_pct) || isnan(opt.grad_hom))
        return 1;

    n = (size_t)dims[0] * dims[1] * dims[2];
    voxvol = voxelsize[0] * voxelsize[1] * voxelsize[2];
    if (!(voxvol > 0.0) || !isfinite(voxvol))
        return 1;
    memset(&r, 0, sizeof(r));

    /* 1. crude peaks: the median of each label window */
    for (i = 0; i < n; i++)
    {
        float w;

        if (isfinite(src[i]) && src[i] > 0.0f && isfinite(label[i]) &&
            (t = las_window((double)label[i], opt.pure, &w)) > 0)
            cnt[t - 1]++;
        if (isfinite(label[i]) && label[i] >= 0.5f)
        {
            nb++;
            nover += ((double)label[i] > 3.0 + opt.pure);
        }
    }
    /* values above white matter are tolerated as what they are in a CAT
       label map, a few lesion voxels; a map that mostly lies there is an
       image or has another scale */
    if ((double)nover > LAS_LABEL_OVER * (double)nb)
        return 1;
    if (cnt[0] < 1 || cnt[1] < 1 || cnt[2] < 1)
        return 2;
    for (t = 1; t <= 3; t++)
    {
        float w;

        buf = SAFE_MALLOC(float, cnt[t - 1]);
        for (i = 0, c = 0; i < n; i++)
            if (isfinite(src[i]) && src[i] > 0.0f && isfinite(label[i]) &&
                las_window((double)label[i], opt.pure, &w) == t)
                buf[c++] = src[i];
        T[t - 1] = las_median(buf, cnt[t - 1]);
        free(buf);
    }
    if (!(T[0] > 0.0 && T[0] < T[1] && T[1] < T[2]))
        return 2;

    /* 2. the image on the global scale, its relative gradient and the
       divergence of its gradient direction */
    ym = SAFE_MALLOC(float, n);
    grel = SAFE_MALLOC(float, n);
    div = SAFE_MALLOC(float, n);
    for (i = 0; i < n; i++)
        ym[i] = isfinite(src[i]) ? las_map((double)src[i], bg, T[0], T[1], T[2]) : 0.0f;
    las_features(ym, dims, voxelsize, grel, div);

    if (opt.div_pct > 0.0 && opt.div_pct < 100.0 && nb > 0)
    {
        buf = SAFE_MALLOC(float, nb);
        for (i = 0, c = 0; i < n; i++)
            if (isfinite(label[i]) && label[i] >= 0.5f)
                buf[c++] = fabsf(div[i]);
        divlim = (double)las_select(buf, nb, (long)floor(opt.div_pct / 100.0 * (double)(nb - 1)));
        free(buf);
    }
    r.div_limit = divlim;

    /* 3. samples: tissue and weight per voxel.  The first round counts what
       the guards leave of each tissue, the second assigns. */
    tis = SAFE_CALLOC(unsigned char, n);
    wgt = SAFE_CALLOC(float, n);
    subcap = (2.0 + opt.sub_max) / 3.0;
    {
        int round;

        for (round = 0; round < 2; round++)
        {
            memset(sumw, 0, sizeof(sumw));
            for (i = 0; i < n; i++)
            {
                const double l = (double)label[i];
                float w = 0.0f;
                int ok, region = 0;

                tis[i] = 0;
                wgt[i] = 0.0f;
                if (!isfinite(src[i]) || !(src[i] > 0.0f) || !isfinite(label[i]) || l < 0.5)
                    continue;
                t = las_window(l, opt.pure, &w);

                /* tissue of the deep nuclei counts as grey matter up to
                   sub_max of the way to white matter */
                if (opt.subcortical == 1)
                {
                    const int a = (int)atlas[i];

                    if ((a == CAT_LAS_ATLAS_BG || a == CAT_LAS_ATLAS_BG + 1 ||
                         a == CAT_LAS_ATLAS_TH || a == CAT_LAS_ATLAS_TH + 1) &&
                        l >= 2.0 - opt.pure && l <= 3.0 + opt.pure && (double)ym[i] < subcap)
                        region = 1;
                }
                else if (opt.subcortical == 2)
                {
                    if (l > 2.0 + opt.pure && l < 3.0 - opt.pure && (double)ym[i] < subcap &&
                        (double)grel[i] < opt.grad_hom)
                        region = 1;
                }
                if (region)
                {
                    t = CAT_LAS_SAMPLE_GM;
                    w = 1.0f;
                }
                if (!t)
                    continue;
                sumw[t - 1][0] += (double)w;

                ok = 1;
                if (use_guard[t - 1])
                {
                    const double glim = (t == CAT_LAS_SAMPLE_WM) ? opt.grad_wm : opt.grad_gm;

                    if (glim > 0.0 && !((double)grel[i] < glim))
                        ok = 0;
                    if (divlim > 0.0 && !((double)fabsf(div[i]) < divlim))
                        ok = 0;
                }
                /* vessels and meninges have the label of CSF and the
                   intensity of grey matter */
                if (t == CAT_LAS_SAMPLE_CSF && !(ym[i] < LAS_CSF_MAX))
                    ok = 0;
                if (!ok)
                    continue;
                sumw[t - 1][1] += (double)w;
                tis[i] = (unsigned char)(t | (region ? CAT_LAS_SAMPLE_REGION : 0));
                wgt[i] = w;
            }
            if (round == 0)
            {
                int again = 0;

                for (t = 0; t < 3; t++)
                {
                    double lim = LAS_GUARD_MIN_SHARE * sumw[t][0];

                    if (lim < LAS_GUARD_MIN_MM3 / voxvol)
                        lim = LAS_GUARD_MIN_MM3 / voxvol;
                    if (sumw[t][1] < lim)
                    {
                        use_guard[t] = 0;
                        again = 1;
                    }
                }
                if (!again)
                    break;
            }
        }
    }
    free(grel);
    free(div);
    free(ym);
    for (t = 0; t < 3; t++)
    {
        r.sample_ml[t] = sumw[t][1] * voxvol / 1000.0;
        r.guards_off[t] = !use_guard[t];
        if (!(sumw[t][1] > 0.0))
            ret = 2;
    }
    if (ret)
    {
        free(tis);
        free(wgt);
        return ret;
    }

    /* 4. refined peaks: the median of the samples, unless given */
    for (t = 1; t <= 3; t++)
    {
        long m = 0;

        for (i = 0; i < n; i++)
            m += (tis[i] == t);
        if (m < 1)
            continue;
        buf = SAFE_MALLOC(float, m);
        for (i = 0, c = 0; i < n; i++)
            if (tis[i] == t)
                buf[c++] = src[i];
        T[t - 1] = las_median(buf, m);
        free(buf);
    }
    for (t = 0; t < 3; t++)
        if (opt.peaks[t] > 0.0 && isfinite(opt.peaks[t]))
        {
            if (opt.hold_peaks && T[t] > 0.0)
                hold[t] = opt.peaks[t] / T[t];
            T[t] = opt.peaks[t];
        }
    if (!(T[0] > 0.0 && T[0] < T[1] && T[1] < T[2]))
    {
        free(tis);
        free(wgt);
        return 2;
    }
    for (i = 0; i < n; i++)
        if (tis[i] & CAT_LAS_SAMPLE_REGION)
            r.region_ml += (double)wgt[i] * voxvol / 1000.0;

    /* 5. the levels on the coarse grid: white matter, then grey matter and
       CSF relative to it */
    las_grid_init(&g, dims, voxelsize, opt.res);
    las_interp_init(&ip, &g, dims);
    Fw = SAFE_MALLOC(float, g.n);
    Fg = SAFE_MALLOC(float, g.n);
    pass.src = src;
    pass.wgt = wgt;
    pass.tis = tis;
    pass.dims = dims;
    pass.g = &g;
    pass.ip = &ip;
    pass.wref = NULL;
    ret = las_level(&pass, CAT_LAS_SAMPLE_WM, T[2], &opt, opt.fwhm_wm, voxvol, Fw);
    pass.wref = Fw;
    if (!ret)
        ret = las_level(&pass, CAT_LAS_SAMPLE_GM, T[1] / T[2], &opt, opt.fwhm_gm, voxvol, Fg);
    if (!ret && opt.fwhm_csf > 0.0)
    {
        Fc = SAFE_MALLOC(float, g.n);
        ret = las_level(&pass, CAT_LAS_SAMPLE_CSF, T[0] / T[2], &opt, opt.fwhm_csf, voxvol, Fc);
    }

    /* 6. the mapping */
    gcap = (T[1] + LAS_GM_MAX * (T[2] - T[1])) / T[2];
    glow = (T[0] + 0.5 * (T[1] - T[0])) / T[2];
    ccap = (T[0] + 0.5 * (T[1] - T[0])) / T[1];
    for (t = 0; t < 3; t++)
    {
        r.level_min[t] = DBL_MAX;
        r.level_max[t] = -DBL_MAX;
    }
    nb = 0;
    if (!ret)
    {
        for (z = 0, i = 0; z < dims[2]; z++)
        {
            for (y = 0; y < dims[1]; y++)
            {
                for (x = 0; x < dims[0]; x++, i++)
                {
                    const double v = isfinite(src[i]) ? (double)src[i] : 0.0;
                    double W = (double)las_at(Fw, &g, &ip, x, y, z);
                    double G = (double)las_at(Fg, &g, &ip, x, y, z);
                    double C = Fc ? (double)las_at(Fc, &g, &ip, x, y, z) : T[0] / T[2];
                    double lev[3];

                    if (!(W > 0.0))
                        W = T[2];
                    if (G > gcap)
                        G = gcap;
                    if (G < glow)
                        G = glow;
                    if (C > ccap * G)
                        C = ccap * G;
                    G *= W * hold[1];
                    C *= W * hold[0];
                    W *= hold[2];
                    if (opt.strength < 1.0)
                    {
                        W = T[2] * pow(W / T[2], opt.strength);
                        G = T[1] * pow(G / T[1], opt.strength);
                        C = T[0] * pow(C / T[0], opt.strength);
                    }
                    if (las)
                        las[i] = las_map(v, bg, C, G, W);
                    if (global)
                        global[i] = las_map(v * T[2] / W, bg, T[0], T[1], T[2]);
                    if (fields)
                    {
                        fields[i] = (float)C;
                        fields[n + i] = (float)G;
                        fields[2 * n + i] = (float)W;
                    }
                    if (isfinite(label[i]) && label[i] >= 0.5f)
                    {
                        lev[0] = C / T[0];
                        lev[1] = G / T[1];
                        lev[2] = W / T[2];
                        for (t = 0; t < 3; t++)
                        {
                            const double lg = log(lev[t]);

                            if (lev[t] < r.level_min[t])
                                r.level_min[t] = lev[t];
                            if (lev[t] > r.level_max[t])
                                r.level_max[t] = lev[t];
                            lsum[t] += lg;
                            lsq[t] += lg * lg;
                        }
                        nb++;
                    }
                }
            }
        }
        for (t = 0; t < 3; t++)
        {
            const double m = (nb > 0) ? lsum[t] / (double)nb : 0.0;
            const double var = (nb > 0) ? lsq[t] / (double)nb - m * m : 0.0;

            r.level_sd[t] = (var > 0.0) ? sqrt(var) : 0.0;
        }
    }
    for (t = 0; t < 3; t++)
        r.peaks[t] = T[t];
    r.background = bg;

    if (samples && !ret)
        memcpy(samples, tis, n);
    if (opt.verbose && !ret)
    {
        static const char *const name[3] = {"CSF", "GM ", "WM "};

        printf("LAS: peaks CSF/GM/WM %.4g / %.4g / %.4g\n", T[0], T[1], T[2]);
        for (t = 2; t >= 0; t--)
            printf("LAS: %s samples %7.1f ml%s, level %.3f - %.3f (SD %.4f)\n", name[t],
                   r.sample_ml[t], r.guards_off[t] ? " (guards off)" : "", r.level_min[t],
                   r.level_max[t], r.level_sd[t]);
        if (opt.subcortical)
            printf("LAS: grey matter samples by region %.1f ml\n", r.region_ml);
    }
    if (res && !ret)
        *res = r;

    las_interp_free(&ip);
    free(Fw);
    free(Fg);
    free(Fc);
    free(tis);
    free(wgt);
    return ret;
}

/**
 * \brief Bring an atlas from template space onto the grid of an image.
 *
 * Nearest neighbour sampling: every voxel of the image takes the label at
 * its position in the template, world2vox times (iy_x, iy_y, iy_z, 1).  The
 * range is tested before the position becomes an index, so a position far
 * outside the atlas is 0 like any other.
 *
 * \param atlas     (in)  atlas labels, x fastest
 * \param adims     (in)  its dimensions
 * \param world2vox (in)  row-major 4x4 matrix from the positions in iy to
 *                        the voxels of the atlas (0-based)
 * \param iy        (in)  3 volumes on the image grid: x, y and z of the
 *                        position in the template
 * \param n         (in)  number of voxels of the image
 * \param out       (out) atlas on the image grid; 0 where the position is
 *                        not finite or lies outside the atlas, which ends
 *                        half a voxel beyond the centres of its outer voxels
 *                        (as CAT_PartitionAtlasToImage())
 */
void CAT_LasAtlasToImage(const unsigned char *atlas, const int adims[3], const double world2vox[16],
                         const float *iy, size_t n, unsigned char *out)
{
    size_t i;

    for (i = 0; i < n; i++)
    {
        const double x = (double)iy[i], y = (double)iy[n + i], z = (double)iy[2 * n + i];
        double v[3];
        int k, idx[3], inside = 1;

        out[i] = 0;
        if (!isfinite(x) || !isfinite(y) || !isfinite(z))
            continue;
        for (k = 0; k < 3; k++)
        {
            v[k] = world2vox[4 * k] * x + world2vox[4 * k + 1] * y + world2vox[4 * k + 2] * z +
                   world2vox[4 * k + 3];
            /* the range first, in double: a position far outside has no int */
            if (!(v[k] > -0.5) || !(v[k] < (double)adims[k] - 0.5))
            {
                inside = 0;
                break;
            }
            idx[k] = (int)floor(v[k] + 0.5);
            if (idx[k] >= adims[k])
                idx[k] = adims[k] - 1;
        }
        if (inside)
            out[i] = atlas[((size_t)idx[2] * adims[1] + idx[1]) * adims[0] + idx[0]];
    }
}

/* ------------------------------------------------------------------------ */
/* cat_main_LASsimple.m                                                      */
/* ------------------------------------------------------------------------ */

#define LAS_SIMPLE_EPS ((float)2.220446049250313e-16) /* single(eps) */
#define LAS_SIMPLE_CLASS 128 /* a voxel belongs to a class above this of 255 */
#define LAS_SIMPLE_YMAX 2.0f /* upper limit of the result */

/* cat_stat_nanmedian: the middle value, or the mean of the two middle ones
   taken in double, as single.  Reorders a; NaN for an empty array. */
static float
las_simple_median(float *a, long n)
{
    double lo, hi;
    long k, i;

    if (n < 1)
        return (float)NAN;
    k = n / 2;
    hi = (double)las_select(a, n, k);
    if (n & 1)
        return (float)hi;
    /* the selection left nothing larger than a[k] before it */
    lo = (double)a[0];
    for (i = 1; i < k; i++)
    {
        if ((double)a[i] > lo)
            lo = (double)a[i];
    }
    return (float)((lo + hi) / 2.0);
}

/* cat_stat_nanstd(Yi(Yi > 0)): SD with n - 1, in double; NaN without values */
static double
las_simple_std(const float *yi, size_t n)
{
    double sum = 0.0, ss = 0.0, mean;
    size_t i, cnt = 0;

    for (i = 0; i < n; i++)
    {
        if (yi[i] > 0.0f)
        {
            sum += (double)yi[i];
            cnt++;
        }
    }
    if (cnt < 1)
        return NAN;
    mean = sum / (double)cnt;
    for (i = 0; i < n; i++)
    {
        if (yi[i] > 0.0f)
        {
            const double d = (double)yi[i] - mean;

            ss += d * d;
        }
    }
    return sqrt(ss / (double)((cnt > 1) ? cnt - 1 : 1));
}

/* median of vol over the voxels of a class */
static float
las_simple_class_median(const float *vol, const unsigned char *cls, size_t n)
{
    float *buf, med;
    size_t i;
    long cnt = 0, c = 0;

    for (i = 0; i < n; i++)
        cnt += (cls[i] > LAS_SIMPLE_CLASS && !isnan(vol[i]));
    if (cnt < 1)
        return (float)NAN;
    buf = SAFE_MALLOC(float, cnt);
    for (i = 0; i < n; i++)
    {
        if (cls[i] > LAS_SIMPLE_CLASS && !isnan(vol[i]))
            buf[c++] = vol[i];
    }
    med = las_simple_median(buf, cnt);
    free(buf);
    return med;
}

/**
 * \brief The simplified LAS of CAT12, cat_main_LASsimple.m, step by step.
 *
 * In single precision and in the order of the MATLAB function, so that the
 * result is MATLAB's to rounding: per class the field of its intensities by
 * cat12_vol_approx(), outliers against the field dropped, the field made
 * again, smoothed by 4 * (1 - lasstr) voxels and scaled to the peak; then
 * the piecewise linear mapping.  Everything is counted in voxels.  The
 * header says what the function expects of the image and where it departs
 * from MATLAB (a peak that is not given).
 *
 * \param src     (in)  bias-corrected image, x fastest, as SPM writes it:
 *                      not negative, a minimum near 0, white matter large
 *                      against 1.  NaN and +Inf are no data and mapped to 0;
 *                      with -Inf the minimum is not finite and the function
 *                      returns 2
 * \param cls_gm  (in)  grey matter class, 0..255 as SPM writes it
 * \param cls_wm  (in)  white matter class
 * \param cls_csf (in)  CSF class
 * \param dims    (in)  {nx, ny, nz}
 * \param peaks   (in)  intensity of CSF, GM and WM in the image; a value
 *                      that is not > 0 or not finite, or NULL: the median of
 *                      the class
 * \param lasstr  (in)  LASstr of the MATLAB function
 * \param las     (out) locally normalised image; NULL to skip
 * \param fields  (out) 3 volumes: the fields of the darkest, the middle
 *                      and the brightest tissue (CSF, GM, WM in a T1
 *                      image) in the units of the image; NULL to skip
 * \return 0 on success, 1 for invalid arguments, 2 if a class has no
 *         voxels, loses all of them as outliers (cat12_vol_approx() finds
 *         no value), has a median or a field median that is not above 0, as
 *         a class at the minimum of the image has (the zeros of a masked
 *         image), or if the darkest peak is not above min + 1.  With 1 and
 *         2 no output is written
 */
int CAT_LasSimple(const float *src, const unsigned char *cls_gm, const unsigned char *cls_wm,
                  const unsigned char *cls_csf, const int dims[3], const double peaks[3],
                  double lasstr, float *las, float *fields)
{
    const unsigned char *cls[3];
    float *ys, *yw, *lab[3] = {NULL, NULL, NULL};
    float shift, mn = FLT_MAX;
    double T[3], s;
    size_t n, i;
    int ci, si[3] = {0, 1, 2}, a, b, ret = 0;

    if (!src || !cls_gm || !cls_wm || !cls_csf || !dims || dims[0] < 1 || dims[1] < 1 ||
        dims[2] < 1 || !isfinite(lasstr))
        return 1;
    n = (size_t)dims[0] * dims[1] * dims[2];
    cls[0] = cls_gm;
    cls[1] = cls_wm;
    cls[2] = cls_csf;

    /* the order of the classes, GM, WM, CSF, is that of T3th in MATLAB */
    T[0] = peaks ? peaks[1] : NAN;
    T[1] = peaks ? peaks[2] : NAN;
    T[2] = peaks ? peaks[0] : NAN;

    /* minYsrc = min(Ysrc(:)) + 1; Ysrc = Ysrc + minYsrc.  For a minimum of 0
       that lifts every voxel to 1 or more, away from the 0 that means "no
       value" below; a negative minimum is lowered further, as in MATLAB. */
    for (i = 0; i < n; i++)
    {
        if (src[i] < mn)
            mn = src[i];
    }
    shift = mn + 1.0f;
    ys = SAFE_MALLOC(float, n);
    yw = SAFE_MALLOC(float, n);
    for (i = 0; i < n; i++)
        ys[i] = src[i] + shift;

    for (ci = 0; ci < 3 && !ret; ci++)
    {
        float *yi = SAFE_MALLOC(float, n), med, thr;
        int pass, est = 0;

        lab[ci] = yi;
        for (i = 0; i < n; i++)
            yi[i] = ys[i] * ((cls[ci][i] > LAS_SIMPLE_CLASS) ? 1.0f : 0.0f);

        /* Without a peak: the median of the class.  MATLAB takes it from
           the shifted image, which is one intensity unit too high for an
           image with a minimum of 0 -- harmless at intensities of hundreds
           and wrong for an image scaled to 1 -- so it is taken from the
           image itself here. */
        if (!(T[ci] > 0.0) || !isfinite(T[ci]))
        {
            T[ci] = (double)las_simple_class_median(src, cls[ci], n);
            est = 1;
        }
        /* a class whose median is not above 0 has no level to scale to */
        if (!isfinite(T[ci]) || !(T[ci] > 0.0))
        {
            ret = 2;
            break;
        }

        /* remove outliers: more than 4 SD above the peak, twice.  yi is the
           shifted image.  A given peak is compared as MATLAB compares it,
           without the shift; a peak estimated here is that of the image
           itself and takes the shift, or the limit would lie `shift` too
           low (below every voxel of the class at intensities near 1). */
        for (pass = 0; pass < 2; pass++)
        {
            thr = (float)(T[ci] + (est ? (double)shift : 0.0) + 4.0 * las_simple_std(yi, n));
            for (i = 0; i < n; i++)
            {
                if (yi[i] > thr)
                    yi[i] = 0.0f;
            }
        }

        /* a first approximation, and what differs from it by a factor of
           more than 1.2 is no sample */
        memcpy(yw, yi, sizeof(float) * n);
        if (cat12_vol_approx(yw, dims))
        {
            ret = 2;
            break;
        }
        for (i = 0; i < n; i++)
        {
            if (yi[i] > yw[i] * 1.2f || yi[i] < yw[i] / 1.2f)
                yi[i] = 0.0f;
        }

        /* the final approximation, smoothed by 4 * (1 - lasstr) voxels */
        if (cat12_vol_approx(yi, dims))
        {
            ret = 2;
            break;
        }
        s = 4.0 * ((1.0 - lasstr > 0.0) ? 1.0 - lasstr : 0.0);
        if (s > 0.0)
            cat12_vol_smooth3X(yi, dims, s);
        for (i = 0; i < n; i++)
            yi[i] = yi[i] - shift;

        /* scaled so that its median over the class is the peak.  A class
           whose field has no positive median -- it lies at the minimum of
           the image, zeros in a masked image -- cannot be scaled. */
        med = las_simple_class_median(yi, cls[ci], n);
        if (!isfinite(med) || !(med > 0.0f))
        {
            ret = 2;
            break;
        }
        for (i = 0; i < n; i++)
            yi[i] = yi[i] / med * (float)T[ci];
    }

    if (!ret)
    {
        /* the fields in the order of their peaks, so that the mapping also
           holds for another contrast */
        for (a = 0; a < 2; a++)
        {
            for (b = a + 1; b < 3; b++)
            {
                if (T[si[b]] < T[si[a]])
                {
                    const int t = si[a];

                    si[a] = si[b];
                    si[b] = t;
                }
            }
        }

        /* What is darker than the darkest field is mapped through
           (v - shift) / (field - shift), MATLAB's background at min + 1.  A
           darkest tissue that is not above it has no such range: the image
           is not on the scale the function expects (white matter near 1). */
        if (!(T[si[0]] > (double)shift))
            ret = 2;
    }
    if (!ret)
    {
        const float *lo = lab[si[0]], *mid = lab[si[1]], *hi = lab[si[2]];

        for (i = 0; i < n; i++)
        {
            const float v = ys[i] - shift;
            const float dhl = hi[i] - lo[i], dhm = hi[i] - mid[i], dml = mid[i] - lo[i];
            const float dlb = lo[i] - shift;
            const float e1 = 3.0f + (v - hi[i]) / ((dhl > LAS_SIMPLE_EPS) ? dhl : LAS_SIMPLE_EPS);
            const float e2 = 2.0f + (v - mid[i]) / ((dhm > LAS_SIMPLE_EPS) ? dhm : LAS_SIMPLE_EPS);
            const float e3 = 1.0f + (v - lo[i]) / ((dml > LAS_SIMPLE_EPS) ? dml : LAS_SIMPLE_EPS);
            const float e4 = (v - shift) / ((dlb > LAS_SIMPLE_EPS) ? dlb : LAS_SIMPLE_EPS);
            float y = 0.0f;

            /* a logical times the value, as in MATLAB: an infinite value
               outside its range gives NaN, which becomes 0 below */
            y = y + ((v >= hi[i]) ? 1.0f : 0.0f) * e1;
            y = y + ((v >= mid[i] && v < hi[i]) ? 1.0f : 0.0f) * e2;
            y = y + ((v >= lo[i] && v < mid[i]) ? 1.0f : 0.0f) * e3;
            y = y + ((v < lo[i]) ? 1.0f : 0.0f) * e4;
            y = y / 3.0f;
            if (isnan(y) || y < 0.0f)
                y = 0.0f;
            if (y > LAS_SIMPLE_YMAX)
                y = LAS_SIMPLE_YMAX;
            if (las)
                las[i] = y;
        }
        if (fields)
        {
            memcpy(fields, lo, sizeof(float) * n);
            memcpy(fields + n, mid, sizeof(float) * n);
            memcpy(fields + 2 * n, hi, sizeof(float) * n);
        }
    }

    free(ys);
    free(yw);
    for (ci = 0; ci < 3; ci++)
        free(lab[ci]);
    return ret;
}
