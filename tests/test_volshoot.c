#include "minunit.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_GeodesicShoot.h"
#include "spm_shoot.h"

/*
 * Geodesic shooting on an analytic phantom.
 *
 * The phantom is a brain-like ellipsoid: a white matter core whose surface is
 * folded by a few sinusoids, wrapped in a grey matter shell of constant
 * thickness.  The five templates are the phantom's tissue maps smoothed from
 * coarse (Template_0) to fine (Template_4), as CAT's shooting templates are.
 * Tissue maps are evaluated from the formula at every position, so no
 * interpolation of test data enters the comparisons.
 */

#define NX 45
#define NY 53
#define NZ 45
#define VOX 1.5

static const size_t NV = (size_t)NX * NY * NZ;

/** \brief Smooth step from 1 (inside, d < 0) to 0 (outside), width w mm. */
static double
inside(double d, double w)
{
    return 0.5 * (1.0 - tanh(d / w));
}

/** \brief GM and WM probability at world position (x, y, z) in mm. */
static void
phantom(double x, double y, double z, double ventricle, double *gm, double *wm)
{
    double r = sqrt((x * x) / (25.0 * 25.0) + (y * y) / (31.0 * 31.0) + (z * z) / (25.0 * 25.0));
    double fold = 2.0 * sin(0.35 * x) * cos(0.3 * y) + 1.5 * sin(0.25 * z + 0.4 * y);
    double dwm = r * 25.0 - (16.0 + fold);  /* folded core */
    double dbr = r * 25.0 - 22.0;           /* brain surface */
    double pw = inside(dwm, 0.8), pb = inside(dbr, 0.8);
    double pv = 0.0;

    if (ventricle > 0.0)
    {
        double rv = sqrt(x * x / (ventricle * ventricle) + y * y / (1.6 * ventricle * 1.6 * ventricle) +
                         z * z / (ventricle * ventricle));
        pv = inside((rv - 1.0) * ventricle, 0.8);
    }
    *wm = pw * (1.0 - pv);
    *gm = (pb - pw > 0.0) ? pb - pw : 0.0;
}

/** \brief NIfTI-style matrix of the grid, centred on the origin. */
static void
grid_matrix(double M[16])
{
    memset(M, 0, sizeof(double) * 16);
    M[0] = M[5] = M[10] = VOX;
    M[3] = -VOX * (NX - 1) / 2.0;
    M[7] = -VOX * (NY - 1) / 2.0;
    M[11] = -VOX * (NZ - 1) / 2.0;
    M[15] = 1.0;
}

/** \brief Smooth displacement (mm) used to deform the input. */
static void
displacement(double x, double y, double z, double amp, double d[3])
{
    d[0] = amp * sin(0.08 * y + 0.3) * cos(0.07 * z);
    d[1] = amp * 0.8 * sin(0.07 * x) * cos(0.09 * z + 0.2);
    d[2] = amp * 0.6 * cos(0.08 * x + 0.1) * sin(0.06 * y);
}

/**
 * \brief Tissue maps on the grid, at the positions moved by -displacement,
 *        so that structures move by about +displacement.
 */
static void
make_maps(float *gm, float *wm, double amp, double ventricle)
{
    double M[16];
    int i, j, k;

    grid_matrix(M);
    for (k = 0; k < NZ; k++)
        for (j = 0; j < NY; j++)
            for (i = 0; i < NX; i++)
            {
                size_t v = i + (size_t)NX * (j + (size_t)NY * k);
                double x = M[0] * i + M[3], y = M[5] * j + M[7], z = M[10] * k + M[11];
                double d[3], g, w;
                displacement(x, y, z, amp, d);
                phantom(x - d[0], y - d[1], z - d[2], ventricle, &g, &w);
                gm[v] = (float)g;
                wm[v] = (float)w;
            }
}

/** \brief Box smoothing with radius r voxels along each axis, in place. */
static void
box_smooth(float *v, int r)
{
    float *t = (float *)malloc(sizeof(float) * NV);
    int d[3] = {NX, NY, NZ}, ax, i, j, k, o;

    for (ax = 0; ax < 3; ax++)
    {
        memcpy(t, v, sizeof(float) * NV);
        for (k = 0; k < NZ; k++)
            for (j = 0; j < NY; j++)
                for (i = 0; i < NX; i++)
                {
                    int c[3] = {i, j, k};
                    double s = 0.0;
                    int n = 0;
                    for (o = -r; o <= r; o++)
                    {
                        int cc[3] = {c[0], c[1], c[2]};
                        cc[ax] += o;
                        if (cc[ax] < 0 || cc[ax] >= d[ax]) continue;
                        s += t[cc[0] + (size_t)NX * (cc[1] + (size_t)NY * cc[2])];
                        n++;
                    }
                    v[i + (size_t)NX * (j + (size_t)NY * k)] = (float)(s / n);
                }
    }
    free(t);
}

/** \brief The five templates (GM and WM each), smoothed coarse to fine. */
static float **
make_templates(void)
{
    float **tpl = (float **)malloc(sizeof(float *) * CAT_SHOOT_NTEMPLATES);
    int l;

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++)
    {
        tpl[l] = (float *)malloc(sizeof(float) * 2 * NV);
        make_maps(tpl[l], tpl[l] + NV, 0.0, 0.0);
        if (l < CAT_SHOOT_NTEMPLATES - 1)
        {
            box_smooth(tpl[l], CAT_SHOOT_NTEMPLATES - 1 - l);
            box_smooth(tpl[l] + NV, CAT_SHOOT_NTEMPLATES - 1 - l);
        }
    }
    return tpl;
}

/** \brief Trilinear value of vol at the 0-based voxel position (x, y, z). */
static double
trilinear(const float *vol, double x, double y, double z)
{
    int i = (int)floor(x), j = (int)floor(y), k = (int)floor(z), a, b, c;
    double fx = x - i, fy = y - j, fz = z - k, s = 0.0;

    for (c = 0; c < 2; c++)
        for (b = 0; b < 2; b++)
            for (a = 0; a < 2; a++)
            {
                int ii = i + a, jj = j + b, kk = k + c;
                double w = (a ? fx : 1 - fx) * (b ? fy : 1 - fy) * (c ? fz : 1 - fz);
                if (ii < 0) ii = 0;
                if (jj < 0) jj = 0;
                if (kk < 0) kk = 0;
                if (ii >= NX) ii = NX - 1;
                if (jj >= NY) jj = NY - 1;
                if (kk >= NZ) kk = NZ - 1;
                s += w * vol[ii + (size_t)NX * (jj + (size_t)NY * kk)];
            }
    return s;
}

/** \brief Mean squared GM+WM difference between the template and the pulled maps. */
static double
mismatch(const float *gm, const float *wm, const float *tpl, const float *y)
{
    double s = 0.0;
    size_t v;

    for (v = 0; v < NV; v++)
    {
        double px = y ? y[v] : (double)(v % NX);
        double py = y ? y[NV + v] : (double)((v / NX) % NY);
        double pz = y ? y[2 * NV + v] : (double)(v / ((size_t)NX * NY));
        double dg = trilinear(gm, px, py, pz) - tpl[v];
        double dw = trilinear(wm, px, py, pz) - tpl[NV + v];
        s += dg * dg + dw * dw;
    }
    return s / NV;
}

static int
run(const float *gm, const float *wm, float **tpl, double regstr, int threads,
    float *y, float *jac, CAT_VolShootInfo *info)
{
    const float *cls[2] = {gm, wm};
    const float *t[CAT_SHOOT_NTEMPLATES];
    CAT_VolShootOpts o;
    double M[16];
    int dims[3] = {NX, NY, NZ}, l;

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) t[l] = tpl[l];
    grid_matrix(M);
    CAT_VolShootOptionsInit(&o);
    o.regstr = regstr;
    o.n_threads = threads;
    return CAT_VolShoot(cls, 2, dims, M, NULL, t, dims, M, 0.0, NULL, &o, y, NULL, jac, info);
}

static int
all_finite(const float *v, size_t n)
{
    size_t i;
    for (i = 0; i < n; i++)
        if (!isfinite(v[i])) return 0;
    return 1;
}

/* The finest template registered to the series moves little.  It is not the
 * identity: the coarse levels match the sharp maps to smoothed templates. */
static void
test_identity(void)
{
    float **tpl = make_templates();
    float *y = (float *)malloc(sizeof(float) * 3 * NV), *jac = (float *)malloc(sizeof(float) * NV);
    CAT_VolShootInfo info;
    double mx = 0.0, mean = 0.0, jmin = HUGE_VAL, jmax = -HUGE_VAL, M[16];
    size_t v, nb = 0;
    int ret, l;

    ret = run(tpl[4], tpl[4] + NV, tpl, 1.0, 2, y, jac, &info);
    MU_ASSERT("identity: shooting succeeds", ret == 0);
    grid_matrix(M);
    for (v = 0; v < NV; v++)
    {
        int i = (int)(v % NX), j = (int)((v / NX) % NY), k = (int)(v / ((size_t)NX * NY));
        double d = sqrt((y[v] - i) * (y[v] - i) + (y[NV + v] - j) * (y[NV + v] - j) +
                        (y[2 * NV + v] - k) * (y[2 * NV + v] - k)), g, w;
        phantom(M[0] * i + M[3], M[5] * j + M[7], M[10] * k + M[11], 0.0, &g, &w);
        if (g + w < 0.5) continue;
        mean += d;
        nb++;
        if (d > mx) mx = d;
        if (jac[v] < jmin) jmin = jac[v];
        if (jac[v] > jmax) jmax = jac[v];
    }
    mean /= nb;
    if (mean >= 0.25 || mx >= 1.0 || jmin <= 0.8 || jmax >= 1.25)
        printf("  identity: |y - x| in the brain: mean %.3f, max %.3f voxels; det %.3f..%.3f\n",
               mean, mx, jmin, jmax);
    MU_ASSERT("identity: y stays near the identity in the brain", mean < 0.25 && mx < 1.0);
    MU_ASSERT("identity: Jacobians near 1 in the brain", jmin > 0.8 && jmax < 1.25);

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) free(tpl[l]);
    free(tpl);
    free(y);
    free(jac);
}

/* A known smooth deformation is undone: the mismatch drops and the field
 * follows the displacement. */
static void
test_recovers_deformation(void)
{
    float **tpl = make_templates();
    float *gm = (float *)malloc(sizeof(float) * NV), *wm = (float *)malloc(sizeof(float) * NV);
    float *y = (float *)malloc(sizeof(float) * 3 * NV), *jac = (float *)malloc(sizeof(float) * NV);
    float *y4 = (float *)malloc(sizeof(float) * 3 * NV);
    CAT_VolShootInfo info;
    double M[16], before, after, err = 0.0;
    size_t v, nb = 0;
    int ret, l;

    make_maps(gm, wm, 3.0, 0.0);
    before = mismatch(gm, wm, tpl[4], NULL);
    ret = run(gm, wm, tpl, 1.0, 1, y, jac, &info);
    MU_ASSERT("deformation: shooting succeeds", ret == 0);
    MU_ASSERT("deformation: finite field", all_finite(y, 3 * NV));
    after = mismatch(gm, wm, tpl[4], y);
    if (after >= 0.3 * before)
        printf("  deformation: mismatch %.5f -> %.5f\n", before, after);
    MU_ASSERT("deformation: the mismatch drops below 30%", after < 0.3 * before);
    MU_ASSERT("deformation: positive Jacobians", info.det_min > 0.0);

    /* inside the brain y - x follows the displacement */
    grid_matrix(M);
    for (v = 0; v < NV; v++)
    {
        int i = (int)(v % NX), j = (int)((v / NX) % NY), k = (int)(v / ((size_t)NX * NY));
        double x = M[0] * i + M[3], yy = M[5] * j + M[7], z = M[10] * k + M[11], d[3], g, w;
        phantom(x, yy, z, 0.0, &g, &w);
        if (g + w < 0.5) continue;
        displacement(x, yy, z, 3.0, d);
        err += fabs((y[v] - i) * VOX - d[0]) + fabs((y[NV + v] - j) * VOX - d[1]) +
               fabs((y[2 * NV + v] - k) * VOX - d[2]);
        nb++;
    }
    err /= 3.0 * nb;
    if (err >= 0.6)
        printf("  deformation: mean |error| %.3f mm\n", err);
    MU_ASSERT("deformation: displacement recovered within 0.6 mm on average", err < 0.6);

    /* the same result for every number of threads */
    ret = run(gm, wm, tpl, 1.0, 4, y4, jac, &info);
    MU_ASSERT("threads: shooting succeeds", ret == 0);
    MU_ASSERT("threads: 1 and 4 threads give identical fields",
              memcmp(y, y4, sizeof(float) * 3 * NV) == 0);

    /* SPM's default schedule converges as well */
    ret = run(gm, wm, tpl, 4, 2, y4, jac, &info);
    MU_ASSERT("regstr 4: shooting succeeds", ret == 0);
    after = mismatch(gm, wm, tpl[4], y4);
    MU_ASSERT("regstr 4: the mismatch drops below 30%", after < 0.3 * before);

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) free(tpl[l]);
    free(tpl);
    free(gm);
    free(wm);
    free(y);
    free(y4);
    free(jac);
}

/* Very large ventricles get a class of their own and the run stays finite. */
static void
test_hydro(void)
{
    float **tpl = make_templates();
    float *gm = (float *)malloc(sizeof(float) * NV), *wm = (float *)malloc(sizeof(float) * NV);
    float *y = (float *)malloc(sizeof(float) * 3 * NV), *jac = (float *)malloc(sizeof(float) * NV);
    CAT_VolShootInfo info;
    int ret, l;

    make_maps(gm, wm, 0.0, 11.0);
    ret = run(gm, wm, tpl, 1.0, 2, y, jac, &info);
    MU_ASSERT("hydro: shooting succeeds", ret == 0);
    if (info.hydro_levels == 0)
        printf("  hydro: the ventricle class was not used\n");
    MU_ASSERT("hydro: the ventricle class is used", info.hydro_levels > 0);
    MU_ASSERT("hydro: finite field", all_finite(y, 3 * NV) && all_finite(jac, NV));

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) free(tpl[l]);
    free(tpl);
    free(gm);
    free(wm);
    free(y);
    free(jac);
}

/** \brief Mean |a - b| over the voxels of a 3 x NV field (in voxels). */
static double
field_diff(const float *a, const float *b, const unsigned char *in)
{
    double s = 0.0;
    size_t v, n = 0;

    for (v = 0; v < NV; v++)
    {
        if (in && !in[v]) continue;
        s += sqrt((a[v] - b[v]) * (a[v] - b[v]) + (a[NV + v] - b[NV + v]) * (a[NV + v] - b[NV + v]) +
                  (a[2 * NV + v] - b[2 * NV + v]) * (a[2 * NV + v] - b[2 * NV + v]));
        n++;
    }
    return n ? s / n : 0.0;
}

static int
run_label(const float *lab, float **ltpl, const float *lesion, float *y, float *jac,
          CAT_VolShootInfo *info)
{
    CAT_VolShootIntensity ich;
    CAT_VolShootOpts o;
    double M[16];
    int dims[3] = {NX, NY, NZ}, l;

    memset(&ich, 0, sizeof(ich));
    ich.img = lab;
    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) ich.tpl[l] = ltpl[l];
    ich.weight = 0.25;
    ich.degree = 3;
    ich.from = 0;
    grid_matrix(M);
    CAT_VolShootOptionsInit(&o);
    o.n_threads = 2;
    return CAT_VolShootEx(NULL, 0, dims, M, NULL, NULL, dims, M, 0.0, lesion, &ich, &o, y, NULL,
                          jac, info);
}

/* A partial-volume label image alone, against the label templates the tissue
 * templates predict, undoes the known deformation as well; its background
 * takes no part.  A lesion mask keeps a corrupted region from pulling. */
static void
test_label(void)
{
    float **tpl = make_templates(), *ltpl[CAT_SHOOT_NTEMPLATES];
    float *gm = (float *)malloc(sizeof(float) * NV), *wm = (float *)malloc(sizeof(float) * NV);
    float *lab = (float *)malloc(sizeof(float) * NV), *bad = (float *)malloc(sizeof(float) * NV);
    float *lesion = (float *)calloc(NV, sizeof(float));
    float *y = (float *)malloc(sizeof(float) * 3 * NV), *jac = (float *)malloc(sizeof(float) * NV);
    float *y1 = (float *)malloc(sizeof(float) * 3 * NV), *y2 = (float *)malloc(sizeof(float) * 3 * NV);
    unsigned char *near = (unsigned char *)calloc(NV, 1);
    CAT_VolShootInfo info;
    double M[16], before, after, err = 0.0, d_free, d_masked;
    size_t v, nb = 0;
    int dims[3] = {NX, NY, NZ}, ret, l;

    /* 1 + GM + 2 WM */
    {
        const float t2[4] = {0.2f, 0.5f, 0.3f, 0.5f};
        float out[2];
        CAT_VolShootLabelTemplate(t2, (int[]){2, 1, 1}, out);
        MU_ASSERT("label template: 1 + GM + 2 WM",
                  fabsf(out[0] - 1.8f) < 1e-6f && fabsf(out[1] - 2.5f) < 1e-6f);
    }
    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++)
    {
        ltpl[l] = (float *)malloc(sizeof(float) * NV);
        CAT_VolShootLabelTemplate(tpl[l], dims, ltpl[l]);
    }

    /* the deformed phantom as a skull-stripped label: CSF 1 for about 3 mm
     * around the brain, background 0 beyond */
    make_maps(gm, wm, 3.0, 0.0);
    for (v = 0; v < NV; v++) lab[v] = gm[v] + wm[v];
    box_smooth(lab, 2);
    for (v = 0; v < NV; v++) lab[v] = (lab[v] > 0.01f) ? 1.0f + gm[v] + 2.0f * wm[v] : 0.0f;

    before = mismatch(gm, wm, tpl[4], NULL);
    ret = run_label(lab, ltpl, NULL, y, jac, &info);
    MU_ASSERT("label: shooting succeeds", ret == 0);
    MU_ASSERT("label: finite field", all_finite(y, 3 * NV) && all_finite(jac, NV));
    MU_ASSERT("label: positive Jacobians", info.det_min > 0.0);
    after = mismatch(gm, wm, tpl[4], y);
    if (after >= 0.3 * before)
        printf("  label: mismatch %.5f -> %.5f\n", before, after);
    MU_ASSERT("label: the mismatch drops below 30%", after < 0.3 * before);
    grid_matrix(M);
    for (v = 0; v < NV; v++)
    {
        int i = (int)(v % NX), j = (int)((v / NX) % NY), k = (int)(v / ((size_t)NX * NY));
        double x = M[0] * i + M[3], yy = M[5] * j + M[7], z = M[10] * k + M[11], d[3], g, w;
        phantom(x, yy, z, 0.0, &g, &w);
        if (g + w < 0.5) continue;
        displacement(x, yy, z, 3.0, d);
        err += fabs((y[v] - i) * VOX - d[0]) + fabs((y[NV + v] - j) * VOX - d[1]) +
               fabs((y[2 * NV + v] - k) * VOX - d[2]);
        nb++;
    }
    err /= 3.0 * nb;
    if (err >= 0.6)
        printf("  label: mean |error| %.3f mm\n", err);
    MU_ASSERT("label: displacement recovered within 0.6 mm on average", err < 0.6);

    /* a CSF-filled hole of 6 mm radius in the white matter, once unmasked
     * and once under a lesion mask: the mask keeps the field near the clean
     * one where the template samples the hole */
    memcpy(bad, lab, sizeof(float) * NV);
    for (v = 0; v < NV; v++)
    {
        int i = (int)(v % NX), j = (int)((v / NX) % NY), k = (int)(v / ((size_t)NX * NY));
        double x = M[0] * i + M[3], yy = M[5] * j + M[7] - 8.0, z = M[10] * k + M[11];
        if (x * x + yy * yy + z * z <= 36.0)
        {
            bad[v] = 1.0f;
            lesion[v] = 1.0f;
        }
    }
    for (v = 0; v < NV; v++)
    {
        double x = M[0] * y[v] + M[3], yy = M[5] * y[NV + v] + M[7] - 8.0,
               z = M[10] * y[2 * NV + v] + M[11];
        near[v] = (x * x + yy * yy + z * z <= 100.0);
    }
    ret = run_label(bad, ltpl, NULL, y1, jac, &info);
    MU_ASSERT("label lesion: unmasked run succeeds", ret == 0);
    ret = run_label(bad, ltpl, lesion, y2, jac, &info);
    MU_ASSERT("label lesion: masked run succeeds", ret == 0);
    d_free = field_diff(y1, y, near);
    d_masked = field_diff(y2, y, near);
    if (!(d_masked < 0.25 * d_free))
        printf("  label lesion: |y - y_clean| near the hole %.4f unmasked, %.4f masked (voxels)\n",
               d_free, d_masked);
    MU_ASSERT("label lesion: the mask keeps the field near the clean one", d_masked < 0.25 * d_free);

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++)
    {
        free(tpl[l]);
        free(ltpl[l]);
    }
    free(tpl);
    free(gm);
    free(wm);
    free(lab);
    free(bad);
    free(lesion);
    free(y);
    free(y1);
    free(y2);
    free(jac);
    free(near);
}

/* Invalid input is refused, not crashed on. */
/* ------------------------------------------------------------------ */
/* A data model with merged classes (CAT_VolShootModel.merge_from)     */
/* ------------------------------------------------------------------ */

#define NC4 4

/** \brief GM, WM and two classes around the brain that meet at the radius rout (mm). */
static void
phantom4(double x, double y, double z, double rout, double p[NC4])
{
    double r = 25.0 * sqrt((x * x) / (25.0 * 25.0) + (y * y) / (31.0 * 31.0) + (z * z) / (25.0 * 25.0));
    double g, w, rest, po = inside(r - rout, 0.8);

    phantom(x, y, z, 0.0, &g, &w);
    rest = 1.0 - g - w;
    if (rest < 0.0) rest = 0.0;
    p[0] = g;
    p[1] = w;
    p[2] = rest * po;
    p[3] = rest * (1.0 - po);
}

typedef struct
{
    double amp;  /* displacement of the subject, mm */
    double rout; /* where its two outer classes meet, mm */
} Subject4;

/** \brief CAT_VolShootModel.update: the class maps of a Subject4 as likelihoods. */
static int
subject4_update(void *ctx, const CAT_VolShootLevel *lv, float *f, double *logw)
{
    const Subject4 *s = (const Subject4 *)ctx;
    const double *T = lv->to_input;
    size_t n = (size_t)lv->dims[0] * lv->dims[1] * lv->dims[2];
    double M[16];
    int i, j, k, c;

    grid_matrix(M);
    for (k = 0; k < lv->dims[2]; k++)
        for (j = 0; j < lv->dims[1]; j++)
            for (i = 0; i < lv->dims[0]; i++)
            {
                size_t v = i + (size_t)lv->dims[0] * (j + (size_t)lv->dims[1] * k);
                /* registration voxel (1-based) -> input voxel (0-based) -> mm */
                double vx = T[0] * (i + 1) + T[1] * (j + 1) + T[2] * (k + 1) + T[3] - 1.0;
                double vy = T[4] * (i + 1) + T[5] * (j + 1) + T[6] * (k + 1) + T[7] - 1.0;
                double vz = T[8] * (i + 1) + T[9] * (j + 1) + T[10] * (k + 1) + T[11] - 1.0;
                double x = M[0] * vx + M[3], y = M[5] * vy + M[7], z = M[10] * vz + M[11];
                double d[3], p[NC4], sum = 0.0;
                displacement(x, y, z, s->amp, d);
                phantom4(x - d[0], y - d[1], z - d[2], s->rout, p);
                for (c = 0; c < NC4; c++) sum += p[c];
                for (c = 0; c < NC4; c++) f[c * n + v] = (float)(p[c] / sum);
            }
    for (c = 0; c < NC4; c++) logw[c] = 0.0;
    return 0;
}

/** \brief Shooting of a Subject4 to four-class templates, with merged classes. */
static int
run4(Subject4 *s, float **tpl, int merge_from, int merge_level, float *y)
{
    const float *t[CAT_SHOOT_NTEMPLATES];
    CAT_VolShootModel model;
    CAT_VolShootOpts o;
    double M[16];
    int dims[3] = {NX, NY, NZ}, l;

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) t[l] = tpl[l];
    grid_matrix(M);
    CAT_VolShootOptionsInit(&o);
    o.regstr = 1.0; /* the same iterations for every subject */
    o.nits = 20;
    o.n_threads = 2;
    model.n_cls = NC4;
    model.ctx = s;
    model.update = subject4_update;
    model.merge_from = merge_from;
    model.merge_level = merge_level;
    model.loglik = NULL;
    return CAT_VolShootFit(&model, dims, M, NULL, t, dims, M, 0.0, &o, y, NULL, NULL, NULL);
}

/** \brief Largest difference between two deformations, in voxels. */
static double
field_distance(const float *a, const float *b)
{
    double m = 0.0;
    size_t v;

    for (v = 0; v < 3 * NV; v++)
    {
        double d = fabs((double)a[v] - (double)b[v]);
        if (d > m) m = d;
    }
    return m;
}

/* Merged classes are matched as one: a boundary between two of them moves
 * the deformation when every class is matched by itself, and exerts no force
 * when they are merged, while the classes that are not merged are registered
 * as before.  Merging a single class changes nothing. */
static void
test_model_merge(void)
{
    float **tpl = (float **)malloc(sizeof(float *) * CAT_SHOOT_NTEMPLATES);
    float *y0 = (float *)malloc(sizeof(float) * 3 * NV), *y1 = (float *)malloc(sizeof(float) * 3 * NV);
    float *gm = (float *)malloc(sizeof(float) * NV), *wm = (float *)malloc(sizeof(float) * NV);
    Subject4 same = {0.0, 27.0}, ring = {0.0, 30.0}, moved = {3.0, 27.0};
    double M[16], apart, merged, before, all, two;
    int l, c, i, j, k, r0, r1;

    grid_matrix(M);
    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++)
    {
        tpl[l] = (float *)malloc(sizeof(float) * NC4 * NV);
        for (k = 0; k < NZ; k++)
            for (j = 0; j < NY; j++)
                for (i = 0; i < NX; i++)
                {
                    size_t v = i + (size_t)NX * (j + (size_t)NY * k);
                    double p[NC4];
                    phantom4(M[0] * i + M[3], M[5] * j + M[7], M[10] * k + M[11], 27.0, p);
                    for (c = 0; c < NC4; c++) tpl[l][c * NV + v] = (float)p[c];
                }
        if (l < CAT_SHOOT_NTEMPLATES - 1)
            for (c = 0; c < NC4; c++) box_smooth(tpl[l] + c * NV, CAT_SHOOT_NTEMPLATES - 1 - l);
    }

    /* a subject whose outer classes meet 3 mm further out */
    r0 = run4(&same, tpl, 0, 0, y0);
    r1 = run4(&ring, tpl, 0, 0, y1);
    MU_ASSERT("merge: shooting with a data model succeeds", r0 == 0 && r1 == 0);
    apart = field_distance(y0, y1);
    r0 = run4(&same, tpl, 2, 0, y0);
    r1 = run4(&ring, tpl, 2, 0, y1);
    MU_ASSERT("merge: shooting with merged classes succeeds", r0 == 0 && r1 == 0);
    MU_ASSERT("merge: finite field", all_finite(y0, 3 * NV) && all_finite(y1, 3 * NV));
    merged = field_distance(y0, y1);
    if (!(apart > 0.5) || !(merged < 0.1 * apart))
        printf("  merge: boundary of the outer classes moves the field by %.3f voxels, merged by %.3f\n",
               apart, merged);
    MU_ASSERT("merge: each class by itself follows the boundary of the outer classes", apart > 0.5);
    MU_ASSERT("merge: merged, that boundary exerts no force", merged < 0.1 * apart);

    /* from the last level on only: in between */
    r1 = run4(&ring, tpl, 2, CAT_SHOOT_NTEMPLATES - 1, y1);
    r0 = run4(&ring, tpl, 0, 0, y0);
    MU_ASSERT("merge: shooting with a merged last level succeeds", r0 == 0 && r1 == 0);
    MU_ASSERT("merge: the last level alone changes the field", field_distance(y0, y1) > 0.0);

    /* the brain is registered with merged outer classes as without */
    make_maps(gm, wm, 3.0, 0.0);
    before = mismatch(gm, wm, tpl[4], NULL);
    r0 = run4(&moved, tpl, 0, 0, y0);
    r1 = run4(&moved, tpl, 2, 0, y1);
    MU_ASSERT("merge: shooting of a deformed subject succeeds", r0 == 0 && r1 == 0);
    all = mismatch(gm, wm, tpl[4], y0);
    two = mismatch(gm, wm, tpl[4], y1);
    if (!(two < 0.3 * before) || !(two < 1.5 * all))
        printf("  merge: mismatch %.5f -> %.5f (every class), %.5f (merged)\n", before, all, two);
    MU_ASSERT("merge: grey and white matter are registered with merged outer classes",
              two < 0.3 * before && two < 1.5 * all);

    /* a single class to merge is no merge */
    r1 = run4(&moved, tpl, NC4 - 1, 0, y1);
    MU_ASSERT("merge: one class from the index on changes nothing",
              r1 == 0 && memcmp(y0, y1, sizeof(float) * 3 * NV) == 0);

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) free(tpl[l]);
    free(tpl);
    free(y0);
    free(y1);
    free(gm);
    free(wm);
}

/* ------------------------------------------------------------------ */
/* Step control (CAT_VolShootOpts.step_control)                        */
/* ------------------------------------------------------------------ */

/** \brief CAT_VolShootModel.loglik that no step can improve: the deformation
 *  is penalised by its distance from the identity. */
static int
loglik_identity(void *ctx, const CAT_VolShootLevel *lv, double *ll)
{
    const int *d = lv->dims;
    size_t n = (size_t)d[0] * d[1] * d[2];
    double s = 0.0;
    int i, j, k;

    (void)ctx;
    for (k = 0; k < d[2]; k++)
        for (j = 0; j < d[1]; j++)
            for (i = 0; i < d[0]; i++)
            {
                size_t v = i + (size_t)d[0] * (j + (size_t)d[1] * k);
                double dx = lv->y[v] - (i + 1), dy = lv->y[n + v] - (j + 1);
                double dz = lv->y[2 * n + v] - (k + 1);
                s += dx * dx + dy * dy + dz * dz;
            }
    *ll = -1e9 * s;
    return 0;
}

/** \brief CAT_VolShootModel.loglik that every step improves. */
static int
loglik_any(void *ctx, const CAT_VolShootLevel *lv, double *ll)
{
    (void)ctx;
    *ll = lv->unchanged ? 0.0 : 1e30;
    return 0;
}

/** \brief run4() with a loglik and step control. */
static int
run4_step(Subject4 *s, float **tpl, int (*loglik)(void *, const CAT_VolShootLevel *, double *),
          int step_control, float *y, CAT_VolShootInfo *info)
{
    const float *t[CAT_SHOOT_NTEMPLATES];
    CAT_VolShootModel model;
    CAT_VolShootOpts o;
    double M[16];
    int dims[3] = {NX, NY, NZ}, l;

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) t[l] = tpl[l];
    grid_matrix(M);
    CAT_VolShootOptionsInit(&o);
    o.regstr = 1.0;
    o.nits = 20;
    o.n_threads = 2;
    o.step_control = step_control;
    model.n_cls = NC4;
    model.ctx = s;
    model.update = subject4_update;
    model.merge_from = 0;
    model.merge_level = 0;
    model.loglik = loglik;
    return CAT_VolShootFit(&model, dims, M, NULL, t, dims, M, 0.0, &o, y, NULL, NULL, info);
}

/* A step that does not lower the objective is halved and finally undone, and
 * the registration goes on; a step that lowers it is kept as it is. */
static void
test_step_control(void)
{
    float **tpl = (float **)malloc(sizeof(float *) * CAT_SHOOT_NTEMPLATES);
    float *y0 = (float *)malloc(sizeof(float) * 3 * NV), *y1 = (float *)malloc(sizeof(float) * 3 * NV);
    Subject4 moved = {3.0, 27.0};
    CAT_VolShootInfo i0, i1;
    double M[16], off = 0.0, moves;
    int l, c, i, j, k, r0, r1;

    grid_matrix(M);
    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++)
    {
        tpl[l] = (float *)malloc(sizeof(float) * NC4 * NV);
        for (k = 0; k < NZ; k++)
            for (j = 0; j < NY; j++)
                for (i = 0; i < NX; i++)
                {
                    size_t v = i + (size_t)NX * (j + (size_t)NY * k);
                    double p[NC4];
                    phantom4(M[0] * i + M[3], M[5] * j + M[7], M[10] * k + M[11], 27.0, p);
                    for (c = 0; c < NC4; c++) tpl[l][c * NV + v] = (float)p[c];
                }
        if (l < CAT_SHOOT_NTEMPLATES - 1)
            for (c = 0; c < NC4; c++) box_smooth(tpl[l] + c * NV, CAT_SHOOT_NTEMPLATES - 1 - l);
    }

    /* without step control the subject is registered */
    r0 = run4_step(&moved, tpl, NULL, 1, y0, &i0);
    MU_ASSERT("step control: shooting without a loglik succeeds", r0 == 0);
    MU_ASSERT("step control: needs a loglik", i0.step_halvings == 0 && i0.steps_reverted == 0);
    for (k = 0; k < NZ; k++)
        for (j = 0; j < NY; j++)
            for (i = 0; i < NX; i++)
            {
                size_t v = i + (size_t)NX * (j + (size_t)NY * k);
                double dx = y0[v] - i, dy = y0[NV + v] - j, dz = y0[2 * NV + v] - k;
                double dd = sqrt(dx * dx + dy * dy + dz * dz);
                if (dd > off) off = dd;
            }
    moves = off;
    MU_ASSERT("step control: the subject moves the field", moves > 0.5);

    /* no step improves: every one is undone, the field stays the identity */
    r1 = run4_step(&moved, tpl, loglik_identity, 1, y1, &i1);
    MU_ASSERT("step control: shooting with step control succeeds", r1 == 0);
    off = 0.0;
    for (k = 0; k < NZ; k++)
        for (j = 0; j < NY; j++)
            for (i = 0; i < NX; i++)
            {
                size_t v = i + (size_t)NX * (j + (size_t)NY * k);
                double dx = y1[v] - i, dy = y1[NV + v] - j, dz = y1[2 * NV + v] - k;
                double dd = sqrt(dx * dx + dy * dy + dz * dz);
                if (dd > off) off = dd;
            }
    if (!(off < 1e-3) || i1.steps_reverted != i1.iterations)
        printf("  step control: %d of %d steps undone, field %.4f voxels from the identity\n",
               i1.steps_reverted, i1.iterations, off);
    MU_ASSERT("step control: steps that do not improve are undone", i1.steps_reverted == i1.iterations);
    MU_ASSERT("step control: each after the shortest step was tried",
              i1.step_halvings == CAT_SHOOT_MAX_HALVINGS * i1.iterations);
    MU_ASSERT("step control: undone steps leave the identity", off < 1e-3);
    MU_ASSERT("step control: an undone step does not end the level",
              i1.iterations == i0.iterations);

    /* every step improves: the registration is that without step control */
    r1 = run4_step(&moved, tpl, loglik_any, 1, y1, &i1);
    MU_ASSERT("step control: steps that improve are kept as they are",
              r1 == 0 && i1.step_halvings == 0 && i1.steps_reverted == 0 &&
                  memcmp(y0, y1, sizeof(float) * 3 * NV) == 0);
    r1 = run4_step(&moved, tpl, loglik_identity, 0, y1, &i1);
    MU_ASSERT("step control: 0 takes every step",
              r1 == 0 && memcmp(y0, y1, sizeof(float) * 3 * NV) == 0);

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) free(tpl[l]);
    free(tpl);
    free(y0);
    free(y1);
}

static void
test_invalid(void)
{
    CAT_VolShootOpts o;
    float y[3];
    int dims[3] = {NX, NY, NZ};
    double M[16];

    grid_matrix(M);
    CAT_VolShootOptionsInit(&o);
    MU_ASSERT("defaults: regstr 1", o.regstr == 1.0);
    MU_ASSERT("defaults: half of CAT's regularisation", o.reg_scale == 0.5);
    MU_ASSERT("defaults: 64 iterations", o.nits == 64);
    MU_ASSERT("defaults: step control", o.step_control == 1);
    MU_ASSERT("invalid: no maps", CAT_VolShoot(NULL, 2, dims, M, NULL, NULL, dims, M, 1.5,
                                               NULL, &o, y, NULL, NULL, NULL) == 1);
    {
        float a = 0.0f;
        const float *cls[2] = {&a, &a}, *t[CAT_SHOOT_NTEMPLATES] = {&a, &a, &a, &a, &a};
        int nits;
        for (nits = 1; nits < 3; nits++)
        {
            o.nits = nits;
            MU_ASSERT("invalid: fewer than three iterations",
                      CAT_VolShoot(cls, 2, dims, M, NULL, t, dims, M, 1.5, NULL, &o, y, NULL,
                                   NULL, NULL) == 1);
        }
        o.nits = 64;
    }
    {
        /* it divided by the resolution of the first level, whatever that was */
        const double lowres[] = {0.0, -2.5, NAN, INFINITY, 1e-9, 1e4};
        float a = 0.0f;
        const float *cls[2] = {&a, &a}, *t[CAT_SHOOT_NTEMPLATES] = {&a, &a, &a, &a, &a};
        int k;
        for (k = 0; k < (int)(sizeof(lowres) / sizeof(lowres[0])); k++)
        {
            o.lowres = lowres[k];
            MU_ASSERT("invalid: a coarsest resolution without a grid",
                      CAT_VolShoot(cls, 2, dims, M, NULL, t, dims, M, 1.5, NULL, &o, y, NULL,
                                   NULL, NULL) == 1);
        }
        o.lowres = 2.5;
    }
    o.regstr = 2.0;
    {
        float a = 0.0f;
        const float *cls[2] = {&a, &a}, *t[CAT_SHOOT_NTEMPLATES] = {&a, &a, &a, &a, &a};
        const int threads = spm_shoot_get_threads();
        o.n_threads = threads + 2;
        MU_ASSERT("invalid: regstr 2 is not supported",
                  CAT_VolShoot(cls, 2, dims, M, NULL, t, dims, M, 1.5, NULL, &o, y, NULL,
                               NULL, NULL) == 1);
        MU_ASSERT("invalid: the threads of the primitives are as before",
                  spm_shoot_get_threads() == threads);
    }
}

static void
test_invalid_iterations(void)
{
    float **tpl = make_templates();
    float *y = (float *)malloc(sizeof(float) * 3 * NV);
    const float *cls[2] = {tpl[4], tpl[4] + NV};
    const float *t[CAT_SHOOT_NTEMPLATES];
    CAT_VolShootOpts o;
    CAT_VolShootInfo info;
    double M[16];
    int nits, l;

    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) t[l] = tpl[l];
    grid_matrix(M);
    CAT_VolShootOptionsInit(&o);
    for (nits = 1; nits < 3; nits++)
    {
        o.nits = nits;
        MU_ASSERT("shooting rejects fewer than three iterations",
                  CAT_VolShoot(cls, 2, (int[]){NX, NY, NZ}, M, NULL, t, (int[]){NX, NY, NZ},
                               M, 1.5, NULL, &o, y, NULL, NULL, &info) == 1);
    }

    free(y);
    for (l = 0; l < CAT_SHOOT_NTEMPLATES; l++) free(tpl[l]);
    free(tpl);
}

int main(void)
{
    MU_RUN_TEST(test_invalid);
    MU_RUN_TEST(test_invalid_iterations);
    MU_RUN_TEST(test_identity);
    MU_RUN_TEST(test_recovers_deformation);
    MU_RUN_TEST(test_hydro);
    MU_RUN_TEST(test_label);
    MU_RUN_TEST(test_model_merge);
    MU_RUN_TEST(test_step_control);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
