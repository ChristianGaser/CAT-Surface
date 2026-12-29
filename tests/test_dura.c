/*
 * Unit tests for CAT_Dura.c: strips of dura at the skull that a label map
 * calls white matter, and the rim of dura outside the CSF (at the end).
 *
 * The brain is a ball: white matter up to 22 mm, grey matter to 25 mm, CSF to
 * 27 mm.  On top of the grey matter lie caps of 2 mm that are as bright as
 * white matter and labelled so, one per direction.  Only the one towards +x
 * is a strip that has to go; every other one fails a single condition.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "minunit.h"
#include "CAT_Dura.h"

#define BN 80
#define TN 52
static const int bd[3] = {BN, BN, BN};
static const double vox1[3] = {1.0, 1.0, 1.0};
static const size_t BV = (size_t)BN * BN * BN;
static const size_t TV = (size_t)TN * TN * TN;

/* the caps, by the direction they lie in */
enum { NONE = -1, STRIP, CORTEX, SMALL, NOPOS, MASKED, HIND, NCAPS };

typedef struct
{
    float *label, *src, *pos, *tpl;
    unsigned char *mask, *region, *removed;
    signed char *cap; /* the cap a voxel belongs to */
    double w2v[16];
    int td[3];
} Phantom;

/** \brief The cap at a position in mm from the centre, and none below 25 mm
 *         but for the bright cortex, which reaches down to white matter. */
static int
cap_at(double x, double y, double z)
{
    static const double dir[NCAPS][3] = {{1, 0, 0},  {-1, 0, 0}, {0, 1, 0},
                                         {0, -1, 0}, {0, 0, 1},  {0, 0, -1}};
    const double r = sqrt(x * x + y * y + z * z);
    int k;

    if (r < 22.0 || r >= 27.0)
        return NONE;
    for (k = 0; k < NCAPS; k++)
    {
        const double c = (x * dir[k][0] + y * dir[k][1] + z * dir[k][2]) / r;

        if (c > ((k == SMALL) ? 0.9985 : 0.94) && (r >= 25.0 || k == CORTEX))
            return k;
    }
    return NONE;
}

static void
make_phantom(Phantom *p)
{
    size_t v;
    int x, y, z;

    p->label = (float *)calloc(BV, sizeof(float));
    p->src = (float *)calloc(BV, sizeof(float));
    p->pos = (float *)malloc(sizeof(float) * 3 * BV);
    p->mask = (unsigned char *)malloc(BV);
    p->region = (unsigned char *)calloc(BV, 1);
    p->removed = (unsigned char *)malloc(BV);
    p->cap = (signed char *)malloc(BV);
    p->tpl = (float *)calloc(6 * TV, sizeof(float));
    memset(p->mask, 1, BV);
    for (v = 0, z = 0; z < BN; z++)
        for (y = 0; y < BN; y++)
            for (x = 0; x < BN; x++, v++)
            {
                const double q[3] = {x - (BN - 1) / 2.0, y - (BN - 1) / 2.0, z - (BN - 1) / 2.0};
                const double r = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
                const int c = cap_at(q[0], q[1], q[2]);
                int k;

                p->cap[v] = (signed char)c;
                p->label[v] = (r < 22.0 || c != NONE) ? 3.0f
                              : (r < 25.0)            ? 2.0f
                              : (r < 27.0)            ? 1.0f
                                                      : 0.0f;
                p->src[v] = 100.0f * p->label[v];
                for (k = 0; k < 3; k++)
                    p->pos[(size_t)k * BV + v] = (c == NOPOS) ? (float)NAN : (float)q[k];
                p->mask[v] = c != MASKED;
                /* the atlas names what lies below the cortex only */
                if (r < 24.0)
                    p->region[v] = (unsigned char)((q[2] < -12.0) ? 2 : 1);
            }
    /* the template, on voxels of 2 mm: the same ball without any cap */
    p->td[0] = p->td[1] = p->td[2] = TN;
    memset(p->w2v, 0, sizeof(p->w2v));
    p->w2v[0] = p->w2v[5] = p->w2v[10] = 0.5;
    p->w2v[3] = p->w2v[7] = p->w2v[11] = (TN - 1) / 2.0;
    p->w2v[15] = 1.0;
    for (v = 0, z = 0; z < TN; z++)
        for (y = 0; y < TN; y++)
            for (x = 0; x < TN; x++, v++)
            {
                const double a = x - (TN - 1) / 2.0, b = y - (TN - 1) / 2.0, c = z - (TN - 1) / 2.0;
                const double r = 2.0 * sqrt(a * a + b * b + c * c);

                p->tpl[((r < 21.0) ? 1 : ((r < 24.0) ? 0 : 2)) * TV + v] = 1.0f;
            }
}

static void
free_phantom(Phantom *p)
{
    free(p->label);
    free(p->src);
    free(p->pos);
    free(p->tpl);
    free(p->mask);
    free(p->region);
    free(p->removed);
    free(p->cap);
}

/** \brief Share of the voxels of a cap whose label is 1. */
static double
gone(const Phantom *p, const float *label, int cap)
{
    double n = 0.0, m = 0.0;
    size_t v;

    for (v = 0; v < BV; v++)
        if (p->cap[v] == cap)
        {
            n += 1.0;
            m += label[v] == 1.0f;
        }
    return n > 0.0 ? m / n : -1.0;
}

static void
test_arguments(void)
{
    Phantom p;
    const int flat[3] = {1, TN, TN};
    const double none[3] = {1.0, 0.0, 1.0};
    float *empty;

    make_phantom(&p);
    MU_ASSERT("no label map is refused",
              CAT_DuraRemove(NULL, p.src, p.pos, NULL, NULL, bd, vox1, p.tpl, p.td, p.w2v, NULL,
                             NULL) == 1);
    MU_ASSERT("no positions are refused",
              CAT_DuraRemove(p.label, p.src, NULL, NULL, NULL, bd, vox1, p.tpl, p.td, p.w2v, NULL,
                             NULL) == 1);
    MU_ASSERT("a voxel size of 0 is refused",
              CAT_DuraRemove(p.label, p.src, p.pos, NULL, NULL, bd, none, p.tpl, p.td, p.w2v, NULL,
                             NULL) == 1);
    MU_ASSERT("a template of one slice is refused",
              CAT_DuraRemove(p.label, p.src, p.pos, NULL, NULL, bd, vox1, p.tpl, flat, p.w2v,
                             NULL, NULL) == 1);
    empty = (float *)calloc(BV, sizeof(float));
    MU_ASSERT("a label map without a brain is no error",
              CAT_DuraRemove(empty, p.src, p.pos, NULL, NULL, bd, vox1, p.tpl, p.td, p.w2v,
                             p.removed, NULL) == 0);
    free(empty);
    free_phantom(&p);
}

/* The strip goes, and nothing else does. */
static void
test_strip(void)
{
    Phantom p;
    CAT_DuraResult res;
    float *out;
    double wm = 0.0, tissue = 0.0;
    size_t v;
    int same = 1, marked = 1, beside = 0;

    make_phantom(&p);
    out = (float *)malloc(sizeof(float) * BV);
    memcpy(out, p.label, sizeof(float) * BV);
    MU_ASSERT("the phantom has the six caps", gone(&p, out, STRIP) == 0.0 &&
                                                  gone(&p, out, CORTEX) == 0.0 &&
                                                  gone(&p, out, SMALL) == 0.0 &&
                                                  gone(&p, out, NOPOS) == 0.0 &&
                                                  gone(&p, out, MASKED) == 0.0 &&
                                                  gone(&p, out, HIND) == 0.0);
    MU_ASSERT("runs", CAT_DuraRemove(out, p.src, p.pos, p.mask, p.region, bd, vox1, p.tpl, p.td,
                                     p.w2v, p.removed, &res) == 0);
    MU_ASSERT("the strip has become CSF", gone(&p, out, STRIP) > 0.98);
    MU_ASSERT("cortex as bright as white matter stays: there is no layer below it",
              gone(&p, out, CORTEX) == 0.0);
    MU_ASSERT("a strip of a few voxels stays", gone(&p, out, SMALL) == 0.0);
    MU_ASSERT("a strip without a position in the template stays", gone(&p, out, NOPOS) == 0.0);
    MU_ASSERT("a strip without data stays", gone(&p, out, MASKED) == 0.0);
    MU_ASSERT("a strip at the cerebellum stays", gone(&p, out, HIND) == 0.0);
    for (v = 0; v < BV; v++)
    {
        if (p.cap[v] != STRIP && out[v] != p.label[v])
        {
            const double x = (double)(v % BN) - (BN - 1) / 2.0;
            const double y = (double)((v / BN) % BN) - (BN - 1) / 2.0;
            const double z = (double)(v / ((size_t)BN * BN)) - (BN - 1) / 2.0;

            beside++;
            if (p.cap[v] != NONE || sqrt(x * x + y * y + z * z) < 24.5)
                same = 0;
        }
        if ((p.removed[v] != 0) != (out[v] != p.label[v]))
            marked = 0;
        if (p.removed[v])
        {
            wm += p.label[v] >= 2.5f;
            tissue += p.label[v] >= 1.5f;
        }
    }
    MU_ASSERT("nothing below or away from the strip has changed", same);
    MU_ASSERT("... and beside it no more than the rim of its lowest layer", beside < 10);
    MU_ASSERT("the voxels that changed are marked", marked);
    MU_ASSERT("the summary counts them",
              res.n_strips == 1 && fabs(res.wm_ml - wm / 1000.0) < 1e-9 &&
                  fabs(res.tissue_ml - tissue / 1000.0) < 1e-9 && wm > 100.0);

    memcpy(out, p.label, sizeof(float) * BV);
    MU_ASSERT("runs without a mask and a region",
              CAT_DuraRemove(out, p.src, p.pos, NULL, NULL, bd, vox1, p.tpl, p.td, p.w2v, NULL,
                             &res) == 0);
    MU_ASSERT("then the strips without data and at the cerebellum go as well",
              res.n_strips == 3 && gone(&p, out, MASKED) > 0.98 && gone(&p, out, HIND) > 0.98);
    MU_ASSERT("... and the others still stay", gone(&p, out, CORTEX) == 0.0 &&
                                                   gone(&p, out, SMALL) == 0.0 &&
                                                   gone(&p, out, NOPOS) == 0.0);

    /* a strip darker than white matter is no dura */
    memcpy(out, p.label, sizeof(float) * BV);
    for (v = 0; v < BV; v++)
        if (p.cap[v] == STRIP)
            p.src[v] = 270.0f;
    MU_ASSERT("a strip of 0.9 of the intensity of white matter stays",
              CAT_DuraRemove(out, p.src, p.pos, p.mask, p.region, bd, vox1, p.tpl, p.td, p.w2v,
                             p.removed, &res) == 0 &&
                  res.n_strips == 0 && memcmp(out, p.label, sizeof(float) * BV) == 0);
    for (v = 0, marked = 0; v < BV; v++)
        marked += p.removed[v] != 0;
    MU_ASSERT("... and nothing is marked", marked == 0);
    free(out);
    free_phantom(&p);
}

/* The field of view does not matter, not even one that ends at the brain. */
static void
test_field_of_view(void)
{
    Phantom p;
    const int lo = 13, cn = BN - 2 * 13, cd[3] = {BN - 26, BN - 26, BN - 26};
    const size_t CV = (size_t)cn * cn * cn;
    float *out, *cl, *cs, *cp;
    int x, y, z, k, same = 1, touches = 0;
    size_t v;

    make_phantom(&p);
    out = (float *)malloc(sizeof(float) * BV);
    cl = (float *)malloc(sizeof(float) * CV);
    cs = (float *)malloc(sizeof(float) * CV);
    cp = (float *)malloc(sizeof(float) * 3 * CV);
    memcpy(out, p.label, sizeof(float) * BV);
    for (v = 0, z = 0; z < cn; z++)
        for (y = 0; y < cn; y++)
            for (x = 0; x < cn; x++, v++)
            {
                const size_t w = (x + lo) + (size_t)BN * ((y + lo) + (size_t)BN * (z + lo));

                cl[v] = p.label[w];
                cs[v] = p.src[w];
                for (k = 0; k < 3; k++)
                    cp[(size_t)k * CV + v] = p.pos[(size_t)k * BV + w];
                touches += x == 0 && cl[v] >= 0.5f;
            }
    MU_ASSERT("the brain reaches the border of the small volume", touches > 0);
    MU_ASSERT("runs", CAT_DuraRemove(out, p.src, p.pos, NULL, NULL, bd, vox1, p.tpl, p.td, p.w2v,
                                     NULL, NULL) == 0);
    MU_ASSERT("runs on the small volume",
              CAT_DuraRemove(cl, cs, cp, NULL, NULL, cd, vox1, p.tpl, p.td, p.w2v, NULL, NULL) ==
                  0);
    for (v = 0, z = 0; z < cn; z++)
        for (y = 0; y < cn; y++)
            for (x = 0; x < cn; x++, v++)
                same &= cl[v] == out[(x + lo) + (size_t)BN * ((y + lo) + (size_t)BN * (z + lo))];
    MU_ASSERT("the labels are the same", same);
    MU_ASSERT("... and strips were removed", gone(&p, out, STRIP) > 0.98);
    free(out);
    free(cl);
    free(cs);
    free(cp);
    free_phantom(&p);
}

/* A ball on voxels of vox mm: white matter to 20 mm, grey matter to 23 mm, CSF
   to 25.5 mm and, up to 27 mm, dura as bright as grey matter with the label of
   CSF.  touching: at x > 10 mm the CSF is cortex, so that this touches the
   dura. */
enum { OUTSIDE, CSF, GM, WM, DURA };

static size_t
rim_phantom(double vox, float csf, int with_dura, int touching, int d[3], float **src, float **label,
            unsigned char **kind)
{
    size_t n, i;

    d[0] = d[1] = d[2] = (int)(60.0 / vox);
    n = (size_t)d[0] * d[1] * d[2];
    *src = (float *)malloc(sizeof(float) * n);
    *label = (float *)malloc(sizeof(float) * n);
    *kind = (unsigned char *)malloc(n);
    for (i = 0; i < n; i++)
    {
        const double x = ((double)(i % d[0]) - d[0] / 2) * vox;
        const double y = ((double)(i / d[0] % d[1]) - d[1] / 2) * vox;
        const double z = ((double)(i / d[0] / d[1]) - d[2] / 2) * vox;
        const double r = sqrt(x * x + y * y + z * z);
        const int k = (r < 20.0)                                     ? WM
                      : (r < 23.0 || (touching && r < 25.5 && x > 10.0)) ? GM
                      : (r < 25.5)                                   ? CSF
                      : (r < 27.0 && with_dura)                      ? DURA
                                                                     : OUTSIDE;
        const float value[5] = {0.0f, csf, 0.67f, 1.0f, 0.65f};
        const float name[5] = {0.0f, 1.0f, 2.0f, 3.0f, 1.0f};

        (*kind)[i] = (unsigned char)k;
        (*src)[i] = value[k];
        (*label)[i] = name[k];
    }
    return n;
}

/** \brief The rim goes, tissue and the CSF below it stay, on the grid it is
 *         looked for on and on a finer one. */
static void
test_rim(void)
{
    const double sizes[2] = {1.0, 0.5};
    int s;

    for (s = 0; s < 2; s++)
    {
        const double vox[3] = {sizes[s], sizes[s], sizes[s]};
        double all[5] = {0}, removed[5] = {0};
        CAT_DuraRimResult res;
        float *src, *label;
        unsigned char *kind, *rim;
        int d[3];
        const size_t n = rim_phantom(sizes[s], 0.33f, 1, 1, d, &src, &label, &kind);
        size_t i;

        rim = (unsigned char *)malloc(n);
        MU_ASSERT("runs", CAT_DuraRim(src, label, d, vox, rim, &res) == 0);
        for (i = 0; i < n; i++)
        {
            all[kind[i]]++;
            removed[kind[i]] += rim[i];
        }
        MU_ASSERT("not skipped", !res.skipped);
        MU_ASSERT("the levels are those of the tissues",
                  fabs(res.levels[0] - 0.33) < 0.1 && fabs(res.levels[1] - 0.67) < 1e-5 &&
                      fabs(res.levels[2] - 1.0) < 1e-5);
        MU_ASSERT("no tissue is removed", removed[GM] + removed[WM] == 0.0);
        MU_ASSERT("nothing outside the brain is", removed[OUTSIDE] == 0.0);
        MU_ASSERT("the CSF below stays", removed[CSF] < 0.1 * all[CSF]);
        MU_ASSERT("the dura goes", removed[DURA] > 0.8 * all[DURA]);
        MU_ASSERT("the volume is what was removed",
                  fabs(res.ml - (removed[CSF] + removed[DURA]) * pow(sizes[s], 3.0) / 1000.0) <
                      1e-9);
        free(src);
        free(label);
        free(kind);
        free(rim);
    }
}

/** \brief Without dura, or without contrast between CSF and grey matter,
 *         nothing is removed. */
static void
test_no_rim(void)
{
    const float csf[3] = {0.33f, 0.62f, 0.33f};
    int c;

    for (c = 0; c < 3; c++)
    {
        CAT_DuraRimResult res;
        float *src, *label;
        unsigned char *kind, *rim;
        int d[3], found = 0;
        const size_t n = rim_phantom(1.0, csf[c], c == 1, 0, d, &src, &label, &kind);
        size_t i;

        if (c == 2)
            memset(src, 0, sizeof(float) * n); /* no brain at all */
        rim = (unsigned char *)malloc(n);
        MU_ASSERT("runs", CAT_DuraRim(src, label, d, vox1, rim, &res) == 0);
        for (i = 0; i < n; i++)
            found |= rim[i];
        MU_ASSERT("nothing found", !found && res.ml == 0.0);
        MU_ASSERT("skipped without contrast", res.skipped == (c == 1));
        MU_ASSERT("arguments", CAT_DuraRim(NULL, label, d, vox1, rim, NULL) == 1 &&
                                   CAT_DuraRim(src, label, d, vox1, NULL, NULL) == 1);
        free(src);
        free(label);
        free(kind);
        free(rim);
    }
}

int main(void)
{
    MU_RUN_TEST(test_arguments);
    MU_RUN_TEST(test_strip);
    MU_RUN_TEST(test_field_of_view);
    MU_RUN_TEST(test_rim);
    MU_RUN_TEST(test_no_rim);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
