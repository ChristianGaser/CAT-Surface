#include "minunit.h"
#include <stdio.h>
#include "CAT_Sheetness.h"
#include "CAT_PpmSulci.h"
#include "CAT_Vol.h"
#include "CAT_Math.h"
#include "CAT_VolPbt.h"

#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef __linux__
#include <sys/resource.h>
#include <unistd.h>
#endif

#define N 24
#define IDX(x, y, z) ((x) + (y) * N + (z) * N * N)

static int dims3[3] = {N, N, N};
static double vx1[3] = {1.0, 1.0, 1.0};

/* ------------------------------------------------------------------ */
/* eigen decomposition                                                 */
/* ------------------------------------------------------------------ */

static void test_eigen_diagonal(void)
{
    /* diag(1, -5, 2): sorted by magnitude -> 1, 2, -5 */
    double a[6] = {1.0, 0.0, 0.0, -5.0, 0.0, 2.0};
    double ev[3], n[3];

    CAT_EigenSym3(a, ev, n);

    MU_ASSERT("|l1| smallest", fabs(ev[0] - 1.0) < 1e-9);
    MU_ASSERT("|l2| middle", fabs(ev[1] - 2.0) < 1e-9);
    MU_ASSERT("|l3| largest keeps its sign", fabs(ev[2] + 5.0) < 1e-9);
    MU_ASSERT("normal points along y", fabs(fabs(n[1]) - 1.0) < 1e-6);
}

static void test_eigen_general(void)
{
    /* symmetric matrix with known trace and determinant */
    double a[6] = {4.0, 1.0, 1.0, 4.0, 1.0, 4.0};
    double ev[3], n[3];
    double trace, det;

    CAT_EigenSym3(a, ev, n);

    trace = ev[0] + ev[1] + ev[2];
    det = ev[0] * ev[1] * ev[2];

    /* trace = 12, det = 4*(16-1) - 1*(4-1) + 1*(1-4) = 60 - 3 - 3 = 54 */
    MU_ASSERT("trace preserved", fabs(trace - 12.0) < 1e-6);
    MU_ASSERT("determinant preserved", fabs(det - 54.0) < 1e-5);
    MU_ASSERT("eigenvector is unit length",
              fabs(sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]) - 1.0) < 1e-6);
}

/* ------------------------------------------------------------------ */
/* the gain scales the response without breaking the zero invariant    */
/* ------------------------------------------------------------------ */

static void test_sheetness_gain(void)
{
    float *vol = (float *)malloc(sizeof(float) * N * N * N);
    float *S1 = (float *)malloc(sizeof(float) * N * N * N);
    float *S2 = (float *)malloc(sizeof(float) * N * N * N);
    CAT_SheetnessOpts opts;
    int x, y, z, i;
    int n_zero = 0, n_above_half = 0;

    MU_ASSERT("alloc", vol && S1 && S2);

    /* one dark plane at x = 8, as in the sheet-vs-blob phantom */
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            for (x = 0; x < N; x++)
                vol[IDX(x, y, z)] = 2.0f;
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            vol[IDX(8, y, z)] = 1.0f;

    CAT_SheetnessOptionsInit(&opts);
    MU_ASSERT("gain defaults to 1", opts.gain == 1.0);

    opts.polarity = -1;
    opts.sigma_min = 0.5;
    opts.sigma_max = 1.0;
    opts.n_scales = 2;

    /* a strongly attenuated response, so that doubling it stays below the
       clamp and the linearity can be checked exactly */
    opts.gain = 0.25;
    MU_ASSERT("sheetness runs",
              CAT_VolSheetness(vol, S1, NULL, NULL, dims3, vx1, &opts) == 0);
    opts.gain = 0.5;
    MU_ASSERT("sheetness runs",
              CAT_VolSheetness(vol, S2, NULL, NULL, dims3, vx1, &opts) == 0);

    for (i = 0; i < N * N * N; i++)
    {
        /* linear in the gain wherever the clamp does not bite */
        if (S2[i] < 1.0f)
            MU_ASSERT("response is linear in the gain",
                      fabs((double)S2[i] - 2.0 * (double)S1[i]) < 1e-5);
        /* and a zero response stays zero at any gain, which is what keeps
           every oriented operator identical to its isotropic counterpart
           away from thin structures */
        if (S1[i] == 0.0f)
        {
            MU_ASSERT("zero response stays zero", S2[i] == 0.0f);
            n_zero++;
        }
    }
    MU_ASSERT("the phantom has voxels with no response", n_zero > 0);

    /* the point of a gain above 1: lift a response that is too weak to
       clear the hard 0.5 threshold of the oriented median */
    opts.gain = 0.25;
    MU_ASSERT("sheetness runs",
              CAT_VolSheetness(vol, S1, NULL, NULL, dims3, vx1, &opts) == 0);
    for (i = 0; i < N * N * N; i++)
        MU_ASSERT("attenuated response cannot reach the median threshold",
                  S1[i] <= 0.5f);

    opts.gain = 4.0;
    MU_ASSERT("sheetness runs",
              CAT_VolSheetness(vol, S2, NULL, NULL, dims3, vx1, &opts) == 0);
    for (i = 0; i < N * N * N; i++)
    {
        MU_ASSERT("gain never pushes the response out of [0,1]",
                  S2[i] >= 0.0f && S2[i] <= 1.0f);
        if (S2[i] > 0.5f)
            n_above_half++;
    }
    MU_ASSERT("a gain above 1 lifts the sheet over the threshold",
              n_above_half > 0);

    free(vol);
    free(S1);
    free(S2);
}

/* ------------------------------------------------------------------ */
/* the admission cutoff drops the three neighbour classes in turn      */
/* ------------------------------------------------------------------ */

static void test_oriented_median_cutoff(void)
{
    const int nvox = N * N * N;
    float *vol = (float *)malloc(sizeof(float) * nvox);
    float *out = (float *)malloc(sizeof(float) * nvox);
    float *S = (float *)malloc(sizeof(float) * nvox);
    float *nrm = (float *)malloc(sizeof(float) * 3 * nvox);
    int x, y, z, i;

    MU_ASSERT("alloc", vol && out && S && nrm);

    /* a one-voxel-thick sheet at x = 12 with a known constant sheetness and a
       normal along x, so the admitted set follows the arithmetic exactly */
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            for (x = 0; x < N; x++)
                vol[IDX(x, y, z)] = 2.0f;
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            vol[IDX(12, y, z)] = 1.0f;

    for (i = 0; i < nvox; i++)
    {
        S[i] = 0.4f;
        nrm[3 * i + 0] = 1.0f;
        nrm[3 * i + 1] = 0.0f;
        nrm[3 * i + 2] = 0.0f;
    }

    /* s = 0.4, so the 6 face neighbours drop out from cutoff 0.4 downwards,
       the 12 edge neighbours from 0.2 and the 8 corners from 0.1333.
       A one-voxel sheet needs the edge neighbours gone, i.e. cutoff <= s/2. */

    /* above s: nothing is rejected, so this is the isotropic median */
    memcpy(out, vol, sizeof(float) * nvox);
    MU_ASSERT("oriented median runs",
              CAT_VolOrientedMedian(out, S, nrm, NULL, dims3, 0.5, 1) == 0);
    MU_ASSERT("a cutoff above the sheetness erases the sheet",
              out[IDX(12, 12, 12)] > 1.9f);

    /* between s and s/2: only the faces are gone, still not enough */
    memcpy(out, vol, sizeof(float) * nvox);
    MU_ASSERT("oriented median runs",
              CAT_VolOrientedMedian(out, S, nrm, NULL, dims3, 0.3, 1) == 0);
    MU_ASSERT("dropping the face neighbours alone does not keep the sheet",
              out[IDX(12, 12, 12)] > 1.9f);

    /* at s/2 the edge neighbours go and the 9 in-plane offsets become half
       the admitted set, which is where the sheet starts to survive */
    memcpy(out, vol, sizeof(float) * nvox);
    MU_ASSERT("oriented median runs",
              CAT_VolOrientedMedian(out, S, nrm, NULL, dims3, 0.2, 1) == 0);
    MU_ASSERT("the sheet survives from cutoff = s/2 downwards",
              out[IDX(12, 12, 12)] < 1.1f);

    /* The default is calibrated against the normalized response, where p99.9
       is 1 by construction and the p99 level of the reference scan sits at
       0.20/0.33 = 0.61.  Preservation must begin at or below that, which is
       exactly what 2 * 0.30 = 0.60 encodes. */
    for (i = 0; i < nvox; i++)
        S[i] = 0.61f;
    memcpy(out, vol, sizeof(float) * nvox);
    MU_ASSERT("oriented median runs",
              CAT_VolOrientedMedian(out, S, nrm, NULL, dims3, 0.0, 1) == 0);
    MU_ASSERT("the default cutoff keeps a sheet at the normalized p99 level",
              out[IDX(12, 12, 12)] < 1.1f);
    /* The default has to sit inside the anchored scale -- a cutoff at or above
       0.5 would demand the top 0.1% of the response before a thin sheet is
       preserved at all, which is the saturation failure the anchor removed. */
    MU_ASSERT("the default is a fraction of the anchor",
              CAT_ORIENTED_MEDIAN_CUTOFF > 0.0 &&
              CAT_ORIENTED_MEDIAN_CUTOFF < 0.5);

    /* and it must still leave a clearly sub-threshold response isotropic:
       preservation begins at 2 * cutoff, so anything below that is untouched */
    for (i = 0; i < nvox; i++)
        S[i] = (float)(CAT_ORIENTED_MEDIAN_CUTOFF * 0.9);
    memcpy(out, vol, sizeof(float) * nvox);
    MU_ASSERT("oriented median runs",
              CAT_VolOrientedMedian(out, S, nrm, NULL, dims3, 0.0, 1) == 0);
    MU_ASSERT("a response below the cutoff is not protected by the default",
              out[IDX(12, 12, 12)] > 1.9f);

    /* and the zero-sheetness invariant survives every cutoff */
    for (i = 0; i < nvox; i++)
        S[i] = 0.0f;
    {
        float *iso = (float *)malloc(sizeof(float) * nvox);
        MU_ASSERT("alloc", iso != NULL);
        /* the reference is the same routine with no field at all, so that the
           comparison isolates the cutoff and not the boundary handling */
        memcpy(iso, vol, sizeof(float) * nvox);
        MU_ASSERT("oriented median runs",
                  CAT_VolOrientedMedian(iso, NULL, NULL, NULL, dims3, 0.0, 1) == 0);
        for (i = 0; i < 4; i++)
        {
            const double cut[4] = {0.5, 0.25, 0.1, 0.01};
            memcpy(out, vol, sizeof(float) * nvox);
            MU_ASSERT("oriented median runs",
                      CAT_VolOrientedMedian(out, S, nrm, NULL, dims3, cut[i], 1) == 0);
            MU_ASSERT("zero sheetness is the isotropic median at any cutoff",
                      memcmp(out, iso, sizeof(float) * nvox) == 0);
        }
        free(iso);
    }

    free(vol);
    free(out);
    free(S);
    free(nrm);
}

/* ------------------------------------------------------------------ */
/* the repair ramp reaches full strength at twice the threshold        */
static void test_sheetness_sheet_vs_blob(void)
{
    float *vol = (float *)malloc(sizeof(float) * N * N * N);
    float *S = (float *)malloc(sizeof(float) * N * N * N);
    float *nrm = (float *)malloc(sizeof(float) * 3 * N * N * N);
    CAT_SheetnessOpts opts;
    int x, y, z;
    double s_sheet, s_blob, nx_abs;

    MU_ASSERT("alloc", vol && S && nrm);

    /* bright background, one dark plane at x = 8, one dark blob at (16,16,16) */
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            for (x = 0; x < N; x++)
                vol[IDX(x, y, z)] = 2.0f;

    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            vol[IDX(8, y, z)] = 1.0f;

    for (z = 15; z <= 17; z++)
        for (y = 15; y <= 17; y++)
            for (x = 15; x <= 17; x++)
                vol[IDX(x, y, z)] = 1.0f;

    CAT_SheetnessOptionsInit(&opts);
    opts.polarity = -1; /* dark sheets */
    opts.sigma_min = 0.5;
    opts.sigma_max = 1.0;
    opts.n_scales = 2;

    MU_ASSERT("sheetness runs",
              CAT_VolSheetness(vol, S, nrm, NULL, dims3, vx1, &opts) == 0);

    s_sheet = S[IDX(8, 12, 12)];
    s_blob = S[IDX(16, 16, 16)];

    MU_ASSERT("thin dark sheet responds", s_sheet > 0.5);
    MU_ASSERT("dark blob is rejected", s_blob < 0.2);
    MU_ASSERT("sheet outranks blob", s_sheet > 3.0 * s_blob + 0.2);

    /* the sheet normal must point across the plane, i.e. along x */
    nx_abs = fabs((double)nrm[3 * IDX(8, 12, 12) + 0]);
    MU_ASSERT("normal is across the sheet", nx_abs > 0.95);

    /* the same structure is invisible to the opposite polarity */
    opts.polarity = 1;
    MU_ASSERT("sheetness runs",
              CAT_VolSheetness(vol, S, nrm, NULL, dims3, vx1, &opts) == 0);
    MU_ASSERT("bright-sheet filter ignores a dark sheet", S[IDX(8, 12, 12)] < 0.05);

    free(vol);
    free(S);
    free(nrm);
}

/* ------------------------------------------------------------------ */
/* the oriented median keeps what the isotropic one destroys           */
/* ------------------------------------------------------------------ */

static void test_oriented_median_preserves_sheet(void)
{
    const int nvox = N * N * N;
    float *iso = (float *)malloc(sizeof(float) * nvox);
    float *ori = (float *)malloc(sizeof(float) * nvox);
    float *flat = (float *)malloc(sizeof(float) * nvox);
    float *S = (float *)malloc(sizeof(float) * nvox);
    float *nrm = (float *)malloc(sizeof(float) * 3 * nvox);
    int x, y, z, i;

    MU_ASSERT("alloc", iso && ori && flat && S && nrm);

    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            for (x = 0; x < N; x++)
                iso[IDX(x, y, z)] = 2.0f;
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            iso[IDX(12, y, z)] = 1.0f;

    memcpy(ori, iso, sizeof(float) * nvox);
    memcpy(flat, iso, sizeof(float) * nvox);

    /* an ideal sheet: sheetness 1 with a normal along x */
    for (i = 0; i < nvox; i++)
    {
        S[i] = 1.0f;
        nrm[3 * i + 0] = 1.0f;
        nrm[3 * i + 1] = 0.0f;
        nrm[3 * i + 2] = 0.0f;
    }

    /* isotropic: nine dark values among twenty-seven, the median is bright */
    MU_ASSERT("isotropic runs",
              CAT_VolOrientedMedian(iso, NULL, NULL, NULL, dims3, 0.0, 1) == 0);
    MU_ASSERT("isotropic median erases the sheet", iso[IDX(12, 12, 12)] > 1.9f);

    /* oriented: neighbours across the sheet are excluded, the median stays dark */
    MU_ASSERT("oriented runs",
              CAT_VolOrientedMedian(ori, S, nrm, NULL, dims3, 0.0, 1) == 0);
    MU_ASSERT("oriented median keeps the sheet", ori[IDX(12, 12, 12)] < 1.1f);

    /* zero sheetness must reproduce the isotropic result exactly */
    for (i = 0; i < nvox; i++)
        S[i] = 0.0f;
    MU_ASSERT("oriented runs",
              CAT_VolOrientedMedian(flat, S, nrm, NULL, dims3, 0.0, 1) == 0);
    for (i = 0; i < nvox; i++)
        MU_ASSERT("zero sheetness is exactly the isotropic filter",
                  flat[i] == iso[i]);

    free(iso);
    free(ori);
    free(flat);
    free(S);
    free(nrm);
}

static void test_open_ppm_sulci(void)
{
    const int nvox = N * N * N;
    float *ppm = (float *)malloc(sizeof(float) * nvox);
    float *before = (float *)malloc(sizeof(float) * nvox);
    CAT_PpmSulciOpts opts;
    int x, y, z;

    MU_ASSERT("alloc", ppm && before);

    /* Two structures, both one voxel thick, both above the isovalue.
     *
     *   x = 8   a buried sulcus: a valley floor at 0.60 between banks at 0.95.
     *           Crossing a sulcus the PPM dips, and here the dip stops short of
     *           0.5, so marching cubes would bridge the two banks.
     *   x = 16  a gyral blade: a ridge at 0.95 between flanks at 0.60.  The
     *           same amplitudes, the opposite sign of curvature -- if the
     *           correction keyed on "thin sheet" alone it would cut this open. */
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            for (x = 0; x < N; x++)
                ppm[IDX(x, y, z)] = 0.95f;

    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
        {
            ppm[IDX(8, y, z)] = 0.60f;   /* valley floor */

            ppm[IDX(15, y, z)] = 0.60f;  /* ridge flank  */
            ppm[IDX(16, y, z)] = 0.95f;  /* ridge crest  */
            ppm[IDX(17, y, z)] = 0.60f;  /* ridge flank  */
        }

    memcpy(before, ppm, sizeof(float) * nvox);

    CAT_PpmSulciOptionsInit(&opts);
    opts.sigma_min = 0.5;
    opts.sigma_max = 1.0;
    opts.n_scales = 2;
    /* the shipped default is 0, i.e. the correction is off until it is asked
       for, so the test has to enable it explicitly */
    opts.strength = 1.0;

    MU_ASSERT("open runs",
              CAT_VolOpenPpmSulci(ppm, NULL, NULL, dims3, vx1, 0.5, &opts) == 0);

    MU_ASSERT("buried sulcus is pushed below the isovalue",
              ppm[IDX(8, 12, 12)] < 0.5f);
    MU_ASSERT("the gyral crest is left alone",
              ppm[IDX(16, 12, 12)] == before[IDX(16, 12, 12)]);
    MU_ASSERT("solid values well above the isovalue are left alone",
              ppm[IDX(4, 12, 12)] == before[IDX(4, 12, 12)]);

    /* strictly one-sided: nothing may ever be raised */
    {
        int i, raised = 0;
        for (i = 0; i < nvox; i++)
            if (ppm[i] > before[i])
                raised++;
        MU_ASSERT("no value is ever raised", raised == 0);
    }

    /* strength 0 must reproduce the input exactly */
    memcpy(ppm, before, sizeof(float) * nvox);
    opts.strength = 0.0;
    MU_ASSERT("open runs",
              CAT_VolOpenPpmSulci(ppm, NULL, NULL, dims3, vx1, 0.5, &opts) == 0);
    {
        int i, changed = 0;
        for (i = 0; i < nvox; i++)
            if (ppm[i] != before[i])
                changed++;
        MU_ASSERT("strength 0 is an exact no-op", changed == 0);
    }

    free(ppm);
    free(before);
}

/* ------------------------------------------------------------------ */
/* the sulcus guard: protect a nearby sulcus, but only where there is  */
/* one -- a guard that vetoes every blade is no better than disabling  */
/* the strengthening altogether                                        */
static void test_sheetness_normalize(void)
{
    const int nvox = N * N * N;
    float *vol = (float *)malloc(sizeof(float) * nvox);
    float *raw = (float *)malloc(sizeof(float) * nvox);
    float *norm = (float *)malloc(sizeof(float) * nvox);
    float *scaled = (float *)malloc(sizeof(float) * nvox);
    CAT_SheetnessOpts opts;
    double pct[2] = {50.0, 99.9}, val[2];
    int x, y, z, i, order_kept = 1, zeros_kept = 1;

    MU_ASSERT("alloc", vol && raw && norm && scaled);

    /* a sheet plus a much stronger step, so the automatic noise scale is set
       by the step and the sheet response lands well below 1 */
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            for (x = 0; x < N; x++)
                vol[IDX(x, y, z)] = (x < 4) ? 0.0f : 2.0f;
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            vol[IDX(14, y, z)] = 1.7f;

    CAT_SheetnessOptionsInit(&opts);
    opts.polarity = -1;
    opts.sigma_min = 0.5;
    opts.sigma_max = 1.0;
    opts.n_scales = 2;

    opts.normalize = 0.0;
    MU_ASSERT("raw runs",
              CAT_VolSheetness(vol, raw, NULL, NULL, dims3, vx1, &opts) == 0);

    opts.normalize = 1.0;
    MU_ASSERT("normalized runs",
              CAT_VolSheetness(vol, norm, NULL, NULL, dims3, vx1, &opts) == 0);

    memcpy(scaled, norm, sizeof(float) * nvox);
    get_prctile(scaled, nvox, val, pct, 1, DT_FLOAT32);
    MU_ASSERT("p99.9 is moved onto the anchor", fabs(val[1] - 1.0) < 0.02);

    /* the scaling must be a single positive factor: same zero set, same order */
    for (i = 0; i < nvox; i++)
    {
        if ((raw[i] == 0.0f) != (norm[i] == 0.0f))
            zeros_kept = 0;
        if (i > 0 && raw[i] > raw[i - 1] && norm[i] < norm[i - 1])
            order_kept = 0;
    }
    MU_ASSERT("the zero set is unchanged", zeros_kept);
    MU_ASSERT("the ranking is unchanged", order_kept);

    /* a second dataset differing only by a global intensity factor has to give
       the same normalized response -- that is the whole point of the anchor */
    for (i = 0; i < nvox; i++)
        vol[i] *= 7.0f;
    MU_ASSERT("normalized runs",
              CAT_VolSheetness(vol, scaled, NULL, NULL, dims3, vx1, &opts) == 0);
    {
        double maxdiff = 0.0;
        for (i = 0; i < nvox; i++)
            if (fabs((double)scaled[i] - (double)norm[i]) > maxdiff)
                maxdiff = fabs((double)scaled[i] - (double)norm[i]);
        MU_ASSERT("a rescaled image gives the same normalized response",
                  maxdiff < 1e-3);
    }

    free(vol);
    free(raw);
    free(norm);
    free(scaled);
}

/* ------------------------------------------------------------------ */
/* the skeleton collapses a wide response onto its ridge               */
/* ------------------------------------------------------------------ */

static void test_sheetness_skeleton(void)
{
    const int nvox = N * N * N;
    float *vol = (float *)malloc(sizeof(float) * nvox);
    float *wide = (float *)malloc(sizeof(float) * nvox);
    float *thin = (float *)malloc(sizeof(float) * nvox);
    CAT_SheetnessOpts opts;
    int x, y, z, i, n_wide = 0, n_thin = 0, subset = 1;

    MU_ASSERT("alloc", vol && wide && thin);

    /* one dark sheet, and a scale large enough that the response spreads to
       either side of it -- the situation a big sigma_max creates */
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            for (x = 0; x < N; x++)
                vol[IDX(x, y, z)] = 2.0f;
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            vol[IDX(12, y, z)] = 1.0f;

    CAT_SheetnessOptionsInit(&opts);
    opts.polarity = -1;
    opts.sigma_min = 1.0;
    opts.sigma_max = 2.0;
    opts.n_scales = 2;
    opts.normalize = 0.0;   /* compare raw values, not two different anchors */

    opts.skeletonize = 0;
    MU_ASSERT("wide runs",
              CAT_VolSheetness(vol, wide, NULL, NULL, dims3, vx1, &opts) == 0);
    opts.skeletonize = 1;
    MU_ASSERT("skeleton runs",
              CAT_VolSheetness(vol, thin, NULL, NULL, dims3, vx1, &opts) == 0);

    /* the ridge keeps its value exactly: thinning must not rescale anything */
    MU_ASSERT("the value on the ridge is untouched",
              thin[IDX(12, 12, 12)] == wide[IDX(12, 12, 12)]);

    /* across the sheet only the ridge survives */
    MU_ASSERT("the shoulders responded before thinning",
              wide[IDX(11, 12, 12)] > 0.0f && wide[IDX(13, 12, 12)] > 0.0f);
    MU_ASSERT("and are gone after it",
              thin[IDX(11, 12, 12)] == 0.0f && thin[IDX(13, 12, 12)] == 0.0f);

    /* globally it can only remove, never add or raise */
    for (i = 0; i < nvox; i++)
    {
        if (wide[i] > 0.0f)
            n_wide++;
        if (thin[i] > 0.0f)
            n_thin++;
        if (thin[i] != 0.0f && thin[i] != wide[i])
            subset = 0;
    }
    MU_ASSERT("the skeleton is a subset of the response", subset);
    MU_ASSERT("and a strictly smaller one", n_thin < n_wide);
    MU_ASSERT("without emptying it", n_thin > 0);

    free(vol);
    free(wide);
    free(thin);
}

/* ------------------------------------------------------------------ */
/* the sulcal barrier: bound the CSF distance by the collision midline */
/* ------------------------------------------------------------------ */

static void build_bank_phantom(float *lab, int gap_is_csf)
{
    int x, y, z;

    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            for (x = 0; x < N; x++)
            {
                const int i = IDX(x, y, z);
                /* two WM cores with a grey shell, facing each other */
                if (x >= 4 && x < 8)
                    lab[i] = 3.0f;          /* WM bank A */
                else if (x >= 16 && x < 20)
                    lab[i] = 3.0f;          /* WM bank B */
                else if (x >= 8 && x < 16)
                    lab[i] = 2.0f;          /* GM: both banks and the gap */
                else
                    lab[i] = 1.0f;          /* CSF outside */
            }

    /* the sulcus itself: present in one phantom, lost in the other */
    if (gap_is_csf)
        for (z = 0; z < N; z++)
            for (y = 0; y < N; y++)
                for (x = 11; x < 13; x++)
                    lab[IDX(x, y, z)] = 1.0f;
}

static void test_sulcal_barrier(void)
{
    const int nvox = N * N * N;
    float *lab = (float *)malloc(sizeof(float) * nvox);
    float *dwm = (float *)malloc(sizeof(float) * nvox);
    float *medial = (float *)malloc(sizeof(float) * nvox);
    unsigned char *band = (unsigned char *)malloc(nvox);
    long n_ok, n_fused;
    int i;

    MU_ASSERT("alloc", lab && dwm && medial && band);

    /* A properly segmented sulcus splits the band in two, so no front ever
       meets another and there is nothing to find -- which is exactly why the
       barrier is free to be left on. */
    build_bank_phantom(lab, 1);
    for (i = 0; i < nvox; i++)
        dwm[i] = (lab[i] > GWM) ? 1.0f : 0.0f;
    euclidean_distance(dwm, NULL, dims3, NULL, 0);
    for (i = 0; i < nvox; i++)
        band[i] = (lab[i] > CGM && lab[i] < GWM) ? 1 : 0;
    n_ok = CAT_VolSulcalMedialSet(dwm, band, medial, dims3, 0.0, 1.0);

    /* Fuse the banks and the collision appears, with no intensity involved. */
    build_bank_phantom(lab, 0);
    for (i = 0; i < nvox; i++)
        dwm[i] = (lab[i] > GWM) ? 1.0f : 0.0f;
    euclidean_distance(dwm, NULL, dims3, NULL, 0);
    for (i = 0; i < nvox; i++)
        band[i] = (lab[i] > CGM && lab[i] < GWM) ? 1 : 0;
    n_fused = CAT_VolSulcalMedialSet(dwm, band, medial, dims3, 0.0, 1.0);

    MU_ASSERT("a fused sulcus produces a collision", n_fused > 0);
    MU_ASSERT("a segmented one produces far fewer", n_ok < n_fused / 4);

    /* and the collision sits on the midline, not against either bank */
    MU_ASSERT("the medial set is at the midline",
              medial[IDX(12, 12, 12)] > 0.0f);
    MU_ASSERT("and not at the WM boundary",
              medial[IDX(9, 12, 12)] == 0.0f &&
              medial[IDX(15, 12, 12)] == 0.0f);

    /* it must never appear outside the band it was given */
    for (i = 0; i < nvox; i++)
        if (medial[i] > 0.0f && !band[i])
        {
            MU_ASSERT("the medial set stays inside the mask", 0);
            break;
        }

    free(lab);
    free(dwm);
    free(medial);
    free(band);
}

/* Two fused banks of 3 voxels each between WM cores, reachable by CSF from
   the sides -- the layout the Python smoke test uses for the barrier. */
#define MB 48
#define IDXB(x, y, z) ((x) + (y) * MB + (z) * MB * MB)

static void build_fused_banks(float *lab)
{
    const int mid = MB / 2, bank = 3;
    const int a0 = mid - 2 * bank, b1 = mid + 2 * bank;
    int x, y, z;

    for (z = 0; z < MB; z++)
        for (y = 0; y < MB; y++)
            for (x = 0; x < MB; x++)
            {
                float v = 1.0f;
                if (y >= 6 && y < MB - 6 && z >= 6 && z < MB - 6)
                {
                    if (x >= a0 && x < b1)
                        v = 2.0f;
                    else if ((x >= a0 - 8 && x < a0) || (x >= b1 && x < b1 + 8))
                        v = 3.0f;
                }
                lab[IDXB(x, y, z)] = v;
            }
}

/* The reference the gate is derived from can be computed up front and handed
   back, so that both hemispheres are gated alike.  It has to be the very
   value a full run derives, or sharing it would change the result. */
static void test_barrier_reference(void)
{
    const int nvox = MB * MB * MB;
    int dims[3] = {MB, MB, MB};
    double vx[3] = {0.5, 0.5, 0.5};
    double vx1mm[3] = {1.0, 1.0, 1.0};
    float *lab = (float *)malloc(sizeof(float) * nvox);
    float *gmt_a = (float *)malloc(sizeof(float) * nvox);
    float *gmt_b = (float *)malloc(sizeof(float) * nvox);
    float *ppm = (float *)malloc(sizeof(float) * nvox);
    double ref, ref1mm, maxdiff = 0.0, sum_a = 0.0, sum_b = 0.0;
    CAT_PbtOptions opts;
    int i;

    MU_ASSERT("alloc", lab && gmt_a && gmt_b && ppm);

    build_fused_banks(lab);
    CAT_PbtOptionsInit(&opts);
    opts.sulcal_barrier = 1;

    ref = CAT_VolPbtBarrierReference(lab, dims, vx, &opts);
    MU_ASSERT("the reference is a thickness", ref > 0.5 && ref < 10.0);

    /* distances are measured in voxels, so without the (mm-scaled) sheetness
       the reference is exactly proportional to the voxel size */
    opts.oriented_filter = 0;
    ref = CAT_VolPbtBarrierReference(lab, dims, vx, &opts);
    ref1mm = CAT_VolPbtBarrierReference(lab, dims, vx1mm, &opts);
    MU_ASSERT("the reference is in mm", fabs(ref1mm - 2.0 * ref) < 1e-9);
    opts.oriented_filter = 1;

    /* handing the reference back reproduces the run that derived it */
    ref = CAT_VolPbtBarrierReference(lab, dims, vx, &opts);
    MU_ASSERT("derived run",
              CAT_VolComputePbt(lab, gmt_a, ppm, NULL, NULL, dims, vx, &opts) == 0);
    opts.barrier_gmtref = ref;
    MU_ASSERT("run with the given reference",
              CAT_VolComputePbt(lab, gmt_b, ppm, NULL, NULL, dims, vx, &opts) == 0);
    for (i = 0; i < nvox; i++)
        maxdiff = fmax(maxdiff, fabs((double)gmt_a[i] - (double)gmt_b[i]));
    MU_ASSERT("a given reference equals the derived one", maxdiff < 1e-5);

    /* and it is what the gate follows: a smaller reference corrects more */
    opts.barrier_gmtref = 0.5 * ref;
    MU_ASSERT("run with a smaller reference",
              CAT_VolComputePbt(lab, gmt_b, ppm, NULL, NULL, dims, vx, &opts) == 0);
    for (i = 0; i < nvox; i++)
    {
        sum_a += gmt_a[i];
        sum_b += gmt_b[i];
    }
    MU_ASSERT("a tighter gate corrects more", sum_b < sum_a);

    MU_ASSERT("invalid input is rejected",
              CAT_VolPbtBarrierReference(NULL, dims, vx, &opts) < 0.0);

    free(lab);
    free(gmt_a);
    free(gmt_b);
    free(ppm);
}

/* ------------------------------------------------------------------ */
/* the signed response tells a valley from a ridge                     */
/* ------------------------------------------------------------------ */

static void test_sheetness_signed(void)
{
    const int nvox = N * N * N;
    float *vol = (float *)malloc(sizeof(float) * nvox);
    float *mag = (float *)malloc(sizeof(float) * nvox);
    float *sgn = (float *)malloc(sizeof(float) * nvox);
    CAT_SheetnessOpts opts;
    int x, y, z, i;

    MU_ASSERT("alloc", vol && mag && sgn);

    /* a valley and a ridge of the same depth, as a PPM would carry a sulcus
       and a gyral blade */
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
            for (x = 0; x < N; x++)
                vol[IDX(x, y, z)] = 0.5f;
    for (z = 0; z < N; z++)
        for (y = 0; y < N; y++)
        {
            vol[IDX(8, y, z)] = 0.1f;   /* valley: a sulcus */
            vol[IDX(16, y, z)] = 0.9f;  /* ridge:  a blade  */
        }

    CAT_SheetnessOptionsInit(&opts);
    opts.polarity = 0;
    opts.sigma_min = 0.5;
    opts.sigma_max = 1.0;
    opts.n_scales = 2;
    opts.normalize = 0.0;

    opts.signed_response = 0;
    MU_ASSERT("magnitude runs",
              CAT_VolSheetness(vol, mag, NULL, NULL, dims3, vx1, &opts) == 0);
    opts.signed_response = 1;
    MU_ASSERT("signed runs",
              CAT_VolSheetness(vol, sgn, NULL, NULL, dims3, vx1, &opts) == 0);

    /* Without the sign the two are indistinguishable, which is precisely why a
       single global isovalue shift cannot open one while strengthening the
       other -- it has no way to tell them apart. */
    MU_ASSERT("unsigned: a valley is positive", mag[IDX(8, 12, 12)] > 0.1f);
    MU_ASSERT("unsigned: a ridge is positive too", mag[IDX(16, 12, 12)] > 0.1f);

    MU_ASSERT("signed: a valley is negative", sgn[IDX(8, 12, 12)] < -0.1f);
    MU_ASSERT("signed: a ridge is positive", sgn[IDX(16, 12, 12)] > 0.1f);
    /* the sign is applied last, so the magnitudes have to agree exactly */
    for (i = 0; i < nvox; i++)
        if (fabs(fabs((double)sgn[i]) - (double)mag[i]) > 1e-6)
        {
            MU_ASSERT("|signed| equals the unsigned response", 0);
            break;
        }

    /* The flanks of a valley curve upward, so they read as ridges and carry the
       *opposite* sign.  Used as an offset that would push the surface the wrong
       way immediately beside every structure, which is why the map has to be
       skeletonized before it is added to anything. */
    MU_ASSERT("the flanks of a valley carry the opposite sign",
              sgn[IDX(7, 12, 12)] > 0.1f && sgn[IDX(9, 12, 12)] > 0.1f);
    MU_ASSERT("and the flanks of a ridge likewise",
              sgn[IDX(15, 12, 12)] < -0.1f && sgn[IDX(17, 12, 12)] < -0.1f);

    /* thinning removes them and leaves the structure itself untouched */
    opts.skeletonize = 1;
    MU_ASSERT("skeletonized signed runs",
              CAT_VolSheetness(vol, sgn, NULL, NULL, dims3, vx1, &opts) == 0);
    MU_ASSERT("the valley keeps its sign and value",
              sgn[IDX(8, 12, 12)] < -0.1f);
    MU_ASSERT("the ridge keeps its sign and value",
              sgn[IDX(16, 12, 12)] > 0.1f);
    MU_ASSERT("the sign-flipped flanks are gone",
              sgn[IDX(7, 12, 12)] == 0.0f && sgn[IDX(9, 12, 12)] == 0.0f &&
              sgn[IDX(15, 12, 12)] == 0.0f && sgn[IDX(17, 12, 12)] == 0.0f);
    opts.skeletonize = 0;

    free(vol);
    free(mag);
    free(sgn);
}

/* ------------------------------------------------------------------ */
/* selection-based median and percentile                              */
/* ------------------------------------------------------------------ */

/* The medians and percentiles select order statistics instead of sorting.
 * An order statistic is a value, so the result must equal a sort-based
 * reference exactly -- including ties, even counts and the zero exclusion. */

static unsigned int lcg_state = 12345u;
static double lcg_uniform(void)
{
    lcg_state = lcg_state * 1664525u + 1013904223u;
    return (double)(lcg_state >> 8) / 16777216.0;
}

static int ref_cmp_double(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x < y) ? -1 : ((x > y) ? 1 : 0);
}

static int ref_cmp_float(const void *a, const void *b)
{
    const float x = *(const float *)a, y = *(const float *)b;
    return (x < y) ? -1 : ((x > y) ? 1 : 0);
}

static void test_median_selection(void)
{
    double arr[200], ref[200];
    int n, trial, ez, bad = 0;

    for (n = 1; n <= 200; n++)
        for (trial = 0; trial < 20; trial++)
            for (ez = 0; ez <= 1; ez++)
            {
                int i, m = 0;
                double want, got;

                /* few distinct values, so ties are the rule */
                for (i = 0; i < n; i++)
                    arr[i] = (double)(int)(lcg_uniform() * 5.0) * 0.5;
                arr[0] = 1.5; /* at least one non-zero value */
                for (i = 0; i < n; i++)
                    if (!ez || arr[i] != 0.0)
                        ref[m++] = arr[i];
                qsort(ref, (size_t)m, sizeof(double), ref_cmp_double);
                want = (m % 2) ? ref[m / 2] : (ref[m / 2 - 1] + ref[m / 2]) / 2.0;
                got = get_median_double(arr, n, ez);
                if (got != want)
                    bad++;
            }
    MU_ASSERT("get_median_double equals the sorted middle element(s)", bad == 0);
}

static void test_prctile_selection(void)
{
    static const int sizes[] = {1, 2, 7, 64, 1000, 5001};
    static const double pcts[][2] = {{0.0, 100.0}, {50.0, 99.9}, {99.0, 0.1},
                                     {30.0, 30.0}, {10.0, 90.0}};
    int si, pi, ez, trial, bad = 0;

    for (si = 0; si < (int)(sizeof(sizes) / sizeof(sizes[0])); si++)
        for (trial = 0; trial < 5; trial++)
            for (ez = 0; ez <= 1; ez++)
                for (pi = 0; pi < (int)(sizeof(pcts) / sizeof(pcts[0])); pi++)
                {
                    const int n = sizes[si];
                    double *data = (double *)malloc(sizeof(double) * n);
                    double *ref = (double *)malloc(sizeof(double) * n);
                    double pct[2] = {pcts[pi][0], pcts[pi][1]}, got[2];
                    int i, m = 0, lo, hi;

                    for (i = 0; i < n; i++)
                        data[i] = (trial & 1) ? (double)(int)(lcg_uniform() * 4.0)
                                              : lcg_uniform() - 0.3;
                    data[0] = 2.0;
                    for (i = 0; i < n; i++)
                        if (!ez || data[i] != 0.0)
                            ref[m++] = data[i];
                    qsort(ref, (size_t)m, sizeof(double), ref_cmp_double);
                    lo = (int)round((m - 1) * pct[0] / 100.0);
                    hi = (int)round((m - 1) * pct[1] / 100.0);

                    get_prctile_double(data, n, got, pct, ez);
                    if (got[0] != ref[lo] || got[1] != ref[hi])
                        bad++;
                    free(data);
                    free(ref);
                }
    MU_ASSERT("get_prctile_double equals indexing a sorted copy", bad == 0);
}

/* The oriented median as it was before selection, the plateau shortcut and
   the threads: serial, qsort per voxel.  Kept as the reference. */
static void ref_oriented_median(float *vol, const float *sheetness, const float *normal,
                                const unsigned char *mask, int dims[3], double cutoff,
                                int iters)
{
    const int nx = dims[0], ny = dims[1], nz = dims[2], xy = nx * ny;
    float *in = (float *)malloc(sizeof(float) * nx * ny * nz);
    int it, x, y, z, i, j, k;

    for (it = 0; it < iters; it++)
    {
        memcpy(in, vol, sizeof(float) * nx * ny * nz);
        for (z = 1; z < nz - 1; z++)
            for (y = 1; y < ny - 1; y++)
                for (x = 1; x < nx - 1; x++)
                {
                    const int idx = x + y * nx + z * xy;
                    float buf[27];
                    int n = 0;
                    double s = 0.0, nvec[3] = {0.0, 0.0, 0.0};

                    if (mask && !mask[idx])
                        continue;
                    if (sheetness && normal)
                    {
                        s = (double)sheetness[idx];
                        nvec[0] = (double)normal[3 * idx + 0];
                        nvec[1] = (double)normal[3 * idx + 1];
                        nvec[2] = (double)normal[3 * idx + 2];
                        if (s < 0.0)
                            s = 0.0;
                        if (s > 1.0)
                            s = 1.0;
                        if (nvec[0] == 0.0 && nvec[1] == 0.0 && nvec[2] == 0.0)
                            s = 0.0;
                    }
                    for (k = -1; k <= 1; k++)
                        for (j = -1; j <= 1; j++)
                            for (i = -1; i <= 1; i++)
                            {
                                double d2, cosine;
                                if (i == 0 && j == 0 && k == 0)
                                {
                                    buf[n++] = in[idx];
                                    continue;
                                }
                                d2 = (double)(i * i + j * j + k * k);
                                cosine = ((double)i * nvec[0] + (double)j * nvec[1] +
                                          (double)k * nvec[2]);
                                cosine = cosine * cosine / d2;
                                if (s * cosine < cutoff)
                                    buf[n++] = in[idx + i + j * nx + k * xy];
                            }
                    qsort(buf, (size_t)n, sizeof(float), ref_cmp_float);
                    vol[idx] = (n & 1) ? buf[n / 2] : 0.5f * (buf[n / 2 - 1] + buf[n / 2]);
                }
    }
    free(in);
}

static void test_oriented_median_matches_reference(void)
{
    const int nvox = N * N * N;
    float *vol = (float *)malloc(sizeof(float) * nvox);
    float *ref = (float *)malloc(sizeof(float) * nvox);
    float *sheet = (float *)malloc(sizeof(float) * nvox);
    float *nrm = (float *)malloc(sizeof(float) * 3 * nvox);
    unsigned char *mask = (unsigned char *)malloc(nvox);
    int i, use_mask, bad = 0;

    for (i = 0; i < nvox; i++)
    {
        const int x = i % N;
        double nx, ny, nz, len;

        /* plateaus of a label map on one half, a continuous field on the
           other, so both the shortcut and the full median are exercised */
        vol[i] = (x < N / 2) ? (float)(int)(lcg_uniform() * 1.2 + (x / 6))
                             : (float)lcg_uniform();
        sheet[i] = (float)(lcg_uniform() * 1.4 - 0.2); /* also outside [0,1] */
        nx = lcg_uniform() - 0.5;
        ny = lcg_uniform() - 0.5;
        nz = lcg_uniform() - 0.5;
        len = sqrt(nx * nx + ny * ny + nz * nz);
        if (lcg_uniform() < 0.1)
            len = 0.0; /* no usable normal */
        nrm[3 * i + 0] = (len > 0.0) ? (float)(nx / len) : 0.0f;
        nrm[3 * i + 1] = (len > 0.0) ? (float)(ny / len) : 0.0f;
        nrm[3 * i + 2] = (len > 0.0) ? (float)(nz / len) : 0.0f;
        mask[i] = (lcg_uniform() < 0.8);
    }

    for (use_mask = 0; use_mask <= 1; use_mask++)
    {
        float *work = (float *)malloc(sizeof(float) * nvox);
        memcpy(work, vol, sizeof(float) * nvox);
        memcpy(ref, vol, sizeof(float) * nvox);
        CAT_VolOrientedMedian(work, sheet, nrm, use_mask ? mask : NULL, dims3, 0.1, 2);
        ref_oriented_median(ref, sheet, nrm, use_mask ? mask : NULL, dims3, 0.1, 2);
        for (i = 0; i < nvox; i++)
            if (work[i] != ref[i])
                bad++;

        /* the isotropic degenerate case as well */
        memcpy(work, vol, sizeof(float) * nvox);
        memcpy(ref, vol, sizeof(float) * nvox);
        CAT_VolOrientedMedian(work, NULL, NULL, use_mask ? mask : NULL, dims3, 0.1, 1);
        ref_oriented_median(ref, NULL, NULL, use_mask ? mask : NULL, dims3, 0.1, 1);
        for (i = 0; i < nvox; i++)
            if (work[i] != ref[i])
                bad++;
        free(work);
    }
    MU_ASSERT("threaded oriented median equals the serial sort-based one", bad == 0);

    free(vol);
    free(ref);
    free(sheet);
    free(nrm);
    free(mask);
}

/** \brief Without memory for the normals everything else is released.
 *
 * The address space is limited, so that the working copy and the signs of
 * 400^3 voxels fit and the normals do not, until the limit is lifted again.
 * Linux only, and not under a sanitizer, which reserves terabytes. */
static void
test_sheetness_out_of_memory(void)
{
#ifdef __linux__
    const size_t n = (size_t)400 * 400 * 400;
    int dims[3] = {400, 400, 400}, k, rc = 0;
    double vx[3] = {1.0, 1.0, 1.0};
    float none = 0.0f; /* nothing is read or written before the memory is there */
    CAT_SheetnessOpts opts;
    struct rlimit old, lim;
    unsigned long pages = 0;
    FILE *fp = fopen("/proc/self/statm", "r");
    void *p;

    if (fp)
    {
        if (fscanf(fp, "%lu", &pages) != 1)
            pages = 0;
        fclose(fp);
    }
    if (!pages || pages > (1UL << 24) || getrlimit(RLIMIT_AS, &old))
        return;
    lim = old;
    lim.rlim_cur = (rlim_t)pages * sysconf(_SC_PAGESIZE) + 8 * n;
    if (setrlimit(RLIMIT_AS, &lim))
        return;
    CAT_SheetnessOptionsInit(&opts);
    opts.signed_response = 1;
    opts.skeletonize = 1;
    for (k = 0; k < 5; k++)
        rc += CAT_VolSheetness(&none, &none, NULL, NULL, dims, vx, &opts);
    p = malloc(5 * n); /* as much as each of the calls had */
    setrlimit(RLIMIT_AS, &old);
    MU_ASSERT("sheetness without memory for the normals fails", rc == 5 * -2);
    MU_ASSERT("... and releases the rest", p != NULL);
    free(p);
#endif
}

int main(void)
{
    MU_RUN_TEST(test_eigen_diagonal);
    MU_RUN_TEST(test_eigen_general);
    MU_RUN_TEST(test_sheetness_sheet_vs_blob);
    MU_RUN_TEST(test_sheetness_gain);
    MU_RUN_TEST(test_sheetness_normalize);
    MU_RUN_TEST(test_sheetness_skeleton);
    MU_RUN_TEST(test_sheetness_signed);
    MU_RUN_TEST(test_sheetness_out_of_memory);
    MU_RUN_TEST(test_sulcal_barrier);
    MU_RUN_TEST(test_barrier_reference);
    MU_RUN_TEST(test_oriented_median_preserves_sheet);
    MU_RUN_TEST(test_oriented_median_cutoff);
    MU_RUN_TEST(test_open_ppm_sulci);
    MU_RUN_TEST(test_median_selection);
    MU_RUN_TEST(test_prctile_selection);
    MU_RUN_TEST(test_oriented_median_matches_reference);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
