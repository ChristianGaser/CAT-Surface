#include "minunit.h"
#include "CAT_Amap.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/*
 * Amap() and Pve5() on small phantoms.
 *
 * The phantom is a ball of three shells -- white matter in the core, then grey
 * matter, then CSF -- whose borders are one voxel wide and linear, so it has
 * partial volumes of a known fraction.  The intensity is the label divided by
 * three plus noise.
 *
 * Buffers: with pve Amap() writes FIVE volumes of class maps and five means,
 * whatever n_classes is, and Pve5() reads and writes five volumes too.  Every
 * prob buffer here has 5 * nvox bytes and every mean buffer N_MEAN doubles.
 */

#define N_MEAN 8
#define SENTINEL 0xAA

#define R_WM 9.0
#define R_GM 15.0
#define R_CSF 21.0
#define NOISE 0.03

static unsigned int rng_state;

static double
urand(void)
{
    rng_state = rng_state * 1664525u + 1013904223u;
    return (double)(rng_state >> 8) / 16777216.0;
}

static double
nrand(void)
{
    const double u = urand() + 1e-12, v = urand();

    return sqrt(-2.0 * log(u)) * cos(6.283185307179586 * v);
}

/* label on a scale of 0 (background), 1 (CSF), 2 (GM), 3 (WM) at the distance
   r from the centre; the borders between the tissues are one voxel wide */
static double
shell_label(double r)
{
    if (r < R_WM - 0.5)
        return 3.0;
    if (r < R_WM + 0.5)
        return 3.0 - (r - (R_WM - 0.5));
    if (r < R_GM - 0.5)
        return 2.0;
    if (r < R_GM + 0.5)
        return 2.0 - (r - (R_GM - 0.5));
    if (r < R_CSF)
        return 1.0;
    return 0.0;
}

/**
 * Fill a volume with the ball.
 *
 * \param d      (in)  dimensions
 * \param c      (in)  centre of the ball in voxels
 * \param planar (in)  1: ignore z, which gives the same disc in every slice
 * \param hard   (in)  1: no partial volumes, every voxel is a pure tissue
 * \param noise  (in)  SD of the noise for CSF, GM and WM
 * \param img    (out) intensities, 0 in the background
 * \param truth  (out) label 0..3 with partial volumes
 * \param label  (out) initial segmentation: the rounded truth
 */
static void
make_ball(const int *d, const double *c, int planar, int hard, const double *noise, float *img,
          float *truth, unsigned char *label)
{
    int x, y, z;

    rng_state = 4711u;
    for (z = 0; z < d[2]; z++)
        for (y = 0; y < d[1]; y++)
            for (x = 0; x < d[0]; x++)
            {
                const size_t i = ((size_t)z * d[1] + y) * d[0] + x;
                const double dx = x - c[0], dy = y - c[1], dz = planar ? 0.0 : z - c[2];
                double t = shell_label(sqrt(dx * dx + dy * dy + dz * dz));
                int k;

                if (hard)
                    t = floor(t + 0.5);

                truth[i] = (float)t;
                img[i] = 0.0f;
                label[i] = 0;
                if (t < 0.5)
                    continue;
                k = (int)floor(t + 0.5);
                label[i] = (unsigned char)k;
                img[i] = (float)(t / 3.0 + noise[k - 1] * nrand());
            }
}

/* mean of the label of Pve5() on the scale of 0 to 3 over the voxels whose
   true label is exactly pure; *n_off counts those more than half a class off */
static double
pure_mean(const unsigned char *lab255, const float *truth, size_t n, double pure,
          size_t *n_all, size_t *n_off)
{
    double s = 0.0;
    size_t i, cnt = 0, off = 0;

    for (i = 0; i < n; i++)
    {
        const double l = 3.0 * lab255[i] / 255.0;

        if (truth[i] != (float)pure)
            continue;
        cnt++;
        s += l;
        if (fabs(l - pure) >= 0.5)
            off++;
    }
    if (n_all)
        *n_all = cnt;
    if (n_off)
        *n_off = off;
    return cnt ? s / cnt : 0.0;
}

#define NB 48
#define NBVOX (NB * NB * NB)

static const double vx1[3] = {1.0, 1.0, 1.0};
static const double centre[3] = {23.5, 23.5, 23.5};
static const double noise3[3] = {NOISE, NOISE, NOISE};

/* run Amap() with pve and Pve5() on a copy of the labels; returns the code of
   Amap() */
static int
run_pve(float *img, const unsigned char *init, const int *d, int sub, int niters, double mrf,
        int use_median, int multistep, unsigned char *lab, unsigned char *prob, double *mean)
{
    const size_t n = (size_t)d[0] * d[1] * d[2];
    int dims[3], rc;
    double vs[3];

    memcpy(dims, d, sizeof(dims));
    memcpy(vs, vx1, sizeof(vs));
    memcpy(lab, init, n);
    memset(prob, SENTINEL, 5 * n);
    memset(mean, 0, N_MEAN * sizeof(double));
    rc = Amap(img, lab, prob, mean, 3, niters, sub, dims, 1, mrf, vs, 10, 0, use_median, NULL,
              multistep);
    if (rc == 0)
        rc = Pve5(img, prob, lab, mean, dims) ? 100 : 0;
    return rc;
}

/* ------------------------------------------------------------------ */

static void
test_arguments(void)
{
    static float img[NBVOX], truth[NBVOX];
    static unsigned char init[NBVOX], lab[NBVOX];
    unsigned char *prob = (unsigned char *)malloc(5 * (size_t)NBVOX);
    double mean[N_MEAN], vs[3] = {1.0, 1.0, 1.0}, novox[3] = {1.0, 0.0, 1.0};
    int d[3] = {NB, NB, NB}, big[3] = {2048, 2048, 128}, bad[3] = {NB, 0, NB};
    size_t i, wm = 0;

    make_ball(d, centre, 0, 0, noise3, img, truth, init);
    for (i = 0; i < NBVOX; i++)
        if (init[i] == 3)
            wm = i;

#define CALL(image, labels, n_cl, iters, dm, pve, vox) \
    (memcpy(lab, init, NBVOX), \
     Amap(image, labels, prob, mean, n_cl, iters, 32, dm, pve, 0.0, vox, 10, 0, 0, NULL, 0))

    MU_ASSERT("no image is refused", CALL(NULL, lab, 3, 10, d, 1, vs) == -1);
    MU_ASSERT("no labels are refused", CALL(img, NULL, 3, 10, d, 1, vs) == -1);
    MU_ASSERT("an empty dimension is refused", CALL(img, lab, 3, 10, bad, 1, vs) == -1);
    MU_ASSERT("a voxel size of 0 is refused", CALL(img, lab, 3, 10, d, 1, novox) == -1);
    MU_ASSERT("no iteration is refused", CALL(img, lab, 3, 0, d, 1, vs) == -1);
    MU_ASSERT("... and leaves the labels alone", memcmp(lab, init, NBVOX) == 0);
    MU_ASSERT("a negative number of iterations is refused", CALL(img, lab, 3, -1, d, 1, vs) == -1);
    MU_ASSERT("pve needs three classes", CALL(img, lab, 2, 10, d, 1, vs) == -1);
    MU_ASSERT("a label above the classes is refused", CALL(img, lab, 2, 10, d, 0, vs) == -1);
    MU_ASSERT("a class without voxels is refused", CALL(img, lab, 4, 10, d, 0, vs) == -1);
    /* five volumes of class maps are indexed with int */
    MU_ASSERT("more voxels than int can index are refused", CALL(img, lab, 3, 10, big, 1, vs) == -1);
    MU_ASSERT("... by Pve5() too", Pve5(img, prob, lab, mean, big) == -1);
    MU_ASSERT("Pve5() refuses a missing buffer", Pve5(img, NULL, lab, mean, d) == -1);

    {
        const float keep = img[wm];

        img[wm] = (float)NAN;
        MU_ASSERT("NaN in a labelled voxel is refused", CALL(img, lab, 3, 10, d, 1, vs) == -1);
        img[wm] = (float)INFINITY;
        MU_ASSERT("Inf in a labelled voxel is refused", CALL(img, lab, 3, 10, d, 1, vs) == -1);
        img[wm] = keep;
    }
    /* a local mean that is not positive stands for "no level here" */
    for (i = 0; i < NBVOX; i++)
        if (init[i])
            img[i] -= 0.5f;
    MU_ASSERT("a class with a negative mean is refused", CALL(img, lab, 3, 10, d, 1, vs) == -1);
#undef CALL
    free(prob);
}

/* the plain case: levels, codes, class maps and the label of Pve5() */
static void
test_ball(void)
{
    static float img[NBVOX], truth[NBVOX];
    static unsigned char init[NBVOX], lab[NBVOX];
    unsigned char *prob = (unsigned char *)malloc(5 * (size_t)NBVOX);
    double mean[N_MEAN], vs[3] = {1.0, 1.0, 1.0}, m, se = 0.0;
    int d[3] = {NB, NB, NB}, rc, codes_ok = 1, bg_ok = 1, sum_ok = 1, tail_ok = 1;
    size_t i, n_all, n_off, n_lab = 0;

    make_ball(d, centre, 0, 0, noise3, img, truth, init);

    /* the five codes, before Pve5() */
    memcpy(lab, init, NBVOX);
    memset(prob, SENTINEL, 5 * (size_t)NBVOX);
    memset(mean, 0, sizeof(mean));
    rc = Amap(img, lab, prob, mean, 3, 50, 32, d, 1, 0.0, vs, 10, 0, 0, NULL, 0);
    MU_ASSERT("Amap runs on the ball", rc == 0);
    for (i = 0; i < NBVOX; i++)
    {
        int k;

        if ((init[i] == 0) != (lab[i] == 0) || lab[i] > 5)
            codes_ok = 0;
        for (k = 0; k < 5; k++)
            if (!init[i] && prob[(size_t)k * NBVOX + i] != SENTINEL)
                bg_ok = 0;
    }
    MU_ASSERT("labelled voxels get a code of 1 to 5 and the background stays 0", codes_ok);
    MU_ASSERT("class maps are written for labelled voxels only", bg_ok);
    MU_ASSERT("mean of CSF", fabs(mean[0] - 1.0 / 3.0) < 0.01);
    MU_ASSERT("mean of GM", fabs(mean[2] - 2.0 / 3.0) < 0.01);
    MU_ASSERT("mean of WM", fabs(mean[4] - 1.0) < 0.01);
    MU_ASSERT("the mixed classes lie between the pure ones",
              mean[0] < mean[1] && mean[1] < mean[2] && mean[2] < mean[3] && mean[3] < mean[4]);

    MU_ASSERT("Pve5 runs", Pve5(img, prob, lab, mean, d) == 0);
    for (i = 0; i < NBVOX; i++)
    {
        const int s = prob[i] + prob[NBVOX + i] + prob[2 * (size_t)NBVOX + i];

        if (prob[3 * (size_t)NBVOX + i] || prob[4 * (size_t)NBVOX + i])
            tail_ok = 0;
        if (!init[i])
        {
            if (s != 0 || lab[i] != 0)
                bg_ok = 0;
            continue;
        }
        if (abs(s - 255) > 1)
            sum_ok = 0;
        n_lab++;
        se += (3.0 * lab[i] / 255.0 - truth[i]) * (3.0 * lab[i] / 255.0 - truth[i]);
    }
    MU_ASSERT("Pve5 leaves the background empty", bg_ok);
    MU_ASSERT("the fractions of a voxel sum to 255", sum_ok);
    MU_ASSERT("Pve5 clears the maps of the mixed classes", tail_ok);

    m = pure_mean(lab, truth, NBVOX, 1.0, &n_all, &n_off);
    MU_ASSERT("pure CSF is labelled CSF", fabs(m - 1.0) < 0.05 && n_off * 200 < n_all);
    m = pure_mean(lab, truth, NBVOX, 2.0, &n_all, &n_off);
    MU_ASSERT("pure GM is labelled GM", fabs(m - 2.0) < 0.05 && n_off * 200 < n_all);
    m = pure_mean(lab, truth, NBVOX, 3.0, &n_all, &n_off);
    MU_ASSERT("pure WM is labelled WM", fabs(m - 3.0) < 0.05 && n_off * 200 < n_all);
    /* noise of 0.03 on levels a third apart is 0.09 on the scale of the label */
    MU_ASSERT("the label follows the partial volumes", sqrt(se / n_lab) < 0.15);
    if (getenv("TEST_AMAP_VERBOSE"))
        printf("ball: mean %.4f %.4f %.4f %.4f %.4f  rmse %.4f\n", mean[0], mean[1], mean[2],
               mean[3], mean[4], sqrt(se / n_lab));

    /* without pve: three codes, three class maps that sum to 255 */
    memcpy(lab, init, NBVOX);
    memset(prob, SENTINEL, 5 * (size_t)NBVOX);
    rc = Amap(img, lab, prob, mean, 3, 50, 32, d, 0, 0.0, vs, 10, 0, 0, NULL, 0);
    MU_ASSERT("Amap runs without pve", rc == 0);
    codes_ok = sum_ok = 1;
    n_off = 0;
    for (i = 0; i < NBVOX; i++)
    {
        if ((init[i] == 0) != (lab[i] == 0) || lab[i] > 3)
            codes_ok = 0;
        if (!init[i])
            continue;
        if (abs(prob[i] + prob[NBVOX + i] + prob[2 * (size_t)NBVOX + i] - 255) > 2)
            sum_ok = 0;
        if (lab[i] != init[i])
            n_off++;
    }
    MU_ASSERT("three codes without pve", codes_ok);
    MU_ASSERT("the three class maps sum to 255", sum_ok);
    MU_ASSERT("few voxels change their class", n_off * 20 < n_lab);
    free(prob);
}

/*
 * A field of view that cuts the brain.  Amap() used to leave the outermost
 * layer of the volume as it came: with pve its three-class codes were then
 * read as five-class ones (white matter as grey matter, grey matter as a
 * GM/CSF mixture).  With one estimate for the whole volume nothing depends on
 * where the lattice starts, so the result has to be that of the same volume
 * with a margin of one empty voxel around it, voxel for voxel.
 */
static void
test_border_layer(void)
{
    enum { CX = 30, CY = 40, CZ = 26 };
    int d[3] = {CX, CY, CZ}, dp[3] = {CX + 2, CY + 2, CZ + 2};
    const size_t n = (size_t)CX * CY * CZ, np = (size_t)(CX + 2) * (CY + 2) * (CZ + 2);
    /* the ball leaves the volume at x = 0, at the upper end of y and at z = 0 */
    const double c[3] = {6.0, 24.0, 4.0};
    float *img = (float *)calloc(n, sizeof(float)), *truth = (float *)calloc(n, sizeof(float));
    float *imgp = (float *)calloc(np, sizeof(float));
    unsigned char *init = (unsigned char *)calloc(n, 1), *lab = (unsigned char *)calloc(n, 1);
    unsigned char *initp = (unsigned char *)calloc(np, 1), *labp = (unsigned char *)calloc(np, 1);
    unsigned char *prob = (unsigned char *)malloc(5 * n), *probp = (unsigned char *)malloc(5 * np);
    double mean[N_MEAN], meanp[N_MEAN], s_wm = 0.0, s_gm = 0.0;
    size_t n_wm = 0, n_gm = 0, n_diff = 0, n_probdiff = 0;
    int x, y, z, k, rc, rcp;

    make_ball(d, c, 0, 0, noise3, img, truth, init);
    for (z = 0; z < CZ; z++)
        for (y = 0; y < CY; y++)
            for (x = 0; x < CX; x++)
            {
                const size_t i = ((size_t)z * CY + y) * CX + x;
                const size_t j = ((size_t)(z + 1) * (CY + 2) + y + 1) * (CX + 2) + x + 1;

                imgp[j] = img[i];
                initp[j] = init[i];
            }

    rc = run_pve(img, init, d, 500, 50, 0.0, 0, 0, lab, prob, mean);
    rcp = run_pve(imgp, initp, dp, 500, 50, 0.0, 0, 0, labp, probp, meanp);
    MU_ASSERT("Amap runs on a brain that touches the border", rc == 0);
    MU_ASSERT("Amap runs on the same brain with a margin", rcp == 0);

    for (z = 0; z < CZ; z++)
        for (y = 0; y < CY; y++)
            for (x = 0; x < CX; x++)
            {
                const size_t i = ((size_t)z * CY + y) * CX + x;
                const size_t j = ((size_t)(z + 1) * (CY + 2) + y + 1) * (CX + 2) + x + 1;
                const int border = x == 0 || y == 0 || z == 0 || x == CX - 1 || y == CY - 1 ||
                                   z == CZ - 1;

                if (lab[i] != labp[j])
                    n_diff++;
                for (k = 0; k < 3; k++)
                    if (prob[(size_t)k * n + i] != probp[(size_t)k * np + j])
                        n_probdiff++;
                if (!border)
                    continue;
                if (truth[i] == 3.0f)
                {
                    n_wm++;
                    s_wm += 3.0 * lab[i] / 255.0;
                }
                if (truth[i] == 2.0f)
                {
                    n_gm++;
                    s_gm += 3.0 * lab[i] / 255.0;
                }
            }
    MU_ASSERT("the phantom has white matter in the outermost layer", n_wm > 100);
    MU_ASSERT("the phantom has grey matter in the outermost layer", n_gm > 100);
    MU_ASSERT("white matter in the outermost layer is labelled white matter",
              n_wm && fabs(s_wm / n_wm - 3.0) < 0.05);
    MU_ASSERT("grey matter in the outermost layer is labelled grey matter",
              n_gm && fabs(s_gm / n_gm - 2.0) < 0.05);
    MU_ASSERT("the label does not depend on a margin around the volume", n_diff == 0);
    MU_ASSERT("the class maps do not depend on a margin around the volume", n_probdiff == 0);
    MU_ASSERT("nor do the means", memcmp(mean, meanp, 5 * sizeof(double)) == 0);
    if (getenv("TEST_AMAP_VERBOSE"))
        printf("border: wm %zu %.3f  gm %zu %.3f  diff %zu %zu\n", n_wm, n_wm ? s_wm / n_wm : 0.0,
               n_gm, n_gm ? s_gm / n_gm : 0.0, n_diff, n_probdiff);

    free(img);
    free(truth);
    free(imgp);
    free(init);
    free(lab);
    free(initp);
    free(labp);
    free(prob);
    free(probp);
}

/*
 * A lattice so fine that most of its points hold too few voxels of a class
 * for a level.  The partial volume step used to give a class without a level
 * the likelihood HUGE, which made it the winner: every voxel scanned before
 * the first white matter level became a GM/WM mixture, i.e. the CSF of the
 * lower half of the ball came out as grey matter.
 */
static void
test_fine_lattice(void)
{
    static float img[NBVOX], truth[NBVOX];
    static unsigned char init[NBVOX], lab[NBVOX];
    unsigned char *prob = (unsigned char *)malloc(5 * (size_t)NBVOX);
    double mean[N_MEAN], m;
    int d[3] = {NB, NB, NB}, sub, rc;
    size_t n_all, n_off;

    make_ball(d, centre, 0, 0, noise3, img, truth, init);
    for (sub = 6; sub <= 24; sub *= 2)
    {
        rc = run_pve(img, init, d, sub, 50, 0.0, 0, 0, lab, prob, mean);
        MU_ASSERT("Amap runs on a fine lattice", rc == 0);
        m = pure_mean(lab, truth, NBVOX, 1.0, &n_all, &n_off);
        MU_ASSERT("CSF stays CSF where white matter has no level",
                  fabs(m - 1.0) < 0.05 && n_off * 100 < n_all);
        if (getenv("TEST_AMAP_VERBOSE"))
            printf("lattice %2d: csf %.3f off %zu of %zu", sub, m, n_off, n_all);
        m = pure_mean(lab, truth, NBVOX, 2.0, &n_all, &n_off);
        MU_ASSERT("GM stays GM on a fine lattice", fabs(m - 2.0) < 0.05 && n_off * 100 < n_all);
        if (getenv("TEST_AMAP_VERBOSE"))
            printf("  gm %.3f off %zu of %zu", m, n_off, n_all);
        m = pure_mean(lab, truth, NBVOX, 3.0, &n_all, &n_off);
        MU_ASSERT("WM stays WM on a fine lattice", fabs(m - 3.0) < 0.05 && n_off * 100 < n_all);
        if (getenv("TEST_AMAP_VERBOSE"))
            printf("  wm %.3f off %zu of %zu\n", m, n_off, n_all);
    }
    free(prob);
}

/*
 * A tissue of one intensity (a simulated or a clipped image) has a variance of
 * 0 in every lattice window.  Its energy used to be 0/0: the class lost all
 * its voxels in the first iteration and every voxel of the brain ended as the
 * same mixed class.  Either an error or the right answer is acceptable.
 */
static void
test_flat_tissue(void)
{
    static float img[NBVOX], truth[NBVOX];
    static unsigned char init[NBVOX], lab[NBVOX];
    unsigned char *prob = (unsigned char *)malloc(5 * (size_t)NBVOX);
    const double flat_wm[3] = {NOISE, NOISE, 0.0}, flat_all[3] = {0.0, 0.0, 0.0};
    double mean[N_MEAN], m1, m2, m3;
    int d[3] = {NB, NB, NB}, rc;
    size_t i, n_all, n_off, n_wrong = 0;

    make_ball(d, centre, 0, 1, flat_wm, img, truth, init);
    rc = run_pve(img, init, d, 32, 50, 0.0, 0, 0, lab, prob, mean);
    if (rc == 0)
    {
        m1 = pure_mean(lab, truth, NBVOX, 1.0, NULL, NULL);
        m2 = pure_mean(lab, truth, NBVOX, 2.0, NULL, NULL);
        m3 = pure_mean(lab, truth, NBVOX, 3.0, &n_all, &n_off);
        MU_ASSERT("white matter of one intensity: the tissues keep their labels",
                  fabs(m1 - 1.0) < 0.05 && fabs(m2 - 2.0) < 0.05 && fabs(m3 - 3.0) < 0.01 &&
                      n_off == 0);
        if (getenv("TEST_AMAP_VERBOSE"))
            printf("flat wm: %.3f %.3f %.3f\n", m1, m2, m3);
    }
    else
        MU_ASSERT("white matter of one intensity: an error, not a result", rc < 0);

    /* no noise at all: every pure voxel has the intensity of its class */
    make_ball(d, centre, 0, 1, flat_all, img, truth, init);
    rc = run_pve(img, init, d, 32, 50, 0.0, 0, 0, lab, prob, mean);
    if (rc == 0)
    {
        for (i = 0; i < NBVOX; i++)
        {
            if (truth[i] != 1.0f && truth[i] != 2.0f && truth[i] != 3.0f)
                continue;
            if (lab[i] != (unsigned char)floor(85.0 * truth[i] + 0.5))
                n_wrong++;
        }
        MU_ASSERT("no noise: every pure voxel gets its own class", n_wrong == 0);
        if (getenv("TEST_AMAP_VERBOSE"))
            printf("flat all: wrong %zu\n", n_wrong);
    }
    else
        MU_ASSERT("no noise: an error, not a result", rc < 0);
    free(prob);
}

/*
 * A voxel far brighter than white matter.  All five likelihoods of the partial
 * volume step underflow to 0 there, and the first class, CSF, used to win.
 */
static void
test_bright_outlier(void)
{
    static float img[NBVOX], truth[NBVOX];
    static unsigned char init[NBVOX], lab[NBVOX];
    unsigned char *prob = (unsigned char *)malloc(5 * (size_t)NBVOX);
    double mean[N_MEAN], m;
    int d[3] = {NB, NB, NB}, rc;
    const size_t hot = ((size_t)23 * NB + 23) * NB + 23;
    size_t n_all, n_off;

    make_ball(d, centre, 0, 0, noise3, img, truth, init);
    MU_ASSERT("the voxel is white matter", init[hot] == 3);
    img[hot] = 4.0f;
    rc = run_pve(img, init, d, 32, 50, 0.0, 0, 0, lab, prob, mean);
    MU_ASSERT("Amap runs with a bright voxel", rc == 0);
    MU_ASSERT("a voxel far brighter than white matter is white matter", lab[hot] == 255);
    m = pure_mean(lab, truth, NBVOX, 3.0, &n_all, &n_off);
    MU_ASSERT("the white matter around it stays white matter", fabs(m - 3.0) < 0.05);
    if (getenv("TEST_AMAP_VERBOSE"))
        printf("outlier: label %d  wm %.3f off %zu of %zu\n", lab[hot], m, n_off, n_all);
    free(prob);
}

/*
 * The weight of the MRF prior is estimated from pairs of classes that share a
 * neighbour configuration.  A volume of two slices has no voxel with a full
 * neighbourhood, so there is nothing to estimate from; the division 0/0 gave a
 * weight that made ICM set every voxel to the first class.  Without a weight
 * the prior is left out.
 */
static void
test_mrf(void)
{
    enum { TZ = 2 };
    int d2[3] = {NB, NB, TZ}, d[3] = {NB, NB, NB}, rc, rc0;
    const size_t n2 = (size_t)NB * NB * TZ;
    static float img[NBVOX], truth[NBVOX];
    static unsigned char init[NBVOX], lab[NBVOX], lab0[NBVOX];
    unsigned char *prob = (unsigned char *)malloc(5 * (size_t)NBVOX);
    double mean[N_MEAN], m2, m3;
    size_t i, n_diff = 0, n_all, n_off;

    make_ball(d2, centre, 1, 0, noise3, img, truth, init);
    rc0 = run_pve(img, init, d2, 32, 50, 0.0, 0, 0, lab0, prob, mean);
    rc = run_pve(img, init, d2, 32, 50, 0.1, 0, 0, lab, prob, mean);
    MU_ASSERT("Amap runs on two slices", rc0 == 0);
    MU_ASSERT("Amap runs on two slices with an MRF weight", rc == 0);
    m2 = pure_mean(lab, truth, n2, 2.0, NULL, NULL);
    m3 = pure_mean(lab, truth, n2, 3.0, NULL, NULL);
    MU_ASSERT("two slices are classified", fabs(m2 - 2.0) < 0.05 && fabs(m3 - 3.0) < 0.05);
    MU_ASSERT("a prior without a weight changes nothing", memcmp(lab, lab0, n2) == 0);
    if (getenv("TEST_AMAP_VERBOSE"))
        printf("two slices: gm %.3f wm %.3f\n", m2, m3);

    /* From smooth shells no weight can be estimated either: where two classes
       share a neighbour configuration, they have as many neighbours of the one
       class as of the other, so the regression of MrfPrior() has nothing to
       fit and the prior is left out. */
    make_ball(d, centre, 0, 0, noise3, img, truth, init);
    rc0 = run_pve(img, init, d, 32, 50, 0.0, 0, 0, lab0, prob, mean);
    rc = run_pve(img, init, d, 32, 50, 0.3, 0, 0, lab, prob, mean);
    MU_ASSERT("Amap runs on smooth shells with an MRF weight", rc0 == 0 && rc == 0);
    MU_ASSERT("smooth shells give no MRF weight", memcmp(lab, lab0, NBVOX) == 0);

    /* the ordinary case, an initial segmentation by intensity, whose borders
       are ragged where the noise decides: the prior acts and the tissues stay
       where they are */
    for (i = 0; i < NBVOX; i++)
        if (init[i] > 0)
        {
            const int k = (int)floor(3.0 * img[i] + 0.5);
            init[i] = (unsigned char)(k < 1 ? 1 : (k > 3 ? 3 : k));
        }
    rc0 = run_pve(img, init, d, 32, 50, 0.0, 0, 0, lab0, prob, mean);
    rc = run_pve(img, init, d, 32, 50, 0.3, 0, 0, lab, prob, mean);
    MU_ASSERT("Amap runs with an MRF weight", rc0 == 0 && rc == 0);
    for (i = 0; i < NBVOX; i++)
        if (lab[i] != lab0[i])
            n_diff++;
    MU_ASSERT("the MRF prior changes labels", n_diff > 0);
    m2 = pure_mean(lab, truth, NBVOX, 1.0, &n_all, &n_off);
    MU_ASSERT("CSF survives the MRF prior", fabs(m2 - 1.0) < 0.05 && n_off * 100 < n_all);
    m2 = pure_mean(lab, truth, NBVOX, 2.0, &n_all, &n_off);
    MU_ASSERT("GM survives the MRF prior", fabs(m2 - 2.0) < 0.05 && n_off * 100 < n_all);
    m3 = pure_mean(lab, truth, NBVOX, 3.0, &n_all, &n_off);
    MU_ASSERT("WM survives the MRF prior", fabs(m3 - 3.0) < 0.05 && n_off * 100 < n_all);
    if (getenv("TEST_AMAP_VERBOSE"))
        printf("mrf: changed %zu  gm %.3f wm %.3f\n", n_diff, m2, m3);
    free(prob);
}

/*
 * The weight beta of the MRF prior is estimated from how often two classes
 * occur in the same neighbour configuration.  Where every neighbour carries a
 * class, the class counted as "the rest" is an ordinary class, so the estimate
 * must not depend on which tissue has which number: relabelling the classes
 * only reorders the pairs.  Nor may a class that does not occur change it.
 * Both failed while the unused neighbour counts pointed one past the end of
 * the count table (beta 22-40% too high on real label maps, and different for
 * every numbering here).
 */
static void
test_mrf_prior(void)
{
    enum { PM = 24 };
    static const int perm[6][3] = {{1, 2, 3}, {1, 3, 2}, {2, 1, 3},
                                   {2, 3, 1}, {3, 1, 2}, {3, 2, 1}};
    int d[3] = {PM, PM, PM}, x, y, z, p, ok;
    const size_t pn = (size_t)PM * PM * PM;
    unsigned char *lab = (unsigned char *)malloc(pn);
    unsigned char *rel = (unsigned char *)malloc(pn);
    double alpha[6], beta, beta0 = 0.0, b;
    size_t i;

    /* three classes in layers that wave through the volume, with a share of
       voxels relabelled at random; no voxel is background */
    rng_state = 7u;
    for (z = 0, i = 0; z < PM; z++)
        for (y = 0; y < PM; y++)
            for (x = 0; x < PM; x++, i++)
            {
                double v = sin(x / 3.0) + sin(y / 4.0) + 0.5 * sin(z / 2.5);
                lab[i] = (unsigned char)(v < -0.6 ? 1 : (v < 0.6 ? 2 : 3));
                if (urand() < 0.15)
                    lab[i] = (unsigned char)(1 + (int)(3.0 * urand()) % 3);
            }

    MrfPrior(lab, 3, alpha, &beta0, 0, d, 0);
    MU_ASSERT("beta is estimated from three classes", isfinite(beta0) && beta0 > 0.0);

    for (p = 1, ok = 1; p < 6; p++)
    {
        for (i = 0; i < pn; i++)
            rel[i] = (unsigned char)perm[p][lab[i] - 1];
        MrfPrior(rel, 3, alpha, &beta, 0, d, 0);
        if (!(fabs(beta - beta0) <= 1e-9 * beta0))
            ok = 0;
        if (getenv("TEST_AMAP_VERBOSE"))
            printf("mrf prior: numbering %d%d%d beta %.6f\n", perm[p][0], perm[p][1],
                   perm[p][2], beta);
    }
    MU_ASSERT("beta does not depend on the numbering of the classes", ok);

    MrfPrior(lab, 4, alpha, &b, 0, d, 0);
    MU_ASSERT("a class that does not occur leaves beta as it is", b == beta0);
    MU_ASSERT("... and has no frequency", alpha[3] == 0.0);

    beta = -1.0;
    MrfPrior(lab, 6, alpha, &beta, 0, d, 0);
    MU_ASSERT("beta is 0 for more than five classes", beta == 0.0);
    if (getenv("TEST_AMAP_VERBOSE"))
        printf("mrf prior: beta %.6f\n", beta0);
    free(lab);
    free(rel);
}

/*
 * The median as the local level, and the two-step schedule.  On a phantom
 * with symmetric noise and one level per tissue both estimate the same levels
 * as the plain path: the median of some thousand values differs from their
 * mean by a few percent of the noise SD, and the first step of the schedule
 * only changes the labels the second one starts from.  So the means agree to
 * a small fraction of the noise and only voxels near a class border, where a
 * shift of that size decides, may change their label.
 */
static void
test_median_multistep(void)
{
    static float img[NBVOX], truth[NBVOX];
    static unsigned char init[NBVOX], ref[NBVOX], lab[NBVOX];
    unsigned char *prob = (unsigned char *)malloc(5 * (size_t)NBVOX);
    double mean0[N_MEAN], mean[N_MEAN];
    int d[3] = {NB, NB, NB}, rc, k, variant;
    size_t i, n_lab = 0;

    make_ball(d, centre, 0, 0, noise3, img, truth, init);
    rc = run_pve(img, init, d, 32, 50, 0.0, 0, 0, ref, prob, mean0);
    MU_ASSERT("the plain path runs", rc == 0);
    for (i = 0; i < NBVOX; i++)
        n_lab += init[i] != 0;

    for (variant = 0; variant < 2; variant++)
    {
        size_t n_off = 0;
        double dmax = 0.0, se = 0.0;

        rc = run_pve(img, init, d, 32, 50, 0.0, variant == 0, variant == 1, lab, prob, mean);
        MU_ASSERT(variant == 0 ? "the median path runs" : "the two-step path runs", rc == 0);
        for (k = 0; k < 5; k += 2)
            if (fabs(mean[k] - mean0[k]) > dmax)
                dmax = fabs(mean[k] - mean0[k]);
        for (i = 0; i < NBVOX; i++)
        {
            const double dl = 3.0 * (lab[i] - ref[i]) / 255.0;

            se += dl * dl;
            if (fabs(dl) >= 0.5)
                n_off++;
        }
        MU_ASSERT(variant == 0 ? "median: the tissue means are those of the plain path"
                               : "two steps: the tissue means are those of the plain path",
                  dmax < 0.2 * NOISE);
        MU_ASSERT(variant == 0 ? "median: the labels are those of the plain path"
                               : "two steps: the labels are those of the plain path",
                  n_off * 100 < n_lab && sqrt(se / n_lab) < 0.05);
        if (getenv("TEST_AMAP_VERBOSE"))
            printf("%s: max mean diff %.5f  off %zu of %zu  rms %.4f\n",
                   variant == 0 ? "median" : "two steps", dmax, n_off, n_lab, sqrt(se / n_lab));
    }
    free(prob);
}

/* a brain of nine voxels: no lattice point gets a level for any class */
static void
test_tiny_brain(void)
{
    enum { TN = 12 };
    float img[TN * TN * TN];
    unsigned char init[TN * TN * TN], lab[TN * TN * TN], prob[5 * TN * TN * TN];
    double mean[N_MEAN];
    int d[3] = {TN, TN, TN}, k, rc;

    memset(img, 0, sizeof(img));
    memset(init, 0, sizeof(init));
    for (k = 0; k < 9; k++)
    {
        const int i = (6 * TN + 6) * TN + 1 + k;

        init[i] = (unsigned char)(1 + k % 3);
        img[i] = (float)(1 + k % 3) / 3.0f + 0.01f * (float)k;
    }
    rc = run_pve(img, init, d, 32, 50, 0.0, 0, 0, lab, prob, mean);
    MU_ASSERT("a brain too small for any level is an error", rc < 0);
}

/* Pve5() on every code, with fractions that can be computed by hand */
static void
test_pve5_codes(void)
{
    enum { PN = 12 };
    /* code and intensity per voxel; the means are 1, 2 and 3 */
    const unsigned char code[PN] = {0, 1, 3, 5, 2, 2, 2, 4, 4, 4, 6, 255};
    const float val[PN] = {9.0f, 1.0f, 2.0f, 3.0f, 1.2f, 0.5f, 7.0f, 2.6f, 1.0f, 9.0f, 2.0f, 2.0f};
    /* expected CSF, GM, WM and label */
    const unsigned char want[PN][4] = {
        {0, 0, 0, 0},       /* background */
        {255, 0, 0, 85},    /* CSF */
        {0, 255, 0, 170},   /* GM */
        {0, 0, 255, 255},   /* WM */
        {204, 51, 0, 102},  /* GM/CSF, 20% GM */
        {255, 0, 0, 85},    /* GM/CSF below CSF: clamped */
        {0, 255, 0, 170},   /* GM/CSF above GM: clamped */
        {0, 102, 153, 221}, /* WM/GM, 60% WM */
        {0, 255, 0, 170},   /* WM/GM below GM: clamped */
        {0, 0, 255, 255},   /* WM/GM above WM: clamped */
        {0, 0, 0, 0},       /* no code of Amap(): background */
        {0, 0, 0, 0}};
    float src[PN];
    unsigned char lab[PN], prob[5 * PN];
    double mean[N_MEAN] = {1.0, 1.5, 2.0, 2.5, 3.0, 0.0, 0.0, 0.0};
    int d[3] = {4, 3, 1}, i, k, ok = 1, tail = 1;

    memcpy(src, val, sizeof(src));
    memcpy(lab, code, sizeof(lab));
    memset(prob, SENTINEL, sizeof(prob));
    MU_ASSERT("Pve5 runs on the codes", Pve5(src, prob, lab, mean, d) == 0);
    for (i = 0; i < PN; i++)
    {
        for (k = 0; k < 3; k++)
            if (prob[k * PN + i] != want[i][k])
                ok = 0;
        if (lab[i] != want[i][3])
            ok = 0;
        if (prob[3 * PN + i] != 0 || prob[4 * PN + i] != 0)
            tail = 0;
        if (!ok && getenv("TEST_AMAP_VERBOSE"))
            printf("pve5 voxel %d: %d %d %d label %d\n", i, prob[i], prob[PN + i],
                   prob[2 * PN + i], lab[i]);
    }
    MU_ASSERT("Pve5 gives the fractions and the label of every code", ok);
    MU_ASSERT("Pve5 clears the fourth and fifth volume", tail);

    /* equal means: no fraction can be computed (x/0, and 0/0 for the first
       mixed voxel), but one has to come out */
    mean[2] = mean[0];
    src[4] = 1.0f;
    memcpy(lab, code, sizeof(lab));
    MU_ASSERT("Pve5 runs with equal means", Pve5(src, prob, lab, mean, d) == 0);
    for (i = 0, ok = 1; i < PN; i++)
        if (code[i] == 2 && prob[i] + prob[PN + i] != 255)
            ok = 0;
    MU_ASSERT("... and still writes fractions", ok);
}

int
main(void)
{
    MU_RUN_TEST(test_arguments);
    MU_RUN_TEST(test_ball);
    MU_RUN_TEST(test_border_layer);
    MU_RUN_TEST(test_fine_lattice);
    MU_RUN_TEST(test_flat_tissue);
    MU_RUN_TEST(test_bright_outlier);
    MU_RUN_TEST(test_mrf);
    MU_RUN_TEST(test_mrf_prior);
    MU_RUN_TEST(test_median_multistep);
    MU_RUN_TEST(test_tiny_brain);
    MU_RUN_TEST(test_pve5_codes);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
