/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include "CAT_Amap.h"
#include "CAT_Vol.h"
#include "CAT_Math.h"

/* calculate the mean and variance for every class on a grid size SUBxSUBxSUB */
#if !defined(_WIN32) && !defined(_WIN64)
#include <pthread.h>
#endif

#define MAX_NTHREADS 16

static void *
gmv_accum_worker(void *p)
{
    gmv_accum_args_t a = *(gmv_accum_args_t *)p;
    int k, l, m, x, y, z;

    const int sub = a.sub;
    const int area = a.area;
    const int narea = a.narea;
    const int nvol = a.nvol;
    const int *dims = a.dims;

    for (k = -sub; k <= sub; ++k)
        for (l = -sub; l <= sub; ++l)
            for (m = -sub; m <= sub; ++m)
            {

                for (z = a.z_ini; z < a.z_fin; ++z)
                {
                    const int zsub = z * sub + k;
                    if (zsub < 0 || zsub >= dims[2])
                        continue;

                    const int zsub2 = zsub * area;
                    const int zoffset = z * narea;

                    for (y = 0; y < a.niy; ++y)
                    {
                        const int ysub = y * sub + l;
                        if (ysub < 0 || ysub >= dims[1])
                            continue;

                        const int ysub2 = ysub * dims[0];
                        const int yoffset = zoffset + y * a.nix;

                        for (x = 0; x < a.nix; ++x)
                        {
                            const int xsub = x * sub + m;
                            if (xsub < 0 || xsub >= dims[0])
                                continue;

                            const int vox_idx = zsub2 + ysub2 + xsub;
                            int label_value = (int)a.label[vox_idx];
                            int label_value_BG = label_value - 1;
                            if (label_value_BG < 0)
                                continue;

                            double val = (double)a.src[vox_idx];

                            if (val < a.thresh[0])
                                continue;
                            /* if (val > a.thresh[1]) continue; */

                            const int grid_idx = yoffset + x; /* j */
                            const int ind = label_value_BG * nvol + grid_idx;

                            struct ipoint *pi = &a.ir[ind];

                            if (pi->arr)
                                pi->arr[pi->n] = val;
                            pi->n++;
                            pi->s += val;
                            pi->ss += val * val;
                        }
                    }
                }
            }

    return NULL;
}

static void *
gmv_reduce_worker(void *p)
{
    gmv_reduce_args_t a = *(gmv_reduce_args_t *)p;
    int i, j;

    for (i = 0; i < a.n_classes; ++i)
    {
        const int base = i * a.nvol;
        for (j = a.j_ini; j < a.j_fin; ++j)
        {
            const int ind = base + j;
            const struct ipoint *pi = &a.ir[ind];

            a.r[ind].n = pi->n;
            if (pi->n > AMAP_MIN_VOXELS)
            {
                if (pi->n == 1)
                {
                    a.r[ind].var = 0.0;
                    a.r[ind].mean = pi->s; /* the one value */
                }
                else
                {
                    if (a.use_median)
                        a.r[ind].mean = get_median_double(pi->arr, pi->n, 0);
                    else
                        a.r[ind].mean = pi->s / pi->n;
                    a.r[ind].var = (pi->ss - pi->n * SQR(pi->s / pi->n)) / (pi->n - 1);
                }
                /* A tissue with one intensity in a block (a simulated or a
                   clipped image) has no spread, and rounding can even leave
                   the difference of the sums negative.  Its energy would be
                   0/0 for its own voxels.  The floor is far below the spread
                   of any measured tissue, so it does not act on real data. */
                {
                    double vmin = AMAP_MIN_REL_VAR * SQR(a.r[ind].mean);

                    if (vmin < 2.0 * TINY)
                        vmin = 2.0 * TINY;
                    if (!(a.r[ind].var > vmin))
                        a.r[ind].var = vmin;
                }
            }
            else
            {
                a.r[ind].n = 0;
                a.r[ind].mean = 0.0;
            }
        }
    }

    return NULL;
}

/**
 * \brief Run one worker per argument block, each in a thread of its own.
 *
 * The workers of GetMeansVariances() write to disjoint parts of their output,
 * so they need no lock and their result does not depend on how they are
 * scheduled.  A thread that cannot be created must not be dropped: its part
 * of the class statistics would stay empty and the segmentation would go on
 * with what the other threads found.  Its worker runs in the calling thread
 * instead, as does every worker where there are no threads (Windows) or no
 * memory for their handles.
 *
 * \param worker   (in) the worker
 * \param args     (in) n argument blocks, one per worker
 * \param arg_size (in) size of one block in bytes
 * \param n        (in) number of workers
 */
static void
gmv_run_workers(void *(*worker)(void *), void *args, size_t arg_size, int n)
{
    int t;

#if defined(_WIN32) || defined(_WIN64)
    for (t = 0; t < n; ++t)
        worker((char *)args + (size_t)t * arg_size);
#else
    pthread_t *threads = (pthread_t *)calloc((size_t)n, sizeof(pthread_t));
    unsigned char *started = (unsigned char *)calloc((size_t)n, 1);

    for (t = 0; t < n; ++t)
    {
        void *arg = (char *)args + (size_t)t * arg_size;

        if (threads && started && pthread_create(&threads[t], NULL, worker, arg) == 0)
            started[t] = 1;
        else
            worker(arg);
    }
    for (t = 0; t < n; ++t)
    {
        if (threads && started && started[t])
            pthread_join(threads[t], NULL);
    }
    free(threads);
    free(started);
#endif
}

/* calculate the mean and variance for every class on a grid size SUBxSUBxSUB */
static void GetMeansVariances(float *src, unsigned char *label, int n_classes,
                              struct point *r, int sub, int *dims, double *thresh, int use_median)
{
    int area, narea, nvol, nix, niy, niz;

    area = dims[0] * dims[1];
    int i, j, t;

    /* grid-size */
    nix = (int)ceil((dims[0] - 1) / ((double)sub)) + 1;
    niy = (int)ceil((dims[1] - 1) / ((double)sub)) + 1;
    niz = (int)ceil((dims[2] - 1) / ((double)sub)) + 1;
    narea = nix * niy;
    nvol = nix * niy * niz;

    struct ipoint *ir = (struct ipoint *)malloc((size_t)n_classes * (size_t)nvol * sizeof(struct ipoint));
    if (!ir)
    {
        printf("Memory allocation error\n");
        exit(EXIT_FAILURE);
    }

    /* The values themselves are needed for the median only; the mean and the
       variance come from sums.  A buffer of (2 sub + 1)^3 doubles per grid
       point used to be allocated and filled either way: with a step of 128
       voxels that is 136 MB of address space per grid point and class, and
       the product overflowed an int from a step of 645 voxels on.  A
       neighbourhood holds no more voxels than the volume does. */
    size_t sz_cube = 0;

    if (use_median)
    {
        const size_t side = 2 * (size_t)sub + 1;
        const size_t nvox = (size_t)dims[0] * (size_t)dims[1] * (size_t)dims[2];

        sz_cube = nvox;
        if (side <= nvox / side && side * side <= nvox / side)
            sz_cube = side * side * side;
    }

    /* init accumulators + arr-buffer */
    for (i = 0; i < n_classes; ++i)
    {
        for (j = 0; j < nvol; ++j)
        {
            const int ind = i * nvol + j;
            ir[ind].n = 0;
            ir[ind].s = 0.0;
            ir[ind].ss = 0.0;
            ir[ind].arr = use_median ? (double *)malloc(sz_cube * sizeof(double)) : NULL;
            if (use_median && !ir[ind].arr)
            {
                printf("Memory allocation error\n");
                exit(EXIT_FAILURE);
            }
        }
    }

    /* ---------------- Stage 1: parallel accumulation ---------------- */
    {
        int Nthreads = (niz < MAX_NTHREADS) ? niz : MAX_NTHREADS;
        gmv_accum_args_t *Args;

        if (Nthreads < 1)
            Nthreads = 1;
        Args = (gmv_accum_args_t *)calloc((size_t)Nthreads, sizeof(gmv_accum_args_t));
        if (!Args)
        {
            printf("Memory allocation error\n");
            exit(EXIT_FAILURE);
        }

        for (t = 0; t < Nthreads; ++t)
        {
            int ini = (t * niz) / Nthreads;
            int fin = ((t + 1) * niz) / Nthreads;

            Args[t].src = src;
            Args[t].label = label;
            Args[t].n_classes = n_classes;
            Args[t].sub = sub;
            Args[t].dims = dims;
            Args[t].thresh = thresh;

            Args[t].nix = nix;
            Args[t].niy = niy;
            Args[t].niz = niz;
            Args[t].narea = narea;
            Args[t].nvol = nvol;
            Args[t].area = area;

            Args[t].ir = ir;

            Args[t].z_ini = ini;
            Args[t].z_fin = fin;
        }
        gmv_run_workers(gmv_accum_worker, Args, sizeof(gmv_accum_args_t), Nthreads);
        free(Args);
    }

    /* ---------------- Stage 2: parallel reduction ------------------- */
    {
        int Nthreads = (nvol < 8) ? nvol : 8;
        gmv_reduce_args_t *Args;

        if (Nthreads < 1)
            Nthreads = 1;
        Args = (gmv_reduce_args_t *)calloc((size_t)Nthreads, sizeof(gmv_reduce_args_t));
        if (!Args)
        {
            printf("Memory allocation error\n");
            exit(EXIT_FAILURE);
        }

        for (t = 0; t < Nthreads; ++t)
        {
            int j_ini = (t * nvol) / Nthreads;
            int j_fin = ((t + 1) * nvol) / Nthreads;

            Args[t].r = r;
            Args[t].ir = ir;
            Args[t].n_classes = n_classes;
            Args[t].nvol = nvol;
            Args[t].use_median = use_median;
            Args[t].j_ini = j_ini;
            Args[t].j_fin = j_fin;
        }
        gmv_run_workers(gmv_reduce_worker, Args, sizeof(gmv_reduce_args_t), Nthreads);
        free(Args);
    }

    /* correct freeing of arrays */
    for (i = 0; i < n_classes; ++i)
    {
        for (j = 0; j < nvol; ++j)
        {
            int ind = i * nvol + j;
            free(ir[ind].arr);
        }
    }
    free(ir);
}

/* This PVE calculation is a modified version from
 * the PVE software bundle:
 * Copyright (C) Jussi Tohka, Institute of Signal Processing, Tampere University of
 * Technology, 2002 - 2004.
 * P.O. Box 553, FIN-33101, Finland
 * E-mail: jussi.tohka@tut.fi
 */
/**
 * \brief Convert tissue classification to partial volume estimates (CSF/GM/WM).
 *
 * Converts the five-class labels of Amap() with pve (pure classes CSFLABEL 1,
 * GMLABEL 3, WMLABEL 5; mixed ones GMCSFLABEL 2, WMGMLABEL 4) into tissue
 * maps. For mixed voxels, computes tissue fractions from intensity values and
 * class means via linear interpolation. Updates label array with the label
 * on a scale of 0-255 (CSF 85, GM 170, WM 255) and stores the tissue
 * fractions (0-255) in the first three volumes of prob.
 *
 * \param src     (in)  input intensity image
 * \param prob    (out) tissue maps: FIVE volumes (5*nvol bytes) as Amap()
 *                      with pve fills them; the first three become CSF, GM
 *                      and WM, the last two are set to 0
 * \param label   (in/out) five-class labels 0..5; replaced by the label on a
 *                      scale of 0-255.  Other values are read as background.
 * \param mean    (in)  the five class means of Amap() with pve, indexed by
 *                      label - 1: CSF in [0], GM in [2], WM in [4]
 * \param dims    (in)  array [nx, ny, nz] specifying volume dimensions
 * \return 0 on success; -1 for invalid arguments or more voxels than the
 *         int indices of the five volumes can address (INT_MAX / 5), with
 *         nothing written
 */
int Pve5(float *src, unsigned char *prob, unsigned char *label, double *mean, int *dims)
{
    int i;
    double w;
    unsigned char new_val[MAX_NC];
    int vol;

    if (!src || !prob || !label || !mean || !dims || dims[0] < 1 || dims[1] < 1 ||
        dims[2] < 1 ||
        (double)dims[0] * (double)dims[1] * (double)dims[2] > (double)(INT_MAX / 5))
        return -1;
    vol = dims[0] * dims[1] * dims[2];

    for (i = 0; i < vol; i++)
    {

        switch (label[i])
        {
        default: /* no label of Amap(): background */
            label[i] = 0;
            /* fall through */
        case 0: /* BG */
            new_val[CSFLABEL - 1] = 0;
            new_val[GMLABEL - 1] = 0;
            new_val[WMLABEL - 1] = 0;
            break;
        case CSFLABEL: /* CSF */
            new_val[CSFLABEL - 1] = 255;
            new_val[GMLABEL - 1] = 0;
            new_val[WMLABEL - 1] = 0;
            label[i] = (unsigned char)ROUND(255.0 / 3.0);
            break;
        case GMLABEL: /* GM */
            new_val[CSFLABEL - 1] = 0;
            new_val[GMLABEL - 1] = 255;
            new_val[WMLABEL - 1] = 0;
            label[i] = (unsigned char)ROUND(2.0 * 255.0 / 3.0);
            break;
        case WMLABEL: /* WM */
            new_val[CSFLABEL - 1] = 0;
            new_val[GMLABEL - 1] = 0;
            new_val[WMLABEL - 1] = 255;
            label[i] = 255;
            break;
        case GMCSFLABEL: /* GMCSF */
            w = ((double)src[i] - mean[CSFLABEL - 1]) / (mean[GMLABEL - 1] - mean[CSFLABEL - 1]);
            /* written so that a NaN (equal means, or an intensity that is
               not finite) ends as a fraction too */
            if (!(w <= 1.0))
                w = 1.0;
            if (!(w >= 0.0))
                w = 0.0;
            new_val[CSFLABEL - 1] = (unsigned char)ROUND(255.0 * (1 - w));
            new_val[GMLABEL - 1] = (unsigned char)ROUND(255.0 * w);
            new_val[WMLABEL - 1] = 0;
            label[i] = ROUND(255.0 / 3.0 * (1.0 + w));
            break;
        case WMGMLABEL: /* WMGM */
            w = ((double)src[i] - mean[GMLABEL - 1]) / (mean[WMLABEL - 1] - mean[GMLABEL - 1]);
            if (!(w <= 1.0))
                w = 1.0;
            if (!(w >= 0.0))
                w = 0.0;
            new_val[CSFLABEL - 1] = 0;
            new_val[GMLABEL - 1] = (unsigned char)ROUND(255.0 * (1 - w));
            new_val[WMLABEL - 1] = (unsigned char)ROUND(255.0 * w);
            label[i] = ROUND(255.0 / 3.0 * (2.0 + w));
            break;
        }

        prob[i] = new_val[CSFLABEL - 1];
        prob[vol + i] = new_val[GMLABEL - 1];
        prob[(2 * vol) + i] = new_val[WMLABEL - 1];

        /* set old probabilities for mixed classes to zero */
        prob[(3 * vol) + i] = 0;
        prob[(4 * vol) + i] = 0;
    }
    return 0;
}

/* This code is a substantially modified version of MrfPrior.C
 * from Jagath C. Rajapakse
 *
 * Original author : Jagath C. Rajapakse
 *
 * See:
 * Statistical approach to single-channel MR brain scans
 * J. C. Rajapakse, J. N. Giedd, and J. L. Rapoport
 * IEEE Transactions on Medical Imaging, Vol 16, No 2, 1997
 *
 * Comments to raja@cns.mpg.de, 15.10.96
 */

/* Cells of the count table per class: 7 values (0 to 6 neighbours) for each
 * of four neighbour counts. */
#define MRF_CELLS (7 * 7 * 7 * 7)
/* Classes beta can be estimated for: the first one and one count each for the
 * other four. */
#define MRF_MAX_CLASSES 5

/**
 * \brief Position of a neighbour configuration in the count table of MrfPrior().
 *
 * For every class the table counts its voxels by how many of their six
 * neighbours belong to each of the classes 2 to 5; a count that n_classes
 * does not use is 0.
 *
 * The original code, and CAT12's MrfPrior.c, left an unused count at 7, the
 * value its clearing loops ended at, and so indexed a [7][7][7][7] table one
 * past the end of its inner dimensions.  With three classes the configuration
 * (f0, f1) of a voxel was counted in (f0, f1 + 1, 1, 0), and beta was
 * estimated from class differences off by constants (+2, +3 and +1 for the
 * three pairs of classes): 22-40% too high on real label maps.
 *
 * \param c  (in) class index, 0-based, below MRF_MAX_CLASSES
 * \param f  (in) four neighbour counts, 0 to 6
 * \return position in a table of MRF_MAX_CLASSES * MRF_CELLS counts
 */
static long mrf_cell(int c, const int *f)
{
    return (long)c * MRF_CELLS + ((f[0] * 7L + f[1]) * 7L + f[2]) * 7L + f[3];
}

/**
 * \brief Estimate Markov Random Field (MRF) prior parameters from label configuration.
 *
 * Computes alpha (class frequencies) and beta (spatial regularization strength)
 * parameters from the distribution of tissue labeled voxels and their spatial
 * neighborhoods. Used in ICM (Iterated Conditional Modes) to add
 * anatomically-informed smoothness priors to tissue segmentation.
 *
 * Every voxel with a full neighbourhood is counted by its class and by how
 * many of its six neighbours belong to each class but the first (whose count
 * is the rest, background included).  For every pair of classes i, j seen in
 * the same configuration, L = log(n_i / n_j) is regressed on the difference
 * of their neighbour counts d = f_i - f_j, and beta = sum d^2 / sum L d: the
 * reciprocal of the least-squares slope, so labels that agree more with their
 * neighbours give a weaker prior.  That choice is the original code's, made
 * empirically on BrainWeb images.
 *
 * \param label      (in)  tissue classification labels (hard assignments)
 * \param n_classes  (in)  total number of classes; beta needs 2 to 5
 * \param alpha      (out) class prevalence/frequency array (length n_classes)
 * \param beta       (out) strength parameter [1] for MRF smoothing, 0 if it
 *                         cannot be estimated (no pair of classes shares a
 *                         configuration, or more than 5 classes); NULL to skip
 * \param init       (in)  if 1, initialize alphas to 1.0; if 0, compute from data
 * \param dims       (in)  array [nx, ny, nz] specifying volume dimensions
 * \param verbose    (in)  1 to print parameters to stdout, 0 for silent
 */
void MrfPrior(unsigned char *label, int n_classes, double *alpha, double *beta, int init, int *dims, int verbose)
{
    int i, j, k, x, y, z;
    int fi, fj;
    long color[MRF_MAX_CLASSES * MRF_CELLS];
    long area;

    int f[MRF_MAX_CLASSES - 1], plab, zero, iBG;
    int n, z_area, y_dims, count;
    double XX, YY, L;
    long vol;

    area = dims[0] * dims[1];
    vol = area * dims[2];

    /* initialize configuration counts */
    count = (beta != NULL && n_classes >= 2 && n_classes <= MRF_MAX_CLASSES);
    if (count)
        memset(color, 0, sizeof(color));

    /* The class frequencies count every labelled voxel.  They used to be
       counted in the loop below, which leaves out the outermost layer of the
       volume because it has no full neighbourhood: a volume of one or two
       slices then had no frequencies at all (0/0). */
    n = 0;
    for (i = 0; i < n_classes; i++)
        alpha[i] = 0.0;
    for (k = 0; k < vol; k++)
    {
        zero = (int)label[k];
        if (zero < 1 || zero > n_classes)
            continue;
        n++;
        alpha[zero - 1] += 1.0;
    }

    /* calculate configuration counts (nothing to count without beta) */
    for (z = 1; z < dims[2] - 1 && count; z++)
    {
        z_area = z * area;
        for (y = 1; y < dims[1] - 1; y++)
        {
            y_dims = y * dims[0];
            for (x = 1; x < dims[0] - 1; x++)
            {

                plab = (int)label[z_area + y_dims + x];

                zero = plab;
                if (zero < 1 || zero > n_classes)
                    continue;

                /* a count that n_classes does not use stays 0: see mrf_cell() */
                for (i = 0; i < MRF_MAX_CLASSES - 1; i++)
                    f[i] = 0;
                for (i = 1; i < n_classes; i++)
                {
                    iBG = i + 1;
                    if ((int)label[z_area + y_dims + x - 1] == iBG)
                        f[i - 1]++;
                    if ((int)label[z_area + y_dims + x + 1] == iBG)
                        f[i - 1]++;
                    if ((int)label[z_area + ((y - 1) * dims[0]) + x] == iBG)
                        f[i - 1]++;
                    if ((int)label[z_area + ((y + 1) * dims[0]) + x] == iBG)
                        f[i - 1]++;
                    if ((int)label[((z - 1) * area) + y_dims + x] == iBG)
                        f[i - 1]++;
                    if ((int)label[((z + 1) * area) + y_dims + x] == iBG)
                        f[i - 1]++;
                }
                color[mrf_cell(zero - 1, f)]++;
            }
        }
    }

    /* evaluate alphas */
    if (verbose)
        printf("MRF priors: alpha ");
    for (i = 0; i < n_classes; i++)
    {
        if (init == 0)
            alpha[i] = (n > 0) ? alpha[i] / n : 0.0;
        else
            alpha[i] = 1.0;
        if (verbose)
            printf("%3.3f ", alpha[i]);
    }

    /* compute beta */
    if (beta != NULL && !count)
    {
        beta[0] = 0.0;
        if (verbose)
        {
            printf("\t beta: none for %d classes\n", n_classes);
            fflush(stdout);
        }
    }
    else if (beta != NULL)
    {
        n = 0;
        XX = 0.0, YY = 0.0;
        for (f[0] = 0; f[0] < 7; f[0]++)
            for (f[1] = 0; f[1] < 7; f[1]++)
                for (f[2] = 0; f[2] < 7; f[2]++)
                    for (f[3] = 0; f[3] < 7; f[3]++)
                        for (i = 0; i < n_classes; i++)
                            for (j = 0; j < i; j++)
                            {
                                n++;
                                if (color[mrf_cell(i, f)] < TH_COLOR ||
                                    color[mrf_cell(j, f)] < TH_COLOR)
                                    continue;

                                L = log(((double)color[mrf_cell(i, f)]) /
                                        (double)color[mrf_cell(j, f)]);

                                if (i == 0)
                                    fi = 6 - f[0] - f[1] - f[2] - f[3];
                                else
                                    fi = f[i - 1];

                                if (j == 0)
                                    fj = 6 - f[0] - f[1] - f[2] - f[3];
                                else
                                    fj = f[j - 1];

                                XX += (fi - fj) * (fi - fj);
                                YY += L * (fi - fj);
                            }
        /* weighting of beta was empirically estimated using brainweb data with different noise levels
           because old beta estimation was not working.
           Without two classes that share a neighbour configuration (a volume
           of one or two slices, or labels in smooth shells) YY is 0 and there
           is nothing to estimate from: beta is 0 then, which Amap() takes as
           "no MRF prior". */
        beta[0] = (YY != 0.0) ? XX / YY : 0.0;
        if (verbose)
        {
            printf("\t beta %3.3f\n", beta[0]);
            fflush(stdout);
        }
    }
    else if (verbose)
    {
        printf("\n");
        fflush(stdout);
    }
}

/* Computes likelihood of value given parameters mean and variance */
/**
 * \brief Compute Gaussian probability density at a given value.
 *
 * Evaluates the normalized Gaussian PDF (normal distribution) given a measured
 * value, class mean, and variance. Core likelihood function for statistical
 * tissue classification in EM-based segmentation algorithms.
 *
 * \param value  (in)  measured intensity value
 * \param mean   (in)  tissue class mean intensity
 * \param var    (in)  tissue class variance (spread)
 * \return Probability density p(value | mean, variance)
 */
double ComputeGaussianLikelihood(double value, double mean, double var)

{
    return (exp(-(SQR(value - mean)) / (2.0 * var)) / SQRT2PI / sqrt(var));
}

/* -------------------------------------------------------------------
Computes the likelihoods for the mixed classes. Returns the likelihood.
var1,var2 are the variances of pdfs representing pure classes. measurement_var
is the measurement noise. So the model for the variable y (representing the
intensity value) that is composed of t * tissue1 and (1 - t)* tissue2 becomes :

y = t*x1 + (1 - t)*x2 + xm,
x1 ~ N(mean1,var1) , x2 ~ N(mean2,var2) , xm ~ N(0,measurement_var).

Note: The numerical integration routine used by the
function is primitive , but so is the mankind...
Jussi Tohka
*/

/**
 * \brief Compute likelihood for mixed-tissue voxels via marginalized integration.
 *
 * Models voxel intensity as a mixture of two tissue classes via partial volume:
 * y = t*x1 + (1-t)*x2 where t is mixing fraction ∈ [0,1]. Integrates over all
 * possible mixing fractions to compute the likelihood of observing the measured
 * value. Uses numerical quadrature with user-specified interval count. Required
 * for accurate classification of boundary voxels in multi-tissue segmentation.
 *
 * \param value           (in)  measured intensity value
 * \param mean1           (in)  first tissue class mean
 * \param mean2           (in)  second tissue class mean
 * \param var1            (in)  first tissue class variance
 * \param var2            (in)  second tissue class variance
 * \param nof_intervals   (in)  number of integration steps (higher = more accurate, slower)
 * \return Marginalized likelihood p(value | tissue1, tissue2)
 */
double ComputeMarginalizedLikelihood(double value, double mean1, double mean2,
                                     double var1, double var2, unsigned int nof_intervals)

{
    double lh, tmean, tvar, delta, step;

    step = 1.0 / (double)nof_intervals;
    lh = 0.0;

    for (delta = 0.0; delta <= 1.0; delta += step)
    {
        tmean = delta * mean1 + (1 - delta) * mean2;
        tvar = SQR(delta) * var1 + SQR(1 - delta) * var2;
        lh += ComputeGaussianLikelihood(value, tmean, tvar) * step;
    }

    return (lh);
}

/* Find maximum argument out of the n possibilities */
/**
 * \brief Find index of maximum value in array.
 *
 * Scans an array of likelihood or probability values and returns the
 * array index corresponding to the maximum value. Used to determine the
 * most likely tissue class for a given voxel during hard segmentation.
 * Returns 1-indexed class label (not 0-indexed).
 *
 * \param val  (in)  array of likelihood or probability values
 * \param n    (in)  length of array
 * \return 1-indexed class label (tissue class), 1 to n
 */
unsigned char MaxArg(double *val, unsigned char n)
{
    double maximum;
    unsigned char i, index;

    maximum = val[0];
    index = 1;

    for (i = 1; i < n; i++)
    {
        if (val[i] > maximum)
        {
            index = i + 1;
            maximum = val[i];
        }
    }
    return (index);
}

/* Normalize values to an overall sum of 1 */
/**
 * \brief Scale array values to sum to 1.0 (probability normalization).
 *
 * Divides each element by the total sum, converting a set of values
 * (e.g., likelihood or probability) into a normalized distribution.
 * Handles zero-sum cases gracefully to avoid division by zero.
 * In-place modification: input array is overwritten with normalized results.
 *
 * \param val  (in/out) array of values to normalize; modified in-place
 * \param n    (in)  length of array
 */
void Normalize(double *val, char n)
{
    double sum_val = 0.0;
    int i;

    for (i = 0; i < n; i++)
        sum_val += val[i];

    if (fabs(sum_val) > TINY)
    { /* To avoid divisions by zero */
        for (i = 0; i < n; i++)
        {
            val[i] /= sum_val;
        }
    }
}

/* Compute initial PVE labeling based on marginalized likelihood for Amap */
static void ComputeInitialPveLabelSub(float *src, unsigned char *label, unsigned char *prob, struct point *r, int n_pure_classes, int sub, int *dims)
{
    int x, y, z, z_area, y_dims, index, label_value;
    int i, ix, iy, iz, ind, ind2, nix, niy, niz, narea, nvol;
    int area, vol, any;
    double val, sub_1, mean[MAX_NC], var[MAX_NC], d_pve[MAX_NC];
    double gs[MAX_NC], gss[MAX_NC];
    long gn[MAX_NC];

    area = dims[0] * dims[1];
    vol = area * dims[2];

    /* A grid point without a level for a class leaves the values of the voxel
       before in place.  Before the scan has met the first grid point with a
       level, that is the level of the class over the whole volume.  It used
       to be 0, which stood for "no level" and gave the class the likelihood
       HUGE: copied from the energy in EstimateSegmentation(), where the
       smallest value wins, to a place where the largest one does.  Every
       voxel scanned before the first level of a class therefore became that
       class or its mixture, e.g. CSF became a GM/WM mixture wherever the first
       lattice windows in raster order held fewer than AMAP_MIN_VOXELS + 1
       white matter voxels. */
    for (i = 0; i < MAX_NC; i++)
    {
        mean[i] = var[i] = 0.0;
        gs[i] = gss[i] = 0.0;
        gn[i] = 0;
    }
    for (index = 0; index < vol; index++)
    {
        label_value = (int)label[index];
        if (label_value < 1 || label_value > n_pure_classes)
            continue;
        val = (double)src[index];
        gn[label_value - 1]++;
        gs[label_value - 1] += val;
        gss[label_value - 1] += val * val;
    }
    for (i = 0; i < n_pure_classes; i++)
    {
        double vmin;

        if (gn[i] < 1)
            continue;
        mean[i * 2] = gs[i] / gn[i];
        if (gn[i] > 1)
            var[i * 2] = (gss[i] - gn[i] * SQR(mean[i * 2])) / (gn[i] - 1);
        vmin = AMAP_MIN_REL_VAR * SQR(mean[i * 2]);
        if (vmin < 2.0 * TINY)
            vmin = 2.0 * TINY;
        if (!(var[i * 2] > vmin))
            var[i * 2] = vmin;
    }

    /* find grid point conversion factor */
    sub_1 = 1.0 / ((double)sub);

    /* define grid dimensions */
    nix = (int)ceil((dims[0] - 1) / ((double)sub)) + 1;
    niy = (int)ceil((dims[1] - 1) / ((double)sub)) + 1;
    niz = (int)ceil((dims[2] - 1) / ((double)sub)) + 1;

    narea = nix * niy;
    nvol = nix * niy * niz;

    /* loop over image points.  No neighbour is read, so the outermost layer
       of the volume is classified like every other voxel: it used to keep its
       three-class code, which Pve5() then read as a five-class one (white
       matter 3 as grey matter, grey matter 2 as a GM/CSF mixture). */
    for (z = 0; z < dims[2]; z++)
    {
        z_area = z * area;
        for (y = 0; y < dims[1]; y++)
        {
            y_dims = y * dims[0];
            for (x = 0; x < dims[0]; x++)
            {

                index = x + y_dims + z_area;
                label_value = (int)label[index];
                if (label_value == 0)
                    continue;
                val = (double)src[index];

                /* find the interpolation factors */
                ix = (int)(sub_1 * x), iy = (int)(sub_1 * y), iz = (int)(sub_1 * z);
                ind = iz * narea + iy * nix + ix;

                for (i = 0; i < n_pure_classes; i++)
                {
                    ind2 = (i * nvol) + ind;
                    if (r[ind2].mean > 0.0)
                    {
                        mean[i * 2] = r[ind2].mean;
                        var[i * 2] = r[ind2].var;
                    }
                }

                if (fabs(mean[CSFLABEL - 1]) > TINY)
                {
                    d_pve[CSFLABEL - 1] = ComputeGaussianLikelihood(val, mean[CSFLABEL - 1], var[CSFLABEL - 1]);
                }
                else
                    d_pve[CSFLABEL - 1] = 0.0;

                if (fabs(mean[GMLABEL - 1]) > TINY)
                {
                    d_pve[GMLABEL - 1] = ComputeGaussianLikelihood(val, mean[GMLABEL - 1], var[GMLABEL - 1]);
                }
                else
                    d_pve[GMLABEL - 1] = 0.0;

                if (fabs(mean[WMLABEL - 1]) > TINY)
                {
                    d_pve[WMLABEL - 1] = ComputeGaussianLikelihood(val, mean[WMLABEL - 1], var[WMLABEL - 1]);
                }
                else
                    d_pve[WMLABEL - 1] = 0.0;

                if ((fabs(mean[WMLABEL - 1]) > TINY) && (fabs(mean[GMLABEL - 1]) > TINY))
                {
                    d_pve[WMGMLABEL - 1] = ComputeMarginalizedLikelihood(val, mean[WMLABEL - 1], mean[GMLABEL - 1],
                                                                         var[WMLABEL - 1], var[GMLABEL - 1], 100);
                }
                else
                    d_pve[WMGMLABEL - 1] = 0.0;

                if ((fabs(mean[CSFLABEL - 1]) > TINY) && (fabs(mean[GMLABEL - 1]) > TINY))
                {
                    d_pve[GMCSFLABEL - 1] = ComputeMarginalizedLikelihood(val, mean[GMLABEL - 1], mean[CSFLABEL - 1],
                                                                          var[GMLABEL - 1], var[CSFLABEL - 1], 100);
                }
                else
                    d_pve[GMCSFLABEL - 1] = 0.0;

                /* No class explains the value: far outside the tissues all
                   five likelihoods underflow to 0, and the first class, CSF,
                   used to win.  The voxel gets the pure tissue whose level is
                   nearest.  The class the EM gave it is no help: out there
                   the widest Gaussian has the lowest energy, which is CSF
                   again for a voxel far brighter than white matter. */
                any = 0;
                for (i = 0; i < n_pure_classes + 2; i++)
                {
                    if (d_pve[i] > 0.0)
                        any = 1;
                    else
                        d_pve[i] = 0.0;
                }
                if (!any)
                {
                    int nearest = label_value - 1;
                    double dist, dist_min = HUGE;

                    for (i = 0; i < n_pure_classes; i++)
                    {
                        if (!(fabs(mean[i * 2]) > TINY))
                            continue;
                        dist = fabs(val - mean[i * 2]);
                        if (dist < dist_min)
                        {
                            dist_min = dist;
                            nearest = i;
                        }
                    }
                    d_pve[2 * nearest] = 1.0;
                }

                Normalize(d_pve, n_pure_classes + 2);

                for (i = 0; i < n_pure_classes + 2; i++)
                    prob[(vol * i) + index] = (unsigned char)ROUND(255.0 * d_pve[i]);

                label[index] = (unsigned char)MaxArg(d_pve, n_pure_classes + 2);
            }
        }
    }
}

/**
 * \brief Local Potts prior for one voxel.
 *
 * Accumulates the Potts exponent over the 3x3x3 neighbourhood and turns it
 * into the prior probability of each label; every neighbour contributes with
 * the inverse of its physical distance.
 *
 * \param mrf_probability  (out) [n_classes] prior probability per label
 * \param exponent         (out) [n_classes] scratch for the Potts exponent
 * \param label            (in)  hard label volume
 * \param x                (in)  voxel coordinate
 * \param y                (in)  voxel coordinate
 * \param z                (in)  voxel coordinate
 * \param dims             (in)  {nx, ny, nz}
 * \param n_classes        (in)  number of labels
 * \param beta             (in)  Potts strength for this voxel
 * \param voxelsize_squared (in) normalized squared voxel sizes
 * \param class_weights    (in)  per-class weights, or NULL for uniform
 */
static void ComputeMrfProbability(double *mrf_probability, double *exponent, unsigned char *label, int x, int y, int z, int *dims,
                           int n_classes, double beta, double *voxelsize_squared,
                           const double *class_weights)
{
    int i, j, k;
    unsigned char label1, label2;
    double distance;
    int similarity_value;
    int same = -2;
    int similar = -1;
    int different = 1;

    /* To determine if it's possible to get out of image limits.
         If not true (as it usually is) this saves the trouble calculating this 27 times */
    for (label1 = 0; label1 < n_classes; label1++)
        exponent[label1] = 0;

    for (i = -1; i < 2; i++)
        for (j = -1; j < 2; j++)
            for (k = -1; k < 2; k++)
                if (i != 0 || j != 0 || k != 0)
                {
                    label2 = label[(x + i) + dims[0] * (y + j) + dims[0] * dims[1] * (z + k)];

                    for (label1 = 1; label1 < n_classes + 1; label1++)
                    {
                        double class_weight = 1.0;
                        if (class_weights)
                            class_weight = class_weights[label1 - 1];
                        if (class_weight < 0.0)
                            class_weight = 0.0;
                        if (label1 == label2)
                            similarity_value = same;
                        else if (abs(label1 - label2) < 2)
                            similarity_value = similar;
                        else
                            similarity_value = different;

                        distance = sqrt(voxelsize_squared[0] * abs(i) + voxelsize_squared[1] * abs(j) + voxelsize_squared[2] * abs(k));

                        exponent[label1 - 1] += (class_weight * (double)similarity_value) / distance;
                    }
                }

    for (label1 = 0; label1 < n_classes; label1++)
        mrf_probability[label1] = exp(-(beta * exponent[label1]));
}

/**
 * \brief Iterated conditional modes for the Potts MRF prior.
 *
 * \param prob          (in)     soft tissue probability maps
 * \param label         (in/out) hard labels, updated in place
 * \param n_classes     (in)     number of labels
 * \param dims          (in)     {nx, ny, nz}
 * \param beta          (in)     global Potts strength
 * \param iterations    (in)     maximum number of sweeps
 * \param voxelsize     (in)     voxel dimensions in mm
 * \param verbose       (in)     1 to print progress
 * \param class_weights (in)     per-class weights, or NULL for uniform
 */
static void ICM(unsigned char *prob, unsigned char *label, int n_classes, int *dims, double beta, int iterations,
         double *voxelsize, int verbose, const double *class_weights)
{

    int i, iter, x, y, z, z_area, y_dims, index, sum_voxel;
    long area, vol;
    double rel_changed, mrf_probability[MAX_NC], voxelsize_squared[3];
    double exponent[MAX_NC], sum_voxelsize = 0.0;
    unsigned char new_label;

    area = dims[0] * dims[1];
    vol = area * dims[2];

    /* normalize voxelsize to a sum of 3 and calculate its squared value */
    for (i = 0; i < 3; i++)
        sum_voxelsize += voxelsize[i];
    for (i = 0; i < 3; i++)
        voxelsize_squared[i] = SQR(3.0 * voxelsize[i] / sum_voxelsize);

    for (iter = 0; iter < iterations; iter++)
    {
        sum_voxel = 0;
        rel_changed = 0.0;

        /* loop over image points */
        for (z = 1; z < dims[2] - 1; z++)
        {
            z_area = z * area;
            for (y = 1; y < dims[1] - 1; y++)
            {
                y_dims = y * dims[0];
                for (x = 1; x < dims[0] - 1; x++)
                {

                    index = x + y_dims + z_area;
                    if (label[index] == 0)
                        continue;

                    sum_voxel++;

                    ComputeMrfProbability(mrf_probability, exponent, label, x, y, z, dims, n_classes, beta,
                                          voxelsize_squared, class_weights);

                    for (i = 0; i < n_classes; i++)
                        mrf_probability[i] *= (double)prob[index + i * vol];

                    new_label = (unsigned char)MaxArg(mrf_probability, n_classes);
                    if (new_label != label[index])
                    {
                        rel_changed += 1.0;
                        label[index] = new_label;
                    }
                }
            }
        }

        rel_changed /= (double)sum_voxel;
#if !defined(_WIN32) && !defined(_WIN64)
        if (verbose)
        {
            printf("ICM: %d relative change: %2.4f\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b", iter + 1, 100.0 * rel_changed);
            fflush(stdout);
        }
#endif
        if (rel_changed < TH_CHANGE)
            break;
    }
    if (verbose)
        printf("\n");
}

static void EstimateSegmentation(float *src, unsigned char *label, unsigned char *prob,
                          struct point *r, struct point *r_large, double *mean, double *var, int n_classes,
                          int niters, int sub, int sub_large, int *dims, double *voxelsize, double *thresh,
                          double *beta, int verbose, int use_median)
{
    int i;
    int area, narea, nvol, narea_large, nvol_large, vol, z_area, y_dims, index, ind;
    double sub_1, sub_1_large, dmin, val, sum_voxelsize = 0.0;
    double d[MAX_NC], alpha[MAX_NC], log_alpha[MAX_NC], log_var[MAX_NC], exponent[MAX_NC];
    double pvalue[MAX_NC], mrf_probability[MAX_NC], voxelsize_squared[3], psum;
    int nix, niy, niz, nix_large, niy_large, niz_large, iters, count_change;
    int x, y, z, label_value, xBG;
    int ix, iy, iz, ix_large, iy_large, iz_large, ind2, ind2_large, replace = 1;
    double ll, ll_old, change_ll;

    /* minimum number of voxels per class that is required for the defined sub-size */
    int min_n = 20;

    MrfPrior(label, n_classes, alpha, beta, 0, dims, verbose);

    area = dims[0] * dims[1];
    vol = area * dims[2];

    /* find grid point conversion factor */
    sub_1 = 1.0 / ((double)sub);
    sub_1_large = 1.0 / ((double)sub_large);

    /* define grid dimensions */
    nix = (int)ceil((dims[0] - 1) / ((double)sub)) + 1;
    niy = (int)ceil((dims[1] - 1) / ((double)sub)) + 1;
    niz = (int)ceil((dims[2] - 1) / ((double)sub)) + 1;

    nix_large = (int)ceil((dims[0] - 1) / ((double)sub_large)) + 1;
    niy_large = (int)ceil((dims[1] - 1) / ((double)sub_large)) + 1;
    niz_large = (int)ceil((dims[2] - 1) / ((double)sub_large)) + 1;

    narea = nix * niy;
    nvol = nix * niy * niz;
    narea_large = nix_large * niy_large;
    nvol_large = nix_large * niy_large * niz_large;

    for (i = 0; i < n_classes; i++)
        log_alpha[i] = log(alpha[i]);

    /* a class without a level has neither of these set below */
    for (i = 0; i < MAX_NC; i++)
        log_var[i] = pvalue[i] = 0.0;

    /* normalize voxelsize to a sum of 3 and calculate its squared value */
    for (i = 0; i < 3; i++)
        sum_voxelsize += voxelsize[i];
    for (i = 0; i < 3; i++)
        voxelsize_squared[i] = SQR(3.0 * voxelsize[i] / sum_voxelsize);

    ll_old = HUGE;
    count_change = 0;

    for (iters = 0; iters < niters; iters++)
    {

        ll = 0.0;

        /* get means for grid points */
        GetMeansVariances(src, label, n_classes, r, sub, dims, thresh, use_median);
        if (r_large && sub_large != sub)
            GetMeansVariances(src, label, n_classes, r_large, sub_large, dims, thresh, use_median);

        /* loop over image points; the outermost layer of the volume too,
           since no neighbour is read here */
        for (z = 0; z < dims[2]; z++)
        {
            z_area = z * area;
            for (y = 0; y < dims[1]; y++)
            {
                y_dims = y * dims[0];
                for (x = 0; x < dims[0]; x++)
                {

                    index = x + y_dims + z_area;
                    label_value = (int)label[index];
                    if (label_value < 1)
                        continue;
                    val = (double)src[index];

                    /* find the interpolation factors */
                    ix = (int)(sub_1 * x);
                    iy = (int)(sub_1 * y);
                    iz = (int)(sub_1 * z);
                    ind = iz * narea + iy * nix + ix;

                    ix_large = (int)(sub_1_large * x);
                    iy_large = (int)(sub_1_large * y);
                    iz_large = (int)(sub_1_large * z);
                    ind2_large = iz_large * narea_large + iy_large * nix_large + ix_large;

                    for (i = 0; i < n_classes; i++)
                    {
                        ind2 = (i * nvol) + ind;
                        if ((r[ind2].mean > TINY) && (r[ind2].n >= min_n))
                        {
                            mean[i] = r[ind2].mean;
                            var[i] = r[ind2].var;
                        }
                        else if (r_large && sub_large != sub)
                        {
                            int ind_large = (i * nvol_large) + ind2_large;
                            if ((r_large[ind_large].mean > TINY) && (r_large[ind_large].n >= min_n))
                            {
                                mean[i] = r_large[ind_large].mean;
                                var[i] = r_large[ind_large].var;
                            }
                        }

                        if (var[i] > TINY)
                            log_var[i] = log(var[i]);
                    }

                    /* compute energy at each point */
                    dmin = HUGE;
                    xBG = 1;
                    psum = 0.0;

                    for (i = 0; i < n_classes; i++)
                    {
                        if (fabs(mean[i]) > TINY)
                        {

                            d[i] = 0.5 * (SQR(val - mean[i]) / var[i] + log_var[i]) - log_alpha[i];
                            pvalue[i] = exp(-d[i]) / SQRT2PI;
                            psum += pvalue[i];
                        }
                        else
                        {
                            d[i] = HUGE;
                            pvalue[i] = 0.0;
                        }

                        if (d[i] < dmin)
                        {
                            dmin = d[i];
                            xBG = i;
                        }
                    }

                    /* scale p-values to a sum of 1 */
                    if (psum > TINY)
                    {
                        for (i = 0; i < n_classes; i++)
                            pvalue[i] /= psum;
                        ll -= log(psum);
                    }
                    else
                        for (i = 0; i < n_classes; i++)
                            pvalue[i] = 0.0;

                    for (i = 0; i < n_classes; i++)
                        prob[(vol * i) + index] = (unsigned char)ROUND(255 * pvalue[i]);

                    /* if the class has changed modify the label */
                    if (xBG + 1 != label_value)
                        label[index] = (unsigned char)(xBG + 1);
                }
            }
        }

        ll /= (double)vol;
        change_ll = (ll_old - ll) / fabs(ll);

        /* break if log-likelihood has not changed significantly two iterations */
        if (change_ll < TH_CHANGE)
            count_change++;
        if ((count_change > 2) && (iters > 5))
            break;

#if !defined(_WIN32) && !defined(_WIN64)
        if (verbose)
        {
            printf("iters:%3d log-likelihood: %7.5f\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b", iters + 1, ll);
            fflush(stdout);
        }
#endif
        ll_old = ll;
    }

    if (verbose)
    {
        printf("\nFinal Mean*Std: ");
        for (i = 0; i < n_classes; i++)
            printf("%.3f*%.3f    ", mean[i], sqrt(var[i]));
        printf("\n");
    }
}

/**
 * \brief Report a class that no voxel has.
 *
 * \param label     (in) labels, 0 for background
 * \param n_classes (in) number of classes
 * \param vol       (in) number of voxels
 * \return 1 (and a message on stderr) if a class 1..n_classes has no voxel,
 *         0 otherwise
 */
static int
amap_empty_class(const unsigned char *label, int n_classes, int vol)
{
    int n[MAX_NC + 1], i, j;

    for (j = 0; j <= MAX_NC; j++)
        n[j] = 0;
    for (i = 0; i < vol; i++)
    {
        if (label[i] <= MAX_NC)
            n[label[i]]++;
    }
    for (j = 1; j <= n_classes; j++)
    {
        if (n[j] == 0)
        {
            fprintf(stderr, "Amap: tissue class %d lost all its voxels during the estimation.\n",
                    j);
            return 1;
        }
    }
    return 0;
}

/**
 * \brief Adaptive maximum a posteriori (AMAP) tissue classification.
 *
 * Starting from an initial segmentation, the means and variances of the
 * classes are estimated on a lattice of sub mm (a class needs more than
 * AMAP_MIN_VOXELS voxels around a lattice point to have a level there), and
 * every labelled voxel gets the class with the lowest energy under the levels
 * of its lattice point; both in turn, for at most niters iterations.  With
 * pve the three classes are then split into five by the marginalised
 * likelihood of the mixtures GM/CSF and WM/GM.  With an MRF weight a Potts
 * prior is applied by ICM at the end.
 *
 * Background (label 0) stays background.  Every labelled voxel is classified,
 * also in the outermost layer of the volume; only the MRF prior, which reads
 * the neighbours, leaves that layer as the steps before it left it.
 *
 * Where a lattice point has no level for a class, the level of the voxel
 * visited before is used, and before the first one that of the class over
 * the whole volume.  A class of one intensity gets a variance of
 * AMAP_MIN_REL_VAR times its squared mean.
 *
 * \param src              (in)  intensity image.  It must be finite in every
 *                               labelled voxel and the tissues must have
 *                               positive intensities: a local class mean
 *                               that is not above 0 stands for "no level
 *                               here".
 * \param label            (in/out) on input the initial segmentation: 0 for
 *                               background, 1..n_classes for the tissues
 *                               (1 CSF, 2 GM, 3 WM), each with at least one
 *                               voxel.  On output the classification: the
 *                               same codes without pve; with pve the five
 *                               codes CSFLABEL 1, GMCSFLABEL 2, GMLABEL 3,
 *                               WMGMLABEL 4, WMLABEL 5, which Pve5() turns
 *                               into fractions.
 * \param prob             (out) class maps, 0..255: n_classes volumes without
 *                               pve, FIVE volumes (5 * nvol bytes) with pve,
 *                               whatever n_classes is.  Only voxels with a
 *                               label are written.
 * \param mean             (out) class means: n_classes values without pve,
 *                               FIVE with pve, indexed by code - 1 (CSF, GM
 *                               and WM in [0], [2] and [4]).  What it holds
 *                               on entry is not used.
 * \param n_classes        (in)  number of classes in label: 2 to 5, and 3
 *                               with pve
 * \param niters           (in)  upper limit of EM iterations, at least 1; the
 *                               loop has a stop rule of its own
 * \param sub              (in)  spacing in mm of the lattice on which the
 *                               local means and variances of the classes are
 *                               estimated; turned into voxels with the mean
 *                               voxel size, at least one
 * \param dims             (in)  array [nx, ny, nz] volume dimensions; the
 *                               volume may hold INT_MAX / 5 voxels at most
 * \param pve              (in)  1 for partial volume estimation (five codes),
 *                               0 to skip
 * \param weight_MRF       (in)  weight of the MRF prior: the beta of
 *                               MrfPrior() times this; 0 for no prior.  The
 *                               prior is also left out, with a message, if
 *                               no beta can be estimated from the labels.
 * \param voxelsize        (in)  array [dx, dy, dz] voxel dimensions in mm, > 0
 * \param niters_ICM       (in)  upper limit of ICM sweeps for the MRF prior,
 *                               which runs once, after the EM (with pve: on
 *                               the five codes)
 * \param verbose          (in)  1 to print progress, 0 for silent
 * \param use_median       (in)  1 to use the median as the local level of a
 *                               class, 0 for the mean
 * \param mrf_class_weights (in) per-class MRF weights, n_classes values (five
 *                               with pve), or NULL for uniform
 * \param use_multistep    (in)  1: a first pass on a lattice of a quarter of
 *                               the spacing, then the pass with sub; 0: the
 *                               latter only
 * \return 0 on success.  -1 for input it cannot work with: invalid arguments,
 *         a class count that is not supported, a label above it, a class
 *         without voxels, an intensity that is not finite in a labelled voxel,
 *         a class whose mean intensity is not positive, too many voxels.  -2
 *         if a class lost all its voxels during the estimation, or the
 *         partial volume estimate left none of a pure tissue (label, prob and
 *         mean are modified then and must not be used).  A message on stderr
 *         says which.
 */
int Amap(float *src, unsigned char *label, unsigned char *prob, double *mean,
         int n_classes, int niters, int sub, int *dims, int pve, double weight_MRF,
         double *voxelsize, int niters_ICM, int verbose,
         int use_median, const double *mrf_class_weights, int use_multistep)
{
    int i, nix, niy, niz;
    int area, nvol, vol;
    int n[MAX_NC], j;
    double var[MAX_NC], mean_voxelsize;
    double thresh[2], beta[1];
    double sum[MAX_NC];
    struct point *r = NULL;
    struct point *r_large = NULL;
    int sub_large;
    int sub_steps[2];
    int n_steps = 0;
    double class_weights[MAX_NC];

    if (!src || !label || !prob || !mean || !dims || !voxelsize || dims[0] < 1 ||
        dims[1] < 1 || dims[2] < 1)
    {
        fprintf(stderr, "Amap: invalid arguments.\n");
        return -1;
    }
    /* voxels and class maps are indexed with int: five volumes of prob have
       to fit */
    if ((double)dims[0] * (double)dims[1] * (double)dims[2] > (double)(INT_MAX / 5))
    {
        fprintf(stderr, "Amap: %dx%dx%d voxels are more than the %d it can index.\n",
                dims[0], dims[1], dims[2], INT_MAX / 5);
        return -1;
    }
    if (niters < 1)
    {
        fprintf(stderr, "Amap: at least one iteration is needed.\n");
        return -1;
    }
    if (!(voxelsize[0] > 0.0) || !(voxelsize[1] > 0.0) || !(voxelsize[2] > 0.0) ||
        !isfinite(voxelsize[0] + voxelsize[1] + voxelsize[2]))
    {
        fprintf(stderr, "Amap: the voxel sizes must be positive.\n");
        return -1;
    }

    area = dims[0] * dims[1];
    vol = area * dims[2];

    /* No intensity limits for the local class statistics: the label map says
       which voxels count.  The bounds used to be read without ever being set. */
    thresh[0] = -HUGE;
    thresh[1] = HUGE;

    /* Labels index per-class arrays and the MRF tables directly, and an empty
       class has no mean to start from, so check the input before anything is
       indexed by it.  The MRF tables hold four neighbour classes (at most 5
       classes), and the partial-volume model is built from CSF, GM and WM. */
    if (n_classes < 2 || n_classes > MAX_NC - 1 || (pve && n_classes != 3))
    {
        fprintf(stderr, "Amap: %d tissue classes are not supported (%s).\n",
                n_classes, pve ? "partial-volume estimation needs 3" : "2..5");
        return -1;
    }
    for (j = 0; j < MAX_NC; j++)
    {
        n[j] = 0;
        sum[j] = 0.0;
        var[j] = 0.0;
    }
    for (i = 0; i < vol; i++)
    {
        if (label[i] > n_classes)
        {
            fprintf(stderr, "Amap: label %d exceeds the %d tissue classes.\n",
                    label[i], n_classes);
            return -1;
        }
        if (label[i] > 0)
        {
            /* one such value makes the sums of its lattice windows, and with
               them the levels of its class there, NaN or Inf */
            if (!isfinite(src[i]))
            {
                fprintf(stderr, "Amap: the image is not finite in a labelled voxel.\n");
                return -1;
            }
            n[label[i] - 1]++;
            sum[label[i] - 1] += (double)src[i];
        }
    }
    for (j = 0; j < n_classes; j++)
    {
        if (n[j] == 0)
        {
            fprintf(stderr, "Amap: tissue class %d has no voxels in the label image.\n",
                    j + 1);
            return -1;
        }
        /* a local mean that is not positive stands for "no level here" */
        if (!(sum[j] > 0.0))
        {
            fprintf(stderr, "Amap: the mean intensity of tissue class %d is not positive.\n",
                    j + 1);
            return -1;
        }
    }
    /* the levels are estimated here; what the caller left in mean[] would
       pass for a level of the first voxels */
    for (j = 0; j < n_classes; j++)
        mean[j] = 0.0;

    /* we have to make sub independent from voxel size */
    mean_voxelsize = (voxelsize[0] + voxelsize[1] + voxelsize[2]) / 3.0;
    sub = ROUND((double)sub / mean_voxelsize);
    if (sub < 1)
        sub = 1;

    /* ICM is not needed if we skip MRF approach */
    if (weight_MRF == 0)
        niters_ICM = 0;

    if (use_multistep)
    {
        int max_dim = MAX(dims[0], MAX(dims[1], dims[2]));
        int s1 = MAX(1, sub / 4);
        int s2 = sub;
        if (s1 > max_dim)
            s1 = max_dim;
        if (s2 > max_dim)
            s2 = max_dim;

        sub_steps[n_steps++] = s1;
        if (s2 != s1)
            sub_steps[n_steps++] = s2;
    }
    else
    {
        /* a lattice wider than the volume has two points per axis either way,
           but its accumulators grow with sub^3 */
        int max_dim = MAX(dims[0], MAX(dims[1], dims[2]));

        sub_steps[n_steps++] = MIN(sub, max_dim);
    }

    /* run multi-step schedule: small -> large */
    for (i = 0; i < n_steps; i++)
    {
        int step_sub = sub_steps[i];
        int step_sub_large;
        int nix_l, niy_l, niz_l, nvol_l;

        nix = (int)ceil((dims[0] - 1) / ((double)step_sub)) + 1;
        niy = (int)ceil((dims[1] - 1) / ((double)step_sub)) + 1;
        niz = (int)ceil((dims[2] - 1) / ((double)step_sub)) + 1;
        nvol = nix * niy * niz;

        r = (struct point *)malloc(sizeof(struct point) * MAX_NC * nvol);
        if (r == NULL)
        {
            printf("Memory allocation error\n");
            exit(EXIT_FAILURE);
        }

        step_sub_large = step_sub * 2;
        if (step_sub_large < step_sub + 1)
            step_sub_large = step_sub + 1;
        step_sub_large = MIN(step_sub_large, MAX(dims[0], MAX(dims[1], dims[2])));
        sub_large = step_sub_large;

        nix_l = (int)ceil((dims[0] - 1) / ((double)sub_large)) + 1;
        niy_l = (int)ceil((dims[1] - 1) / ((double)sub_large)) + 1;
        niz_l = (int)ceil((dims[2] - 1) / ((double)sub_large)) + 1;
        nvol_l = nix_l * niy_l * niz_l;

        r_large = (struct point *)malloc(sizeof(struct point) * MAX_NC * nvol_l);
        if (r_large == NULL)
        {
            printf("Memory allocation error\n");
            exit(EXIT_FAILURE);
        }

        if (verbose)
            printf("Amap sub-step %d/%d: sub=%d\n", i + 1, n_steps, step_sub);

        EstimateSegmentation(src, label, prob, r, r_large, mean, var, n_classes, niters,
                             step_sub, sub_large, dims, voxelsize, thresh, beta, verbose, use_median);

        /* A class that has lost all its voxels has no level any more, and what
           follows would hand its voxels to the classes beside it without a
           word. */
        if (amap_empty_class(label, n_classes, vol))
        {
            free(r);
            free(r_large);
            return -2;
        }

        if (i < n_steps - 1)
        {
            free(r);
            free(r_large);
            r = NULL;
            r_large = NULL;
        }
        else
        {
            sub = step_sub;
        }
    }

    /* Use marginalized likelihood to estimate initial 5 classes */
    if (pve)
    {
        ComputeInitialPveLabelSub(src, label, prob, r, n_classes, sub, dims);
        n_classes = 5;

        /* recalculate means for pure and mixed classes */
        for (j = 0; j < n_classes; j++)
        {
            n[j] = 0;
            mean[j] = 0.0;
        }
        for (i = 0; i < vol; i++)
        {
            if (label[i] == 0)
                continue;
            n[label[i] - 1]++;
            mean[label[i] - 1] += (double)src[i];
        }
        for (j = 0; j < n_classes; j++)
            if (n[j] > 0)
                mean[j] /= n[j];
        /* Pve5() computes the fractions of a mixed voxel from the means of
           the pure tissues on either side: without one of them there is
           nothing to compute them from */
        for (j = 0; j < n_classes; j += 2)
        {
            if (n[j] == 0)
            {
                fprintf(stderr, "Amap: the partial volume estimate left no voxel of pure "
                                "tissue class %d.\n", j / 2 + 1);
                free(r);
                if (r_large)
                    free(r_large);
                return -2;
            }
        }
        /* a mixed class nobody fell into lies between its pure neighbours */
        for (j = 1; j < n_classes - 1; j++)
            if (n[j] == 0)
                mean[j] = 0.5 * (mean[j - 1] + mean[j + 1]);
    }

    /* use much smaller beta for if no pve is selected */
    if (!pve)
        beta[0] /= 20.0;

    /* Iterative Conditional Mode (run after PVE initialization).  Without a
       usable beta (see MrfPrior()) the prior would not smooth but wipe the
       labels, so it is left out. */
    if ((niters_ICM > 0) && (weight_MRF > 0.0) && (!isfinite(beta[0]) || !(beta[0] > 0.0)))
    {
        fprintf(stderr, "Amap: no MRF weight could be estimated from the labels (beta %g): "
                        "the MRF prior is skipped.\n", beta[0]);
    }
    else if ((niters_ICM > 0) && (weight_MRF > 0.0))
    {
        for (i = 0; i < MAX_NC; i++)
            class_weights[i] = 1.0;
        if (mrf_class_weights)
        {
            for (i = 0; i < n_classes; i++)
                class_weights[i] = mrf_class_weights[i];
        }

        beta[0] *= weight_MRF;
        if (verbose)
            printf("Weighted MRF beta %3.3f\n", beta[0]);
        ICM(prob, label, n_classes, dims, beta[0], niters_ICM, voxelsize, verbose,
            class_weights);
    }

    free(r);
    if (r_large)
        free(r_large);

    return 0;
}

