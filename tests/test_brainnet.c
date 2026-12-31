#include "minunit.h"
#include "../Lib/CAT_BrainNet.c" /* its static functions are tested too */
#include "CAT_Segment.h"

#include <stdio.h>

#include "useg_phantom.h"
#include "segment_call.h"

/* T1Prep's own code on the same heads with the same stand-in networks:
   printed by tests/brainnet_reference/make_reference.py. */
static const struct
{
    int dims[3];       /* in RAS order */
    const char *codes; /* where the storage axes run to */
    int brain;         /* voxels of the mask */
    unsigned int mask, prob; /* checksums in storage order */
} REFERENCE[] = {
    {{61, 97, 83}, "RAS", 61329, 0x3479018eu, 0xf5ea626bu},
    {{110, 128, 96}, "PIL", 168685, 0xcffc8b5eu, 0xe0e2ded4u},
    {{83, 70, 103}, "LSA", 74646, 0x9465a7dbu, 0x90f00939u}
};

/* The box of a block of head, where the centre or the size ends in .5. */
static const struct
{
    int block[3][2]; /* first and last plane on the grid of the box network */
    int dims[3];     /* of the image */
    int start[3], bdims[3];
} BOXES[] = {
    {{{10, 100}, {21, 97}, {33, 118}}, {64, 64, 64}, {0, 7, 12}, {55, 46, 52}},
    {{{3, 90}, {40, 80}, {50, 61}}, {192, 160, 224}, {0, 45, 85}, {149, 62, 25}},
    {{{0, 127}, {1, 126}, {20, 101}}, {176, 256, 240}, {0, 0, 22}, {176, 256, 184}}
};

/* What torch's "nearest-exact" takes where double precision takes the next
   voxel: sizes in and out, output voxel, input voxel. */
static const int NEAREST[][4] = {
    {256, 159, 79, 127},
    {256, 189, 94, 127},
    {256, 206, 51, 64},
    {256, 206, 154, 192},
    {256, 245, 122, 127}
};

/* Voxels of T1Prep's label map of the head on its working grid, with the
   stand-in networks of the segmentation: right, anterior, superior, label. */
static const struct
{
    int x, y, z;
    float label;
} LABEL[] = {
    {247, 187, 193, 3.198740f},
    {203, 56, 173, 1.000000f},
    {179, 351, 219, 1.100045f},
    {134, 307, 217, 2.591631f},
    {142, 178, 78, 1.000000f},
    {75, 189, 158, 1.000000f},
    {87, 299, 195, 0.981832f},
    {63, 125, 201, 0.933083f},
    {114, 236, 223, 3.279112f},
    {238, 238, 203, 3.233292f},
    {205, 164, 107, 3.346668f},
    {264, 145, 229, 1.000000f},
    {178, 233, 145, 3.463000f},
    {197, 170, 192, 3.417136f},
    {285, 253, 251, 0.905261f},
    {220, 307, 139, 1.000000f},
    {202, 103, 166, 3.316209f},
    {185, 302, 147, 3.560000f},
    {188, 289, 183, 3.510194f},
    {271, 187, 170, 3.170000f},
    {136, 179, 82, 1.000000f},
    {239, 140, 293, 0.766305f},
    {209, 182, 292, 1.000000f},
    {50, 212, 203, 0.951912f},
    {169, 205, 169, 3.454000f},
    {203, 225, 186, 1.000000f},
    {0, 200, 100, 0.000000f},
    {1, 15, 0, 0.000000f},
    {338, 410, 338, 0.000000f}
};

/* T1Prep's scaling of (i - 100)^2 / 1000, i from 0 to 4999. */
static const struct
{
    int i;
    float value;
} INTENSITY[] = {
    {0, 0.0004138f},
    {100, -0.0000071f},
    {101, -0.0000071f},
    {1000, 0.0340898f},
    {4000, 0.6402575f},
    {4870, 0.9577756f},
    {4880, 0.9617957f},
    {4999, 1.0044420f}
};

/* =========================================================================
 * Stand-in networks
 * ========================================================================= */

typedef struct
{
    int calls;       /* how often a network ran */
    int fail;        /* the call that fails, from 1 */
    int blind;       /* the box network sees no head */
    int wrong;       /* a name or a dimension was not the expected one */
    float corner[3]; /* what the box network sees near the superior, the
                        anterior and the right end of the image */
} stand_in;

/* Both networks give their input, scaled to 0..1, as their second channel, the
   box network whether it exceeds 0.3. */
static int
run_stand_in(void *ctx, const char *name, const int idims[4], const float *in,
             const int odims[4], float *out)
{
    stand_in *s = (stand_in *)ctx;
    const int box = !strcmp(name, "brain_extraction_bbox_model"), size = box ? 128 : 256;
    const size_t n = (size_t)size * size * size;
    float lo = in[0], hi = in[0];
    size_t i;
    int a;

    s->calls++;
    if (!box && strcmp(name, "brain_extraction_model"))
        s->wrong++;
    for (a = 1; a < 4; a++)
        s->wrong += (idims[a] != size) + (odims[a] != size);
    s->wrong += (idims[0] != 1) + (odims[0] != 2);
    if (s->wrong || s->calls == s->fail)
        return 1;
    for (i = 0; i < n; i++)
    {
        lo = (in[i] < lo) ? in[i] : lo;
        hi = (in[i] > hi) ? in[i] : hi;
    }
    for (i = 0; i < n; i++)
    {
        const float p = (in[i] - lo) / (hi - lo);

        out[n + i] = s->blind ? 0.0f : box ? (p > 0.3f) : p;
        out[i] = 1.0f - out[n + i];
    }
    if (box) /* z is the fastest axis of a tensor, x the slowest */
    {
        s->corner[0] = in[120 + 128 * (64 + 128 * 64)];
        s->corner[1] = in[64 + 128 * (120 + 128 * 64)];
        s->corner[2] = in[64 + 128 * (64 + 128 * 120)];
    }
    return 0;
}

typedef struct
{
    int coarse, patch[18]; /* how often each network ran */
    int fail, calls;       /* the call that fails, from 1 */
    int wrong;             /* an unknown name or other dimensions */
    int binary;            /* what is brighter than 0.7 is 1 to the networks,
                              and all patch networks are alike */
} stand_in_seg;

/* The coarse network gives three times the image, up to 3.  Patch network i
   gives the mean of that and of the coarse label, times 1 + i / 100, and in
   the brain a thousandth of the position from left to right: a patch that ran
   on another network, or was not mirrored, has another label. */
static int
run_stand_in_seg(void *ctx, const char *name, const int idims[4], const float *in,
                 const int odims[4], float *out)
{
    stand_in_seg *s = (stand_in_seg *)ctx;
    const size_t n = (size_t)odims[1] * odims[2] * odims[3];
    int patch = -1;
    size_t i;

    if (!strcmp(name, "segmentation_model"))
        s->coarse++;
    else if (sscanf(name, "segmentation_patch_%d_model", &patch) == 1 && patch >= 0 && patch < 18)
        s->patch[patch]++;
    else
        s->wrong++;
    s->wrong += (patch < 0) ? (idims[0] != 1 || idims[1] != 224 || idims[2] != 256 ||
                               idims[3] != 224 || odims[1] != 224 || odims[2] != 256)
                            : (idims[0] != 2 || idims[1] != 128 || idims[3] != 128);
    if (s->wrong || odims[0] != 1 || ++s->calls == s->fail)
        return 1;
    for (i = 0; i < n; i++)
    {
        const float x = (s->binary && in[i] > 0.7f) ? 1.0f : in[i];
        const float v = (x > 1.0f) ? 3.0f : (x > 0.0f) ? 3.0f * x : 0.0f;

        out[i] = v;
        if (patch >= 0)
        {
            const float label = 0.5f * (v + in[n + i]);

            out[i] = s->binary ? label : label * (1.0f + 0.01f * patch);
            if (label > 0.5f && !s->binary)
                out[i] += 0.001f * (float)(i / (128 * 128));
        }
    }
    return 0;
}

/* =========================================================================
 * Heads
 * ========================================================================= */

static int
in_ellipsoid(const long long p[3], const long long n[3], int cx, int cy, int cz, int r)
{
    const double a = (double)((100 * p[0] - cx * n[0]) * n[1] * n[2]);
    const double b = (double)((100 * p[1] - cy * n[1]) * n[0] * n[2]);
    const double c = (double)((100 * p[2] - cz * n[2]) * n[0] * n[1]);
    const double v = (double)n[0] * n[1] * n[2];

    return a * a + b * b + c * c <= (double)(r * r) * (v * v);
}

/* Voxel-to-world matrix of an image whose axes run to codes; dims are the
   dimensions in RAS order, sdims those in storage order. */
static void
orientation(const char *codes, const int dims[3], int sdims[3], double mat[16])
{
    int a;

    memset(mat, 0, 16 * sizeof(double));
    mat[15] = 1.0;
    for (a = 0; a < 3; a++)
    {
        const int w = strchr("RL", codes[a]) ? 0 : strchr("AP", codes[a]) ? 1 : 2;
        const int back = strchr("LPI", codes[a]) != NULL;

        sdims[a] = dims[w];
        mat[4 * w + a] = back ? -1.0 : 1.0;
        mat[4 * w + 3] = back ? dims[w] - 1 : 0.0;
    }
}

/* A head in the storage order of mat: scalp, skull, a brain with a hole, and an
   island as bright as the brain in the skull (head() of make_reference.py). */
static float *
make_head(const int dims[3], const int sdims[3], const double mat[16])
{
    const long long n[3] = {dims[0], dims[1], dims[2]};
    float *img = (float *)malloc(sizeof(float) * (size_t)sdims[0] * sdims[1] * sdims[2]);
    float *v = img;
    int i, j, k, a;

    for (k = 0; k < sdims[2]; k++)
        for (j = 0; j < sdims[1]; j++)
            for (i = 0; i < sdims[0]; i++, v++)
            {
                long long p[3];

                for (a = 0; a < 3; a++)
                    p[a] = 2 * (long long)(mat[4 * a] * i + mat[4 * a + 1] * j +
                                           mat[4 * a + 2] * k + mat[4 * a + 3]) - (n[a] - 1);
                *v = 0.0f;
                if (in_ellipsoid(p, n, 5, -3, 8, 80)) *v = 40.0f;
                if (in_ellipsoid(p, n, 5, -3, 8, 72)) *v = 15.0f;
                if (in_ellipsoid(p, n, 5, -3, 8, 62)) *v = 100.0f;
                if (in_ellipsoid(p, n, 20, 10, 10, 8)) *v = 0.0f;
                if (in_ellipsoid(p, n, -62, -3, 8, 4)) *v = 100.0f;
            }
    return img;
}

/* FNV-1a over bytes */
static unsigned int
checksum(const unsigned char *v, size_t n)
{
    unsigned int h = 2166136261u;
    size_t i;

    for (i = 0; i < n; i++)
        h = (h ^ v[i]) * 16777619u;
    return h;
}

/* =========================================================================
 * Tests
 * ========================================================================= */

/* The mask and the probability of T1Prep, voxel by voxel, for three grids in
   three orientations. */
static void
test_reference(void)
{
    size_t c, i;

    for (c = 0; c < sizeof(REFERENCE) / sizeof(REFERENCE[0]); c++)
    {
        const int *d = REFERENCE[c].dims;
        const size_t n = (size_t)d[0] * d[1] * d[2];
        stand_in s = {0, 0, 0, 0, {0, 0, 0}};
        const CAT_Net net = {run_stand_in, &s};
        unsigned char *mask = (unsigned char *)malloc(n), *p = (unsigned char *)malloc(n);
        float *prob = (float *)malloc(sizeof(float) * n), *img;
        double mat[16];
        int sd[3], brain = 0;

        orientation(REFERENCE[c].codes, d, sd, mat);
        img = make_head(d, sd, mat);
        MU_ASSERT("strip", CAT_BrainNetStrip(img, sd, mat, 0.5, &net, mask, prob) == 0);
        MU_ASSERT("the networks were not called as expected", s.calls == 2 && !s.wrong);
        for (i = 0; i < n; i++)
        {
            brain += mask[i];
            p[i] = (unsigned char)rintf(100.0f * prob[i]);
        }
        MU_ASSERT("number of brain voxels", brain == REFERENCE[c].brain);
        MU_ASSERT("mask", checksum(mask, n) == REFERENCE[c].mask);
        MU_ASSERT("probability", checksum(p, n) == REFERENCE[c].prob);

        /* the same without the probability */
        MU_ASSERT("strip", CAT_BrainNetStrip(img, sd, mat, 0.5, &net, p, NULL) == 0);
        MU_ASSERT("mask without the probability", !memcmp(mask, p, n));
        free(img);
        free(mask);
        free(p);
        free(prob);
    }
}

/* The networks see superior, anterior and right where they expect them,
   whatever the storage order. */
static void
test_axes(void)
{
    static const char *const codes[] = {"RAS", "PIL", "ASR"};
    const int d[3] = {64, 80, 72};
    const size_t n = (size_t)64 * 80 * 72;
    unsigned char *mask = (unsigned char *)malloc(n);
    size_t c;

    for (c = 0; c < 3; c++)
    {
        stand_in s = {0, 0, 0, 0, {0, 0, 0}};
        const CAT_Net net = {run_stand_in, &s};
        double mat[16];
        int sd[3], i, j, k, a;
        float *img, *v;

        orientation(codes[c], d, sd, mat);
        v = img = (float *)malloc(sizeof(float) * n);
        for (k = 0; k < sd[2]; k++)
            for (j = 0; j < sd[1]; j++)
                for (i = 0; i < sd[0]; i++, v++)
                {
                    double q[3];

                    for (a = 0; a < 3; a++)
                        q[a] = (mat[4 * a] * i + mat[4 * a + 1] * j + mat[4 * a + 2] * k +
                                mat[4 * a + 3]) / d[a];
                    *v = (q[2] > 0.8) ? 30.0f : (q[1] > 0.8) ? 60.0f : (q[0] > 0.8) ? 90.0f : 0.0f;
                }
        (void)CAT_BrainNetStrip(img, sd, mat, 0.5, &net, mask, NULL);
        MU_ASSERT("an axis is not where the networks expect it",
                  s.corner[0] < s.corner[1] && s.corner[1] < s.corner[2]);
        free(img);
    }
    free(mask);
}

static void
test_errors(void)
{
    const int d[3] = {40, 44, 36};
    const size_t n = (size_t)40 * 44 * 36;
    stand_in s = {0, 0, 0, 0, {0, 0, 0}};
    const CAT_Net net = {run_stand_in, &s};
    unsigned char *mask = (unsigned char *)malloc(n), *other = (unsigned char *)malloc(n);
    double mat[16], flat[16];
    int sd[3], zero[3] = {40, 0, 36};
    float *img;
    size_t i;

    orientation("RAS", d, sd, mat);
    img = make_head(d, sd, mat);
    MU_ASSERT("a good call", CAT_BrainNetStrip(img, d, mat, 0.5, &net, mask, NULL) == 0);

    memset(flat, 0, sizeof(flat));
    MU_ASSERT("singular matrix", CAT_BrainNetStrip(img, d, flat, 0.5, &net, mask, NULL) == 1);
    MU_ASSERT("no voxels", CAT_BrainNetStrip(img, zero, mat, 0.5, &net, mask, NULL) == 1);
    MU_ASSERT("not a number", CAT_BrainNetStrip(img, d, mat, NAN, &net, mask, NULL) == 1);
    MU_ASSERT("no networks", CAT_BrainNetStrip(img, d, mat, 0.5, NULL, mask, NULL) == 1);

    s.calls = 0;
    s.fail = 1;
    MU_ASSERT("first network", CAT_BrainNetStrip(img, d, mat, 0.5, &net, mask, NULL) == 3);
    s.calls = 0;
    s.fail = 2;
    MU_ASSERT("second network", CAT_BrainNetStrip(img, d, mat, 0.5, &net, mask, NULL) == 3);
    s.fail = 0;
    s.blind = 1;
    MU_ASSERT("no head", CAT_BrainNetStrip(img, d, mat, 0.5, &net, mask, NULL) == 4);
    s.blind = 0;
    /* probabilities end at 1 */
    MU_ASSERT("no brain", CAT_BrainNetStrip(img, d, mat, 1.0, &net, mask, NULL) == 4);

    /* voxels that are not finite count as 0 */
    MU_ASSERT("zeros", CAT_BrainNetStrip(img, d, mat, 0.5, &net, other, NULL) == 0);
    img[0] = NAN;
    img[n - 1] = INFINITY;
    MU_ASSERT("not finite", CAT_BrainNetStrip(img, d, mat, 0.5, &net, mask, NULL) == 0);
    MU_ASSERT("not finite is not 0", !memcmp(mask, other, n));

    for (i = 0; i < n; i++)
        img[i] = 7.0f;
    MU_ASSERT("constant image", CAT_BrainNetStrip(img, d, mat, 0.5, &net, mask, NULL) == 4);
    free(img);
    free(mask);
    free(other);
}

/* A hole that leaks through an edge or a corner is a hole, one that leaks
   through a face is not, and a background in two parts stays. */
static void
test_fill_voids(void)
{
    static const struct
    {
        int leak[3], filled;
    } cases[] = {{{0, 0, 0}, 1}, {{2, 2, 3}, 1}, {{2, 2, 2}, 1}, {{2, 4, 4}, 0}};
    const int d[3] = {9, 9, 9}, line[3] = {1, 5, 1};
    unsigned char m[729], l[5] = {1, 0, 1, 0, 0};
    size_t c;
    int x, y, z, sum;

    for (c = 0; c < sizeof(cases) / sizeof(cases[0]); c++)
    {
        for (z = 0; z < 9; z++)
            for (y = 0; y < 9; y++)
                for (x = 0; x < 9; x++)
                {
                    const int r = abs(x - 4) > abs(y - 4) ? abs(x - 4) : abs(y - 4);
                    const int s = r > abs(z - 4) ? r : abs(z - 4);

                    m[x + 9 * (y + 9 * z)] = (s == 2); /* a hollow cube */
                }
        m[cases[c].leak[0] + 9 * (cases[c].leak[1] + 9 * cases[c].leak[2])] = 0;
        MU_ASSERT("memory", fill_voids(m, d) == 0);
        MU_ASSERT("hole", m[4 + 9 * (4 + 9 * 4)] == cases[c].filled);
    }
    for (z = 0; z < 9; z++)
        for (y = 0; y < 9; y++)
            for (x = 0; x < 9; x++)
                m[x + 9 * (y + 9 * z)] = (y == 4);
    MU_ASSERT("memory", fill_voids(m, d) == 0);
    for (x = 0, sum = 0; x < 729; x++)
        sum += m[x];
    MU_ASSERT("two backgrounds", sum == 81);
    /* a volume one voxel wide is all border */
    MU_ASSERT("memory", fill_voids(l, line) == 0);
    MU_ASSERT("line", l[0] == 1 && l[1] == 0 && l[2] == 1 && l[4] == 0);
}

static void
test_head_box(void)
{
    unsigned char *head = (unsigned char *)malloc((size_t)BOX_SIZE * BOX_SIZE * BOX_SIZE), *h;
    int start[3], bdims[3], i, j, k;
    size_t c;

    for (c = 0; c < sizeof(BOXES) / sizeof(BOXES[0]); c++)
    {
        const int(*b)[2] = BOXES[c].block;

        for (k = 0, h = head; k < BOX_SIZE; k++)
            for (j = 0; j < BOX_SIZE; j++)
                for (i = 0; i < BOX_SIZE; i++)
                    *h++ = (i >= b[0][0] && i <= b[0][1] && j >= b[1][0] && j <= b[1][1] &&
                            k >= b[2][0] && k <= b[2][1]);
        MU_ASSERT("box", head_box(head, BOXES[c].dims, start, bdims) == 0);
        MU_ASSERT("start of the box", !memcmp(start, BOXES[c].start, sizeof(start)));
        MU_ASSERT("size of the box", !memcmp(bdims, BOXES[c].bdims, sizeof(bdims)));
    }
    /* a head below 2% of every plane is none */
    memset(head, 0, (size_t)BOX_SIZE * BOX_SIZE * BOX_SIZE);
    head[0] = 1;
    MU_ASSERT("a voxel is a head", head_box(head, BOXES[0].dims, start, bdims) == 4);
    free(head);
}

static void
test_nearest(void)
{
    size_t c;
    int i;

    for (c = 0; c < sizeof(NEAREST) / sizeof(NEAREST[0]); c++)
        MU_ASSERT("nearest voxel",
                  nearest_index(NEAREST[c][0], NEAREST[c][1], NEAREST[c][2]) == NEAREST[c][3]);
    for (i = 0; i < 128; i++)
        MU_ASSERT("same size", nearest_index(128, 128, i) == i);
    MU_ASSERT("one voxel", nearest_index(1, 128, 127) == 0);
}

/* Two voxels that touch at a corner are one component, larger than a single
   voxel before them; of two equal components the first one stays. */
static void
test_largest_component(void)
{
    const int d[3] = {4, 4, 4};
    unsigned char m[64];
    int i, sum;

    memset(m, 0, sizeof(m));
    m[0] = m[2 + 4 * (2 + 4 * 2)] = m[3 + 4 * (3 + 4 * 3)] = 1;
    MU_ASSERT("corner", largest_component(m, d) == 0);
    MU_ASSERT("single voxel stays", !m[0] && m[2 + 4 * (2 + 4 * 2)] && m[63]);
    memset(m, 0, sizeof(m));
    m[0] = m[1] = m[62] = m[63] = 1;
    MU_ASSERT("ties", largest_component(m, d) == 0);
    for (i = 0, sum = 0; i < 64; i++)
        sum += m[i];
    MU_ASSERT("the first of two", sum == 2 && m[0] && m[1]);
    memset(m, 0, sizeof(m));
    MU_ASSERT("empty", largest_component(m, d) == 4);
}

static void
test_intensity(void)
{
    static float x[5000], work[5000];
    size_t c;
    int i;

    for (i = 0; i < 5000; i++)
        x[i] = (float)(i - 100) * (float)(i - 100) / 1000.0f;
    MU_ASSERT("scaling", scale_intensity(x, 5000, work) == 0);
    for (c = 0; c < sizeof(INTENSITY) / sizeof(INTENSITY[0]); c++)
        MU_ASSERT("scaled intensity", fabsf(x[INTENSITY[c].i] - INTENSITY[c].value) < 1e-6f);
    for (i = 0; i < 5000; i++)
        x[i] = (i < 2500) ? 0.0f : 7.0f;
    MU_ASSERT("one intensity", scale_intensity(x, 5000, work) == 4);
}

static double
volume_scale(const double M[16])
{
    return fabs(CAT_AffineDet(M));
}

/* A mask gets the size the networks know, its centre stays where it was, and
   nothing but the size changes; one that asks for too much stops at the bounds. */
static void
test_fit_size(void)
{
    /* the factors a mask asks for and gets */
    static const double factor[3][2] = {{0.95, 0.95}, {1.5, CAT_BRAINNET_SCALE_MAX},
                                        {0.5, CAT_BRAINNET_SCALE_MIN}};
    /* about 0.9 x 1.1 x 1.5 mm, stored inferior, left, anterior, a little tilted */
    const double axes[16] = {0.02, -1.1, 0.03, 60, 0.01, 0.02, 1.5, -40, -0.9, 0.01, 0.02, 50,
                             0,    0,    0,    1};
    const double affine[16] = {1.1, 0.05, 0, 3, -0.04, 1.2, 0.02, -7, 0.01, 0, 1.15, 2, 0, 0, 0, 1};
    const int d[3] = {40, 50, 30};
    unsigned char *mask = (unsigned char *)calloc(40 * 50 * 30, 1);
    double scaled[16], m[16], f, size;
    int i, j, k, r;

    MU_ASSERT("empty mask", CAT_BrainNetFitSize(mask, d, axes, affine, scaled, &f) == 4);
    /* a box from (5, 10, 4) to (24, 39, 13): its centre is (14.5, 24.5, 8.5) */
    for (k = 4; k < 14; k++)
        for (j = 10; j < 40; j++)
            for (i = 5; i < 25; i++)
                mask[i + 40 * (j + 50 * k)] = 1;
    CAT_AffineMul(affine, axes, m);
    size = cbrt(1000.0 * CAT_BRAINNET_BRAIN_ML / (6000.0 * volume_scale(m)));
    for (i = 0; i < 3; i++)
    {
        double mat[16], at[3];

        for (k = 0; k < 16; k++) /* voxels with which the box asks for the factor */
            mat[k] = (k % 4 < 3) ? axes[k] * size / factor[i][0] : axes[k];
        CAT_AffineMul(affine, mat, m);
        for (r = 0; r < 3; r++)
            at[r] = m[4 * r] * 14.5 + m[4 * r + 1] * 24.5 + m[4 * r + 2] * 8.5 + m[4 * r + 3];
        MU_ASSERT("fit", CAT_BrainNetFitSize(mask, d, mat, affine, scaled, &f) == 0);
        MU_ASSERT("factor", fabs(f - factor[i][1]) < 1e-12);
        CAT_AffineMul(scaled, mat, m);
        for (r = 0; r < 3; r++)
        {
            MU_ASSERT("the centre moved", fabs(m[4 * r] * 14.5 + m[4 * r + 1] * 24.5 +
                                               m[4 * r + 2] * 8.5 + m[4 * r + 3] - at[r]) < 1e-9);
            for (k = 0; k < 3; k++)
                MU_ASSERT("more than the size changed",
                          fabs(scaled[4 * r + k] - f * affine[4 * r + k]) < 1e-12);
        }
        MU_ASSERT("volume", i > 0 || fabs(6.0 * volume_scale(m) - CAT_BRAINNET_BRAIN_ML) < 1e-6);
        MU_ASSERT("last row", scaled[12] == 0.0 && scaled[13] == 0.0 && scaled[14] == 0.0 &&
                                  scaled[15] == 1.0);
    }
    free(mask);
}

/* The label map of T1Prep on its working grid. */
static void
test_segment(void)
{
    const int d[3] = {CAT_BRAINNET_NX, CAT_BRAINNET_NY, CAT_BRAINNET_NZ};
    const int other[3] = {CAT_BRAINNET_NX, CAT_BRAINNET_NY, CAT_BRAINNET_NZ + 1};
    const double vx[3] = {168.0 / 338.0, 204.0 / 410.0, 168.0 / 338.0};
    const size_t n = (size_t)d[0] * d[1] * d[2];
    stand_in_seg s;
    const CAT_Net net = {run_stand_in_seg, &s};
    float *label = (float *)malloc(sizeof(float) * n), *bias = (float *)malloc(sizeof(float) * n);
    float *img;
    unsigned char *mask = (unsigned char *)malloc(n);
    double mat[16];
    int sd[3], p;
    size_t c, i;

    orientation("RAS", d, sd, mat);
    img = make_head(d, sd, mat);
    memset(&s, 0, sizeof(s));
    for (i = 0; i < n; i++)
        mask[i] = (i % d[0]) < 200;
    MU_ASSERT("segment", CAT_BrainNetSegment(img, mask, d, vx, 0, 0, &net, label, NULL) == 0);
    MU_ASSERT("a network was not called as expected", s.coarse == 1 && !s.wrong);
    for (p = 0; p < 18; p++)
        MU_ASSERT("the first nine networks run twice", s.patch[p] == ((p < 9) ? 2 : 1));
    for (c = 0; c < sizeof(LABEL) / sizeof(LABEL[0]); c++)
    {
        i = LABEL[c].x + d[0] * (LABEL[c].y + (size_t)d[1] * LABEL[c].z);
        MU_ASSERT("label outside the mask", mask[i] || label[i] == 0.0f);
        MU_ASSERT("label", !mask[i] || fabsf(label[i] - LABEL[c].label) < 5e-5f);
    }
    memset(&s, 0, sizeof(s));
    MU_ASSERT("segment", CAT_BrainNetSegment(img, NULL, d, vx, 0, 0, &net, label, bias) == 0);
    MU_ASSERT("a field without a correction", bias[0] == 1.0f && bias[n / 2] == 1.0f);
    for (c = 0; c < sizeof(LABEL) / sizeof(LABEL[0]); c++)
        MU_ASSERT("label without a mask",
                  fabsf(label[LABEL[c].x + d[0] * (LABEL[c].y + (size_t)d[1] * LABEL[c].z)] -
                        LABEL[c].label) < 5e-5f);

    MU_ASSERT("another grid", CAT_BrainNetSegment(img, NULL, other, vx, 0, 0, &net, label, NULL) == 1);
    memset(&s, 0, sizeof(s));
    s.fail = 1;
    MU_ASSERT("coarse network", CAT_BrainNetSegment(img, NULL, d, vx, 0, 0, &net, label, NULL) == 3);
    s.calls = 0;
    s.fail = 2;
    MU_ASSERT("patch network", CAT_BrainNetSegment(img, NULL, d, vx, 0, 0, &net, label, NULL) == 3);
    memset(img, 0, sizeof(float) * n);
    MU_ASSERT("empty image", CAT_BrainNetSegment(img, NULL, d, vx, 0, 0, &net, label, NULL) == 4);
    free(img);
    free(label);
    free(bias);
    free(mask);
}

/* The phantom at voxel v of an image with d voxels in RAS order, and with c the
   position of the voxel. */
static void
phantom_at(const double M[16], const int d[3], size_t v, double c[3], double p[NCLS])
{
    double t[3];

    c[0] = M[0] * (double)(v % d[0]) + M[3];
    c[1] = M[5] * (double)(v / d[0] % d[1]) + M[7];
    c[2] = M[10] * (double)(v / ((size_t)d[0] * d[1])) + M[11];
    to_template(c, t);
    phantom(t[0], t[1], t[2], p);
}

/* Position of voxel v of a volume with d voxels under W. */
static void
voxel_to_mm(const double W[16], const int d[3], size_t v, double mm[3])
{
    const double x = (double)(v % d[0]), y = (double)(v / d[0] % d[1]);
    const double z = (double)(v / ((size_t)d[0] * d[1]));
    int r;

    for (r = 0; r < 3; r++)
        mm[r] = W[4 * r] * x + W[4 * r + 1] * y + W[4 * r + 2] * z + W[4 * r + 3];
}

/* The deformation of a shooting too stiff to deform: iy leads from the image to
   the templates and y back, as the registration W of the voxels says. */
static void
check_deformation(const double W[16], const float *label, const int d[3],
                  const CAT_SegmentPriors *priors, const float *y, const float *iy,
                  const float *jac)
{
    const size_t n = (size_t)d[0] * d[1] * d[2];
    const size_t nt = (size_t)priors->tdims[0] * priors->tdims[1] * priors->tdims[2];
    const double vox = priors->tmat[0];
    double at[3], forth = 0.0, back = 0.0, jmin = HUGE_VAL, jmax = -HUGE_VAL;
    size_t v, count = 0, tcount = 0;
    int r;

    for (v = 0; v < n; v++)
    {
        if (label[v] < 1.0f)
            continue;
        voxel_to_mm(W, d, v, at);
        for (r = 0; r < 3; r++)
            forth = fmax(forth, fabs(vox * iy[r * n + v] + priors->tmat[4 * r + 3] - at[r]));
        count++;
    }
    MU_ASSERT("from the image to the templates", count > 1000 && forth < 0.2);
    for (v = 0; v < nt; v++)
    {
        if (!priors->atlas[v])
            continue;
        voxel_to_mm(priors->tmat, priors->tdims, v, at);
        for (r = 0; r < 3; r++)
            back = fmax(back, fabs(W[4 * r] * y[v] + W[4 * r + 1] * y[nt + v] +
                                   W[4 * r + 2] * y[2 * nt + v] + W[4 * r + 3] - at[r]));
        jmin = fmin(jmin, jac[v]);
        jmax = fmax(jmax, jac[v]);
        tcount++;
    }
    MU_ASSERT("from the templates to the image", tcount > 1000 && back < 0.2);
    /* voxels of the image per voxel of the templates; negative, since the image
       is stored mirrored */
    MU_ASSERT("Jacobian determinant",
              fabs(jmin * volume_scale(W) / (vox * vox * vox) + 1.0) < 0.01 &&
                  fabs(jmax * volume_scale(W) / (vox * vox * vox) + 1.0) < 0.01);
}

/* The tissue of a hemisphere map lies on its side of the templates. */
static void
check_hemisphere(const CAT_SegmentHemi *h, const double W[16], int right)
{
    double to_image[16] = {0}, m[16], at[3], tissue = 0.0, wrong = 0.0;
    size_t v;
    int r;

    MU_ASSERT("no hemisphere map", h->map != NULL);
    if (!h->map)
        return;
    for (r = 0; r < 3; r++)
    {
        to_image[5 * r] = h->step[r];
        to_image[4 * r + 3] = h->start[r];
    }
    to_image[15] = 1.0;
    CAT_AffineMul(W, to_image, m);
    for (v = 0; v < (size_t)h->dims[0] * h->dims[1] * h->dims[2]; v++)
    {
        if (h->map[v] < 2.0f)
            continue;
        voxel_to_mm(m, h->dims, v, at);
        tissue += 1.0;
        wrong += right ? (at[0] < -2.0) : (at[0] > 2.0);
    }
    MU_ASSERT("a hemisphere on the wrong side", tissue > 1000 && wrong < 0.01 * tissue);
}

/* The steps a run reports, one letter each, and the one to stop at. */
typedef struct
{
    char seen[32];
    char stop;
} Steps;

static int
on_step(const char *name, void *data)
{
    Steps *s = (Steps *)data;
    const size_t n = strlen(s->seen);

    if (n + 1 < sizeof(s->seen))
        s->seen[n] = name[0];
    return name[0] == s->stop;
}

/* CAT_Segment() with the networks: a brain without its head, stored inferior,
   left, posterior.  The label map, the corrected image and the volumes come back
   on the grid of the image, the deformation leads from there to the templates and
   back, and the atlas splits the brain into its halves.  The templates have the
   grid of CAT's. */
static void
test_chain(void)
{
    enum { MX = 80, MY = 90, MZ = 76 };
    const int d[3] = {MX, MY, MZ}, td[3] = {113, 137, 113};
    const int perm[3] = {1, 2, 0}, flip[3] = {1, 1, 1}, cut = 30;
    const size_t n = (size_t)MX * MY * MZ, nt = (size_t)113 * 137 * 113;
    const size_t slice = (size_t)MZ * MX; /* of the image as it is stored */
    float *img = (float *)malloc(sizeof(float) * n), *stored = (float *)malloc(sizeof(float) * n);
    float *label = (float *)malloc(sizeof(float) * n), *corr = (float *)malloc(sizeof(float) * n);
    float *tpl = (float *)malloc(sizeof(float) * NCLS * nt), *ras = (float *)malloc(sizeof(float) * n);
    float *y = (float *)malloc(sizeof(float) * 3 * nt), *iy = (float *)malloc(sizeof(float) * 3 * n);
    float *jac = (float *)malloc(sizeof(float) * nt);
    float *known = (float *)malloc(sizeof(float) * nt);
    unsigned char *mask = (unsigned char *)calloc(n, 1);
    unsigned short *atlas = (unsigned short *)calloc(nt, sizeof(unsigned short)), *guard;
    double moved[3] = {0.0, 0.0, 0.0}, centre[3] = {0.0, 0.0, 0.0};
    double M[16], M2[16], W[16], c[3], p[NCLS], ml[3] = {0.0, 0.0, 0.0};
    double brain_ml = 0.0, label_error = 0.0, n_wm = 0.0, spot = 0.0;
    double mean[2] = {0.0, 0.0}, cv[2] = {0.0, 0.0}; /* of white matter: raw, corrected */
    CAT_SegmentPriors priors;
    CAT_SegmentOutputs out;
    CAT_SegmentResult res;
    CAT_SegmentOpts opts;
    Steps steps;
    stand_in_seg s;
    const CAT_Net net = {run_stand_in_seg, &s};
    int d2[3], r, k;
    size_t v;

    grid_matrix(MX, MY, MZ, 2.2, M);
    memset(&priors, 0, sizeof(priors));
    memcpy(priors.tdims, td, sizeof(td));
    grid_matrix(113, 137, 113, 1.5, priors.tmat);
    for (v = 0; v < nt; v++)
    {
        const int i = (int)(v % 113), j = (int)(v / 113 % 137), l = (int)(v / (113 * 137));

        phantom(1.5 * i + priors.tmat[3], 1.5 * j + priors.tmat[7], 1.5 * l + priors.tmat[11], p);
        for (k = 0; k < NCLS; k++)
            tpl[k * nt + v] = (float)((p[k] + 1e-4) / (1.0 + NCLS * 1e-4));
        /* white matter and cortex of either side, as aseg numbers them */
        if (p[0] + p[1] > 0.5)
            atlas[v] = (unsigned short)(((p[1] > p[0]) ? 2 : 3) + ((i < 56) ? 0 : 39));
    }
    priors.atlas = atlas;
    memcpy(priors.adims, td, sizeof(td));
    for (r = 0; r < 3; r++)
    {
        priors.a_world2vox[5 * r] = 1.0 / 1.5;
        priors.a_world2vox[4 * r + 3] = -priors.tmat[4 * r + 3] / 1.5;
    }
    priors.a_world2vox[15] = 1.0;
    for (k = 0; k < CAT_SHOOT_NTEMPLATES; k++)
        priors.templates[k] = tpl;
    /* white and grey matter and CSF with a field; the stand-ins call what is
       bright white matter */
    for (v = 0; v < n; v++)
    {
        phantom_at(M, d, v, c, p);
        img[v] = (p[0] + p[1] + p[2] > 0.5)
                     ? (float)((100.0 * p[1] + 60.0 * p[0] + 25.0 * p[2]) * exp(log_bias(c)))
                     : 0.0f;
        brain_ml += (img[v] > 0.0f) * 2.2 * 2.2 * 2.2 / 1000.0;
    }
    memset(M2, 0, sizeof(M2));
    M2[15] = 1.0;
    for (r = 0; r < 3; r++) /* storage axis perm[r] runs along world axis r */
    {
        d2[perm[r]] = d[r];
        M2[4 * r + perm[r]] = flip[r] ? -2.2 : 2.2;
        M2[4 * r + 3] = flip[r] ? -M[4 * r + 3] : M[4 * r + 3];
    }
    CAT_SegmentGridReorder(img, d2, perm, flip, 1, sizeof(float), stored);

    CAT_SegmentOptionsInit(&opts);
    opts.denoise = 0;
    opts.uniseg.skullstripped = 1; /* the mask is what holds data */
    opts.net = &net;
    opts.dura = 0;
    opts.vox = 2.0;
    /* so stiff that the deformation is the registration */
    opts.uniseg.deform_shoot.reg_scale = 1e6;
    opts.uniseg.deform_shoot.nits = 3;
    memset(&s, 0, sizeof(s));
    s.binary = 1;
    MU_ASSERT("chain", segment(stored, d2, M2, NULL, &priors, NULL, &opts, label, NULL, corr, NULL,
                                   y, iy, jac, &res) == 0);
    MU_ASSERT("the networks did not run", res.net_done && s.coarse == 2 && !s.wrong);
    MU_ASSERT("no working grid", res.grid.dims[1] == CAT_BRAINNET_NY);
    MU_ASSERT("volume of the brain", fabs(res.net_brain_ml - brain_ml) < 1e-6 * brain_ml);
    CAT_SegmentGridReorder(label, d2, perm, flip, 0, sizeof(float), ras);
    for (v = 0; v < n; v++)
    {
        double f[3] = {0.0, 0.0, 0.0};

        phantom_at(M, d, v, c, p);
        if (p[1] > 0.99) /* white matter is labelled as such, where it is */
        {
            n_wm += 1.0;
            label_error += fabs(ras[v] - 3.0);
        }
        if (img[v] == 0.0f)
            MU_ASSERT("a label outside the brain", ras[v] < 1.6f);
        f[0] = (ras[v] <= 1.0f) ? ras[v] : (ras[v] <= 2.0f) ? 2.0 - ras[v] : 0.0;
        f[2] = (ras[v] > 2.0f) ? ras[v] - 2.0 : 0.0;
        f[1] = (ras[v] > 1.0f) ? 1.0 - f[0] - f[2] : 0.0;
        for (k = 0; k < 3; k++)
            ml[k] += f[k] * 2.2 * 2.2 * 2.2 / 1000.0;
    }
    MU_ASSERT("white matter", label_error / n_wm < 0.03);
    for (k = 1; k < 3; k++) /* the volumes are those of the image */
        MU_ASSERT("volumes", fabs(res.volume[k] - ml[k]) < 0.05 * ml[k]);
    CAT_SegmentGridReorder(corr, d2, perm, flip, 0, sizeof(float), ras);
    for (v = 0; v < n; v++)
    {
        phantom_at(M, d, v, c, p);
        MU_ASSERT("corrected outside the brain", img[v] > 0.0f || ras[v] == 0.0f);
        for (k = 0; k < 2 && p[1] > 0.99; k++)
        {
            const double value = k ? ras[v] : img[v];

            mean[k] += value / n_wm;
            cv[k] += value * value / n_wm;
        }
    }
    for (k = 0; k < 2; k++)
        cv[k] = sqrt(cv[k] - mean[k] * mean[k]) / mean[k];
    MU_ASSERT("the field is still there", cv[0] > 0.04 && cv[1] < 0.1 * cv[0]);
    /* The networks worked under a registration that is 5% larger.  The
       deformation must not have it: it belongs to the templates. */
    MU_ASSERT("no scale", fabs(res.net_scale - 1.0) > 0.03);
    CAT_AffineMul(res.uniseg.affine, M2, W); /* from voxels of the image to template mm */
    check_deformation(W, label, d2, &priors, y, iy, jac);
    check_hemisphere(&res.lh, W, 0);
    check_hemisphere(&res.rh, W, 1);
    CAT_SegmentResultFree(&res);

    /* With a ventricle in the white matter of the left side and a guard atlas
       that calls everything one, the grey matter its wall reads as goes to white
       matter and CSF by halves. */
    for (v = 0, n_wm = 0.0; v < n; v++)
    {
        phantom_at(M, d, v, c, p);
        if (p[1] > 0.99 && c[0] < 0.0)
        {
            n_wm += 1.0;
            for (r = 0; r < 3; r++)
                centre[r] += c[r];
        }
    }
    for (v = 0; v < n; v++)
    {
        phantom_at(M, d, v, c, p);
        for (r = 0; r < 3; r++)
            c[r] -= centre[r] / n_wm;
        if (c[0] * c[0] + c[1] * c[1] + c[2] * c[2] < 64.0)
            img[v] *= 0.25f;
    }
    CAT_SegmentGridReorder(img, d2, perm, flip, 1, sizeof(float), stored);
    guard = (unsigned short *)malloc(sizeof(unsigned short) * nt);
    for (v = 0; v < nt; v++)
        guard[v] = 51;
    priors.guard = guard;
    memcpy(priors.gdims, td, sizeof(td));
    memcpy(priors.g_world2vox, priors.a_world2vox, sizeof(priors.a_world2vox));
    for (k = 0; k < 2; k++)
    {
        opts.noncortical_gm = k;
        memset(&s, 0, sizeof(s));
        s.binary = 1;
        MU_ASSERT("chain with a guard atlas",
                  segment(stored, d2, M2, NULL, &priors, NULL, &opts, NULL, NULL, NULL, NULL, NULL,
                              NULL, NULL, &res) == 0);
        MU_ASSERT("grey matter moves only if asked for", (res.noncortical_gm_ml > 0.0) == k);
        for (r = 0; r < 3; r++)
            moved[r] = res.volume[r] - (k ? moved[r] : 0.0);
        CAT_SegmentResultFree(&res);
    }
    MU_ASSERT("by halves", moved[1] < 0.0 && fabs(moved[0] + 0.5 * moved[1]) < 1e-3 &&
                               fabs(moved[2] + 0.5 * moved[1]) < 1e-3);

    /* A dark spot in the white matter of the right side, which the stand-ins
       still call white matter.  To AMAP it is grey matter, but not if it is
       found as a lesion. */
    for (v = 0; v < n; v++)
    {
        phantom_at(M, d, v, c, p);
        c[0] += centre[0] / n_wm;
        c[1] -= centre[1] / n_wm;
        c[2] -= centre[2] / n_wm;
        mask[v] = c[0] * c[0] + c[1] * c[1] + c[2] * c[2] < 36.0;
        if (mask[v])
            img[v] *= 0.8f;
        spot += mask[v];
    }
    CAT_SegmentGridReorder(img, d2, perm, flip, 1, sizeof(float), stored);
    for (v = 0; v < nt; v++)
        known[v] = 1.0f;
    priors.wmh = known;
    memcpy(priors.wdims, td, sizeof(td));
    memcpy(priors.w_world2vox, priors.a_world2vox, sizeof(priors.a_world2vox));
    opts.amap = 1;
    opts.keep_grid = 1;
    opts.step = on_step;
    opts.step_data = &steps;
    memset(&out, 0, sizeof(out));
    out.label = label;
    out.wmh = corr;
    memset(&s, 0, sizeof(s));
    memset(&steps, 0, sizeof(steps));
    s.binary = 1;
    MU_ASSERT("chain with AMAP and lesions",
              CAT_Segment(stored, d2, M2, NULL, &priors, NULL, &opts, &out, &res) == 0);
    MU_ASSERT("lesions", res.lesions_done && res.lesions_ml > 0.0);
    /* affine, skull-stripping, segmentation, deformation, local normalisation,
       lesions, AMAP, hemispheres, image quality */
    MU_ASSERT("steps", strcmp(steps.seen, "assdllAhi") == 0);
    MU_ASSERT("maps of the grid", res.grid.label && res.grid.prob && res.grid.iy);
    for (v = 0, ml[0] = 0.0; v < (size_t)CAT_BRAINNET_NX * CAT_BRAINNET_NY * CAT_BRAINNET_NZ; v++)
        ml[0] += res.grid.prob[v] / 255.0;
    ml[0] *= 2.2 * 2.2 * 2.2 / 1000.0 / fabs(CAT_AffineDet(res.grid.from_image));
    MU_ASSERT("... hold the grey matter of the result",
              fabs(ml[0] - res.volume[1]) < 0.005 * res.volume[1]);
    CAT_SegmentResultFree(&res);
    MU_ASSERT("... until the result is freed", !res.grid.label && !res.grid.prob && !res.grid.iy);
    CAT_SegmentGridReorder(corr, d2, perm, flip, 0, sizeof(float), ras);
    /* also at the edge of the white matter, where the label of the stand-ins has
       no partial volume and the image has */
    for (v = 0, moved[0] = 0.0; v < n; v++)
        moved[0] += (mask[v] && ras[v] > 0.0f) / spot;
    MU_ASSERT("the spot is a lesion", moved[0] > 0.8);
    CAT_SegmentGridReorder(label, d2, perm, flip, 0, sizeof(float), ras);
    for (v = 0, mean[0] = 0.0; v < n; v++)
        mean[0] += mask[v] ? ras[v] / spot : 0.0;
    MU_ASSERT("more than white matter in the label map, not grey matter", mean[0] > 3.1);
    opts.lesions = 0;
    MU_ASSERT("a map of lesions nobody looks for",
              CAT_Segment(stored, d2, M2, NULL, &priors, NULL, &opts, &out, &res) == 1);
    opts.lesions = 1;
    steps.stop = 's';
    MU_ASSERT("a step stops the chain",
              CAT_Segment(stored, d2, M2, NULL, &priors, NULL, &opts, &out, &res) == 9);

    /* a brain the image cuts off keeps all of its voxels */
    for (v = cut * slice, spot = 0.0, brain_ml = 0.0; v < n; v++)
        if (stored[v] > 0.0f)
        {
            brain_ml += 2.2 * 2.2 * 2.2 / 1000.0;
            spot += v < (cut + 1) * slice;
        }
    d2[2] -= cut;
    for (r = 0; r < 3; r++)
        M2[4 * r + 3] += cut * M2[4 * r + 2];
    memset(&s, 0, sizeof(s));
    s.binary = 1;
    steps.stop = 'd';
    MU_ASSERT("a cropped brain",
              spot > 100 && CAT_Segment(stored + cut * slice, d2, M2, NULL, &priors, NULL, &opts,
                                        &out, &res) == 9);
    MU_ASSERT("... loses nothing at the border", fabs(res.net_brain_ml - brain_ml) < 1e-6 * brain_ml);
    opts.step = NULL;
    opts.amap = 0;
    priors.guard = NULL;
    priors.wmh = NULL;

    /* a network that fails, and what the networks cannot do */
    memset(&s, 0, sizeof(s));
    opts.uniseg.skullstripped = -1; /* the skull-strip, which the stand-in does not know */
    MU_ASSERT("failing network", segment(stored, d2, M2, NULL, &priors, NULL, &opts, label, NULL,
                                             NULL, NULL, NULL, NULL, NULL, &res) == 7);
    MU_ASSERT("mask", segment(stored, d2, M2, NULL, &priors, mask, &opts, label, NULL, NULL, NULL,
                                  NULL, NULL, NULL, &res) == 1);
    opts.grid = 0.75;
    MU_ASSERT("grid", segment(stored, d2, M2, NULL, &priors, NULL, &opts, label, NULL, NULL, NULL,
                                  NULL, NULL, NULL, &res) == 1);
    opts.grid = 0.0;
    MU_ASSERT("no grid", segment(stored, d2, M2, NULL, &priors, NULL, &opts, label, NULL, NULL,
                                     NULL, NULL, NULL, NULL, &res) == 1);
    free(img);
    free(stored);
    free(label);
    free(corr);
    free(known);
    free(tpl);
    free(ras);
    free(mask);
    free(y);
    free(iy);
    free(jac);
    free(atlas);
    free(guard);
}

static void
test_quantile(void)
{
    enum { N = 5000 };
    static float a[N], b[N];
    unsigned int seed = 1;
    int i, j;

    for (i = 0; i < N; i++)
    {
        seed = seed * 1103515245u + 12345u;
        a[i] = (float)((seed >> 16) % 1000); /* with ties */
    }
    memcpy(b, a, sizeof(a));
    for (i = 1; i < N; i++) /* sorted reference */
    {
        const float t = b[i];

        for (j = i; j > 0 && b[j - 1] > t; j--)
            b[j] = b[j - 1];
        b[j] = t;
    }
    MU_ASSERT("smallest", quantile(a, N, 0.0f) == b[0]);
    MU_ASSERT("largest", quantile(a, N, 1.0f) == b[N - 1]);
    for (i = 1; i < 200; i++)
    {
        const float rank = i / 200.0f * (N - 1);
        const int k = (int)rank;

        MU_ASSERT("quantile", fabsf(quantile(a, N, i / 200.0f) -
                                    (b[k] + (rank - k) * (b[k + 1] - b[k]))) < 1e-3f);
    }
}

int
main(void)
{
    MU_RUN_TEST(test_reference);
    MU_RUN_TEST(test_axes);
    MU_RUN_TEST(test_errors);
    MU_RUN_TEST(test_fill_voids);
    MU_RUN_TEST(test_head_box);
    MU_RUN_TEST(test_nearest);
    MU_RUN_TEST(test_largest_component);
    MU_RUN_TEST(test_quantile);
    MU_RUN_TEST(test_intensity);
    MU_RUN_TEST(test_fit_size);
    MU_RUN_TEST(test_segment);
    MU_RUN_TEST(test_chain);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
