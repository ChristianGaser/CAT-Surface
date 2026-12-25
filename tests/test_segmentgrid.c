#include "minunit.h"
#include "CAT_Partition.h"
#include "CAT_SegmentGrid.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static void
point(const double M[16], double x, double y, double z, double q[3])
{
    int k;

    for (k = 0; k < 3; k++)
        q[k] = M[4 * k] * x + M[4 * k + 1] * y + M[4 * k + 2] * z + M[4 * k + 3];
}

/* The grid of CAT's shooting templates is T1Prep's working grid: 339 x 411 x
   339 voxels between the centres of the corner voxels, towards right. */
static void
test_template_grid(void)
{
    const int td[3] = {113, 137, 113};
    const double tm[16] = {-1.5, 0, 0, 84, 0, 1.5, 0, -120, 0, 0, 1.5, -72, 0, 0, 0, 1};
    double gm[16], gv[3], q[3];
    int gd[3];

    MU_ASSERT("template grid", CAT_SegmentGridTemplate(td, tm, 0.5, gd, gm, gv) == 0);
    MU_ASSERT("dimensions", gd[0] == 339 && gd[1] == 411 && gd[2] == 339);
    MU_ASSERT("voxel size", fabs(gv[0] - 168.0 / 338.0) < 1e-12 &&
                                fabs(gv[1] - 204.0 / 410.0) < 1e-12 &&
                                fabs(gv[2] - 168.0 / 338.0) < 1e-12);
    point(gm, 0, 0, 0, q);
    MU_ASSERT("first voxel", fabs(q[0] + 84) < 1e-9 && fabs(q[1] + 120) < 1e-9 &&
                                 fabs(q[2] + 72) < 1e-9);
    point(gm, 338, 410, 338, q);
    MU_ASSERT("last voxel", fabs(q[0] - 84) < 1e-9 && fabs(q[1] - 84) < 1e-9 &&
                                fabs(q[2] - 96) < 1e-9);
    MU_ASSERT("coarser than the templates", CAT_SegmentGridTemplate(td, tm, 2.0, gd, gm, gv) == 1);
    MU_ASSERT("too fine", CAT_SegmentGridTemplate(td, tm, 0.05, gd, gm, gv) == 1);
    MU_ASSERT("not a number", CAT_SegmentGridTemplate(td, tm, NAN, gd, gm, gv) == 1);
}

/* A volume stored P S R (as many T1 images are) reordered to R A S keeps every
   voxel where it is, and comes back as it was. */
static void
test_ras(void)
{
    const int d[3] = {5, 7, 4};
    const double m[16] = {0.02, 0.01, 1.2, -30, -0.9, 0.05, 0.02, 40, 0.03, 0.95, -0.01, -20,
                          0,    0,    0,   1};
    int perm[3], flip[3], rd[3], x, y, z, k;
    double rm[16], a[3], b[3];
    float in[140], r[140], back[140];
    size_t i;

    for (i = 0; i < 140; i++)
        in[i] = (float)i;
    MU_ASSERT("reorientation", CAT_SegmentGridRas(m, d, perm, flip, rd, rm) == 0);
    MU_ASSERT("axes", perm[0] == 2 && perm[1] == 0 && perm[2] == 1);
    MU_ASSERT("mirrored", !flip[0] && flip[1] && !flip[2]);
    MU_ASSERT("dimensions", rd[0] == 4 && rd[1] == 5 && rd[2] == 7);
    CAT_SegmentGridReorder(in, d, perm, flip, 0, sizeof(float), r);
    for (z = 0; z < rd[2]; z++)
        for (y = 0; y < rd[1]; y++)
            for (x = 0; x < rd[0]; x++)
            {
                const int v = (int)r[x + rd[0] * (y + rd[1] * z)];

                point(rm, x, y, z, a);
                point(m, v % d[0], (v / d[0]) % d[1], v / (d[0] * d[1]), b);
                for (k = 0; k < 3; k++)
                    MU_ASSERT("a voxel moved", fabs(a[k] - b[k]) < 1e-9);
            }
    CAT_SegmentGridReorder(r, d, perm, flip, 1, sizeof(float), back);
    MU_ASSERT("round trip", memcmp(in, back, sizeof(in)) == 0);
    memset(rm, 0, sizeof(rm));
    MU_ASSERT("singular", CAT_SegmentGridRas(rm, d, perm, flip, rd, rm) == 1);
}

/* Image and grid related by a rotation, a zoom and a shift: a linear function
   comes through both kernels unchanged, and a voxel without data in the
   original stays without data whatever the filter put there. */
static void
test_sampling(void)
{
    const int d[3] = {40, 42, 38}, gd[3] = {30, 31, 29};
    const double c = cos(0.2), s = sin(0.2);
    const double im[16] = {-1, 0, 0, 20, 0, 1, 0, -21, 0, 0, 1, -19, 0, 0, 0, 1};
    const double af[16] = {1.1 * c, -1.1 * s, 0, 1, 1.1 * s, 1.1 * c, 0, -2, 0, 0, 1.1, 0.5,
                           0,       0,        0, 1};
    const double gm[16] = {0.7, 0, 0, -10, 0, 0.7, 0, -11, 0, 0, 0.7, -10, 0, 0, 0, 1};
    const size_t n = (size_t)d[0] * d[1] * d[2], ng = (size_t)gd[0] * gd[1] * gd[2];
    float *img = malloc(sizeof(float) * n), *val = malloc(sizeof(float) * n);
    float *a = malloc(sizeof(float) * ng), *b = malloc(sizeof(float) * ng);
    double g2i[16], i2g[16], q[3], w[3], el = 0, es = 0;
    int x, y, z, zeros = 0, wrong = 0;
    size_t i = 0;

    MU_ASSERT("matrices", CAT_SegmentGridMap(im, af, gm, g2i, i2g) == 0);
    for (z = 0; z < d[2]; z++)
        for (y = 0; y < d[1]; y++)
            for (x = 0; x < d[0]; x++, i++)
            {
                point(im, x, y, z, q);
                img[i] = (float)(100 + q[0] + 2 * q[1] - 0.5 * q[2]);
                val[i] = (x > 18 && x < 22) ? 0.0f : 1.0f;
            }
    CAT_SegmentGridSample(img, d, g2i, CAT_GRID_LINEAR, gd, a);
    MU_ASSERT("spline", CAT_SegmentGridImage(img, NULL, d, g2i, gd, b) == 0);
    i = 0;
    for (z = 0; z < gd[2]; z++)
        for (y = 0; y < gd[1]; y++)
            for (x = 0; x < gd[0]; x++, i++)
            {
                double t;

                point(g2i, x, y, z, q);
                point(im, q[0], q[1], q[2], w);
                t = 100 + w[0] + 2 * w[1] - 0.5 * w[2];
                el = fmax(el, fabs(a[i] - t));
                /* the prefilter needs some voxels to forget the border */
                if (q[0] > 8 && q[1] > 8 && q[2] > 8 && q[0] < 31 && q[1] < 33 && q[2] < 29)
                    es = fmax(es, fabs(b[i] - t));
                /* and back: the position itself */
                point(i2g, q[0], q[1], q[2], w);
                if (fabs(w[0] - x) > 1e-9 || fabs(w[1] - y) > 1e-9 || fabs(w[2] - z) > 1e-9)
                    wrong++;
            }
    MU_ASSERT("matrices are not inverse to each other", wrong == 0);
    MU_ASSERT("trilinear sampling of a linear function", el < 1e-4);
    MU_ASSERT("spline sampling of a linear function", es < 1e-3);
    MU_ASSERT("spline with data", CAT_SegmentGridImage(img, val, d, g2i, gd, b) == 0);
    i = 0;
    for (z = 0; z < gd[2]; z++)
        for (y = 0; y < gd[1]; y++)
            for (x = 0; x < gd[0]; x++, i++)
            {
                point(g2i, x, y, z, q);
                if (q[0] > 18.6 && q[0] < 21.4)
                    zeros += b[i] != 0.0f;
                else if (q[0] < 18.4 || q[0] > 21.6)
                    wrong += b[i] == 0.0f;
            }
    MU_ASSERT("a voxel without data has a value", zeros == 0);
    MU_ASSERT("a voxel with data has none", wrong == 0);
    /* outside: 0, the border with CAT_GRID_CLAMP */
    {
        const double shift[16] = {1, 0, 0, -5, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
        const int one[3] = {6, 1, 1};
        float v[6];

        CAT_SegmentGridSample(img, d, shift, CAT_GRID_LINEAR, one, v);
        MU_ASSERT("outside the volume", v[0] == 0.0f && v[4] == 0.0f && v[5] == img[0]);
        CAT_SegmentGridSample(img, d, shift, CAT_GRID_CLAMP, one, v);
        MU_ASSERT("the border continues", v[0] == img[0] && v[5] == img[0]);
    }
    free(img);
    free(val);
    free(a);
    free(b);
}

/* CAT_PartitionReslice(): on the same grid it is CAT_PartitionResample() bit
   for bit; from an oblique grid a ball keeps its place and volume. */
static void
test_reslice(void)
{
    const int d[3] = {60, 64, 58};
    const double vx[3] = {1.0, 1.0, 1.2}, eye[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    const double c = cos(0.3), s = sin(0.3);
    const double im[16] = {-1, 0, 0, 30, 0, 1, 0, -32, 0, 0, 1.2, -35, 0, 0, 0, 1};
    const double af[16] = {1.2 * c, 0, 1.2 * s, 0, 0, 1.2, 0, 0, -1.2 * s, 0, 1.2 * c, 0, 0, 0, 0, 1};
    const double gm[16] = {0.8, 0, 0, -40, 0, 0.8, 0, -40, 0, 0, 0.8, -40, 0, 0, 0, 1};
    const int gd[3] = {100, 100, 100};
    const size_t n = (size_t)d[0] * d[1] * d[2], ng = 1000000;
    float *map = malloc(sizeof(float) * n), *g = malloc(sizeof(float) * ng), *r1 = NULL, *r2 = NULL;
    double g2i[16], i2g[16], q[3], w[3], st1[3], st2[3], sp1[3], sp2[3], vol = 0, cen[3] = {0, 0, 0};
    int o1[3], o2[3], x, y, z, k;
    size_t i = 0, m;

    for (z = 0; z < d[2]; z++)
        for (y = 0; y < d[1]; y++)
            for (x = 0; x < d[0]; x++, i++)
            {
                const double r = sqrt((x - 28.0) * (x - 28.0) + (y - 30.0) * (y - 30.0) +
                                      1.44 * (z - 27.0) * (z - 27.0));

                map[i] = (float)(1.0 + 2.0 * fmin(1.0, fmax(0.0, 16.0 - r)));
            }
    map[3] = 3.0f; /* an island, which the box leaves out */
    MU_ASSERT("resample", CAT_PartitionResample(map, d, vx, 0.5, 3.0, &r1, o1, st1, sp1) == 0);
    MU_ASSERT("reslice", CAT_PartitionReslice(map, d, eye, eye, d, vx, 0.5, 3.0, &r2, o2, st2,
                                              sp2) == 0);
    MU_ASSERT("the lattice differs", memcmp(o1, o2, sizeof(o1)) == 0 &&
                                         memcmp(st1, st2, sizeof(st1)) == 0 &&
                                         memcmp(sp1, sp2, sizeof(sp1)) == 0);
    m = (size_t)o1[0] * o1[1] * o1[2];
    MU_ASSERT("the map differs", memcmp(r1, r2, sizeof(float) * m) == 0);
    free(r1);
    free(r2);
    r1 = r2 = NULL;

    /* a ball of 15 mm of the image at (4, -3, 2) mm, on the oblique grid */
    MU_ASSERT("matrices", CAT_SegmentGridMap(im, af, gm, g2i, i2g) == 0);
    i = 0;
    for (z = 0; z < gd[2]; z++)
        for (y = 0; y < gd[1]; y++)
            for (x = 0; x < gd[0]; x++, i++)
            {
                point(g2i, x, y, z, q);
                point(im, q[0], q[1], q[2], w);
                g[i] = (float)(1.0 + 2.0 * fmin(1.0, fmax(0.0, 15.5 - sqrt((w[0] - 4) * (w[0] - 4) +
                                                                           (w[1] + 3) * (w[1] + 3) +
                                                                           (w[2] - 2) * (w[2] - 2)))));
            }
    MU_ASSERT("oblique", CAT_PartitionReslice(g, gd, i2g, g2i, d, vx, 0.5, 3.0, &r1, o1, st1,
                                              sp1) == 0);
    i = 0;
    for (z = 0; z < o1[2]; z++)
        for (y = 0; y < o1[1]; y++)
            for (x = 0; x < o1[0]; x++, i++)
            {
                const double f = (r1[i] - 1.0) / 2.0;

                point(im, st1[0] + sp1[0] * x, st1[1] + sp1[1] * y, st1[2] + sp1[2] * z, w);
                vol += f;
                for (k = 0; k < 3; k++)
                    cen[k] += f * w[k];
            }
    MU_ASSERT("the ball moved", fabs(cen[0] / vol - 4) < 0.02 && fabs(cen[1] / vol + 3) < 0.02 &&
                                    fabs(cen[2] / vol - 2) < 0.02);
    vol *= 0.125;
    MU_ASSERT("the ball changed its size", fabs(vol / (4.0 / 3.0 * M_PI * 3375.0) - 1.0) < 0.01);
    MU_ASSERT("cropped", o1[0] <= 78 && o1[1] <= 78 && o1[2] <= 78);
    free(r1);
    r1 = NULL;
    MU_ASSERT("the grid of the image", CAT_PartitionReslice(g, gd, i2g, g2i, d, vx, 0.0, 3.0, &r1,
                                                            o1, st1, sp1) == 0);
    MU_ASSERT("is not that of the image", memcmp(o1, d, sizeof(o1)) == 0 && st1[0] == 0.0 &&
                                              sp1[2] == 1.0);
    free(r1);
    for (i = 0; i < ng; i++)
        g[i] = 1.0f;
    MU_ASSERT("no content", CAT_PartitionReslice(g, gd, i2g, g2i, d, vx, 0.5, 3.0, &r1, o1, st1,
                                                 sp1) == 2);
    free(map);
    free(g);
}

int
main(void)
{
    MU_RUN_TEST(test_template_grid);
    MU_RUN_TEST(test_ras);
    MU_RUN_TEST(test_sampling);
    MU_RUN_TEST(test_reslice);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
