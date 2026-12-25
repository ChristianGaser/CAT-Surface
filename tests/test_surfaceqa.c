#include "minunit.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <bicpl.h>
#include "CAT_SurfaceQA.h"

/*
 * Glued sulci: two parallel sheets of a regular mesh facing each other.  How
 * far apart they lie, which way they face and whether they are connected
 * decides if they are in contact, so every number has a closed-form value.
 */

/* n x n vertices with a spacing of h in the plane z, two triangles per cell;
   up: normals along +z, else -z.  Appended to an existing mesh. */
static void
add_sheet(polygons_struct *p, int n, double h, double z, int up)
{
    int base = p->n_points, f = p->n_items, i, j, k;

    p->points = (Point *)realloc(p->points, sizeof(Point) * (base + n * n));
    for (j = 0; j < n; j++)
        for (i = 0; i < n; i++)
            fill_Point(p->points[base + i + n * j], i * h, j * h, z);
    p->n_points = base + n * n;
    p->n_items = f + 2 * (n - 1) * (n - 1);
    p->indices = (int *)realloc(p->indices, sizeof(int) * 3 * p->n_items);
    p->end_indices = (int *)realloc(p->end_indices, sizeof(int) * p->n_items);
    for (j = 0; j + 1 < n; j++)
        for (i = 0; i + 1 < n; i++)
        {
            int a = base + i + n * j, b = a + 1, c = a + n, d = c + 1;
            int t[6] = {a, b, d, a, d, c};

            for (k = 0; k < 2; k++, f++)
            {
                p->indices[3 * f] = t[3 * k];
                p->indices[3 * f + 1] = t[3 * k + (up ? 1 : 2)];
                p->indices[3 * f + 2] = t[3 * k + (up ? 2 : 1)];
                p->end_indices[f] = 3 * (f + 1);
            }
        }
}

static void
free_mesh(polygons_struct *p)
{
    free(p->points);
    free(p->indices);
    free(p->end_indices);
}

/* two sheets of 12 x 12 vertices, 1 mm apart from each other in the plane, a
   gap between them; the lower one faces up */
static int
contact(double gap, int upper_faces_down, CAT_GluedSulciStats *st,
        unsigned char *flags)
{
    polygons_struct p;
    int rc;

    memset(&p, 0, sizeof(p));
    add_sheet(&p, 12, 1.0, 0.0, 1);
    add_sheet(&p, 12, 1.0, gap, !upper_faces_down);
    rc = CAT_SurfGluedSulci(&p, CAT_GLUED_RADIUS, CAT_GLUED_NORMAL_DOT,
                            CAT_GLUED_HOPS, flags, st);
    free_mesh(&p);
    return rc;
}

static void test_facing_sheets(void)
{
    CAT_GluedSulciStats st;
    unsigned char flags[288];
    int i, all = 1;

    /* the vertex right above is the only one within 0.75 mm */
    MU_ASSERT("contact measured", contact(0.5, 1, &st, flags) == 0);
    MU_ASSERT("every vertex in contact", st.glued_vertices == 288);
    MU_ASSERT("one pair per position", st.contact_pairs == 144);
    MU_ASSERT("fraction", st.glued_fraction == 1.0);
    MU_ASSERT("area of both sheets", fabs(st.area - 242.0) < 1e-9);
    for (i = 0; i < 288; i++)
        if (flags[i] != 1)
            all = 0;
    MU_ASSERT("flags of all vertices", all);

    /* the distance counts up to and including the radius */
    contact(0.75, 1, &st, NULL);
    MU_ASSERT("contact at the radius", st.contact_pairs == 144);
    contact(0.7501, 1, &st, flags);
    MU_ASSERT("no contact beyond it", st.contact_pairs == 0 && st.glued_vertices == 0);
    MU_ASSERT("no flags without contact", flags[0] == 0 && flags[287] == 0);

    /* near, but facing the same way: a fold of the mesh onto itself, no sulcus */
    contact(0.5, 0, &st, NULL);
    MU_ASSERT("sheets facing the same way are not glued", st.contact_pairs == 0);
}

/* the same patch is no contact: a sharp ridge whose sides face each other */
static void test_local_geometry(void)
{
    polygons_struct p;
    CAT_GluedSulciStats st;
    const int n = 6;
    int i, j;

    memset(&p, 0, sizeof(p));
    add_sheet(&p, n, 0.3, 0.0, 1);
    /* fold the sheet along x = 0.75 into a blade 0.1 mm wide */
    for (j = 0; j < n; j++)
        for (i = 0; i < n; i++)
        {
            double s = i * 0.3 - 0.75;

            fill_Point(p.points[i + n * j], s < 0.0 ? 0.0 : 0.1, j * 0.3, fabs(s));
        }
    /* vertices of the two sides next to the crest are 1 edge apart, the next
       ones 3, the outermost 5 */
    CAT_SurfGluedSulci(&p, 0.12, -0.5, 1, NULL, &st);
    MU_ASSERT("two rows of facing pairs beyond one edge", st.contact_pairs == 2 * n);
    CAT_SurfGluedSulci(&p, 0.12, -0.5, 0, NULL, &st);
    MU_ASSERT("the ends of an edge are never a contact", st.contact_pairs == 2 * n);
    CAT_SurfGluedSulci(&p, 0.12, -0.5, 3, NULL, &st);
    MU_ASSERT("one row beyond three edges", st.contact_pairs == n);
    CAT_SurfGluedSulci(&p, 0.12, -0.5, 5, NULL, &st);
    MU_ASSERT("none beyond five", st.contact_pairs == 0);
    free_mesh(&p);
}

/* against all pairs, on a crumpled mesh with a radius of several cells, and
   with a grid that has to be coarser than the radius */
static void test_against_all_pairs(void)
{
    polygons_struct p;
    CAT_GluedSulciStats st;
    const int n = 14;
    const double radius[2] = {0.4, 0.002};
    int i, k, r, nv;

    for (r = 0; r < 2; r++)
    {
        double span = (r == 0) ? 1.0 : 1.0e3;
        long pairs = 0;

        memset(&p, 0, sizeof(p));
        add_sheet(&p, n, 1.0, 0.0, 1);
        nv = p.n_points;
        srand(3);
        for (i = 0; i < nv; i++)
            for (k = 0; k < 3; k++)
                p.points[i].coords[k] = (float)(3.0 * span * rand() / RAND_MAX);
        if (r == 1) /* two vertices in contact, far apart in the mesh */
            for (k = 0; k < 3; k++)
                p.points[nv - 1].coords[k] = p.points[0].coords[k];
        /* normal_dot 2: every direction counts, so only distance and mesh
           decide, and both can be counted here */
        for (i = 0; i < nv; i++)
        {
            int j;

            for (j = i + 1; j < nv; j++)
            {
                double d2 = 0.0;
                int dx = abs(i % n - j % n), dy = abs(i / n - j / n);
                /* edges: right, up and the diagonal up-right */
                int same = ((i % n - j % n) * (i / n - j / n) >= 0)
                               ? (dx > dy ? dx : dy)
                               : dx + dy;

                for (k = 0; k < 3; k++)
                {
                    double d = (double)p.points[i].coords[k] - p.points[j].coords[k];
                    d2 += d * d;
                }
                if (d2 <= radius[r] * radius[r] && same > 2)
                    pairs++;
            }
        }
        MU_ASSERT("measured", CAT_SurfGluedSulci(&p, radius[r], 2.0, 2, NULL, &st) == 0);
        MU_ASSERT("pairs there", pairs > 0);
        MU_ASSERT("the pairs of an exhaustive search", st.contact_pairs == pairs);
        free_mesh(&p);
    }
}

static void test_glued_invalid(void)
{
    polygons_struct p;
    CAT_GluedSulciStats st;

    memset(&p, 0, sizeof(p));
    MU_ASSERT("no surface", CAT_SurfGluedSulci(NULL, 0.75, -0.5, 2, NULL, &st) == 1);
    MU_ASSERT("an empty surface has nothing glued",
              CAT_SurfGluedSulci(&p, 0.75, -0.5, 2, NULL, &st) == 0 &&
                  st.glued_vertices == 0 && st.glued_fraction == 0.0);
    add_sheet(&p, 3, 1.0, 0.0, 1);
    MU_ASSERT("radius 0", CAT_SurfGluedSulci(&p, 0.0, -0.5, 2, NULL, &st) == 1);
    MU_ASSERT("radius not finite", CAT_SurfGluedSulci(&p, NAN, -0.5, 2, NULL, &st) == 1);
    MU_ASSERT("no result", CAT_SurfGluedSulci(&p, 0.75, -0.5, 2, NULL, NULL) == 1);
    p.points[4].coords[1] = NAN;
    MU_ASSERT("a coordinate that is not finite",
              CAT_SurfGluedSulci(&p, 0.75, -0.5, 2, NULL, &st) == 1);
    free_mesh(&p);
}

static void test_thickness_shape(void)
{
    /* values >= 1: 1 2 2 4, mean 2.25, m2 = 1.1875, m3 = 0.84375 */
    const double t[7] = {4.0, 0.2, 2.0, NAN, 1.0, 2.0, INFINITY};
    const double few[4] = {0.1, 0.2, 2.0, NAN};
    const double flat[3] = {2.3, 2.3, 2.3};
    CAT_ThicknessShapeStats s;

    MU_ASSERT("shape measured", CAT_ThicknessShape(t, 7, 1.0, 1.6, &s) == 0);
    MU_ASSERT("finite values", s.n_vertices == 5);
    MU_ASSERT("median", s.median == 2.0);
    MU_ASSERT("one value above 1.6 times the median", fabs(s.high_fraction - 0.2) < 1e-15);
    MU_ASSERT("skewness of the values from the cut on",
              fabs(s.upper_skewness - 0.84375 / pow(1.1875, 1.5)) < 1e-14);

    CAT_ThicknessShape(t, 3, 1.0, 1.6, &s);
    MU_ASSERT("median of three", s.median == 2.0);
    CAT_ThicknessShape(t, 2, 1.0, 1.6, &s);
    MU_ASSERT("median of two is their mean", fabs(s.median - 2.1) < 1e-15);

    CAT_ThicknessShape(few, 4, 1.0, 1.6, &s);
    MU_ASSERT("no skewness of one value", isnan(s.upper_skewness) && s.median == 0.2);
    CAT_ThicknessShape(flat, 3, 1.0, 1.6, &s);
    MU_ASSERT("equal values are not skewed", s.upper_skewness == 0.0);
    CAT_ThicknessShape(few + 3, 1, 1.0, 1.6, &s);
    MU_ASSERT("nothing without a finite value",
              s.n_vertices == 0 && isnan(s.median) && isnan(s.high_fraction));
    MU_ASSERT("no values", CAT_ThicknessShape(NULL, 3, 1.0, 1.6, &s) == 1);
    MU_ASSERT("no result", CAT_ThicknessShape(t, 3, 1.0, 1.6, NULL) == 1);
}

int main(void)
{
    MU_RUN_TEST(test_facing_sheets);
    MU_RUN_TEST(test_local_geometry);
    MU_RUN_TEST(test_against_all_pairs);
    MU_RUN_TEST(test_glued_invalid);
    MU_RUN_TEST(test_thickness_shape);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
