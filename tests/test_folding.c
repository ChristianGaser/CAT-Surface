#include "minunit.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include <bicpl.h>
#include "CAT_Math.h"
#include "CAT_Smooth.h"
#include "CAT_CorrectThicknessFolding.h"

/*
 * The folding correction is restricted to positive mean curvature, which with
 * outward normals is convex, i.e. gyral, cortex.  That has to be the sign of
 * the geometry: the curvature used to be centred first, so a handful of
 * degenerate vertices with |H| ~ 1e4 could move the mean and flip the
 * selection for almost the whole hemisphere.  A sphere is the cleanest case --
 * convex everywhere, or concave everywhere once turned inside out, while the
 * centred curvature splits either of them in half.
 */

#define SPHERE_R 30.0

/* smooth, low-order shape and thickness pattern on the unit sphere */
static double
pattern(double x, double y, double z)
{
    return x * y + 0.5 * z * z;
}

/* sphere with a gentle l = 2 bump: convex everywhere, curvature not constant */
static void
make_bumpy_sphere(polygons_struct *p, int inside_out)
{
    Point centre;
    int i;

    fill_Point(centre, 0.0, 0.0, 0.0);
    create_tetrahedral_sphere(&centre, 1.0, 1.0, 1.0, 20480, p);

    for (i = 0; i < p->n_points; i++)
    {
        double x = Point_x(p->points[i]);
        double y = Point_y(p->points[i]);
        double z = Point_z(p->points[i]);
        double len = sqrt(x * x + y * y + z * z);
        double r;

        x /= len;
        y /= len;
        z /= len;
        r = SPHERE_R * (1.0 + 0.03 * pattern(x, y, z));
        fill_Point(p->points[i], r * x, r * y, r * z);
    }

    /* reversing every triangle turns the normals inward, which makes the
       same shape concave everywhere */
    if (inside_out)
    {
        for (i = 0; i < p->n_items; i++)
        {
            int k = POINT_INDEX(p->end_indices, i, 1);
            int tmp = p->indices[k];
            p->indices[k] = p->indices[k + 1];
            p->indices[k + 1] = tmp;
        }
    }
    compute_polygon_normals(p);
}

static double *
make_thickness(const polygons_struct *p)
{
    double *t = (double *)malloc(sizeof(double) * p->n_points);
    int i;

    for (i = 0; i < p->n_points; i++)
    {
        double x = Point_x(p->points[i]) / SPHERE_R;
        double y = Point_y(p->points[i]) / SPHERE_R;
        double z = Point_z(p->points[i]) / SPHERE_R;
        t[i] = 2.5 + 0.5 * pattern(x, y, z);
    }
    return t;
}

/* fraction of vertices the correction changed */
static double
changed_fraction(int inside_out)
{
    object_struct *obj = create_object(POLYGONS);
    polygons_struct *p = get_polygons_ptr(obj);
    double *t, *t0;
    int i, n_changed = 0;

    make_bumpy_sphere(p, inside_out);
    t = make_thickness(p);
    t0 = make_thickness(p);

    MU_ASSERT("folding correction succeeds",
              CAT_CorrectThicknessFoldingWeighted(p, p->n_points, t, 1.0) == OK);

    for (i = 0; i < p->n_points; i++)
        if (fabs(t[i] - t0[i]) > 1e-9)
            n_changed++;

    free(t);
    free(t0);
    i = p->n_points;
    delete_object(obj);
    return (double)n_changed / (double)i;
}

static void test_convex_surface_corrected(void)
{
    double f = changed_fraction(0);

    /* the centred curvature put about half of the sphere on either side */
    MU_ASSERT("a convex surface is corrected everywhere", f > 0.99);
}

static void test_concave_surface_untouched(void)
{
    double f = changed_fraction(1);

    MU_ASSERT("a concave surface has no convex vertices to correct", f == 0.0);
}

/*
 * A folded sphere: ridges and valleys about 10 mm apart, so that the shape
 * varies over the whole range from cup to cap.
 */
static double
fold(double x, double y, double z)
{
    return sin(9.0 * x) * sin(9.0 * y) + sin(9.0 * z);
}

static void
make_folded_sphere(polygons_struct *p)
{
    Point centre;
    int i;

    fill_Point(centre, 0.0, 0.0, 0.0);
    create_tetrahedral_sphere(&centre, 1.0, 1.0, 1.0, 20480, p);

    for (i = 0; i < p->n_points; i++)
    {
        double x = Point_x(p->points[i]);
        double y = Point_y(p->points[i]);
        double z = Point_z(p->points[i]);
        double len = sqrt(x * x + y * y + z * z);
        double r;

        x /= len;
        y /= len;
        z /= len;
        r = SPHERE_R * (1.0 + 0.04 * fold(x, y, z));
        fill_Point(p->points[i], r * x, r * y, r * z);
    }
    compute_polygon_normals(p);
}

/* thickness that is larger on the ridges, plus a variation of its own that
   has nothing to do with the folding */
static double *
make_folded_thickness(const polygons_struct *p)
{
    double *t = (double *)malloc(sizeof(double) * p->n_points);
    int i;

    for (i = 0; i < p->n_points; i++)
    {
        double x = Point_x(p->points[i]);
        double y = Point_y(p->points[i]);
        double z = Point_z(p->points[i]);
        double len = sqrt(x * x + y * y + z * z);

        x /= len;
        y /= len;
        z /= len;
        t[i] = 2.5 + 0.2 * fold(x, y, z) + 0.2 * sin(2.0 * x + 3.0 * y);
    }
    return t;
}

/*
 * A few collapsed triangles must not change the correction anywhere else.
 * Averaged and repaired central surfaces have vertices with an edge of some
 * hundredths of a millimetre, where the curvature reaches 1e2 to 1e5 per mm.
 * As regressors the unbounded curvature measures were fitted to these few
 * vertices, and the correction of the whole hemisphere depended on how
 * degenerate they were: 0.051 or 0.091 mm (SD) for two runs of one scan.
 */
#define N_COLLAPSED 20

static void test_degenerate_vertices_have_no_leverage(void)
{
    object_struct *obj_a = create_object(POLYGONS);
    object_struct *obj_b = create_object(POLYGONS);
    polygons_struct *a = get_polygons_ptr(obj_a);
    polygons_struct *b = get_polygons_ptr(obj_b);
    Point moved[N_COLLAPSED];
    double *ta, *tb, *t0, sd = 0.0, worst = 0.0;
    int *n_neighbours, **neighbours;
    int i, j, k, n_far = 0;

    make_folded_sphere(a);
    make_folded_sphere(b);
    ta = make_folded_thickness(a);
    tb = make_folded_thickness(a);
    t0 = make_folded_thickness(a);

    get_all_polygon_point_neighbours(b, &n_neighbours, &neighbours);
    for (k = 0; k < N_COLLAPSED; k++)
    {
        /* 0.002 to 0.04 mm from a neighbour and above it, so that the normals
           differ over a tiny distance: that is what makes the curvature
           explode, a vertex moved within a smooth surface does not */
        int v = 100 + k * (b->n_points / (N_COLLAPSED + 1));
        int q = neighbours[v][0];
        double height = 0.002 * (double)(1 + k);

        moved[k] = a->points[v];
        for (j = 0; j < N_DIMENSIONS; j++)
            Point_coord(b->points[v], j) = (Point_coord_type)
                (Point_coord(a->points[q], j) +
                 0.1 * height * (Point_coord(a->points[v], j) -
                                 Point_coord(a->points[q], j)) +
                 height * Point_coord(a->points[q], j) / SPHERE_R);
    }
    delete_all_polygon_point_neighbours(n_neighbours, neighbours);
    compute_polygon_normals(b);

    MU_ASSERT("correction of the regular mesh succeeds",
              CAT_CorrectThicknessFoldingWeighted(a, a->n_points, ta, 1.0) == OK);
    MU_ASSERT("correction of the degenerate mesh succeeds",
              CAT_CorrectThicknessFoldingWeighted(b, b->n_points, tb, 1.0) == OK);

    for (i = 0; i < a->n_points; i++)
    {
        for (k = 0; k < N_COLLAPSED; k++)
            if (distance_between_points(&a->points[i], &moved[k]) < 8.0)
                break;
        if (k < N_COLLAPSED)
            continue;
        n_far++;
        sd += (ta[i] - t0[i]) * (ta[i] - t0[i]);
        worst = fmax(worst, fabs(tb[i] - ta[i]));
    }
    sd = sqrt(sd / (double)n_far);
    printf("  degenerate vertices: correction %.4f mm (RMS), largest change "
           "8 mm away %.4f mm\n", sd, worst);

    MU_ASSERT("most vertices are far from the collapsed ones",
              n_far > a->n_points / 3);
    MU_ASSERT("there is a correction to compare", sd > 0.03);
    MU_ASSERT("collapsed triangles do not change the correction elsewhere",
              worst < 0.1 * sd);

    free(ta);
    free(tb);
    free(t0);
    delete_object(obj_a);
    delete_object(obj_b);
}

/* slope of the thickness on the height of the folds, ridges only */
static double
ridge_slope(const polygons_struct *p, const double *t)
{
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    int i, n = 0;

    for (i = 0; i < p->n_points; i++)
    {
        double x = Point_x(p->points[i]);
        double y = Point_y(p->points[i]);
        double z = Point_z(p->points[i]);
        double f = (sqrt(x * x + y * y + z * z) / SPHERE_R - 1.0) / 0.04;

        if (f <= 0.5)
            continue;
        n++;
        sx += f;
        sy += t[i];
        sxx += f * f;
        sxy += f * t[i];
    }
    return (sxy - sx * sy / n) / (sxx - sx * sx / n);
}

/* what the correction is for: thickness follows the folding less afterwards */
static void test_folding_dependence_reduced(void)
{
    object_struct *obj = create_object(POLYGONS);
    polygons_struct *p = get_polygons_ptr(obj);
    double *t, before, after;

    make_folded_sphere(p);
    t = make_folded_thickness(p);
    before = ridge_slope(p, t);
    MU_ASSERT("folding correction succeeds",
              CAT_CorrectThicknessFolding(p, p->n_points, t) == OK);
    after = ridge_slope(p, t);
    printf("  thickness per fold height on the ridges: %.4f -> %.4f mm\n",
           before, after);
    MU_ASSERT("the phantom has thicker ridges", before > 0.1);
    MU_ASSERT("the correction reduces that", fabs(after) < 0.8 * before);

    free(t);
    delete_object(obj);
}

/* the shape index of a flat vertex is 0/0 and must not spread */
static void test_flat_patch_is_finite(void)
{
    object_struct *obj = create_object(POLYGONS);
    polygons_struct *p = get_polygons_ptr(obj);
    double *t;
    int i, n_flat = 0, n_bad = 0;

    make_folded_sphere(p);
    t = make_folded_thickness(p);
    for (i = 0; i < p->n_points; i++)
        if (Point_z(p->points[i]) > 0.8 * SPHERE_R)
        {
            Point_z(p->points[i]) = (Point_coord_type)(0.8 * SPHERE_R);
            n_flat++;
        }
    compute_polygon_normals(p);

    MU_ASSERT("folding correction succeeds",
              CAT_CorrectThicknessFoldingWeighted(p, p->n_points, t, 1.0) == OK);
    for (i = 0; i < p->n_points; i++)
        if (!isfinite(t[i]))
            n_bad++;
    MU_ASSERT("the mesh has a flat patch", n_flat > 100);
    MU_ASSERT("a flat patch gives finite thickness everywhere", n_bad == 0);

    free(t);
    delete_object(obj);
}

/* pinv of a rank-deficient matrix must satisfy the Moore-Penrose conditions */
static void test_pinv_rank_deficient(void)
{
    const int m = 6, n = 3;
    double **A, **Ainv, **AAi, **AAiA, **AiA, **AiAAi;
    double err1 = 0.0, err2 = 0.0;
    int i, j, rank, round;

    ALLOC2D(A, m, n);
    for (i = 0; i < m; i++)
    {
        A[i][0] = 1.0;
        A[i][1] = (double)i;
        A[i][2] = 2.0 + 3.0 * (double)i; /* = 2*col0 + 3*col1 */
    }

    /* the unused part of S used to be left uninitialized, so poison what the
       allocator may hand back before each attempt */
    for (round = 0; round < 4; round++)
    {
        double **junk;
        ALLOC2D(junk, n, n);
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                junk[i][j] = 1e30;
        FREE2D(junk);

        ALLOC2D(Ainv, n, m);
        ALLOC2D(AAi, m, m);
        ALLOC2D(AAiA, m, n);
        ALLOC2D(AiA, n, n);
        ALLOC2D(AiAAi, n, m);

        rank = pinv(m, n, A, Ainv);
        MU_ASSERT("rank of the deficient matrix is 2", rank == 2);

        matrix_multiply(m, n, m, A, Ainv, AAi);
        matrix_multiply(m, m, n, AAi, A, AAiA);
        matrix_multiply(n, m, n, Ainv, A, AiA);
        matrix_multiply(n, n, m, AiA, Ainv, AiAAi);

        for (i = 0; i < m; i++)
            for (j = 0; j < n; j++)
            {
                err1 = fmax(err1, fabs(AAiA[i][j] - A[i][j]));
                err2 = fmax(err2, fabs(AiAAi[j][i] - Ainv[j][i]));
            }

        FREE2D(Ainv);
        FREE2D(AAi);
        FREE2D(AAiA);
        FREE2D(AiA);
        FREE2D(AiAAi);
    }
    FREE2D(A);

    MU_ASSERT("A * pinv(A) * A == A", err1 < 1e-8);
    MU_ASSERT("pinv(A) * A * pinv(A) == pinv(A)", err2 < 1e-8);
}

int main(void)
{
    MU_RUN_TEST(test_pinv_rank_deficient);
    MU_RUN_TEST(test_convex_surface_corrected);
    MU_RUN_TEST(test_concave_surface_untouched);
    MU_RUN_TEST(test_folding_dependence_reduced);
    MU_RUN_TEST(test_degenerate_vertices_have_no_leverage);
    MU_RUN_TEST(test_flat_patch_is_finite);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
