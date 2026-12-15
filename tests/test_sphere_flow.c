#include "minunit.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <bicpl.h>
#include "CAT_Surf.h"
#include "CAT_SphereFlow.h"
#include "CAT_SphereUntangle.h"

/*
 * Flow of a closed surface to a sphere (CAT_SphereFlow).
 *
 * The test surface is a thick bowl: the lower half of a sphere with a shell
 * of a fifth of its radius, open at the top.  It is far from star-shaped: its
 * vertex centroid lies in the hollow, and projected radially from there both
 * the inner and the outer shell cover the same cap in opposite directions
 * (degree 0), as a failed inflation leaves a hemisphere with a lesion cavity.
 * After the flow the projection has to be a spherical map without a single
 * flipped triangle.  A sphere has to stay a sphere, and an elongated
 * ellipsoid has to become round.
 */

#define N_TRIANGLES 20480

/** \brief Regular sphere mesh of radius 1 around the origin. */
static void
make_sphere(polygons_struct *p)
{
    Point centre;

    fill_Point(centre, 0.0, 0.0, 0.0);
    create_tetrahedral_sphere(&centre, 1.0, 1.0, 1.0, N_TRIANGLES, p);
}

/** \brief The sphere turned into a thick bowl (see above), 50 mm across. */
static void
make_bowl(polygons_struct *p)
{
    int i;

    make_sphere(p);
    for (i = 0; i < p->n_points; i++)
    {
        double x = Point_x(p->points[i]), y = Point_y(p->points[i]);
        double z = Point_z(p->points[i]);
        double r = sqrt(x * x + y * y + z * z);
        double theta = acos(z / r), lon = atan2(y, x), s = theta / PI;
        double u = (s < 0.5) ? (0.5 - s) / 0.5 : (s - 0.5) / 0.5;
        double phi = 0.5 * PI + u * 0.5 * PI;
        double rho = (s < 0.5) ? 0.8 : 1.0;

        /* round the rim over a narrow band */
        if (fabs(s - 0.5) < 0.03)
            rho = 0.9 + 0.1 * sin((s - 0.5) / 0.03 * PI / 2.0);
        fill_Point(p->points[i], 50.0 * rho * sin(phi) * cos(lon),
                   50.0 * rho * sin(phi) * sin(lon), 50.0 * rho * cos(phi));
    }
}

/** \brief Radius variation (SD/mean) around the origin, where the flow
 *  leaves the area centroid. */
static double
radius_variation(polygons_struct *p)
{
    double rm = 0.0, rs = 0.0;
    int i;

    for (i = 0; i < p->n_points; i++)
    {
        double x = Point_x(p->points[i]), y = Point_y(p->points[i]);
        double z = Point_z(p->points[i]), r2 = x * x + y * y + z * z;

        rm += sqrt(r2);
        rs += r2;
    }
    rm /= p->n_points;
    return sqrt(fmax(0.0, rs / p->n_points - rm * rm)) / rm;
}

/** \brief The bowl is no map before the flow and a fold-free one after it. */
static void
test_flow_bowl(void)
{
    polygons_struct bowl;
    CAT_SphereMapStats st;
    double origin[3] = {0.0, 0.0, 0.0};
    char msg[256];
    int steps;

    make_bowl(&bowl);
    CAT_SphereMapCheck(&bowl, NULL, &st, NULL, 0);
    snprintf(msg, sizeof(msg), "bowl: no map before (degree %g)", st.degree);
    MU_ASSERT(msg, fabs(st.degree) < 0.01);

    steps = CAT_SphereFlow(&bowl, 0);
    MU_ASSERT("bowl: flow runs", steps > 0);
    snprintf(msg, sizeof(msg), "bowl: round after the flow (%g)",
             radius_variation(&bowl));
    MU_ASSERT(msg, radius_variation(&bowl) < 0.05);
    MU_ASSERT("bowl: a map after the flow",
              CAT_SphereMapCheck(&bowl, origin, &st, NULL, 0) == 0);
    snprintf(msg, sizeof(msg), "bowl: nothing flipped (%g), degree %g",
             st.folded, st.degree);
    MU_ASSERT(msg, st.folded == 0.0 && fabs(st.degree - 1.0) < 1e-6);
    delete_polygons(&bowl);
}

/** \brief A sphere is a fixed point; an ellipsoid becomes round. */
static void
test_flow_sphere_and_ellipsoid(void)
{
    polygons_struct p;
    char msg[256];
    int i, steps;

    make_sphere(&p);
    steps = CAT_SphereFlow(&p, 0);
    MU_ASSERT("sphere: round at once", steps == 0);
    delete_polygons(&p);

    make_sphere(&p);
    for (i = 0; i < p.n_points; i++)
        fill_Point(p.points[i], 80.0 * Point_x(p.points[i]),
                   45.0 * Point_y(p.points[i]), 30.0 * Point_z(p.points[i]));
    steps = CAT_SphereFlow(&p, 0);
    snprintf(msg, sizeof(msg), "ellipsoid: round after %d steps (%g)", steps,
             radius_variation(&p));
    MU_ASSERT(msg, steps > 0 && radius_variation(&p) < 0.05);
    MU_ASSERT("ellipsoid: a map",
              CAT_SphereMapCheck(&p, NULL, NULL, NULL, 0) == 0);
    delete_polygons(&p);
}

/** \brief surf_to_sphere() maps the bowl to a sphere. */
static void
test_surf_to_sphere_bowl(void)
{
    polygons_struct bowl;

    make_bowl(&bowl);
    surf_to_sphere(&bowl, 6, 0);
    MU_ASSERT("bowl: surf_to_sphere gives a map",
              CAT_SphereMapCheck(&bowl, NULL, NULL, NULL, 0) == 0);
    delete_polygons(&bowl);
}

int main(void)
{
    MU_RUN_TEST(test_flow_bowl);
    MU_RUN_TEST(test_flow_sphere_and_ellipsoid);
    MU_RUN_TEST(test_surf_to_sphere_bowl);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
