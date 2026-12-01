#include "minunit.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <bicpl.h>
#include "CAT_NiftiLib.h"
#include "CAT_BBReg.h"

/*
 * Boundary-based registration on a synthetic white surface.
 *
 * The surface is a folded, off-centre ellipsoid without symmetry.  The
 * moving volume is a BOLD-like image of it -- white matter 6% darker than
 * grey matter -- computed at the positions the true transform maps each
 * voxel back to, so no interpolation of test data enters, plus noise.  The
 * error of an estimate is the mean distance between the positions the
 * estimated and the true transform give the surface's vertices, which does
 * not depend on how the transform is parametrised.
 *
 * WM and GM are sampled 1.5 mm from the surface on either side, and there is
 * no third tissue beyond the grey matter, so that the true transform is the
 * minimum of the cost.  Otherwise it is not for scales: the contrast peaks
 * where the boundary lies midway between the two samples, which a rigid
 * transform cannot reach around a closed surface but a scale can -- with 2
 * and 1 mm the scales came out 1% too large, and tissue brighter than grey
 * matter 3 mm outside the boundary added another 1.5%.
 *
 * The cost needs the direction of the contrast (Greve & Fischl 2009), and a
 * surface registered with the wrong one does not find the boundary.  Without
 * one CAT_BBReg_optimise() has to find it.  This surface is too smooth to
 * show why that happens after the registration and not at the start: a few
 * mm off, a folded cortex lies on the opposite bank of its sulci, and the
 * mean contrast there is that of chance (right for 2 of 21 starts on a real
 * BOLD reference).
 */

#define NX 64
#define NY 72
#define NZ 60
#define VOX 2.5

static const double shape_centre[3] = {4.0, -10.0, 12.0};

/* Grey minus white matter of the moving image, in percent of grey matter:
 * 6 is BOLD-like, -6 T1-like, 0 an image without contrast */
static double gm_minus_wm = 6.0;

/** \brief Radius of the surface in the unit direction (ux, uy, uz). */
static double
surface_radius(double ux, double uy, double uz)
{
    double bx = ux - 0.6, by = uy - 0.3, bz = uz - 0.74;
    double r = 1.0 / sqrt(ux * ux / (55.0 * 55.0) + uy * uy / (68.0 * 68.0) +
                          uz * uz / (48.0 * 48.0));

    r += 3.0 * cos(7.0 * atan2(uy, ux)) * (1.0 - uz * uz);
    r += 2.0 * cos(5.0 * acos(uz));
    r += 4.0 * exp(-(bx * bx + by * by + bz * bz) / 0.1);
    return r;
}

/** \brief Intensity at a fixed-space position: GM 100, WM 100 - gm_minus_wm. */
static double
intensity(double x, double y, double z)
{
    double dx = x - shape_centre[0], dy = y - shape_centre[1], dz = z - shape_centre[2];
    double len = sqrt(dx * dx + dy * dy + dz * dz), s;

    if (len < 1e-9)
        return 60.0;
    /* radial distance to the surface, negative inside */
    s = len - surface_radius(dx / len, dy / len, dz / len);
    return (100.0 - gm_minus_wm) + gm_minus_wm / (1.0 + exp(-s / 0.6));
}

static double
gauss(unsigned long *state)
{
    double u1, u2;

    *state = *state * 6364136223846793005UL + 1442695040888963407UL;
    u1 = ((*state >> 11) + 0.5) / 9007199254740992.0;
    *state = *state * 6364136223846793005UL + 1442695040888963407UL;
    u2 = ((*state >> 11) + 0.5) / 9007199254740992.0;
    return sqrt(-2.0 * log(u1)) * cos(6.283185307179586 * u2);
}

/** \brief The white surface: a tetrahedral sphere pushed out to surface_radius(). */
static void
make_surface(polygons_struct *p)
{
    Point origin;
    int i;

    fill_Point(origin, 0.0, 0.0, 0.0);
    create_tetrahedral_sphere(&origin, 1.0, 1.0, 1.0, 20480, p);
    for (i = 0; i < p->n_points; i++)
    {
        double x = Point_x(p->points[i]), y = Point_y(p->points[i]);
        double z = Point_z(p->points[i]), len = sqrt(x * x + y * y + z * z), r;

        x /= len;
        y /= len;
        z /= len;
        r = surface_radius(x, y, z);
        fill_Point(p->points[i], shape_centre[0] + r * x, shape_centre[1] + r * y,
                   shape_centre[2] + r * z);
    }
    compute_polygon_normals(p);
}

/** \brief Header of the moving grid: VOX mm voxels centred on the origin. */
static nifti_image *
make_header(void)
{
    int dims[8] = {3, NX, NY, NZ, 1, 1, 1, 1}, n[3] = {NX, NY, NZ}, i, j;
    nifti_image *nii = nifti_make_new_nim(dims, DT_FLOAT32, 0);

    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++)
            nii->sto_xyz.m[i][j] = (i == j) ? (i < 3 ? (float)VOX : 1.0f) : 0.0f;
    for (i = 0; i < 3; i++)
        nii->sto_xyz.m[i][3] = (float)(-0.5 * (n[i] - 1) * VOX);
    nii->sto_ijk = nifti_mat44_inverse(nii->sto_xyz);
    nii->sform_code = NIFTI_XFORM_SCANNER_ANAT;
    nii->dx = nii->dy = nii->dz = VOX;
    return nii;
}

/** \brief The moving image of a fixed -> moving transform m, with noise of sd 1. */
static float *
make_volume(const nifti_image *nii, const double m[16], unsigned long seed)
{
    float *vol = (float *)malloc(sizeof(float) * NX * NY * NZ);
    unsigned long state = seed;
    double inv[16];
    int x, y, z, r;

    CAT_BBReg_invert_affine(m, inv);
    for (z = 0; z < NZ; z++)
        for (y = 0; y < NY; y++)
            for (x = 0; x < NX; x++)
            {
                double w[3], f[3];

                for (r = 0; r < 3; r++)
                    w[r] = nii->sto_xyz.m[r][0] * x + nii->sto_xyz.m[r][1] * y +
                           nii->sto_xyz.m[r][2] * z + nii->sto_xyz.m[r][3];
                for (r = 0; r < 3; r++)
                    f[r] = inv[4 * r] * w[0] + inv[4 * r + 1] * w[1] +
                           inv[4 * r + 2] * w[2] + inv[4 * r + 3];
                vol[x + NX * (y + NY * z)] =
                    (float)(intensity(f[0], f[1], f[2]) + gauss(&state));
            }
    return vol;
}

/** \brief Mean distance (mm) between the vertex positions of two transforms. */
static double
vertex_error(const polygons_struct *p, const double a[16], const double b[16])
{
    double sum = 0.0;
    int i, r;

    for (i = 0; i < p->n_points; i++)
    {
        double v[3] = {Point_x(p->points[i]), Point_y(p->points[i]),
                       Point_z(p->points[i])}, d2 = 0.0;

        for (r = 0; r < 3; r++)
        {
            double e = (a[4 * r] - b[4 * r]) * v[0] + (a[4 * r + 1] - b[4 * r + 1]) * v[1] +
                       (a[4 * r + 2] - b[4 * r + 2]) * v[2] + (a[4 * r + 3] - b[4 * r + 3]);
            d2 += e * e;
        }
        sum += sqrt(d2);
    }
    return sum / p->n_points;
}

/**
 * \brief Register the volume of transform truth with dof degrees of freedom.
 *
 * As CAT_SurfBBReg does: the rigid grid search and Powell refinement, then
 * for 9 and 12 DOF the affine refinement, with the contrast direction
 * invert_contrast (negative: to be found).  Returns the mean vertex error.
 */
static double
register_dof(const polygons_struct *p, const double truth[16], int dof,
             int invert_contrast)
{
    nifti_image *nii = make_header();
    int dims[3] = {NX, NY, NZ};
    float *vol = make_volume(nii, truth, 7);
    CAT_SurfData sd;
    CAT_RigidParams p0 = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, pr;
    double m[16], err;

    sd.surface = (polygons_struct *)p;
    sd.cortex_mask = NULL;
    sd.thickness = NULL;
    sd.gm_proj_frac = 0.0;

    CAT_BBReg_optimise(&p0, &pr, &sd, 1, vol, nii, dims, 1.5, 1.5, 0.5,
                       invert_contrast, 4.0, 0.07, 2, 200, 1e-6, 0);
    if (dof > 6)
    {
        CAT_AffineParams a0, a;

        CAT_BBReg_affine_init(&pr, &sd, 1, &a0);
        CAT_BBReg_optimise_affine(&a0, &a, dof, &sd, 1, vol, nii, dims, 1.5, 1.5,
                                  0.5, invert_contrast, 200, 1e-6, 0);
        CAT_BBReg_affine_to_matrix(&a, m);
    }
    else
        CAT_BBReg_params_to_matrix(&pr, m);
    err = vertex_error(p, m, truth);

    free(vol);
    nifti_image_free(nii);
    return err;
}

/** \brief Without scales and shears the affine matrix is the rigid one; the inverse inverts. */
static void
test_affine_matrix(void)
{
    CAT_RigidParams r = {1.5, -2.0, 0.7, 0.03, -0.02, 0.05};
    CAT_AffineParams a;
    double mr[16], ma[16], inv[16], prod[16], dev = 0.0;
    int i, j, k;

    a.rigid = r;
    a.sx = a.sy = a.sz = 1.0;
    a.hxy = a.hxz = a.hyz = 0.0;
    a.centre[0] = 12.0;
    a.centre[1] = -30.0;
    a.centre[2] = 25.0;
    CAT_BBReg_params_to_matrix(&r, mr);
    CAT_BBReg_affine_to_matrix(&a, ma);
    MU_ASSERT("affine: unit scales give exactly the rigid matrix",
              memcmp(mr, ma, sizeof(mr)) == 0);

    /* the centre goes where the rigid core takes it */
    a.sx = 1.05;
    a.sy = 0.96;
    a.sz = 1.02;
    a.hxy = 0.03;
    a.hxz = -0.02;
    a.hyz = 0.01;
    CAT_BBReg_affine_to_matrix(&a, ma);
    for (i = 0; i < 3; i++)
    {
        double ea = ma[4 * i + 3], er = mr[4 * i + 3];
        for (j = 0; j < 3; j++)
        {
            ea += ma[4 * i + j] * a.centre[j];
            er += mr[4 * i + j] * a.centre[j];
        }
        dev = fmax(dev, fabs(ea - er));
    }
    MU_ASSERT("affine: scales and shears keep the centre", dev < 1e-9);

    CAT_BBReg_invert_affine(ma, inv);
    dev = 0.0;
    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++)
        {
            double s = 0.0;
            for (k = 0; k < 4; k++)
                s += ma[4 * i + k] * inv[4 * k + j];
            prod[4 * i + j] = s;
            dev = fmax(dev, fabs(prod[4 * i + j] - (i == j ? 1.0 : 0.0)));
        }
    MU_ASSERT("affine: the inverse inverts", dev < 1e-12);
}

/** \brief A rigid motion is recovered with 6 DOF. */
static void
test_rigid(void)
{
    polygons_struct p;
    CAT_RigidParams truth = {1.5, -1.0, 0.8, 0.03, -0.02, 0.025};
    double m[16], err;

    make_surface(&p);
    CAT_BBReg_params_to_matrix(&truth, m);
    err = register_dof(&p, m, 6, 1);
    if (err >= 0.2)
        printf("  rigid: %.3f mm\n", err);
    MU_ASSERT("rigid: recovered within 0.2 mm", err < 0.2);
    delete_polygons(&p);
}

/**
 * \brief Scales need 9 DOF, and shears 12.
 *
 * Scales of 3-4% displace the cortex by up to 2.5 mm, shears of 2-3% by up
 * to 2 mm: more than a rigid transform can absorb.  Where Powell stops with
 * 12 parameters depends on the noise: over four seeds the error of the
 * shears ranges from 0.14 to 0.33 mm (0.29 for the seed used here), with
 * this cost and with the one that took either sign of the contrast alike.
 */
static void
test_affine(void)
{
    polygons_struct p;
    CAT_AffineParams a;
    double m[16], e6, e9, e12;

    make_surface(&p);
    a.rigid.tx = 1.0;
    a.rigid.ty = -0.8;
    a.rigid.tz = 0.6;
    a.rigid.rx = 0.02;
    a.rigid.ry = -0.015;
    a.rigid.rz = 0.01;
    a.sx = 1.04;
    a.sy = 0.97;
    a.sz = 1.03;
    a.hxy = a.hxz = a.hyz = 0.0;
    memcpy(a.centre, shape_centre, sizeof(a.centre));

    CAT_BBReg_affine_to_matrix(&a, m);
    e6 = register_dof(&p, m, 6, 1);
    e9 = register_dof(&p, m, 9, 1);
    if (e9 >= 0.3 || e6 <= 1.0)
        printf("  scales: 6 DOF %.3f mm, 9 DOF %.3f mm\n", e6, e9);
    MU_ASSERT("scales: 6 DOF cannot fit them", e6 > 1.0);
    MU_ASSERT("scales: 9 DOF recover them within 0.3 mm", e9 < 0.3);

    a.hxy = 0.03;
    a.hxz = -0.02;
    a.hyz = 0.025;
    CAT_BBReg_affine_to_matrix(&a, m);
    e9 = register_dof(&p, m, 9, 1);
    e12 = register_dof(&p, m, 12, 1);
    if (e12 >= 0.45 || e9 <= 2.0 * e12)
        printf("  shears: 9 DOF %.3f mm, 12 DOF %.3f mm\n", e9, e12);
    MU_ASSERT("shears: 9 DOF fit them worse than 12", e9 > 2.0 * e12);
    MU_ASSERT("shears: 12 DOF recover them within 0.45 mm", e12 < 0.45);

    delete_polygons(&p);
}

/** \brief Cost of the identity for the volume of the identity. */
static double
cost_at(const polygons_struct *p, const double m[16], int invert_contrast)
{
    nifti_image *nii = make_header();
    int dims[3] = {NX, NY, NZ};
    double ident[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1}, c;
    float *vol = make_volume(nii, ident, 7);
    CAT_SurfData sd;

    sd.surface = (polygons_struct *)p;
    sd.cortex_mask = NULL;
    sd.thickness = NULL;
    sd.gm_proj_frac = 0.0;
    c = CAT_BBReg_cost_matrix(m, &sd, 1, vol, nii, dims, 1.5, 1.5, 0.5,
                              invert_contrast);
    free(vol);
    nifti_image_free(nii);
    return c;
}

/**
 * \brief The cost tells the two directions of a contrast apart.
 *
 * At the true position a contrast of the expected sign costs nearly nothing
 * and the reversed one nearly 2 (they add up to 2); only the cost without a
 * direction takes either.  It used to be that one for every setting, which
 * made the contrast option a no-op.  A transform that leaves no vertex in
 * the volume costs more than any that does.
 */
static void
test_cost_direction(void)
{
    polygons_struct p;
    double ident[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    double away[16] = {1, 0, 0, 1000, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    double c_bold, c_t1, c_any;
    int dir;

    make_surface(&p);
    for (dir = 0; dir < 2; dir++)
    {
        /* dir 0: BOLD-like image, dir 1: T1-like image */
        gm_minus_wm = dir ? -6.0 : 6.0;
        c_bold = cost_at(&p, ident, 1);
        c_t1 = cost_at(&p, ident, 0);
        c_any = cost_at(&p, ident, -1);
        if (getenv("CAT_TEST_VERBOSE"))
            printf("  cost %s: as BOLD %.4f, as T1 %.4f, without direction %.4f\n",
                   dir ? "T1-like" : "BOLD-like", c_bold, c_t1, c_any);
        MU_ASSERT("cost: the expected contrast costs little",
                  (dir ? c_t1 : c_bold) < 0.2);
        MU_ASSERT("cost: the reversed contrast costs nearly 2",
                  (dir ? c_bold : c_t1) > 1.8);
        MU_ASSERT("cost: the two directions add up to 2",
                  fabs(c_bold + c_t1 - 2.0) < 1e-9);
        MU_ASSERT("cost: without a direction either sign counts",
                  c_any >= 0.0 && c_any < 0.2);
    }
    gm_minus_wm = 6.0;

    MU_ASSERT("cost: no vertex in the volume, with a direction",
              cost_at(&p, away, 1) == CAT_BBREG_COST_EMPTY);
    MU_ASSERT("cost: no vertex in the volume, without a direction",
              cost_at(&p, away, -1) == CAT_BBREG_COST_EMPTY);
    delete_polygons(&p);
}

/**
 * \brief A surface outside the volume is not registered.
 *
 * Every position of the grid search then costs the same, and the first one
 * used to be taken: a corner of the grid, 3.5 mm from the start, came back
 * as the result.  Now the parameters stay where they were and the cost says
 * that there was nothing to register.
 */
static void
test_outside_volume(void)
{
    polygons_struct p;
    nifti_image *nii = make_header();
    int dims[3] = {NX, NY, NZ}, dir, same = 1, empty = 1;
    double ident[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    CAT_RigidParams p0 = {1000.0, 0.0, 0.0, 0.01, 0.0, 0.0}, pr;
    float *vol = make_volume(nii, ident, 7);
    CAT_SurfData sd;

    make_surface(&p);
    sd.surface = &p;
    sd.cortex_mask = NULL;
    sd.thickness = NULL;
    sd.gm_proj_frac = 0.0;
    printf("  (two messages about no vertex inside the volume are expected here)\n");
    for (dir = -1; dir < 2; dir += 2)
    {
        double f = CAT_BBReg_optimise(&p0, &pr, &sd, 1, vol, nii, dims, 1.5, 1.5,
                                      0.5, dir, 4.0, 0.07, 2, 200, 1e-6, 0);

        empty = empty && f == CAT_BBREG_COST_EMPTY;
        same = same && memcmp(&pr, &p0, sizeof(pr)) == 0;
    }
    MU_ASSERT("outside: the cost is that of an empty volume", empty);
    MU_ASSERT("outside: the parameters stay at the start", same);

    free(vol);
    nifti_image_free(nii);
    delete_polygons(&p);
}

/**
 * \brief Without a contrast direction the registration finds it.
 *
 * After a motion of 7 mm the result is that of the registration told the
 * direction, for a BOLD-like and a T1-like image, within what two Powell
 * runs from different starts differ by.  The wrong direction does not
 * recover the motion: nothing in the volume has that polarity, and the
 * surface leaves for where few vertices are left to cost anything.
 */
static void
test_direction_found(void)
{
    polygons_struct p;
    CAT_RigidParams truth = {5.0, -4.0, 3.5, 0.03, -0.02, 0.025};
    double m[16], e_auto, e_known, e_wrong;
    int dir;

    make_surface(&p);
    CAT_BBReg_params_to_matrix(&truth, m);
    for (dir = 0; dir < 2; dir++)
    {
        gm_minus_wm = dir ? -6.0 : 6.0;
        e_auto = register_dof(&p, m, 6, -1);
        e_known = register_dof(&p, m, 6, dir ? 0 : 1);
        e_wrong = register_dof(&p, m, 6, dir ? 1 : 0);
        if (getenv("CAT_TEST_VERBOSE"))
            printf("  direction %s: found %.3f mm, given %.3f mm, wrong %.3f mm\n",
                   dir ? "T1-like" : "BOLD-like", e_auto, e_known, e_wrong);
        MU_ASSERT("direction: found, motion recovered within 0.25 mm",
                  e_auto < 0.25);
        MU_ASSERT("direction: found gives the result of given",
                  fabs(e_auto - e_known) < 0.1);
        MU_ASSERT("direction: the wrong one does not recover the motion",
                  e_wrong > 1.0);
    }
    gm_minus_wm = 6.0;
    delete_polygons(&p);
}

/**
 * \brief An image without contrast gets no direction.
 *
 * A wrong direction is worse than none, so below CAT_BBREG_MIN_CONTRAST the
 * registration keeps the result of the cost without one, which stays within
 * its range of 0 to 1 -- with a direction such an image costs 1.
 */
static void
test_no_contrast(void)
{
    polygons_struct p;
    nifti_image *nii = make_header();
    int dims[3] = {NX, NY, NZ};
    double ident[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    CAT_RigidParams p0 = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, pr;
    CAT_AffineParams a0, a;
    CAT_SurfData sd;
    float *vol;
    double f, fa, c_dir;

    make_surface(&p);
    gm_minus_wm = 0.0;
    vol = make_volume(nii, ident, 7);
    gm_minus_wm = 6.0;
    sd.surface = &p;
    sd.cortex_mask = NULL;
    sd.thickness = NULL;
    sd.gm_proj_frac = 0.0;

    printf("  (a warning about a weak contrast is expected here)\n");
    f = CAT_BBReg_optimise(&p0, &pr, &sd, 1, vol, nii, dims, 1.5, 1.5, 0.5, -1,
                           4.0, 0.07, 2, 200, 1e-6, 0);
    CAT_BBReg_affine_init(&pr, &sd, 1, &a0);
    fa = CAT_BBReg_optimise_affine(&a0, &a, 9, &sd, 1, vol, nii, dims, 1.5, 1.5,
                                   0.5, -1, 200, 1e-6, 0);
    c_dir = CAT_BBReg_cost(&pr, &sd, 1, vol, nii, dims, 1.5, 1.5, 0.5, 1);
    if (getenv("CAT_TEST_VERBOSE"))
        printf("  no contrast: cost %.4f, affine %.4f, with a direction %.4f\n",
               f, fa, c_dir);
    MU_ASSERT("no contrast: with a direction the cost is that of chance",
              fabs(c_dir - 1.0) < 0.1);
    MU_ASSERT("no contrast: the result is that of the cost without a direction",
              f >= 0.0 && f < 0.95 && f < c_dir - 0.05);
    MU_ASSERT("no contrast: the affine stage keeps that cost too",
              fa >= 0.0 && fa <= f + 1e-9);

    free(vol);
    nifti_image_free(nii);
    delete_polygons(&p);
}

int main(void)
{
    MU_RUN_TEST(test_affine_matrix);
    MU_RUN_TEST(test_cost_direction);
    MU_RUN_TEST(test_outside_volume);
    MU_RUN_TEST(test_rigid);
    MU_RUN_TEST(test_direction_found);
    MU_RUN_TEST(test_no_contrast);
    MU_RUN_TEST(test_affine);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
