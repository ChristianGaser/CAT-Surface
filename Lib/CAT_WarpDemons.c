/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 * Demon-based spherical surface registration (Spherical Demons, Yeo et al. IEEE
 * TMI 2010). See CAT_WarpDemons.h for the public interface. Each Gauss-Newton
 * velocity update is integrated with a scaling-and-squaring exponential map and
 * composed onto the running warp, mirroring SD_SphericalExpMap.m /
 * SD_registerAtlas2Sphere.m from the reference toolbox.
 */

#include <bicpl.h>
#include <float.h>
#include <math.h>

#include "CAT_WarpDemons.h"
#include "CAT_Warp.h"
#include "CAT_Surf.h"
#include "CAT_Curvature.h"
#include "CAT_SurfaceIO.h"
#include "CAT_Interpolate.h"
#include "CAT_Resample.h"
#include "CAT_Smooth.h"
#include "CAT_Math.h"

#define SPHERE_RADIUS 100.0
#define EXP_MAX_COMPOSITIONS 12
#define BINTREE_FACTOR 0.5
/* Resolutions here and in CAT_WarpDemonsOptions are triangle counts of the
 * icosahedral grid create_tetrahedral_sphere() builds: 320, 1280, 5120 and
 * 20480 triangles have 162, 642, 2562 and 10242 vertices. */

/* Reference resolution the per-level smoothing FWHM is anchored to, so the
 * amount of smoothing at a given mesh resolution does not depend on how many
 * pyramid levels are used. 5120 was the coarsest level when the pyramid had two
 * levels; keeping the anchor there left the smoothing at those resolutions
 * unchanged when the coarser levels were added. */
#define SMOOTH_REF_POINTS 5120
/* Resolution the exhaustive global rotation search runs at. The search is
 * decoupled from the pyramid. It evaluates (nangles+1)^3 rotations per pass, so
 * it trades mesh detail for search coverage: the cost feature is a heavily
 * smoothed large-scale depth map that carries no detail beyond this resolution,
 * and a rigid 3-DOF alignment only needs about degree accuracy. */
#define ROT_GLOBAL_POINTS 5120

/* The running warp is integrated by composing exp(v) with inverse direction,
 * matching the convention of the additive theta/phi update. */
#define EXP_INVERSE 1

/* An input sphere is refused when more than this fraction of its triangles
 * flips under the radial projection the registration applies to it (centred on
 * the vertex centroid). Measured that way, 32 T1Prep spheres (16 hemispheres,
 * before and after registration) have at most 0.06% flipped triangles, and
 * T1Prep 0.7.7's spheres without fold removal up to about 0.6%; three spheres
 * whose inflation failed (radius CV 0.24-0.42 around the centroid, against
 * 0.004-0.058) have 43-49%, i.e. a random orientation: projected onto the
 * sphere they are no map at all. */
#define MAX_FOLDED_FRACTION 0.05

/* Sphere sample points for the finite-difference gradient below.
 *
 * Originally struct dartel_poly / init_dartel_poly() of
 * 3rdparty/dartel/diffeopoly.c; that file was deprecated together with the
 * DARTEL registration, and Spherical Demons was its only remaining user, so
 * the little that is still needed lives here.
 */
#define THETA 0.0175 /* theta step, 1 degree */
#define PHI   0.0175 /* phi step, 1 degree */

struct sphere_steps
{
    int n_points;
    double *u;      /* longitude of every vertex */
    double *v;      /* latitude of every vertex */
    Point *ntheta;  /* vertices rotated by -THETA */
    Point *ptheta;  /* vertices rotated by +THETA */
    Point *nphi;    /* vertices rotated by -PHI */
    Point *pphi;    /* vertices rotated by +PHI */
};

/**
 * \brief Build the (u,v) coordinates and the four rotated copies of a sphere.
 *
 * \param sphere (in)  spherical mesh
 * \param steps  (out) sample points, released with free_sphere_steps()
 */
static void
init_sphere_steps(polygons_struct *sphere, struct sphere_steps *steps)
{
    int i;
    double x, y, z, xo, yo, zo;

    steps->n_points = sphere->n_points;
    steps->u = (double *) malloc(sizeof(double) * steps->n_points);
    steps->v = (double *) malloc(sizeof(double) * steps->n_points);
    steps->ntheta = (Point *) malloc(sizeof(Point) * steps->n_points);
    steps->ptheta = (Point *) malloc(sizeof(Point) * steps->n_points);
    steps->nphi = (Point *) malloc(sizeof(Point) * steps->n_points);
    steps->pphi = (Point *) malloc(sizeof(Point) * steps->n_points);

    for (i = 0; i < sphere->n_points; i++) {
        xo = Point_x(sphere->points[i]);
        yo = Point_y(sphere->points[i]);
        zo = Point_z(sphere->points[i]);

        point_to_uv(&sphere->points[i], &steps->u[i], &steps->v[i]);

        /* +THETA */
        x = xo * cos(THETA) + zo * sin(THETA);
        y = xo * -sin(THETA) * sin(THETA) + yo * cos(THETA)
          + zo * cos(THETA) * sin(THETA);
        z = xo * -sin(THETA) * cos(THETA) + yo * -sin(THETA)
          + zo * cos(THETA) * cos(THETA);
        fill_Point(steps->ptheta[i], x, y, z);

        /* -THETA */
        x = xo * cos(-THETA) + zo * sin(-THETA);
        y = xo * -sin(-THETA) * sin(-THETA) + yo * cos(-THETA)
          + zo * cos(-THETA) * sin(-THETA);
        z = xo * -sin(-THETA) * cos(-THETA) + yo * -sin(-THETA)
          + zo * cos(-THETA) * cos(-THETA);
        fill_Point(steps->ntheta[i], x, y, z);

        /* +PHI */
        x = xo * cos(PHI) + yo * sin(PHI);
        y = xo * -sin(PHI) + yo * cos(PHI);
        z = zo;
        fill_Point(steps->pphi[i], x, y, z);

        /* -PHI */
        x = xo * cos(-PHI) + yo * sin(-PHI);
        y = xo * -sin(-PHI) + yo * cos(-PHI);
        fill_Point(steps->nphi[i], x, y, z);
    }
}

/**
 * \brief Free the arrays allocated by init_sphere_steps() so it can be re-built.
 *
 * \param steps (in/out) sphere sample points whose sample-point arrays are released
 */
static void
free_sphere_steps(struct sphere_steps *steps)
{
    if (steps->u)      { free(steps->u);      steps->u = NULL; }
    if (steps->v)      { free(steps->v);      steps->v = NULL; }
    if (steps->ntheta) { free(steps->ntheta); steps->ntheta = NULL; }
    if (steps->ptheta) { free(steps->ptheta); steps->ptheta = NULL; }
    if (steps->nphi)   { free(steps->nphi);   steps->nphi = NULL; }
    if (steps->pphi)   { free(steps->pphi);   steps->pphi = NULL; }
}

/**
 * \brief Number of vertices with a NaN or infinite coordinate.
 *
 * \param p (in) mesh to check
 * \return count of non-finite vertices
 */
static int
count_nonfinite_points(polygons_struct *p)
{
    int i, count = 0;

    for (i = 0; i < p->n_points; i++)
        if (!isfinite(Point_x(p->points[i])) || !isfinite(Point_y(p->points[i])) ||
            !isfinite(Point_z(p->points[i])))
            count++;
    return count;
}

/**
 * \brief Number of NaN or infinite values in an array.
 *
 * \param v (in) double[n]
 * \param n (in) number of values
 * \return count of non-finite values
 */
static int
count_nonfinite(const double *v, int n)
{
    int i, count = 0;

    for (i = 0; i < n; i++)
        if (!isfinite(v[i])) count++;
    return count;
}

/**
 * \brief Check that a mesh can serve as a spherical parameterization.
 *
 * The registration centres every sphere on its vertex centroid and projects it
 * radially onto SPHERE_RADIUS. That is a map only if (nearly) every triangle
 * keeps its orientation. A surface whose spherical inflation failed has about
 * half of them flipped; its resampled pyramid levels then contain coincident
 * vertices and zero-area triangles, whose barycentric weights are 0/0, and the
 * warp turned NaN after the first level. Either orientation of the mesh is
 * accepted: the minority orientation counts as flipped. The mesh is not
 * modified, so a refused input is left as it was.
 *
 * \param sphere (in) mesh to check
 * \param name   (in) "source" or "template", for the message
 * \return OK if usable, ERROR (with a message on stderr) otherwise
 */
static Status
check_input_sphere(polygons_struct *sphere, const char *name)
{
    int i, t, n = sphere->n_points, n_pos = 0, n_neg = 0, n_tri = 0, n_bad;
    double cx = 0.0, cy = 0.0, cz = 0.0, sr = 0.0, sr2 = 0.0, mean_r, cv, folded;

    if (n < 4 || sphere->n_items < 4) {
        fprintf(stderr, "Spherical Demons: the %s sphere has no triangles.\n", name);
        return ERROR;
    }
    n_bad = count_nonfinite_points(sphere);
    if (n_bad > 0) {
        fprintf(stderr, "Spherical Demons: the %s sphere has %d vertices with "
                "non-finite coordinates.\n", name, n_bad);
        return ERROR;
    }

    for (i = 0; i < n; i++) {
        cx += Point_x(sphere->points[i]);
        cy += Point_y(sphere->points[i]);
        cz += Point_z(sphere->points[i]);
    }
    cx /= n; cy /= n; cz /= n;
    for (i = 0; i < n; i++) {
        double dx = Point_x(sphere->points[i]) - cx;
        double dy = Point_y(sphere->points[i]) - cy;
        double dz = Point_z(sphere->points[i]) - cz;
        double r = sqrt(dx*dx + dy*dy + dz*dz);
        sr += r; sr2 += r*r;
    }
    mean_r = sr / n;
    cv = (mean_r > 0.0) ? sqrt(fmax(0.0, sr2/n - mean_r*mean_r)) / mean_r : 0.0;

    for (t = 0; t < sphere->n_items; t++) {
        double u[3][3], ex, ey, ez, fx, fy, fz, nx, ny, nz, s;
        int k;

        if (GET_OBJECT_SIZE(*sphere, t) != 3) continue;
        for (k = 0; k < 3; k++) {
            int idx = sphere->indices[POINT_INDEX(sphere->end_indices, t, k)];
            double dx = Point_x(sphere->points[idx]) - cx;
            double dy = Point_y(sphere->points[idx]) - cy;
            double dz = Point_z(sphere->points[idx]) - cz;
            double r = sqrt(dx*dx + dy*dy + dz*dz);
            if (r < 1e-20) r = 1.0;
            u[k][0] = dx/r; u[k][1] = dy/r; u[k][2] = dz/r;
        }
        ex = u[1][0] - u[0][0]; ey = u[1][1] - u[0][1]; ez = u[1][2] - u[0][2];
        fx = u[2][0] - u[0][0]; fy = u[2][1] - u[0][1]; fz = u[2][2] - u[0][2];
        nx = ey*fz - ez*fy; ny = ez*fx - ex*fz; nz = ex*fy - ey*fx;
        s = nx*(u[0][0] + u[1][0] + u[2][0]) + ny*(u[0][1] + u[1][1] + u[2][1]) +
            nz*(u[0][2] + u[1][2] + u[2][2]);
        if (s > 0.0) n_pos++;
        else if (s < 0.0) n_neg++;
        n_tri++;
    }
    if (n_tri == 0) {
        fprintf(stderr, "Spherical Demons: the %s sphere has no triangles.\n", name);
        return ERROR;
    }

    folded = (double) (n_pos < n_neg ? n_pos : n_neg) / (double) n_tri;
    if (folded > MAX_FOLDED_FRACTION) {
        fprintf(stderr, "Spherical Demons: the %s sphere is not a spherical map: "
                "%.1f%% of its triangles flip when it is projected onto a sphere "
                "(at most %.0f%% accepted), and its radius varies by %.0f%% "
                "(SD/mean) around its centroid. Its spherical inflation has "
                "probably failed.\n", name, 100.0*folded,
                100.0*MAX_FOLDED_FRACTION, 100.0*cv);
        return ERROR;
    }
    return OK;
}

/**
 * \brief Rescale every sphere vertex to a constant radius.
 *
 * Keeps vertices on the sphere after a warp displaces them off the surface.
 *
 * \param sphere (in/out) spherical mesh whose vertices are reprojected
 * \param radius (in)     target radius
 */
static void
normalize_sphere_radius(polygons_struct *sphere, double radius)
{
    int i;
    double len;

    for (i = 0; i < sphere->n_points; i++) {
        len = sqrt(Point_x(sphere->points[i]) * Point_x(sphere->points[i]) +
                   Point_y(sphere->points[i]) * Point_y(sphere->points[i]) +
                   Point_z(sphere->points[i]) * Point_z(sphere->points[i]));
        if (len > 1e-10) {
            double scale = radius / len;
            Point_x(sphere->points[i]) *= scale;
            Point_y(sphere->points[i]) *= scale;
            Point_z(sphere->points[i]) *= scale;
        }
    }
}

/**
 * \brief Smallest great-circle angle to any neighbour, over all vertices.
 *
 * Used to size the scaling-and-squaring of the exponential map so each
 * sub-step stays well below the inter-vertex spacing (keeps the map
 * diffeomorphic).
 *
 * \param sphere       (in) spherical mesh
 * \param n_neighbours (in) per-vertex neighbour counts
 * \param neighbours   (in) per-vertex neighbour index lists
 * \return minimum neighbour angle in radians (clamped to a small positive value)
 */
static double
min_neighbour_angle(polygons_struct *sphere, int *n_neighbours, int **neighbours)
{
    int i, j;
    double min_angle = PI;

    for (i = 0; i < sphere->n_points; i++) {
        double xi = Point_x(sphere->points[i]);
        double yi = Point_y(sphere->points[i]);
        double zi = Point_z(sphere->points[i]);
        double ri = sqrt(xi*xi + yi*yi + zi*zi);

        if (ri < 1e-10) continue;

        for (j = 0; j < n_neighbours[i]; j++) {
            int nb = neighbours[i][j];
            double xj = Point_x(sphere->points[nb]);
            double yj = Point_y(sphere->points[nb]);
            double zj = Point_z(sphere->points[nb]);
            double rj = sqrt(xj*xj + yj*yj + zj*zj);
            double dot, ang;

            if (rj < 1e-10) continue;
            dot = (xi*xj + yi*yj + zi*zj) / (ri * rj);
            if (dot > 1.0) dot = 1.0;
            if (dot < -1.0) dot = -1.0;
            ang = acos(dot);
            if (ang > 1e-10 && ang < min_angle) min_angle = ang;
        }
    }

    if (min_angle < 1e-6) min_angle = 1e-6;
    return min_angle;
}

/**
 * \brief Central-difference gradient of a scalar field in (theta, phi).
 *
 * Samples the field at the precomputed +/-1 degree neighbour points of each
 * vertex (theta/phi chart) and forms the symmetric difference.
 *
 * \param polygons (in)  spherical mesh the field lives on
 * \param steps    (in)  sphere sample points with theta/phi sample points
 * \param f        (in)  double[n_points]; scalar field
 * \param dtheta   (out) double[n_points]; d/dtheta component
 * \param dphi     (out) double[n_points]; d/dphi component
 */
static void
gradient_poly(polygons_struct *polygons, struct sphere_steps *steps,
              double f[], double dtheta[], double dphi[])
{
    int i, mm = polygons->n_points;
    double kxm, kxp, kym, kyp;

    for (i = 0; i < mm; i++) {
        kxm = interp_point_unit_sphere(polygons, f, steps->ntheta[i]);
        kxp = interp_point_unit_sphere(polygons, f, steps->ptheta[i]);
        kym = interp_point_unit_sphere(polygons, f, steps->nphi[i]);
        kyp = interp_point_unit_sphere(polygons, f, steps->pphi[i]);
        dtheta[i] = (kxp - kxm) / 2.0;
        dphi[i]   = (kyp - kym) / 2.0;
    }
    if (polygons->bintree != NULL) delete_the_bintree(&polygons->bintree);
}

/**
 * \brief Standardize a feature vector (z-score with soft outlier clamping).
 *
 * Subtracts the median, divides by the standard deviation, and softly clamps
 * values beyond +/-3 standard deviations so correlation is not dominated by
 * outliers.
 *
 * \param data   (in/out) double[length]; standardized in place
 * \param length (in)     number of values
 */
static void
normalizeVector(double *data, int length)
{
    double median_data, stdev_data;
    int i;

    median_data = get_median_double(data, length, 0);
    for (i = 0; i < length; i++)
        data[i] -= median_data;

    stdev_data = get_std_double(data, length, 0);
    if (stdev_data < 1e-20) stdev_data = 1.0;

    for (i = 0; i < length; i++)
        data[i] /= stdev_data;

    for (i = 0; i < length; i++) {
        if (data[i] < -3.0)
            data[i] = -3.0 - (1.0 - exp(3.0 - fabs(data[i])));
        if (data[i] > 3.0)
            data[i] = 3.0 + (1.0 - exp(3.0 - fabs(data[i])));
    }
}

/**
 * \brief Pearson correlation coefficient between two vectors.
 *
 * \param x (in) double[N]
 * \param y (in) double[N]
 * \param N (in) number of values
 * \return correlation coefficient in [-1, 1]
 */
static double
Correlation(double *x, double *y, int N)
{
    double EX, EY, EXY, EX2, EY2, denom;
    int i;

    EX = EY = EXY = EX2 = EY2 = 0.0;
    for (i = 0; i < N; i++) {
        EX  += x[i];
        EY  += y[i];
        EXY += x[i] * y[i];
        EX2 += x[i] * x[i];
        EY2 += y[i] * y[i];
    }

    denom = sqrt((N*EX2 - EX*EX) * (N*EY2 - EY*EY));
    if (denom < 1e-20) return 0.0;
    return (N*EXY - EX*EY) / denom;
}

/**
 * \brief Geodesic (spherical) weighted mean of points on a sphere.
 *
 * Computes the weighted Karcher mean of \p m points on the sphere via a few
 * tangent-space averaging iterations (initialised with the normalised linear
 * combination). Unlike normalise(sum w_i p_i), this follows great circles, so
 * the barycentric blend stays on the manifold without the inward chord bias -
 * the appropriate interpolation when composing a warp on the sphere.
 *
 * \param px,py,pz (in)  double[m]; point coordinates (need not be unit length)
 * \param w        (in)  double[m]; barycentric weights
 * \param m        (in)  number of points
 * \param radius   (in)  output radius
 * \param ox,oy,oz (out) the weighted mean, reprojected to \p radius
 */
static void
spherical_weighted_mean(const double *px, const double *py, const double *pz,
                        const double *w, int m, double radius,
                        double *ox, double *oy, double *oz)
{
    double cx, cy, cz, len;
    int it, j;

    /* normalised-linear initial estimate */
    cx = cy = cz = 0.0;
    for (j = 0; j < m; j++) { cx += w[j]*px[j]; cy += w[j]*py[j]; cz += w[j]*pz[j]; }
    len = sqrt(cx*cx + cy*cy + cz*cz);
    if (len < 1e-20) { *ox = px[0]; *oy = py[0]; *oz = pz[0]; return; }
    cx /= len; cy /= len; cz /= len;

    for (it = 0; it < 3; it++) {
        double tx = 0.0, ty = 0.0, tz = 0.0, tl, co, si, nx, ny, nz, nl;
        for (j = 0; j < m; j++) {
            double pl = sqrt(px[j]*px[j] + py[j]*py[j] + pz[j]*pz[j]);
            double ux, uy, uz, dot, ang, dx, dy, dz, dl, s;
            if (pl < 1e-20) continue;
            ux = px[j]/pl; uy = py[j]/pl; uz = pz[j]/pl;
            dot = cx*ux + cy*uy + cz*uz;
            if (dot >  1.0) dot =  1.0;
            if (dot < -1.0) dot = -1.0;
            ang = acos(dot);
            if (ang < 1e-9) continue;
            dx = ux - dot*cx; dy = uy - dot*cy; dz = uz - dot*cz;  /* Log direction */
            dl = sqrt(dx*dx + dy*dy + dz*dz);
            if (dl < 1e-20) continue;
            s = w[j] * ang / dl;
            tx += s*dx; ty += s*dy; tz += s*dz;                    /* w * Log_c(p) */
        }
        tl = sqrt(tx*tx + ty*ty + tz*tz);
        if (tl < 1e-12) break;                                     /* converged */
        co = cos(tl); si = sin(tl);                                /* Exp_c(t) */
        nx = co*cx + si*tx/tl; ny = co*cy + si*ty/tl; nz = co*cz + si*tz/tl;
        nl = sqrt(nx*nx + ny*ny + nz*nz);
        if (nl < 1e-20) break;
        cx = nx/nl; cy = ny/nl; cz = nz/nl;
    }

    *ox = cx*radius; *oy = cy*radius; *oz = cz*radius;
}

/**
 * \brief Resample three coordinate fields from a sphere at arbitrary query points.
 *
 * For every query point, finds the enclosing polygon on src (using its existing
 * spatial index) and barycentrically interpolates the (ax, ay, az) fields. This
 * is the single-pass, three-channel equivalent of three resample_values_sphere
 * calls: it locates each polygon once and reuses one bintree, which the caller
 * must build on src beforehand and delete afterwards. With \p geodesic the three
 * channels are treated as a point on the sphere and blended along great circles
 * (geodesic barycentric) instead of the default linear-then-renormalise.
 *
 * \param src      (in)  source sphere whose vertices carry the fields (bintree built)
 * \param query    (in)  Point[nq]; locations to sample at
 * \param nq       (in)  number of query points
 * \param ax       (in)  double[src->n_points]; x field
 * \param ay       (in)  double[src->n_points]; y field
 * \param az       (in)  double[src->n_points]; z field
 * \param ox       (out) double[nq]; interpolated x
 * \param oy       (out) double[nq]; interpolated y
 * \param oz       (out) double[nq]; interpolated z
 * \param geodesic (in)  if nonzero, blend the (ax,ay,az) point geodesically
 */
static void
resample_xyz(polygons_struct *src, Point *query, int nq,
             double *ax, double *ay, double *az,
             double *ox, double *oy, double *oz, int geodesic)
{
    int i, j;

    for (i = 0; i < nq; i++) {
        Point  point, poly_points[MAX_POINTS_PER_POLYGON];
        double weights[MAX_POINTS_PER_POLYGON];
        double sx = 0.0, sy = 0.0, sz = 0.0;
        int    poly = find_closest_polygon_point(&query[i], src, &point);
        int    np = get_polygon_points(src, poly, poly_points);

        get_polygon_interpolation_weights(&point, np, poly_points, weights);

        if (geodesic) {
            double gx[MAX_POINTS_PER_POLYGON], gy[MAX_POINTS_PER_POLYGON];
            double gz[MAX_POINTS_PER_POLYGON];
            for (j = 0; j < np; j++) {
                int idx = src->indices[POINT_INDEX(src->end_indices, poly, j)];
                gx[j] = ax[idx]; gy[j] = ay[idx]; gz[j] = az[idx];
            }
            spherical_weighted_mean(gx, gy, gz, weights, np, SPHERE_RADIUS,
                                    &ox[i], &oy[i], &oz[i]);
            continue;
        }

        for (j = 0; j < np; j++) {
            int idx = src->indices[POINT_INDEX(src->end_indices, poly, j)];
            sx += weights[j] * ax[idx];
            sy += weights[j] * ay[idx];
            sz += weights[j] * az[idx];
        }
        ox[i] = sx;
        oy[i] = sy;
        oz[i] = sz;
    }
}

/**
 * \brief Diffeomorphic exponential map of a tangent velocity field.
 *
 * Integrates the velocity field (du, dv), expressed in the theta/phi
 * chart, into a displacement of the reference sphere's vertices using scaling
 * and squaring. The field is scaled by 2^-N, applied once with a first-order
 * step, then composed with itself N times (each composition doubles the
 * integration time). Mirrors SD_SphericalExpMap.m.
 *
 * \param ref_sphere (in)  reference sphere the field is defined on (radius)
 * \param du         (in)  double[n_points]; theta-component velocity (radians)
 * \param dv         (in)  double[n_points]; phi-component velocity (radians)
 * \param radius     (in)  sphere radius used for reprojection
 * \param min_angle  (in)  smallest neighbour angle (radians) for step sizing
 * \param out_points (out) Point[n_points]; integrated vertex positions
 * \param geodesic   (in)  non-zero to compose the warp with geodesic (slerp)
 *                         interpolation instead of linear-then-renormalize
 */
static void
spherical_exp_map(polygons_struct *ref_sphere, double *du, double *dv,
                  double radius, double min_angle, Point *out_points,
                  int geodesic)
{
    int i, k, N, n = ref_sphere->n_points;
    double maxnorm = 0.0, scale;
    double *us, *vs;
    polygons_struct def_sphere;

    for (i = 0; i < n; i++) {
        double nrm = sqrt(du[i]*du[i] + dv[i]*dv[i]);
        if (nrm > maxnorm) maxnorm = nrm;
    }

    if (maxnorm < 1e-12 || min_angle < 1e-12) {
        N = 0;
    } else {
        N = (int) ceil(log2(maxnorm / min_angle) + 3.0);
        if (N < 0) N = 0;
        if (N > EXP_MAX_COMPOSITIONS) N = EXP_MAX_COMPOSITIONS;
    }

    us = (double *) malloc(sizeof(double) * n);
    vs = (double *) malloc(sizeof(double) * n);
    scale = pow(2.0, -(double) N);
    for (i = 0; i < n; i++) {
        us[i] = du[i] * scale;
        vs[i] = dv[i] * scale;
    }

    /* first-order step: phi_0 = exp(v / 2^N) applied to the reference grid */
    copy_polygons(ref_sphere, &def_sphere);
    apply_uv_warp(&def_sphere, ref_sphere, us, vs, EXP_INVERSE);
    normalize_sphere_radius(&def_sphere, radius);

    if (N > 0) {
        double *dx, *dy, *dz, *nx, *ny, *nz;

        dx = (double *) malloc(sizeof(double) * n);
        dy = (double *) malloc(sizeof(double) * n);
        dz = (double *) malloc(sizeof(double) * n);
        nx = (double *) malloc(sizeof(double) * n);
        ny = (double *) malloc(sizeof(double) * n);
        nz = (double *) malloc(sizeof(double) * n);

        /* build the reference spatial index once and reuse it for every squaring
         * (and all three coordinate channels) instead of rebuilding per call */
        if (ref_sphere->bintree != NULL) delete_the_bintree(&ref_sphere->bintree);
        create_polygons_bintree(ref_sphere,
                                ROUND((double) ref_sphere->n_items * BINTREE_FACTOR));

        /* square N times: phi_{k+1} = phi_k o phi_k */
        for (k = 0; k < N; k++) {
            for (i = 0; i < n; i++) {
                dx[i] = Point_x(def_sphere.points[i]);
                dy[i] = Point_y(def_sphere.points[i]);
                dz[i] = Point_z(def_sphere.points[i]);
            }
            /* evaluate the current displacement field at its own image */
            resample_xyz(ref_sphere, def_sphere.points, n, dx, dy, dz, nx, ny, nz, geodesic);
            for (i = 0; i < n; i++)
                fill_Point(def_sphere.points[i], nx[i], ny[i], nz[i]);
            normalize_sphere_radius(&def_sphere, radius);
        }

        delete_the_bintree(&ref_sphere->bintree);
        free(dx); free(dy); free(dz);
        free(nx); free(ny); free(nz);
    }

    for (i = 0; i < n; i++)
        out_points[i] = def_sphere.points[i];

    delete_polygons(&def_sphere);
    free(us);
    free(vs);
}

/**
 * \brief Per-vertex orthonormal tangent basis on a sphere.
 *
 * For each vertex builds two unit vectors (e1, e2) spanning the tangent plane
 * perpendicular to the radial direction. The in-plane orientation is arbitrary
 * but consistent, and cancels because the gradient and the update both use it.
 * This replaces the singular/anisotropic global lat-lon chart with a locally
 * isotropic frame (Spherical Demons, Yeo et al. 2010).
 *
 * \param sphere (in)  spherical mesh
 * \param e1     (out) double[3*n]; first tangent unit vector per vertex
 * \param e2     (out) double[3*n]; second tangent unit vector per vertex
 */
static void
compute_tangent_basis(polygons_struct *sphere, double *e1, double *e2)
{
    int i, n = sphere->n_points;

    for (i = 0; i < n; i++) {
        double rx = Point_x(sphere->points[i]);
        double ry = Point_y(sphere->points[i]);
        double rz = Point_z(sphere->points[i]);
        double rl = sqrt(rx*rx + ry*ry + rz*rz);
        double ax, ay, az, d, l;

        if (rl < 1e-20) {
            e1[3*i] = 1.0; e1[3*i+1] = 0.0; e1[3*i+2] = 0.0;
            e2[3*i] = 0.0; e2[3*i+1] = 1.0; e2[3*i+2] = 0.0;
            continue;
        }
        rx /= rl; ry /= rl; rz /= rl;

        /* reference axis least aligned with the radial direction */
        if (fabs(rx) <= fabs(ry) && fabs(rx) <= fabs(rz)) { ax = 1; ay = 0; az = 0; }
        else if (fabs(ry) <= fabs(rz))                    { ax = 0; ay = 1; az = 0; }
        else                                              { ax = 0; ay = 0; az = 1; }

        /* e1 = normalize(a - (a.r) r) */
        d = ax*rx + ay*ry + az*rz;
        e1[3*i]   = ax - d*rx;
        e1[3*i+1] = ay - d*ry;
        e1[3*i+2] = az - d*rz;
        l = sqrt(e1[3*i]*e1[3*i] + e1[3*i+1]*e1[3*i+1] + e1[3*i+2]*e1[3*i+2]);
        if (l < 1e-20) l = 1.0;
        e1[3*i] /= l; e1[3*i+1] /= l; e1[3*i+2] /= l;

        /* e2 = r x e1 */
        e2[3*i]   = ry*e1[3*i+2] - rz*e1[3*i+1];
        e2[3*i+1] = rz*e1[3*i]   - rx*e1[3*i+2];
        e2[3*i+2] = rx*e1[3*i+1] - ry*e1[3*i];
    }
}

/**
 * \brief One-ring least-squares gradient of a scalar field in the tangent frame.
 *
 * For each vertex fits the scalar differences to its neighbours' offsets
 * projected onto (e1, e2) and solves the 2x2 normal equations, giving the
 * gradient directly in the local orthonormal tangent basis. The result is
 * multiplied by \p scale so it matches the magnitude of the lat-lon chart
 * gradient (a one-degree finite difference), keeping the regularizer and step
 * calibration shared with the chart path.
 *
 * \param sphere (in)  spherical mesh the field lives on
 * \param n_nbr  (in)  per-vertex neighbour counts
 * \param nbr    (in)  per-vertex neighbour index lists
 * \param f      (in)  double[n]; scalar field
 * \param e1     (in)  double[3*n]; first tangent unit vector per vertex
 * \param e2     (in)  double[3*n]; second tangent unit vector per vertex
 * \param scale  (in)  scalar applied to both gradient components
 * \param ge1    (out) double[n]; gradient component along e1
 * \param ge2    (out) double[n]; gradient component along e2
 */
static void
tangent_gradient(polygons_struct *sphere, int *n_nbr, int **nbr,
                 double *f, double *e1, double *e2, double scale,
                 double *ge1, double *ge2)
{
    int i, j, n = sphere->n_points;

    for (i = 0; i < n; i++) {
        double px = Point_x(sphere->points[i]);
        double py = Point_y(sphere->points[i]);
        double pz = Point_z(sphere->points[i]);
        double e1x = e1[3*i], e1y = e1[3*i+1], e1z = e1[3*i+2];
        double e2x = e2[3*i], e2y = e2[3*i+1], e2z = e2[3*i+2];
        double s11 = 0, s12 = 0, s22 = 0, b1 = 0, b2 = 0, det;

        for (j = 0; j < n_nbr[i]; j++) {
            int k = nbr[i][j];
            double dx = Point_x(sphere->points[k]) - px;
            double dy = Point_y(sphere->points[k]) - py;
            double dz = Point_z(sphere->points[k]) - pz;
            double a  = dx*e1x + dy*e1y + dz*e1z;
            double b  = dx*e2x + dy*e2y + dz*e2z;
            double df = f[k] - f[i];
            s11 += a*a; s12 += a*b; s22 += b*b;
            b1  += a*df; b2 += b*df;
        }

        det = s11*s22 - s12*s12;
        if (fabs(det) > 1e-20) {
            ge1[i] = scale * ( s22*b1 - s12*b2) / det;
            ge2[i] = scale * (-s12*b1 + s11*b2) / det;
        } else {
            ge1[i] = 0.0; ge2[i] = 0.0;
        }
    }
}

/**
 * \brief Diffeomorphic exponential map of a 3D tangent velocity field.
 *
 * Tangent-frame counterpart of spherical_exp_map: integrates a per-vertex 3D
 * tangent velocity (vx, vy, vz) by scaling and squaring. The first-order step
 * adds the scaled velocity to each reference vertex and reprojects to the
 * sphere; the field is then composed with itself N times. Mirrors
 * SD_SphericalExpMap.m with MARS_warpPointbyGradient.
 *
 * \param ref_sphere (in)  reference sphere the field is defined on
 * \param vx,vy,vz   (in)  double[n]; tangent velocity (arc length) per vertex
 * \param radius     (in)  sphere radius used for reprojection
 * \param min_angle  (in)  smallest neighbour angle (radians) for step sizing
 * \param out_points (out) Point[n]; integrated vertex positions
 * \param geodesic   (in)  non-zero to compose the warp with geodesic (slerp)
 *                         interpolation instead of linear-then-renormalize
 */
static void
spherical_exp_map_tangent(polygons_struct *ref_sphere,
                          double *vx, double *vy, double *vz,
                          double radius, double min_angle, Point *out_points,
                          int geodesic)
{
    int i, k, N, n = ref_sphere->n_points;
    double maxnorm = 0.0, max_angle, scale;
    polygons_struct def_sphere;

    for (i = 0; i < n; i++) {
        double nrm = sqrt(vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]);
        if (nrm > maxnorm) maxnorm = nrm;
    }
    /* velocity is an arc length; the per-step angle is arc/radius */
    max_angle = maxnorm / radius;
    if (max_angle < 1e-12 || min_angle < 1e-12) {
        N = 0;
    } else {
        N = (int) ceil(log2(max_angle / min_angle) + 3.0);
        if (N < 0) N = 0;
        if (N > EXP_MAX_COMPOSITIONS) N = EXP_MAX_COMPOSITIONS;
    }
    scale = pow(2.0, -(double) N);

    copy_polygons(ref_sphere, &def_sphere);
    for (i = 0; i < n; i++)
        fill_Point(def_sphere.points[i],
                   Point_x(ref_sphere->points[i]) + vx[i]*scale,
                   Point_y(ref_sphere->points[i]) + vy[i]*scale,
                   Point_z(ref_sphere->points[i]) + vz[i]*scale);
    normalize_sphere_radius(&def_sphere, radius);

    if (N > 0) {
        double *dx, *dy, *dz, *nx, *ny, *nz;

        dx = (double *) malloc(sizeof(double) * n);
        dy = (double *) malloc(sizeof(double) * n);
        dz = (double *) malloc(sizeof(double) * n);
        nx = (double *) malloc(sizeof(double) * n);
        ny = (double *) malloc(sizeof(double) * n);
        nz = (double *) malloc(sizeof(double) * n);

        if (ref_sphere->bintree != NULL) delete_the_bintree(&ref_sphere->bintree);
        create_polygons_bintree(ref_sphere,
                                ROUND((double) ref_sphere->n_items * BINTREE_FACTOR));

        for (k = 0; k < N; k++) {
            for (i = 0; i < n; i++) {
                dx[i] = Point_x(def_sphere.points[i]);
                dy[i] = Point_y(def_sphere.points[i]);
                dz[i] = Point_z(def_sphere.points[i]);
            }
            resample_xyz(ref_sphere, def_sphere.points, n, dx, dy, dz, nx, ny, nz, geodesic);
            for (i = 0; i < n; i++)
                fill_Point(def_sphere.points[i], nx[i], ny[i], nz[i]);
            normalize_sphere_radius(&def_sphere, radius);
        }

        delete_the_bintree(&ref_sphere->bintree);
        free(dx); free(dy); free(dz);
        free(nx); free(ny); free(nz);
    }

    for (i = 0; i < n; i++)
        out_points[i] = def_sphere.points[i];

    delete_polygons(&def_sphere);
}

/**
 * \brief Run one demon registration stage on a single feature.
 *
 * Computes the chosen curvature feature for both surfaces, then iteratively
 * estimates and applies an update to the source sphere (Spherical Demons, Yeo
 * et al. 2010). With use_expmap the update is composed onto the running warp via
 * a diffeomorphic exponential map; without it it accumulates as an additive
 * theta/phi flow.
 *
 * \param src               (in)  source surface (feature + smoothing support)
 * \param src_sphere        (in)  current reference sphere for the source
 * \param orig_sphere       (in)  original source sphere feature values live on
 * \param trg               (in)  template surface
 * \param trg_sphere        (in)  template sphere
 * \param warped_src_sphere (out) deformed source sphere for this stage
 * \param steps_src         (in)  sphere sample points built on src_sphere
 * \param steps_trg         (in)  sphere sample points built on trg_sphere
 * \param type              (in)  curvature type for this stage
 * \param opt               (in)  registration options
 * \param fwhm_flow_start   (in)  initial velocity-smoothing FWHM for this level
 * \param fwhm_disp_level   (in)  displacement-smoothing FWHM for this level
 * \param mask_level        (in)  per-vertex cortex mask at this level's
 *                                resolution (0 excludes a vertex from the data
 *                                term), or NULL to include all vertices
 * \return OK, or ERROR (message on stderr) if source and target differ in size,
 *         a feature is not finite, or the similarity turns non-finite. On
 *         ERROR \p warped_src_sphere still holds a mesh the caller must delete.
 */
static Status
warp_demon(polygons_struct *src, polygons_struct *src_sphere,
           polygons_struct *orig_sphere, polygons_struct *trg,
           polygons_struct *trg_sphere, polygons_struct *warped_src_sphere,
           struct sphere_steps *steps_src, struct sphere_steps *steps_trg,
           int type, const CAT_WarpDemonsOptions *opt, double fwhm_flow_start,
           double fwhm_disp_level, double *mask_level)
{
    int    *n_neighbours, **neighbours;
    int    i, it, count_break;
    int    diffeo = opt->use_expmap;
    double idiff, sum_diff2;
    double *data_w = NULL;
    double *curv_trg0, *curv_trg, *curv_src0, *curv_src, cc, old_cc, distance;
    double *dtheta_trg, *dphi_trg, *dtheta_src, *dphi_src, *u, *v, *Utheta, *Uphi;
    double fwhm_flow = fwhm_flow_start;
    double min_angle = 0.0, reg_const;
    double step_factor = opt->step_factor;
    double sigma_x = opt->sigma_x;
    /* diffeomorphic-path scratch */
    double *cx = NULL, *cy = NULL, *cz = NULL, *nx = NULL, *ny = NULL, *nz = NULL;
    Point  *inc_points = NULL;
    /* tangent-plane path scratch (opt->use_tangent) */
    int     tangent = (opt->use_tangent && opt->use_expmap);
    double *e1 = NULL, *e2 = NULL, *vx = NULL, *vy = NULL, *vz = NULL;
    int    *tn_nbr = NULL, **tnbr = NULL;
    /* metric-distortion regularizer scratch (opt->l_dist) */
    int     use_dist = (opt->l_dist > 0.0);
    double **dist_orig = NULL, *dfx = NULL, *dfy = NULL, *dfz = NULL;
    int n = src->n_points, n_bad_src, n_bad_trg;
    Status status = OK;

    if (src->n_points != trg->n_points) {
        fprintf(stderr, "Source and target have different size!\n");
        initialize_polygons(warped_src_sphere, WHITE, NULL);
        return ERROR;
    }

    curv_src0  = (double *) malloc(sizeof(double) * n);
    curv_src   = (double *) malloc(sizeof(double) * n);
    curv_trg0  = (double *) malloc(sizeof(double) * n);
    curv_trg   = (double *) malloc(sizeof(double) * n);
    dtheta_trg = (double *) malloc(sizeof(double) * n);
    dphi_trg   = (double *) malloc(sizeof(double) * n);
    dtheta_src = (double *) malloc(sizeof(double) * n);
    dphi_src   = (double *) malloc(sizeof(double) * n);
    u          = (double *) malloc(sizeof(double) * n);
    v          = (double *) malloc(sizeof(double) * n);
    Utheta     = (double *) malloc(sizeof(double) * n);
    Uphi       = (double *) malloc(sizeof(double) * n);

    if (type == 0)
        distance = 3.0;
    else
        distance = 0.0;

    get_all_polygon_point_neighbours(trg, &n_neighbours, &neighbours);
    get_polygon_vertex_curvatures_cg(trg, n_neighbours, neighbours,
                                     distance, type, curv_trg0);
    delete_all_polygon_point_neighbours(n_neighbours, neighbours);

    get_all_polygon_point_neighbours(src, &n_neighbours, &neighbours);
    get_polygon_vertex_curvatures_cg(src, n_neighbours, neighbours,
                                     distance, type, curv_src0);

    min_angle = min_neighbour_angle(src_sphere, n_neighbours, neighbours);
    delete_all_polygon_point_neighbours(n_neighbours, neighbours);

    /* SD constant Tikhonov regularizer: in SD_computeAtlas2SphereInvariantUpdate
     * the Hessian gets H += I/(max_step^2 * min_step). Mapped into the theta/phi
     * theta/phi chart (gradients sampled at +/-THETA, displacement = radius*angle)
     * this becomes reg = THETA^2 / (sigma_x^2 * min_angle^2). It is constant per
     * level (depends on resolution via min_angle), unlike a data-dependent term. */
    reg_const = (THETA * THETA) / (sigma_x * sigma_x * min_angle * min_angle);

    normalizeVector(curv_trg0, n);
    normalizeVector(curv_src0, n);

    /* Per-vertex data-term weighting from the cortex mask: zeroes out non-cortex
     * (e.g. the medial wall) so it does not drive the registration (this is
     * FreeSurfer's ripflag). The weight scales the data term but not the
     * regularizer, and is mean-normalized over the active (unmasked) vertices so
     * the average data weight - and thus the reg_const calibration - is
     * preserved. */
    if (mask_level != NULL) {
        double mean_w = 0.0;
        int n_active = 0;

        data_w = (double *) malloc(sizeof(double) * n);
        for (i = 0; i < n; i++) {
            double m = mask_level[i];
            if (m < 0.0) m = 0.0;         /* 0 = excluded, soft masks allowed */
            data_w[i] = m;
            if (m > 1e-6) { mean_w += data_w[i]; n_active++; }
        }
        if (n_active > 0) mean_w /= (double) n_active;
        if (mean_w > 1e-20)
            for (i = 0; i < n; i++) data_w[i] /= mean_w;

        if (opt->verbose) {
            double wmin = data_w[0], wmax = data_w[0];
            for (i = 1; i < n; i++) {
                if (data_w[i] < wmin) wmin = data_w[i];
                if (data_w[i] > wmax) wmax = data_w[i];
            }
            printf("  data-weight mask: w in [%.3g, %.3g], %d/%d active vertices\n",
                   wmin, wmax, n_active, n);
        }
    }

    for (i = 0; i < n; i++) {
        curv_trg[i] = curv_trg0[i];
        u[i] = 0.0;
        v[i] = 0.0;
    }

    /* If src_sphere already carries a warp from a previous stage, pull the
     * source feature through it before starting. */
    if (src_sphere != orig_sphere) {
        resample_values_sphere(orig_sphere, src_sphere, curv_src0, curv_src, 0, 0);
        normalizeVector(curv_src, n);
    } else {
        for (i = 0; i < n; i++)
            curv_src[i] = curv_src0[i];
    }

    if (opt->debug) {
        output_values_any_format("curv.txt", n, curv_src, TYPE_DOUBLE);
        output_values_any_format("curv_trg.txt", n, curv_trg, TYPE_DOUBLE);
    }

    /* gradient of the static (template) feature */
    gradient_poly(trg_sphere, steps_trg, curv_trg, dtheta_trg, dphi_trg);

    if (diffeo) {
        cx = (double *) malloc(sizeof(double) * n);
        cy = (double *) malloc(sizeof(double) * n);
        cz = (double *) malloc(sizeof(double) * n);
        nx = (double *) malloc(sizeof(double) * n);
        ny = (double *) malloc(sizeof(double) * n);
        nz = (double *) malloc(sizeof(double) * n);
        inc_points = (Point *) malloc(sizeof(Point) * n);
    }

    /* Both the tangent path and the distance regularizer work on the undeformed
     * standard grid (orig_sphere), so build the neighbour lists once and share. */
    if (tangent || use_dist)
        get_all_polygon_point_neighbours(orig_sphere, &tn_nbr, &tnbr);

    if (tangent) {
        /* per-vertex local frame; the dtheta/dphi arrays are reused to hold the
         * e1/e2 gradient components. */
        e1 = (double *) malloc(sizeof(double) * 3 * n);
        e2 = (double *) malloc(sizeof(double) * 3 * n);
        vx = (double *) malloc(sizeof(double) * n);
        vy = (double *) malloc(sizeof(double) * n);
        vz = (double *) malloc(sizeof(double) * n);
        compute_tangent_basis(orig_sphere, e1, e2);
    }

    if (use_dist) {
        /* precompute the original neighbour distances on the undeformed sphere;
         * the regularizer pulls the warped distances back toward these. */
        int j;
        dfx = (double *) malloc(sizeof(double) * n);
        dfy = (double *) malloc(sizeof(double) * n);
        dfz = (double *) malloc(sizeof(double) * n);
        dist_orig = (double **) malloc(sizeof(double *) * n);
        for (i = 0; i < n; i++) {
            dist_orig[i] = (double *) malloc(sizeof(double) * tn_nbr[i]);
            for (j = 0; j < tn_nbr[i]; j++) {
                int k = tnbr[i][j];
                double dx = Point_x(orig_sphere->points[i]) - Point_x(orig_sphere->points[k]);
                double dy = Point_y(orig_sphere->points[i]) - Point_y(orig_sphere->points[k]);
                double dz = Point_z(orig_sphere->points[i]) - Point_z(orig_sphere->points[k]);
                dist_orig[i][j] = sqrt(dx*dx + dy*dy + dz*dz);
            }
        }
    }

    count_break = 0;
    old_cc = -FLT_MAX;

    copy_polygons(src_sphere, warped_src_sphere);

    /* A feature that is not finite here (a NaN vertex in the surface or in
     * the warp carried over from the previous level) cannot be registered:
     * the smoothing of the update spreads it to every vertex within a few
     * iterations. */
    n_bad_src = count_nonfinite(curv_src, n);
    n_bad_trg = count_nonfinite(curv_trg, n);
    if (n_bad_src > 0 || n_bad_trg > 0) {
        fprintf(stderr, "Spherical Demons: the feature is not finite at %d "
                "source and %d template vertices; stopping.\n",
                n_bad_src, n_bad_trg);
        status = ERROR;
    }

    for (it = 0; status == OK && it < opt->iters; it++) {

        polygons_struct *comp_sphere = src_sphere;

        if (tangent) {
            /* ---- per-vertex tangent-plane update (Spherical Demons) ----
             * Both gradients are taken on the undeformed standard grid
             * (orig_sphere) in a locally isotropic frame, avoiding the lat-lon
             * chart's pole singularity and metric anisotropy. */
            tangent_gradient(orig_sphere, tn_nbr, tnbr, curv_trg, e1, e2,
                             THETA * SPHERE_RADIUS, dtheta_trg, dphi_trg);
            tangent_gradient(orig_sphere, tn_nbr, tnbr, curv_src, e1, e2,
                             THETA * SPHERE_RADIUS, dtheta_src, dphi_src);

            sum_diff2 = 0.0;
            for (i = 0; i < n; i++) {
                double w = (data_w != NULL) ? data_w[i] : 1.0;
                double g1, g2, r1, r2, h11, h12, h22, det;
                idiff = curv_src[i] - curv_trg[i];
                sum_diff2 += idiff * idiff;
                g1 = dtheta_trg[i] + dtheta_src[i];
                g2 = dphi_trg[i] + dphi_src[i];
                r1 = 0.5 * w * idiff * g1;
                r2 = 0.5 * w * idiff * g2;
                h11 = w*g1*g1 + reg_const;
                h12 = w*g1*g2;
                h22 = w*g2*g2 + reg_const;
                det = h11*h22 - h12*h12;
                if (opt->use_hessian && fabs(det) > 1e-20) {
                    Utheta[i] = (h22*r1 - h12*r2) / det;
                    Uphi[i]   = (-h12*r1 + h11*r2) / det;
                } else {
                    double denom = w*(g1*g1 + g2*g2) + reg_const;
                    Utheta[i] = r1 / denom;
                    Uphi[i]   = r2 / denom;
                }
            }

            /* clamp the step magnitude (same units/calibration as the chart) */
            if (opt->max_step_deg > 0.0) {
                double max_step = opt->max_step_deg * (PI / 180.0);
                for (i = 0; i < n; i++) {
                    double step = sqrt(Utheta[i]*Utheta[i] + Uphi[i]*Uphi[i]);
                    if (step > max_step && step > 0.0) {
                        double sc = max_step / step;
                        Utheta[i] *= sc; Uphi[i] *= sc;
                    }
                }
            }

            /* assemble the 3D tangent velocity (arc length); the minus is the
             * descent direction, matching the chart path's inverse exponential. */
            {
                double vsc = THETA * SPHERE_RADIUS * step_factor;
                for (i = 0; i < n; i++) {
                    vx[i] = -vsc * (Utheta[i]*e1[3*i]   + Uphi[i]*e2[3*i]);
                    vy[i] = -vsc * (Utheta[i]*e1[3*i+1] + Uphi[i]*e2[3*i+1]);
                    vz[i] = -vsc * (Utheta[i]*e1[3*i+2] + Uphi[i]*e2[3*i+2]);
                }
            }

            /* low-pass the velocity (fluid prior) on the sphere, then reproject
             * onto the tangent plane (as in SD). */
            if (opt->smooth_velocity) {
                smooth_heatkernel(orig_sphere, vx, fwhm_flow);
                smooth_heatkernel(orig_sphere, vy, fwhm_flow);
                smooth_heatkernel(orig_sphere, vz, fwhm_flow);
                for (i = 0; i < n; i++) {
                    double rx = Point_x(orig_sphere->points[i]);
                    double ry = Point_y(orig_sphere->points[i]);
                    double rz = Point_z(orig_sphere->points[i]);
                    double rl = sqrt(rx*rx + ry*ry + rz*rz), d;
                    if (rl < 1e-20) continue;
                    rx /= rl; ry /= rl; rz /= rl;
                    d = vx[i]*rx + vy[i]*ry + vz[i]*rz;
                    vx[i] -= d*rx; vy[i] -= d*ry; vz[i] -= d*rz;
                }
            }

            spherical_exp_map_tangent(orig_sphere, vx, vy, vz, SPHERE_RADIUS,
                                      min_angle, inc_points, opt->geodesic);
            comp_sphere = orig_sphere;
        } else {
            /* ---- lat-lon chart update ---- */
            /* gradient of the moving (source) feature */
            gradient_poly(src_sphere, steps_src, curv_src, dtheta_src, dphi_src);

            sum_diff2 = 0.0;
            for (i = 0; i < n; i++) {
                idiff = curv_src[i] - curv_trg[i];
                double idiff2 = idiff * idiff;
                sum_diff2 += idiff2;

                {
                    /* Spherical Demons Gauss-Newton step (Yeo et al. 2010):
                     *   H = w G G^T + reg*I, residual = w*idiff*G/2, u = H^-1 res
                     * with the constant Tikhonov reg (reg_const) above. G is the
                     * symmetric (static + moving) gradient. w is the per-vertex
                     * 1/variance weight (1 with no std map); it scales the data
                     * term but not the regularizer, matching SD's atlas update. */
                    double w = (data_w != NULL) ? data_w[i] : 1.0;
                    double g1 = dtheta_trg[i] + dtheta_src[i];
                    double g2 = dphi_trg[i] + dphi_src[i];
                    double r1 = 0.5 * w * idiff * g1;
                    double r2 = 0.5 * w * idiff * g2;
                    double h11 = w*g1*g1 + reg_const;
                    double h12 = w*g1*g2;
                    double h22 = w*g2*g2 + reg_const;
                    double det = h11*h22 - h12*h12;

                    if (opt->use_hessian && fabs(det) > 1e-20) {
                        Utheta[i] = (h22*r1 - h12*r2) / det;
                        Uphi[i]   = (-h12*r1 + h11*r2) / det;
                    } else {
                        double denom = w*(g1*g1 + g2*g2) + reg_const;
                        Utheta[i] = r1 / denom;
                        Uphi[i]   = r2 / denom;
                    }
                }
            }

            /* low-pass the velocity update (fluid prior) */
            if (opt->smooth_velocity) {
                smooth_heatkernel(orig_sphere, Utheta, fwhm_flow);
                smooth_heatkernel(orig_sphere, Uphi, fwhm_flow);
            }

            /* clamp per-vertex step to limit overshoot/folding */
            if (opt->max_step_deg > 0.0) {
                double max_step = opt->max_step_deg * (PI / 180.0);
                for (i = 0; i < n; i++) {
                    double step = sqrt(Utheta[i]*Utheta[i] + Uphi[i]*Uphi[i]);
                    if (step > max_step && step > 0.0) {
                        double sc = max_step / step;
                        Utheta[i] *= sc;
                        Uphi[i]   *= sc;
                    }
                }
            }

            /* scale the velocity update into the theta/phi chart */
            for (i = 0; i < n; i++) {
                Utheta[i] *= THETA * step_factor;
                Uphi[i]   *= PHI * step_factor;
            }

            if (diffeo) {
                /* integrate exp(v): warped <- warped o exp(v) */
                spherical_exp_map(src_sphere, Utheta, Uphi, SPHERE_RADIUS,
                                  min_angle, inc_points, opt->geodesic);
                comp_sphere = src_sphere;
            }
        }

        if (diffeo) {
            for (i = 0; i < n; i++) {
                cx[i] = Point_x(warped_src_sphere->points[i]);
                cy[i] = Point_y(warped_src_sphere->points[i]);
                cz[i] = Point_z(warped_src_sphere->points[i]);
            }
            /* compose curr o exp: sample the running warp at the exp positions,
             * using whichever sphere the exp was integrated from (orig_sphere for
             * the tangent path, src_sphere for the chart path). */
            if (comp_sphere->bintree != NULL) delete_the_bintree(&comp_sphere->bintree);
            create_polygons_bintree(comp_sphere,
                                    ROUND((double) comp_sphere->n_items * BINTREE_FACTOR));
            resample_xyz(comp_sphere, inc_points, n, cx, cy, cz, nx, ny, nz, opt->geodesic);
            delete_the_bintree(&comp_sphere->bintree);
            for (i = 0; i < n; i++)
                fill_Point(warped_src_sphere->points[i], nx[i], ny[i], nz[i]);
            normalize_sphere_radius(warped_src_sphere, SPHERE_RADIUS);

            /* Smooth the accumulated displacement field (elastic prior), as in
             * SD: regularize the TOTAL warp measured against the undeformed
             * sphere (orig_sphere), not just this level's increment, and smooth
             * on the sphere (uniform metric) rather than the folded cortex. This
             * re-imposes smoothness on the carried coarse warp at every finer
             * level and keeps the total deformation from accumulating roughness. */
            if (opt->smooth_displacement && fwhm_disp_level > 0.0) {
                for (i = 0; i < n; i++) {
                    cx[i] = Point_x(warped_src_sphere->points[i]) - Point_x(orig_sphere->points[i]);
                    cy[i] = Point_y(warped_src_sphere->points[i]) - Point_y(orig_sphere->points[i]);
                    cz[i] = Point_z(warped_src_sphere->points[i]) - Point_z(orig_sphere->points[i]);
                }
                smooth_heatkernel(orig_sphere, cx, fwhm_disp_level);
                smooth_heatkernel(orig_sphere, cy, fwhm_disp_level);
                smooth_heatkernel(orig_sphere, cz, fwhm_disp_level);
                for (i = 0; i < n; i++)
                    fill_Point(warped_src_sphere->points[i],
                               Point_x(orig_sphere->points[i]) + cx[i],
                               Point_y(orig_sphere->points[i]) + cy[i],
                               Point_z(orig_sphere->points[i]) + cz[i]);
                normalize_sphere_radius(warped_src_sphere, SPHERE_RADIUS);
            }
        } else {
            /* additive theta/phi flow (-no-expmap fallback) */
            for (i = 0; i < n; i++) {
                u[i] += Utheta[i];
                v[i] += Uphi[i];
            }

            if (opt->smooth_displacement && fwhm_disp_level > 0.0) {
                smooth_heatkernel(orig_sphere, u, fwhm_disp_level);
                smooth_heatkernel(orig_sphere, v, fwhm_disp_level);
            }

            copy_polygons(src_sphere, warped_src_sphere);
            apply_uv_warp(warped_src_sphere, warped_src_sphere, u, v, 1);
            normalize_sphere_radius(warped_src_sphere, SPHERE_RADIUS);
        }

        /* Metric-distortion regularizer (FreeSurfer-style distance term): one
         * gradient-descent step that pulls the warped neighbour distances back
         * toward the original sphere metric, resisting local stretch/fold while
         * still allowing large smooth, feature-driven warps. Forces are computed
         * from the pre-step positions (into dfx/dfy/dfz) before being applied. */
        if (use_dist) {
            int j;
            for (i = 0; i < n; i++) {
                double px = Point_x(warped_src_sphere->points[i]);
                double py = Point_y(warped_src_sphere->points[i]);
                double pz = Point_z(warped_src_sphere->points[i]);
                double fx = 0.0, fy = 0.0, fz = 0.0, rl, dot;
                for (j = 0; j < tn_nbr[i]; j++) {
                    int k = tnbr[i][j];
                    double dx = px - Point_x(warped_src_sphere->points[k]);
                    double dy = py - Point_y(warped_src_sphere->points[k]);
                    double dz = pz - Point_z(warped_src_sphere->points[k]);
                    double d  = sqrt(dx*dx + dy*dy + dz*dz), s;
                    if (d < 1e-20) continue;
                    s = (dist_orig[i][j] - d) / d;  /* >0: compressed -> expand */
                    fx += s*dx; fy += s*dy; fz += s*dz;
                }
                /* project onto the tangent plane at p_i */
                rl = sqrt(px*px + py*py + pz*pz);
                if (rl > 1e-20) {
                    double rx = px/rl, ry = py/rl, rz = pz/rl;
                    dot = fx*rx + fy*ry + fz*rz;
                    fx -= dot*rx; fy -= dot*ry; fz -= dot*rz;
                }
                dfx[i] = fx; dfy[i] = fy; dfz[i] = fz;
            }
            for (i = 0; i < n; i++)
                fill_Point(warped_src_sphere->points[i],
                           Point_x(warped_src_sphere->points[i]) + opt->l_dist*dfx[i],
                           Point_y(warped_src_sphere->points[i]) + opt->l_dist*dfy[i],
                           Point_z(warped_src_sphere->points[i]) + opt->l_dist*dfz[i]);
            normalize_sphere_radius(warped_src_sphere, SPHERE_RADIUS);
        }

        /* pull the source feature through the accumulated warp */
        resample_values_sphere(orig_sphere, warped_src_sphere, curv_src0, curv_src, 0, 0);
        normalizeVector(curv_src, n);

        cc = Correlation(curv_src, curv_trg, n);
        if (opt->verbose)
            printf("%02d: CC=%5.4f diff=%g sigma_x=%g fwhm-flow=%g step=%g\n",
                   it+1, cc, sum_diff2, sigma_x, fwhm_flow, step_factor);

        /* Stop at the first non-finite similarity. The test below cannot see
         * it: every comparison with NaN is false, so count_break is reset and
         * all iterations would run on a warp that can never become finite
         * again. */
        if (!isfinite(cc) || !isfinite(sum_diff2)) {
            fprintf(stderr, "Spherical Demons: the similarity is not finite at "
                    "iteration %d (CC=%g); stopping.\n", it+1, cc);
            status = ERROR;
            break;
        }

        /* adaptive step size / convergence check */
        if (it >= 3) {
            if (cc < old_cc) {
                count_break++;
                if (opt->use_line_search && step_factor > 0.25) {
                    step_factor *= 0.5;
                    if (opt->verbose)
                        printf("  -> Reducing step factor to %g\n", step_factor);
                }
            } else if (cc/old_cc < 1.00025) {
                count_break++;
            } else {
                count_break = 0;
                if (step_factor < opt->step_factor) step_factor *= 1.1;
            }

            if (count_break > 2) break;
        }

        old_cc = cc;
        if (opt->rate != 0.0 && opt->rate != 1.0)
            fwhm_flow *= opt->rate;
    }

    if (opt->debug) {
        output_values_any_format("u.txt", n, u, TYPE_DOUBLE);
        output_values_any_format("v.txt", n, v, TYPE_DOUBLE);
        output_values_any_format("warped_curv.txt", n, curv_src, TYPE_DOUBLE);
    }

    if (diffeo) {
        free(cx); free(cy); free(cz);
        free(nx); free(ny); free(nz);
        free(inc_points);
    }
    if (data_w != NULL) free(data_w);
    if (tangent) {
        free(e1); free(e2); free(vx); free(vy); free(vz);
    }
    if (use_dist) {
        for (i = 0; i < n; i++) free(dist_orig[i]);
        free(dist_orig);
        free(dfx); free(dfy); free(dfz);
    }
    if (tangent || use_dist)
        delete_all_polygon_point_neighbours(tn_nbr, tnbr);

    free(curv_src0);
    free(curv_src);
    free(curv_trg0);
    free(curv_trg);
    free(dtheta_trg);
    free(dphi_trg);
    free(dtheta_src);
    free(dphi_src);
    free(u);
    free(v);
    free(Utheta);
    free(Uphi);
    return status;
}

/**
 * \brief Fill an options struct with the default Spherical Demons setup.
 *
 * Initializes every field of \p opt to the default multi-resolution Spherical
 * Demons configuration (4-level coarse-to-fine pyramid of 320 -> 1280 -> 5120
 * -> 20480 triangles, matching the depth potential with alpha = 1/1000, 1/250,
 * 1/125 and 1/15; diffeomorphic integration, constant Tikhonov regularization).
 * Override individual fields afterwards before calling CAT_WarpDemonsRegister().
 *
 * \param opt (out) options struct to initialize
 */
void
CAT_WarpDemonsDefaults(CAT_WarpDemonsOptions *opt)
{
    opt->n_points            = 20480;
    /* 4-level coarse-to-fine pyramid. Every level matches the depth potential
     * (curvtype > 11, alpha = 1/curvtype); a smaller alpha gives a smoother,
     * larger-scale map, so the coarse levels align lobes and the fine ones
     * single folds. */
    opt->n_steps             = 4;
    /* finest level = n_points triangles, each coarser one a quarter of it, as
       both front-ends set it */
    opt->level_points[0]     = 320;
    opt->level_points[1]     = 1280;
    opt->level_points[2]     = 5120;
    opt->level_points[3]     = 20480;
    opt->curvtype[0]         = 1000;   /* depth potential, alpha = 1/1000 */
    opt->curvtype[1]         = 250;
    opt->curvtype[2]         = 125;
    opt->curvtype[3]         = 15;     /* depth potential, alpha = 1/15 */
    opt->iters               = 150;
    opt->rotate              = 1;
    opt->rot_max_degrees     = 64.0; /* FreeSurfer's default global search span */
    opt->rot_min_degrees     = 1.0;  /* the search stops below this span */
    opt->rot_nangles         = 4;    /* (4+1)^3 = 125 evaluations per pass */
    opt->smooth_velocity     = 1;   /* on (the original SD default is off) */
    opt->smooth_displacement = 1;   /* SD default: elastic displacement smoothing on */
    opt->use_hessian         = 1;
    opt->use_line_search     = 0;
    opt->use_expmap          = 1;
    opt->use_tangent         = 1;  /* default: lat-lon chart update */
    opt->geodesic            = 1;  /* default: linear-then-renormalize compose */
    opt->unfold              = 0;  /* default: no fold-removal post-step */
    opt->fwhm_flow           = 16.0;
    opt->fwhm_curv           = 16.0;
    opt->fwhm_disp           = 6.0;
    opt->rate                = 1.0;
    opt->max_step_deg        = 25.0;
    opt->sigma_x             = 20.0;  /* the original SD uses 2 */
    opt->step_factor         = 1.0;
    opt->cortex_mask         = NULL; /* no cortex masking by default */
    opt->l_dist              = 0.6;  /* metric-distortion regularizer on */
    opt->coarse_stiffness    = 1.0;  /* no extra coarse-level stiffness by default */
    opt->verbose             = 0;
    opt->debug               = 0;
}

/**
 * \brief Relax folded (negative-area) triangles in a spherical warp.
 *
 * Carrying the coarse-pyramid warp up to an irregular full-resolution mesh can
 * introduce a small number of folded triangles (orientation flips) even when
 * the registration itself is diffeomorphic. This post-step detects the folded
 * triangles, Laplacian-smooths the vertices they involve (plus a one-ring
 * dilation) on the sphere, and repeats until no folds remain or \p max_iter is
 * reached. Only the folded neighbourhood is touched, so the registration
 * elsewhere is unchanged. Mirrors FreeSurfer's MARS_simpleUnfoldMesh.
 *
 * \param sphere   (in/out) spherical mesh to unfold (reprojected to \p radius)
 * \param n_nbr    (in)     per-vertex neighbour counts
 * \param nbr      (in)     per-vertex neighbour index lists
 * \param max_iter (in)     maximum relaxation iterations
 * \param radius   (in)     sphere radius for reprojection
 * \param verbose  (in)     if nonzero, print before/after fold counts
 * \return number of folded triangles remaining
 */
static int
unfold_mesh(polygons_struct *sphere, int *n_nbr, int **nbr,
            int max_iter, double radius, int verbose)
{
    int n = sphere->n_points, iter, t, i, j, n_folds = 0, init_folds = -1;
    signed char *relax = (signed char *) malloc(n);
    Point *newpts = (Point *) malloc(sizeof(Point) * n);

    for (iter = 0; iter < max_iter; iter++) {
        for (i = 0; i < n; i++) relax[i] = 0;

        /* mark vertices of folded triangles (centroid points outward, so a
         * flipped face normal means cross . centroid < 0) */
        n_folds = 0;
        for (t = 0; t < sphere->n_items; t++) {
            int i0 = sphere->indices[POINT_INDEX(sphere->end_indices, t, 0)];
            int i1 = sphere->indices[POINT_INDEX(sphere->end_indices, t, 1)];
            int i2 = sphere->indices[POINT_INDEX(sphere->end_indices, t, 2)];
            double ux = Point_x(sphere->points[i1]) - Point_x(sphere->points[i0]);
            double uy = Point_y(sphere->points[i1]) - Point_y(sphere->points[i0]);
            double uz = Point_z(sphere->points[i1]) - Point_z(sphere->points[i0]);
            double vx2 = Point_x(sphere->points[i2]) - Point_x(sphere->points[i0]);
            double vy2 = Point_y(sphere->points[i2]) - Point_y(sphere->points[i0]);
            double vz2 = Point_z(sphere->points[i2]) - Point_z(sphere->points[i0]);
            double cx = uy*vz2 - uz*vy2, cy = uz*vx2 - ux*vz2, cz = ux*vy2 - uy*vx2;
            double gx = Point_x(sphere->points[i0]) + Point_x(sphere->points[i1]) + Point_x(sphere->points[i2]);
            double gy = Point_y(sphere->points[i0]) + Point_y(sphere->points[i1]) + Point_y(sphere->points[i2]);
            double gz = Point_z(sphere->points[i0]) + Point_z(sphere->points[i1]) + Point_z(sphere->points[i2]);
            if (cx*gx + cy*gy + cz*gz < 0.0) {
                relax[i0] = relax[i1] = relax[i2] = 1;
                n_folds++;
            }
        }
        if (init_folds < 0) init_folds = n_folds;
        if (n_folds == 0) break;

        /* dilate the relaxation set by one ring for a smoother untangle */
        for (i = 0; i < n; i++)
            if (relax[i] == 1)
                for (j = 0; j < n_nbr[i]; j++)
                    if (relax[nbr[i][j]] == 0) relax[nbr[i][j]] = 2;

        /* Jacobi Laplacian step on the marked vertices (move to neighbour mean) */
        for (i = 0; i < n; i++) {
            double sx = 0.0, sy = 0.0, sz = 0.0;
            if (!relax[i]) { newpts[i] = sphere->points[i]; continue; }
            for (j = 0; j < n_nbr[i]; j++) {
                int k = nbr[i][j];
                sx += Point_x(sphere->points[k]);
                sy += Point_y(sphere->points[k]);
                sz += Point_z(sphere->points[k]);
            }
            if (n_nbr[i] > 0) { sx /= n_nbr[i]; sy /= n_nbr[i]; sz /= n_nbr[i]; }
            fill_Point(newpts[i], sx, sy, sz);
        }
        for (i = 0; i < n; i++) sphere->points[i] = newpts[i];
        normalize_sphere_radius(sphere, radius);
    }

    if (verbose)
        printf("Unfold: %d -> %d folded triangles in %d iterations\n",
               init_folds < 0 ? 0 : init_folds, n_folds, iter);

    free(relax);
    free(newpts);
    return n_folds;
}

/**
 * \brief Print warp distortion statistics (area Jacobian + displacement).
 *
 * Compares the deformed sphere against the undeformed one at full resolution
 * and summarizes how aggressive the warp is: the per-triangle area Jacobian
 * J = area_warped / area_orig (reported as log J, which is ~0 on average since
 * the total sphere area is conserved), its range, the number of folded
 * triangles (orientation flips = loss of invertibility), and the mean
 * per-vertex great-circle displacement in mm. Useful for locating the
 * regularization sweet spot, where higher distortion need not mean better
 * downstream statistics.
 *
 * \param orig (in) undeformed sphere (radius SPHERE_RADIUS)
 * \param warp (in) deformed sphere, same topology as orig
 */
static void
report_warp_distortion(polygons_struct *orig, polygons_struct *warp)
{
    int t, i, n_items = orig->n_items, n = orig->n_points, n_valid = 0, folds = 0;
    double sum_lj = 0.0, sum_lj2 = 0.0, jmin = 1e30, jmax = -1e30, sum_disp = 0.0;

    for (t = 0; t < n_items; t++) {
        int i0 = orig->indices[POINT_INDEX(orig->end_indices, t, 0)];
        int i1 = orig->indices[POINT_INDEX(orig->end_indices, t, 1)];
        int i2 = orig->indices[POINT_INDEX(orig->end_indices, t, 2)];
        double ux, uy, uz, vx2, vy2, vz2, cx, cy, cz, ao, aw, j, lj, gx, gy, gz;

        /* original triangle area */
        ux = Point_x(orig->points[i1]) - Point_x(orig->points[i0]);
        uy = Point_y(orig->points[i1]) - Point_y(orig->points[i0]);
        uz = Point_z(orig->points[i1]) - Point_z(orig->points[i0]);
        vx2 = Point_x(orig->points[i2]) - Point_x(orig->points[i0]);
        vy2 = Point_y(orig->points[i2]) - Point_y(orig->points[i0]);
        vz2 = Point_z(orig->points[i2]) - Point_z(orig->points[i0]);
        cx = uy*vz2 - uz*vy2; cy = uz*vx2 - ux*vz2; cz = ux*vy2 - uy*vx2;
        ao = 0.5 * sqrt(cx*cx + cy*cy + cz*cz);

        /* warped triangle area + orientation (fold) check */
        ux = Point_x(warp->points[i1]) - Point_x(warp->points[i0]);
        uy = Point_y(warp->points[i1]) - Point_y(warp->points[i0]);
        uz = Point_z(warp->points[i1]) - Point_z(warp->points[i0]);
        vx2 = Point_x(warp->points[i2]) - Point_x(warp->points[i0]);
        vy2 = Point_y(warp->points[i2]) - Point_y(warp->points[i0]);
        vz2 = Point_z(warp->points[i2]) - Point_z(warp->points[i0]);
        cx = uy*vz2 - uz*vy2; cy = uz*vx2 - ux*vz2; cz = ux*vy2 - uy*vx2;
        aw = 0.5 * sqrt(cx*cx + cy*cy + cz*cz);

        /* centroid points outward (sphere centred at origin); a flipped normal
         * means the triangle folded over */
        gx = Point_x(warp->points[i0]) + Point_x(warp->points[i1]) + Point_x(warp->points[i2]);
        gy = Point_y(warp->points[i0]) + Point_y(warp->points[i1]) + Point_y(warp->points[i2]);
        gz = Point_z(warp->points[i0]) + Point_z(warp->points[i1]) + Point_z(warp->points[i2]);
        if (cx*gx + cy*gy + cz*gz < 0.0) folds++;

        if (ao > 1e-20 && aw > 1e-20) {
            j = aw / ao;
            lj = log(j);
            sum_lj += lj; sum_lj2 += lj*lj;
            if (j < jmin) jmin = j;
            if (j > jmax) jmax = j;
            n_valid++;
        }
    }

    for (i = 0; i < n; i++) {
        double ox = Point_x(orig->points[i]), oy = Point_y(orig->points[i]), oz = Point_z(orig->points[i]);
        double wx = Point_x(warp->points[i]), wy = Point_y(warp->points[i]), wz = Point_z(warp->points[i]);
        double ol = sqrt(ox*ox + oy*oy + oz*oz), wl = sqrt(wx*wx + wy*wy + wz*wz), dot, ang;
        if (ol < 1e-20 || wl < 1e-20) continue;
        dot = (ox*wx + oy*wy + oz*wz) / (ol * wl);
        if (dot >  1.0) dot =  1.0;
        if (dot < -1.0) dot = -1.0;
        ang = acos(dot);
        sum_disp += ang * SPHERE_RADIUS;   /* great-circle arc length */
    }

    if (n_valid > 0) {
        double mean_lj = sum_lj / n_valid;
        double var_lj = sum_lj2 / n_valid - mean_lj * mean_lj;
        double sd_lj = (var_lj > 0.0) ? sqrt(var_lj) : 0.0;
        printf("Warp distortion: log-J mean %.3f sd %.3f, J range [%.3g, %.3g], "
               "folds %d/%d, mean displacement %.2f mm\n",
               mean_lj, sd_lj, jmin, jmax, folds, n_items,
               n > 0 ? sum_disp / n : 0.0);
    }
}

/**
 * \brief Register a source surface to a template by warping its sphere.
 *
 * Runs Spherical Demons over a coarse-to-fine pyramid: at each level both
 * surfaces and spheres are resampled to opt->level_points[level], the chosen
 * curvature feature is matched, and the accumulated warp is carried forward to
 * the next (finer) level. An optional rigid rotation is applied to the source
 * sphere before the coarsest level, so the warp's regularization never sees
 * it. \p src and \p src_sphere (and likewise \p trg / \p trg_sphere) must
 * share vertex count and topology.
 *
 * \param src               (in)  source cortical surface mesh
 * \param src_sphere        (in)  spherical parameterization of \p src
 * \param trg               (in)  template cortical surface mesh
 * \param trg_sphere        (in)  spherical parameterization of \p trg
 * \param warped_src_sphere (out) deformed source sphere at full input resolution
 * \param opt               (in)  registration options (see CAT_WarpDemonsDefaults)
 * \return OK on success; ERROR (with a message on stderr) if the surface and
 *         sphere sizes are inconsistent, an input has non-finite coordinates, a
 *         sphere is not a spherical map (more than MAX_FOLDED_FRACTION of its
 *         triangles flip under radial projection, as after a failed inflation),
 *         or the warp turns non-finite. On ERROR \p warped_src_sphere is an
 *         empty mesh that can be passed to delete_polygons(), and a refused
 *         input is left unmodified.
 */
Status
CAT_WarpDemonsRegister(polygons_struct *src, polygons_struct *src_sphere,
                       polygons_struct *trg, polygons_struct *trg_sphere,
                       polygons_struct *warped_src_sphere,
                       const CAT_WarpDemonsOptions *opt)
{
    polygons_struct *cur_sphere, rot_sphere;
    polygons_struct *sphere = src_sphere; /* source sphere the pyramid runs on */
    double rotation_matrix[9], fwhm_curv0;
    int    i, level, n_bad;
    int    *unf_nbr = NULL, **unf_nbrs = NULL;
    Status status = OK;

    if (src->n_points != src_sphere->n_points ||
        trg->n_points != trg_sphere->n_points) {
        fprintf(stderr, "Surface and sphere must have matching size.\n");
        initialize_polygons(warped_src_sphere, WHITE, NULL);
        return ERROR;
    }

    /* Refuse inputs the registration cannot work on before anything is
     * modified or the rotation search runs. A sphere whose inflation failed
     * otherwise produced a NaN warp after the first pyramid level, and every
     * later level then ran all its iterations on NaN. */
    for (i = 0; i < 2; i++) {
        n_bad = count_nonfinite_points(i == 0 ? src : trg);
        if (n_bad > 0) {
            fprintf(stderr, "Spherical Demons: the %s surface has %d vertices "
                    "with non-finite coordinates.\n",
                    i == 0 ? "source" : "template", n_bad);
            initialize_polygons(warped_src_sphere, WHITE, NULL);
            return ERROR;
        }
    }
    if (check_input_sphere(src_sphere, "source") != OK ||
        check_input_sphere(trg_sphere, "template") != OK) {
        initialize_polygons(warped_src_sphere, WHITE, NULL);
        return ERROR;
    }

    translate_to_center_of_mass(src_sphere);
    for (i = 0; i < src_sphere->n_points; i++)
        set_vector_length(&src_sphere->points[i], SPHERE_RADIUS);
    translate_to_center_of_mass(trg_sphere);
    for (i = 0; i < trg_sphere->n_points; i++)
        set_vector_length(&trg_sphere->points[i], SPHERE_RADIUS);

    /* Estimate the initial rigid rotation before the coarse-to-fine loop begins
     * and apply it to the source sphere (see below for why it must not go into
     * the running warp).
     *
     * The rotation comes from an exhaustive coarse-to-fine global search over all
     * three angles (FreeSurfer's MRISrigidBodyAlignGlobal strategy). A local
     * optimiser is not usable here: the folding pattern is quasi-periodic, so the
     * cost has a genuine minimum one sulcus off, and a simplex converges to
     * whichever basin its seed lands in no matter how the seed is chosen. The
     * exhaustive search evaluates every candidate in the span, so its capture
     * range is the whole span rather than one basin width. */
    if (opt->rotate) {
        polygons_struct rot_src, rot_src_sphere, rot_trg, rot_trg_sphere;
        /* The search evaluates (nangles+1)^3 rotations per pass, so it runs on a
         * coarse mesh. The cost feature is a heavily smoothed large-scale depth
         * map (curvtype 1000, fwhm 50) that carries no detail beyond this
         * resolution, and a rigid 3-DOF alignment only has to be accurate to
         * about a degree. */
        int rp = ROT_GLOBAL_POINTS;

        resample_spherical_surface(src, src_sphere, &rot_src,
                                   NULL, NULL, rp);
        resample_spherical_surface(src_sphere, src_sphere, &rot_src_sphere,
                                   NULL, NULL, rp);
        resample_spherical_surface(trg, trg_sphere, &rot_trg,
                                   NULL, NULL, rp);
        resample_spherical_surface(trg_sphere, trg_sphere, &rot_trg_sphere,
                                   NULL, NULL, rp);

        smooth_heatkernel(&rot_src, NULL, 15);
        smooth_heatkernel(&rot_trg, NULL, 10);

        rotate_polygons_to_atlas_global(&rot_src, &rot_src_sphere, &rot_trg,
                                        &rot_trg_sphere, 50.0, 1000,
                                        opt->rot_max_degrees,
                                        opt->rot_min_degrees,
                                        opt->rot_nangles, 0,
                                        rotation_matrix, opt->verbose);

        /* The rotation search measures cost(R) = sum |f_src(s) - f_trg(R s)|^2
         * (see cost_for_rotation): the returned R maps SOURCE coordinates onto
         * TARGET coordinates, so R s puts every source vertex where the
         * template has it - the convention of the output sphere.
         *
         * The rotation is applied to (a copy of) the source sphere, and the
         * pyramid starts from the identity on it. Folding it into the running
         * warp instead (g = R^-1) made the elastic prior undo it: warp_demon
         * smooths the TOTAL displacement against the undeformed grid in every
         * iteration, and a rigid rotation is a first-order field that every
         * heat-kernel pass shrinks. Where the data term is weak - around the
         * featureless medial wall of the template - the warp drifted back
         * towards the unrotated input. A bumpy sphere registered to itself
         * through a map rotated by 20 deg (tests/test_demons.c) ended 1.17 deg
         * off in its featureless cap, against 0.12 deg without the rotation, and
         * on Mindboggle-101 (median rotation 15 deg) one parahippocampal gyrus
         * was carried into the template's medial wall (Dice 0.72 -> 0.00; 0.77
         * with the rotation applied here). */
        copy_polygons(src_sphere, &rot_sphere);
        rotate_polygons(&rot_sphere, NULL, rotation_matrix);
        sphere = &rot_sphere;

        delete_polygons(&rot_src);
        delete_polygons(&rot_src_sphere);
        delete_polygons(&rot_trg);
        delete_polygons(&rot_trg_sphere);
    }

    /* The running warp is stored at the full input resolution as a deformed
     * copy of the source sphere (initially the identity). It is resampled down
     * to each pyramid level, refined, then resampled back up - so the warp
     * accumulates across the coarse-to-fine levels. */
    cur_sphere = (polygons_struct *) malloc(sizeof(polygons_struct));
    copy_polygons(sphere, cur_sphere);

    for (level = 0; status == OK && level < opt->n_steps; level++) {
        int np = (opt->level_points[level] > 0) ? opt->level_points[level]
                                                 : opt->n_points;
        int ctype = opt->curvtype[level < CAT_WARP_DEMONS_MAX_STEPS ?
                                  level : CAT_WARP_DEMONS_MAX_STEPS - 1];
        /* coarse-to-fine smoothing: SD's iterated neighbour-averaging is tied to
         * vertex spacing, so scale the (mm) FWHM by vertex spacing (~1/sqrt(np)).
         * Anchor to a FIXED reference resolution (not the coarsest level) so the
         * smoothing at a given resolution is independent of pyramid depth. */
        double scale = sqrt((double) SMOOTH_REF_POINTS / (double) np);

        /* Extra Dartel-like stiffness on the coarser levels: an additional factor
         * that is coarse_stiffness at level 0 and decays linearly to 1.0 at the
         * finest level, so the coarse warp is stiffer (whole folds move together)
         * while the fine levels are left at their calibrated smoothing. */
        double stiff = 1.0;
        if (opt->coarse_stiffness > 1.0 && opt->n_steps > 1)
            stiff = 1.0 + (opt->coarse_stiffness - 1.0) *
                    (double) (opt->n_steps - 1 - level) / (double) (opt->n_steps - 1);

        double fwhm_level = opt->fwhm_flow * scale * stiff;
        double fwhm_disp_level = opt->fwhm_disp * scale * stiff;
        polygons_struct sm_src, sm_trg, sm_src_sphere, sm_trg_sphere;
        polygons_struct orig_sphere, level_warped;
        struct sphere_steps steps_src, steps_trg;
        object_struct **objects;
        double *mask_level = NULL;

        resample_spherical_surface(trg, trg_sphere, &sm_trg, NULL, NULL, np);
        resample_spherical_surface(trg_sphere, trg_sphere, &sm_trg_sphere, NULL, NULL, np);
        resample_spherical_surface(src, sphere, &sm_src, NULL, NULL, np);
        resample_spherical_surface(sphere, sphere, &orig_sphere, NULL, NULL, np);
        /* current warp resampled onto this level's grid */
        resample_spherical_surface(cur_sphere, sphere, &sm_src_sphere, NULL, NULL, np);

        init_sphere_steps(&sm_trg_sphere, &steps_trg);

        /* Pre-smooth the surface geometry before curvature estimation. This must
         * run on every level and on BOTH surfaces (as in CAT_SurfWarpDartel).
         * Doing it only at level 0 / only on the source made a high-frequency
         * feature such as mean curvature (type 0) look much worse whenever it was
         * used at a level other than the coarsest, because that level then saw
         * the raw, unsmoothed mesh - so a multi-resolution run started its finer
         * stage from a far lower correlation than the equivalent single stage. */
        if (opt->fwhm_curv > 0.0) {
            fwhm_curv0 = opt->fwhm_curv/((double)level + 1.0);
            
            smooth_heatkernel(&sm_src, NULL, fwhm_curv0);
            smooth_heatkernel(&sm_trg, NULL, fwhm_curv0/1.5);
        }

        init_sphere_steps(&sm_src_sphere, &steps_src);

        /* Resample the template cortex mask (defined at full template
         * resolution) onto this level's template grid. */
        if (opt->cortex_mask != NULL) {
            mask_level = (double *) malloc(sizeof(double) * np);
            resample_values_sphere(trg_sphere, &sm_trg_sphere, opt->cortex_mask,
                                   mask_level, 0, 0);
        }
        if (opt->verbose)
            printf("Level %d/%d: %d triangles (%d vertices), curvature type %d, "
                   "fwhm-flow %.3g%s\n", level+1, opt->n_steps, np,
                   orig_sphere.n_points, ctype, fwhm_level,
                   mask_level ? ", cortex-masked" : "");

        status = warp_demon(&sm_src, &sm_src_sphere, &orig_sphere, &sm_trg,
                            &sm_trg_sphere, &level_warped, &steps_src, &steps_trg,
                            ctype, opt, fwhm_level, fwhm_disp_level, mask_level);

        /* Carry this level's warp up to the full input resolution, stored as the
         * FORWARD map (source grid -> warped position). The next level pulls the
         * source feature through this via resample_spherical_surface(cur_sphere,
         * ...), which - like the level-0 rotation above - expects the forward
         * map. Interpolate level_warped parameterized by orig_sphere to get g;
         * the previous (orig_sphere, level_warped) order produced the inverse
         * g^{-1}, so every level past the first was fed the opposite warp. */
        if (status == OK) {
            objects = resample_surface_to_target_sphere(&level_warped, &orig_sphere,
                                                         sphere, NULL, NULL, 0, 0);
            delete_polygons(cur_sphere);
            copy_polygons(get_polygons_ptr(objects[0]), cur_sphere);
            delete_object_list(1, objects);

            /* Interpolating in a zero-area triangle of orig_sphere gives 0/0
             * weights; that is how a failed inflation turned the warp NaN. */
            n_bad = count_nonfinite_points(cur_sphere);
            if (n_bad > 0) {
                fprintf(stderr, "Spherical Demons: the warp is not finite at %d "
                        "vertices after level %d; stopping.\n", n_bad, level+1);
                status = ERROR;
            }
        } else {
            fprintf(stderr, "Spherical Demons: stopped at level %d of %d.\n",
                    level+1, opt->n_steps);
        }

        free_sphere_steps(&steps_src);
        free_sphere_steps(&steps_trg);
        delete_polygons(&sm_src);
        delete_polygons(&sm_trg);
        delete_polygons(&sm_src_sphere);
        delete_polygons(&sm_trg_sphere);
        delete_polygons(&orig_sphere);
        delete_polygons(&level_warped);
        if (mask_level != NULL) free(mask_level);
    }

    if (status != OK) {
        delete_polygons(cur_sphere);
        free(cur_sphere);
        if (sphere != src_sphere)
            delete_polygons(&rot_sphere);
        initialize_polygons(warped_src_sphere, WHITE, NULL);
        return ERROR;
    }

    /* Optional fold-removal post-step. Up-sampling the warp onto an irregular
     * full-resolution mesh can leave a few folded triangles; relax them on the
     * forward warp so it (and hence its inverse, the output) is a clean
     * diffeomorphism. Neighbour lists are shared with the output unfold below. */
    if (opt->unfold) {
        get_all_polygon_point_neighbours(sphere, &unf_nbr, &unf_nbrs);
        unfold_mesh(cur_sphere, unf_nbr, unf_nbrs, 200, SPHERE_RADIUS, opt->verbose);
    }

    if (opt->verbose) {
        report_warp_distortion(sphere, cur_sphere);
        printf("\n");
    }

    /* cur_sphere now holds the forward warp g (source grid -> warped position).
     * The output sphere is the registered parameterization of the source, i.e.
     * the inverse map g^{-1}, so that a downstream
     * resample_surface_to_target_sphere(src_surface, output_sphere, template)
     * places each source vertex at its template-aligned location. Invert once
     * here (this is the same convention the single-level output always used). */
    {
        object_struct **inv;
        inv = resample_surface_to_target_sphere(sphere, cur_sphere,
                                                sphere, NULL, NULL, 0, 0);
        copy_polygons(get_polygons_ptr(inv[0]), warped_src_sphere);
        delete_object_list(1, inv);
    }

    /* the inversion resamples, which can re-introduce a few folds on an
     * irregular mesh; clean the output too. */
    if (opt->unfold) {
        unfold_mesh(warped_src_sphere, unf_nbr, unf_nbrs, 200, SPHERE_RADIUS, opt->verbose);
        delete_all_polygon_point_neighbours(unf_nbr, unf_nbrs);
    }

    n_bad = count_nonfinite_points(warped_src_sphere);
    if (n_bad > 0) {
        fprintf(stderr, "Spherical Demons: the output sphere is not finite at %d "
                "vertices.\n", n_bad);
        delete_polygons(warped_src_sphere);
        initialize_polygons(warped_src_sphere, WHITE, NULL);
        status = ERROR;
    } else
        compute_polygon_normals(warped_src_sphere);

    delete_polygons(cur_sphere);
    free(cur_sphere);
    if (sphere != src_sphere)
        delete_polygons(&rot_sphere);

    return status;
}
