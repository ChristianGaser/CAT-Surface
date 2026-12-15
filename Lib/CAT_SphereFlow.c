/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Flow of a closed genus-0 surface to a round sphere: implicit steps with a
 * fixed Laplacian and the mass matrix of the current surface, as in
 * conformalized mean curvature flow (Kazhdan, Solomon & Ben-Chen 2012).
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_SphereFlow.h"
#include "CAT_SafeAlloc.h"
#include "CAT_Vol.h"

/* time step for a surface of the area of the unit sphere: large steps are
   cheaper in total, because the iterations of the solver grow only with the
   square root of the step */
#define FLOW_DELTA 0.2

/* the flow stops at this radius variation (SD/mean around the centroid) ... */
#define FLOW_ROUND 0.02

/* ... or when the best variation has not improved by 1% for this many steps */
#define FLOW_PATIENCE 10

#define FLOW_MAX_STEPS 60

/* relative residual of the conjugate gradients: a step is a smoothing step,
   not a measurement */
#define FLOW_CG_TOL 1e-3

#define FLOW_CG_MAX 5000

/* the Laplacian of the mesh in compressed rows */
typedef struct
{
    int     n;
    int    *rowptr;
    int    *col;
    double *degree;  /* number of neighbours */
} flow_laplacian;

/* the system of one coordinate, solved by one thread */
typedef struct
{
    const flow_laplacian *L;
    const double *mass;
    double *x;       /* in: start and right-hand side / mass; out: solution */
    int     n_iter;  /* out */
} flow_solve;

/**
 * \brief Solve (diag(mass) + FLOW_DELTA L) x = mass .* x by Jacobi-
 * preconditioned conjugate gradients, starting from x.
 *
 * \param arg (in/out) flow_solve
 * \return NULL
 */
static void *
flow_solve_worker(void *arg)
{
    flow_solve *s = (flow_solve *)arg;
    const flow_laplacian *L = s->L;
    int n = L->n, i, j, it;
    double *b, *r, *z, *p, *q, *dg, rz, rz1, bn = 0.0, rn;

    b = SAFE_MALLOC(double, n);
    r = SAFE_MALLOC(double, n);
    z = SAFE_MALLOC(double, n);
    p = SAFE_MALLOC(double, n);
    q = SAFE_MALLOC(double, n);
    dg = SAFE_MALLOC(double, n);

    for (i = 0; i < n; i++)
    {
        dg[i] = s->mass[i] + FLOW_DELTA * L->degree[i];
        b[i] = s->mass[i] * s->x[i];
        bn += b[i] * b[i];
    }
    bn = sqrt(bn);
    rz = 0.0;
    for (i = 0; i < n; i++)
    {
        double ax = dg[i] * s->x[i];

        for (j = L->rowptr[i]; j < L->rowptr[i + 1]; j++)
            ax -= FLOW_DELTA * s->x[L->col[j]];
        r[i] = b[i] - ax;
        z[i] = r[i] / dg[i];
        p[i] = z[i];
        rz += r[i] * z[i];
    }
    for (it = 0; it < FLOW_CG_MAX; it++)
    {
        double pq = 0.0, alpha, beta;

        for (i = 0; i < n; i++)
        {
            double ax = dg[i] * p[i];

            for (j = L->rowptr[i]; j < L->rowptr[i + 1]; j++)
                ax -= FLOW_DELTA * p[L->col[j]];
            q[i] = ax;
            pq += p[i] * ax;
        }
        if (pq <= 0.0)
            break;
        alpha = rz / pq;
        rn = 0.0;
        for (i = 0; i < n; i++)
        {
            s->x[i] += alpha * p[i];
            r[i] -= alpha * q[i];
            rn += r[i] * r[i];
        }
        if (sqrt(rn) < FLOW_CG_TOL * bn)
            break;
        rz1 = 0.0;
        for (i = 0; i < n; i++)
        {
            z[i] = r[i] / dg[i];
            rz1 += r[i] * z[i];
        }
        beta = rz1 / rz;
        rz = rz1;
        for (i = 0; i < n; i++)
            p[i] = z[i] + beta * p[i];
    }
    s->n_iter = it;

    free(b);
    free(r);
    free(z);
    free(p);
    free(q);
    free(dg);
    return NULL;
}

/**
 * \brief Centre the surface on its area centroid, scale it to an area of
 * 4 pi and return its lumped vertex masses and radius variation.
 *
 * \param p    (in)     mesh, for its triangles
 * \param x    (in/out) coordinates, double[3 * n]
 * \param mass (out)    vertex areas (a third of every adjacent triangle)
 * \return radius variation (SD/mean) around the centroid
 */
static double
flow_normalize(polygons_struct *p, double *x, double *mass)
{
    int n = p->n_points, i, k, t;
    double area = 0.0, c[3] = {0.0, 0.0, 0.0}, sc, rm = 0.0, rs = 0.0;

    for (i = 0; i < n; i++)
        mass[i] = 0.0;
    for (t = 0; t < p->n_items; t++)
    {
        int id[3];
        double u[3], v[3], cr[3], a;

        for (k = 0; k < 3; k++)
            id[k] = p->indices[POINT_INDEX(p->end_indices, t, k)];
        for (k = 0; k < 3; k++)
        {
            u[k] = x[3 * id[1] + k] - x[3 * id[0] + k];
            v[k] = x[3 * id[2] + k] - x[3 * id[0] + k];
        }
        cr[0] = u[1] * v[2] - u[2] * v[1];
        cr[1] = u[2] * v[0] - u[0] * v[2];
        cr[2] = u[0] * v[1] - u[1] * v[0];
        a = 0.5 * sqrt(cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]);
        area += a;
        for (k = 0; k < 3; k++)
        {
            mass[id[k]] += a / 3.0;
            c[0] += a / 3.0 * x[3 * id[k]];
            c[1] += a / 3.0 * x[3 * id[k] + 1];
            c[2] += a / 3.0 * x[3 * id[k] + 2];
        }
    }
    for (k = 0; k < 3; k++)
        c[k] /= area;
    sc = sqrt(4.0 * PI / area);
    for (i = 0; i < n; i++)
    {
        double r2 = 0.0, r;

        for (k = 0; k < 3; k++)
        {
            x[3 * i + k] = (x[3 * i + k] - c[k]) * sc;
            r2 += x[3 * i + k] * x[3 * i + k];
        }
        r = sqrt(r2);
        rm += r;
        rs += r2;
        /* a vertex behind a narrow neck can shrink below any useful area;
           the floor keeps the system positive definite */
        mass[i] = fmax(mass[i] * sc * sc, 1e-14);
    }
    rm /= n;
    return sqrt(fmax(0.0, rs / n - rm * rm)) / rm;
}

/**
 * \brief Flow a closed genus-0 surface until it is nearly round.
 *
 * Implicit steps (M_t + delta L) x_{t+1} = M_t x_t, with L the Laplacian
 * of the mesh with uniform weights, which does not change, and M_t the
 * lumped mass (vertex areas) of the current surface; after every step the
 * surface is centred on its area centroid and scaled to the area of the unit
 * sphere.  The stiffness stays fixed, as in conformalized mean curvature flow
 * (Kazhdan, Solomon & Ben-Chen 2012), which keeps that flow from pinching; it
 * did not pinch on any surface tried here.  It needs neither a centre nor a
 * star-shaped surface.  The three
 * coordinates are solved on three threads; they are independent, so the
 * result does not depend on the threading.
 *
 * \param polygons (in/out) closed triangle mesh, moved in place
 * \param verbose  (in)     print the radius variation of every step
 * \return the number of steps, or -1 if the mesh is not a closed triangle
 *         mesh
 */
int
CAT_SphereFlow(polygons_struct *polygons, int verbose)
{
    flow_laplacian L;
    flow_solve solve[3];
    int n = polygons->n_points, i, j, k, step, best_step = 0;
    int *n_nb, **nb;
    double *x, *mass, *xk[3], best = 1e30;

    if (n < 4 || polygons->n_items < 4)
        return -1;
    for (i = 0; i < polygons->n_items; i++)
        if (GET_OBJECT_SIZE(*polygons, i) != 3)
            return -1;

    create_polygon_point_neighbours(polygons, FALSE, &n_nb, &nb, NULL, NULL);
    L.n = n;
    L.rowptr = SAFE_MALLOC(int, n + 1);
    L.degree = SAFE_MALLOC(double, n);
    L.rowptr[0] = 0;
    for (i = 0; i < n; i++)
    {
        L.rowptr[i + 1] = L.rowptr[i] + n_nb[i];
        L.degree[i] = n_nb[i];
    }
    L.col = SAFE_MALLOC(int, L.rowptr[n]);
    for (i = 0; i < n; i++)
        for (j = 0; j < n_nb[i]; j++)
            L.col[L.rowptr[i] + j] = nb[i][j];
    delete_polygon_point_neighbours(polygons, n_nb, nb, NULL, NULL);

    x = SAFE_MALLOC(double, 3 * n);
    mass = SAFE_MALLOC(double, n);
    for (k = 0; k < 3; k++)
        xk[k] = SAFE_MALLOC(double, n);
    for (i = 0; i < n; i++)
        for (k = 0; k < 3; k++)
            x[3 * i + k] = Point_coord(polygons->points[i], k);

    for (step = 0; step < FLOW_MAX_STEPS; step++)
    {
        double cv = flow_normalize(polygons, x, mass);

        if (verbose)
            fprintf(stderr, "Sphere flow step %2d: radius variation %.4f\n",
                    step, cv);
        if (cv < 0.99 * best)
        {
            best = cv;
            best_step = step;
        }
        if (cv < FLOW_ROUND || step - best_step >= FLOW_PATIENCE)
            break;

        for (k = 0; k < 3; k++)
        {
            for (i = 0; i < n; i++)
                xk[k][i] = x[3 * i + k];
            solve[k].L = &L;
            solve[k].mass = mass;
            solve[k].x = xk[k];
            solve[k].n_iter = 0;
        }
        cat_parallel_run(3, flow_solve_worker, solve, sizeof(flow_solve));
        for (i = 0; i < n; i++)
            for (k = 0; k < 3; k++)
                x[3 * i + k] = xk[k][i];
    }
    if (step == FLOW_MAX_STEPS)
        flow_normalize(polygons, x, mass);

    for (i = 0; i < n; i++)
        fill_Point(polygons->points[i], x[3 * i], x[3 * i + 1], x[3 * i + 2]);

    free(L.rowptr);
    free(L.col);
    free(L.degree);
    free(x);
    free(mass);
    for (k = 0; k < 3; k++)
        free(xk[k]);
    return step;
}
