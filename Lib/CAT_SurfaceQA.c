/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Quality measures of a cortical surface and its thickness: glued sulci and
 * the upper tail of the thickness distribution.  See CAT_SurfaceQA.h.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_SurfaceQA.h"

/* Upper bound of the search grid: cells get larger than the contact distance
   beyond it, which costs time and changes no result. */
#define QA_MAX_CELLS 16777216.0

/* Vertices of polygon f: returns their number, sets *idx to the first. */
static int
polygon_vertices(const polygons_struct *poly, int f, const int **idx)
{
    int start = (f == 0) ? 0 : poly->end_indices[f - 1];

    *idx = poly->indices + start;
    return poly->end_indices[f] - start;
}

/* e1 x e2 of the triangle (a, b, c); its length is twice the area. */
static void
triangle_cross(const Point *a, const Point *b, const Point *c, double n[3])
{
    double u[3], v[3];
    int k;

    for (k = 0; k < 3; k++)
    {
        u[k] = (double)b->coords[k] - (double)a->coords[k];
        v[k] = (double)c->coords[k] - (double)a->coords[k];
    }
    n[0] = u[1] * v[2] - u[2] * v[1];
    n[1] = u[2] * v[0] - u[0] * v[2];
    n[2] = u[0] * v[1] - u[1] * v[0];
}

/* Unit vertex normals weighted by the area of the triangles (polygons are
   split into a fan), 3 per vertex; returns the area of the surface. */
static double
normals_and_area(const polygons_struct *poly, double *nrm)
{
    double n[3], len, area = 0.0;
    const int *v;
    int f, i, j, k, size;

    memset(nrm, 0, sizeof(double) * 3 * (size_t)poly->n_points);
    for (f = 0; f < poly->n_items; f++)
    {
        size = polygon_vertices(poly, f, &v);
        for (j = 1; j + 1 < size; j++)
        {
            triangle_cross(&poly->points[v[0]], &poly->points[v[j]],
                           &poly->points[v[j + 1]], n);
            area += 0.5 * sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
            for (k = 0; k < 3; k++)
            {
                nrm[3 * (size_t)v[0] + k] += n[k];
                nrm[3 * (size_t)v[j] + k] += n[k];
                nrm[3 * (size_t)v[j + 1] + k] += n[k];
            }
        }
    }
    for (i = 0; i < poly->n_points; i++)
    {
        double *p = nrm + 3 * (size_t)i;

        len = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        if (len > 0.0)
            for (k = 0; k < 3; k++)
                p[k] /= len;
    }
    return area;
}

/* Neighbours of every vertex along the polygon edges, as one list:
   list[first[i]] .. list[first[i + 1] - 1].  An edge shared by two polygons
   is listed twice, which does no harm here. */
static int
edge_lists(const polygons_struct *poly, size_t **first_out, int **list_out)
{
    size_t *first, total;
    int *list;
    const int *v;
    int f, i, j, size, a, b;

    first = (size_t *)calloc((size_t)poly->n_points + 2, sizeof(size_t));
    if (!first)
        return 0;
    /* counted two places on, so that the filling below shifts them back */
    for (f = 0; f < poly->n_items; f++)
    {
        size = polygon_vertices(poly, f, &v);
        for (j = 0; j < size; j++)
        {
            first[(size_t)v[j] + 2]++;
            first[(size_t)v[(j + 1) % size] + 2]++;
        }
    }
    for (i = 0; i < poly->n_points; i++)
        first[(size_t)i + 2] += first[(size_t)i + 1];
    total = first[(size_t)poly->n_points + 1];

    list = (int *)malloc(sizeof(int) * (total > 0 ? total : 1));
    if (!list)
    {
        free(first);
        return 0;
    }
    for (f = 0; f < poly->n_items; f++)
    {
        size = polygon_vertices(poly, f, &v);
        for (j = 0; j < size; j++)
        {
            a = v[j];
            b = v[(j + 1) % size];
            list[first[(size_t)a + 1]++] = b;
            list[first[(size_t)b + 1]++] = a;
        }
    }
    *first_out = first;
    *list_out = list;
    return 1;
}

/* Mark every vertex within hops edges of i by mark[] == i + 1.  queue holds
   n_points vertices. */
static void
mark_patch(int i, int hops, const size_t *first, const int *list, int *mark,
           int *queue)
{
    int head = 0, tail = 1, ring_end, h, v, nb;
    size_t k;

    queue[0] = i;
    mark[i] = i + 1;
    for (h = 0; h < hops; h++)
    {
        ring_end = tail;
        for (; head < ring_end; head++)
        {
            v = queue[head];
            for (k = first[v]; k < first[(size_t)v + 1]; k++)
            {
                nb = list[k];
                if (mark[nb] != i + 1)
                {
                    mark[nb] = i + 1;
                    queue[tail++] = nb;
                }
            }
        }
    }
}

/* Uniform grid over the vertices: order[start[c]] .. order[start[c + 1] - 1]
   lie in cell c. */
typedef struct
{
    double min[3], cell;
    int dim[3];
    int *cell_of, *start, *order;
} QaGrid;

static void
grid_free(QaGrid *g)
{
    free(g->cell_of);
    free(g->start);
    free(g->order);
    memset(g, 0, sizeof(*g));
}

static int
grid_index(double x, double min, double cell, int dim)
{
    int i = (int)((x - min) / cell);

    return (i < 0) ? 0 : (i >= dim ? dim - 1 : i);
}

static int
grid_build(QaGrid *g, const polygons_struct *poly, double radius)
{
    double max[3], cells;
    size_t n_cells;
    int i, k, n = poly->n_points, c;

    memset(g, 0, sizeof(*g));
    for (k = 0; k < 3; k++)
        g->min[k] = max[k] = poly->points[0].coords[k];
    for (i = 1; i < n; i++)
        for (k = 0; k < 3; k++)
        {
            double x = poly->points[i].coords[k];

            if (x < g->min[k])
                g->min[k] = x;
            if (x > max[k])
                max[k] = x;
        }
    /* a little wider than the radius: two points exactly that far apart are
       in neighbouring cells whatever the rounding of the division */
    g->cell = radius * (1.0 + 1e-6);
    for (;;)
    {
        cells = 1.0;
        for (k = 0; k < 3; k++)
            cells *= floor((max[k] - g->min[k]) / g->cell) + 1.0;
        if (cells <= QA_MAX_CELLS)
            break;
        g->cell *= 1.25;
    }
    for (k = 0; k < 3; k++)
        g->dim[k] = (int)floor((max[k] - g->min[k]) / g->cell) + 1;
    n_cells = (size_t)g->dim[0] * (size_t)g->dim[1] * (size_t)g->dim[2];

    g->cell_of = (int *)malloc(sizeof(int) * (size_t)n);
    g->order = (int *)malloc(sizeof(int) * (size_t)n);
    g->start = (int *)calloc(n_cells + 1, sizeof(int));
    if (!g->cell_of || !g->order || !g->start)
    {
        grid_free(g);
        return 0;
    }
    for (i = 0; i < n; i++)
    {
        int ix[3];

        for (k = 0; k < 3; k++)
            ix[k] = grid_index(poly->points[i].coords[k], g->min[k], g->cell,
                               g->dim[k]);
        c = ix[0] + g->dim[0] * (ix[1] + g->dim[1] * ix[2]);
        g->cell_of[i] = c;
        g->start[c + 1]++;
    }
    for (c = 0; c < (int)n_cells; c++)
        g->start[c + 1] += g->start[c];
    /* backwards, so that start[] ends where it should and the vertices of a
       cell stay in ascending order */
    for (i = n - 1; i >= 0; i--)
        g->order[--g->start[g->cell_of[i] + 1]] = i;
    /* start[c + 1] now holds the begin of cell c */
    for (c = 0; c < (int)n_cells; c++)
        g->start[c] = g->start[c + 1];
    g->start[n_cells] = n;
    return 1;
}

/**
 * \brief Measure how much of a surface is glued to itself.
 *
 * Every vertex looks for vertices within the contact distance in the 27 cells
 * of a grid around it.  The patch of the mesh it belongs to is only marked
 * when a facing vertex was found, so the search over the mesh is run for the
 * few vertices that need it.
 *
 * \param poly       (in)  surface; not changed.  The vertex normals are
 *                         computed here (weighted by triangle area)
 * \param radius     (in)  contact distance in mm (CAT_GLUED_RADIUS)
 * \param normal_dot (in)  bound of the dot product (CAT_GLUED_NORMAL_DOT)
 * \param hops       (in)  mesh distance that is still the same patch
 *                         (CAT_GLUED_HOPS); at least 1 is used, because the
 *                         ends of an edge are no contact
 * \param glued      (out) 1 for every vertex in contact, else 0 (n_points of
 *                         them), or NULL
 * \param stats      (out) the measures
 * \return 0 on success, 1 for invalid input (no surface, a radius that is not
 *         positive, coordinates that are not finite), 2 when out of memory
 */
int
CAT_SurfGluedSulci(const polygons_struct *poly, double radius,
                   double normal_dot, int hops, unsigned char *glued,
                   CAT_GluedSulciStats *stats)
{
    QaGrid grid;
    double *nrm = NULL, d, r2;
    unsigned char *flag = NULL;
    size_t *first = NULL;
    int *list = NULL, *mark = NULL, *queue = NULL;
    int n, i, j, k, m, ix[3], lo[3], hi[3], x, y, z, c, rc = 2;

    if (!stats)
        return 1;
    memset(stats, 0, sizeof(*stats));
    memset(&grid, 0, sizeof(grid));
    if (!poly || poly->n_points < 0 || !isfinite(radius) || radius <= 0.0 ||
        !isfinite(normal_dot))
        return 1;
    n = poly->n_points;
    stats->n_vertices = n;
    if (glued && n > 0)
        memset(glued, 0, (size_t)n);
    if (n == 0 || poly->n_items <= 0)
        return 0;
    for (i = 0; i < n; i++)
        for (k = 0; k < 3; k++)
            if (!isfinite(poly->points[i].coords[k]))
                return 1;
    if (hops < 1)
        hops = 1;

    nrm = (double *)malloc(sizeof(double) * 3 * (size_t)n);
    flag = (unsigned char *)calloc((size_t)n, 1);
    mark = (int *)calloc((size_t)n, sizeof(int));
    queue = (int *)malloc(sizeof(int) * (size_t)n);
    if (!nrm || !flag || !mark || !queue ||
        !edge_lists(poly, &first, &list) || !grid_build(&grid, poly, radius))
        goto done;

    stats->area = normals_and_area(poly, nrm);
    r2 = radius * radius;
    for (i = 0; i < n; i++)
    {
        int marked = 0;

        c = grid.cell_of[i];
        ix[0] = c % grid.dim[0];
        ix[1] = (c / grid.dim[0]) % grid.dim[1];
        ix[2] = c / grid.dim[0] / grid.dim[1];
        for (k = 0; k < 3; k++)
        {
            lo[k] = ix[k] > 0 ? ix[k] - 1 : 0;
            hi[k] = ix[k] < grid.dim[k] - 1 ? ix[k] + 1 : ix[k];
        }
        for (z = lo[2]; z <= hi[2]; z++)
            for (y = lo[1]; y <= hi[1]; y++)
                for (x = lo[0]; x <= hi[0]; x++)
                {
                    c = x + grid.dim[0] * (y + grid.dim[1] * z);
                    for (m = grid.start[c]; m < grid.start[c + 1]; m++)
                    {
                        double dist = 0.0, dot = 0.0;

                        j = grid.order[m];
                        if (j <= i)
                            continue;
                        for (k = 0; k < 3; k++)
                        {
                            d = (double)poly->points[i].coords[k] -
                                (double)poly->points[j].coords[k];
                            dist += d * d;
                            dot += nrm[3 * (size_t)i + k] *
                                   nrm[3 * (size_t)j + k];
                        }
                        if (dist > r2 || dot >= normal_dot)
                            continue;
                        if (!marked)
                        {
                            mark_patch(i, hops, first, list, mark, queue);
                            marked = 1;
                        }
                        if (mark[j] == i + 1)
                            continue;
                        stats->contact_pairs++;
                        flag[i] = flag[j] = 1;
                    }
                }
    }
    for (i = 0; i < n; i++)
        stats->glued_vertices += flag[i];
    stats->glued_fraction = (double)stats->glued_vertices / n;
    if (glued)
        memcpy(glued, flag, (size_t)n);
    rc = 0;

done:
    grid_free(&grid);
    free(nrm);
    free(flag);
    free(mark);
    free(queue);
    free(first);
    free(list);
    if (rc)
        memset(stats, 0, sizeof(*stats));
    return rc;
}

static int
compare_double(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;

    return (x > y) - (x < y);
}

/**
 * \brief Shape of the upper tail of a thickness map.
 *
 * The skewness is m3 / m2^1.5 of the values of at least \p lower_cut (without
 * a correction for the sample size), the median the mean of the two middle
 * values for an even number of them.
 *
 * \param values      (in)  thickness in mm; values that are not finite are
 *                          left out
 * \param n           (in)  their number
 * \param lower_cut   (in)  smallest value that enters the skewness
 *                          (CAT_THICKNESS_LOWER_CUT)
 * \param high_factor (in)  multiple of the median above which a vertex is
 *                          implausibly thick (CAT_THICKNESS_HIGH_FACTOR)
 * \param shape       (out) the measures: all NaN without a finite value, the
 *                          skewness NaN with fewer than three values of at
 *                          least \p lower_cut and 0 if these are equal
 * \return 0 on success, 1 for invalid input, 2 when out of memory
 */
int
CAT_ThicknessShape(const double *values, int n, double lower_cut,
                   double high_factor, CAT_ThicknessShapeStats *shape)
{
    double *t, mean = 0.0, m2 = 0.0, m3 = 0.0, d;
    int i, m = 0, first, n_high = 0, n_upper;

    if (!shape)
        return 1;
    shape->n_vertices = 0;
    shape->median = NAN;
    shape->upper_skewness = NAN;
    shape->high_fraction = NAN;
    if (n < 0 || (n > 0 && !values) || isnan(lower_cut) || isnan(high_factor))
        return 1;
    if (n == 0)
        return 0;

    t = (double *)malloc(sizeof(double) * (size_t)n);
    if (!t)
        return 2;
    for (i = 0; i < n; i++)
        if (isfinite(values[i]))
            t[m++] = values[i];
    shape->n_vertices = m;
    if (m == 0)
    {
        free(t);
        return 0;
    }
    qsort(t, (size_t)m, sizeof(double), compare_double);
    shape->median = (m % 2) ? t[m / 2] : 0.5 * (t[m / 2 - 1] + t[m / 2]);

    for (i = 0; i < m; i++)
        if (t[i] > high_factor * shape->median)
            n_high++;
    shape->high_fraction = (double)n_high / m;

    for (first = 0; first < m && t[first] < lower_cut; first++)
        ;
    n_upper = m - first;
    if (n_upper >= 3)
    {
        for (i = first; i < m; i++)
            mean += t[i];
        mean /= n_upper;
        for (i = first; i < m; i++)
        {
            d = t[i] - mean;
            m2 += d * d;
            m3 += d * d * d;
        }
        m2 /= n_upper;
        m3 /= n_upper;
        /* equal values may leave a rounding of the mean, no spread */
        shape->upper_skewness = (t[first] == t[m - 1] || m2 <= 0.0)
                                    ? 0.0
                                    : m3 / pow(m2, 1.5);
    }
    free(t);
    return 0;
}
