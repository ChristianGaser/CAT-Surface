/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 * $Id$
 *
 */

/*
 * Compensate cortical thickness for folding-related variation.
 *
 * This implements a simple regression-based correction inspired by:
 *
 *   Nagehan Demirci, Timothy S. Coalson, Maria A. Holland,
 *   David C. Van Essen, Matthew F. Glasser
 *   "Compensating Cortical Thickness for Cortical Folding-Related Variation"
 *   https://doi.org/10.1101/2025.05.03.651968
 *
 * The folding measure is the shape index, smoothed on the surface with a
 * heat kernel (FWHM = 3 mm). Thickness is projected onto its linear and
 * squared term (via pseudo-inverse) and the projection is subtracted.
 *
 * The paper regresses on several curvature measures, and so did this function:
 * Gaussian curvature, curvedness, shape index and mean curvature. All but the
 * shape index are unbounded. A central surface has between none and about 1700
 * vertices with an edge of some hundredths of a millimetre, where curvature
 * reaches 1e2 to 1e5 per mm against about 3 per mm (p99.9) on a clean mesh.
 * These vertices determined the coefficients of the fit, so that the strength
 * of the correction of the whole hemisphere depended on how degenerate they
 * were. The shape index lies between -1 and 1 whatever the mesh looks like.
 */

#include <bicpl.h>
#include <math.h>

#include "CAT_CorrectThicknessFolding.h"
#include "CAT_Curvature.h"
#include "CAT_Math.h"
#include "CAT_Smooth.h"

/* curvature types of get_polygon_vertex_curvatures_cg() */
#define CURV_SHAPE_INDEX 3
#define CURV_MEAN        4

#define FOLDING_FWHM 3.0 /* smoothing of the folding measures in mm */
#define N_BETA       3   /* shape index, its square, constant */

/**
 * \brief Correct thickness values for folding-related variation (weighted).
 *
 * Regresses thickness on the smoothed shape index (linear and squared) and
 * removes the projection from thickness values. Optionally applies a
 * per-vertex weighting based on deviation from the mean thickness.
 *
 * The correction is restricted to vertices with positive mean curvature. With
 * the outward-oriented surfaces CAT produces that is convex, i.e. gyral,
 * cortex (the opposite of FreeSurfer's ?h.curv sign): on real central
 * surfaces the smoothed mean curvature averages -0.12 in the deepest quarter
 * of the sulcal depth and +0.14 in the shallowest.
 *
 * \param polygons  (in)  surface mesh
 * \param n_vals    (in)  number of thickness values (must match n_points)
 * \param thickness (in/out) thickness values, corrected in-place
 * \param slope     (in)  thickness-based weighting strength (0.0 disables weighting)
 * \return OK on success, ERROR otherwise
 */
Status
CAT_CorrectThicknessFoldingWeighted(polygons_struct *polygons, int n_vals,
                                    double *thickness, double slope)
{
    double *shape_index, *mean_curvatures;
    double *orig_thickness;
    double **G, **invG, beta[N_BETA];
    double mean_thickness, std_thickness;
    int i, j;
    int *n_neighbours, **neighbours;

    if (polygons == NULL || thickness == NULL)
        return (ERROR);

    if (n_vals <= 0 || polygons->n_points != n_vals)
        return (ERROR);

    /* Keep original thickness for weighting, then remove mean for regression. */
    orig_thickness = (double *)malloc(sizeof(double) * n_vals);
    for (i = 0; i < n_vals; i++)
        orig_thickness[i] = thickness[i];

    /* remove mean from thickness (regression is done in original units) */
    mean_thickness = get_mean_double(orig_thickness, n_vals, 0);
    std_thickness = get_std_double(orig_thickness, n_vals, 0);
    if (!isfinite(std_thickness) || std_thickness <= 1e-12)
        std_thickness = 1.0;

    for (i = 0; i < n_vals; i++)
        thickness[i] -= mean_thickness;

    get_all_polygon_point_neighbours(polygons, &n_neighbours, &neighbours);

    shape_index = (double *)malloc(sizeof(double) * n_vals);
    mean_curvatures = (double *)malloc(sizeof(double) * n_vals);

    /* The sign of the mean curvature selects the convex vertices below. It
       has to be the sign of the geometry, so it is never centred. */
    get_polygon_vertex_curvatures_cg(polygons, n_neighbours, neighbours, 0.0,
                                     CURV_MEAN, mean_curvatures);
    smooth_heatkernel(polygons, mean_curvatures, FOLDING_FWHM);

    get_polygon_vertex_curvatures_cg(polygons, n_neighbours, neighbours, 0.0,
                                     CURV_SHAPE_INDEX, shape_index);
    /* 0/0 where the surface is flat */
    for (i = 0; i < n_vals; i++)
        if (!isfinite(shape_index[i]))
            shape_index[i] = 0.0;
    smooth_heatkernel(polygons, shape_index, FOLDING_FWHM);

    /* Design matrix: linear and squared term, each centred, and a constant */
    ALLOC2D(G, n_vals, N_BETA);
    ALLOC2D(invG, N_BETA, n_vals);
    normalize_double(shape_index, n_vals);
    for (i = 0; i < n_vals; i++)
    {
        G[i][0] = shape_index[i];
        shape_index[i] *= shape_index[i];
    }
    normalize_double(shape_index, n_vals);
    for (i = 0; i < n_vals; i++)
    {
        G[i][1] = shape_index[i];
        G[i][2] = 1.0;
    }

    /* Compute pseudo inverse from design matrix */
    (void)pinv(n_vals, N_BETA, G, invG);

    /* Get betas */
    for (i = 0; i < N_BETA; i++)
    {
        beta[i] = 0.0;
        for (j = 0; j < n_vals; j++)
            beta[i] += invG[i][j] * thickness[j];
    }

    /* Correct thickness by removing effects due to folding */
    for (i = 0; i < n_vals; i++)
    {
        double proj = 0.0;
        double w = 1.0;
        for (j = 0; j < N_BETA; j++)
            proj += G[i][j] * beta[j];

        double signed_feature;

        signed_feature = (orig_thickness[i] - mean_thickness) / std_thickness;

        /*
         * Bound the weighting response to avoid extreme correction strength
         * while preserving directionality (larger feature -> larger weight).
         */
        if (mean_curvatures[i] < 0)
            w = 0.0;
        else
            w = 1.0 + slope * tanh(signed_feature);

        if (!isfinite(w) || w < 0.0)
            w = 0.0;

        thickness[i] -= w * proj;
    }

    FREE2D(G);
    FREE2D(invG);

    /* add mean again */
    for (i = 0; i < n_vals; i++)
        thickness[i] += mean_thickness;

    free(shape_index);
    free(mean_curvatures);
    free(orig_thickness);

    delete_all_polygon_point_neighbours(n_neighbours, neighbours);

    return (OK);
}

/**
 * \brief Correct thickness values for folding-related variation (unweighted).
 *
 * Convenience wrapper that applies the weighted correction with slope 0.0.
 *
 * \param polygons  (in)  surface mesh
 * \param n_vals    (in)  number of thickness values (must match n_points)
 * \param thickness (in/out) thickness values, corrected in-place
 * \return OK on success, ERROR otherwise
 */
Status
CAT_CorrectThicknessFolding(polygons_struct *polygons, int n_vals,
                            double *thickness)
{
    return (CAT_CorrectThicknessFoldingWeighted(polygons, n_vals, thickness, 0.0));
}
