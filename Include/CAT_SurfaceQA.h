/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Quality measures of a cortical surface and its thickness: how much of the
 * surface is glued to itself (buried sulci), and the shape of the upper tail
 * of the thickness distribution.  Both were developed in T1Prep
 * (glued_sulci.py, thickness_qa.py) and give its values.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_SURFACE_QA_H_
#define _CAT_SURFACE_QA_H_

#include <bicpl.h>

#ifdef __cplusplus
extern "C"
{
#endif

/** Contact distance in mm: two banks nearer than this touch each other rather
    than face each other across a thin sulcus. */
#define CAT_GLUED_RADIUS 0.75

/** Upper bound of the dot product of the two unit normals.  Opposing banks
    point at one another (near -1), a pair on one sheet the same way (+1). */
#define CAT_GLUED_NORMAL_DOT (-0.5)

/** Pairs within this many mesh edges of each other are the same patch. */
#define CAT_GLUED_HOPS 2

/** Thickness in mm below which a vertex is left out of the skewness: the
    medial wall and other near-zero values are part of the surface and would
    decide it otherwise. */
#define CAT_THICKNESS_LOWER_CUT 1.0

/** Multiple of the median above which a vertex counts as implausibly thick. */
#define CAT_THICKNESS_HIGH_FACTOR 1.6

    /** \brief Result of CAT_SurfGluedSulci(). */
    typedef struct
    {
        int n_vertices;        /**< vertices of the surface */
        int glued_vertices;    /**< vertices that take part in a contact */
        double glued_fraction; /**< their share of all vertices */
        long contact_pairs;    /**< pairs of vertices in contact */
        double area;           /**< area of the surface in mm^2 */
    } CAT_GluedSulciStats;

    /**
     * \brief Result of CAT_ThicknessShape(); a measure that is not defined is
     *        NaN.
     */
    typedef struct
    {
        int n_vertices;        /**< vertices with a finite value */
        double median;         /**< their median in mm */
        double upper_skewness; /**< skewness of the values of at least the
                                    lower cut */
        double high_fraction;  /**< share of the finite values above the high
                                    factor times the median */
    } CAT_ThicknessShapeStats;

    /**
     * \brief Measure how much of a surface is glued to itself.
     *
     * A glued sulcus is one whose two banks were never pulled apart: two
     * patches of the surface lie a fraction of a millimetre from each other,
     * facing one another, while they are far apart across the mesh.  The
     * triangles need not cross, so a repair of self-intersections neither
     * finds nor changes them, and the surface area does not show them either.
     *
     * Counted are the vertices of all pairs that are at most \p radius apart,
     * whose unit normals have a dot product below \p normal_dot, and that are
     * more than \p hops mesh edges from each other.
     *
     * \param poly       (in)  surface; not changed.  The vertex normals are
     *                         computed here (weighted by triangle area)
     * \param radius     (in)  contact distance in mm (CAT_GLUED_RADIUS)
     * \param normal_dot (in)  bound of the dot product (CAT_GLUED_NORMAL_DOT)
     * \param hops       (in)  mesh distance that is still the same patch
     *                         (CAT_GLUED_HOPS); at least 1 is used, because the
     *                         ends of an edge are no contact
     * \param glued      (out) 1 for every vertex in contact, else 0
     *                         (n_points of them), or NULL
     * \param stats      (out) the measures
     * \return 0 on success, 1 for invalid input (no surface, a radius that is
     *         not positive, coordinates that are not finite), 2 when out of
     *         memory
     */
    int CAT_SurfGluedSulci(const polygons_struct *poly, double radius,
                           double normal_dot, int hops, unsigned char *glued,
                           CAT_GluedSulciStats *stats);

    /**
     * \brief Shape of the upper tail of a thickness map.
     *
     * Overestimated thickness that is left -- a glued sulcus the barrier of
     * PBT did not open, a thick blob in the insula -- stretches the upper tail
     * of the histogram.  The skewness over all vertices does not show that:
     * the lower tail (medial wall) dominates it.  Without the values below
     * \p lower_cut it follows independent signs of fused sulci.  It localizes
     * nothing, and overestimation spread over the whole hemisphere goes
     * unnoticed.
     *
     * \param values      (in)  thickness in mm; values that are not finite are
     *                          left out
     * \param n           (in)  their number
     * \param lower_cut   (in)  smallest value that enters the skewness
     *                          (CAT_THICKNESS_LOWER_CUT)
     * \param high_factor (in)  multiple of the median above which a vertex is
     *                          implausibly thick (CAT_THICKNESS_HIGH_FACTOR)
     * \param shape       (out) the measures: all NaN without a finite value,
     *                          the skewness NaN with fewer than three values of
     *                          at least \p lower_cut and 0 if these are equal
     * \return 0 on success, 1 for invalid input, 2 when out of memory
     */
    int CAT_ThicknessShape(const double *values, int n, double lower_cut,
                           double high_factor, CAT_ThicknessShapeStats *shape);

#ifdef __cplusplus
}
#endif

#endif /* _CAT_SURFACE_QA_H_ */
