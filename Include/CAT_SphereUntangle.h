/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Removal of the folds of a spherical map.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_SPHEREUNTANGLE_H_
#define _CAT_SPHEREUNTANGLE_H_

#include <bicpl.h>

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief Remove the folded (negative-area) triangles of a spherical map.
     *
     * A triangle counts as bad when its signed height -- twice its area over
     * its longest edge -- is below 1e-6 of the radius: folded, or so thin that
     * writing the sphere in single precision could flip it.  Bad triangles
     * that share a vertex form a cluster.  Every cluster is re-embedded on a
     * disk of the mesh around it, grown by 2, 4, 8, 16 or 32 rings until it
     * works, with the vertices just outside the disk fixed: in the gnomonic
     * plane of the disk the barrier energy of Garanzha et al. (2021,
     * "Foldover-free maps in 50 lines of code") is minimised by L-BFGS while
     * its regularisation eps is lowered until no triangle is folded.  The
     * energy compares every triangle with its shape on \p surface (degenerate
     * ones regularised), so the disk is untangled without the slivers that a
     * Tutte or Laplacian re-embedding leaves where the map is compressed --
     * which is where the folds of an inflated sphere sit.  A disk is accepted
     * only if all its triangles end up good, and no vertex outside the
     * accepted disks moves.
     *
     * A map without bad triangles is left untouched, bit for bit.  A surface
     * that is not genus 0 cannot be mapped without folds: the clusters around
     * its handles never grow into a disk and are left.
     *
     * \param surface (in)     the surface the sphere maps (e.g. the central
     *                         surface), same mesh as \p sphere
     * \param sphere  (in/out) spherical map of \p surface
     * \param verbose (in)     print the clusters and what was done with them
     * \return the number of bad triangles left (0: none), or -1 if the meshes
     *         differ, are not triangulated, or memory runs out
     */
    int CAT_SphereRemoveFolds(polygons_struct *surface, polygons_struct *sphere,
                              int verbose);

/**
 * Largest share of flipped triangles a spherical map may have.  98 spheres of
 * the CAT12 and T1Prep inflation (68k-168k vertices) have at most 0.06%,
 * T1Prep 0.7.7's spheres without fold removal up to about 0.6%, and spheres
 * whose inflation failed 43-49%.
 */
#define CAT_SPHERE_MAX_FOLDED 0.05

    /** \brief How a mesh maps onto the sphere around a centre. */
    typedef struct
    {
        int n_nonfinite;  /**< vertices with a non-finite coordinate */
        int n_triangles;  /**< triangles measured */
        double folded;    /**< share of the triangles in the minority
                               orientation, seen from the centre */
        double degree;    /**< signed solid angle of all triangles over 4 pi,
                               in the sign of the majority: 1 for a map that
                               covers the sphere once, folds or not */
        double coverage;  /**< unsigned solid angle over 4 pi: 1 without
                               folds, more with them */
    } CAT_SphereMapStats;

    /**
     * \brief Check that a mesh is a spherical map: it covers the sphere once.
     *
     * Every triangle is projected radially from \p centre onto the unit
     * sphere and its signed solid angle taken.  The sum over a closed mesh is
     * 4 pi times an integer, the degree of the map: 1 for a sphere, whatever
     * its folds, and 0 for a mesh that folds back onto itself -- which is what
     * a failed inflation leaves (both sides of a fold pushed onto one cap).
     * Neither the metric relaxation nor the fold removal can change it.  A
     * map is accepted if its degree is 1, at most CAT_SPHERE_MAX_FOLDED of
     * its triangles are flipped and every vertex is finite.  Either
     * orientation of the mesh is accepted: the minority counts as flipped.
     * 98 good spheres have a degree of 1.0000, six failed ones 0.0000.
     *
     * \param sphere     (in)  mesh to check, not modified
     * \param centre     (in)  double[3], or NULL for the vertex centroid
     * \param stats      (out) the measures, or NULL
     * \param reason     (out) why the mesh is not a map (empty if it is), or
     *                         NULL
     * \param reason_len (in)  size of \p reason
     * \return 0 if the mesh is a spherical map, 1 if not
     */
    int CAT_SphereMapCheck(polygons_struct *sphere, const double *centre,
                           CAT_SphereMapStats *stats, char *reason,
                           int reason_len);

#ifdef __cplusplus
}
#endif

#endif
