/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Flow of a closed genus-0 surface to a round sphere, for surfaces whose
 * radial inflation fails.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_SPHEREFLOW_H_
#define _CAT_SPHEREFLOW_H_

#include <bicpl.h>

#ifdef __cplusplus
extern "C"
{
#endif

    /**
     * \brief Flow a closed genus-0 surface until it is nearly round.
     *
     * Implicit steps (M_t + delta L) x_{t+1} = M_t x_t, with L the Laplacian
     * of the mesh with uniform weights, which does not change, and M_t the
     * lumped mass (vertex areas) of the current surface; after every step the
     * surface is centred on its area centroid and scaled to the area of the
     * unit sphere.  The stiffness stays fixed, as in conformalized mean
     * curvature flow (Kazhdan, Solomon & Ben-Chen 2012), which keeps that
     * flow from pinching; it did not pinch on any surface tried here.  The
     * flow needs neither a centre nor a star-shaped surface, which the radial
     * inflation of surf_to_sphere() needs both of: it fails on a hemisphere
     * whose centroid lies in a large lesion cavity.  The flow stops when the radius
     * around the centroid varies by less than 2% (SD/mean) or stops improving.
     *
     * The result is centred on the origin with an area of 4 pi; project it
     * onto a sphere to get the map.  Like a conformal map it compresses the
     * parts of the surface behind narrow necks.
     *
     * \param polygons (in/out) closed triangle mesh, moved in place
     * \param verbose  (in)     print the radius variation of every step
     * \return the number of steps, or -1 if the mesh is not a closed triangle
     *         mesh
     */
    int CAT_SphereFlow(polygons_struct *polygons, int verbose);

#ifdef __cplusplus
}
#endif

#endif
