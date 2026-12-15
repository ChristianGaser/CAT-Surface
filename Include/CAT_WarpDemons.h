/*
 * CAT_WarpDemons.h
 *
 * Spherical Demons surface registration driver used by CAT_SurfSphericalDemon.
 *
 * Matches a source cortical surface to a template by deforming the source
 * sphere (Spherical Demons, Yeo et al., IEEE TMI 2010). Each per-vertex
 * Gauss-Newton velocity step is integrated with a scaling-and-squaring
 * exponential map and composed onto the running warp, mirroring
 * SD_SphericalExpMap.m from the reference Spherical Demons toolbox. The warp is
 * refined coarse-to-fine over a multi-resolution pyramid.
 */

#ifndef CAT_WARP_DEMONS_H
#define CAT_WARP_DEMONS_H

#include <bicpl.h>

#ifdef __cplusplus
extern "C" {
#endif

#define CAT_WARP_DEMONS_MAX_STEPS 4

/**
 * \brief Options controlling demon-based spherical registration.
 *
 * Populate with CAT_WarpDemonsDefaults() and override fields as needed before
 * calling CAT_WarpDemonsRegister().
 */
typedef struct {
    int    n_points;            /**< fallback resolution if level_points is unset,
                                   in triangles of the icosahedral grid (20480
                                   triangles = 10242 vertices) */
    int    level_points[CAT_WARP_DEMONS_MAX_STEPS]; /**< resolution per pyramid level
                                   (coarse -> fine), in triangles; <=0 falls back
                                   to n_points */
    int    n_steps;             /**< number of multi-resolution levels
                                   (1..CAT_WARP_DEMONS_MAX_STEPS) */
    int    curvtype[CAT_WARP_DEMONS_MAX_STEPS]; /**< feature per level, as in
                                   get_polygon_vertex_curvatures_cg():
                                   0 mean curv (3mm, deg), 1 gaussian,
                                   2 curvedness, 3 shape index,
                                   4 mean curv (rad), 5 sulcal-depth-like,
                                   6 bending energy, 7 sharpness, 8 folding
                                   index, 9 min curv, 10 max curv, 11 sulc
                                   (inflation-based depth), >11 depth potential
                                   with alpha = 1/curvtype (the default at every
                                   level) */
    int    iters;               /**< maximum iterations per level */
    int    rotate;              /**< rigid rotation pre-alignment, applied to the
                                   source sphere before level 0. The
                                   rotation is found by an exhaustive
                                   coarse-to-fine global search over all three
                                   angles (as FreeSurfer's
                                   MRISrigidBodyAlignGlobal), whose capture range
                                   is the full search span rather than the width
                                   of one basin - a local search cannot escape
                                   the neighbouring-fold minimum that the
                                   quasi-periodic folding pattern creates. */
    double rot_max_degrees;     /**< rotation search: half-width of the initial span */
    double rot_min_degrees;     /**< rotation search: stop below this span */
    int    rot_nangles;         /**< rotation search: grid samples per axis per pass;
                                   cost grows as (nangles+1)^3 per pass. */
    int    smooth_velocity;     /**< low-pass the velocity update (fluid prior; default
                                   on, the original SD default is off) */
    int    smooth_displacement; /**< low-pass the displacement field (elastic prior; SD default on) */
    int    use_hessian;         /**< per-vertex Gauss-Newton 2x2 Hessian update */
    int    use_line_search;     /**< adaptive step backtracking on stalled CC */
    int    use_expmap;          /**< diffeomorphic scaling-and-squaring exp map */
    int    use_tangent;         /**< per-vertex tangent-plane update (SD) instead of
                                   the global lat-lon chart; requires use_expmap */
    int    geodesic;            /**< compose the exp-map warp with geodesic (slerp)
                                   barycentric interpolation on the sphere instead
                                   of linear-then-renormalize */
    int    unfold;              /**< if nonzero, run a post-step that relaxes folded
                                   (negative-area) triangles in the final warp
                                   until orientations are restored (at most 200
                                   iterations); removes up-sampling folds */
    double fwhm_flow;           /**< FWHM for velocity-update smoothing (fluid) */
    double fwhm_curv;           /**< FWHM of the surface smoothing before the
                                   feature is computed, divided by the level
                                   number (1..n_steps) and by a further 1.5 for
                                   the template */
    double fwhm_disp;           /**< FWHM for displacement-field smoothing (elastic) */
    double rate;                /**< per-iteration multiplier for fwhm_flow */
    double max_step_deg;        /**< clamp per-iteration step (deg); <=0 disables */
    double sigma_x;             /**< SD regularization weight (= max_step; default 20,
                                   the original SD uses 2) */
    double step_factor;         /**< global step-size factor */
    double *cortex_mask;        /**< optional per-vertex cortex mask on the TEMPLATE
                                   mesh, length trg->n_points. 0 excludes a vertex
                                   (e.g. medial wall) from the data term; resampled
                                   to each pyramid level.
                                   NULL = include all vertices. */
    double l_dist;              /**< weight of the metric-distortion regularizer
                                   (FreeSurfer-style distance term): per-iteration
                                   gradient step pulling warped neighbour distances
                                   back toward the original sphere metric. Resists
                                   local stretch/fold. 0 = off. */
    double coarse_stiffness;    /**< extra large-scale regularization on the coarser
                                   pyramid levels (Dartel-like stiffness): the flow
                                   and displacement smoothing FWHM are multiplied by
                                   a factor that is coarse_stiffness at level 0 and
                                   decays linearly to 1.0 at the finest level. A
                                   stiffer coarse warp moves whole folds together and
                                   resists a sulcus slipping one wavelength into its
                                   neighbour. 1.0 = off (default); try 1.5-2.5. */
    int    verbose;             /**< print per-iteration progress */
    int    debug;               /**< write intermediate debug files */
} CAT_WarpDemonsOptions;

/**
 * \brief Fill an options struct with the default multi-resolution SD setup.
 *
 * Uses Spherical Demons (Yeo et al.) with diffeomorphic integration and a
 * 4-level coarse-to-fine depth-potential pyramid (320 -> 1280 -> 5120 -> 20480
 * triangles, i.e. 162 -> 642 -> 2562 -> 10242 vertices: n_points at the finest
 * level, a quarter of it at each coarser one; alpha = 1/1000, 1/250, 1/125 and
 * 1/15).
 * Smoothing FWHM is scaled by mesh spacing, anchored to a fixed reference
 * resolution. Rotation pre-alignment, velocity and elastic displacement
 * smoothing, the Tikhonov regularization (sigma_x = 20) and the
 * metric-distortion regularizer (l_dist = 0.6) are enabled.
 *
 * \param opt (out) options struct to initialize
 */
void CAT_WarpDemonsDefaults(CAT_WarpDemonsOptions *opt);

/**
 * \brief Register a source surface to a template by warping its sphere.
 *
 * Resamples both surfaces and their spheres to opt->n_points, optionally
 * applies a rigid rotation pre-alignment to the source sphere, then runs
 * Spherical Demons registration for each feature stage, carrying the
 * accumulated warp forward between stages. The rotation is not part of the
 * warp, so the elastic prior on the warp cannot shrink it back. The deformed
 * source sphere at full input resolution is returned.
 *
 * \param src               (in)  source cortical surface mesh
 * \param src_sphere        (in)  spherical parameterization of src
 * \param trg               (in)  template cortical surface mesh
 * \param trg_sphere        (in)  spherical parameterization of trg
 * Inputs are checked before anything runs: a surface with non-finite
 * coordinates, or a sphere of which more than 5% of the triangles flip when it
 * is projected radially onto a sphere (as after a failed spherical inflation),
 * is refused. The registration also stops at the first non-finite feature,
 * similarity or warp instead of iterating on NaN.
 *
 * \param src               (in)  source cortical surface mesh
 * \param src_sphere        (in)  spherical parameterization of src
 * \param trg               (in)  template cortical surface mesh
 * \param trg_sphere        (in)  spherical parameterization of trg
 * \param warped_src_sphere (out) deformed source sphere (caller-allocated,
 *                                overwritten with the registration result;
 *                                an empty mesh that delete_polygons() accepts
 *                                on ERROR)
 * \param opt               (in)  registration options
 * \return OK on success; ERROR (with a message on stderr) on invalid input, a
 *         sphere that is not a spherical map, or a non-finite warp
 */
Status CAT_WarpDemonsRegister(polygons_struct *src, polygons_struct *src_sphere,
                              polygons_struct *trg, polygons_struct *trg_sphere,
                              polygons_struct *warped_src_sphere,
                              const CAT_WarpDemonsOptions *opt);

#ifdef __cplusplus
}
#endif

#endif
