/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Cortical surfaces and thickness of one hemisphere as one chain, in the
 * order and with the settings T1Prep runs them (surface_estimation.py):
 * projection-based thickness (CAT_VolPbt), marching cubes (CAT_MarchingCubes),
 * mesh reduction, deformation of the central surface (CAT_Deform), repair of
 * self-intersections (CAT_Intersect), mapping of the thickness onto the
 * surface, pial and white surfaces (CAT_SurfPialWhite) with the central
 * surface as their average, folding correction of the thickness
 * (CAT_CorrectThicknessFolding), vertex area, the spherical map
 * (surf_to_sphere, CAT_SphereRelax, CAT_SphereUntangle) and its registration
 * by Spherical Demons (CAT_WarpDemons), with quality measures of the result
 * (CAT_SurfaceQA).
 *
 * Copyright Christian Gaser, University of Jena.
 */

#ifndef _CAT_SURFACE_CHAIN_H_
#define _CAT_SURFACE_CHAIN_H_

#include <bicpl.h>

#include "CAT_NiftiLib.h"
#include "CAT_SphereUntangle.h"
#include "CAT_SurfaceQA.h"
#include "CAT_VolPbt.h"

#ifdef __cplusplus
extern "C"
{
#endif

/** Additive PBT thickness correction in mm for a label map that AMAP did not
    refine (T1Prep's value).  It compensates the border shift of the
    segmentation that produced the label map, so it belongs to the pipeline,
    not to PBT -- which is why CAT_PbtOptionsInit() keeps its own. */
#define CAT_SURFEST_CORRECT_THICKNESS (-0.05)

/** The same for a label map that AMAP refined, whose cortex is thinner.  Its
    error against CAT26 and FreeSurfer 8 is lowest at 0.15 to 0.30 mm; it was
    0 up to cat-surf 1.2.7.  See CLAUDE.md. */
#define CAT_SURFEST_CORRECT_THICKNESS_AMAP 0.25

/** Gate of the sulcal barrier as a multiple of the reference thickness
    (T1Prep's value; the library default of PBT is 1.5).  On 8 hemispheres
    1.3 kept the precision of 1.5 and raised the recall, 1.2 matches the mean
    of the pial-white distance best; see CLAUDE.md. */
#define CAT_SURFEST_BARRIER_GMTFACTOR 1.2

/** The same for a label map that AMAP refined.  Its cortex is thinner and its
    sulci are opener, so that 1.2 cuts into cortex that is thick, not fused:
    the thickness of the temporal lobe above all; see CLAUDE.md. */
#define CAT_SURFEST_BARRIER_GMTFACTOR_AMAP 1.5

    /**
     * \brief Called by CAT_SurfEstimate() when a step begins and when it is
     *        done, in the thread that called it.
     *
     * The names, in this order: "projection-based thickness", "marching cubes"
     * and "mesh reduction" (neither with an initial surface), "deformation",
     * "thickness on the surface", "pial and white surfaces" (with pial_white),
     * "folding correction" (with correct_folding), "vertex area", "surface QA",
     * "spherical map" (with sphere), "spherical registration" (with templates,
     * if there is a spherical map).  What the step printed is flushed from the
     * C stdout before the second call.
     *
     * \param name    (in) name of the step
     * \param seconds (in) negative when the step begins, its wall-clock time
     *                     when it is done; a step that fails is not reported
     *                     again
     * \param data    (in) CAT_SurfEstimateOptions::step_data
     * \return 0 to go on, anything else to stop the chain here
     */
    typedef int (*CAT_SurfEstimateStepFn)(const char *name, double seconds,
                                          void *data);

    /**
     * \brief Options of CAT_SurfEstimate().  Initialise with
     *        CAT_SurfEstimateOptionsInit(), which sets T1Prep's defaults.
     *
     * Every other setting of the steps is fixed at the value T1Prep passes;
     * the single tools have all of their options.
     */
    typedef struct
    {
        int vessel;               /**< blood-vessel correction of the label map
                                       before PBT (default 1) */
        int median_filter;        /**< median-filter passes of PBT and marching
                                       cubes (default 1) */
        double pre_fwhm;          /**< FWHM in mm of the pre-smoothing of
                                       marching cubes (default 2) */
        double correct_thickness; /**< additive PBT thickness correction in mm
                                       (default CAT_SURFEST_CORRECT_THICKNESS;
                                       CAT_SURFEST_CORRECT_THICKNESS_AMAP for
                                       a label map refined by AMAP) */
        double barrier_gmtfactor; /**< gate of the sulcal barrier as a multiple
                                       of the reference thickness (default
                                       CAT_SURFEST_BARRIER_GMTFACTOR;
                                       CAT_SURFEST_BARRIER_GMTFACTOR_AMAP for a
                                       label map refined by AMAP) */
        double barrier_ref_contra; /**< reference thickness of the other
                                       hemisphere in mm, from
                                       CAT_SurfEstimateBarrierReference(); both
                                       hemispheres are then gated by the mean of
                                       the two references.  0 (default): gated
                                       by the reference of this hemisphere */
        polygons_struct *initial; /**< surface to start the deformation from
                                       instead of marching cubes, such as the
                                       central surface of another time point: a
                                       closed triangle mesh in the space of the
                                       label map, taken as it is (no reduction)
                                       and not changed.  NULL (default):
                                       marching cubes */
        int pial_white;           /**< estimate the pial and white surfaces and
                                       replace the central surface by their
                                       average (default 1) */
        int correct_folding;      /**< correct the thickness for folding
                                       (default 1) */
        int sphere;               /**< make the spherical map of the central
                                       surface (default 1); needed for the
                                       registration */
        int keep_volumes;         /**< keep the PBT thickness and PPM volumes in
                                       the result (default 0) */
        CAT_SurfEstimateStepFn step; /**< called at the begin and the end of
                                       every step (default NULL) */
        void *step_data;          /**< passed on to step (default NULL) */
        int verbose;              /**< print every step and its run time, and
                                       the output of the steps (default 0) */
    } CAT_SurfEstimateOptions;

    /**
     * \brief What CAT_SurfEstimate() made.  Release with
     *        CAT_SurfEstimateResultFree().
     *
     * After a failure it holds what was complete by then: with a central
     * surface also n_points and euler, and every other output that is there
     * belongs to that surface.
     *
     * Values that T1Prep passes from one step to the next through a file are
     * rounded to single precision where it does, so that the chain gives what
     * the chain of the single tools gives.
     */
    typedef struct
    {
        object_struct *central;    /**< final central surface; after a failure
                                        the last one that was complete */
        object_struct *pial;       /**< pial surface; NULL without pial_white */
        object_struct *white;      /**< white surface; NULL without pial_white */
        object_struct *sphere;     /**< spherical map of the central surface;
                                        NULL without sphere or if it failed */
        object_struct *sphere_reg; /**< the sphere registered to the template;
                                        NULL without templates or sphere */
        int n_points;              /**< vertices of every surface above */
        double *pbt;               /**< PBT thickness sampled at the central
                                        surface, in mm */
        double *thickness;         /**< thickness after the folding correction,
                                        clipped to 1e-10..6 mm (the PBT
                                        thickness without it) */
        double *area;              /**< vertex area of the central surface,
                                        mm^2 */
        float *gmt;                /**< PBT thickness volume (keep_volumes) */
        float *ppm;                /**< percentage position map (keep_volumes) */
        double barrier_ref;        /**< reference thickness of this hemisphere
                                        in mm; 0 if it could not be estimated */
        double barrier_ref_shared; /**< mean of the references of both
                                        hemispheres, which the gate was a
                                        multiple of; 0 when this hemisphere was
                                        gated by its own */
        int euler;                 /**< Euler characteristic of the
                                        marching-cubes or initial surface (2:
                                        genus 0) */
        int sphere_failed;         /**< 1 if the inflation and the flow that
                                        replaces it gave no spherical map: no
                                        sphere and no registration */
        CAT_SphereMapStats sphere_map; /**< measures of the spherical map, also
                                        of a failed one (all 0 without sphere) */
        int sphere_folds_kept;     /**< 1 if the fold removal failed and the
                                        sphere keeps its folds */
        double area_total;         /**< total area of the central surface */
        int qa_done;               /**< 1 if the two measures below were made */
        CAT_GluedSulciStats glued; /**< contacts of the central surface with
                                        itself */
        CAT_ThicknessShapeStats shape; /**< upper tail of thickness */
    } CAT_SurfEstimateResult;

    /**
     * \brief Set T1Prep's defaults.
     *
     * \param opts (out) options to initialise
     */
    void CAT_SurfEstimateOptionsInit(CAT_SurfEstimateOptions *opts);

    /**
     * \brief PBT options of the chain: the library defaults with T1Prep's
     *        sulcal barrier, gate, median filter and thickness correction.
     *
     * \param opts (in)  options of the chain
     * \param pbt  (out) options for CAT_VolComputePbt() and
     *                   CAT_VolPbtBarrierReference()
     */
    void CAT_SurfEstimatePbtOptions(const CAT_SurfEstimateOptions *opts,
                                    CAT_PbtOptions *pbt);

    /**
     * \brief Reference thickness of the sulcal-barrier gate of a label map,
     *        preprocessed as CAT_SurfEstimate() preprocesses its own.
     *
     * For the other hemisphere: pass the result as
     * CAT_SurfEstimateOptions::barrier_ref_contra, so that both hemispheres
     * are gated by the mean of the two references.  The input is not changed.
     *
     * \param label     (in) hemisphere label map (CSF 1, GM 2, WM 3), x fastest
     * \param dims      (in) its dimensions
     * \param voxelsize (in) its voxel size in mm
     * \param opts      (in) options of the chain (vessel correction, PBT)
     * \return the reference in mm, or a negative value on error
     */
    double CAT_SurfEstimateBarrierReference(const float *label, int dims[3],
                                            double voxelsize[3],
                                            const CAT_SurfEstimateOptions *opts);

    /**
     * \brief Cortical surfaces and thickness of one hemisphere.
     *
     * The steps and their settings are T1Prep's:
     *
     *  1. blood-vessel correction of a copy of the label map, the reference of
     *     the sulcal barrier (shared with the other hemisphere if
     *     barrier_ref_contra is set), and PBT with the barrier;
     *  2. marching cubes on the PPM (isovalue 0.5, the gyri mask from the
     *     label map, the sulcal correction at strength 1) and a reduction to
     *     a quarter of the triangles, or the initial surface;
     *  3. deformation of the central surface towards the PPM's isovalue, and
     *     the repair of self-intersections with the mesh it started from as
     *     the way back;
     *  4. the PBT thickness sampled along the normal (-0.4 to 0.4 mm, weighted
     *     average);
     *  5. with pial_white: pial and white surfaces (ADE start for the white
     *     surface, profile search for the pial one), the central surface
     *     replaced by their average and repaired again;
     *  6. with correct_folding: the folding correction of the thickness;
     *  7. vertex area, and the measures of CAT_SurfaceQA.h on the central
     *     surface and the final thickness;
     *  8. with sphere: the spherical map (stop_at 6, metric relaxation, fold
     *     removal) and, with templates, its registration by Spherical Demons.
     *
     * If the inflation gives no spherical map, the chain still succeeds:
     * res->sphere_failed is set and the sphere and the registration are left
     * out, as T1Prep does.
     *
     * If a step fails, or opts->step asks to stop, the result keeps what was
     * complete before it.
     *
     * \param label        (in)  hemisphere label map (CSF 1, GM 2, WM 3), x
     *                           fastest; not changed
     * \param nii          (in)  its header (dimensions, voxel size, world
     *                           matrix)
     * \param tpl_central  (in)  central surface of the registration template,
     *                           or NULL for no registration
     * \param tpl_sphere   (in)  its sphere, or NULL
     * \param opts         (in)  options; NULL for the defaults
     * \param res          (out) the result; release with
     *                           CAT_SurfEstimateResultFree(), also after a
     *                           failure
     * \return 0 on success, 1 for invalid input, 2 when out of memory, 3 when
     *         a step failed (with a message on stderr), 4 when opts->step
     *         stopped the chain
     */
    int CAT_SurfEstimate(float *label, nifti_image *nii,
                         polygons_struct *tpl_central,
                         polygons_struct *tpl_sphere,
                         const CAT_SurfEstimateOptions *opts,
                         CAT_SurfEstimateResult *res);

    /**
     * \brief Resample a template atlas onto the subject through the
     *        registered sphere (label interpolation, as CAT_SurfResample
     *        -label does).
     *
     * \param tpl_central (in)  central surface of the template
     * \param tpl_sphere  (in)  its sphere; the atlas has one label per vertex
     * \param sphere_reg  (in)  sphere of the subject registered to the template
     * \param annot_in    (in)  labels of the atlas, tpl_sphere->n_points of them
     * \param annot_out   (out) labels on the subject, sphere_reg->n_points of
     *                          them
     * \return 0 on success, non-zero on error
     */
    int CAT_SurfEstimateResampleAnnot(polygons_struct *tpl_central,
                                      polygons_struct *tpl_sphere,
                                      polygons_struct *sphere_reg,
                                      const int *annot_in, int *annot_out);

    /**
     * \brief Write the summary of CAT_SurfEstimate() as JSON: vertices, Euler
     *        characteristic, area, barrier reference, glued sulci, shape of
     *        the thickness distribution and the spherical map.
     *
     * A measure that was not made is null.
     *
     * \param file  (in) output file
     * \param res   (in) result of CAT_SurfEstimate()
     * \param label (in) optional (NULL) name of the label map
     * \return 0 on success, 1 if the file cannot be written
     */
    int CAT_SurfEstimateWriteJson(const char *file,
                                  const CAT_SurfEstimateResult *res,
                                  const char *label);

    /**
     * \brief Release what CAT_SurfEstimate() allocated and reset the result.
     *
     * \param res (in/out) result
     */
    void CAT_SurfEstimateResultFree(CAT_SurfEstimateResult *res);

#ifdef __cplusplus
}
#endif

#endif /* _CAT_SURFACE_CHAIN_H_ */
