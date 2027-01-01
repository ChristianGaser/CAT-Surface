AM_CPPFLAGS = -I$(top_srcdir)/Include \
    -I$(top_srcdir)/3rdparty/bicpl-surface/Include \
    -I$(top_srcdir)/3rdparty/bicpl-surface/Include/bicpl \
    -I$(top_srcdir)/3rdparty/volume_io/Include \
    -I$(top_srcdir)/3rdparty/gifticlib \
    -I$(top_srcdir)/3rdparty/expat/lib \
    -I$(top_srcdir)/3rdparty/nii2mesh \
    -I$(top_srcdir)/3rdparty/nifti \
    -I$(top_srcdir)/3rdparty/spm_shoot

# Included by the tests rather than compiled on their own.
EXTRA_DIST = minunit.h math_subset.c useg_phantom.h segment_call.h

# Checks every tool in ../Progs against the command-line conventions of
# CAT_ArgvCheck.h; Progs is built before tests (SUBDIRS in ../Makefile.am).
dist_check_SCRIPTS = test_cli_conventions.sh test_download_templates.sh test_preprocess.sh test_segment_files.sh
AM_TESTS_ENVIRONMENT = PROGS_DIR='$(abs_top_builddir)/Progs'; export PROGS_DIR; \
    SCRIPTS_DIR='$(abs_top_srcdir)/scripts'; export SCRIPTS_DIR;

check_PROGRAMS = test_math test_glmformula test_sheetness test_calc test_surfinfo test_pialprofile test_deform test_folding test_intersect test_annot test_morph test_resample test_nifti test_volaverage test_bspline test_volumereg test_volrealign test_bbreg test_sulc test_separate test_sphere_relax test_sphere_untangle test_sphere_flow test_demons test_readers test_hull test_spm_shoot test_cat12_utils test_volshoot test_unifiedseg test_ornlm test_las test_dura test_noncorticalgm test_vessels test_lesions test_imageqa test_regions test_partition test_segmentgrid test_brainnet test_labelbias test_segment test_amap test_pbt test_surfaceqa test_surfestimate test_tools
TESTS = test_math test_glmformula test_sheetness test_calc test_surfinfo test_pialprofile test_deform test_folding test_intersect test_annot test_morph test_resample test_nifti test_volaverage test_bspline test_volumereg test_volrealign test_bbreg test_sulc test_separate test_sphere_relax test_sphere_untangle test_sphere_flow test_demons test_readers test_hull test_spm_shoot test_cat12_utils test_volshoot test_unifiedseg test_ornlm test_las test_dura test_noncorticalgm test_vessels test_lesions test_imageqa test_regions test_partition test_segmentgrid test_brainnet test_labelbias test_segment test_amap test_pbt test_surfaceqa test_surfestimate test_tools test_cli_conventions.sh test_download_templates.sh test_preprocess.sh test_segment_files.sh

test_math_SOURCES = test_math.c

test_math_LDADD = -lm

test_glmformula_SOURCES = test_glmformula.c

test_glmformula_LDADD = -lm

test_sheetness_SOURCES = test_sheetness.c

test_sheetness_LDADD = $(top_builddir)/libCAT.la -lm

test_calc_SOURCES = test_calc.c

test_calc_LDADD = $(top_builddir)/libCAT.la -lm

test_surfinfo_SOURCES = test_surfinfo.c

test_surfinfo_LDADD = $(top_builddir)/libCAT.la -lm

test_pialprofile_SOURCES = test_pialprofile.c test_phantoms.h

test_pialprofile_LDADD = $(top_builddir)/libCAT.la -lm

test_deform_SOURCES = test_deform.c test_phantoms.h

test_deform_LDADD = $(top_builddir)/libCAT.la -lm

test_folding_SOURCES = test_folding.c

test_folding_LDADD = $(top_builddir)/libCAT.la -lm

test_bbreg_SOURCES = test_bbreg.c

test_bbreg_LDADD = $(top_builddir)/libCAT.la -lm

test_sulc_SOURCES = test_sulc.c

test_sulc_LDADD = $(top_builddir)/libCAT.la -lm

test_separate_SOURCES = test_separate.c

test_separate_LDADD = $(top_builddir)/libCAT.la -lm

test_sphere_relax_SOURCES = test_sphere_relax.c

test_sphere_relax_LDADD = $(top_builddir)/libCAT.la -lm

test_sphere_untangle_SOURCES = test_sphere_untangle.c

test_sphere_untangle_LDADD = $(top_builddir)/libCAT.la -lm

test_sphere_flow_SOURCES = test_sphere_flow.c

test_sphere_flow_LDADD = $(top_builddir)/libCAT.la -lm

test_demons_SOURCES = test_demons.c

test_demons_LDADD = $(top_builddir)/libCAT.la -lm

test_intersect_SOURCES = test_intersect.c

test_intersect_LDADD = $(top_builddir)/libCAT.la -lm

test_annot_SOURCES = test_annot.c

test_annot_LDADD = $(top_builddir)/libCAT.la -lm

test_readers_SOURCES = test_readers.c

test_readers_LDADD = $(top_builddir)/libCAT.la -lm

test_hull_SOURCES = test_hull.c

test_hull_LDADD = $(top_builddir)/libCAT.la -lm

test_morph_SOURCES = test_morph.c

test_morph_LDADD = $(top_builddir)/libCAT.la -lm

test_resample_SOURCES = test_resample.c

test_resample_LDADD = $(top_builddir)/libCAT.la -lm

test_nifti_SOURCES = test_nifti.c

test_nifti_LDADD = $(top_builddir)/libCAT.la -lm

test_volaverage_SOURCES = test_volaverage.c

test_volaverage_LDADD = $(top_builddir)/libCAT.la -lm

test_bspline_SOURCES = test_bspline.c

test_bspline_LDADD = $(top_builddir)/libCAT.la -lm

test_volumereg_SOURCES = test_volumereg.c

test_volumereg_LDADD = $(top_builddir)/libCAT.la -lm

test_volrealign_SOURCES = test_volrealign.c

test_volrealign_LDADD = $(top_builddir)/libCAT.la -lm

test_spm_shoot_SOURCES = test_spm_shoot.c

test_spm_shoot_LDADD = $(top_builddir)/libCAT.la -lm

test_cat12_utils_SOURCES = test_cat12_utils.c

test_cat12_utils_LDADD = $(top_builddir)/libCAT.la -lm

test_volshoot_SOURCES = test_volshoot.c

test_volshoot_LDADD = $(top_builddir)/libCAT.la -lm

test_unifiedseg_SOURCES = test_unifiedseg.c

test_unifiedseg_LDADD = $(top_builddir)/libCAT.la -lm

test_ornlm_SOURCES = test_ornlm.c

test_ornlm_LDADD = $(top_builddir)/libCAT.la -lm

test_dura_SOURCES = test_dura.c

test_dura_LDADD = $(top_builddir)/libCAT.la -lm

test_noncorticalgm_SOURCES = test_noncorticalgm.c

test_noncorticalgm_LDADD = $(top_builddir)/libCAT.la -lm

test_vessels_SOURCES = test_vessels.c

test_vessels_LDADD = $(top_builddir)/libCAT.la -lm

test_imageqa_SOURCES = test_imageqa.c

test_imageqa_LDADD = $(top_builddir)/libCAT.la -lm

test_regions_SOURCES = test_regions.c

test_regions_LDADD = $(top_builddir)/libCAT.la -lm

test_lesions_SOURCES = test_lesions.c

test_lesions_LDADD = $(top_builddir)/libCAT.la -lm

test_las_SOURCES = test_las.c

test_las_LDADD = $(top_builddir)/libCAT.la -lm

test_amap_SOURCES = test_amap.c

test_amap_LDADD = $(top_builddir)/libCAT.la -lm

test_partition_SOURCES = test_partition.c

test_partition_LDADD = $(top_builddir)/libCAT.la -lm

test_segmentgrid_SOURCES = test_segmentgrid.c

test_segmentgrid_LDADD = $(top_builddir)/libCAT.la -lm

test_brainnet_SOURCES = test_brainnet.c

test_brainnet_LDADD = $(top_builddir)/libCAT.la -lm

test_labelbias_SOURCES = test_labelbias.c

test_labelbias_LDADD = $(top_builddir)/libCAT.la -lm

test_segment_SOURCES = test_segment.c

test_segment_LDADD = $(top_builddir)/libCAT.la -lm

test_pbt_SOURCES = test_pbt.c

test_pbt_LDADD = $(top_builddir)/libCAT.la -lm

test_surfaceqa_SOURCES = test_surfaceqa.c

test_surfaceqa_LDADD = $(top_builddir)/libCAT.la -lm

test_surfestimate_SOURCES = test_surfestimate.c test_phantoms.h

test_surfestimate_LDADD = $(top_builddir)/libCAT.la -lm

test_tools_SOURCES = test_tools.c

test_tools_LDADD = $(top_builddir)/libCAT.la -lm
