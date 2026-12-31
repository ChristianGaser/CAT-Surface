/*
 * Unit tests for CAT_Regions.c: volumes in the regions of an atlas.
 *
 * The atlas has 4 x 4 x 4 voxels of 2 mm: label 7 in the lower half, 300 in the upper
 * one, and a single voxel of label 2.  The image is a grid of 8 x 8 x 8 voxels of 1 mm on
 * the same place.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "minunit.h"
#include "CAT_NiftiLib.h"
#include "CAT_Regions.h"
#include "CAT_SegmentIO.h"

#define AN 4
#define GN 8
#define GV (GN * GN * GN)

static const char atlas_file[] = "test_regions_atlas.nii", table[] = "test_regions_atlas.csv";
static const char json_file[] = "test_regions.json";
static const double tmat[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
static unsigned char prob[3 * GV];
static float iy[3 * GV];

/** \brief Write the atlas; every voxel of the grid at its place in it. */
static int
setup(void)
{
    const int dim[8] = {3, AN, AN, AN, 1, 1, 1, 1};
    int d[3] = {AN, AN, AN}, i, ok;
    double vox[3] = {2.0, 2.0, 2.0};
    float a[AN * AN * AN];
    nifti_image *nii = nifti_make_new_nim(dim, DT_FLOAT32, 0);

    for (i = 0; i < AN * AN * AN; i++)
        a[i] = (i == 0) ? 2.0f : (i < AN * AN * AN / 2) ? 7.0f : 300.0f;
    memset(&nii->sto_xyz, 0, sizeof(nii->sto_xyz));
    for (i = 0; i < 3; i++)
    {
        nii->sto_xyz.m[i][i] = 2.0f;
        nii->sto_xyz.m[i][3] = 0.5f; /* voxel 0 of the atlas holds the first two of 1 mm */
    }
    nii->sto_xyz.m[3][3] = 1.0f;
    nii->sto_ijk = nifti_mat44_inverse(nii->sto_xyz);
    nii->sform_code = 1;
    nii->dx = nii->dy = nii->dz = nii->pixdim[1] = nii->pixdim[2] = nii->pixdim[3] = 2.0f;
    ok = write_nifti_float(atlas_file, a, DT_FLOAT32, 1.0, d, vox, nii);
    nifti_image_free(nii);
    for (i = 0; i < GV; i++)
    {
        iy[i] = (float)(i % GN);
        iy[GV + i] = (float)(i / GN % GN);
        iy[2 * GV + i] = (float)(i / GN / GN);
        prob[i] = 255;                         /* grey matter everywhere, */
        prob[GV + i] = (i < GV / 2) ? 51 : 0;  /* a fifth of white in the lower half */
        prob[2 * GV + i] = 0;
    }
    iy[GV - 1] = NAN; /* a voxel without a place in the template */
    return ok;
}

/** \brief Write the table beside the atlas. */
static void
write_table(const char *text)
{
    FILE *fp = fopen(table, "w");

    if (fp)
    {
        fputs(text, fp);
        fclose(fp);
    }
}

/** \brief The volumes, the names and their order. */
static void
test_volumes(void)
{
    CAT_Region *r = NULL;
    int n;

    write_table("\xEF\xBB\xBFROIid;\"ROIabbr\";ROIname;ROIcolor\r\n"
                "300;u;\"Upper; half\";1 2 3\r\n9;x;Not there;0\r\n"
                "7;l;Lower half\r\n300;u;Twice;0");
    n = CAT_RegionVolumes(atlas_file, prob, iy, GV, tmat, 0.001, &r);
    MU_ASSERT("not every label of the atlas once", n == 3);
    if (n != 3)
        return;
    MU_ASSERT("not in the order of the table, those without a name last",
              r[0].id == 300 && r[1].id == 7 && r[2].id == 2);
    MU_ASSERT("wrong names", !strcmp(r[0].name, "Upper; half") &&
                                 !strcmp(r[1].name, "Lower half") &&
                                 !strcmp(r[2].name, "Region_2"));
    MU_ASSERT("a voxel without a place counts", fabs(r[0].all - 0.255) < 1e-9);
    MU_ASSERT("wrong volume of a region", fabs(r[1].all - 0.248) < 1e-9 &&
                                              fabs(r[2].all - 0.008) < 1e-9);
    MU_ASSERT("wrong tissue volumes", fabs(r[1].gm - 0.248) < 1e-9 &&
                                          fabs(r[1].wm - 0.2 * 0.248) < 1e-9 &&
                                          r[1].csf == 0.0 && r[0].wm == 0.0);
    free(r);
}

/** \brief Without a table, or with one that is none, the regions get names. */
static void
test_without_names(void)
{
    CAT_Region *r = NULL;

    write_table("some other table\n7;Lower\n");
    MU_ASSERT("a table without the columns", CAT_RegionVolumes(atlas_file, prob, iy, GV, tmat, 1.0,
                                                               &r) == 3 &&
                                                 !strcmp(r[0].name, "Region_2") &&
                                                 !strcmp(r[1].name, "Region_7"));
    free(r);
    remove(table);
    MU_ASSERT("no table", CAT_RegionVolumes(atlas_file, prob, iy, GV, tmat, 1.0, &r) == 3 &&
                              !strcmp(r[2].name, "Region_300"));
    free(r);
}

/** \brief A list of files: commas may stand in paths, and what is no NIfTI file is found
 *         before the work. */
static void
test_file_list(void)
{
    static const char name[] = "test_regions,a,b.nii";
    const char *names[3];
    char list[256], text[2048];
    FILE *in = fopen(atlas_file, "rb"), *out = fopen(name, "wb");
    size_t len;

    MU_ASSERT("no files for the list", in && out);
    while (in && out && (len = fread(text, 1, sizeof(text), in)) > 0)
        fwrite(text, 1, len, out);
    if (in)
        fclose(in);
    if (out)
        fclose(out);
    sprintf(list, "%s,%s,%s", atlas_file, name, atlas_file);
    MU_ASSERT("a comma in a name", CAT_SegmentIOSplitFiles(list, names, 3) == 3 &&
                                       !strcmp(names[0], atlas_file) && !strcmp(names[1], name) &&
                                       !strcmp(names[2], atlas_file));
    sprintf(list, "%s,%s", atlas_file, atlas_file);
    MU_ASSERT("more files than fit", CAT_SegmentIOSplitFiles(list, names, 1) == -1);
    sprintf(list, "%s,none.nii", atlas_file);
    MU_ASSERT("a file that is not there", CAT_SegmentIOSplitFiles(list, names, 3) == -1);
    write_table("no image");
    sprintf(list, "%s", table);
    MU_ASSERT("a file that is no image", CAT_SegmentIOSplitFiles(list, names, 3) == -1);
    list[0] = '\0';
    MU_ASSERT("an empty list", CAT_SegmentIOSplitFiles(list, names, 3) == 0);
    remove(name);
}

/** \brief The JSON file; none is left behind when an atlas is missing. */
static void
test_json(void)
{
    const char *const files[2] = {atlas_file, atlas_file};
    const char *const missing[2] = {atlas_file, "no_such_atlas.nii"};
    char text[4096] = "";
    FILE *fp;
    size_t len;

    write_table("ROIid;ROIname\n300;Upper\\half\n");
    MU_ASSERT("two atlases",
              !CAT_RegionsWriteJson(json_file, files, 2, prob, iy, GV, tmat, 0.001));
    MU_ASSERT("a folder that is not there",
              CAT_RegionsWriteJson("none/x.json", files, 2, prob, iy, GV, tmat, 0.001));
    fp = fopen(json_file, "r");
    len = fp ? fread(text, 1, sizeof(text) - 1, fp) : 0;
    text[len] = '\0';
    if (fp)
        fclose(fp);
    MU_ASSERT("the first region",
              strstr(text, "{\n  \"test_regions_atlas\": [\n    {\"ROIid\": 300, \"ROIname\": "
                           "\"Upper\\\\half\", \"gmv_cm3\": 0.25500, \"wmv_cm3\": 0.00000, "
                           "\"csfv_cm3\": 0.00000, \"region_cm3\": 0.25500},") == text);
    remove(json_file);
    MU_ASSERT("a missing atlas",
              CAT_RegionsWriteJson(json_file, missing, 2, prob, iy, GV, tmat, 1.0));
    fp = fopen(json_file, "r");
    MU_ASSERT("a file without all atlases", fp == NULL);
    if (fp)
        fclose(fp);
}

int main(void)
{
    if (!setup())
        return 99;
    MU_RUN_TEST(test_volumes);
    MU_RUN_TEST(test_without_names);
    MU_RUN_TEST(test_json);
    MU_RUN_TEST(test_file_list);
    remove(atlas_file);
    remove(table);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
