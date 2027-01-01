#include "minunit.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_NiftiLib.h"

/*
 * 4D files and the template header of the writers.
 *
 * read_nifti_double() returns the volumes of a 4D file one after the other and
 * reports nvox of ONE volume, which is what the tools index with.  It used to
 * allocate nt times what it needed (nvox already counts every dimension), and
 * a header taken from a 4D file made the writers store dim[4] = nt in a file
 * with a single volume -- FSL reads that as nt volumes.
 */

#define NX 3
#define NY 2
#define NZ 2
#define NVOX (NX * NY * NZ)
#define NT 5

/** \brief Write an NT-volume float32 file; voxel i of volume t holds 100 t + i. */
static void
write_4d(const char *file)
{
    int dims[8] = {4, NX, NY, NZ, NT, 1, 1, 1};
    nifti_image *nim = nifti_make_new_nim(dims, DT_FLOAT32, 1);
    int t, i;

    for (t = 0; t < NT; t++)
        for (i = 0; i < NVOX; i++)
            ((float *)nim->data)[t * NVOX + i] = (float)(100 * t + i);

    nifti_set_filenames(nim, file, 0, 1);
    nifti_image_write(nim);
    nifti_image_free(nim);
}

/** \brief Read the dim[] array of the 348-byte header and the file size. */
static int
read_raw_header(const char *file, short dim[8], long *size)
{
    FILE *fp = fopen(file, "rb");

    if (!fp)
        return 0;
    fseek(fp, 40, SEEK_SET);
    if (fread(dim, sizeof(short), 8, fp) != 8)
    {
        fclose(fp);
        return 0;
    }
    fseek(fp, 0, SEEK_END);
    *size = ftell(fp);
    fclose(fp);
    return 1;
}

/** \brief A 4D file comes back as NT volumes of nvox voxels each. */
static void
test_4d_read_layout(void)
{
    const char *file = "test_nifti_4d.nii";
    double *img = NULL;
    nifti_image *nii;
    int t, i, ok = 1;

    write_4d(file);
    nii = read_nifti_double(file, &img, 0);

    MU_ASSERT("the 4D file is read", nii != NULL && img != NULL);
    if (nii && img)
    {
        MU_ASSERT("nt is the number of volumes", nii->nt == NT);
        MU_ASSERT("nvox is that of one volume", nii->nvox == NVOX);
        MU_ASSERT("the raw data are released with read_data = 0", nii->data == NULL);
        for (t = 0; t < NT; t++)
            for (i = 0; i < NVOX; i++)
                if (img[t * NVOX + i] != (double)(100 * t + i))
                    ok = 0;
        MU_ASSERT("volume t starts at t * nvox", ok);

        /* data is NULL, so freeing the header must not free it a second time */
        nifti_image_free(nii);
    }
    free(img);
    remove(file);
}

/** \brief read_nifti_float() returns the same layout as read_nifti_double(). */
static void
test_4d_read_float_layout(void)
{
    const char *file = "test_nifti_4d_float.nii";
    float *img = NULL;
    nifti_image *nii;
    int t, i, ok = 1;

    write_4d(file);
    nii = read_nifti_float(file, &img, 0);

    MU_ASSERT("float: the 4D file is read", nii != NULL && img != NULL);
    if (nii && img)
    {
        MU_ASSERT("float: nt is the number of volumes", nii->nt == NT);
        MU_ASSERT("float: nvox is that of one volume", nii->nvox == NVOX);
        MU_ASSERT("float: the raw data are released with read_data = 0",
                  nii->data == NULL);
        for (t = 0; t < NT; t++)
            for (i = 0; i < NVOX; i++)
                if (img[t * NVOX + i] != (float)(100 * t + i))
                    ok = 0;
        MU_ASSERT("float: volume t starts at t * nvox", ok);
        nifti_image_free(nii);
    }
    free(img);

    /* read_data keeps the raw data, which the header then owns */
    nii = read_nifti_float(file, &img, 1);
    MU_ASSERT("float: read_data = 1 keeps the raw data",
              nii != NULL && nii->data != NULL);
    if (nii)
        nifti_image_free(nii);
    free(img);
    remove(file);
}

/** \brief Both writers store one 3D volume although the template is 4D. */
static void
test_writers_drop_the_time_dimension(void)
{
    const char *src = "test_nifti_src.nii";
    const char *dbl = "test_nifti_dbl.nii";
    const char *flt = "test_nifti_flt.nii";
    int dims[3] = {NX, NY, NZ};
    double vox[3] = {2.0, 2.0, 2.0};
    float fimg[NVOX];
    double *img = NULL;
    nifti_image *nii;
    short dim[8];
    long size;
    int i;

    write_4d(src);
    nii = read_nifti_double(src, &img, 0);
    MU_ASSERT("the 4D template is read", nii != NULL && img != NULL);
    if (!nii || !img)
        return;
    for (i = 0; i < NVOX; i++)
        fimg[i] = (float)img[i];

    MU_ASSERT("write_nifti_double succeeds",
              write_nifti_double(dbl, img, DT_FLOAT32, 1.0, dims, vox, nii));
    MU_ASSERT("double: the header describes a 3D image",
              read_raw_header(dbl, dim, &size) && dim[0] == 3);
    MU_ASSERT("double: dim[4] is 1", dim[4] == 1 && dim[5] == 1);
    MU_ASSERT("double: the file holds one volume",
              size == 352 + (long)sizeof(float) * NVOX);

    /* the template is reusable and freeable after a write */
    MU_ASSERT("write_nifti_float succeeds",
              write_nifti_float(flt, fimg, DT_FLOAT32, 1.0, dims, vox, nii));
    MU_ASSERT("float: the header describes a 3D image",
              read_raw_header(flt, dim, &size) && dim[0] == 3);
    MU_ASSERT("float: dim[4] is 1", dim[4] == 1 && dim[5] == 1);
    MU_ASSERT("float: the file holds one volume",
              size == 352 + (long)sizeof(float) * NVOX);

    /* nifti_image_write() only prints when it cannot open its output */
    MU_ASSERT("write_nifti_float reports an output that cannot be opened",
              !write_nifti_float("no_such_directory/out.nii", fimg, DT_FLOAT32, 1.0, dims, vox,
                                 nii));
    MU_ASSERT("write_nifti_double too",
              !write_nifti_double("no_such_directory/out.nii", img, DT_FLOAT32, 1.0, dims, vox,
                                  nii));
    MU_ASSERT("write_nifti_float_4d too",
              !write_nifti_float_4d("no_such_directory/out.nii", fimg, DT_FLOAT32, 1.0, dims, 1,
                                    vox, NULL));
    MU_ASSERT("... and the header is still usable for a write that can",
              write_nifti_float(flt, fimg, DT_FLOAT32, 1.0, dims, vox, nii) &&
                  read_raw_header(flt, dim, &size) && size == 352 + (long)sizeof(float) * NVOX);

    /* the test for it changes no file and leaves none behind */
    {
        nifti_image pair;
        char fname[] = "test_nifti_pair.hdr", iname[] = "no_such_directory/pair.img";
        char fresh[] = "test_nifti_fresh.nii", kept[64];
        FILE *fp;

        memset(&pair, 0, sizeof(pair));
        pair.fname = fname;
        pair.iname = iname;
        MU_ASSERT("a pair whose image file cannot be opened is not writable",
                  !check_nifti_writable(&pair));
        fp = fopen(fname, "rb");
        MU_ASSERT("... and no empty header file is left", fp == NULL);
        if (fp)
            fclose(fp);
        remove(fname);

        pair.fname = pair.iname = fresh;
        MU_ASSERT("a new file is writable", check_nifti_writable(&pair));
        fp = fopen(fresh, "rb");
        MU_ASSERT("... and the test does not leave it behind", fp == NULL);
        if (fp)
            fclose(fp);
        remove(fresh);

        strcpy(kept, flt);
        pair.fname = pair.iname = kept;
        MU_ASSERT("a file that exists is writable", check_nifti_writable(&pair));
        MU_ASSERT("... and is neither removed nor changed",
                  read_raw_header(flt, dim, &size) && size == 352 + (long)sizeof(float) * NVOX);
        MU_ASSERT("no header is not writable", !check_nifti_writable(NULL));
    }

    nifti_image_free(nii);
    free(img);
    remove(src);
    remove(dbl);
    remove(flt);
}

/** \brief write_nifti_float_4d() stores every volume and reads back unchanged. */
static void
test_4d_writer_round_trip(void)
{
    const char *src = "test_nifti_4d_src.nii";
    const char *out = "test_nifti_4d_out.nii";
    const char *out_int = "test_nifti_4d_int16.nii";
    const char *out_new = "test_nifti_4d_new.nii";
    int dims[3] = {NX, NY, NZ};
    double vox[3] = {2.0, 2.0, 2.0};
    float *img = NULL, *back = NULL;
    nifti_image *nii, *nii2;
    short dim[8];
    long size;
    int t, i, ok = 1, intact = 1, close = 1;

    write_4d(src);
    nii = read_nifti_float(src, &img, 0);
    MU_ASSERT("4D writer: the template is read", nii != NULL && img != NULL);
    if (!nii || !img)
        return;
    nii->dt = 2.5f; /* the repetition time has to survive */

    MU_ASSERT("write_nifti_float_4d succeeds",
              write_nifti_float_4d(out, img, DT_FLOAT32, 0.0, dims, NT, vox, nii));
    MU_ASSERT("4D writer: the header describes NT volumes",
              read_raw_header(out, dim, &size) && dim[0] == 4 && dim[4] == NT);
    MU_ASSERT("4D writer: the file holds every volume",
              size == 352 + (long)sizeof(float) * NVOX * NT);
    for (t = 0; t < NT; t++)
        for (i = 0; i < NVOX; i++)
            if (img[t * NVOX + i] != (float)(100 * t + i))
                intact = 0;
    MU_ASSERT("4D writer: the caller's buffer is left as it was", intact);

    nii2 = read_nifti_float(out, &back, 0);
    MU_ASSERT("4D writer: the output is read", nii2 != NULL && back != NULL);
    if (nii2 && back)
    {
        MU_ASSERT("4D writer: nt survives", nii2->nt == NT);
        MU_ASSERT("4D writer: the time step survives", fabs(nii2->dt - 2.5) < 1e-6);
        for (i = 0; i < NVOX * NT; i++)
            if (back[i] != img[i])
                ok = 0;
        MU_ASSERT("4D writer: float32 values survive exactly", ok);
        nifti_image_free(nii2);
    }
    free(back);

    /* integer output is scaled over all volumes together */
    MU_ASSERT("write_nifti_float_4d int16 succeeds",
              write_nifti_float_4d(out_int, img, DT_INT16, 0.0, dims, NT, vox, nii));
    nii2 = read_nifti_float(out_int, &back, 0);
    MU_ASSERT("4D writer: the int16 output is read", nii2 != NULL && back != NULL);
    if (nii2 && back)
    {
        for (i = 0; i < NVOX * NT; i++)
            if (fabs(back[i] - img[i]) > 0.5 * nii2->scl_slope + 1e-6)
                close = 0;
        MU_ASSERT("4D writer: int16 values within half a step", close);
        nifti_image_free(nii2);
    }
    free(back);

    /* without a template the series gets a time step of 1 */
    MU_ASSERT("write_nifti_float_4d without template succeeds",
              write_nifti_float_4d(out_new, img, DT_FLOAT32, 0.0, dims, NT, vox, NULL));
    nii2 = read_nifti_float(out_new, &back, 0);
    MU_ASSERT("4D writer: a new series has nt volumes and dt 1",
              nii2 != NULL && nii2->nt == NT && fabs(nii2->dt - 1.0) < 1e-6);
    if (nii2)
        nifti_image_free(nii2);
    free(back);

    MU_ASSERT("write_nifti_float_4d rejects nt = 0",
              !write_nifti_float_4d(out_new, img, DT_FLOAT32, 0.0, dims, 0, vox, NULL));

    nifti_image_free(nii);
    free(img);
    remove(src);
    remove(out);
    remove(out_int);
    remove(out_new);
}

/**
 * \brief Write a 3D float file with a qform, and an sform if requested.
 *
 * The qform turns 180 degrees about z with voxel sizes 2, 3 and 4 mm, so its
 * matrix is diag(-2, -3, 4) with offset (10, -20, 30); the sform is diag(2, 3,
 * 4) with offset (1, 2, 3).
 */
static void
write_xform(const char *file, int with_sform)
{
    int dims[8] = {3, NX, NY, NZ, 1, 1, 1, 1};
    nifti_image *nim = nifti_make_new_nim(dims, DT_FLOAT32, 1);
    int i, j;

    nim->dx = nim->pixdim[1] = 2.0f;
    nim->dy = nim->pixdim[2] = 3.0f;
    nim->dz = nim->pixdim[3] = 4.0f;
    nim->qform_code = NIFTI_XFORM_SCANNER_ANAT;
    nim->quatern_b = 0.0f;
    nim->quatern_c = 0.0f;
    nim->quatern_d = 1.0f;
    nim->qoffset_x = 10.0f;
    nim->qoffset_y = -20.0f;
    nim->qoffset_z = 30.0f;
    nim->qfac = 1.0f;
    nim->sform_code = NIFTI_XFORM_UNKNOWN;
    if (with_sform)
    {
        nim->sform_code = NIFTI_XFORM_ALIGNED_ANAT;
        for (i = 0; i < 4; i++)
            for (j = 0; j < 4; j++)
                nim->sto_xyz.m[i][j] = 0.0f;
        nim->sto_xyz.m[0][0] = 2.0f;
        nim->sto_xyz.m[1][1] = 3.0f;
        nim->sto_xyz.m[2][2] = 4.0f;
        nim->sto_xyz.m[0][3] = 1.0f;
        nim->sto_xyz.m[1][3] = 2.0f;
        nim->sto_xyz.m[2][3] = 3.0f;
        nim->sto_xyz.m[3][3] = 1.0f;
    }
    nifti_set_filenames(nim, file, 0, 1);
    nifti_image_write(nim);
    nifti_image_free(nim);
}

/** \brief Without an sform, sto_xyz is the qform; with one, it is the sform. */
static void
test_world_matrix(void)
{
    const char *qonly = "test_nifti_qform.nii";
    const char *both = "test_nifti_sform.nii";
    const char *back = "test_nifti_qform_back.nii";
    int dims[3] = {NX, NY, NZ};
    double vox[3] = {2.0, 3.0, 4.0};
    float *img = NULL;
    nifti_image *nii, *nii2;
    mat44 m;

    write_xform(qonly, 0);
    nii = read_nifti_float(qonly, &img, 0);
    MU_ASSERT("qform only: the file is read", nii != NULL);
    if (nii)
    {
        m = nii->sto_xyz;
        MU_ASSERT("qform only: sto_xyz is the qform",
                  m.m[0][0] == -2.0f && m.m[1][1] == -3.0f && m.m[2][2] == 4.0f &&
                  m.m[0][3] == 10.0f && m.m[1][3] == -20.0f && m.m[2][3] == 30.0f);
        MU_ASSERT("qform only: sto_ijk is its inverse",
                  fabs(nii->sto_ijk.m[0][0] + 0.5) < 1e-6 &&
                  fabs(nii->sto_ijk.m[0][3] - 5.0) < 1e-5);
        MU_ASSERT("qform only: sform_code stays 0", nii->sform_code == 0);

        /* written back, the header still has no sform */
        MU_ASSERT("qform only: written back",
                  write_nifti_float(back, img, DT_FLOAT32, 0.0, dims, vox, nii));
        nii2 = nifti_image_read(back, 0);
        MU_ASSERT("qform only: no sform is invented on writing",
                  nii2 != NULL && nii2->sform_code == 0 && nii2->qform_code > 0);
        if (nii2)
            nifti_image_free(nii2);
        nifti_image_free(nii);
    }
    free(img);

    write_xform(both, 1);
    nii = read_nifti_float(both, &img, 0);
    MU_ASSERT("sform and qform: the file is read", nii != NULL);
    if (nii)
    {
        m = nii->sto_xyz;
        MU_ASSERT("sform and qform: sto_xyz is the sform",
                  m.m[0][0] == 2.0f && m.m[1][1] == 3.0f && m.m[2][2] == 4.0f &&
                  m.m[0][3] == 1.0f && m.m[1][3] == 2.0f && m.m[2][3] == 3.0f);
        nifti_image_free(nii);
    }
    free(img);
    remove(qonly);
    remove(both);
    remove(back);
}

/** \brief A header with a diagonal sform of voxel sizes (sx, 3, 4) and an offset. */
static nifti_image *
make_diag_header(float sx)
{
    int dims[8] = {3, NX, NY, NZ, 1, 1, 1, 1};
    nifti_image *nim = nifti_make_new_nim(dims, DT_FLOAT32, 0);
    int i, j;

    for (i = 0; i < 4; i++)
        for (j = 0; j < 4; j++)
            nim->sto_xyz.m[i][j] = 0.0f;
    nim->sto_xyz.m[0][0] = sx;
    nim->sto_xyz.m[1][1] = 3.0f;
    nim->sto_xyz.m[2][2] = 4.0f;
    nim->sto_xyz.m[0][3] = 7.0f;
    nim->sto_xyz.m[1][3] = -5.0f;
    nim->sto_xyz.m[2][3] = 11.0f;
    nim->sto_xyz.m[3][3] = 1.0f;
    nim->sform_code = NIFTI_XFORM_SCANNER_ANAT;
    nim->dx = fabsf(sx);
    nim->dy = 3.0f;
    nim->dz = 4.0f;
    return nim;
}

/**
 * \brief FSL coordinates: radiological in both storage orders, and round trips.
 *
 * FSL's frame is voxel times voxel size, x reversed for neurological storage
 * (positive determinant). A world shift of +2 mm in x is therefore a shift of
 * -2 in FSL x whichever way the image is stored.
 */
static void
test_fsl_matrices(void)
{
    nifti_image *rad = make_diag_header(-2.0f), *neu = make_diag_header(2.0f);
    double F[16], shift[16], fsl[16], back[16], ras[16];
    const char *file = "test_nifti_fsl.mat";
    double read[16];
    FILE *fp;
    int i, ok = 1, n = 0;

    vox2fsl_matrix(rad, F);
    MU_ASSERT("radiological storage: FSL frame is voxel times size",
              F[0] == 2.0 && F[3] == 0.0 && F[5] == 3.0 && F[10] == 4.0);
    vox2fsl_matrix(neu, F);
    MU_ASSERT("neurological storage: FSL x is reversed",
              F[0] == -2.0 && F[3] == (NX - 1) * 2.0 && F[5] == 3.0);

    for (i = 0; i < 16; i++)
        shift[i] = (i % 5 == 0) ? 1.0 : 0.0;
    shift[3] = 2.0;
    ras_to_fsl_matrix(shift, rad, rad, fsl);
    MU_ASSERT("radiological: +2 mm world x is -2 FSL x",
              fabs(fsl[3] + 2.0) < 1e-9 && fabs(fsl[7]) < 1e-9 && fabs(fsl[0] - 1.0) < 1e-9);
    ras_to_fsl_matrix(shift, neu, neu, fsl);
    MU_ASSERT("neurological: +2 mm world x is -2 FSL x",
              fabs(fsl[3] + 2.0) < 1e-9 && fabs(fsl[7]) < 1e-9 && fabs(fsl[0] - 1.0) < 1e-9);

    /* a rotation between differently stored images survives the round trip */
    ras[0] = cos(0.1);  ras[1] = -sin(0.1); ras[2] = 0.0;  ras[3] = 1.5;
    ras[4] = sin(0.1);  ras[5] = cos(0.1);  ras[6] = 0.0;  ras[7] = -2.5;
    ras[8] = 0.0;       ras[9] = 0.0;       ras[10] = 1.0; ras[11] = 0.75;
    ras[12] = ras[13] = ras[14] = 0.0; ras[15] = 1.0;
    ras_to_fsl_matrix(ras, rad, neu, fsl);
    fsl_to_ras_matrix(fsl, rad, neu, back);
    for (i = 0; i < 16; i++)
        if (fabs(back[i] - ras[i]) > 1e-9)
            ok = 0;
    MU_ASSERT("RAS -> FSL -> RAS is the identity", ok);

    MU_ASSERT("write_fsl_matrix succeeds", write_fsl_matrix(file, fsl) == 0);
    fp = fopen(file, "r");
    if (fp)
    {
        while (n < 16 && fscanf(fp, "%lf", &read[n]) == 1)
            n++;
        fclose(fp);
    }
    ok = (n == 16);
    for (i = 0; ok && i < 16; i++)
        if (fabs(read[i] - fsl[i]) > 5e-7)
            ok = 0;
    MU_ASSERT("the FSL matrix file holds the 16 values to 6 decimals", ok);

    remove(file);
    nifti_image_free(rad);
    nifti_image_free(neu);
}

/** \brief Write a 3D float file whose voxels all hold value. */
static void
write_constant(const char *file, float value)
{
    int dims[8] = {3, NX, NY, NZ, 1, 1, 1, 1};
    nifti_image *nim = nifti_make_new_nim(dims, DT_FLOAT32, 1);
    int i;

    for (i = 0; i < NVOX; i++)
        ((float *)nim->data)[i] = value;
    nifti_set_filenames(nim, file, 0, 1);
    nifti_image_write(nim);
    nifti_image_free(nim);
}

/**
 * \brief x.nii.gz is read from x.nii.gz even when an x.nii lies next to it.
 *
 * nifti1_io looks for the image file by stripping the extension and trying
 * .nii first, so the readers used to return the header of x.nii.gz with the
 * voxels of x.nii -- e.g. a gunzipped copy that SPM had since modified.
 */
static void
test_reads_the_file_asked_for(void)
{
    char gz[] = "/tmp/test_nifti_pair.nii.gz";
    char nii[] = "/tmp/test_nifti_pair.nii";
    nifti_image *nim;
    double *img = NULL;
    float *fimg = NULL;

    write_constant(gz, 1.0f);
    write_constant(nii, 2.0f);

    nim = read_nifti_double(gz, &img, 0);
    MU_ASSERT("read_nifti_double reads the voxels of x.nii.gz, not x.nii",
              nim != NULL && img[0] == 1.0 && img[NVOX - 1] == 1.0);
    if (nim)
        nifti_image_free(nim);
    free(img);

    nim = read_nifti_float(gz, &fimg, 0);
    MU_ASSERT("read_nifti_float reads the voxels of x.nii.gz, not x.nii",
              nim != NULL && fimg[0] == 1.0f && fimg[NVOX - 1] == 1.0f);
    if (nim)
        nifti_image_free(nim);
    free(fimg);

    img = NULL;
    nim = read_nifti_double(nii, &img, 0);
    MU_ASSERT("and x.nii is still read from x.nii",
              nim != NULL && img[0] == 2.0);
    if (nim)
        nifti_image_free(nim);
    free(img);

    remove(gz);
    remove(nii);
}

/**
 * \brief The writers take output paths of more than 1024 characters.
 *
 * They built the file names in a 1024-byte stack buffer, which a longer path
 * overflowed.  "/." components make the path long without new directories.
 * Where PATH_MAX is 1024 (macOS) the file cannot be opened, and only the
 * absence of the overflow is tested, which needs a sanitizer to show.
 */
static void
test_writes_long_paths(void)
{
    const char *file = "/tmp/test_nifti_long_path.nii";
    char path[1300], *p;
    int dims[3] = {NX, NY, NZ};
    double vox[3] = {1.0, 1.0, 1.0};
    float fimg[NVOX], *back = NULL;
    double img[NVOX];
    nifti_image *nim;
    FILE *fp;
    int i;

    strcpy(path, "/tmp");
    p = path + strlen(path);
    for (i = 0; i < 600; i++)
    {
        *p++ = '/';
        *p++ = '.';
    }
    strcpy(p, file + 4);
    for (i = 0; i < NVOX; i++)
    {
        fimg[i] = (float)i;
        img[i] = (double)i;
    }
    remove(file);

    write_nifti_double(path, img, DT_FLOAT32, 1.0, dims, vox, NULL);
    write_nifti_float(path, fimg, DT_FLOAT32, 1.0, dims, vox, NULL);
    MU_ASSERT("the writers return for a path of more than 1024 characters",
              strlen(path) > 1024);

    fp = fopen(file, "rb");
    if (fp)
    {
        fclose(fp);
        nim = read_nifti_float(file, &back, 0);
        MU_ASSERT("and the file reads back where the system allows such paths",
                  nim != NULL && back[NVOX - 1] == (float)(NVOX - 1));
        if (nim)
            nifti_image_free(nim);
        free(back);
        remove(file);
    }
}

/* Keep the first part of a file: num / den of its bytes. */
static int
cut_file(const char *name, long num, long den)
{
    FILE *fp = fopen(name, "rb");
    unsigned char *buf;
    long len, keep;

    if (!fp)
        return 0;
    fseek(fp, 0L, SEEK_END);
    len = ftell(fp);
    fseek(fp, 0L, SEEK_SET);
    keep = len / den * num;
    buf = (unsigned char *)malloc((size_t)len + 1);
    if (!buf || fread(buf, 1, (size_t)len, fp) != (size_t)len)
    {
        free(buf);
        fclose(fp);
        return 0;
    }
    fclose(fp);
    fp = fopen(name, "wb");
    if (!fp || fwrite(buf, 1, (size_t)keep, fp) != (size_t)keep)
    {
        free(buf);
        if (fp)
            fclose(fp);
        return 0;
    }
    fclose(fp);
    free(buf);
    return keep < len;
}

#define TN 16
#define TNVOX (TN * TN * TN)

/**
 * \brief A file that holds fewer voxels than its header says is not read.
 *
 * nifti_read_buffer() returns (size_t)-1 for a short read and its callers
 * tested "< ntot", so a truncated file came back as a complete one with the
 * missing voxels at 0: a segmentation of 60% of an image ended with exit
 * status 0.  Single files, compressed ones and .hdr/.img pairs, through both
 * readers.
 */
static void
test_refuses_truncated_files(void)
{
    const char *nii = "/tmp/test_nifti_trunc.nii";
    const char *gz = "/tmp/test_nifti_trunc.nii.gz";
    const char *img = "/tmp/test_nifti_trunc.img";
    const char *hdr = "/tmp/test_nifti_trunc.hdr";
    const char *names[3];
    int dims[3] = {TN, TN, TN};
    double vox[3] = {1.0, 1.0, 1.0};
    float *vol = (float *)malloc(sizeof(float) * TNVOX), *fback;
    double *dback;
    nifti_image *nim;
    int i, k;

    names[0] = nii;
    names[1] = gz;
    names[2] = img;
    /* values that do not compress to nothing */
    for (i = 0; i < TNVOX; i++)
        vol[i] = (float)((i * 2654435761u) % 1000u) + 1.0f;
    for (k = 0; k < 3; k++)
    {
        const char *cut = names[k];

        remove(nii);
        remove(gz);
        remove(img);
        remove(hdr);
        MU_ASSERT("the volume is written", write_nifti_float(names[k], vol, DT_FLOAT32, 1.0, dims,
                                                             vox, NULL) == 1);
        fback = NULL;
        nim = read_nifti_float(names[k], &fback, 0);
        MU_ASSERT("and reads back complete",
                  nim != NULL && fback != NULL && fback[TNVOX - 1] == vol[TNVOX - 1]);
        if (nim)
            nifti_image_free(nim);
        free(fback);

        MU_ASSERT("the file is cut to 3/5", cut_file(cut, 3, 5));
        fback = NULL;
        nim = read_nifti_float(names[k], &fback, 0);
        MU_ASSERT("a truncated file is not read (float)", nim == NULL);
        if (nim)
        {
            nifti_image_free(nim);
            free(fback);
        }
        dback = NULL;
        nim = read_nifti_double(names[k], &dback, 0);
        MU_ASSERT("a truncated file is not read (double)", nim == NULL);
        if (nim)
        {
            nifti_image_free(nim);
            free(dback);
        }
    }
    remove(nii);
    remove(gz);
    remove(img);
    remove(hdr);
    free(vol);
}

/**
 * \brief The writers leave the name they are given alone.
 *
 * For "x.hdr" they wrote ".img" into the caller's string, through a const
 * parameter: the caller's name changed, and a string literal would have been
 * written to.
 */
static void
test_writers_keep_the_name(void)
{
    char fname[] = "/tmp/test_nifti_name.hdr";
    char dname[] = "/tmp/test_nifti_name.hdr";
    int dims[3] = {NX, NY, NZ};
    double vox[3] = {1.0, 1.0, 1.0};
    float fimg[NVOX], *back = NULL;
    double img[NVOX];
    nifti_image *nim;
    int i;

    for (i = 0; i < NVOX; i++)
    {
        fimg[i] = (float)i;
        img[i] = (double)i;
    }
    MU_ASSERT("a pair is written from the name of its header (float)",
              write_nifti_float(fname, fimg, DT_FLOAT32, 1.0, dims, vox, NULL) == 1);
    MU_ASSERT("and the name is as it was", strcmp(fname, "/tmp/test_nifti_name.hdr") == 0);
    MU_ASSERT("a pair is written from the name of its header (double)",
              write_nifti_double(dname, img, DT_FLOAT32, 1.0, dims, vox, NULL) == 1);
    MU_ASSERT("and the name is as it was", strcmp(dname, "/tmp/test_nifti_name.hdr") == 0);
    nim = read_nifti_float("/tmp/test_nifti_name.hdr", &back, 0);
    MU_ASSERT("the pair reads back",
              nim != NULL && back != NULL && back[NVOX - 1] == (float)(NVOX - 1));
    if (nim)
        nifti_image_free(nim);
    free(back);
    remove("/tmp/test_nifti_name.hdr");
    remove("/tmp/test_nifti_name.img");
}

/**
 * \brief Images scaled to an integer type come back as they were.
 *
 * The slope of the header is single precision, so with 32 and 64 bit the largest
 * value of an image was converted to one beyond the range of the type and came
 * back as the smallest.  An image of one value was divided by a slope of 0.
 */
static void
test_scaled_integers(void)
{
    static const int types[] = {DT_UINT8, DT_INT8, DT_UINT16, DT_INT16,
                                DT_UINT32, DT_INT32, DT_INT64};
    const char *file = "test_nifti_int.nii";
    int dims[3] = {NX, NY, NZ};
    double vox[3] = {1.0, 1.0, 1.0}, img[NVOX], top, worst;
    float fimg[NVOX], *back;
    nifti_image *nim;
    int t, k, i, w, ok;

    for (t = 0; t < (int)(sizeof(types) / sizeof(types[0])); t++)
    {
        worst = 0.0;
        /* k = 0: every voxel is 5; otherwise a ramp from -top to top */
        for (k = 0; k < 20; k++)
            for (w = 0; w < 2; w++)
            {
                top = 100.0 + 37.123 * k;
                for (i = 0; i < NVOX; i++)
                {
                    fimg[i] = k == 0 ? 5.0f : (float)(top * (2.0 * i / (NVOX - 1) - 1.0));
                    img[i] = fimg[i];
                }
                ok = w ? write_nifti_double(file, img, types[t], 0.0, dims, vox, NULL)
                       : write_nifti_float(file, fimg, types[t], 0.0, dims, vox, NULL);
                back = NULL;
                nim = ok ? read_nifti_float(file, &back, 0) : NULL;
                MU_ASSERT("a scaled integer image is written and read", nim != NULL);
                if (!nim)
                    continue;
                for (i = 0; i < NVOX; i++)
                    if (fabs(back[i] - fimg[i]) / top > worst)
                        worst = fabs(back[i] - fimg[i]) / top;
                nifti_image_free(nim);
                free(back);
            }
        if (worst > 0.005)
            printf("  data type %d: error %g of the range\n", types[t], worst);
        MU_ASSERT("no voxel leaves the range of the type", worst <= 0.005);
    }

    /* without scaling the limit of the type is written */
    for (i = 0; i < NVOX; i++)
        fimg[i] = i % 2 ? 300.0f : -3.0f;
    back = NULL;
    nim = NULL;
    if (write_nifti_float(file, fimg, DT_UINT8, 1.0, dims, vox, NULL))
        nim = read_nifti_float(file, &back, 0);
    MU_ASSERT("values beyond uint8 are limited to it",
              nim != NULL && back[0] == 0.0f && back[1] == 255.0f);
    if (nim)
        nifti_image_free(nim);
    free(back);
    remove(file);
}

int main(void)
{
    MU_RUN_TEST(test_reads_the_file_asked_for);
    MU_RUN_TEST(test_4d_read_layout);
    MU_RUN_TEST(test_4d_read_float_layout);
    MU_RUN_TEST(test_writers_drop_the_time_dimension);
    MU_RUN_TEST(test_4d_writer_round_trip);
    MU_RUN_TEST(test_world_matrix);
    MU_RUN_TEST(test_fsl_matrices);
    MU_RUN_TEST(test_writes_long_paths);
    MU_RUN_TEST(test_refuses_truncated_files);
    MU_RUN_TEST(test_writers_keep_the_name);
    MU_RUN_TEST(test_scaled_integers);
    printf("%d tests run, %d failed\n", tests_run, tests_failed);
    return tests_failed ? 1 : 0;
}
