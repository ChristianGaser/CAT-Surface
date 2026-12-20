/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Copyright Christian Gaser, University of Jena.
 *
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ParseArgv.h"
#include "CAT_NiftiLib.h"
#include "CAT_Partition.h"
#include "CAT_ArgvCheck.h"

static char *lh_file = NULL;
static char *rh_file = NULL;
static char *parts_file = NULL;
static char *iy_file = NULL;
static char *guard_file = NULL;
static double out_vox = 0.0;
static double out_border = 3.0;
static CAT_PartitionOptions opt; /* set to the library defaults in main() */

static ArgvInfo argTable[] = {
    {NULL, ARGV_HELP, NULL, NULL, "Outputs (at least one):"},

    {"-lh", ARGV_STRING, (char *)1, (char *)&lh_file,
     "Label map of the left hemisphere (CSF 1, GM 2, WM 3): deep nuclei and lateral ventricles filled with white matter; cerebellum, brainstem and the right hemisphere set to CSF."},

    {"-rh", ARGV_STRING, (char *)1, (char *)&rh_file,
     "The same for the right hemisphere."},

    {"-parts", ARGV_STRING, (char *)1, (char *)&parts_file,
     "What was done where, as a sum of: 1 left side, 2 right side, 4 filled, 8 reached by the ventricle fill, 16 removed, 32 guarded grey matter, 64 inside the final mask."},

    {NULL, ARGV_HELP, NULL, NULL, "Atlases:"},

    {"-iy", ARGV_STRING, (char *)1, (char *)&iy_file,
     "Inverse deformation, as -iy of CAT_VolUnifiedSeg: for every voxel of the label map its position in template space in mm (3 volumes). The atlases are then given in template space. Without it they must lie on the grid of the label map."},

    {"-guard", ARGV_STRING, (char *)1, (char *)&guard_file,
     "Neuromorphometrics atlas. It locates the grey matter no fill may enter: cortex that survives an opening inside a cortical parcel, and all grey matter of hippocampus and amygdala. Without it the fills are bounded by the cortex label of the atlas alone."},

    {NULL, ARGV_HELP, NULL, NULL, "Fills (lengths in mm, counted in steps of one voxel):"},

    {"-fill-reach", ARGV_FLOAT, (char *)1, (char *)&opt.fill_reach,
     "How far the deep nuclei and lateral ventricles of the atlas are grown through tissue the atlas does not call cortex."},

    {"-ventricle-reach", ARGV_FLOAT, (char *)1, (char *)&opt.ventricle_reach,
     "How far the lateral ventricles of the atlas are grown through the tissue of the label map that is not white matter. It is the registration error allowed for, not the size of the ventricle."},

    {NULL, ARGV_HELP, NULL, NULL, "Grid of -lh and -rh:"},

    {"-vox", ARGV_FLOAT, (char *)1, (char *)&out_vox,
     "Write the hemisphere maps on isotropic voxels of this size in mm, cropped to the hemisphere, as the surface tools expect them (0.5). Quadratic B-spline interpolation, limited to the range 1 to 3. 0: on the grid of the label map."},

    {"-border", ARGV_FLOAT, (char *)1, (char *)&out_border,
     "With -vox: margin in mm kept around the hemisphere."},

    {NULL, ARGV_HELP, NULL, NULL, "Other:"},

    {"-verbose", ARGV_CONSTANT, (char *)1, (char *)&opt.verbose,
     "Print the step counts, the filled and removed volumes and the Euler number of the white matter of each hemisphere map."},

    {NULL, ARGV_END, NULL, NULL, NULL}
};

static const char synopsis[] = "[options] -lh <lh.nii> -rh <rh.nii> <label> <atlas>";

static const char description[] = "\
Split a label map (0 background, 1 CSF, 2 GM, 3 WM with partial volumes),\n\
such as -label of CAT_VolUnifiedSeg, into the two cerebral hemispheres for\n\
surface extraction, as T1Prep does.\n\
\n\
The atlas names the structures and must have the numbering of FreeSurfer's\n\
aseg (T1Prep's IBSR.nii.gz).  In each hemisphere map thalamus, basal ganglia,\n\
ventral diencephalon and the lateral ventricles are white matter, so that the\n\
white surface passes over them, and cerebellum, brainstem, third and fourth\n\
ventricle and the other hemisphere are CSF.  The ventricle fill follows the\n\
ventricle of the label map itself, whatever its size, and stops at its wall.\n\
\n\
The steps are counted in voxels of the label map: on a grid coarser than\n\
about 0.75 mm the margins get crude.  -vox 0.5 writes the maps on the voxels\n\
the surface tools work on (CAT_VolThicknessPbt, CAT_VolMarchingCubes).\n\
\n\
Examples:\n\
    %s -lh lh.nii -rh rh.nii label.nii IBSR_on_label_grid.nii\n\
    %s -lh lh.nii -rh rh.nii -vox 0.5 -iy iy.nii -guard nmm.nii \\\n\
        label.nii IBSR.nii\n";

static const CAT_Usage usage = {synopsis, description, argTable};

static float *
read_volume(const char *file, int dims[3], int *nvol, nifti_image **hdr)
{
    float *data = NULL;
    nifti_image *nii = read_nifti_float(file, &data, 0);

    if (!nii)
    {
        fprintf(stderr, "Error reading %s.\n", file);
        exit(EXIT_FAILURE);
    }
    dims[0] = nii->nx;
    dims[1] = nii->ny;
    dims[2] = nii->nz;
    if (nvol)
        *nvol = (nii->nt > 1 ? nii->nt : 1) * (nii->nu > 1 ? nii->nu : 1) *
                (nii->nv > 1 ? nii->nv : 1) * (nii->nw > 1 ? nii->nw : 1);
    if (hdr)
        *hdr = nii;
    else
        nifti_image_free(nii);
    return data;
}

/* An atlas as labels on the grid of the label map: read as it is, or sampled
   through the inverse deformation. */
static unsigned short *
read_atlas(const char *prog, const char *file, const float *iy, const int dims[3], size_t n)
{
    nifti_image *ahdr = NULL;
    int adims[3];
    float *a = read_volume(file, adims, NULL, &ahdr);
    const size_t an = (size_t)adims[0] * adims[1] * adims[2];
    unsigned short *a16 = (unsigned short *)malloc(sizeof(unsigned short) * an), *out;
    size_t i;

    if (!a16)
    {
        fprintf(stderr, "%s: Memory allocation error.\n", prog);
        exit(EXIT_FAILURE);
    }
    for (i = 0; i < an; i++)
        a16[i] = (a[i] > 0.0f && a[i] < 65535.5f) ? (unsigned short)floor(a[i] + 0.5f) : 0;
    free(a);

    if (!iy)
    {
        if (adims[0] != dims[0] || adims[1] != dims[1] || adims[2] != dims[2])
        {
            fprintf(stderr, "%s: %s does not lie on the grid of the label map; give -iy for an "
                            "atlas in template space.\n", prog, file);
            exit(EXIT_FAILURE);
        }
        out = a16;
    }
    else
    {
        double w2v[16];
        int r, c;

        out = (unsigned short *)malloc(sizeof(unsigned short) * n);
        if (!out)
        {
            fprintf(stderr, "%s: Memory allocation error.\n", prog);
            exit(EXIT_FAILURE);
        }
        for (r = 0; r < 4; r++)
            for (c = 0; c < 4; c++)
                w2v[4 * r + c] = (double)ahdr->sto_ijk.m[r][c];
        CAT_PartitionAtlasToImage(a16, adims, w2v, iy, n, out);
        free(a16);
    }
    nifti_image_free(ahdr);
    return out;
}

static void
write_map(const char *file, float *vol, int datatype, int dims[3], double vox[3],
          nifti_image *hdr)
{
    if (!write_nifti_float(file, vol, datatype, 1.0, dims, vox, hdr))
        exit(EXIT_FAILURE);
}

/* The product a * b of two affine matrices. */
static mat44
mat44_product(mat44 a, mat44 b)
{
    mat44 c;
    int i, j, k;

    for (i = 0; i < 4; i++)
    {
        for (j = 0; j < 4; j++)
        {
            double sum = 0.0;

            for (k = 0; k < 4; k++)
                sum += (double)a.m[i][k] * (double)b.m[k][j];
            c.m[i][j] = (float)sum;
        }
    }
    return c;
}

/* Write a hemisphere map on voxels of out_vox mm, cropped to its content. */
static void
write_resampled(const char *prog, const char *file, const float *map, int dims[3],
                double vox[3], const nifti_image *hdr)
{
    nifti_image *out = nifti_copy_nim_info(hdr);
    float *res = NULL, dx, dy, dz;
    double start[3], step[3], ovox[3];
    int odims[3], k, rc;
    mat44 A;

    rc = CAT_PartitionResample(map, dims, vox, out_vox, out_border, &res, odims, start, step);
    if (rc == 2)
    {
        fprintf(stderr, "%s: Nothing is left of the hemisphere for %s.\n", prog, file);
        exit(EXIT_FAILURE);
    }
    if (rc || !out)
    {
        fprintf(stderr, "%s: Resampling to %g mm failed.\n", prog, out_vox);
        exit(EXIT_FAILURE);
    }
    memset(&A, 0, sizeof(A));
    A.m[3][3] = 1.0f;
    for (k = 0; k < 3; k++)
    {
        A.m[k][k] = (float)step[k];
        A.m[k][3] = (float)start[k];
        ovox[k] = out_vox;
    }
    out->sto_xyz = mat44_product(hdr->sto_xyz, A);
    out->sto_ijk = nifti_mat44_inverse(out->sto_xyz);
    if (hdr->qform_code > 0)
    {
        out->qto_xyz = mat44_product(hdr->qto_xyz, A);
        out->qto_ijk = nifti_mat44_inverse(out->qto_xyz);
        nifti_mat44_to_quatern(out->qto_xyz, &out->quatern_b, &out->quatern_c,
                               &out->quatern_d, &out->qoffset_x, &out->qoffset_y,
                               &out->qoffset_z, &dx, &dy, &dz, &out->qfac);
    }
    write_map(file, res, DT_FLOAT32, odims, ovox, out);
    free(res);
    nifti_image_free(out);
}

int main(int argc, char *argv[])
{
    nifti_image *hdr = NULL;
    float *label, *iy = NULL, *lh = NULL, *rh = NULL;
    unsigned short *roles, *atlas;
    unsigned char *parts = NULL;
    int dims[3], d2[3], rc;
    double vox[3];
    size_t n, i;

    CAT_PartitionOptionsInit(&opt);
    cat_parse_args(&argc, argv, &usage, 2, 2);

    if (!lh_file && !rh_file && !parts_file)
        cat_usage_error(argv[0], &usage, "No output requested (-lh, -rh or -parts).");
    if (!isfinite(opt.fill_reach) || opt.fill_reach < 0.0 || !isfinite(opt.ventricle_reach) ||
        opt.ventricle_reach < 0.0)
        cat_usage_error(argv[0], &usage, "-fill-reach and -ventricle-reach must be >= 0.");
    if (!isfinite(out_vox) || out_vox < 0.0 || !isfinite(out_border) || out_border < 0.0)
        cat_usage_error(argv[0], &usage, "-vox and -border must be >= 0.");

    label = read_volume(argv[1], dims, NULL, &hdr);
    n = (size_t)dims[0] * dims[1] * dims[2];
    vox[0] = fabs(hdr->dx);
    vox[1] = fabs(hdr->dy);
    vox[2] = fabs(hdr->dz);

    if (iy_file)
    {
        int nvol = 1;

        iy = read_volume(iy_file, d2, &nvol, NULL);
        if (d2[0] != dims[0] || d2[1] != dims[1] || d2[2] != dims[2] || nvol != 3)
        {
            fprintf(stderr, "%s: %s must hold three volumes on the grid of %s.\n", argv[0],
                    iy_file, argv[1]);
            exit(EXIT_FAILURE);
        }
        /* the reader returns NaN as 0, so a voxel without a position, which
           the file holds as NaN, reads as the origin of the template */
        for (i = 0; i < n; i++)
            if (iy[i] == 0.0f && iy[n + i] == 0.0f && iy[2 * n + i] == 0.0f)
                iy[i] = iy[n + i] = iy[2 * n + i] = (float)NAN;
    }

    roles = (unsigned short *)calloc(n, sizeof(unsigned short));
    if (!roles)
    {
        fprintf(stderr, "%s: Memory allocation error.\n", argv[0]);
        exit(EXIT_FAILURE);
    }
    atlas = read_atlas(argv[0], argv[2], iy, dims, n);
    CAT_PartitionRolesAseg(atlas, n, roles);
    free(atlas);
    if (guard_file)
    {
        atlas = read_atlas(argv[0], guard_file, iy, dims, n);
        CAT_PartitionRolesNmm(atlas, n, roles);
        free(atlas);
    }
    free(iy);

    lh = (float *)malloc(sizeof(float) * n);
    rh = (float *)malloc(sizeof(float) * n);
    if (parts_file)
        parts = (unsigned char *)malloc(n);
    if (!lh || !rh || (parts_file && !parts))
    {
        fprintf(stderr, "%s: Memory allocation error.\n", argv[0]);
        exit(EXIT_FAILURE);
    }

    rc = CAT_Partition(label, roles, dims, vox, &opt, lh, rh, parts, NULL);
    if (rc == 2)
    {
        fprintf(stderr, "%s: The atlas names no left or no right hemisphere on the grid of the "
                        "label map (aseg numbering is required), or nothing is left of the "
                        "hemispheres.\n", argv[0]);
        exit(EXIT_FAILURE);
    }
    if (rc)
    {
        fprintf(stderr, "%s: Invalid arguments.\n", argv[0]);
        exit(EXIT_FAILURE);
    }

    if (lh_file && out_vox > 0.0)
        write_resampled(argv[0], lh_file, lh, dims, vox, hdr);
    else if (lh_file)
        write_map(lh_file, lh, DT_FLOAT32, dims, vox, hdr);
    if (rh_file && out_vox > 0.0)
        write_resampled(argv[0], rh_file, rh, dims, vox, hdr);
    else if (rh_file)
        write_map(rh_file, rh, DT_FLOAT32, dims, vox, hdr);
    if (parts_file)
    {
        for (i = 0; i < n; i++)
            lh[i] = (float)parts[i];
        write_map(parts_file, lh, DT_UINT8, dims, vox, hdr);
    }

    free(label);
    free(roles);
    free(lh);
    free(rh);
    free(parts);
    nifti_image_free(hdr);
    return EXIT_SUCCESS;
}
