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
#include "CAT_SegmentIO.h"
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
     "Write the hemisphere maps on isotropic voxels of this size in mm, cropped to the hemisphere, as the surface tools expect them at 0.5. Quadratic B-spline interpolation, limited to the range 1 to 3. 0: on the grid of the label map."},

    {"-border", ARGV_FLOAT, (char *)1, (char *)&out_border,
     "With -vox: margin in mm kept around the hemisphere."},

    {NULL, ARGV_HELP, NULL, NULL, "Other:"},

    {"-verbose", ARGV_CONSTANT, (char *)1, (char *)&opt.verbose,
     "Print the step counts, the filled and removed volumes and the Euler number of the white matter of each hemisphere map."},

    {NULL, ARGV_END, NULL, NULL, NULL}
};

static const char synopsis[] = "[options] <label> <atlas>";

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

/* Read a volume or exit; the message comes from the reader. */
static float *
read_volume(const char *file, int dims[3], int *nvol, nifti_image **hdr)
{
    float *data = CAT_SegmentIORead(file, dims, nvol, hdr);

    if (!data)
        exit(EXIT_FAILURE);
    return data;
}

/* An atlas as labels on the grid of the label map: read as it is, or sampled
   through the inverse deformation. */
static unsigned short *
read_atlas(const char *prog, const char *file, const float *iy, const nifti_image *hdr, size_t n)
{
    double w2v[16];
    int adims[3];
    unsigned short *a16, *out;

    if (!iy)
    {
        /* on the grid of the label map: the same lattice, not only as many
           voxels */
        nifti_image *ahdr = nifti_image_read(file, 0);
        const int differ = ahdr ? CAT_SegmentIOSameGrid(hdr, ahdr) : 0;

        if (ahdr)
            nifti_image_free(ahdr);
        if (differ)
        {
            fprintf(stderr, "%s: %s does not lie on the grid of the label map%s; give -iy for "
                            "an atlas in template space.\n", prog, file,
                    (differ == 2) ? " (same dimensions, other orientation or position)" : "");
            exit(EXIT_FAILURE);
        }
    }
    a16 = CAT_SegmentIOReadAtlas(file, adims, iy ? w2v : NULL);
    if (!a16)
        exit(EXIT_FAILURE);
    if (!iy)
        return a16;
    out = (unsigned short *)malloc(sizeof(unsigned short) * n);
    if (!out)
    {
        fprintf(stderr, "%s: Memory allocation error.\n", prog);
        exit(EXIT_FAILURE);
    }
    CAT_PartitionAtlasToImage(a16, adims, w2v, iy, n, out);
    free(a16);
    return out;
}

static void
write_map(const char *file, float *vol, int datatype, int dims[3], double vox[3],
          nifti_image *hdr)
{
    if (!write_nifti_float(file, vol, datatype, 1.0, dims, vox, hdr))
        exit(EXIT_FAILURE);
}

/* Write a hemisphere map on voxels of out_vox mm, cropped to its content. */
static void
write_resampled(const char *prog, const char *file, const float *map, int dims[3],
                double vox[3], const nifti_image *hdr)
{
    float *res = NULL;
    double start[3], step[3], ovox[3];
    int odims[3], rc;

    rc = CAT_PartitionResample(map, dims, vox, out_vox, out_border, &res, odims, start, step);
    if (rc == 2)
    {
        fprintf(stderr, "%s: Nothing is left of the hemisphere for %s.\n", prog, file);
        exit(EXIT_FAILURE);
    }
    if (rc == 3)
    {
        fprintf(stderr, "%s: Out of memory for %s at %g mm.\n", prog, file, out_vox);
        exit(EXIT_FAILURE);
    }
    if (rc)
    {
        fprintf(stderr, "%s: Resampling to %g mm failed: the voxel size is not valid, or the map "
                        "would have more than %d voxels along an axis or %d in all.\n",
                prog, out_vox, CAT_PART_RESAMPLE_MAX_DIM, CAT_PART_RESAMPLE_MAX);
        exit(EXIT_FAILURE);
    }
    ovox[0] = ovox[1] = ovox[2] = out_vox;
    if (CAT_SegmentIOWriteLattice(file, res, odims, start, step, ovox, hdr))
        exit(EXIT_FAILURE);
    free(res);
}

int main(int argc, char *argv[])
{
    nifti_image *hdr = NULL;
    float *label, *iy = NULL, *lh = NULL, *rh = NULL;
    unsigned short *roles, *atlas;
    unsigned char *parts = NULL;
    int dims[3], rc, k, nvol = 1;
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

    /* every output, before the work and not after it */
    {
        const char *const volumes[] = {lh_file, rh_file, parts_file};

        for (k = 0; k < (int)(sizeof(volumes) / sizeof(volumes[0])); k++)
            if (volumes[k] && CAT_SegmentIOCheckOutput(volumes[k], 1))
                exit(EXIT_FAILURE);
    }

    label = read_volume(argv[1], dims, &nvol, &hdr);
    if (nvol > 1)
        fprintf(stderr, "Note: %s holds %d volumes; the first one is used.\n", argv[1], nvol);
    n = (size_t)dims[0] * dims[1] * dims[2];
    (void)CAT_SegmentIOVoxelSize(hdr, vox);
    CAT_SegmentIODerivedHeader(hdr); /* it is the header of the outputs from here on */

    if (iy_file)
    {
        iy = CAT_SegmentIOReadInverseDeformation(iy_file, hdr, argv[1]);
        if (!iy)
            exit(EXIT_FAILURE);
    }

    roles = (unsigned short *)calloc(n, sizeof(unsigned short));
    if (!roles)
    {
        fprintf(stderr, "%s: Memory allocation error.\n", argv[0]);
        exit(EXIT_FAILURE);
    }
    atlas = read_atlas(argv[0], argv[2], iy, hdr, n);
    CAT_PartitionRolesAseg(atlas, n, roles);
    free(atlas);
    if (guard_file)
    {
        atlas = read_atlas(argv[0], guard_file, iy, hdr, n);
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
        fprintf(stderr, "%s: No two hemispheres: the atlas names no left or no right side on "
                        "the grid of the label map (aseg numbering is required), a side holds "
                        "no tissue or less than the atlas has deep nuclei there, or the two "
                        "sides are not connected. -verbose prints the volumes.\n", argv[0]);
        exit(EXIT_FAILURE);
    }
    if (rc)
    {
        fprintf(stderr, "%s: Invalid arguments: a voxel size or a length is not finite or is "
                        "negative, or the volume is too large.\n", argv[0]);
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
