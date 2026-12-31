/* Christian Gaser - christian.gaser@uni-jena.de
 * Department of Psychiatry
 * University of Jena
 *
 * Volumes of grey matter, white matter and CSF in the regions of an atlas.  See
 * CAT_Regions.h.
 *
 * Copyright Christian Gaser, University of Jena.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "CAT_Partition.h"
#include "CAT_Regions.h"
#include "CAT_SafeAlloc.h"
#include "CAT_SegmentGrid.h"
#include "CAT_SegmentIO.h"

#define N_LABELS 65536 /* of unsigned short */
#define MAX_LINE 4096  /* of the table of an atlas */

/* The k-th field of a line whose fields are separated by ";", without quotes, in which a
   ";" may stand; NULL if there are fewer. */
static char *
field(const char *line, int k, char *buf)
{
    char *out = buf;
    int quoted = 0;

    for (; *line && *line != '\r' && *line != '\n'; line++)
        if (*line == '"')
            quoted = !quoted;
        else if (*line != ';' || quoted)
        {
            if (k == 0)
                *out++ = *line;
        }
        else if (k-- == 0)
            break;
    *out = '\0';
    return (k > 0) ? NULL : buf;
}

/* Take the regions the table of an atlas names, in its order.  wanted: labels to be
   taken, set to 0 once they are.  Returns how many. */
static int
named_regions(const char *atlas, unsigned char *wanted, CAT_Region *region)
{
    char line[MAX_LINE], buf[MAX_LINE], *base = nifti_makebasename(atlas), *csv, *text;
    int id_at = -1, name_at = -1, k, m = 0;
    FILE *fp;

    csv = (char *)malloc(strlen(base) + 5);
    if (csv)
        sprintf(csv, "%s.csv", base);
    free(base);
    fp = csv ? fopen(csv, "r") : NULL;
    if (fp && fgets(line, sizeof(line), fp))
    {
        /* Excel puts three bytes before UTF-8 */
        const char *head = strncmp(line, "\xEF\xBB\xBF", 3) ? line : line + 3;

        for (k = 0; (text = field(head, k, buf)) != NULL; k++)
        {
            id_at = strcmp(text, "ROIid") ? id_at : k;
            name_at = strcmp(text, "ROIname") ? name_at : k;
        }
        if (id_at < 0 || name_at < 0)
            fprintf(stderr, "Note: no columns ROIid and ROIname in %s: regions without names.\n",
                    csv);
    }
    while (id_at >= 0 && name_at >= 0 && fgets(line, sizeof(line), fp))
    {
        const long id = (text = field(line, id_at, buf)) ? strtol(text, NULL, 10) : 0;

        if (id < 1 || id >= N_LABELS || !wanted[id] || !(text = field(line, name_at, buf)))
            continue;
        wanted[id] = 0;
        region[m].id = (int)id;
        snprintf(region[m++].name, sizeof(region->name), "%s", text);
    }
    if (fp)
        fclose(fp);
    free(csv);
    return m;
}

/**
 * \brief Measure the regions of a label atlas on a segmented image.
 *
 * The atlas is brought to the image by the inverse deformation, every voxel taking the
 * label at its place in the template, and the tissue fractions are summed up.  Every
 * label of the atlas is listed once: in the order of the .csv file beside it, then those
 * without a name there.  See CAT_Regions.h.
 *
 * \param file     (in)  NIfTI file of the atlas, labels 1 to 65535
 * \param prob     (in)  3 volumes of n: fractions of GM, WM and CSF times 255
 * \param iy       (in)  3 volumes of n: for every voxel the template voxel (0-based) it
 *                       maps to, NAN where there is none
 * \param n        (in)  number of voxels
 * \param tmat     (in)  voxel-to-world matrix of the template (row-major, 0-based)
 * \param voxel_ml (in)  volume of a voxel in ml
 * \param regions  (out) the regions; free() them
 * \return their number, or -1, with a message on stderr, if the atlas cannot be read or
 *         memory ran out
 */
int CAT_RegionVolumes(const char *file, const unsigned char *prob, const float *iy, size_t n,
                      const double tmat[16], double voxel_ml, CAT_Region **regions)
{
    int adims[3], found = 0, m, id, k;
    double to_atlas[16];
    unsigned short *atlas = CAT_SegmentIOReadAtlas(file, adims, to_atlas), *label;
    unsigned char *wanted = (unsigned char *)calloc(N_LABELS, 1);
    double(*sum)[4] = (double(*)[4])calloc(N_LABELS, sizeof(*sum));
    CAT_Region *region = NULL;
    size_t i;

    *regions = NULL;
    label = (unsigned short *)malloc(sizeof(unsigned short) * n);
    if (atlas && wanted)
    {
        for (i = 0; i < (size_t)adims[0] * adims[1] * adims[2]; i++)
            wanted[atlas[i]] = 1;
        wanted[0] = 0;
        for (id = 1; id < N_LABELS; id++)
            found += wanted[id];
        region = (CAT_Region *)calloc((size_t)found + 1, sizeof(CAT_Region));
    }
    if (!region || !label || !sum)
    {
        if (atlas) /* else the reader has said what is wrong */
            fprintf(stderr, "Memory allocation error for the regions of %s.\n", file);
        free(region);
        found = -1;
        goto done;
    }

    m = named_regions(file, wanted, region);
    for (id = 1; id < N_LABELS; id++)
        if (wanted[id])
        {
            region[m].id = id;
            sprintf(region[m++].name, "Region_%d", id);
        }
    CAT_AffineMul(to_atlas, tmat, to_atlas);
    CAT_PartitionAtlasToImage(atlas, adims, to_atlas, iy, n, label);
    for (i = 0; i < n; i++)
        if (label[i])
        {
            for (k = 0; k < 3; k++)
                sum[label[i]][k] += prob[k * n + i];
            sum[label[i]][3] += 1.0;
        }
    for (m = 0; m < found; m++)
    {
        const double *s = sum[region[m].id];

        region[m].gm = s[0] / 255.0 * voxel_ml;
        region[m].wm = s[1] / 255.0 * voxel_ml;
        region[m].csf = s[2] / 255.0 * voxel_ml;
        region[m].all = s[3] * voxel_ml;
    }
    *regions = region;

done:
    free(atlas);
    free(wanted);
    free(sum);
    free(label);
    return found;
}

/* "key": v with as many digits as the size of v is worth. */
static void
json_ml(FILE *fp, const char *key, double v)
{
    fprintf(fp, ", \"%s\": %.*f", key, (v < 1.0) ? 5 : (v < 10.0) ? 3 : 2, v);
}

/**
 * \brief Measure the regions of several atlases and write them as JSON.
 *
 * An object with a list of regions for every atlas, which is named by its file, without
 * folder and extension.  See CAT_Regions.h.
 *
 * \param out      (in) file to write
 * \param atlases  (in) NIfTI files of the atlases
 * \param n_atlas  (in) their number
 * \param prob     (in) see CAT_RegionVolumes(); also the following
 * \param iy       (in) template voxels
 * \param n        (in) number of voxels
 * \param tmat     (in) matrix of the template
 * \param voxel_ml (in) volume of a voxel in ml
 * \return 0 on success, 1, with a message on stderr, if an atlas cannot be read, before
 *         anything is written, or the file not be written
 */
int CAT_RegionsWriteJson(const char *out, const char *const atlases[], int n_atlas,
                         const unsigned char *prob, const float *iy, size_t n,
                         const double tmat[16], double voxel_ml)
{
    CAT_Region **region = SAFE_CALLOC(CAT_Region *, n_atlas);
    int *found = SAFE_CALLOC(int, n_atlas), k, r, unread = 0, failed;
    FILE *fp;

    for (k = 0; k < n_atlas && !unread; k++)
    {
        found[k] = CAT_RegionVolumes(atlases[k], prob, iy, n, tmat, voxel_ml, &region[k]);
        unread = found[k] < 0;
    }
    fp = unread ? NULL : fopen(out, "w");
    for (k = 0; k < n_atlas && fp; k++)
    {
        char *base = nifti_makebasename(atlases[k]);

        fprintf(fp, k ? ",\n  " : "{\n  ");
        CAT_SegmentIOJsonText(fp, CAT_SegmentIOFilePart(base));
        fprintf(fp, ": [");
        free(base);
        for (r = 0; r < found[k]; r++)
        {
            fprintf(fp, "%s\n    {\"ROIid\": %d, \"ROIname\": ", r ? "," : "", region[k][r].id);
            CAT_SegmentIOJsonText(fp, region[k][r].name);
            json_ml(fp, "gmv_cm3", region[k][r].gm);
            json_ml(fp, "wmv_cm3", region[k][r].wm);
            json_ml(fp, "csfv_cm3", region[k][r].csf);
            json_ml(fp, "region_cm3", region[k][r].all);
            fprintf(fp, "}");
        }
        fprintf(fp, "]");
    }
    failed = !fp;
    if (fp)
    {
        fprintf(fp, "\n}\n");
        failed = ferror(fp) != 0;
        failed |= fclose(fp) != 0;
    }
    if (failed && !unread) /* else the reader has said what is wrong */
        fprintf(stderr, "Error writing %s.\n", out);
    for (k = 0; k < n_atlas; k++)
        free(region[k]);
    free(region);
    free(found);
    return failed;
}
