/* What the tests that call CAT_Segment() share. */
#ifndef _SEGMENT_CALL_H_
#define _SEGMENT_CALL_H_

#include <string.h>

#include "CAT_Segment.h"

/* CAT_Segment() with its maps one by one. */
static int
segment(const float *src, const int dims[3], const double mat[16], const double *voxelsize,
        const CAT_SegmentPriors *priors, const unsigned char *mask, const CAT_SegmentOpts *opts,
        float *label, unsigned char *prob, float *corrected, float *las, float *y, float *iy,
        float *jac, CAT_SegmentResult *res)
{
    CAT_SegmentOutputs out;

    memset(&out, 0, sizeof(out));
    out.label = label;
    out.prob = prob;
    out.corrected = corrected;
    out.las = las;
    out.y = y;
    out.iy = iy;
    out.jac = jac;
    return CAT_Segment(src, dims, mat, voxelsize, priors, mask, opts, &out, res);
}

#endif
